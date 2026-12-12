#include "core/electron_model.h"
#include "core/cell_stencil.h"
#include "core/electron_pressure_face.h"
#include "io/io_utilities.h"

#include <algorithm>
#include <cmath>
#include <vector>
#include <stdexcept>
#include <sstream>

namespace PIC {

// Fills `ws.te_smooth` with Te smoothed by `passes` separable 3-tap binomial
// ([1,2,1]/4) passes (x, then y, then z per pass). A single pass exactly
// cancels a period-2h checkerboard: at a checkerboard node v(i-1)=v(i+1)=-v(i),
// so (v(i-1)+2*v(i)+v(i+1))/4 = 0. Structure spanning several cells (e.g. the
// compressed front, 3+ cells wide) passes through with little attenuation.
// Boundary cells (no interior neighbor along that axis) keep their value.
// `grid.Te` itself is never modified -- this only prepares the value fed to
// the eta(Te) formula below.
void smooth_te_binomial(const Grid& grid, SolverWorkspace& ws, int passes)
{
    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();
    const size_t  n  = (size_t)nx * (size_t)ny * (size_t)nz;

    auto idx = [ny, nz](index_t x, index_t y, index_t z) -> size_t {
        return ((size_t)x * ny + y) * nz + z;
    };

    std::vector<double>& a = ws.te_pass_a;
    std::vector<double>& b = ws.te_pass_b;
    a.resize(n);
    b.resize(n);

#pragma omp parallel for
    for (index_t x = 0; x < nx; ++x)
        for (index_t y = 0; y < ny; ++y)
            for (index_t z = 0; z < nz; ++z)
                a[idx(x, y, z)] = grid(x, y, z).Te;

    for (int pass = 0; pass < passes; ++pass) {
#pragma omp parallel for
        for (index_t x = 0; x < nx; ++x)
            for (index_t y = 0; y < ny; ++y)
                for (index_t z = 0; z < nz; ++z) {
                    const size_t i = idx(x, y, z);
                    b[i]           = (x > 0 && x < nx - 1)
                                        ? 0.25 * (a[idx(x - 1, y, z)] + 2.0 * a[i] + a[idx(x + 1, y, z)])
                                        : a[i];
                }

#pragma omp parallel for
        for (index_t x = 0; x < nx; ++x)
            for (index_t y = 0; y < ny; ++y)
                for (index_t z = 0; z < nz; ++z) {
                    const size_t i = idx(x, y, z);
                    a[i]           = (y > 0 && y < ny - 1)
                                        ? 0.25 * (b[idx(x, y - 1, z)] + 2.0 * b[i] + b[idx(x, y + 1, z)])
                                        : b[i];
                }

#pragma omp parallel for
        for (index_t x = 0; x < nx; ++x)
            for (index_t y = 0; y < ny; ++y)
                for (index_t z = 0; z < nz; ++z) {
                    const size_t i = idx(x, y, z);
                    b[i]           = (z > 0 && z < nz - 1)
                                        ? 0.25 * (a[idx(x, y, z - 1)] + 2.0 * a[i] + a[idx(x, y, z + 1)])
                                        : a[i];
                }

        a.swap(b);
    }

    ws.te_smooth.swap(a);
}

// Spitzer resistivity: eta(Te) = eta_ref * (Te_ref / Te)^1.5
//
// eta_ref (= Config::resistivity) is the physical Spitzer value at Te_ref [s].
// The ratio form is dimensionally consistent: eta [s], Te_ref/Te [dimensionless].
// When Te_ref == 0 the scaling is disabled and eta = eta_ref everywhere.
//
// Cells floored by grid_threshold have been filled artificially. Te is
// unphysical there and must be pinned to Te_ref to prevent runaway via
// dTe ~ eta * j^2 / NP with NP at its artificial minimum. Which cells those
// are is read off Cell::floored(), not inferred by comparing NP against the
// floor: the floor is assigned, so a floored cell's NP compares EQUAL to it and
// every strict comparison misses exactly the cells meant to be caught.
//
// The same runaway can start one cell OUTSIDE the floored region: a cell
// carrying real plasma (so it is NOT pinned) but face-
// adjacent to a floored neighbor inherits that neighbor's artificial Te/UE
// discontinuity through curl(B) and grad(Pe) -- both computed from that
// neighbor's field values -- without inheriting the neighbor's protective
// skip. With eta pinned at eta_floor (FRONTFLOOR: eta_floor=base_eta, never
// collapsing toward zero) and no conduction sink (chi=0 in some cases), the
// resulting Joule heating at this interface cell has no bound and no way to
// diffuse away; observed in practice as a step-by-step Te runaway in a
// single background-lattice corner cell (docs/WORK_LOG.md, 2026-07-18 entry:
// MA20_D14_UNIF_TE_FRONTFLOOR_HFINE_BIGBOX crash at step 363). Both the
// Te-pin below and the heating-skip in apply_electron_thermodynamics
// therefore also cover any cell with a floored face-neighbor, not only
// floored cells themselves.
//
// Everything said above about Te describes the THERMAL closure. Cold electrons
// leave through the early return below, before the Te-pin and before the
// floor/ceiling: eta there is the value the case declared, uniform in space and
// constant in time, and Te is identically zero for the whole run. The runaway
// the pin defends against cannot start, because nothing raises Te at all -- the
// pin's other half, eta = base_eta in floored cells, is what the cold branch
// already does everywhere. The kappa mode below is the exception and keeps its
// per-cell 1/ne profile under either closure.
//
// Spitzer_Te_smooth_passes > 0 feeds a binomial-smoothed Te into the eta
// ratio instead of the raw cell.Te (see smooth_te_binomial above). This
// targets the specific noise -> eta(Te) -> grid-mode feedback loop
// (docs/q4/M20D14_Analysis_Notes.md) without disabling genuine large-scale
// Te-dependence the way Spitzer_Te_ref=0 (ETACONST) does. Measured (Ma=20.3,
// 2026-07-05 entry) to have no effect: the eta(r) trend across the
// cavity/front is smooth over tens of cells, not grid-scale noise, so a
// single-cell filter doesn't touch it.
//
// Spitzer_eta_floor_mult raises eta_floor from its permissive default
// (base_eta*1e-3) toward base_eta itself. The adaptive formula it acts on is
// two-sided, and the two sides do not sit where the 2026-07-05 reading put
// them. eta still pins at eta_ceil in the cold cavity, but the far side
// splits in two: the front ring runs hot at ~0.6-0.8x base_eta while the
// compressed shell behind it runs COLD, at ~2x base_eta. Carrying electron
// internal energy with the flow is what separates them -- it takes the
// compression heat downstream instead of leaving it in the cell that made it
// (see apply_electron_thermodynamics below), and the shell that reading found
// uniformly hot was measured before that transport existed. So the raised
// floor binds the front ring and never reaches the shell (Ma=20.3, 2026-08-03).
//
// It is not a cure at that Mach number, and the survey says so from every
// direction tried: Q4 comes out 9-29% HIGHER than the single-element twin at
// every floor height and on every grid, including a floor standing 2.55x
// above the shell's own Spitzer value. The mode grows because the floor cuts
// the eta(Te) feedback out of the hot azimuthal lobes alone, which makes the
// front erode differently around the ring. At Ma=4 the same setting suppresses
// by ~1.9, because there the shell sits below the floor and the floor
// broadens the magnetic ramp instead.
//
// Spitzer_eta_ceil_mult moves the other clamp. The ceiling is
// min(base_eta*mult, eta_stab), so the parameter acts only while it is the
// smaller of the two; at the Ma=20.3 survey step the default 2.5 and eta_stab
// nearly coincide (D0 ~ 0.04), and raising the multiplier alone changes
// nothing. Lifting it takes a smaller tau, since eta_stab ~ 1/tau.
//
// One consequence of the clamp order is worth stating, because two cases of
// the survey are named after a floor and are not floor runs. The floor is
// applied before the ceiling, so a floor at or above the ceiling leaves every
// cell at the ceiling: eta comes out uniform and the run measures a constant
// resistivity at the stability wall, whatever the case is called. The config
// dump now says so outright (see the resolved-resistivity block in
// operator<< for Parameters), which is where to look before believing a
// case name.
//
// Those two mislabelled points also distorted the first, one-state reading of
// the constant-eta dose curve.  The completed matched-radius ladder, including
// the previously missing zero and quarter doses, has a genuine internal optimum
// near 0.5*base_eta: suppression relative to the adaptive reference is
// 0.57 / 0.87 / 1.73 / 1.27 / 1.00 / 0.86 / 0.78 at
// 0 / 0.25 / 0.5 / 1.0 / 1.5 / 2.0 / 2.49*base_eta.  Above that optimum the
// mode grows with dose while the magnetic ramp keeps widening.  The 4.99x
// branch still does not belong on this curve: it runs at half the time step,
// so comparing it with the full-step reference confounds dose and time step.
//
// kappa_friction > 0 (with kappa_B_ref > 0) REPLACES the Spitzer model with
// the legacy code's constant-friction closure: fielde adds xappa*(Ui-Ue) to E
// with xappa a fixed dimensionless scalar, and its Ue = Ui - curl(H)/n
// (block3), so the resistive term is xappa*curl(B*)/n* -- divided by local
// density. Denormalized (E* = E/e0, U* = U/va, e0/va = B0/c, Ui-Ue = j/(e*ne))
// this is a per-cell resistivity
//     eta = kappa_friction * kappa_B_ref / (c * e * ne)   [s]
// with NO Te feedback and a 1/ne profile: weak in the dense shell/core,
// strong in rarefied regions. Only the explicit-diffusion stability cap
// (eta_stab) applies -- the Spitzer floor/ceiling are base_eta multiples
// and don't belong to this mode. This same eta, interpolated to the faces,
// sets the heat calc_electric_field hands to the electrons, reproducing the
// legacy code's temp2 friction heating 0.5*tau*xappa*|Ui-Ue|^2.
void update_Spitzer_coefficients(Grid& grid, const Config::Parameters& params, SolverWorkspace& ws)
{
    print_tm("update_Spitzer_coefficients");

    const double base_eta      = params.resistivity;
    const double Te_ref        = params.Spitzer_Te_ref;
    const int    smooth_passes = params.Spitzer_Te_smooth_passes;
    const double eta_floor     = params.spitzer_eta_floor();
    // The resistive term in Ohm's law is integrated explicitly, so the
    // diffusion number D = eta*c^2*tau/(4*pi*h^2) must stay below ~1/6.
    // In adiabatically cooled cloud cores eta ~ Te^-1.5 otherwise grows
    // past that limit and drives a grid-scale checkerboard in B (see
    // docs/q4/M20D14_Analysis_Notes.md, 2026-07-02/03 entries). The ceiling
    // is therefore tied to the stability criterion itself (D <= 0.1),
    // not to a fixed multiple of base_eta: a fixed 2.5x cap chosen at
    // Ma=20 parameters (D0 ~ 0.04) already over-admits at M2D43, where
    // tau is twice as large (D0 ~ 0.083). The multiple is a parameter
    // (default 2.5, the formerly hard-coded value), but eta_stab always
    // has the last word: raising the multiplier is only effective paired
    // with a smaller tau, which moves the wall itself.
    //
    // The tau in D is the step this diffusion is actually integrated with, and
    // that is the FIELD step (see resistive_stability_ceiling, where the whole
    // expression lives). So subcycling moves this wall out by the substep count
    // -- the same relief it gives the whistler branch, for the same reason, and
    // it needs no separate setting.
    const double eta_stab = resistive_stability_ceiling(params);
    const double eta_ceil = params.spitzer_eta_ceil();

    const bool use_kappa = params.kappa_closure();
    const bool temperature_scaling = params.eta_temperature_scaling();
    const bool hold_reference = params.hold_rarefied_temperature();
    const bool reject_limit = params.resistive_stability_policy == ResistiveStabilityPolicy::RejectOnExceed;
    // Refuse outside OpenMP regions: throwing through an OpenMP worker aborts
    // the process instead of reporting a configuration failure to the caller.
    auto check_limit = [&](double candidate) {
        if (reject_limit && candidate > eta_stab) {
            std::ostringstream message;
            message.precision(17);
            message << "Resistive stability limit exceeded: requested eta=" << candidate
                    << ", eta_stab=" << eta_stab
                    << ". Decrease the field step or explicitly choose cap_current.";
            throw std::runtime_error(message.str());
        }
    };

    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();

    // Cold electrons: eta is exactly the value the case declared, uniform over
    // the box and constant in time. The adaptive law below has nothing to act
    // on -- Te is identically zero for the whole run (zeroed once in simulate())
    // -- and the floor and ceiling are multiples of base_eta whose only effect
    // here would be to move eta away from the stated number. That is not a
    // hypothetical: with the permissive default floor and electrons that had
    // heated far past Te_ref, whole boxes ran three orders below the value
    // their own log printed (docs/WORK_LOG.md, 2026-08-08 entry).
    //
    // eta_stab stays. It is a property of the explicit scheme rather than of
    // the electron model: a run that exceeds it grows a grid-scale checkerboard
    // in B whatever the closure.
    //
    // Isothermal electrons take the same branch: Te is one number for the whole
    // run, so a temperature law has nothing to vary and eta is the stated value.
    if (!params.electron_energy_evolves() && !use_kappa) {
        check_limit(base_eta);
        const double eta_cold = std::min(base_eta, eta_stab);
#pragma omp parallel for collapse(3)
        for (index_t x = 0; x < nx; ++x)
            for (index_t y = 0; y < ny; ++y)
                for (index_t z = 0; z < nz; ++z)
                    grid(x, y, z).eta = eta_cold;
        return;
    }

    // Preserve the old scratch computation for legacy decks, including kappa.
    const bool use_smooth = (params.resistive_closure_kind == ResistiveClosureKind::Legacy
                                ? Te_ref > 0.0 : temperature_scaling) && smooth_passes > 0;
    if (use_smooth)
        smooth_te_binomial(grid, ws, smooth_passes);

    double maximum_requested_eta = 0.0;
#pragma omp parallel for collapse(3) reduction(max : maximum_requested_eta)
    for (index_t x = 0; x < nx; ++x)
        for (index_t y = 0; y < ny; ++y)
            for (index_t z = 0; z < nz; ++z) {
                Cell&        cell   = grid(x, y, z);
                const size_t i      = ((size_t)x * ny + y) * nz + z;
                const double eta_te = use_smooth ? ws.te_smooth[i] : cell.Te;

                if (use_kappa) {
                    // Constant dimensionless friction, no Te feedback; 1/ne diverges
                    // toward the cavity/vacuum, so the explicit-diffusion stability
                    // cap is the one clamp this mode needs.
                    //
                    // The gate, when the case asks for one, is what keeps the mode
                    // in the rarefied cells it was introduced for instead of also
                    // draining the dense wall of the cavity. It multiplies the
                    // capped eta rather than the coefficient, so the stability wall
                    // is still a wall: the gate only ever lowers eta.
                    //
                    // Both the cap and the gate live in kappa_eta, which the ion
                    // drag reads too -- that is what makes the two forces cancel.
                    const double ne = std::max(cell.NP, params.dens_cutoff);
                    if (reject_limit)
                        maximum_requested_eta = std::max(maximum_requested_eta,
                            params.kappa_friction * params.kappa_B_ref / (Constants::c() * Constants::e() * ne));
                    cell.eta = kappa_eta(params, ne);
                    continue;
                }

                // The guard tests the temperature the formula below divides by,
                // not the cell's own Te: with smoothing on, those are different
                // numbers, and a cell whose raw Te sits under the threshold
                // while its smoothed neighbourhood is warm used to fall through
                // to base_eta -- an eta that belonged to neither branch.
                //
                // Under the guard the power law has no usable value, and the
                // value it is heading for is the ceiling, not base_eta. Sending
                // such a cell to base_eta made eta non-monotone in temperature:
                // it climbed to the ceiling as the cell cooled, then dropped by
                // the ceiling's whole factor the moment the temperature crossed
                // the guard, so the coldest cells in a run carried the lowest
                // resistivity (docs/audits/Code_Audit_2026-09-05.md, 3). Constant
                // resistivity is the other branch and keeps base_eta: with no
                // reference temperature there is no law to take the limit of.
                //
                // The guard is the model's own temperature floor, not a second
                // threshold of its own. It used to stand at 1e-2 K, a hundred
                // times the floor, so a cell between the two was cold enough for
                // the reconstruction to call it empty and warm enough for the
                // resistivity to take a power of it -- two different answers to
                // "how cold is empty" inside one model
                // (docs/audits/Code_Audit_2026-09-05.md, 3). Nothing above the floor
                // needs a guard of its own: where the law runs away, the ceiling
                // below catches it, and it is the same ceiling this branch
                // returns.
                if (temperature_scaling)
                    cell.eta = eta_te > min_electron_temperature ? base_eta * std::pow(Te_ref / eta_te, 1.5) : eta_ceil;
                else
                    cell.eta = base_eta;

                // For the reject policy, the low-temperature fallback must use
                // the DECLARED ceiling, before the stability wall has clipped it.
                double requested_eta = cell.eta;
                if (reject_limit && temperature_scaling && !(eta_te > min_electron_temperature))
                    requested_eta = base_eta * params.Spitzer_eta_ceil_mult;

                // Pin vacuum cells (and cells adjacent to a vacuum cell) to
                // reference state. finalize_electron_temperature_after_density_update
                // holds the same set at the end of the step, from the same
                // predicate, so the temperature this eta was computed from is
                // still the cell's temperature when the step closes.
                if (hold_reference && near_density_floor(grid, x, y, z)) {
                    cell.Te  = Te_ref;
                    cell.eta = base_eta;
                    requested_eta = base_eta;
                }

                if (cell.eta < eta_floor)
                    cell.eta = eta_floor;
                if (reject_limit)
                    maximum_requested_eta = std::max(maximum_requested_eta,
                        std::min(std::max(requested_eta, eta_floor), base_eta * params.Spitzer_eta_ceil_mult));
                if (cell.eta > eta_ceil)
                    cell.eta = eta_ceil;
            }
    check_limit(maximum_requested_eta);
}

void apply_electron_thermodynamics(Grid& grid, Config::Parameters& params, SolverWorkspace& ws)
{
    // Cold electrons carry no internal energy: Te is identically zero for the
    // whole run and there is nothing here to update. The energy the resistive
    // term takes out of the field is real and is accounted for -- as a running
    // total in calc_electric_field, reported as the W_eta column of energy.txt
    // -- but it does not become an electron temperature this closure does not
    // have.
    //
    // What stood here before was the local source terms alone: Joule heating
    // and adiabatic compression with neither transport nor conduction. Heat
    // then stayed in the cell that made it. Against a wall, where nothing flows
    // downstream, that accumulates over the whole run, and it did -- eleven
    // orders of magnitude in the planetary cases.
    //
    // Isothermal electrons hold Te fixed by definition; the field's resistive
    // loss stays in the same ledger as for cold ones.
    if (!params.electron_energy_evolves())
        return;

    constexpr double k_B           = Constants::k_B();
    constexpr double gamma_minus_1 = 2.0 / 3.0;
    constexpr double min_Te        = min_electron_temperature;
    const double     inv_h         = 1.0 / grid.step();
    const index_t    nx            = grid.size_x();
    const index_t    ny            = grid.size_y();
    const index_t    nz            = grid.size_z();
    const size_t     count         = static_cast<size_t>(nx) * ny * nz;

    auto idx = [ny, nz](index_t x, index_t y, index_t z) -> size_t {
        return (static_cast<size_t>(x) * ny + y) * nz + z;
    };

    ws.electron_energy.resize(count);
    ws.electron_energy_next.resize(count);
#pragma omp parallel for collapse(3)
    for (index_t x = 0; x < nx; ++x)
        for (index_t y = 0; y < ny; ++y)
            for (index_t z = 0; z < nz; ++z) {
                const Cell& cell = grid(x, y, z);
                ws.electron_energy[idx(x, y, z)] = 1.5 * k_B * cell.NP * cell.Te;
            }

    // Работа давления сопряжена с тем же градиентом, что в законе Ома.
    // Je=e*n_arith*UE, E_Pe=-ΔPe/(e*h*n*), поэтому скорость работы
    // Vp=n_arith*UE/n*. Суммирование по частям связывает Je·E_Pe и -Pe div Vp.
    // Массовый и тепловой потоки сохраняют прежние плотность и скорость.
    // div Vp нужен также в CFL, иначе расширение могло бы дать E_e<0.
    const auto pressure_velocity = [&](const Cell& right, const Cell& left, double velocity) {
        if (velocity == 0 || !thermodynamic_pressure_enabled(params)) return velocity;
        return velocity * (0.5 * right.NP + 0.5 * left.NP)
                        / electron_pressure_face_density(right, left, params);
    };

    // What the substeps have to hold below one is the factor the cell's own
    // energy is multiplied by in a single substep. Writing the update out, that
    // factor is
    //
    //   1 - dt/h * sum over outflow faces of (n_face / n_cell) * |u_face|
    //     - dt * (gamma - 1) * max(0, div Vp),
    //
    // and both subtracted terms were being understated. The transport term was
    // measured from the velocities alone, without the density ratio, and from
    // only the larger of the two faces on each axis. The ratio is not a detail:
    // the donor-cell flux carries the face density while the energy it removes
    // is divided by the cell's own, so at a density jump the two differ by the
    // jump itself, and the jump is exactly where a cavity front lives. A cell
    // whose neighbour is ten times denser was advanced with a factor several
    // times smaller than the one that had been measured for it, and both faces
    // of an axis can drain at once, which costs another factor of two. The
    // pressure work was not measured at all -- it was covered by the 0.45 margin
    // and hoped for.
    //
    // Below zero the energy went, the floor at the end of the substep caught it,
    // and the difference was energy invented in the one part of this model where
    // energy is a temperature. It is counted now rather than absorbed in silence.
    //
    // Cells the update skips are skipped here too. Their own factor never acts,
    // and their density ratio is unbounded, so counting them would let a cell at
    // the floor set the substep count for the whole grid.
    double max_courant = 0.0;
#pragma omp parallel for collapse(3) reduction(max : max_courant)
    for (index_t x = 1; x < nx - 1; ++x)
        for (index_t y = 1; y < ny - 1; ++y)
            for (index_t z = 1; z < nz - 1; ++z) {
                if (near_density_floor(grid, x, y, z))
                    continue;
                const CellStencil s {grid, x, y, z};
                const Cell&       c = s.c();
                // A face drains the cell when its velocity points out of it:
                // the lower face of an axis when the velocity is negative, the
                // upper face when it is positive. Each carries the mean density
                // of the two cells it separates, which is the density the flux
                // below is built from.
                const double drain_ne =
                    std::max(0.0, -c.UE.x) * 0.5 * (c.NP + s.xm().NP)
                    + std::max(0.0, s.xp().UE.x) * 0.5 * (c.NP + s.xp().NP)
                    + std::max(0.0, -c.UE.y) * 0.5 * (c.NP + s.ym().NP)
                    + std::max(0.0, s.yp().UE.y) * 0.5 * (c.NP + s.yp().NP)
                    + std::max(0.0, -c.UE.z) * 0.5 * (c.NP + s.zm().NP)
                    + std::max(0.0, s.zp().UE.z) * 0.5 * (c.NP + s.zp().NP);
                const double div_Ue = inv_h * (
                    (pressure_velocity(s.xp(), c, s.xp().UE.x) - pressure_velocity(c, s.xm(), c.UE.x))
                    + (pressure_velocity(s.yp(), c, s.yp().UE.y) - pressure_velocity(c, s.ym(), c.UE.y))
                    + (pressure_velocity(s.zp(), c, s.zp().UE.z) - pressure_velocity(c, s.zm(), c.UE.z)));
                const double drain  = inv_h * drain_ne / c.NP
                                     + gamma_minus_1 * std::max(0.0, div_Ue);
                max_courant = std::max(max_courant, params.tau * drain);
            }
    // 0.45 leaves the factor at 0.55 or above. The margin is no longer covering
    // a term that was left out of the measurement; it is there because Ue is
    // held fixed across the substeps while the density it is weighed against is
    // not, and because the resistive heat added below is a quantity of energy
    // rather than a rate and so cannot be bounded by a Courant number at all.
    const int    substeps = std::max(1, static_cast<int>(std::ceil(max_courant / 0.45)));
    const double dt       = params.tau / substeps;

    // The resistive heat is not recomputed here: calc_electric_field left it,
    // per cell, already integrated over the interval its E was in force, so it
    // is a quantity of energy and not a rate -- what the substeps divide is that
    // quantity, not a power multiplied by dt. Recomputing it was the defect: the
    // current came out of a different curl and a different quadrature than the
    // one the field's own loss was measured with, so the two disagreed by 7.4 %
    // and 1.3 % (docs/audits/Code_Audit_2026-09-05.md, 1.4). The buffer is empty only
    // before the first Ohm's-law call of a run, when the field has not yet given
    // anything up.
    const bool           has_heat     = ws.joule_energy.size() == count;
    const double         inv_substeps = 1.0 / substeps;
    std::vector<double>& heat         = ws.joule_energy;

    // Energy per cell is a density; the ledgers below are energies, so both are
    // multiplied by the cell volume before they join the run's totals.
    const double cell_volume  = grid.cell_volume();
    double       floor_input  = 0.0;

    for (int substep = 0; substep < substeps; ++substep) {
        ws.electron_energy_next = ws.electron_energy;

#pragma omp parallel for collapse(3) reduction(+ : floor_input)
        for (index_t x = 1; x < nx - 1; ++x)
            for (index_t y = 1; y < ny - 1; ++y)
                for (index_t z = 1; z < nz - 1; ++z) {
                    const CellStencil s {grid, x, y, z};
                    const Cell&       cell = s.c();
                    if (near_density_floor(grid, x, y, z))
                        continue;

                    auto specific_energy = [&](index_t i, index_t j, index_t k) {
                        const Cell& donor = grid(i, j, k);
                        return ws.electron_energy[idx(i, j, k)] / donor.NP;
                    };
                    auto face_flux = [&](double velocity,
                                         index_t li, index_t lj, index_t lk,
                                         index_t ri, index_t rj, index_t rk) {
                        // A stationary face transports no energy. Do not form
                        // e/n in an empty ghost donor before multiplying by zero.
                        if (velocity == 0.0)
                            return 0.0;
                        const double ne_face = 0.5 * (grid(li, lj, lk).NP + grid(ri, rj, rk).NP);
                        const double e_upwind = velocity >= 0.0 ? specific_energy(li, lj, lk)
                                                                : specific_energy(ri, rj, rk);
                        return ne_face * velocity * e_upwind;
                    };

                    const double fx_left  = face_flux(cell.UE.x, x - 1, y, z, x, y, z);
                    const double fx_right = face_flux(s.xp().UE.x, x, y, z, x + 1, y, z);
                    const double fy_left  = face_flux(cell.UE.y, x, y - 1, z, x, y, z);
                    const double fy_right = face_flux(s.yp().UE.y, x, y, z, x, y + 1, z);
                    const double fz_left  = face_flux(cell.UE.z, x, y, z - 1, x, y, z);
                    const double fz_right = face_flux(s.zp().UE.z, x, y, z, x, y, z + 1);
                    const double div_flux = inv_h * ((fx_right - fx_left) + (fy_right - fy_left)
                                                     + (fz_right - fz_left));
                    const double div_Ue = inv_h * (
                        (pressure_velocity(s.xp(), cell, s.xp().UE.x) - pressure_velocity(cell, s.xm(), cell.UE.x))
                        + (pressure_velocity(s.yp(), cell, s.yp().UE.y) - pressure_velocity(cell, s.ym(), cell.UE.y))
                        + (pressure_velocity(s.zp(), cell, s.zp().UE.z) - pressure_velocity(cell, s.zm(), cell.UE.z)));

                    const size_t centre = idx(x, y, z);
                    const double energy = ws.electron_energy[centre];
                    const double pressure_work = -gamma_minus_1 * energy * div_Ue;
                    // Already an energy, so it stands outside the dt factor; the
                    // substeps only split it into equal shares.
                    const double joule = has_heat ? heat[centre] * inv_substeps : 0.0;
                    const double minimum_energy = 1.5 * k_B * cell.NP * min_Te;
                    const double updated = energy + dt * (-div_flux + pressure_work) + joule;
                    // The substep bound preserves non-negative energy for
                    // non-negative inputs; it does not preserve this positive
                    // temperature floor. Expansion may cross that floor while
                    // energy remains positive. Record the added energy as a
                    // numerical source, separate from the physical equation.
                    if (updated < minimum_energy)
                        floor_input += (minimum_energy - updated) * cell_volume;
                    ws.electron_energy_next[centre] = std::max(updated, minimum_energy);
                }
        ws.electron_energy.swap(ws.electron_energy_next);
    }
    params.electron_energy_floor_input += floor_input;

    // Spent. Clearing it is what keeps the next call from paying a second time
    // for the same dissipation, and it also drops what the skipped cells were
    // owed -- the emptied ones and their neighbours, where heating is held back
    // on purpose, and the outermost plane, which the loop above never visits.
    // Dropping it is deliberate; leaving it uncounted was not. The field has
    // already given this energy up, so around every open cavity it is a standing
    // sink between the two ledgers, and its size is now a number the run reports
    // instead of something a reader has to infer from the gap.
    if (has_heat) {
        double dropped = 0.0;
#pragma omp parallel for collapse(3) reduction(+ : dropped)
        for (index_t x = 0; x < nx; ++x)
            for (index_t y = 0; y < ny; ++y)
                for (index_t z = 0; z < nz; ++z) {
                    const bool visited = x > 0 && x < nx - 1 && y > 0 && y < ny - 1 && z > 0
                                         && z < nz - 1 && !near_density_floor(grid, x, y, z);
                    if (!visited)
                        dropped += heat[idx(x, y, z)];
                }
        params.electron_heat_dropped += dropped * cell_volume;
        std::fill(heat.begin(), heat.end(), 0.0);
    }

#pragma omp parallel for collapse(3)
    for (index_t x = 0; x < nx; ++x)
        for (index_t y = 0; y < ny; ++y)
            for (index_t z = 0; z < nz; ++z) {
                Cell& cell = grid(x, y, z);
                // A cell with nothing in it has no temperature to rebuild, and
                // the quotient below would be zero over zero. The floor now
                // guarantees a density for every interior cell, but the
                // outermost plane is neither floored nor integrated: its density
                // is whatever the boundary conditions put there, including
                // nothing at all, and that plane's Te came out of this line as
                // not a number. It went unnoticed only because nothing
                // downstream reads it (docs/audits/Code_Audit_2026-09-05.md, 2.4).
                if (!cell.floored() && cell.NP > 0.0)
                    cell.Te = std::max(ws.electron_energy[idx(x, y, z)] / (1.5 * k_B * cell.NP), min_Te);
            }
}

void sync_electron_energy_after_conduction(const Grid& grid, const Config::Parameters& params,
                                           SolverWorkspace& ws)
{
    if (!params.electron_energy_evolves())
        return;
    constexpr double k_B = Constants::k_B();
    const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
    ws.electron_energy.resize(static_cast<size_t>(nx) * ny * nz);
#pragma omp parallel for collapse(3)
    for (index_t x = 0; x < nx; ++x)
        for (index_t y = 0; y < ny; ++y)
            for (index_t z = 0; z < nz; ++z) {
                const Cell& cell = grid(x, y, z);
                const size_t i = (static_cast<size_t>(x) * ny + y) * nz + z;
                ws.electron_energy[i] = 1.5 * k_B * cell.NP * cell.Te;
            }
}

void finalize_electron_temperature_after_density_update(Grid& grid, const Config::Parameters& params,
                                                        SolverWorkspace& ws)
{
    if (!params.electron_energy_evolves())
        return;
    constexpr double k_B    = Constants::k_B();
    constexpr double min_Te = min_electron_temperature;
    const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
    const size_t count = static_cast<size_t>(nx) * ny * nz;
    if (ws.electron_energy.size() != count)
        return;
#pragma omp parallel for collapse(3)
    for (index_t x = 0; x < nx; ++x)
        for (index_t y = 0; y < ny; ++y)
            for (index_t z = 0; z < nz; ++z) {
                Cell& cell = grid(x, y, z);
                const size_t i = (static_cast<size_t>(x) * ny + y) * nz + z;
                // The cells update_Spitzer_coefficients holds at the reference
                // temperature, held here too: at the density floor, or sharing a
                // face with a cell that is. Recognising only a cell's own floor
                // flag left the neighbours to be rebuilt from energy and the new
                // density, which undid the hold within the step that had already
                // computed their resistivity from it. The energy is rewritten to
                // match, so the hold costs the same here as it does for a floored
                // cell and the next step starts consistent.
                if (params.hold_rarefied_temperature() && near_density_floor(grid, x, y, z)) {
                    cell.Te = params.Spitzer_Te_ref;
                    ws.electron_energy[i] = 1.5 * k_B * cell.NP * cell.Te;
                } else if (cell.NP > 0.0) {
                    // The cell's own density, not max(NP, dens_cutoff). What
                    // this line does is hold the energy fixed and let the
                    // temperature follow the new density, and dividing by a
                    // density larger than the one that is there breaks exactly
                    // that. In the interior the substitution was a no-op even
                    // before -- the floor puts every interior cell at or above
                    // the cutoff -- so it only ever acted on the outermost
                    // plane, where it cooled the boundary by the ratio of the
                    // two densities on every single step.
                    cell.Te = std::max(ws.electron_energy[i] / (1.5 * k_B * cell.NP), min_Te);
                }
            }
}

} // namespace PIC
