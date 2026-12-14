#pragma once

#include "util/opic_fwd.h"
#include "config/constants.h"

#include <string>
#include <stdexcept>
#include <iosfwd>

namespace PIC {

enum class ParticlePushAlg { Direct = 0, Boris };
// Selects the particle shape used consistently for particle-to-grid
// deposition and grid-to-particle field gathering.  `Standard` is the
// historical CIC implementation; NGP and quadratic TSC are controls for
// particle-shape and hybrid particle/fluid cancellation errors.
enum class ScatterAlg { Standard = 0, Zigzag, Esirkepov, NGP, TSC, CompatibleQuadratic };
enum class GridThreshold { Min_Density = 0, Local_CFL };
enum class CFLSeverity { Ignore, Absorb, Stop };
enum class MagneticFieldAlg { FDTD = 0, PSTD };
// MidpointPredictorCorrector reuses the standing E for its predictor; it is
// intentionally kept as the control when comparing with the SSPRK3 stages.
enum class FieldTimeIntegrator { MidpointPredictorCorrector = 0, SSPRK3 };

// Which spatial form of Ohm's law the run uses. One choice rather than several
// booleans that must agree: the three values are the three operators that
// exist, and a case states which one it means instead of assembling it out of
// switches whose illegal combinations then have to be refused one by one.
// Parameters::ohm_law carries what each value does and which is production.
enum class OhmLaw { Standard = 0, AdjointA2, Pair };

// Closure choice is independent of the spatial Ohm operator. Legacy preserves
// the priority of old decks; explicit zero coefficients never select a fallback.
enum class ResistiveClosureKind { Legacy = 0, None, OhmicConstant, OhmicSpitzer, KappaFriction };
enum class RarefiedThermalProfile { Legacy = 0, Cold, ReferenceHold, NoReferenceHold };
enum class ResistiveStabilityPolicy { CapCurrent = 0, RejectOnExceed };

// Which of the solver's curls the grid filter is in force for. `All` is what
// the filter has meant since it was written and the only value to compute
// physics with. The two single-site values are an experiment rather than a
// setting: they answer what no run with `All` can, namely which link of the
// chain "structure in B -> force on the front" the m=4 mode arrives through.
// `Faraday` smooths E before curl(E) advances B; `Ohm` smooths B before
// curl(B) becomes the electron velocity and, at non-zero eta, the resistive
// term. Those last two move together on purpose -- the resistive damping has
// to act on the same discrete mode the solver propagates -- so on a cold run
// at zero resistivity the choice is between exactly two live sites.
enum class CurlFilterSites { All = 0, Faraday, Ohm };

class Config
{
  public:
    struct Parameters
    {
        Parameters();

        bool is_valid() const;

        // Derived step coefficients: the single source for solver prefactors.
        // Member functions (not the Config static wrappers) so that solver
        // code taking `const Parameters&` explicitly needs no global state.
        double inv_h() const noexcept { return 1.0 / h; }
        double h_2() const noexcept { return 0.5 * h; }
        double tau_2() const noexcept { return 0.5 * tau; }
        double tau_2h() const noexcept { return tau_2() / h; }
        // The step the FIELD is advanced with, which is the ion step only when
        // the field is not subcycled. Everything whose stability is set by the
        // field advance rather than by the particles -- the whistler CFL, the
        // explicit resistive diffusion -- has to be weighed against this one.
        double tau_field() const noexcept { return tau / field_substeps; }
        // The largest resistivity the explicit scheme can carry: the resistive
        // term diffuses B with D_m = eta*c^2/4pi, and the explicit update needs
        // D_m*tau/h^2 below about 1/6 -- taken here at 0.1. The step is the
        // field one, because the resistive term enters E and reaches B only
        // through Faraday.
        //
        // A member, so that everything which has to predict this wall reads the
        // same expression: the closure that clamps against it, the startup
        // report that warns when a case's own ceiling never binds, and the
        // config dump. The dump used to carry a copy of its own, and when
        // subcycling gave the closure the field step the copy kept the ion step
        // and printed a wall field_substeps times too low -- a wall a case would
        // then size a resistive remedy against.
        double resistive_stability_ceiling() const noexcept
        {
            return 0.1 * 4.0 * Constants::pi() * h * h / (Constants::c() * Constants::c() * tau_field());
        }

        // The two clamps of the Spitzer law, in the order it applies them: the
        // floor first, the ceiling second, and the ceiling never above the wall.
        // Stated once here so that the law, the dump and the startup warnings
        // cannot disagree about the eta a case resolves to.
        double spitzer_eta_floor() const noexcept { return resistivity * Spitzer_eta_floor_mult; }
        double spitzer_eta_ceil() const noexcept
        {
            const double declared = resistivity * Spitzer_eta_ceil_mult;
            const double wall     = resistive_stability_ceiling();
            return declared < wall ? declared : wall;
        }
        double ctau_2() const noexcept { return 0.5 * Constants::c() * tau; }
        double ctau_h() const noexcept { return Constants::c() * tau / h; }
        double ctau_2h() const noexcept { return 0.5 * ctau_h(); }
        double c_4pi_e_h() const noexcept { return Constants::c_4pi_e() / h; }

        // Whether the curl stencils differentiate a smoothed copy of the field
        // instead of the field. Both knobs have to say so: zero passes of a
        // strong kernel and any number of passes of a zero-strength one are
        // both the identity, and the solvers must take the untouched plain-Yee
        // path in either case rather than copy the field to no purpose.
        bool curl_grid_filter_active() const noexcept
        {
            return curl_grid_filter_strength != 0.0 && curl_grid_filter_passes > 0;
        }

        // Whether the legacy friction closure stands in for the Spitzer eta(Te)
        // model. Three call sites need this answer -- the closure that fills
        // cell.eta, the ion-side drag, and the run banner -- and each used to
        // re-derive it, which is one edit away from a run whose banner and whose
        // physics disagree. Both numbers have to be positive because only their
        // product means anything: eta = kappa*B_ref/(c*e*ne), so a zero in
        // either factor is a closure with no strength at all. A case built on
        // the groups/ pipeline cannot trip that second condition -- sim_core.lua
        // sends B_ref from the ambient field and refuses an unmagnetized case --
        // but a script writing pic_parameters directly still can, and this is
        // where saying so once covers all three.
        bool kappa_mode() const noexcept
        {
            return kappa_closure() && kappa_friction > 0.0 && kappa_B_ref > 0.0;
        }

        bool kappa_closure() const noexcept
        {
            return resistive_closure_kind == ResistiveClosureKind::KappaFriction
                || (resistive_closure_kind == ResistiveClosureKind::Legacy
                    && kappa_friction > 0.0 && kappa_B_ref > 0.0);
        }
        ResistiveClosureKind resolved_resistive_closure() const noexcept
        {
            if (resistive_closure_kind != ResistiveClosureKind::Legacy) return resistive_closure_kind;
            if (kappa_closure()) return ResistiveClosureKind::KappaFriction;
            // Preserve the temperature/hold family even when its amplitude is zero.
            return !cold_electrons_enabled && Spitzer_Te_ref > 0.0
                ? ResistiveClosureKind::OhmicSpitzer : ResistiveClosureKind::OhmicConstant;
        }
        // Whether Te is a state variable the electron energy equation advances:
        // not for cold electrons (Te = 0) nor for isothermal ones (Te fixed).
        bool electron_energy_evolves() const noexcept
        {
            return !cold_electrons_enabled && isothermal_Te == 0.0;
        }
        const char* electron_model_name() const noexcept
        {
            return cold_electrons_enabled ? "cold" : isothermal_Te > 0.0 ? "isothermal" : "thermal";
        }
        bool eta_temperature_scaling() const noexcept
        {
            return !cold_electrons_enabled
                && resolved_resistive_closure() == ResistiveClosureKind::OhmicSpitzer;
        }
        bool ohmic_bulk_reaction() const noexcept
        {
            const auto kind = resolved_resistive_closure();
            return kind == ResistiveClosureKind::OhmicConstant || kind == ResistiveClosureKind::OhmicSpitzer;
        }
        bool hold_rarefied_temperature() const noexcept
        {
            return !cold_electrons_enabled
                && (rarefied_thermal_profile == RarefiedThermalProfile::ReferenceHold
                    || (rarefied_thermal_profile == RarefiedThermalProfile::Legacy && Spitzer_Te_ref > 0.0));
        }
        const char* resolved_resistive_closure_name() const noexcept;
        std::string resistive_configuration_summary() const;
        void validate_resistive_configuration() const;
        bool same_resistive_configuration(const Parameters& other) const noexcept;

        ResistiveClosureKind resistive_closure_kind = ResistiveClosureKind::Legacy;
        RarefiedThermalProfile rarefied_thermal_profile = RarefiedThermalProfile::Legacy;
        ResistiveStabilityPolicy resistive_stability_policy = ResistiveStabilityPolicy::CapCurrent;
        // Expectations belong to the final case and never enable any mechanism.
        std::string expected_electrons;
        std::string expected_resistive_closure;
        std::string expected_hypercorrection;
        // Internal run guard, deliberately not exposed as a writable Lua field.
        bool resistive_configuration_locked = false;
        bool resistive_configuration_started = false;

        // ...and, once it is on at all, which curls it reaches. Each solver
        // asks the question that belongs to it rather than reading the site
        // selector itself, so that a value added later cannot leave one call
        // site behind. Every site is on under the default CurlFilterSites::All.
        bool curl_grid_filter_in_faraday() const noexcept
        {
            return curl_grid_filter_active() && curl_grid_filter_sites != CurlFilterSites::Ohm;
        }
        bool curl_grid_filter_in_ohm() const noexcept
        {
            return curl_grid_filter_active() && curl_grid_filter_sites != CurlFilterSites::Faraday;
        }

        // ...and whether each smoothing pass is followed by its compensation
        // sweep, which restores the response at the scales the front lives on
        // while leaving the cell-scale null exactly where it was. Asked as a
        // question here for the same reason as the sites: the flag alone means
        // nothing when the filter is off.
        bool curl_grid_filter_compensate() const noexcept
        {
            return curl_grid_filter_active() && curl_grid_filter_compensated;
        }

        // Which parts of the Ohm operator each call site needs, asked of the
        // one choice rather than of separate flags. `ohm_law` is the setting; a
        // solver asks the question that belongs to it. Only the two implemented
        // non-standard laws enter this path; unknown enum values are rejected
        // by validate_ohm_edge_adjoint_parameters before a field calculation.
        //
        // The adjoint path is BOTH non-Standard laws, since Pair is AdjointA2
        // with one further symmetry; the pair midpoint is Pair alone.
        bool ohm_edge_adjoint() const noexcept
        {
            return ohm_law == OhmLaw::AdjointA2 || ohm_law == OhmLaw::Pair;
        }
        bool ohm_pair_midpoint() const noexcept { return ohm_law == OhmLaw::Pair; }

        // The default Pair2 particle operator needs this basis and its mass.
        // Explicit NGP/TSC selections retain the historical control operators.
        // Resolve before logging, configuration locks and checkpoint identity.
        void resolve_particle_operator()
        {
            if (ohm_pair_midpoint() && scatter_alg == ScatterAlg::Standard
                && ohm_experimental_interpolation_order == 2
                && !ohm_experimental_spectral_correction && !ohm_experimental_compatible_curl)
                scatter_alg = ScatterAlg::CompatibleQuadratic;
            if (scatter_alg == ScatterAlg::CompatibleQuadratic && use_filtering)
                throw std::invalid_argument("CompatibleQuadratic requires unfiltered deposited sources; a boundary-compatible mass filter is not implemented");
        }


        std::string cfg_script_name;
        double  h = 0.0;               // spatial step
        double  tau = 0.0;             // time step (the ION step; see field_substeps)
        FieldTimeIntegrator field_time_integrator = FieldTimeIntegrator::MidpointPredictorCorrector;
        bool save_divb_diagnostics = false; // Native staggered-grid divergence; opt-in diagnostic only.
        bool save_energy_budget = false; // Per-step particle work and accepted-field energy ledger; diagnostic only.
        // The background deposited again after rigid turns about the cloud
        // axis, written beside its z planes (save_group_grids in
        // core/grid_moments.cpp); diagnostic only. The axis is in cm.
        bool   save_observer_turns  = false;
        double observer_turn_axis_x = 0.0;
        double observer_turn_axis_y = 0.0;
        // Particles within the first radius of the axis are turned; within the
        // second every written node reads turned particles alone (config.cpp).
        double observer_turn_kept_radius() const noexcept;
        double observer_turn_full_radius() const noexcept;
        int     field_substeps = 1;    // How many times B and E are advanced inside one
                                        // ion step. The FDTD curl carries the whistler
                                        // branch, whose frequency grows as k^2, so the
                                        // stability limit of the field advance falls as
                                        // h^2*n/B: in a rarefied, strongly magnetised cell
                                        // it can sit an order of magnitude below anything
                                        // the ions ask for. Cutting tau to match makes the
                                        // particle push -- which is where the run spends
                                        // its time -- pay for a limit that belongs to the
                                        // grid. With N substeps the field is advanced N
                                        // times by tau/N with the ion moments held fixed,
                                        // E recomputed from Ohm's law between substeps,
                                        // and the whistler limit applies to tau/N. Holding
                                        // the moments fixed is legitimate for exactly the
                                        // reason the substep is needed: at tau/N the ions
                                        // have not moved. 1 (default) is the scheme as it
                                        // was before subcycling existed, term for term.
        double  dens_cutoff = 0.0;     // minimum possible value of grid NP (density cutoff value).
                                        // Zero is "not stated", not a floor of zero: is_valid()
                                        // refuses it outright, in both threshold modes, because the
                                        // Alfven-speed floor vanishes wherever the field does and
                                        // needs this as its lower bound (config.cpp, is_valid).
                                        // Every case therefore names it; there is no default floor
                                        // to fall back on.
        bool    use_filtering = false;
        index_t time_steps = 0;      // time steps number
        index_t save_time_steps = 0; // save time steps number

        index_t grid_size_x = 0;
        index_t grid_size_y = 0;
        index_t grid_size_z = 0;

        index_t total_particles_num = 0;

        unsigned long long random_seed = 42; // Seed for the mt19937_64 RNG (utility.h).
                                        // Fixed default keeps runs reproducible by default;
                                        // must be set (from Lua) before the first rnd() call
                                        // to take effect -- engines seed lazily per thread.

        bool save_all_particles = false;
        bool save_particle_diagnostics = true;
        bool save_raw_grid_debug = false;
        bool save_whole_grid = false;
        bool save_grid_x_plains = false;
        bool save_grid_y_plains = false;
        bool save_grid_z_plains = false;

        // Which levels of an enabled direction to write: -1 is every level (the
        // whole volume, sliced), a level index is that one plane and nothing
        // else. The analysis reads a single slice through the beam, so a long
        // series names it here -- writing the other few hundred levels only to
        // delete them again costs the run more than the rest of the save step.
        int save_grid_x_plain_index = -1;
        int save_grid_y_plain_index = -1;
        int save_grid_z_plain_index = -1;

        std::string os_name;
        index_t process_num = 1;
        index_t process_rank = 0;

        index_t current_time_step = 0;

        // The six numbers the output is divided by, and nothing else. Each is the
        // case's own choice of unit for its diagnostics, so the engine may print
        // them and normalize by them but may not read physics out of them: the two
        // deck libraries already disagree about L_scale, which is the background
        // ion inertial length in one and the cell size in the other. A check that
        // needs a physical length has to be stated where that length is known by
        // name, in the deck library, not here (docs/audits/Code_Audit_2026-09-05.md, 3).
        double L_scale = 1.0;
        double T_scale = 1.0;
        double U_scale = 1.0;
        double N_scale = 1.0;
        double E_scale = 1.0;
        double B_scale = 1.0;

        ParticlePushAlg particle_push_alg = ParticlePushAlg::Direct;
        ScatterAlg      scatter_alg = ScatterAlg::Standard;
        GridThreshold   grid_threshold = GridThreshold::Min_Density;
        double          electron_thermal_diffusivity = 0.0; // chi_e [cm^2/s], isotropic; 0 leaves conduction out.
        double          resistivity = 0.0;
        double          resistive_dissipation = 0.0; // [erg] Running total of the
                                        // energy the resistive term of Ohm's law has taken out of
                                        // the magnetic field since the run began, accumulated in
                                        // calc_electric_field as sum(eta*|j|^2)*h^3*tau over faces
                                        // and steps. Written by the solver, read only by the
                                        // diagnostics, where it becomes the W_eta column of
                                        // energy.txt; nothing in the physics reads it back.
                                        // With thermal electrons the same energy also appears as a
                                        // rise in Te -- literally the same, cell by cell, since the
                                        // face powers summed here are also the ones handed to the
                                        // energy equation through SolverWorkspace::joule_energy --
                                        // so the two are one joule counted in two ledgers and must
                                        // not be added together. With cold electrons this is the
                                        // only place it is counted at all: the closure has no
                                        // electron temperature to put it in.
                                        // Two things to know before comparing it against the other
                                        // energy columns. It covers the interior only: the field
                                        // solver skips the outermost cell layer, whose E comes from
                                        // the boundary conditions, while diag.lua sums its columns
                                        // over the whole box. And it counts one channel of the
                                        // magnetic-energy budget, not all of them -- E is also
                                        // forced to zero on faces whose field is held rather than
                                        // advanced (field_is_held: a body's cells always, floored
                                        // cells while freeze_empty_cell_field is on), which moves
                                        // magnetic energy without passing through here.
                                        // Per-run, not per-process: simulate() zeroes it.
        // Signed change of full raw-grid magnetic energy due ONLY to the
        // hyper-resistive B corrector: sum h^3*(B_after^2-B_before^2)/(8*pi).
        // Negative is removal; positive must remain visible, not be clamped.
        // This is not eta*j^2 heat, and excludes subsequent boundary B copies.
        // Grid is replicated in MPI: do not sum this counter across ranks.
        // Per-run (reset by simulate), diagnostic-only, read-only from Lua.
        double          hyper_magnetic_energy_change = 0.0;
        double          electron_energy_floor_input = 0.0; // [erg] Running total of the
                                        // energy the temperature floor of the electron energy
                                        // equation has had to invent: the amount by which the
                                        // floor lifted a cell whose transport step landed below
                                        // it, summed over cells, substeps and steps
                                        // (apply_electron_thermodynamics). It is a source out of
                                        // nothing, so a healthy run leaves it at exactly zero and
                                        // any other value is a defect report, not a diagnostic.
                                        // It was invisible before the substep count learned to
                                        // account for the density ratio across a face
                                        // (docs/audits/Code_Audit_2026-09-05.md, 2.4).
                                        // Per-run, not per-process: simulate() zeroes it.
        double          electron_heat_dropped = 0.0; // [erg] Running total of the resistive
                                        // heat the field gave up and the energy equation never
                                        // delivered, because the cell it was owed to is one the
                                        // transport step does not visit -- a cell at the density
                                        // floor, a face-neighbour of one, or the outermost layer.
                                        // Unlike the total above this one is expected to be
                                        // nonzero whenever a cavity is open; what it is for is to
                                        // say how much, since it is energy that leaves the field's
                                        // ledger without entering the electrons'.
                                        // Per-run, not per-process: simulate() zeroes it.
        double          Spitzer_Te_ref = 0.0; // Reference temperature (K) at which resistivity is defined.
                                        // eta(Te) = resistivity * (Spitzer_Te_ref / Te)^1.5
                                        // Set to 0 to disable Spitzer scaling (constant resistivity).
        double          hyper_resistivity = 0.0; // eta4 [s*cm^2]: induction filter
                                        // dB/dt = -(eta4*c^2/4pi)*Lap^2(B), applied after the
                                        // B corrector (apply_hyper_resistivity). Damping ~ k^4
                                        // selectively removes grid-scale (2h) modes (m=4 seed,
                                        // checkerboard). NOT a term in Ohm's law E: pushing
                                        // particles with it injects unphysical forces where shot
                                        // noise reseeds grid modes. 0 disables the filter.
        int             Spitzer_Te_smooth_passes = 0; // Number of 3-tap binomial
                                        // ([1,2,1]/4) smoothing passes applied to Te before it
                                        // enters eta(Te) in update_Spitzer_coefficients. A single
                                        // pass exactly cancels a period-2h checkerboard in Te
                                        // while barely touching structure spanning several cells
                                        // (e.g. the compressed front). The real cell.Te is left
                                        // untouched -- only the value fed to the eta formula is
                                        // filtered. 0 disables filtering (eta uses raw cell.Te,
                                        // as before); only takes effect when Spitzer_Te_ref > 0.
        double          Spitzer_eta_floor_mult = 1e-3; // eta_floor = base_eta * this.
                                        // Where Te > Spitzer_Te_ref (compression heating at the
                                        // front/shell) the adaptive formula gives eta BELOW
                                        // base_eta -- measured at Ma=20.3 to be as low as ~0.5x
                                        // base_eta right in the shell where the m=4 mode grows,
                                        // while the cold cavity core independently sits at the
                                        // opposite extreme (eta_ceil, ~2.5x base_eta). Raising
                                        // this to 1.0 pins the front/shell's eta at base_eta
                                        // (like Spitzer_Te_ref=0) while leaving the cold cavity's
                                        // physically-adaptive ceiling untouched -- a targeted
                                        // alternative to freezing eta(Te) everywhere.
                                        // Default 1e-3 reproduces the original permissive floor.
        double          Spitzer_eta_ceil_mult = 2.5; // eta_ceil = min(base_eta * this, eta_stab).
                                        // Only one of the ceiling's two guards: eta_stab, the
                                        // explicit-diffusion wall D = 0.1 computed from h and tau
                                        // in update_Spitzer_coefficients, always applies. Raising
                                        // this multiplier therefore buys nothing by itself once
                                        // base_eta * mult exceeds eta_stab; its use is the paired
                                        // move with a smaller tau (eta_stab ~ 1/tau), which is how
                                        // a resistive floor gets room above the compressed shell
                                        // at Ma = 20.3. Default 2.5 reproduces the previously
                                        // hard-coded cap chosen at Ma=20 parameters (D0 ~ 0.04).
        double          kappa_friction = 0.0; // Dimensionless ion-electron friction
                                        // coefficient, legacy-Fortran-style ("xappa"). When > 0
                                        // (and kappa_B_ref > 0) it REPLACES the Spitzer eta(Te)
                                        // model: E_res = kappa*(B_ref/c)*(Ui-Ue), implemented as
                                        // a per-cell resistivity
                                        //     eta = kappa * kappa_B_ref / (c * e * ne)
                                        // (since Ui-Ue = j/(e*ne) and E_res = eta*j). Unlike the
                                        // Spitzer model this eta has NO Te feedback and scales as
                                        // 1/ne: weak in the dense shell/core, strong in rarefied
                                        // regions -- the legacy code's fielde divides its resistive term
                                        // curl(H)/n by local density. The same per-face eta sets the
                                        // heat calc_electric_field hands to the electrons, which
                                        // reproduces the legacy code's temp2 friction heating
                                        // 0.5*tau*xappa*|Ui-Ue|^2. Additionally every ion feels
                                        // the reaction drag du/dt = kappa*Omega_ci*(Ue-u)
                                        // (apply_kappa_ion_friction, the move_ions channel) --
                                        // the ion-side half of the same interspecies friction,
                                        // which standard hybrid formulations drop.
                                        // 0 disables all three channels (default).
        double          kappa_B_ref = 0.0; // [G] Reference field B0 for kappa_friction --
                                        // the legacy code's field unit h0 (the uniform background field,
                                        // i.e. |B0| for this problem). Must be > 0 for the kappa
                                        // mode to engage. Not a knob of its own: only the product
                                        // kappa_friction*kappa_B_ref enters any formula here, so a case
                                        // does not state it -- groups/sim_core.lua sends the ambient
                                        // field, and the two agree by construction rather than by the
                                        // author remembering to copy one into the other.
        bool            kappa_vacuum_gate = false; // Confine the kappa closure to the
                                        // rarefied cells it was introduced for. The mode damps the
                                        // grid whistler equally at every density -- gamma/omega =
                                        // kappa*B_ref/B, ne cancels exactly -- but its cost
                                        // eta*j^2 = kappa*B_ref*j^2/(c*e*ne) cancels with nothing
                                        // and lands wherever j is largest, which is the wall of the
                                        // cavity: the magnetic piston the beam has to be pushed
                                        // back by. Measured on the KI-1 super-jet case, 39% of the
                                        // plume's initial energy left through that term, 69-80% of
                                        // it in cells DENSER than the background, and the plume
                                        // reversed instead of forming a jet.
                                        //
                                        // The gate is the smooth factor of Amano, Higashimori &
                                        // Shirakawa 2014 (JCP 275, 364), which switches their
                                        // vacuum resistivity on by density the same way:
                                        //     0.5 * (1 - tanh((ne - 3*n0) / n0)),  n0 = dens_cutoff
                                        // Smooth rather than a threshold because a discontinuous
                                        // eta is a discontinuous E, which Faraday reads as a source
                                        // on the rim of the cavity. Centred at 3*n0 rather than on
                                        // n0 itself: grid_threshold writes exactly dens_cutoff into
                                        // a floored cell, so a gate centred there would halve eta
                                        // in precisely the emptied cells the closure is for. 3*n0
                                        // is the narrowest Amano-shaped transition that still
                                        // leaves a floored cell above 0.98 of its ungated eta; on
                                        // KI-1 it takes the resistive drain to 12-26% of what it
                                        // was, 19% at the peak of the dissipation rate.
                                        //
                                        // What it costs, measured 2026-08-26 on case 12 of
                                        // 07_ZAKHAROV_COLLIMATED_FLOWS: the damping ratio is not
                                        // gamma/omega = kappa*B_ref/B once the gate is on, it is
                                        // that times the gate, and the gate is a factor standing
                                        // OUTSIDE anything kappa can reach. Its transition band,
                                        // 3*n0 to about 10*n0, is not empty space -- on a cavity
                                        // problem it is the cavity WALL, between an interior at the
                                        // floor and a background twenty floors above it, and that
                                        // is where the field is compressed. There the gate is 1e-6
                                        // and the closure is simply absent: a cell at ten floors
                                        // went 2589 -> 6405 G in four steps under kappa = 8, whose
                                        // ungated ceiling would have been 2400 G, while the floored
                                        // cells the gate protects sat flat at 250 G for a hundred
                                        // steps. So the gate is safe only where the wall's field
                                        // stays well under kappa*B_ref on its own; on a case whose
                                        // whole subject is a magnetic piston it is not, and eta ~
                                        // 1/ne is left to do the job it was already doing -- weaker
                                        // in dense plasma by the factor the physics asks for,
                                        // rather than by eleven orders.
                                        //
                                        // Applied to BOTH channels of the closure -- cell.eta here
                                        // and the ion drag of apply_kappa_ion_friction -- because
                                        // those two cancel in the ion momentum equation (see that
                                        // function). Gating one alone would leave every ion a net
                                        // force that no friction produces.
                                        // false reproduces every run made before this flag existed.
        bool            isotropic_curl_enabled = false; // Transversely-smoothed
                                        // (Cole-Karkkainen-style) curl stencils in the field
                                        // solver: every first difference D_a is replaced by
                                        // D_a*(1 + g*(d2_b + d2_c)), g = 1/24, where d2 are the
                                        // second differences in the two transverse axes. Applied
                                        // consistently to curl(E) (Faraday) and curl(B) (Ampere Ue
                                        // and the resistive Ohm term), it cancels the leading
                                        // O(h^2*k^4) ANISOTROPIC term of the discrete curl-curl
                                        // operator -- the suspected driver of the m=4 square mode
                                        // on sharp fronts. The isotropic part of the h^2 dispersion
                                        // error remains, and so does a divergence: this said
                                        // div(curl)=0 was kept exactly until 2026-09-07, and it is
                                        // not. The two differences that would cancel in the
                                        // divergence are smoothed over different pairs of axes and
                                        // do not cancel; the induction step leaves B with a
                                        // divergence that grows with g and that nothing removes
                                        // (openpic_tests, isotropic_curl.plain_divergence).
                                        // Default false reproduces the classic 2-point Yee curl
                                        // bit-for-bit.
        double          isotropic_curl_weight = 1.0 / 24.0; // The g above. Only
                                        // 1/24 cancels the anisotropic term; every other value
                                        // leaves a known residue and is there to be scanned, which
                                        // is how one tells a solver-anisotropy effect (varies with
                                        // g) from one that does not. Negative g doubles the
                                        // anisotropy instead of cancelling it -- the control that
                                        // makes the scan two-sided. Read only when
                                        // isotropic_curl_enabled is true; g = 0 is that flag off.
        // WHICH SPATIAL FORM OF OHM'S LAW THE RUN USES -- one choice, not a set
        // of switches that have to agree with each other.
        //
        //   Standard    the production operator every completed series before
        //               2026-09 ran: the motional term reads B through a
        //               two-point average along ONE axis. That single direction
        //               is what leaves an order-h^2 remainder with a four-fold
        //               angular symmetry, which is the m=4 seed the causal study
        //               traced (docs/q4/Q4_Causal_Analysis_2026-09-10.md, sec. 4-5).
        //   AdjointA2   mutually adjoint face/edge transfers, so that
        //               sum((Jdep-Jcurl)*E) is zero before boundary callbacks.
        //               A spatial work identity, not a full time-discrete
        //               energy guarantee.
        //   Pair        AdjointA2 plus the symmetric pair midpoint: the two
        //               coupled current components read one shared density and
        //               magnetic field at the midpoint between them, so their
        //               work on each other cancels in exact arithmetic.
        //               Floating-point evaluation leaves roundoff in the sum.
        //               This is the candidate series 40 measured.
        //
        // Standard remains the default production operator. The other two are
        // causal experiments under test; neither may be made the default until
        // the spatial convergence of series 41 says which one a refined grid
        // agrees with.
        OhmLaw          ohm_law = OhmLaw::Standard;

        // EXPERIMENTAL Ohm variants retained with their controls for
        // reproducibility; see the experimental block in state_schema.lua.
        // Order 4 supports AdjointA2 and the fourth-order midpoint Pair transfer.
        // Density splitting is only an A2 variant and excludes order 4.
        // The face-B pass below is the reverse: a
        // variant of Standard's face average, refused under AdjointA2 and Pair.
        //
        // Order of the paired face/edge interpolation, not of the Yee curl.
        // Order 4 has negative weights; on the sharp initial condition of
        // series 39 the A2 variant multiplied initial electric m=4 by 11.14.
        // Pair+order4 instead reconstructs one shared B/n at each pair midpoint
        // to fourth order, with symmetric lower-order coefficient fallback
        // where the cubic footprint/density is inadmissible. Default is order2.
        // 10 is reserved for the periodic compatible-curl experiment.
        int             ohm_experimental_interpolation_order = 2;
        // Symmetric face-density normalization around the paired A2 stencil.
        // Evaluated in initial and frozen late-profile controls; a benefit
        // over the full cavity evolution has not been established.
        bool            ohm_experimental_density_split = false;
        // Pair order 2: B in the shared pair coefficient also takes the two
        // neighbouring edges along its own axis, weights 1/6, 2/3, 1/6. With
        // q=1/3 the second-order transport error becomes isotropic for any
        // direction of B (symbol: docs/paper/check_pair2_3d_error.py). Whistler
        // dispersion about a uniform field is unchanged. Not yet run on a case.
        bool            ohm_pair_axial_isotropy = false;
        // Experimental full-W congruence Q* Pair4 Q. Ordinary Yee curls remain.
        // Periodic bits select independent interior tiles; other axes use
        // zero embedding/restriction on a doubled FFT tile.
        bool            ohm_experimental_spectral_correction = false;
        // Periodic all-live C=P_Y C10 with its exact adjoint and Pair10.
        // Experimental spatial operator; the legacy time-energy ledger is
        // not a diagnostic for this modified curl.
        bool            ohm_experimental_compatible_curl = false;
        int             ohm_spectral_periodic_axes = 0; // x=1, y=2, z=4
        bool            ohm_face_B_isotropic_enabled = false; // A transverse pass
                                        // over the magnetic field that the motional term of Ohm's
                                        // law needs at a face. That field is carried there by a
                                        // two-point average along ONE axis, and a two-point average
                                        // leaves, at order h^2, one eighth of the second derivative
                                        // along that same axis and nothing along the others. For an
                                        // axially symmetric field such a one-sided remainder
                                        // carries a two-fold angular component, which the outer
                                        // curl turns into the four-fold one -- the square mode.
                                        // With this flag the face value gets a second, three-point
                                        // pass with weights 1/8, 3/4, 1/8 at spacing h across the
                                        // interpolation direction (for every face, along the face's
                                        // own axis). The remainder then becomes one eighth of the
                                        // plane Laplacian for smooth fields. This removes the
                                        // leading directional error of that interpolation, not
                                        // anisotropy of the full PIC scheme. Its weights are
                                        // positive, so the face
                                        // value never leaves the range of its neighbours. On a
                                        // frozen front profile this removes 66 percent of the
                                        // four-fold component of the motional term on the working
                                        // grid and matches, to within a third of a percent, what
                                        // substituting the exact continuous field would give.
                                        // Default false reproduces every run made before this flag
                                        // existed.
        double          curl_grid_filter_strength = 0.0; // How blind the curl stencils
                                        // are to cell-scale structure. Before any difference is
                                        // taken, the field is smoothed along each axis with the
                                        // (1,2,1)/4 kernel blended into the identity at this
                                        // weight s -- f + (s/4)*(f[-1] - 2f + f[+1]) -- so the
                                        // response along one axis is 1 - s*sin^2(k*h/2): unity for
                                        // the scales the physics lives on and, at s = 1, exactly
                                        // zero for a corrugation of period 2h. The difference
                                        // itself stays the ordinary neighbour difference, because
                                        // the neighbour difference of a smoothed field IS the
                                        // two-cell centred difference a collocated code takes,
                                        //   (f[j+1]-f[j-1])/2 = ((f[j+1]-f[j]) + (f[j]-f[j-1]))/2,
                                        // and that is the one thing separating Hybrid-VPIC, where
                                        // the m=4 front mode has no seed to feed on, from the two
                                        // codes on a Yee grid, where it does. Copying the hybrid's
                                        // two-cell difference outright is not open to us: on a
                                        // staggered grid it lands where B sits rather than where E
                                        // does. The kernel here is symmetric, so nothing moves off
                                        // its Yee position.
                                        // The field itself is NOT touched -- the smoothed copy
                                        // exists only inside the curl. That is the difference from
                                        // hyper_resistivity, which damps B and pays for its
                                        // suppression with magnetic energy: nothing is removed
                                        // from B here, only the operator's view of it changes.
                                        // Hybrid-VPIC carries about three times MORE cell-scale
                                        // content in B than we do and still does not grow the mode.
                                        // 0 (default) reproduces the plain Yee curl bit-for-bit.
                                        // Legal range [0, 1]: above 1 the grid-scale response goes
                                        // negative, which inverts that scale instead of removing it.
        int             curl_grid_filter_passes = 1; // How many times that smoothing is
                                        // applied, making the response along one axis
                                        // [1 - s*sin^2(k*h/2)]^passes. Read only when the strength
                                        // is non-zero. A second pass roughly halves the grid-scale
                                        // response again and costs the m=4 wavelength about 1.3%;
                                        // beyond two the stencil grows wider than the density jump
                                        // is thick, and the filter would start reshaping the front
                                        // rather than only hiding the grid from the operator.
        CurlFilterSites curl_grid_filter_sites = CurlFilterSites::All; // Which curls
                                        // the two knobs above are in force for; see the enum. Read
                                        // only when the filter is active, and All -- every curl, the
                                        // operator as originally written -- is what physics runs use.
        bool            curl_grid_filter_compensated = false; // Whether each pass is
                                        // followed by a sweep of the same kernel at the opposite
                                        // weight -- the compensation stencil (-1, 6, -1)/4 -- making
                                        // the response per pass 1 - s^2*sin^4(k*h/2) instead of
                                        // 1 - s*sin^2(k*h/2). The cell-scale null is untouched at
                                        // s = 1 while a 8h wave keeps 0.979 of its amplitude instead
                                        // of 0.854, so the front is reshaped far less for the same
                                        // suppression. Off by default only because the runs that
                                        // established the suppression were made without it.
        bool            cold_electrons_enabled = true; // Electron model: cold (no resistivity/heat)
                                        // vs. thermodynamic (Spitzer resistivity, kappa conduction).
        double          isothermal_Te = 0.0; // [K] > 0: isothermal electrons, as Hybrid-VPIC's
                                        // eos_gamma = 1: Te is this value in every cell for the whole
                                        // run, so p_e = n k_B Te; no energy equation, no Joule heating.
        bool            freeze_empty_cell_field = true; // What Ohm's law does in a cell
                                        // whose density is the floor's rather than the plasma's.
                                        // True: E is zeroed on every face such a cell touches, so
                                        // by Faraday its magnetic field is frozen. False: Ohm's law
                                        // runs there as anywhere else, on the floored density,
                                        // which is what Amano, Higashimori & Shirakawa (JCP 275,
                                        // 2014; arXiv:1406.6613) put in place of a switch -- their
                                        // Eq. 25 applies the floor at the point of division, so it
                                        // bounds the electron velocity instead of switching the
                                        // field off. Which is right depends on what the emptied
                                        // region IS: freezing is correct only where there is no
                                        // plasma to compute, and a cavity swept out by a piston is
                                        // not that -- it is rarefied plasma whose field should be
                                        // free to be expelled. The cost of freezing it is a rim,
                                        // one cell thick, across which E jumps to zero; Faraday
                                        // turns that jump into dB/dt ~ c*E/h, which carries no tau
                                        // and so cannot be helped by a shorter step.
                                        // True is the default because it is what every run before
                                        // 2026-08-22 did, and those runs must stay reproducible.
                                        // A body's own cells are frozen either way: that is
                                        // Cell::solid(), which this flag does not reach.
        CFLSeverity      CFL_severity = CFLSeverity::Stop;
        MagneticFieldAlg magnetic_field_alg = MagneticFieldAlg::FDTD;
        int             verbosity_level = 1; // Profiling/diagnostic output level:
                                        // 0 = silent (no timing output)
                                        // 1 = throttled progress with ETA and throughput
                                        // 2 = progress + intermediate timers (detailed profiling)

        // Setter methods for Lua configuration (called from main.lua before sim_core).
        // Each parameter can be set individually without touching others.
        //
        // None of them validates, on purpose. The Lua binding also exposes these
        // fields directly, so a deck can write any of them without going through
        // a setter, and a guard here would be a check that holds on one route and
        // not on the other -- which is worse than no check, because it reads as
        // one. The checking is done once, in is_valid(), which every configuration
        // passes whichever route it took (docs/audits/Code_Audit_2026-09-05.md, 3).
        //
        // Every one of them is reachable, and that is the rule the list is kept
        // to: each appears in the pic_config table (bind_to_lua.cpp), which is
        // what a case calls if it does not write the field. Two more stood here
        // until 2026-09-08 -- for the kappa reference field and its density gate
        // -- which were in no table and called from nowhere. They are gone rather
        // than bound, because the deck library sets both by writing the field
        // (groups/sim_core.lua) and a second route to a parameter is only worth
        // its existence if something takes it.
        void set_Spitzer_eta_floor_mult(double val) { Spitzer_eta_floor_mult = val; }
        void set_Spitzer_eta_ceil_mult(double val) { Spitzer_eta_ceil_mult = val; }
        void set_Spitzer_Te_ref(double val) { Spitzer_Te_ref = val; }
        void set_isotropic_curl_enabled(bool val) { isotropic_curl_enabled = val; }
        void set_isotropic_curl_weight(double val) { isotropic_curl_weight = val; }
        void set_ohm_face_B_isotropic_enabled(bool val) { ohm_face_B_isotropic_enabled = val; }
        void set_ohm_law(OhmLaw val) { ohm_law = val; }
        void set_ohm_experimental_interpolation_order(int val) { ohm_experimental_interpolation_order = val; }
        void set_ohm_experimental_density_split(bool val) { ohm_experimental_density_split = val; }
        void set_ohm_pair_axial_isotropy(bool val) { ohm_pair_axial_isotropy = val; }
        void set_ohm_experimental_spectral_correction(bool val) { ohm_experimental_spectral_correction = val; }
        void set_ohm_experimental_compatible_curl(bool val) { ohm_experimental_compatible_curl = val; }
        void set_ohm_spectral_periodic_axes(int val) { ohm_spectral_periodic_axes = val; }
        void set_curl_grid_filter_strength(double val) { curl_grid_filter_strength = val; }
        void set_curl_grid_filter_passes(int val) { curl_grid_filter_passes = val; }
        void set_curl_grid_filter_sites(CurlFilterSites val) { curl_grid_filter_sites = val; }
        void set_curl_grid_filter_compensated(bool val) { curl_grid_filter_compensated = val; }
        void set_cold_electrons_enabled(bool val) { cold_electrons_enabled = val; }
        void set_kappa_friction(double val) { kappa_friction = val; }
        void set_resistivity(double val) { resistivity = val; }
        void set_verbosity_level(int val) { verbosity_level = val; }
        void set_field_substeps(int val) { field_substeps = val; }
    };

    static const std::string& cfg_script_name() { return params.cfg_script_name; }

    static double tau() noexcept { return params.tau; }
    static int    field_substeps() noexcept { return params.field_substeps; }
    static double tau_field() noexcept { return params.tau_field(); }
    static double h() noexcept { return params.h; }
    static double inv_h() noexcept { return params.inv_h(); }
    static double h_2() noexcept { return params.h_2(); }
    static double dens_cutoff() { return params.dens_cutoff; }
    static void   set_use_filtering(bool use_filtering) { params.use_filtering = use_filtering; }
    static bool   use_filtering() { return params.use_filtering; }

    static double tau_2() noexcept { return params.tau_2(); }
    static double tau_2h() noexcept { return params.tau_2h(); }
    static double ctau_2() noexcept { return params.ctau_2(); }
    static double ctau_h() noexcept { return params.ctau_h(); }
    static double ctau_2h() noexcept { return params.ctau_2h(); }
    static double c_4pi_e_h() noexcept { return params.c_4pi_e_h(); }

    static index_t grid_size_x() noexcept { return params.grid_size_x; }
    static index_t grid_size_y() noexcept { return params.grid_size_y; }
    static index_t grid_size_z() noexcept { return params.grid_size_z; }

    static index_t total_particles_num() { return params.total_particles_num; }

    static unsigned long long random_seed() noexcept { return params.random_seed; }

    static bool save_all_particles() { return params.save_all_particles; }
    static bool save_particle_diagnostics() { return params.save_particle_diagnostics; }
    static bool save_raw_grid_debug() { return params.save_raw_grid_debug; }
    static bool save_whole_grid() { return params.save_whole_grid; }
    static bool save_grid_x_plains() { return params.save_grid_x_plains; }
    static bool save_grid_y_plains() { return params.save_grid_y_plains; }
    static bool save_grid_z_plains() { return params.save_grid_z_plains; }
    static int  save_grid_x_plain_index() { return params.save_grid_x_plain_index; }
    static int  save_grid_y_plain_index() { return params.save_grid_y_plain_index; }
    static int  save_grid_z_plain_index() { return params.save_grid_z_plain_index; }

    static std::string os_name() { return params.os_name; }
    static index_t process_num() { return params.process_num; }
    static index_t process_rank() { return params.process_rank; }

    static index_t time_steps() { return params.time_steps; }           // time steps number
    static index_t save_time_steps() { return params.save_time_steps; } // save time steps number
    static index_t current_time_step() { return params.current_time_step; }
    static void    set_current_time_step(index_t time_step) { params.current_time_step = time_step; }
    static bool    is_on_save_step();
    // True on the steps the source filter runs. One function rather than the
    // test written out where it is needed: the group grids are a decomposition
    // of the main one, and if the two sites disagree about which steps are
    // filtered then the group densities stop summing to the density the solver
    // used, on exactly those steps and nowhere else.
    static bool    is_on_filter_step();
    static void    set_os_name();

    // Read-only from here. A case sets these -- and the step, and the density
    // cutoff above -- by assigning the field of Parameters that the Lua binding
    // exposes; there is no setter to go through, and the positivity every one of
    // them needs is checked in Parameters::is_valid(), which every configuration
    // passes whichever way it arrived.
    static double L_scale() { return params.L_scale; }
    static double T_scale() { return params.T_scale; }
    static double U_scale() { return params.U_scale; }
    static double N_scale() { return params.N_scale; }
    static double E_scale() { return params.E_scale; }
    static double B_scale() { return params.B_scale; }

    static void            set_particle_push_alg(ParticlePushAlg alg) { params.particle_push_alg = alg; }
    static ParticlePushAlg particle_push_alg() { return params.particle_push_alg; }

    static void       set_scatter_alg(ScatterAlg alg) { params.scatter_alg = alg; }
    static ScatterAlg scatter_alg() { return params.scatter_alg; }

    static void          set_grid_threshold(GridThreshold gt) { params.grid_threshold = gt; }
    static GridThreshold grid_threshold() { return params.grid_threshold; }

    static void        set_CFL_severity(CFLSeverity CFL_severity) { params.CFL_severity = CFL_severity; }
    static CFLSeverity CFL_severity() { return params.CFL_severity; }

    static void             set_magnetic_field_alg(MagneticFieldAlg alg) { params.magnetic_field_alg = alg; }
    static MagneticFieldAlg magnetic_field_alg() { return params.magnetic_field_alg; }

    static bool   isotropic_curl_enabled() { return params.isotropic_curl_enabled; }
    static double isotropic_curl_weight() noexcept { return params.isotropic_curl_weight; }
    static bool   ohm_face_B_isotropic_enabled() noexcept { return params.ohm_face_B_isotropic_enabled; }
    static double curl_grid_filter_strength() noexcept { return params.curl_grid_filter_strength; }
    static int    curl_grid_filter_passes() noexcept { return params.curl_grid_filter_passes; }
    static CurlFilterSites curl_grid_filter_sites() noexcept { return params.curl_grid_filter_sites; }
    static bool curl_grid_filter_compensated() noexcept { return params.curl_grid_filter_compensated; }
    static bool   cold_electrons_enabled() { return params.cold_electrons_enabled; }

    // No setter: Lua writes Parameters::electron_thermal_diffusivity directly
    // (bind_to_lua), and 0.0 is a legal value (disables the heat solver).
    static double electron_thermal_diffusivity() noexcept { return params.electron_thermal_diffusivity; }

    // Read by the heat solver to learn whether the electron closure is holding
    // the cells at and beside the density floor at this temperature: where it
    // does, conduction must not exchange heat with them (see near_density_floor).
    static double Spitzer_Te_ref() noexcept { return params.Spitzer_Te_ref; }

    static double hyper_resistivity() noexcept { return params.hyper_resistivity; }

    static Parameters& parameters() { return params; }

    static void to_stream(std::ostream& os);
    // The physical constants of the build. They do not depend on the case, so
    // the console leaves them out and only opic_config.txt records them.
    static void constants_to_stream(std::ostream& os);

    // The trace log. Opened on first use rather than at load time, so that the
    // file name can carry the MPI rank -- see config.cpp for why that matters.
    static std::ofstream& logger();
    // A resumed run (io/checkpoint.h) continues the trace of the run it
    // resumes instead of truncating it. Takes effect only before the first
    // logger() call, which is why main() sets it before the script runs.
    static void set_logger_append(bool append);

    // The tag every per-process output file carries. In replicated-grid MPI mode
    // each rank runs the whole program, so a file named without it is written by
    // all of them at once: truncated N times if opened for writing, spliced line
    // by line with no way to tell whose is whose if opened for appending
    // (docs/audits/Code_Audit_2026-09-05.md, 3). Empty on rank 0, which keeps the plain
    // names a serial run and every analysis script already expect.
    static std::string rank_suffix()
    {
        return params.process_rank == 0 ? std::string() : "_rank" + std::to_string(params.process_rank);
    }

  private:
    static Parameters params;
};

std::ostream& operator<<(std::ostream& out, const Config::Parameters& params);

} // namespace PIC
