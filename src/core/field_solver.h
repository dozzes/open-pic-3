#pragma once

#include "config/config.h"
#include "core/solver_workspace.h"
#include "core/hall_spectral_correction.h"
#include "grid/grid.h"

#include <cmath>
#include <functional>
#include <limits>

namespace PIC {

// True when a cell's field is HELD rather than advanced: no face it touches is
// given an E, so Faraday leaves the B inside it exactly where it was. Written
// down here, once, because the field solver is not the only reader -- the
// whistler-margin monitor has to leave the same cells out, and a cell whose
// field is held cannot go unstable however thin its margin looks.
//
// Zeroing the faces is enough only while the held-cell mask has not changed
// since E was computed. The plain induction step reads the mask as well because
// density scatter can change it before the closing half-step. The smoothed and
// transversely smoothed curls reach one cell further, the hyper-resistive
// corrector once read B directly, and the spectral curl has no stencil at all --
// every mode of the box reaches every cell, so what it returns inside a body is
// a sum over the whole domain. Until 2026-09-07 all four moved the field inside
// a body while this comment said none of them could. Each now applies the rule
// below at its own stencil (both FDTD branches of
// calc_magnetic_field_half_time, build_curl_source, apply_hyper_resistivity,
// and the apply loop of calc_magnetic_field_pstd_half_time through
// driven_components), which is what
// makes the sentence above true of the solver rather than of one branch of it.
//
// Two different things arrive here and the difference is the whole point.
//
//   solid()   -- the cell is a body, not plasma. The hybrid equations have
//                nothing to say inside a planet, and holding the field is what
//                makes the body an inner boundary carrying its own dipole.
//                This is load-bearing and has no flag: it is always held.
//
//   floored() -- the threshold sweep had to assign this cell a density because
//                the plasma in it fell below the floor. Whether that means the
//                field should be held is a modelling choice, not a fact, and
//                freeze_empty_cell_field is where a case makes it; see the
//                parameter in config/config.h for the two answers and what
//                each costs.
inline bool field_is_held(const Cell& cell, const Config::Parameters& params)
{
    return cell.solid() || (cell.floored() && params.freeze_empty_cell_field);
}

// How far in k the selected curl reaches, as a factor on the whistler step
// limit below.
//
// The historical reference uses k = pi/h (docs/q4/M4_Math_Foundations.md,
// section 2). The factor below compares squared-wavevector envelopes:
// sum K_Yee,a^2 <= 12/h^2 and sum k_a^2 <= 3*pi^2/h^2. It is retained as a
// conservative spectral-envelope convention, not the exact frequency ratio
// of the implemented solvers. PSTD replaces only Faraday; Ampere remains Yee.
// For a uniform 1-D parallel Hall mode the mixed pair therefore has frequency
// c*B0*k*K_Yee/(4*pi*e*n0), not c*B0*k^2/(4*pi*e*n0). Its ratio to Yee at
// Nyquist is pi/2, not pi^2/4. Neither envelope proves stability of a
// nonuniform, masked or boundary-coupled calculation.
// The numerical convention below is unchanged.
//
// The FDTD value stays exactly as it stands, and it is worth being exact about
// where it stands. pi^2/h^2 lies between the two symbols: at the assumed k the
// step gives omega*tau = pi/sqrt(3) ~ 1.81 against the leapfrog bound of 2,
// but measured against the difference operator's own symbol it gives 2.20 --
// ten percent past that bound, and at the corner mode alone. It is also the
// reference used by existing decks. For MidpointPredictorCorrector this is
// not a sharp stability threshold: its centred update still amplifies imaginary
// modes at fourth order in their phase advance (advance_magnetic_field_piece).
// SSPRK3 instead has |omega*dt_piece| <= sqrt(3) on the imaginary axis, with
// dt_piece = tau_field/2. This historical reference is retained identically for
// both choices so switching integrators does not also change the experiment's
// timestep; it is not a proof of stability for nonlinear or boundary modes.
// PSTD's reference step retains the envelope factor below so that this
// clarification does not change the timesteps of existing comparisons.
//
// sim/lib/groups/physics.lua applies the same factor to CFL_tau_loc, which is
// what sets the step and the substep count; this one is what the margin
// reported every step is measured against, and the two have to be the same
// number or the log contradicts the run.
inline double whistler_curl_reach(MagneticFieldAlg alg)
{
    constexpr double pstd_over_fdtd = 4.0 / (Constants::pi() * Constants::pi());
    return alg == MagneticFieldAlg::PSTD ? pstd_over_fdtd : 1.0;
}

// The step the whistler branch leaves a single cell, written with that cell's
// own density and field: tau_w = 4 h^2 n e / (sqrt(3) c B), times the factor
// above. It is CFL_tau_loc of the parameter log evaluated per cell instead of
// at the run's reference pair; n is the grid's NP and the charge is one, that
// being the electron density Ohm's law divides by. A cell with no field has no
// whistler branch and no limit.
inline double whistler_tau_limit(double NP, double B, const Config::Parameters& params)
{
    if (!(B > 0.0))
        return std::numeric_limits<double>::infinity();
    // Q* K Q can increase the spatial operator norm. This conservative factor
    // is an analytic global bound, not a local nonlinear stability guarantee.
    const double correction = params.ohm_experimental_spectral_correction ? hall_spectral_correction_norm_squared_bound
                              : params.ohm_experimental_compatible_curl   ? Constants::pi() * Constants::pi() / 4.0
                                                                          : 1.0;
    return whistler_curl_reach(params.magnetic_field_alg) / correction * 4.0 * params.h * params.h * NP * Constants::e()
           / (std::sqrt(3.0) * Constants::c() * B);
}

// A face carries the equations only if both cells sharing it do. Ohm's law
// leaves E, and with it UE, at exactly zero on every other face. This is one
// rule and not a test written out at each site, because everything that reads a
// face has to agree about which faces mean anything: the electron velocity, the
// electric field, the dissipation ledger, and the ion friction that drags a
// particle towards the electrons of the faces around it.
inline bool face_has_plasma(const Cell& a, const Cell& b, const Config::Parameters& params)
{
    return !field_is_held(a, params) && !field_is_held(b, params);
}

// Electromagnetic field solver on the Yee (C-grid) stencil.
// All functions take the run parameters explicitly: they depend on global
// state only through the caller-supplied Parameters.

// All three curls below take the workspace because curl_grid_filter_strength
// makes them differentiate a smoothed copy of the field rather than the field
// itself, and that copy needs somewhere to live that is neither the grid nor a
// fresh allocation per step (see build_curl_source in core/filters.h).

// Both Faraday functions take dt_fraction, the share of the half step this one
// application of Faraday's law advances B by. A predictor-corrector piece makes
// two calls, at half its own fraction and then at all of it; SSPRK3 makes three
// full-fraction Euler stages combined with the starting B. The fraction is 1
// for a piece covering a whole half step and 1/field_substeps when subcycled. Passing it
// per call rather than reading field_substeps here keeps the solver ignorant of
// how the caller divides the step, which is the only thing that makes a test
// able to ask for a third of a half step.

// One application of Faraday's law, finite-difference curl (production).
void calc_magnetic_field_half_time(Grid&                     grid,
                                   const Config::Parameters& params,
                                   SolverWorkspace&          workspace,
                                   double                    dt_fraction = 1.0);

// The same with a spectral (FFT) curl. Experimental: non-periodic
// boundaries make it unusable for production physics (see PSTD status in the
// User Guide); kept for method development.
void calc_magnetic_field_pstd_half_time(Grid&                     grid,
                                        const Config::Parameters& params,
                                        SolverWorkspace&          workspace,
                                        double                    dt_fraction = 1.0);

// Electron velocity from Ampere's law: Ue = Ui - (c/4*pi*e)*curl(B)/n.
void calc_electrons_velocity(Grid& grid, const Config::Parameters& params, SolverWorkspace& workspace);

// Generalised Ohm's law: E = -(Ue x B)/c - grad(Pe)/(e*ne) + eta*(c/4pi)*curl(B).
// Takes params by non-const reference because it is the one solver that writes
// back: the resistive term is where field energy is dissipated, so this is the
// only place that can count it, and the total goes into
// Parameters::resistive_dissipation.
//
// With thermal electrons it also writes that same energy, cell by cell, into
// SolverWorkspace::joule_energy, which apply_electron_thermodynamics then spends
// as Joule heat. Handing the number over rather than letting the energy equation
// build a current of its own is what makes the electrons' gain equal the field's
// loss exactly; the two used to be assembled from different curls and by
// different quadratures (docs/audits/Code_Audit_2026-09-05.md, 1.4).
//
// dissipation_dt is the quadrature weight of this E in physical time: the
// piece duration for the predictor-corrector's middle field, and the duration
// times the Butcher weight for each SSPRK3 stage. It weights the dissipated
// power before it is added to that total and to the deposit.
// E is an algebraic function of the field, not a time integral, so nothing else
// in the function depends on it; only the caller knows how many times it is
// about to be called within a step, and so only the caller can divide the step
// between the calls.
void calc_electric_field(Grid& grid, Config::Parameters& params, SolverWorkspace& workspace, double dissipation_dt);

// Which field the caller has to sweep its boundary conditions over between the
// stages of one induction piece. The piece belongs to the solver while the
// sweeps are the case's own Lua callbacks, so they are handed in from outside --
// as a single callback taking this, and not as three separate ones, because the
// order the three run in is part of the scheme and belongs with the scheme.
enum class FieldStage { MagneticField, ElectronVelocity, ElectricField };

// One piece B(t) -> B(t + dt), with fixed ion moments, Te and eta.
// field_time_integrator selects:
//
// MidpointPredictorCorrector: the existing explicit predictor to the middle
// using the E standing on the grid, fresh Ohm's law there, and a full advance
// from the saved B using that middle field. E is reused between pieces; this
// is not standard explicit midpoint unless the caller refreshed the starting
// E. Even fresh explicit midpoint has |R(i theta)|^2 = 1 + theta^4/4, so this
// baseline is retained for comparisons, not as a stable whistler integrator.
//
// SSPRK3: three fresh evaluations of -c curl E(B), combined by the Shu-Osher
// SSPRK(3,3) formula. Its linear polynomial is R(z)=1+z+z^2/2+z^3/6, stable on
// the imaginary axis for |theta| <= sqrt(3). This bounds the frozen uniform
// linear problem only; boundaries, nonlinear evolution and dissipation still
// need their own checks. Its numerical damping is not physical Joule heat.
//
// dt_fraction is the share of a half step; dissipation_dt is the duration of
// this piece, apportioned internally to Ohm's law with the integrator's weights
// (1 for the midpoint corrector; 1/6, 1/6, 2/3 for SSPRK3). Other calls, such as
// the particle push field, use zero. Boundary callbacks are made after each
// accepted B stage and after its electron velocity and electric field. SSPRK3
// additionally synchronizes the initial B before its first RHS evaluation.
void advance_magnetic_field_piece(Grid&                                  grid,
                                  Config::Parameters&                    params,
                                  SolverWorkspace&                       workspace,
                                  double                                 dt_fraction,
                                  double                                 dissipation_dt,
                                  const std::function<void(FieldStage)>& sync);

} // namespace PIC
