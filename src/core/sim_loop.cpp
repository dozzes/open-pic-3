#include "core/simulate.h"
#include "config/config.h"
#include "core/benchmark_timings.h"
#include "core/electron_model.h"
#include "core/field_energy_budget.h"
#include "core/field_stage_diagnostics.h"
#include "core/filters.h"
#include "core/heat_solver.h"
#include "core/magnetic_diagnostics.h"
#include "core/ohm_edge_adjoint.h"
#include "core/particle_energy_budget.h"
#include "core/run_diagnostics.h"
#include "io/checkpoint.h"
#include "io/io_utilities.h"
#include "io/save_grid.h"
#include "io/save_particles.h"
#include "lua/call_lua_function.h"
#include "mpi/mpi_runtime.h"
#include "particles/particle_groups.h"
#include "particles/particles.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <stdexcept>
#include <optional>
#include <string>
#include <vector>

#include <fmt/core.h>
#include <omp.h>

namespace PIC {

namespace {

#ifdef OPENPIC_BENCHMARK_TIMINGS
const char* benchmark_scatter_name(ScatterAlg algorithm)
{
    if (algorithm == ScatterAlg::NGP)
        return "NGP";
    if (algorithm == ScatterAlg::CompatibleQuadratic)
        return "CompatibleQuadratic";
    if (algorithm == ScatterAlg::TSC)
        return "TSC";
    return "Standard";
}
#endif

// The schedule the particle loops of particle_mover.cpp will run under, for the
// log. A build option fixes it at compile time; otherwise it is the runtime
// schedule, set either by OMP_SCHEDULE or by the thread-count rule in simulate.
std::string particle_schedule_description([[maybe_unused]] bool schedule_given)
{
#if defined(OPENPIC_PARTICLE_AUTO_SCHEDULE)
    omp_sched_t kind  = omp_sched_static;
    int         chunk = 0;
    omp_get_schedule(&kind, &chunk);
    // The top bit is the monotonic modifier, not a kind.
    const char* name = "other";
    switch (static_cast<unsigned>(kind) & 0x7FFFFFFFu) {
        case omp_sched_static:
            name = "static";
            break;
        case omp_sched_dynamic:
            name = "dynamic";
            break;
        case omp_sched_guided:
            name = "guided";
            break;
        case omp_sched_auto:
            name = "auto";
            break;
        default:
            break;
    }
    return fmt::format("{}{} (from {})",
                       name,
                       chunk > 0 ? fmt::format(",{}", chunk) : std::string(),
                       schedule_given ? "OMP_SCHEDULE" : "the thread-count rule");
#elif defined(OPENPIC_PARTICLE_STATIC_SCHEDULE)
    return "static (fixed at build time)";
#else
    return "guided (fixed at build time)";
#endif
}

// Locks the resistive configuration for the run (a non-legacy closure may not
// be switched mid-run) and restores the previous state on every exit path.
class ResistiveConfigurationLock
{
  public:
    explicit ResistiveConfigurationLock(Config::Parameters& params)
        : params_(params)
        , locked_(params.resistive_configuration_locked)
        , started_(params.resistive_configuration_started)
    {
        params.resistive_configuration_started = true;
        params.resistive_configuration_locked  = params.resistive_closure_kind != ResistiveClosureKind::Legacy;
    }
    ~ResistiveConfigurationLock()
    {
        params_.resistive_configuration_locked  = locked_;
        params_.resistive_configuration_started = started_;
    }
    ResistiveConfigurationLock(const ResistiveConfigurationLock&)            = delete;
    ResistiveConfigurationLock& operator=(const ResistiveConfigurationLock&) = delete;

  private:
    Config::Parameters& params_;
    bool                locked_;
    bool                started_;
};

// Cold electrons have no internal energy: Te is zero and nothing later writes
// it. The field initialisation fills Te from the closure's reference
// temperature, which must stay the anchor of the Spitzer law but not act as a
// real temperature. Isothermal electrons take their one temperature here, and
// nothing later writes it either.
void set_uniform_electron_temperature(Grid& grid, double Te)
{
    const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
#pragma omp parallel for collapse(3)
    for (index_t x = 0; x < nx; ++x)
        for (index_t y = 0; y < ny; ++y)
            for (index_t z = 0; z < nz; ++z)
                grid(x, y, z).Te = Te;
}

// Retain the accepted energy at the start of this ion step. The thermal
// update below keeps its own end-of-step energy in SolverWorkspace; neither
// buffer is changed by the temporary particle-push fields.
void capture_electron_energy(const Grid& grid, std::vector<double>& energy)
{
    const index_t count = grid.raw_size();
    energy.resize(count);
#pragma omp parallel for
    for (index_t i = 0; i < count; ++i) {
        const Cell& cell = grid.raw_get_unchecked(i);
        energy[i]        = 1.5 * Constants::k_B() * cell.NP * cell.Te;
    }
}

// Spend one accepted magnetic half-step's heat immediately. Its support and
// dropped-heat accounting are exactly those of the thermal solver: interior
// cells not at or adjacent to a density floor. The source is nonnegative and
// already integrated in time by Ohm's law. No extra time factor belongs here.
// Return false for zero heat so no redundant temperature/boundary write is
// needed. The thermal endpoint field refresh is deliberately unconditional.
bool consume_accepted_joule_heat(Grid& grid, Config::Parameters& params, SolverWorkspace& ws)
{
    if (!params.electron_energy_evolves() || ws.joule_energy.size() != grid.raw_size())
        return false;
    bool nonzero = false;
    for (double heat : ws.joule_energy) {
        if (!std::isfinite(heat) || heat < 0.0)
            throw std::runtime_error("accepted Joule heat must be finite and nonnegative");
        nonzero = nonzero || heat != 0.0;
    }
    if (!nonzero)
        return false;

    const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
    const auto    idx = [ny, nz](index_t i, index_t j, index_t k) {
        return (static_cast<size_t>(i) * ny + j) * nz + k;
    };
    // Refuse invalid live recipients before changing either state or ledgers;
    // a thrown exception cannot safely escape an OpenMP worker.
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                if (ws.joule_energy[idx(i, j, k)] == 0.0 || near_density_floor(grid, i, j, k))
                    continue;
                const Cell&  cell     = grid(i, j, k);
                const double capacity = 1.5 * Constants::k_B() * cell.NP;
                const double energy   = capacity * cell.Te;
                const double heated   = energy + ws.joule_energy[idx(i, j, k)];
                if (!std::isfinite(cell.NP) || cell.NP <= 0.0 || !std::isfinite(cell.Te) || cell.Te < 0.0
                    || !(capacity > 0.0) || !std::isfinite(heated) || !std::isfinite(heated / capacity))
                    throw std::runtime_error("accepted Joule heat needs finite positive recipient density and energy");
            }
    // grid.Te is the accepted temperature at the CURRENT density, including
    // any native reference hold. In particular, Step 8 has already rebuilt it
    // from e_R and the newly deposited density before the second heat deposit.
    capture_electron_energy(grid, ws.electron_energy);
    double dropped = 0.0, floor_input = 0.0;
#pragma omp parallel for collapse(3) reduction(+ : dropped, floor_input)
    for (index_t i = 0; i < nx; ++i)
        for (index_t j = 0; j < ny; ++j)
            for (index_t k = 0; k < nz; ++k) {
                const size_t n        = idx(i, j, k);
                const double heat     = ws.joule_energy[n];
                const bool   eligible = i > 0 && i < nx - 1 && j > 0 && j < ny - 1 && k > 0 && k < nz - 1
                                        && !near_density_floor(grid, i, j, k);
                if (!eligible) {
                    dropped += heat;
                    continue;
                }
                if (heat == 0.0)
                    continue;
                Cell&        cell    = grid(i, j, k);
                const double minimum = 1.5 * Constants::k_B() * cell.NP * min_electron_temperature;
                const double updated = ws.electron_energy[n] + heat;
                floor_input += std::max(minimum - updated, 0.0);
                ws.electron_energy[n] = std::max(updated, minimum);
                cell.Te               = ws.electron_energy[n] / (1.5 * Constants::k_B() * cell.NP);
            }
    params.electron_energy_floor_input += floor_input * grid.cell_volume();
    params.electron_heat_dropped += dropped * grid.cell_volume();
    std::fill(ws.joule_energy.begin(), ws.joule_energy.end(), 0.0);
    return true;
}

// Pressure belongs to the push time, independently of which trial density
// is currently on the grid: p_mid = (e_L + e_R) / 3. Both energies include the
// accepted FIRST-half Joule heat; they bracket only thermal transport. The
// second-half heat is added after the particle push. Using the accepted
// Te_end instead would multiply this pressure by n_trial / n_start as well
// as putting the energy at the wrong time. Rebuild eta after this call so
// temperature-dependent closures use the same temporary state as Ohm.
void set_push_midpoint_temperature(Grid&                      grid,
                                   const std::vector<double>& energy_start,
                                   const std::vector<double>& energy_end)
{
    const index_t count = grid.raw_size();
    if (energy_start.size() != count || energy_end.size() != count)
        throw std::logic_error("particle-push temperature needs both endpoint electron energies");
#pragma omp parallel for
    for (index_t i = 0; i < count; ++i) {
        Cell& cell = grid.raw_get_unchecked(i);
        if (cell.NP > 0.0)
            cell.Te = std::max((energy_start[i] + energy_end[i]) / (3.0 * Constants::k_B() * cell.NP),
                               min_electron_temperature);
    }
}

// E, Ue, eta and Te kept while a field is built for one use from other moments:
// the push field from the centred ones at step 6, the frame's field from those at
// the step's end at step 11. Whole storage, boundary layers included, so putting
// them back needs no boundary hook.
void hold_electron_fields(const Grid& grid, SolverWorkspace& workspace)
{
    const index_t n = grid.raw_size();
    workspace.held_E.resize(n);
    workspace.held_UE.resize(n);
    workspace.held_eta.resize(n);
    workspace.held_Te.resize(n);
#pragma omp parallel for
    for (index_t i = 0; i < n; ++i) {
        const Cell& cell      = grid.raw_get_unchecked(i);
        workspace.held_E[i]   = cell.E;
        workspace.held_UE[i]  = cell.UE;
        workspace.held_eta[i] = cell.eta;
        workspace.held_Te[i]  = cell.Te;
    }
}

// Te back as soon as the borrowed field stands: the Spitzer update writes it in
// held cells, and nothing but that field is meant to change.
void restore_held_Te(Grid& grid, const SolverWorkspace& workspace)
{
    const index_t n = grid.raw_size();
#pragma omp parallel for
    for (index_t i = 0; i < n; ++i)
        grid.raw_get_unchecked(i).Te = workspace.held_Te[i];
}

// E, Ue and eta back once the borrowed field has been used: after the push at
// step 7, after the frame at step 11.
void restore_held_fields(Grid& grid, const SolverWorkspace& workspace)
{
    const index_t n = grid.raw_size();
#pragma omp parallel for
    for (index_t i = 0; i < n; ++i) {
        Cell& cell = grid.raw_get_unchecked(i);
        cell.E     = workspace.held_E[i];
        cell.UE    = workspace.held_UE[i];
        cell.eta   = workspace.held_eta[i];
    }
}

// Each electron quantity is computed on the interior and then completed by its
// Lua boundary hook; the two always go together. The fields built here drive
// no induction, so Ohm's law gets a zero Joule interval.
void update_eta(Grid& grid, const Config::Parameters& params, SolverWorkspace& workspace)
{
    update_Spitzer_coefficients(grid, params, workspace);
    set_boundary_conditions("on_set_boundary_eta");
}

void update_electron_velocity(Grid& grid, const Config::Parameters& params, SolverWorkspace& workspace)
{
    calc_electrons_velocity(grid, params, workspace);
    set_boundary_conditions("on_set_boundary_UE");
}

void update_electric_field(Grid& grid, Config::Parameters& params, SolverWorkspace& workspace)
{
    calc_electric_field(grid, params, workspace, 0.0);
    set_boundary_conditions("on_set_boundary_EF");
}

// eta, Ue and E rebuilt in that order from the moments and Te now on the grid.
void rebuild_ohm_fields(Grid& grid, Config::Parameters& params, SolverWorkspace& workspace)
{
    update_eta(grid, params, workspace);
    update_electron_velocity(grid, params, workspace);
    update_electric_field(grid, params, workspace);
}

void save_frame(Grid& grid, Particles& particles)
{
    // Particles are rank-distributed in MPI mode and there is no gather step.
    if (!Mpi::enabled() && Config::save_particle_diagnostics())
        save_particles(grid, particles);
    if (Mpi::is_root())
        save_grid(grid, grid, ParticleGroups::all_particles_name);
}

} // namespace

/*
The simulation cycle, as physics. The calls are in simulate() under matching
`--- STEP n ---` markers.

A step takes the run from n to n+1 and pushes the ions once, at n+1/2: the
positions drift half a step, the velocities take the whole step in the field
there, and the positions drift the other half. B is advanced across the push in
two halves and E comes from Ohm's law in between, built from ion moments that
stand at the push too. At the step's end B, positions, velocities and moments
all stand at n+1, which is what a checkpoint holds.

  1  Inflow injected; R: n -> n+1/2 on V at n. B: n -> n+1/2, Faraday's law
     in field_substeps time-centred pieces.
  2  Ue from the ion moments (at n) and curl B.
  3  eta at n, then the electron sources including integrated eta*J^2 heat
     set aside by induction (none when cold). This matches the bookkeeping,
     but need not equal the actual finite magnetic-energy loss.
  4  Te diffusion, then the electron energy is resynchronised to the new Te.
  5  eta at n+1, the closest the split gets to the n+1/2 Ohm's law needs.
  6  E from Ohm's law on the moments at n drives a trial push of copies of the
     particles, whose deposit stands at n+1. E from Ohm's law on the half-sum
     of the deposits at n and n+1, with eta and Ue rebuilt from it, is the
     field the particle push sees, at n+1/2.
  7  Particles: V n -> n+1, R n+1/2 -> n+1, scattered into per-thread buffers.
  8  Buffers summed into the grid (and across ranks), optionally filtered, kept
     raw for the next push field, floored where empty; Te renormalised to the
     new density at fixed energy.
  9  div B at n+1/2, on save steps only.
 10  E, Ue and eta as step 6 found them; B: n+1/2 -> n+1, then
     hyper-resistivity once per ion step.
 11  The frame, on save steps only: everything in it at n+1, E, Ue and eta
     built from that state for the frame alone and put back.
*/
SimulationOutcome simulate(Grid& grid, Particles& particles)
{
#ifdef OPENPIC_BENCHMARK_TIMINGS
    benchmark_timings = {};
#endif
    // The section header comes first so the startup warnings print under it.
    if (Mpi::is_root())
        console_write(Mpi::enabled() ? "\n  Simulation (MPI replicated grid)\n" : "\n  Simulation\n");
    if (Mpi::enabled() && Mpi::is_root() && Config::magnetic_field_alg() == MagneticFieldAlg::PSTD)
        console_write("  WARNING: PSTD in MPI mode duplicates the full FFT work on every rank.\n");

    // Non-const only for the energy ledgers the solvers accumulate into.
    Config::Parameters& params = Config::parameters();
    params.resolve_particle_operator();
    validate_ohm_edge_adjoint_parameters(params);
    params.validate_resistive_configuration();
    validate_energy_budget_parameters(params);
    const ResistiveConfigurationLock configuration_lock(params);

    std::optional<EnergyBudgetOutput> energy_budget;
    if (params.save_energy_budget)
        energy_budget.emplace();

    // The ledgers live in a singleton that outlives the run; a second simulate()
    // in the same process must not open with the first run's balance.
    params.resistive_dissipation        = 0.0;
    params.hyper_magnetic_energy_change = 0.0;
    params.electron_energy_floor_input  = 0.0;
    params.electron_heat_dropped        = 0.0;

    SolverWorkspace     workspace;
    MagneticDiagnostics magnetic_diagnostics;

    // Taken here, before anything of the run has changed a parameter, so that
    // the session that writes the checkpoint and the one that reads it compare
    // the same thing.
    const bool  checkpointing = Checkpoint::active();
    std::string fingerprint;
    if (checkpointing) {
        Checkpoint::require_supported(params);
        fingerprint = Checkpoint::configuration_fingerprint();
        Checkpoint::install_interrupt_handler();
    }
    const Checkpoint::RunState run_state{grid, particles, workspace, magnetic_diagnostics};

    if (params.cold_electrons_enabled) {
        set_uniform_electron_temperature(grid, 0.0);
        if (Mpi::is_root())
            console_write("  Cold electrons: Te set to zero on the whole grid and held there.\n");
    } else if (params.isothermal_Te > 0.0) {
        set_uniform_electron_temperature(grid, params.isothermal_Te);
        if (Mpi::is_root())
            console_write(fmt::format("  Isothermal electrons: Te = {} K on the whole grid and held there.\n",
                                      params.isothermal_Te));
    }

    const int     max_threads = omp_get_max_threads();
    const index_t steps_num   = params.time_steps;

    omp_set_dynamic(0);
    omp_set_num_threads(max_threads);
    // An OMP_SCHEDULE the run was started with is an explicit choice, and it
    // has to win: a thread-count comparison is fair only at one schedule, and
    // the rule below would silently switch it between 16 and 24 threads.
    const char* schedule_env   = std::getenv("OMP_SCHEDULE");
    const bool  schedule_given = schedule_env != nullptr && *schedule_env != '\0';
#ifdef OPENPIC_PARTICLE_AUTO_SCHEDULE
    // LLVM OpenMP guided scheduling is faster at 16 threads on the Ryzen 3900
    // but fails with runtime error 132 at 24; static is stable there.
    if (!schedule_given)
        omp_set_schedule(max_threads >= 24 ? omp_sched_static : omp_sched_guided, 0);
#endif
    if (Mpi::is_root())
        console_write(fmt::format("  OpenMP: {} threads; particle loops: {}\n",
                                  max_threads,
                                  particle_schedule_description(schedule_given)));

    // Field subcycling: each half step is N pieces of tau/(2N) with the ion
    // moments held. The whistler limit falls as h^2*n/B and belongs to the
    // grid, so the field takes N short steps while the push keeps tau. eta and
    // Te are held too (collisional timescales); E is recomputed in every piece,
    // since advancing B N times against one frozen E is just the unsplit step.
    const int    field_substeps = params.field_substeps;
    const double sub_fraction   = 1.0 / field_substeps;
    // Joule power is integrated over each piece (midpoint E, or the SSPRK3
    // stage weights); evaluations that drive no induction get a zero interval.
    const double piece_dt = 0.5 * params.tau * sub_fraction;

    const std::function<void(FieldStage)> sync_field = [](FieldStage stage) {
        switch (stage) {
            case FieldStage::MagneticField:
                set_boundary_conditions("on_set_boundary_MF");
                break;
            case FieldStage::ElectronVelocity:
                set_boundary_conditions("on_set_boundary_UE");
                break;
            case FieldStage::ElectricField:
                set_boundary_conditions("on_set_boundary_EF");
                break;
        }
    };
    const auto advance_B_half = [&]() {
        for (int s = 0; s < field_substeps; ++s)
            advance_magnetic_field_piece(grid, params, workspace, sub_fraction, piece_dt, sync_field);
    };
    const auto stage_time = [&](double t) {
        return native_field_stage_at(params, t);
    };

    std::vector<DensityGrid> thread_grids = make_thread_density_grids(grid);
    DensityGrid              dg_group(grid.size_x(), grid.size_y(), grid.size_z(), grid.step());
    // The case validator's answer per particle slot, asked once a step by the
    // trial pass and reused by the push.
    std::vector<ValidatorAnswer> validator_answers;
    // Pair/A2 share a physical deposited electron flux and thermal coupling.
    const bool          paired_thermal = params.ohm_edge_adjoint() && params.electron_energy_evolves();
    std::vector<double> electron_energy_before_transport;

    // A resumed run takes the state the previous session ended with; step 0
    // would rebuild the initial one over it and write frame 0 again.
    index_t first_step = 1;
    if (Checkpoint::options().resume) {
        first_step = Checkpoint::read(run_state, fingerprint) + 1;
    } else {
        // 0. Moments of the initial particles.
        print_tm("scatter NP and UP at t=0");
#pragma omp parallel for
        for (index_t p = 0; p < particles.size(); ++p)
            scatter_particle_snapshot(particles[p], thread_grids[omp_get_thread_num()]);

        print_tm("Step 0: Save initial state");
        collect_to_main_grid(grid, thread_grids);
        Mpi::allreduce_grid_density(grid);
        // The first push field averages this deposit with step 1's trial one.
        save_raw_deposit(grid, workspace);
        finalize_main_grid(grid, workspace);

        native_field_diagnostics_begin(grid, params);
        native_field_stage_record(grid, params, stage_time(0.0), "initial_moments");

        // eta before the first half-advance: its Ohm's law pieces would otherwise
        // run with the eta = 0 the cells are built with. The initial dump then
        // shows the eta the run uses.
        update_eta(grid, params, workspace);

        // E before the first piece, whose predictor starts from the field on the
        // grid; a zero there makes the first piece an explicit Euler step.
        update_electron_velocity(grid, params, workspace);
        native_field_stage_record(grid, params, stage_time(0.0), "initial_ue");
        update_electric_field(grid, params, workspace);
        native_field_stage_record(grid, params, stage_time(0.0), "initial_ohm");

        if (energy_budget) {
            energy_budget->begin(grid, particles);
            energy_field_diagnostics_begin(grid, params);
        }
        if (params.save_divb_diagnostics && Mpi::is_root())
            magnetic_diagnostics.begin(grid, params, &particles);

        save_frame(grid, particles);
        save_group_grids(grid, dg_group, thread_grids, particles);
    }
    set_simulation_progress_origin(first_step - 1);

    for (index_t step = first_step; step <= steps_num; ++step) {
        Config::set_current_time_step(step);
        const double half_time = (step - 0.5) * params.tau;

        // --- STEP 1 --- The iteration hook injects the inflow plane of a moving
        // background, so a missing or failing hook stops the run. It places the
        // new particles at the step's start, where all the others stand, and
        // they drift to the push with them.
        require_lua_function("on_iteration_begin");
        timed(&BenchmarkTimings::move_full_seconds,
              [&] { move_particles_full_time(grid, particles, ParticleGroups::all_particles_name); });
        require_lua_function("on_particles_moved_full_time");
        advance_B_half();

        // --- STEP 2 ---
        update_electron_velocity(grid, params, workspace);

        // --- STEP 3 ---
        update_eta(grid, params, workspace);
        if (paired_thermal) {
            if (consume_accepted_joule_heat(grid, params, workspace))
                set_boundary_conditions("on_set_boundary_Te");
            capture_electron_energy(grid, electron_energy_before_transport);
        }
        apply_electron_thermodynamics(grid, params, workspace);

        // --- STEP 4 ---
        PIC::HeatSolver::solve(grid, step);
        set_boundary_conditions("on_set_boundary_Te");
        sync_electron_energy_after_conduction(grid, params, workspace);

        // --- STEP 5 ---
        update_eta(grid, params, workspace);

        // --- STEP 6 --- The kept deposit stands half a step before the push,
        // the trial deposit half a step after it, so their half-sum stands at
        // the push. Only the particles see the field built from it; the
        // induction keeps its inputs (restored before step 10). Zero interval
        // throughout: the induction pieces already account for all of tau, and
        // counting these fields too would double the loss.
        update_electric_field(grid, params, workspace);
        hold_electron_fields(grid, workspace);
        if (paired_thermal) {
            set_push_midpoint_temperature(grid, electron_energy_before_transport, workspace.electron_energy);
            update_eta(grid, params, workspace);
            update_electric_field(grid, params, workspace);
        }
        timed(&BenchmarkTimings::trial_seconds, [&] {
            IonPushFieldScope ion_force(grid, workspace);
            if (ion_force.active())
                set_boundary_conditions("on_set_boundary_EF");
            reset_thread_density_grids(thread_grids);
            deposit_trial_moments(thread_grids, grid, particles, validator_answers);
            collect_to_main_grid(grid, thread_grids);
            Mpi::allreduce_grid_density(grid);
            if (Config::is_on_filter_step())
                filter_sources(grid);
            average_with_previous_deposit(grid, workspace);
            finalize_main_grid(grid, workspace, FloorLog::Count);
        });
        if (paired_thermal)
            set_push_midpoint_temperature(grid, electron_energy_before_transport, workspace.electron_energy);
        rebuild_ohm_fields(grid, params, workspace);
        native_field_stage_record(grid, params, stage_time(half_time), "particle_push_field");

        // --- STEP 7 ---
        timed(&BenchmarkTimings::reset_density_seconds, [&] { reset_thread_density_grids(thread_grids); });
        timed(&BenchmarkTimings::move_half_seconds, [&] {
            IonPushFieldScope ion_force(grid, workspace);
            if (ion_force.active())
                set_boundary_conditions("on_set_boundary_EF");
            move_particles_half_time(thread_grids,
                                     grid,
                                     particles,
                                     ParticleGroups::all_particles_name,
                                     &validator_answers,
                                     ion_force.active() ? &workspace.ion_push_E : nullptr);
        });
        // The effective-force boundary callback must see the same midpoint Te
        // that was used to build this stage's Spitzer eta and pressure. Restore
        // the thermal endpoint only after both particle/force gathers finish.
        restore_held_Te(grid, workspace);

        // --- STEP 8 ---
        timed(&BenchmarkTimings::collect_seconds, [&] {
            collect_to_main_grid(grid, thread_grids);
            Mpi::allreduce_grid_density(grid);
        });
        timed(&BenchmarkTimings::finalize_seconds, [&] {
            if (Config::is_on_filter_step())
                filter_sources(grid);
            save_raw_deposit(grid, workspace);
            finalize_main_grid(grid, workspace);
            native_field_stage_record(grid, params, stage_time(step * params.tau), "deposited_moments");
            finalize_electron_temperature_after_density_update(grid, params, workspace);
            set_boundary_conditions("on_set_boundary_Te");
        });

        // --- STEP 9 --- div B while B stands at the push; the frame itself is
        // written at step 11, once B has closed the step.
        if (Config::is_on_save_step()) {
            timed(&BenchmarkTimings::diagnostics_seconds,
                  [&] { magnetic_diagnostics.record(grid, params, step, MagneticDiagnosticPhase::HalfStep, true); });
        }

        // --- STEP 10 --- Hyper-resistivity is applied once per ion step,
        // outside the pieces: its stability limit is written against that step.
        restore_held_fields(grid, workspace);
        // The accepted deposit has changed NP and rebuilt Te from the accepted
        // electron energy. held_eta predates that deposit: a Spitzer coefficient
        // would now belong to a different temperature, and kappa to a different
        // density. Freeze the dynamic closure from this half-step's actual state,
        // rather than restoring the pre-trial coefficient for its induction and
        // Joule heat. Constant/None and the cold path retain their exact staging.
        if (paired_thermal && (params.eta_temperature_scaling() || params.kappa_closure()))
            update_eta(grid, params, workspace);
        MagneticEnergy magnetic_half;
        if (energy_budget)
            magnetic_half = measure_magnetic_energy(grid);
        advance_B_half();
        apply_hyper_resistivity(grid, params, workspace);
        if (paired_thermal) {
            if (consume_accepted_joule_heat(grid, params, workspace)) {
                set_boundary_conditions("on_set_boundary_Te");
                sync_electron_energy_after_conduction(grid, params, workspace);
            }
            // Refresh for every thermal paired endpoint, including eta=0.
            // A heat-dependent refresh would make the Hall staging discontinuous.
            rebuild_ohm_fields(grid, params, workspace);
        }
        if (energy_budget)
            energy_budget->write_step(params, magnetic_half, measure_magnetic_energy(grid));
        magnetic_diagnostics.record(grid, params, step, MagneticDiagnosticPhase::FullStep);

        // --- STEP 11 --- The frame named for the step, all of it at step*tau:
        // B has closed the step, and positions, moments, density and Te stand
        // there since step 8. E, Ue and eta are rebuilt from that state for the
        // frame alone and put back, so the next step's first field piece starts
        // from what it would without a save; Te goes back before the frame is
        // written, as at step 6. Zero interval: this field drives nothing.
        // dat_io.openpic_frame_time applies these levels, and the energy row is
        // at step*tau too (docs/audits/Code_Audit_2026-09-05.md, 3).
        if (Config::is_on_save_step()) {
            timed(&BenchmarkTimings::diagnostics_seconds, [&] {
                hold_electron_fields(grid, workspace);
                rebuild_ohm_fields(grid, params, workspace);
                restore_held_Te(grid, workspace);
                // The grid as the frame holds it, checked before anything of it
                // is written. It is replicated; a root throw reaches Mpi::abort
                // in main().
                if (Mpi::is_root())
                    check_grid_finite(grid);
                save_group_grids(grid, dg_group, thread_grids, particles);
                save_frame(grid, particles);
                restore_held_fields(grid, workspace);
            });
        }

        // B and moments at n+1: the state the next field advance starts from.
        report_whistler_margin(grid);

        if (Config::save_raw_grid_debug() && Config::current_time_step() < 10 && Mpi::is_root())
            save_raw_grid(grid);

        // Root only: the hook appends to shared files and writes the energy rows
        // the run exists to produce; a throw there aborts every rank via main().
        if (Mpi::is_root())
            require_lua_function("on_iteration_end");

        if (Mpi::is_root() && should_print_step_marker())
            print_simulation_progress(step, steps_num);

        // Checked only after the step's last hook: the state written is then
        // exactly the one the next step starts from. The removal window is
        // carried over, not reported, and is reported by the session that
        // closes it.
        if (checkpointing && step < steps_num && Checkpoint::stop_requested(step)) {
            finish_simulation_progress();
            Checkpoint::write(run_state, step, fingerprint);
            return SimulationOutcome::Checkpointed;
        }
    }

    // The last window need not end on a save step.
    flush_removal_report();

    if (Mpi::is_root())
        finish_simulation_progress();

    // Only a session run for checkpoints owns checkpoint.opic; a plain run
    // leaves whatever is in the directory alone.
    if (checkpointing)
        Checkpoint::discard_stale();

#ifdef OPENPIC_BENCHMARK_TIMINGS
    if (Mpi::is_root()) {
        console_write(fmt::format("OPENPIC_BENCHMARK_V1 scatter={} threads={} steps={} particles={} cells={} "
                                  "iterations={} scattered={} reset_density={:.9f} move_half={:.9f} collect={:.9f} "
                                  "finalize={:.9f} move_full={:.9f} diagnostics={:.9f} trial={:.9f}\n",
                                  benchmark_scatter_name(params.scatter_alg),
                                  max_threads,
                                  steps_num,
                                  particles.size(),
                                  grid.size_x() * grid.size_y() * grid.size_z(),
                                  benchmark_timings.particle_iterations,
                                  benchmark_timings.particles_scattered,
                                  benchmark_timings.reset_density_seconds,
                                  benchmark_timings.move_half_seconds,
                                  benchmark_timings.collect_seconds,
                                  benchmark_timings.finalize_seconds,
                                  benchmark_timings.move_full_seconds,
                                  benchmark_timings.diagnostics_seconds,
                                  benchmark_timings.trial_seconds));
    }
#endif
    return SimulationOutcome::Completed;
}

} // namespace PIC
