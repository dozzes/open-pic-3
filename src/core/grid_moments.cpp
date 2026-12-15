#include "core/particle_mass_coupling.h"
#include "core/grid_moments.h"
#include "config/config.h"
#include "core/filters.h"
#include "core/particle_push.h"
#include "io/io_utilities.h"
#include "io/save_grid.h"
#include "mpi/mpi_runtime.h"
#include "particles/particle_groups.h"
#include "particles/particles.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <mutex>
#include <omp.h>
#include <stdexcept>

namespace PIC {

namespace {

// Face velocity = deposited face momentum / face weight. Where the face weight
// is negligible the mean of the two neighbouring cell densities stands in, and
// where that is negligible too the velocity is zero.
template <class DensityGridType> void set_grid_UP(const Grid& grid, DensityGridType& dg)
{
    print_tm("set_grid_UP");

    using DensityNode  = typename DensityGridType::NodeType;
    const index_t m    = 1;
    const index_t to_x = grid.size_x() - m;
    const index_t to_y = grid.size_y() - m;
    const index_t to_z = grid.size_z() - m;

#pragma omp parallel for collapse(3)
    for (index_t i = m; i < to_x; ++i)
        for (index_t j = m; j < to_y; ++j)
            for (index_t k = m; k < to_z; ++k) {
                auto& dn = dg(i, j, k);

                double NPx = 0.5 * (dn.NP + dg(i - 1, j, k).NP);
                double NPy = 0.5 * (dn.NP + dg(i, j - 1, k).NP);
                double NPz = 0.5 * (dn.NP + dg(i, j, k - 1).NP);

                if constexpr (DensityNode::has_face_density) {
                    if (dn.UP_NP.x > 1.0e-6)
                        NPx = dn.UP_NP.x;
                    if (dn.UP_NP.y > 1.0e-6)
                        NPy = dn.UP_NP.y;
                    if (dn.UP_NP.z > 1.0e-6)
                        NPz = dn.UP_NP.z;
                }

                dn.UP.x = (NPx > 1.0e-6) ? (dn.UP.x / NPx) : 0.0;
                dn.UP.y = (NPy > 1.0e-6) ? (dn.UP.y / NPy) : 0.0;
                dn.UP.z = (NPz > 1.0e-6) ? (dn.UP.z / NPz) : 0.0;
            }
}

// Accumulated weight -> number density.
template <class DensityGridType> void normalize_NP(const Grid& grid, DensityGridType& dg)
{
    print_tm("normalize_NP");

    const double  cell_volume = grid.cell_volume();
    const index_t nodes       = dg.raw_size();
    const index_t chunk       = dg.line_aligned_chunk();

    // Every node, so a flat pass in line-aligned slices: no line is written by
    // two threads (GridContainer::line_aligned_chunk).
#pragma omp parallel for schedule(static, chunk)
    for (index_t n = 0; n < nodes; ++n)
        dg.raw_get_unchecked(n).NP /= cell_volume;
}

// A standard mutex rather than a named OpenMP critical: the LLVM OpenMP
// runtime of MSVC 19.51 corrupts named critical locks.
std::mutex floor_log_mutex;

// Raises a cell below min_dens to it and marks it floored. The flag is cleared
// on recovery too, so a refilled cell stops counting as empty on that step.
// Returns whether the cell was floored; logs it only when asked to.
template <class LogFn> bool apply_floor(Cell& cell, double min_dens, FloorLog log, LogFn&& log_floor)
{
    if (cell.NP < min_dens) {
        if (log == FloorLog::PerCell) {
            const std::lock_guard<std::mutex> lock(floor_log_mutex);
            log_floor();
        }
        cell.NP = min_dens;
        cell.set_floored(true);
        return true;
    }
    cell.set_floored(false);
    return false;
}

// Floor at the density where the Alfven speed of the lightest species crosses
// h/sqrt(1.5) per half field step, never below dens_cutoff: the field is zero
// where the plasma is gone, and a zero floor would leave an empty cell
// unflagged (docs/audits/Code_Audit_2026-09-05.md, 2.3).
bool floor_local_Alfven_CFL(Grid& grid, index_t i, index_t j, index_t k, FloorLog log)
{
    const double h = grid.step();
    DblVector    B_at_centre;
    gather_edge(grid, DblVector((i + 0.5) * h, (j + 0.5) * h, (k + 0.5) * h), &Cell::B, B_at_centre);
    const double B = B_at_centre.abs();

    const double mp          = ParticleGroups::min_mp() * Constants::mp();
    const double tau_field_2 = 0.5 * Config::tau_field();
    // No ion mass means no Alfven speed; without the guard this is 0/0.
    const double alfven_dens =
        mp > 0.0 ? 1.5 * B * B * tau_field_2 * tau_field_2 / (4 * Constants::pi() * h * h * mp) : 0.0;
    const double min_dens = std::max(alfven_dens, Config::dens_cutoff());

    Cell& cell = grid(i, j, k);
    return apply_floor(cell, min_dens, log, [&] {
        Config::logger() << "\nlocal_Alfven_CFL:"
                         << "(i,j,k) = (" << i << "," << j << "," << k << ")"
                         << " cell.NP = " << cell.NP << " min_dens = " << min_dens << '\n';
    });
}

bool floor_dens_cutoff(Grid& grid, index_t i, index_t j, index_t k, FloorLog log)
{
    Cell&        cell        = grid(i, j, k);
    const double dens_cutoff = Config::dens_cutoff();
    return apply_floor(cell, dens_cutoff, log, [&] {
        Config::logger() << "time step = " << Config::current_time_step() << ": backgr_fracture: "
                         << "(i,j,k) = (" << i << "," << j << "," << k << "):"
                         << " cell.NP = " << cell.NP << ": dens_cutoff = " << dens_cutoff << '\n';
    });
}

// The boundary shell is not floored (its NP is the Lua boundary condition's),
// so an empty shell cell would carry no floored flag and Ohm's law would treat
// its face as filled. Counts such cells, visiting each shell cell once.
index_t count_empty_boundary_cells(const Grid& grid, double dens_cutoff)
{
    const index_t nx = grid.size_x() - 1;
    const index_t ny = grid.size_y() - 1;
    const index_t nz = grid.size_z() - 1;

    const auto count = [&](index_t i0, index_t i1, index_t j0, index_t j1, index_t k0, index_t k1) {
        index_t empty = 0;
        for (index_t i = i0; i <= i1; ++i)
            for (index_t j = j0; j <= j1; ++j)
                for (index_t k = k0; k <= k1; ++k)
                    if (grid(i, j, k).NP < dens_cutoff)
                        ++empty;
        return empty;
    };
    return count(0, 0, 0, ny, 0, nz) + count(nx, nx, 0, ny, 0, nz) + count(1, nx - 1, 0, 0, 0, nz)
           + count(1, nx - 1, ny, ny, 0, nz) + count(1, nx - 1, 1, ny - 1, 0, 0) + count(1, nx - 1, 1, ny - 1, nz, nz);
}

void collect_to_density_grid(DensityGrid& target, const std::vector<DensityGrid>& thread_grids)
{
    print_tm("collect_to_density_grid");
    target.reset_current();
    target.add_current(thread_grids);
}

// No density floor for a group: the floor invents density that belongs to no
// species, so in a floored cell the groups sum to less than the main grid.
void finalize_group_grid(Grid& grid, DensityGrid& dg_group, const std::string& group_name)
{
    print_tm("finalize_group_grid: " + group_name);
    set_grid_UP(grid, dg_group);
    set_boundary_conditions("on_set_boundary_group_UP", dg_group, group_name);
    normalize_NP(grid, dg_group);
    set_boundary_conditions("on_set_boundary_group_NP", dg_group, group_name);
}

// With the dump itself at zero, these turns spread 4*alpha evenly round the
// circle, and so 8*alpha and 12*alpha too: what separates the part of the
// wall harmonics m = 4, 8, 12 locked to the grid from the part that turns with
// the plasma (tools/observer_split.py).
constexpr double observer_turns_deg[] = {22.5, 45.0, 67.5};

// Apart from the slices, so that neither their move into ./diag
// (groups/diag.lua) nor the volume archive reaches these files.
const char* const observer_turns_directory = "observer_turns";

// The turned group's NP on the z planes the ordinary dumps are cut at, in the
// units and format of those dumps (save_subgrid in io/save_grid.h), at the
// nodes within observer_turn_full_radius() of the axis and no others: beyond
// it a node would read particles that were never turned.
void save_turned_planes(const Grid& grid, const DensityGrid& dg_group, const std::string& group_name, double alpha_deg)
{
    const Config::Parameters& params = Config::parameters();
    const double              h      = grid.step();
    const double              L      = Config::L_scale();
    const double              N      = Config::N_scale();
    const double              radius = params.observer_turn_full_radius();
    const int                 level  = Config::save_grid_z_plain_index();
    const index_t             from   = level >= 0 ? (index_t)level : 1;
    const index_t             to     = level >= 0 ? (index_t)level + 1 : grid.size_z() - 1;

    std::filesystem::create_directories(observer_turns_directory);
    for (index_t k = from; k < to; ++k) {
        const std::string prefix = fmt::format("{}/{}_z_{}_turn{:g}", observer_turns_directory, group_name, k, alpha_deg);
        const std::string name = create_out_file_name(prefix, "grd", Config::current_time_step());
        FILE*             out  = fopen(name.c_str(), "w");
        if (!out) {
            std::cerr << "can't save data: " << name << std::endl;
            return;
        }
        fputs("X\tY\tZ\tNP\n", out);
        for (index_t i = 1; i < grid.size_x() - 1; ++i)
            for (index_t j = 1; j < grid.size_y() - 1; ++j) {
                const DblVector point(i * h, j * h, k * h);
                if (std::hypot(point.x - params.observer_turn_axis_x, point.y - params.observer_turn_axis_y) > radius)
                    continue;
                const double NP = gather_scalar<PIC::CellCentering>(dg_group, point, &DensityGrid::NodeType::NP);
                fprintf(out, "%e\t%e\t%e\t%e\n", point.x / L, point.y / L, point.z / L, NP / N);
            }
        fclose(out);
    }
}

} // namespace

// Buffer t is filled by thread t alone: the particle passes index the buffers
// by omp_get_thread_num(). So thread t also allocates and zeroes it. Its pages
// then lie in that core's memory node and its lines start in that core's
// cache; built on the main thread, every buffer would be first touched by one
// core and, on a machine with several memory nodes, stay on its node all run.
// schedule(static) with as many iterations as threads gives iteration t to
// thread t; with fewer threads every buffer is still built.
std::vector<DensityGrid> make_thread_density_grids(const Grid& grid)
{
    std::vector<DensityGrid> grids(static_cast<size_t>(omp_get_max_threads()));
    const index_t            grid_count = static_cast<index_t>(grids.size());
#pragma omp parallel for schedule(static)
    for (index_t t = 0; t < grid_count; ++t)
        grids[t] = DensityGrid(grid.size_x(), grid.size_y(), grid.size_z(), grid.step());
    ParticleMass::reset(grids);
    return grids;
}

// Zeroed by the owner too, iteration t going to thread t as above, so the
// lines are in the core that fills them before the pass begins.
void reset_thread_density_grids(std::vector<DensityGrid>& grids)
{
    const index_t grid_count = static_cast<index_t>(grids.size());
#pragma omp parallel for schedule(static)
    for (index_t t = 0; t < grid_count; ++t)
        grids[t].reset_current_serial();
    ParticleMass::reset(grids);
}

void collect_to_main_grid(Grid& target, const std::vector<DensityGrid>& thread_grids)
{
    print_tm("collect_to_main_grid");
    target.reset_current();
    target.add_current(thread_grids);
    ParticleMass::collect(target, thread_grids);
}

void set_threshold(Grid& grid, FloorLog log)
{
    print_tm("set_threshold");

    const index_t nx        = grid.size_x() - 1;
    const index_t ny        = grid.size_y() - 1;
    const index_t nz        = grid.size_z() - 1;
    const bool    local_cfl = Config::grid_threshold() == GridThreshold::Local_CFL;

    index_t floored = 0;
#pragma omp parallel for collapse(3) schedule(static) reduction(+ : floored)
    for (index_t i = 1; i < nx; ++i)
        for (index_t j = 1; j < ny; ++j)
            for (index_t k = 1; k < nz; ++k) {
                const bool raised =
                    local_cfl ? floor_local_Alfven_CFL(grid, i, j, k, log) : floor_dens_cutoff(grid, i, j, k, log);
                floored += raised ? 1 : 0;
            }

    // The moments of the push field are floored on every step in addition to
    // the deposit, which follows and logs its floored cells one by one; a line
    // per cell here too would double the log. The boundary-shell check below is
    // likewise left to the deposit's own finalization.
    if (log == FloorLog::Count) {
        if (floored > 0)
            Config::logger() << "time step = " << Config::current_time_step() << ": particle push field: " << floored
                             << " cells floored in the moments centred on the push\n";
        return;
    }

    // dens_cutoff is the lower bound of both floors, so this check covers both.
    const double  dens_cutoff = Config::dens_cutoff();
    const index_t empty       = count_empty_boundary_cells(grid, dens_cutoff);
    if (empty > 0)
        Config::logger() << "time step = " << Config::current_time_step() << ": set_threshold: " << empty
                         << " boundary cells are below dens_cutoff = " << dens_cutoff
                         << " and carry no floored flag; the field solver will treat their faces as filled\n";
}

void finalize_main_grid(Grid& grid, SolverWorkspace& workspace, FloorLog log)
{
    print_tm("finalize_main_grid");

    // UP is divided by a fallback density or zeroed below; the raw deposit is
    // not recoverable afterwards, so it is kept first when it is needed.
    auto&       deposited = workspace.deposited_face_momentum;
    const auto& params    = Config::parameters();
    if (params.ohm_edge_adjoint() || params.save_energy_budget) {
        deposited.resize(grid.raw_size());
#pragma omp parallel for
        for (index_t n = 0; n < grid.raw_size(); ++n)
            deposited[n] = grid.raw_get_unchecked(n).UP;
    } else {
        deposited.clear();
    }

    // UP from raw weights, then NP to physical density, each followed by its
    // Lua boundary condition; the floor comes last so Lua sees densities.
    set_grid_UP(grid, grid);
    set_boundary_conditions("on_set_boundary_UP");
    normalize_NP(grid, grid);
    set_boundary_conditions("on_set_boundary_NP");
    set_threshold(grid, log);
}

void save_raw_deposit(const Grid& grid, SolverWorkspace& workspace)
{
    auto& saved = workspace.previous_deposit;
    saved.resize(grid.raw_size());
#pragma omp parallel for
    for (index_t n = 0; n < grid.raw_size(); ++n) {
        const Cell& cell = grid.raw_get_unchecked(n);
        saved[n]         = RawMoments{cell.NP, cell.UP, cell.UP_NP};
    }
    ParticleMass::save(grid, workspace);
}

// Weight, face momentum and face weight are each averaged, so the velocity the
// finalization then takes is the mean momentum over the mean weight -- what one
// deposit of both particle sets would give, and never a mean of two quotients
// one of which may stand on an almost empty face.
void average_with_previous_deposit(Grid& grid, const SolverWorkspace& workspace)
{
    const auto& saved = workspace.previous_deposit;
    if (saved.size() != grid.raw_size())
        throw std::logic_error("average_with_previous_deposit: no previous deposit of this grid's size");
#pragma omp parallel for
    for (index_t n = 0; n < grid.raw_size(); ++n) {
        Cell& cell = grid.raw_get_unchecked(n);
        cell.NP    = 0.5 * (cell.NP + saved[n].NP);
        cell.UP    = 0.5 * (cell.UP + saved[n].UP);
        cell.UP_NP = 0.5 * (cell.UP_NP + saved[n].UP_NP);
    }
    ParticleMass::average(grid, workspace);
}

void deposit_group_observer(Grid&                     grid,
                            DensityGrid&              dg_group,
                            std::vector<DensityGrid>& thread_grids,
                            const Particles&          particles,
                            const std::string&        group_name,
                            std::optional<double>     alpha_deg)
{
    reset_thread_density_grids(thread_grids);
    const int group_id = ParticleGroups::get_id_by_name(group_name);

    const Config::Parameters& params = Config::parameters();
    const double              ax     = params.observer_turn_axis_x;
    const double              ay     = params.observer_turn_axis_y;
    const double              kept   = params.observer_turn_kept_radius();
    const double              angle  = alpha_deg.value_or(0.0) * Constants::pi() / 180.0;
    const double              c      = std::cos(angle);
    const double              s      = std::sin(angle);

    // Removed particles and free slots keep their group id; only live ones
    // belong to the main-grid moments these maps decompose.
#pragma omp parallel for
    for (index_t p = 0; p < (index_t)particles.size(); ++p) {
        const Particle& particle = particles[p];
        if (particle.group_id != group_id || particles.is_inactive(p))
            continue;
        DensityGrid& own = thread_grids[omp_get_thread_num()];
        if (!alpha_deg) {
            scatter_particle_snapshot(particle, own);
            continue;
        }
        // A rigid turn counterclockwise about the axis, velocity with position,
        // of the particles within the kept radius; the rest stay out of it.
        const double x = particle.r.x - ax;
        const double y = particle.r.y - ay;
        if (x * x + y * y > kept * kept)
            continue;
        Particle turned = particle;
        turned.r.x      = ax + c * x - s * y;
        turned.r.y      = ay + s * x + c * y;
        turned.v.x      = c * particle.v.x - s * particle.v.y;
        turned.v.y      = s * particle.v.x + c * particle.v.y;
        scatter_particle_snapshot(turned, own);
    }

    // Legacy modes retain the matching group decomposition. The compatible
    // mode deliberately observes groups with CIC while its solver uses S2;
    // those observer maps do not sum pointwise to the solver density.
    collect_to_density_grid(dg_group, thread_grids);
    Mpi::allreduce_density_grid(dg_group);
    if (Config::is_on_filter_step())
        filter_sources(dg_group);
    finalize_group_grid(grid, dg_group, group_name);
}

void save_group_grids(Grid& grid, DensityGrid& dg_group, std::vector<DensityGrid>& thread_grids, Particles& particles)
{
    // Observer only: background Q4 is measured on the SAME CIC particle
    // density as the baseline. The force solver retains its quadratic density.
    struct CommonDensityObserver
    {
        ScatterAlg saved = Config::scatter_alg();
        CommonDensityObserver()
        {
            if (saved == ScatterAlg::CompatibleQuadratic)
                Config::set_scatter_alg(ScatterAlg::Standard);
        }
        ~CommonDensityObserver() { Config::set_scatter_alg(saved); }
    } observer;

    const bool turns = Config::parameters().save_observer_turns;

    for (const std::string& group_name : ParticleGroups::group_names()) {
        if (group_name == ParticleGroups::all_particles_name)
            continue;

        deposit_group_observer(grid, dg_group, thread_grids, particles, group_name);
        if (Mpi::is_root())
            save_grid(grid, dg_group, group_name);

        // Only the background has a cavity wall to measure, and only a group
        // whose own planes are written has a dump to set the turns against.
        const ParticleGroups::ParticleGroup group = ParticleGroups::get_group(group_name);
        if (!turns || group.boundary_kind != ParticleGroups::BoundaryKind::FlowBackground
            || !(group.diag & save_grid_values))
            continue;
        for (const double alpha_deg : observer_turns_deg) {
            deposit_group_observer(grid, dg_group, thread_grids, particles, group_name, alpha_deg);
            if (Mpi::is_root())
                save_turned_planes(grid, dg_group, group_name, alpha_deg);
        }
    }
}

} // namespace PIC
