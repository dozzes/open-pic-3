#include "core/check_particle.h"
#include "util/opic_fwd.h"
#include "config/config.h"
#include "io/io_utilities.h"
#include "grid/grid.h"
#include "particles/particles.h"
#include "core/gather_scatter.h"
#include "lua/call_lua_function.h"

#include <fmt/core.h>
#include <fmt/ostream.h>
#include <fstream>
#include <string>
#include <cmath>
#include <omp.h>
#include <stdexcept>

namespace {
// The absorbing layer: this many cells at each face are dead, and a particle
// whose home cell is one of them is removed.
//
// A grid of N nodes spans N-1 cells, numbered 0 .. N-2. That -1 is the whole
// point of writing the rule down once. The three copies this replaces each
// tested `index >= N - guard`, which at guard = 1 is `index > last cell` -- not
// a guard at all but a plain range check, so the layer existed at the low face
// and was missing at the high one. The live region was then [h, L), half a cell
// off the centre of the box: an asymmetric discretization of problems whose
// symmetry about the axis is exactly what this code measures.
//
// A fourth copy surfaced later, inlined into the scatter path of the move loop,
// drifted in exactly the same way. It calls is_particle_can_scatter now. A fifth
// stood two calls below this one, in is_particle_can_move, testing the same
// indices the helper had just passed and admitting the dead cell at each face;
// it is gone. If a boundary test is ever needed somewhere these helpers do not
// fit, extend them -- do not write the comparison out again.
constexpr index_t guard_cells = 1;

// First dead cell at the high face of each axis.
inline index_t hi_limit(index_t nodes)
{
    return nodes - 1 - guard_cells;
}

inline bool is_outside_live_cells(const Grid& grid, index_t i, index_t j, index_t k)
{
    return i < guard_cells || i >= hi_limit(grid.size_x())
        || j < guard_cells || j >= hi_limit(grid.size_y())
        || k < guard_cells || k >= hi_limit(grid.size_z());
}

// What the cell a position falls in says about a particle standing there. The
// removing checks of the move pass and the pure ones of the trial pass
// (particle_mover.cpp, deposit_trial_moments) act on this one answer, so the
// trial pass cannot keep a particle the move pass removes, or drop one it keeps.
enum class CellVerdict
{
    OutsideLive, // in the absorbing layer or beyond it
    Absorptive,
    Active,
    Custom,      // the case's validator decides
    Unusable     // none of the above: neither moved nor removed
};

CellVerdict cell_verdict(const Grid& grid, const DblVector& pos)
{
    const double  h  = PIC::Config::h();
    const index_t pi = to_idx(pos.x, h);
    const index_t pj = to_idx(pos.y, h);
    const index_t pk = to_idx(pos.z, h);

    // Bounds before the grid lookup: negative coordinates wrap in index_t.
    if (is_outside_live_cells(grid, pi, pj, pk))
        return CellVerdict::OutsideLive;

    switch (grid(pi, pj, pk).state()) {
        case PIC::cs_absorptive:
            return CellVerdict::Absorptive;
        case PIC::cs_active:
            return CellVerdict::Active;
        case PIC::cs_custom:
            return CellVerdict::Custom;
    }
    return CellVerdict::Unusable;
}

// Removes the particle when the verdict is one that removes, and records why.
bool removed_for(CellVerdict verdict, Particles& particles, index_t p, const DblVector& pos, const Grid& grid,
                 RemovalTally* tally)
{
    if (verdict == CellVerdict::OutsideLive) {
        particles.remove_later(p);
        tally_faces(tally, pos, grid);
        return true;
    }
    if (verdict == CellVerdict::Absorptive) {
        particles.remove_later(p);
        if (tally != nullptr)
            ++(*tally)[RemovedAbsorbed];
        return true;
    }
    return false;
}

// The verdict on a particle whose home cell the case declared custom.
//
// A no removes it. It used to return false and leave the particle where it
// stood, which is not one of the things a boundary can do to a particle: the
// pusher skipped it, so its velocity stopped being integrated; the scatter
// skipped it, so its charge and current left the density the fields are solved
// from; the half-step drift moved it anyway, because that pass tests only
// whether the slot is live (particle_mover.cpp, move_particles_full_time); and the
// per-group dumps went on scattering it, so it stayed visible in exactly the
// files a reader would check. The result was a particle drifting in a straight
// line at half the rate, present in the diagnostics and absent from the physics,
// for the rest of the run (docs/audits/Code_Audit_2026-09-05.md, 3).
//
// Removal is also the only answer the hook can express. The particle crosses
// into the script by value, so a case cannot reflect or re-place it there --
// see lua_validate_particle. A validator that is missing or raises throws from
// inside and does not come back here.
//
// An answer the trial pass already got for this particle, at this position and
// velocity, is taken as it is; the hook is asked only when there is none.
bool passes_custom_cell(Particles& particles, index_t p, const Particle& particle, RemovalTally* tally,
                        ValidatorAnswer answer)
{
    const bool accepted =
        answer == ValidatorAnswer::NotAsked ? lua_validate_particle(particle) : answer == ValidatorAnswer::Accepted;
    if (accepted)
        return true;

    particles.remove_later(p);
    if (tally != nullptr)
        ++(*tally)[RemovedRejected];
    return false;
}
} // namespace

/*********************************************************
 * Check if particle is active.                           *
 * equation of motion is solved for active particles only *
 * return true if particles is active, otherwise - false  *
 *********************************************************/
// Classified on the raw (double) position, not on the cell indices: those are
// unsigned, so a particle that crossed a LOW face has a negative coordinate that
// wraps to a huge index and would be reported as having crossed the HIGH one.
void tally_faces(RemovalTally* tally, const DblVector& pos, const Grid& grid)
{
    if (tally == nullptr)
        return;

    const double h = PIC::Config::h();

    if (pos.x < guard_cells * h) ++(*tally)[RemovedXLo];
    if (pos.x >= hi_limit(grid.size_x()) * h) ++(*tally)[RemovedXHi];
    if (pos.y < guard_cells * h) ++(*tally)[RemovedYLo];
    if (pos.y >= hi_limit(grid.size_y()) * h) ++(*tally)[RemovedYHi];
    if (pos.z < guard_cells * h) ++(*tally)[RemovedZLo];
    if (pos.z >= hi_limit(grid.size_z()) * h) ++(*tally)[RemovedZHi];
}

bool is_particle_can_scatter(Particles& particles, index_t p, const Grid& grid, const DblVector& dr, RemovalTally* tally)
{
    if (particles.is_inactive(p))
        return false;

    const DblVector pos = particles[p].r + dr;
    return !removed_for(cell_verdict(grid, pos), particles, p, pos, grid, tally);
}

// The two scatter kernels used to carry a copy each of this check, the Standard
// one described as the dr = 0 case of is_particle_can_scatter; both now read the
// one verdict, and so does particle_would_move below.
bool is_particle_can_move(Particles& particles, index_t p, const Grid& grid, RemovalTally* tally,
                          ValidatorAnswer answer)
{
    if (particles.is_inactive(p))
        return false;

    const Particle&   particle = particles[p];
    const CellVerdict verdict  = cell_verdict(grid, particle.r);
    if (removed_for(verdict, particles, p, particle.r, grid, tally))
        return false;
    if (verdict == CellVerdict::Active)
        return true;
    if (verdict == CellVerdict::Custom)
        return passes_custom_cell(particles, p, particle, tally, answer);
    return false;
}

bool is_particle_can_move_standard(Particles& particles, index_t p, const Grid& grid, RemovalTally* tally,
                                   ValidatorAnswer answer)
{
    return is_particle_can_move(particles, p, grid, tally, answer);
}

bool particle_would_move(const Grid& grid, const Particle& particle, ValidatorAnswer& answer)
{
    answer = ValidatorAnswer::NotAsked;
    switch (cell_verdict(grid, particle.r)) {
        case CellVerdict::Active:
            return true;
        case CellVerdict::Custom:
            answer = lua_validate_particle(particle) ? ValidatorAnswer::Accepted : ValidatorAnswer::Rejected;
            return answer == ValidatorAnswer::Accepted;
        default:
            return false;
    }
}

bool particle_would_scatter(const Grid& grid, const DblVector& pos)
{
    const CellVerdict verdict = cell_verdict(grid, pos);
    return verdict != CellVerdict::OutsideLive && verdict != CellVerdict::Absorptive;
}

bool is_step_within_limit(const DblVector& dr)
{
    if (PIC::Config::CFL_severity() == PIC::CFLSeverity::Ignore)
        return true;

    // NaN/Inf in dr is NOT caught by (abs(NaN) > h_2), which is false in IEEE
    // 754, so finiteness is tested on its own first.
    const double h_2 = PIC::Config::h_2();
    return is_finite(dr) && std::abs(dr.x) <= h_2 && std::abs(dr.y) <= h_2 && std::abs(dr.z) <= h_2;
}

bool check_particle_move(const Particle& particle, const Grid& grid, const DblVector& dr)
{
    if (is_step_within_limit(dr))
        return true;

    const double h            = PIC::Config::h();
    const double h_2          = PIC::Config::h_2();
    const bool   dr_nonfinite = !is_finite(dr);

    // ── Diagnostics ────────────────────────────────────────────────────────
    const index_t step = PIC::Config::current_time_step();

    // BUG FIX: clamp cell indices before any grid access to avoid out-of-bounds UB.
    // particle.r may be outside the grid if it was already in bad state.
    const index_t pi = std::min(std::max(to_idx(particle.r.x, h), index_t(0)), grid.size_x() - 1);
    const index_t pj = std::min(std::max(to_idx(particle.r.y, h), index_t(0)), grid.size_y() - 1);
    const index_t pk = std::min(std::max(to_idx(particle.r.z, h), index_t(0)), grid.size_z() - 1);

    // from_grid_to_point also uses to_idx internally; only safe when r is inside domain.
    Grid::NodeType point_val;
    const bool     r_inside = particle.r.x >= 0.0 && particle.r.x < grid.size_x() * h && particle.r.y >= 0.0
                          && particle.r.y < grid.size_y() * h && particle.r.z >= 0.0 && particle.r.z < grid.size_z() * h;
    if (r_inside)
        PIC::from_grid_to_point(grid, particle.r, point_val);

    const int         tid = omp_get_thread_num();
    // Rank as well as thread: under MPI the same thread number exists in every
    // rank, and without the suffix they would append to one file (see
    // Config::rank_suffix). Empty in a serial run.
    const std::string log_file_name =
        fmt::format("opic_thread_{}{}_check_particle_move_err.log", tid, PIC::Config::rank_suffix());
    std::ofstream     ofs_log(log_file_name, std::ios_base::app);

    if (ofs_log) {
        fmt::print(ofs_log,
                   "Step = {}:\n"
                   "\t{}: particle shift dr should be < h/2 and finite:\n"
                   "\tparticle's home cell = ({}, {}, {});\n"
                   "\tgrid size = ({} x {} x {});\n"
                   "\tdr = ({}, {}, {}),\n"
                   "\tdr.abs() = {}; h/2 = {};\n"
                   "\tparticle group={} at ({}, {}, {})\n"
                   "\tparticle velocity: vx={}, vy={}, vz={}\n"
                   "\tgrid values at particle position{}:\n"
                   "\t\t B = {}, Bx = {}, By = {}, Bz = {}\n"
                   "\t\t E = {}, Ex = {}, Ey = {}, Ez = {}\n"
                   "\t\t NP = {}, UPx = {}, UPy = {}, UPz = {}\n"
                   "\t\t UEx = {}, UEy = {}, UEz = {}\n"
                   "\t\t cell state = {} (0 - active, 1 - absorptive, 2 - custom)\n",

                   step,
                   dr_nonfinite ? "NaN/Inf in dr" : "CFL violation",
                   pi,
                   pj,
                   pk,
                   grid.size_x(),
                   grid.size_y(),
                   grid.size_z(),
                   dr.x,
                   dr.y,
                   dr.z,
                   dr.abs(),
                   h_2,
                   particle.group_id,
                   particle.r.x,
                   particle.r.y,
                   particle.r.z,
                   particle.v.x,
                   particle.v.y,
                   particle.v.z, // velocity — key for diagnosis
                   r_inside ? "" : " (clamped — particle outside domain)",
                   point_val.B.abs(),
                   point_val.B.x,
                   point_val.B.y,
                   point_val.B.z,
                   point_val.E.abs(),
                   point_val.E.x,
                   point_val.E.y,
                   point_val.E.z,
                   point_val.NP,
                   point_val.UP.x,
                   point_val.UP.y,
                   point_val.UP.z,
                   point_val.UE.x,
                   point_val.UE.y,
                   point_val.UE.z,
                   static_cast<int>(grid(pi, pj, pk).state()));
    }

    return false;
}
