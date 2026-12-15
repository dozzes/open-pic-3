#pragma once

// Ion moments on the grid: per-thread deposits summed, normalized to physical
// density and velocity, and floored where the scatter left a cell empty.

#include "core/gather_scatter.h"
#include "core/solver_workspace.h"
#include "grid/grid.h"

#include <optional>
#include <string>
#include <vector>

namespace PIC {

// One deposit buffer per thread of the grid's size, each allocated and first
// touched by the thread that fills it.
std::vector<DensityGrid> make_thread_density_grids(const Grid& grid);
void                     reset_thread_density_grids(std::vector<DensityGrid>& grids);
void                     collect_to_main_grid(Grid& target, const std::vector<DensityGrid>& thread_grids);

// How the density floor reports the cells it raises: one log line each, or a
// single count for the whole grid. The count is for the moments the push field
// is built from (sim_loop.cpp, step 6), which are floored on every step besides
// the deposit itself.
enum class FloorLog { PerCell, Count };

// Raw deposits -> UP, NP in physical units, boundary conditions, density floor.
// Keeps the raw face momentum in the workspace when adjoint Ohm or the energy
// budget needs it, since normalization cannot be undone.
void finalize_main_grid(Grid& grid, SolverWorkspace& workspace, FloorLog log = FloorLog::PerCell);

// The density floor on every interior cell. Ohm's law, the electron energy
// equation and the temperature reconstruction all divide by NP unless the cell
// is marked floored, so this invariant is exposed for direct testing.
void set_threshold(Grid& grid, FloorLog log = FloorLog::PerCell);

// The raw deposit on the grid (weight, face momentum, face weight), kept for
// the next step's push field. Taken after the filter and before
// finalize_main_grid, which cannot be undone.
void save_raw_deposit(const Grid& grid, SolverWorkspace& workspace);

// Replaces the raw deposit on the grid with its half-sum with the kept one. The
// trial deposit stands a whole step after the kept one, so their half-sum
// stands at the push between them (sim_loop.cpp, step 6).
void average_with_previous_deposit(Grid& grid, const SolverWorkspace& workspace);

// One group's instantaneous moments on dg_group, finalized as its dumps are,
// with the scatter Config names (save_group_grids observes CompatibleQuadratic
// with CIC). With alpha_deg, the group's particles within
// observer_turn_kept_radius() of the observer turn axis are deposited turned by
// that angle about it, and the rest not at all.
void deposit_group_observer(Grid&                     grid,
                            DensityGrid&              dg_group,
                            std::vector<DensityGrid>& thread_grids,
                            const Particles&          particles,
                            const std::string&        group_name,
                            std::optional<double>     alpha_deg = std::nullopt);

// Scatters each group's instantaneous moments and writes its grid files
// (root rank only); at t = 0 and on save steps. With save_observer_turns the
// flow background is also written turned (deposit_group_observer).
void save_group_grids(Grid& grid, DensityGrid& dg_group, std::vector<DensityGrid>& thread_grids, Particles& particles);

} // namespace PIC
