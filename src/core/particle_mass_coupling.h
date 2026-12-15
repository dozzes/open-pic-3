#pragma once

#include "grid/grid.h"
#include "core/gather_scatter.h"
#include "core/solver_workspace.h"

#include <array>
#include <vector>

// The particle mass that the mass-coupled Pair2 operator (CompatibleQuadratic
// deposition) uses in place of a product of face densities. Each ion leaves a
// record of its position and charge; collect() turns the records into 27
// quadratic moments per cell, and prepare() contracts those into four corner
// weights per edge and axis. The deposited state lives on the grid; the state
// accepted at the previous step lives in the solver workspace.
namespace PIC::ParticleMass {

// Clears the thread grids' records before a deposition pass. Under any other
// deposition it drops the mass state altogether.
void reset(std::vector<DensityGrid>& thread_grids);

// Records an ion of charge q at position r on a thread grid.
void deposit(DensityGrid& grid, const DblVector& r, double q);

// Sums every thread's records into the moments of the global grid, bit for
// bit as if each thread had kept a dense moment grid.
void collect(Grid& grid, const std::vector<DensityGrid>& thread_grids);

// save() keeps the moments of the accepted step; average() replaces the
// current moments by their mean with them, as for the other moments.
void save(const Grid& grid, SolverWorkspace& workspace);
void average(Grid& grid, const SolverWorkspace& workspace);

// Builds the edge weights from the current moments if they changed. Returns
// false when the deposition is not CompatibleQuadratic, so the operator falls
// back to face densities.
bool prepare(Grid& grid);

// Per cell, four corner weights for each of the three edge axes, at
// [4 * axis + corner]. Valid after prepare() returned true.
const std::vector<std::array<double, 12>>& weights(const Grid& grid);

} // namespace PIC::ParticleMass
