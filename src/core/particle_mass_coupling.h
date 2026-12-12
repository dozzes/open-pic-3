#pragma once
#include "grid/grid.h"
#include "core/gather_scatter.h"
#include "core/solver_workspace.h"
#include <array>
#include <vector>
namespace PIC::ParticleMass {
// Deposited state is owned by the grid and previous accepted state by its solver workspace.
void                                       reset(std::vector<DensityGrid>&);
void                                       deposit(DensityGrid&, const DblVector&, double);
void                                       collect(Grid&, const std::vector<DensityGrid>&);
void                                       save(const Grid&, SolverWorkspace&);
void                                       average(Grid&, const SolverWorkspace&);
bool                                       prepare(Grid&);
const std::vector<std::array<double, 12>>& weights(const Grid&);
} // namespace PIC::ParticleMass
