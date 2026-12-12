#pragma once
#include <array>
#include <memory>
#include <vector>
namespace PIC {
// One CompatibleQuadratic ion deposit: the position in units of the grid step
// and the charge. Its 27 moments are formed when the thread grids are collected.
struct MassDeposit
{
    double x, y, z, q;
};
struct MassDepositPool;
// Owned by one grid. Deposited quantities are separate from Cell's stable
// layout; all pair and contraction buffers below are rebuildable caches.
struct ParticleMassData
{
    std::vector<std::array<double, 27>> moments;
    std::vector<std::array<double, 12>> coupling;
    std::vector<std::array<double, 9>>  first;
    std::vector<std::array<double, 6>>  second;
    // Thread grids only: the pass's deposits in the order made, in fixed-size
    // blocks drawn from a pool the thread grids share. Memory follows the
    // particle count, not threads times nodes. lost marks a deposit that
    // found no block; the trial pass drops a particle's exceptions.
    std::vector<std::vector<MassDeposit>> deposits;
    std::shared_ptr<MassDepositPool>      pool;
    bool                                  lost  = false;
    bool                                  dirty = true;
};
} // namespace PIC
