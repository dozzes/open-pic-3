#pragma once

// One ion's velocity update and its deposit onto the moment grid.

#include "core/gather_scatter.h"
#include "grid/grid.h"
#include "particles/particles.h"

namespace PIC {
struct SolverWorkspace;

// Temporarily expose the stage's effective ion force to both pushers and the
// existing gather/energy ledger. Caller applies its normal E boundary callback
// while this scope is active. Full physical E is restored even on exception;
// induction and field diagnostics always consume that restored physical field.
class IonPushFieldScope
{
  public:
    IonPushFieldScope(Grid& grid, SolverWorkspace& workspace);
    ~IonPushFieldScope();
    IonPushFieldScope(const IonPushFieldScope&)            = delete;
    IonPushFieldScope& operator=(const IonPushFieldScope&) = delete;
    bool               active() const noexcept { return active_; }

  private:
    Grid&            grid_;
    SolverWorkspace& workspace_;
    bool             active_ = false;
};

// Velocity over the whole step, (n-1)*tau -> n*tau, with the selected pusher in
// the field at (n-1/2)*tau, where the positions stand; then the kappa drag.
// When gathered_electric_field is given, it receives the E the pusher used.
void push_particle(const Grid& grid, Particle& particle, DblVector* gathered_electric_field = nullptr);
void push_particle_Boris(const Grid& grid, Particle& particle);

// Ion side of the kappa friction; a no-op unless the closure is kappa_mode().
void apply_kappa_ion_friction(const Grid& grid, Particle& particle);

// Deposit with the particle's displacement dr (charge-conserving scatterers need it).
void scatter_particle(const Particle& particle, DensityGrid& grid, const DblVector& dr);
// Deposit of the instantaneous moments, for t = 0 and for diagnostics.
void scatter_particle_snapshot(const Particle& particle, DensityGrid& grid);

} // namespace PIC
