#pragma once

// The top-level hybrid PIC driver. The step itself is documented above
// simulate() in sim_loop.cpp; its parts live in:
//   particle_push.h   - pushers, kappa friction, scatter of one particle;
//   particle_mover.h  - the half- and full-step movers over all particles;
//   grid_moments.h    - moments on the grid and the density floor;
//   field_solver.h    - Faraday, Ohm's law and the time-centred field pieces.
//
// The ions are advanced by a leapfrog; the field is not. E is an algebraic
// function of B through Ohm's law, so a half advanced with the E at its start
// is the explicit Euler step, unconditionally amplifying on the whistler
// branch. Each half is instead one or more time-centred pieces; see
// advance_magnetic_field_piece.

#include "core/field_solver.h"
#include "core/grid_moments.h"
#include "core/particle_mover.h"
#include "core/particle_push.h"
#include "core/solver_workspace.h"
#include "grid/grid.h"

namespace PIC {

// One driver for serial and MPI replicated-grid runs. In MPI mode each rank
// holds the full grid and a slice of the particles: moments are summed across
// ranks after each scatter, files are written by the root rank, and
// per-particle diagnostics are skipped (there is no gather step).
//
// A session configured through io/checkpoint.h may end early, after writing a
// checkpoint, or start where an earlier session ended; the outcome says which
// of the two ends the run reached.
enum class SimulationOutcome
{
    Completed,   // every step made
    Checkpointed // stopped on request, the state written to checkpoint.opic
};
SimulationOutcome simulate(Grid& grid, Particles& particles);

} // namespace PIC
