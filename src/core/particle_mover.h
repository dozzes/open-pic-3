#pragma once

#include "core/check_particle.h"
#include "core/gather_scatter.h"
#include "grid/grid.h"

#include <istream>
#include <ostream>
#include <string>
#include <vector>

namespace PIC {

// Step n of the run (sim_loop.cpp) pushes at (n - 1/2)*tau, where the positions
// stand: V (n-1)*tau -> n*tau, then R (n-1/2)*tau -> n*tau, depositing the
// moments at n*tau into one density grid per thread. Works on the named group
// (or all particles). Removes particles that leave the box or break the step
// limit and reports why, per save window. validator_answers, when given, are
// the ones deposit_trial_moments kept this step, one per slot.
void move_particles_half_time(std::vector<DensityGrid>&           density_grids,
                              const Grid&                         grid,
                              Particles&                          particles,
                              const std::string&                  group_name,
                              const std::vector<ValidatorAnswer>* validator_answers       = nullptr,
                              const std::vector<DblVector>*       physical_electric_field = nullptr);

// The same push and deposit on copies of all live particles, which are then
// thrown away: the deposit the field the particles are pushed with is built
// from (sim_loop.cpp, step 6). A copy is dropped where move_particles_half_time
// would remove or skip its particle; nothing is removed, counted or logged, and
// the particles themselves are not touched. The case validator's answers on
// particles in custom cells are kept in validator_answers, one per slot, for
// the move pass to reuse instead of asking again.
void deposit_trial_moments(std::vector<DensityGrid>&     density_grids,
                           const Grid&                   grid,
                           const Particles&              particles,
                           std::vector<ValidatorAnswer>& validator_answers);

// R: half a step on the current velocity, for the named group (or all
// particles). Opens step n: the positions go from (n-1)*tau to (n-1/2)*tau,
// where the push stands.
void move_particles_full_time(const Grid& grid, Particles& particles, const std::string& group_name);

// Reports the removals of a window that did not end on a save step.
void flush_removal_report();

// The removal tally of the save window in progress, for the checkpoint
// (io/checkpoint.h): a run stopped mid-window reports the whole window after
// it resumes, not two halves of it.
void save_removal_window(std::ostream& out);
void load_removal_window(std::istream& in);

} // namespace PIC
