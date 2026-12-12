#pragma once

#include "util/opic_fwd.h"

#include <array>
#include <cstdint>

// Why particles left the simulation, counted per thread.
//
// Every place that calls remove_later() also fills one of these, so that the
// count in the log is the count of what actually happened. It used to be
// otherwise: the entry check below removed particles silently and only the
// end-of-move check reported, so the log showed the removals that happened in
// the first half of a step and none of those in the second. Which half a given
// departure falls into depends on how the particle spacing divides into the
// half-step, so the shortfall was not a fixed factor either -- it could be
// anything from all to none.
//
// A corner crossing counts on both faces it crossed; the reasons are therefore
// not exclusive and the total is not the number of particles.
enum RemovalReason : int
{
    RemovedXLo = 0,
    RemovedXHi,
    RemovedYLo,
    RemovedYHi,
    RemovedZLo,
    RemovedZHi,
    RemovedAbsorbed, // walked into a cell the case declared absorptive
    RemovedCFL,      // step longer than h/2, or a non-finite step
    RemovedRejected, // stood in a custom cell and the case's validator said no
    RemovalReasonCount
};

typedef std::array<size_t, RemovalReasonCount> RemovalTally;

// The case validator's answer on a particle standing in a custom cell. The
// trial pass asks it and keeps it per slot (particle_mover.cpp,
// deposit_trial_moments); the move pass that follows sees the same particle at
// the same position and velocity and takes the kept answer, so the hook runs
// once per particle and step. NotAsked makes the move pass ask for itself.
enum class ValidatorAnswer : std::uint8_t
{
    NotAsked = 0,
    Accepted,
    Rejected
};

// Records which domain faces `pos` lies outside of. Does nothing when `tally`
// is null, so the checks below can be called from contexts that do not report.
void tally_faces(RemovalTally* tally, const DblVector& pos, const Grid& grid);

/*********************************************************
 * Check if particle is active.                           *
 * equation of motion is solved for active particles only *
 * return true if particles is active, otherwise - false  *
 *********************************************************/
bool is_particle_can_scatter(Particles&    particles,
                             index_t       p,
                             const Grid&   grid,
                             const DblVector& dr,
                             RemovalTally* tally = nullptr);
bool is_particle_can_move(Particles&      particles,
                          index_t         p,
                          const Grid&     grid,
                          RemovalTally*   tally  = nullptr,
                          ValidatorAnswer answer = ValidatorAnswer::NotAsked);
bool is_particle_can_move_standard(Particles&      particles,
                                   index_t         p,
                                   const Grid&     grid,
                                   RemovalTally*   tally  = nullptr,
                                   ValidatorAnswer answer = ValidatorAnswer::NotAsked);

// Check if particle will be move less then h/2.
bool check_particle_move(const Particle& particle, const Grid& grid, const DblVector& dr);

// The same verdicts asked without acting on them, for the trial pass
// (particle_mover.cpp, deposit_trial_moments): nothing is removed, counted or
// logged. They answer from the one cell verdict the removing checks above use,
// so a trial particle is dropped exactly when the move pass would remove or
// skip the particle it copies.
//
// particle_would_move is is_particle_can_move. For a particle in a custom cell
// it asks the case's validator and hands the answer back, for the move pass to
// reuse; for any other particle the answer is NotAsked.
bool particle_would_move(const Grid& grid, const Particle& particle, ValidatorAnswer& answer);
// is_particle_can_scatter at the position after the move.
bool particle_would_scatter(const Grid& grid, const DblVector& pos);
// check_particle_move without the error log.
bool is_step_within_limit(const DblVector& dr);
