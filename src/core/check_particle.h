#pragma once

#include "util/opic_fwd.h"

#include <array>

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
    RemovalReasonCount
};

typedef std::array<size_t, RemovalReasonCount> RemovalTally;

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
bool is_particle_can_move(Particles& particles, index_t p, const Grid& grid, RemovalTally* tally = nullptr);
bool is_particle_can_move_standard(Particles& particles, index_t p, const Grid& grid, RemovalTally* tally = nullptr);

// Check if particle will be move less then h/2.
bool check_particle_move(const Particle& particle, const Grid& grid, const DblVector& dr);
