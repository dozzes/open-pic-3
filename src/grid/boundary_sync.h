#pragma once

#include "util/opic_fwd.h"

#include <string>

struct Density;
using DensityGrid = GridContainer<Density>;

/*
 * Non-perturbed ("zero gradient") boundary layers of the staggered C-grid.
 *
 * The solver writes only interior nodes; the layers outside are filled by
 * mirroring the interior about the wall. There is one pair of wall planes for
 * the whole grid -- x = 2h at the low face and x = (s-2)h at the high one,
 * with s the last index -- and the cell-centred quantities are what fixes
 * them. What differs between fields is not the wall but which of their nodes
 * fall outside it, and that follows from where the node sits inside its cell:
 *
 *   - half-integer along an axis: nodes at (m+1/2)h. This is a scalar (NP, Te,
 *     eta) along every axis; a face-centred component (UP, UE, E) along the two
 *     axes it is NOT normal to; an edge-centred component (B) along the one
 *     axis it is parallel to. Nodes 0 and 1 lie outside the low wall and mirror
 *     onto node 2; nodes s-2, s-1 and s lie outside the high wall and mirror
 *     onto node s-3.
 *
 *   - integer along an axis: nodes at m*h, so node 2 sits exactly on the low
 *     wall and node s-2 exactly on the high one. Those two are the wall itself
 *     and stay live; nodes 0 and 1 mirror onto node 3, nodes s-1 and s onto
 *     node s-3.
 *
 * A face-centred component is integer along its own axis and half-integer
 * across, an edge-centred one is the other way round, so the two staggerings
 * need opposite tables and the same rule cannot serve both. Applying the
 * edge-centred table to E, UE and UP -- as this did until 2026-09-07 -- put
 * their flattening half a cell off the wall the magnetic field and the density
 * were flattened at, which leaves a curl on the wall plane where the boundary
 * condition promises none. Reading the high source from node s-2 -- as every
 * half-integer axis did until the same date -- read a node that is itself
 * outside the high wall.
 *
 * This has nothing to do with the guard layer that decides which cells hold
 * live particles (src/core/check_particle.cpp): that rule is about particles
 * leaving the box, this one about fields having no neighbour to differentiate
 * against. Do not fold the two together.
 *
 * The three face sweeps overlap along the edges and at the corners, where a
 * node belongs to two or three faces at once. Every sweep clamps all three
 * ghost indices, not only the one it extends along, so a node outside two or
 * three walls reads the diagonal live neighbour. Integer indices on a wall
 * stay on that wall, including when another axis is outside: moving those
 * live sources inward changes tangential data and can destroy the divergence
 * preservation of the Faraday update. Every source lies outside all layers
 * being written; no sweep
 * reads what another has written, and sweeps
 * that touch the same node write the same value, so the order they run in
 * does not change the result. Extending along one axis only, as this once
 * did, let a corner inherit an already-forced neighbour: a copy of a copy,
 * which cascaded along the diagonals and blew up a domain edge in a finite-Te
 * run (2026-07-20).
 */
void sync_boundary_scalar(Grid& grid, const std::string& field);
void sync_boundary_scalar(DensityGrid& grid, const std::string& field);

void sync_boundary_vector(Grid& grid, const std::string& field);
void sync_boundary_vector(DensityGrid& grid, const std::string& field);

// The same rule applied to the three deposition accumulators at once -- NP, UP
// and the weight UP_NP that turns UP into a velocity. One entry point rather
// than three calls at the call site, because taking two of the three would be
// worse than taking none: the smoothing kernel is the same for all three, and a
// stencil that reads a filled layer for the momentum and an unfilled one for
// its weight produces a velocity that is neither.
//
// The layers outside the wall are what the deposition never fills: the particle
// lattice starts a cell inside the box, so after the scatter the outermost cells
// hold only the part of a first-row particle's weight that spilled across the
// wall -- an eighth of a cell's worth against seven eighths in the cell it came
// from. That is not a density, it is the remainder of one, and the boundary
// conditions replace it later in the step. A smoothing pass that runs before
// they do reads it as data and drags the first live cell down with it, which is
// why this is called from filter_sources and not left to the end of the step.
void sync_boundary_sources(Grid& grid);
void sync_boundary_sources(DensityGrid& grid);

// The same rule for a face-centred vector that lives in a flat array instead of
// in the grid, laid out as ((i*size_y) + j)*size_z + k. The hyper-resistive
// corrector builds an auxiliary electric field there and has to give it the
// ghost layers the grid's own E is given before the induction step reads it:
// without them the corrector's increment stops one node short of the range the
// divergence of B is taken over, and the divergence of a field it may not touch
// on one side is no longer the divergence of a curl. Passing the sizes rather
// than a grid is what lets a caller that owns only the array use the rule
// instead of writing a second copy of it.
void sync_boundary_face_vector(std::vector<DblVector>& field, index_t size_x, index_t size_y, index_t size_z);
