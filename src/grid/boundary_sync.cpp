#include "grid/boundary_sync.h"

#include "grid/grid.h"

#include <stdexcept>
#include <string>

// The rule these sweeps implement, and why the interior index is clamped, are
// written down in boundary_sync.h.

namespace {

// Every sweep reads a node three layers inside the face it fills, so a
// direction thinner than this has no interior left to read from -- and, the
// indices being unsigned, would wrap instead of failing.
constexpr index_t min_nodes = 7;

// Each of the six face loops below carries an omp parallel for on its outer
// index, and the clamp is what makes that safe rather than merely plausible.
// Within one loop no two iterations write the same node: the loop runs over
// the two indices tangential to its face and writes only its own (i,j), (i,k)
// or (j,k) column. Across loops the nodes DO overlap along the edges and at
// the corners, which is why the three stay sequential -- and why every source
// index is clamped into the live range on all three axes, not just the one the
// sweep extends along. Only ghost indices are replaced: a live integer wall
// index stays on the wall. No source belongs to a layer any loop writes, so no
// loop can read a node an earlier loop wrote, in any order its threads run.
//
// This is the second half of a fix that stopped halfway. The sweeps were Lua
// until 2026-08-21, walking ~60k boundary nodes per face through grid:at() one
// crossing at a time, which was most of a field substep; moving them into the
// engine cut the crossings but left them on one thread while every solver pass
// around them was already threaded. At 218 substeps a substep spends more work
// on one thread here than it spreads over all threads in Faraday, Ohm's law
// and the electron velocity together.

void check_size(index_t size_x, index_t size_y, index_t size_z)
{
    if (size_x >= min_nodes && size_y >= min_nodes && size_z >= min_nodes)
        return;
    throw std::runtime_error("boundary sync needs at least " + std::to_string(min_nodes)
                             + " nodes in every direction, this grid is " + std::to_string(size_x) + "x"
                             + std::to_string(size_y) + "x" + std::to_string(size_z));
}

// One axis of the wall condition: which interior node the ghosts mirror onto at
// each end, and where the high face's ghosts begin. A half-integer node lies
// off the wall plane and is a ghost; an integer node lands on it and stays
// live, which is the whole of the difference between the two staggerings.
struct AxisRule
{
    index_t src_lo;   // interior source for the low ghosts, always layers {0,1}
    index_t src_hi;   // interior source for the high ghosts
    index_t ghost_hi; // lowest ghost index at the high face

    index_t clamp(index_t idx) const
    {
        // The source of a ghost is not the end of the live range: integer
        // wall nodes 2 and s-2 must also remain valid tangential sources.
        return idx < index_t(2) ? src_lo : (idx >= ghost_hi ? src_hi : idx);
    }
};

AxisRule axis_rule(bool half_integer, index_t size)
{
    const index_t s = size - 1;
    return half_integer ? AxisRule {2, s - 3, s - 2} : AxisRule {3, s - 3, s - 1};
}

// Fills the six faces from the interior. `at` hands back a modifiable
// reference to the one number being synchronised, so the same sweep serves a
// scalar, a single vector component of the grid, and a component of a field
// that is not in the grid at all; the three rules say where that number sits
// along each axis. It is given the sizes rather than the container for that
// last reason -- nothing here reads anything but the extent.
template <class Ref>
void sweep_faces(index_t size_x, index_t size_y, index_t size_z, const AxisRule& rx, const AxisRule& ry,
                 const AxisRule& rz, Ref at)
{
    const index_t sx = size_x - 1;
    const index_t sy = size_y - 1;
    const index_t sz = size_z - 1;

#pragma omp parallel for
    for (index_t i = 0; i <= sx; ++i) {
        const index_t si = rx.clamp(i);
        for (index_t j = 0; j <= sy; ++j) {
            const index_t sj = ry.clamp(j);

            const double top = at(si, sj, rz.src_hi);
            for (index_t k = rz.ghost_hi; k <= sz; ++k)
                at(i, j, k) = top;

            const double bottom = at(si, sj, rz.src_lo);
            at(i, j, 0)         = bottom;
            at(i, j, 1)         = bottom;
        }
    }

#pragma omp parallel for
    for (index_t i = 0; i <= sx; ++i) {
        const index_t si = rx.clamp(i);
        for (index_t k = 0; k <= sz; ++k) {
            const index_t sk = rz.clamp(k);

            const double top = at(si, ry.src_hi, sk);
            for (index_t j = ry.ghost_hi; j <= sy; ++j)
                at(i, j, k) = top;

            const double bottom = at(si, ry.src_lo, sk);
            at(i, 0, k)         = bottom;
            at(i, 1, k)         = bottom;
        }
    }

#pragma omp parallel for
    for (index_t j = 0; j <= sy; ++j) {
        const index_t sj = ry.clamp(j);
        for (index_t k = 0; k <= sz; ++k) {
            const index_t sk = rz.clamp(k);

            const double top = at(rx.src_hi, sj, sk);
            for (index_t i = rx.ghost_hi; i <= sx; ++i)
                at(i, j, k) = top;

            const double bottom = at(rx.src_lo, sj, sk);
            at(0, j, k)         = bottom;
            at(1, j, k)         = bottom;
        }
    }
}

// Cell-centred quantity: half-integer along all three axes.
template <class GridT, class NodeT> void sweep_scalar(GridT& grid, double NodeT::*field)
{
    check_size(grid.size_x(), grid.size_y(), grid.size_z());

    auto at = [&grid, field](index_t i, index_t j, index_t k) -> double& { return grid.at(i, j, k).*field; };
    sweep_faces(grid.size_x(), grid.size_y(), grid.size_z(), axis_rule(true, grid.size_x()),
                axis_rule(true, grid.size_y()), axis_rule(true, grid.size_z()), at);
}

// One component of a vector. `half_x/y/z` says, axis by axis, whether the
// component's node is half-integer there; see boundary_sync.h for the two
// patterns this takes on a face and on an edge.
template <class GridT, class NodeT>
void sweep_component(GridT& grid, DblVector NodeT::*field, VectorComp comp, bool half_x, bool half_y, bool half_z)
{
    check_size(grid.size_x(), grid.size_y(), grid.size_z());

    auto at = [&grid, field, comp](index_t i, index_t j, index_t k) -> double& {
        return (grid.at(i, j, k).*field).*comp;
    };
    sweep_faces(grid.size_x(), grid.size_y(), grid.size_z(), axis_rule(half_x, grid.size_x()),
                axis_rule(half_y, grid.size_y()), axis_rule(half_z, grid.size_z()), at);
}

// A component is only ever read by its own sweep, so the three are independent
// and the order they run in does not matter.

// Face-centred vector (UP, UE, E): the component normal to a face is integer
// along its own axis and half-integer across the other two. The table is
// written out once and handed to whoever does the sweeping, because the same
// three lines are needed for a field of the grid and for a face-centred field
// that is not in the grid at all (sync_boundary_face_vector below).
template <class Sweep> void for_each_face_component(Sweep sweep)
{
    sweep(&DblVector::x, false, true, true);
    sweep(&DblVector::y, true, false, true);
    sweep(&DblVector::z, true, true, false);
}

template <class GridT, class NodeT> void sweep_face_vector(GridT& grid, DblVector NodeT::*field)
{
    for_each_face_component([&grid, field](VectorComp comp, bool half_x, bool half_y, bool half_z) {
        sweep_component(grid, field, comp, half_x, half_y, half_z);
    });
}

// Edge-centred vector (B): the component parallel to an edge is half-integer
// along its own axis and integer across the other two -- the mirror image of
// the face-centred table.
template <class GridT, class NodeT> void sweep_edge_vector(GridT& grid, DblVector NodeT::*field)
{
    sweep_component(grid, field, &DblVector::x, true, false, false);
    sweep_component(grid, field, &DblVector::y, false, true, false);
    sweep_component(grid, field, &DblVector::z, false, false, true);
}

[[noreturn]] void unknown_field(const std::string& call, const std::string& field, const std::string& known)
{
    throw std::runtime_error(call + ": this grid has no field " + field + "; it carries " + known);
}

} // namespace

void sync_boundary_scalar(Grid& grid, const std::string& field)
{
    if (field == "NP")
        sweep_scalar(grid, &Cell::NP);
    else if (field == "Te")
        sweep_scalar(grid, &Cell::Te);
    else if (field == "eta")
        sweep_scalar(grid, &Cell::eta);
    else
        unknown_field("sync_boundary_scalar", field, "NP, Te, eta");
}

void sync_boundary_scalar(DensityGrid& grid, const std::string& field)
{
    if (field == "NP")
        sweep_scalar(grid, &Density::NP);
    else
        unknown_field("sync_boundary_scalar", field, "NP");
}

void sync_boundary_vector(Grid& grid, const std::string& field)
{
    if (field == "UP")
        sweep_face_vector(grid, &Cell::UP);
    else if (field == "UE")
        sweep_face_vector(grid, &Cell::UE);
    else if (field == "E")
        sweep_face_vector(grid, &Cell::E);
    else if (field == "B")
        sweep_edge_vector(grid, &Cell::B);
    else
        unknown_field("sync_boundary_vector", field, "UP, UE, E, B");
}

void sync_boundary_vector(DensityGrid& grid, const std::string& field)
{
    if (field == "UP")
        sweep_face_vector(grid, &Density::UP);
    else
        unknown_field("sync_boundary_vector", field, "UP");
}

// NP is cell centred and UP is face centred; UP_NP is the weight deposited on
// the same faces as UP, so it takes the face-centred table too. No name
// dispatch here: the three are not a choice, they are the whole of what one
// scatter leaves behind, and the caller that needs them needs all three.
void sync_boundary_sources(Grid& grid)
{
    sweep_scalar(grid, &Cell::NP);
    sweep_face_vector(grid, &Cell::UP);
    sweep_face_vector(grid, &Cell::UP_NP);
}

void sync_boundary_sources(DensityGrid& grid)
{
    sweep_scalar(grid, &Density::NP);
    sweep_face_vector(grid, &Density::UP);
    sweep_face_vector(grid, &Density::UP_NP);
}

void sync_boundary_face_vector(std::vector<DblVector>& field, index_t size_x, index_t size_y, index_t size_z)
{
    check_size(size_x, size_y, size_z);

    const size_t expected = (size_t)size_x * size_y * size_z;
    if (field.size() != expected)
        throw std::runtime_error("sync_boundary_face_vector: the array holds " + std::to_string(field.size())
                                 + " nodes, the grid it is synchronised on has " + std::to_string(expected));

    for_each_face_component([&field, size_x, size_y, size_z](VectorComp comp, bool half_x, bool half_y, bool half_z) {
        auto at = [&field, comp, size_y, size_z](index_t i, index_t j, index_t k) -> double& {
            return field[((size_t)i * size_y + j) * size_z + k].*comp;
        };
        sweep_faces(size_x, size_y, size_z, axis_rule(half_x, size_x), axis_rule(half_y, size_y),
                    axis_rule(half_z, size_z), at);
    });
}
