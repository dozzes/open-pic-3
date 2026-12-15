/*
Full-integer coordinates [F] are at i*h, j*h, k*h.
Half-integer coordinates [H] are at (i + 1/2)*h, (j + 1/2)*h, (k + 1/2)*h.

Charge density NP is defined at [HHH].
Ex, Ey, Ez and Jx, Jy, Jz are defined at [FHH], [HFH], [HHF].
Bx, By, Bz are defined at [HFF], [FHF], [FFH].
*/

#pragma once

#include "grid/grid.h"
#include "particles/particles.h"
#include "config/config.h"

#include <cmath>
#include <vector>
#include <string>

namespace PIC {

// Linear (cloud-in-cell) form factor along one axis.
inline double R(double x, double h)
{
    return ((fabs(x) < h) ? (1.0 - fabs(x) / h) : 0.0);
}

// Quadratic B-spline (triangular-shaped-cloud, TSC) particle form factor.
// Its support spans the nearest lattice point and its two neighbours.
inline double R_TSC(double x, double h)
{
    const double u = std::fabs(x / h);
    if (u < 0.5)
        return 0.75 - u * u;
    if (u < 1.5) {
        const double d = 1.5 - u;
        return 0.5 * d * d;
    }
    return 0.0;
}

// CompatibleQuadratic: linear along the axis a face component is staggered
// on (offset 0), quadratic along the other two.
inline double compatible_particle_axis(double offset, double x, double h)
{
    return offset == 0.0 ? R(x, h) : R_TSC(x, h);
}

// Trilinear form factor.
inline double R(double x, double y, double z, double h)
{
    return R(x, h) * R(y, h) * R(z, h);
}

// The one-axis factor of a quadratic scheme, called as factor(offset, x, h).
struct TscAxis
{
    double operator()(double, double x, double h) const { return R_TSC(x, h); }
};

struct CompatibleAxis
{
    double operator()(double offset, double x, double h) const { return compatible_particle_axis(offset, x, h); }
};

using CellVectorValue = DblVector Cell::*;
using CellScalarValue = double    Cell::*;

// Nearest point on a lattice whose samples are located at (i+offset)*h.
// Ties are assigned to the upper index, matching the usual floor(x+1/2)
// NGP convention. Callers only use this for particles already inside the
// guarded simulation domain, so the unsigned index cannot underflow.
inline index_t nearest_grid_index(double x, double h, double offset)
{
    return static_cast<index_t>(std::floor(x / h - offset + 0.5));
}

// The 3 x 3 x 3 nodes of a quadratic stencil on the lattice (n + offset) h.
// base[a] is the node nearest to the point along axis a, and weight[a][m] is
// the factor of node base[a] + m - 1. The indices are signed because near the
// low wall the stencil reaches below zero.
struct QuadraticStencil
{
    long long base[3];
    double    weight[3][3];
};

template <class AxisFactor>
QuadraticStencil quadratic_stencil(const DblVector& point, double h, double ox, double oy, double oz, AxisFactor factor)
{
    const double     position[3] = {point.x, point.y, point.z};
    const double     offset[3]   = {ox, oy, oz};
    QuadraticStencil stencil;
    for (int a = 0; a < 3; ++a) {
        const auto base = static_cast<long long>(std::floor(position[a] / h - offset[a] + 0.5));
        stencil.base[a] = base;
        for (int m = 0; m < 3; ++m)
            stencil.weight[a][m] = factor(offset[a], ((base + (m - 1)) + offset[a]) * h - position[a], h);
    }
    return stencil;
}

// Calls visit(i, j, k, wx, wy, wz) for every stencil node inside the grid
// whose weight is not zero. Nodes outside the grid are dropped, not folded back.
//
// Along an integer-centred axis CompatibleQuadratic has the linear weight, and
// one of its three nodes is always outside the support. A zero-weight node
// would add an exact zero to a sum or to a moment, so skipping its plane
// changes no bit: E and the face moments visit 18 nodes instead of 27, B 12.
template <class GridT, class Visit>
void for_each_stencil_node(const GridT& grid, const QuadraticStencil& stencil, Visit visit)
{
    const long long pi = stencil.base[0], pj = stencil.base[1], pk = stencil.base[2];
    for (long long i = pi - 1; i <= pi + 1; ++i) {
        const double wx = stencil.weight[0][i - pi + 1];
        if (wx == 0.0)
            continue;
        for (long long j = pj - 1; j <= pj + 1; ++j) {
            const double wy = stencil.weight[1][j - pj + 1];
            if (wy == 0.0)
                continue;
            for (long long k = pk - 1; k <= pk + 1; ++k) {
                const double wz = stencil.weight[2][k - pk + 1];
                if (wz == 0.0)
                    continue;
                if (i < 0 || j < 0 || k < 0 || i >= static_cast<long long>(grid.size_x())
                    || j >= static_cast<long long>(grid.size_y()) || k >= static_cast<long long>(grid.size_z()))
                    continue;
                visit(static_cast<index_t>(i), static_cast<index_t>(j), static_cast<index_t>(k), wx, wy, wz);
            }
        }
    }
}

// Interpolates B (edge-centred) to a particle position.
void gather_edge(const Grid& grid, const DblVector& at_point, CellVectorValue val, DblVector& ret_vec);

// Interpolates a face-centred vector (E, UP, UE) to a particle position.
void gather_face(const Grid& grid, const DblVector& at_point, CellVectorValue val, DblVector& ret_vec);

// The part of each face-centred interpolation stencil that carries a field.
//
// Ohm's law leaves E, and with it UE, at exactly zero on every face it holds:
// inside a body, and at the density floor when the case asks for it (see
// face_has_plasma in core/field_solver.h). For a force that is what the model
// says: no field, no force. For anything that reads the interpolated UE as a
// velocity to be dragged towards, a held face instead reads as electrons at
// rest, and an ion beside a cavity is braked towards zero rather than towards
// the plasma next to it.
//
// Returning the live weight lets such a caller scale its rate by the part of
// the stencil that actually has electrons in it: the interpolated UE is already
// the sum over live faces alone, so dividing by this weight recovers their mean
// and multiplying the rate by it leaves a stencil with no live face exerting no
// force at all. Same nodes and same weights as gather_face, component by
// component.
void gather_face_live_weight(const Grid&               grid,
                             const Config::Parameters& params,
                             const DblVector&          at_point,
                             DblVector&                ret_weight);

// Interpolates a cell-centred scalar (NP, Te) to a particle position.
double gather_center(const Grid& grid, const DblVector& at_point, CellScalarValue val);

// Interpolates every field of a cell to a point.
void from_grid_to_point(const Grid& grid, const DblVector& vec_to_point, Grid::NodeType& val_at_point);

// Offsets, in cells, of each staggered lattice from the integer nodes.
// clang-format off
struct FaceXCentering { static constexpr double x() { return 0.0; } static constexpr double y() { return 0.5; } static constexpr double z() { return 0.5; } };
struct FaceYCentering { static constexpr double x() { return 0.5; } static constexpr double y() { return 0.0; } static constexpr double z() { return 0.5; } };
struct FaceZCentering { static constexpr double x() { return 0.5; } static constexpr double y() { return 0.5; } static constexpr double z() { return 0.0; } };
struct EdgeXCentering { static constexpr double x() { return 0.5; } static constexpr double y() { return 0.0; } static constexpr double z() { return 0.0; } };
struct EdgeYCentering { static constexpr double x() { return 0.0; } static constexpr double y() { return 0.5; } static constexpr double z() { return 0.0; } };
struct EdgeZCentering { static constexpr double x() { return 0.0; } static constexpr double y() { return 0.0; } static constexpr double z() { return 0.5; } };
struct CellCentering  { static constexpr double x() { return 0.5; } static constexpr double y() { return 0.5; } static constexpr double z() { return 0.5; } };
struct NodeCentering  { static constexpr double x() { return 0.0; } static constexpr double y() { return 0.0; } static constexpr double z() { return 0.0; } };
// clang-format on

// Interpolates read(i, j, k), sampled on the lattice Centering, to at_point.
// NGP reads the nearest node, the two quadratic schemes weight 27 nodes with
// factor along each axis, and every other scheme is trilinear.
template <class Centering, class GridT, class Read, class AxisFactor>
double gather_lattice(const GridT& grid, const DblVector& at_point, Read read, AxisFactor factor)
{
    const double     h   = grid.step();
    const ScatterAlg alg = Config::scatter_alg();

    if (alg == ScatterAlg::NGP)
        return read(nearest_grid_index(at_point.x, h, Centering::x()),
                    nearest_grid_index(at_point.y, h, Centering::y()),
                    nearest_grid_index(at_point.z, h, Centering::z()));

    double ret_val = 0.0;
    if (alg == ScatterAlg::TSC || alg == ScatterAlg::CompatibleQuadratic) {
        const auto stencil = quadratic_stencil(at_point, h, Centering::x(), Centering::y(), Centering::z(), factor);
        for_each_stencil_node(grid, stencil, [&](index_t i, index_t j, index_t k, double wx, double wy, double wz) {
            ret_val += read(i, j, k) * wx * wy * wz;
        });
        return ret_val;
    }

    const index_t pi = to_idx(at_point.x, h, Centering::x());
    const index_t pj = to_idx(at_point.y, h, Centering::y());
    const index_t pk = to_idx(at_point.z, h, Centering::z());
    for (index_t i = pi; i != pi + 2; ++i)
        for (index_t j = pj; j != pj + 2; ++j)
            for (index_t k = pk; k != pk + 2; ++k)
                ret_val += read(i, j, k)
                           * R((i + Centering::x()) * h - at_point.x,
                               (j + Centering::y()) * h - at_point.y,
                               (k + Centering::z()) * h - at_point.z,
                               h);
    return ret_val;
}

// One component of a staggered vector. CompatibleQuadratic gathers it with the
// mixed linear/quadratic weights it deposits the face moments with, so that
// gather and deposit stay adjoint.
template <class Centering, class GridT, class Read>
double gather_component(const GridT& grid, const DblVector& at_point, Read read)
{
    if (Config::scatter_alg() == ScatterAlg::CompatibleQuadratic)
        return gather_lattice<Centering>(grid, at_point, read, CompatibleAxis{});
    return gather_lattice<Centering>(grid, at_point, read, TscAxis{});
}

template <class Centering, class GridT>
double gather_vector(const GridT& grid, const DblVector& at_point, DblVector GridT::NodeType::* vec, double DblVector::* comp)
{
    return gather_component<Centering>(grid, at_point, [&](index_t i, index_t j, index_t k) {
        return grid(i, j, k).*vec.*comp;
    });
}

template <class Centering, class GridT>
double gather_vector(
    const GridT& grid, double x, double y, double z, DblVector GridT::NodeType::* vec, double DblVector::* comp)
{
    return gather_vector<Centering>(grid, DblVector(x, y, z), vec, comp);
}

template <class GridT>
void gather_face(const GridT& grid, const DblVector& at_point, DblVector GridT::NodeType::* val, DblVector& ret_vec)
{
    ret_vec.x = gather_vector<PIC::FaceXCentering>(grid, at_point, val, &DblVector::x);
    ret_vec.y = gather_vector<PIC::FaceYCentering>(grid, at_point, val, &DblVector::y);
    ret_vec.z = gather_vector<PIC::FaceZCentering>(grid, at_point, val, &DblVector::z);
}

// A scalar is quadratic along all three axes under both quadratic schemes.
template <class Centering, class GridT>
double gather_scalar(const GridT& grid, const DblVector& at_point, double GridT::NodeType::* val)
{
    return gather_lattice<Centering>(
        grid, at_point, [&](index_t i, index_t j, index_t k) { return grid(i, j, k).*val; }, TscAxis{});
}

using DensityGrid = GridContainer<Density>;

// Deposit one particle's charge on NP and its current on UP and UP_NP, each
// on the lattice its field is gathered from. dr is the displacement still to
// be applied to particle.r.
void scatter_particle_std(const Particle& particle, DensityGrid& grid, const DblVector& dr);
void scatter_particle_ngp(const Particle& particle, DensityGrid& grid, const DblVector& dr);
void scatter_particle_compatible(const Particle& particle, DensityGrid& grid, const DblVector& dr);
void scatter_particle_tsc(const Particle& particle, DensityGrid& grid, const DblVector& dr);

// Run a Lua boundary hook, on the global grid or on a density grid.
void set_boundary_conditions(const std::string& lua_func_name);
void set_boundary_conditions(const std::string& lua_func_name, DensityGrid& dg);
void set_boundary_conditions(const std::string& lua_func_name, DensityGrid& dg, const std::string& group_name);

} // namespace PIC
