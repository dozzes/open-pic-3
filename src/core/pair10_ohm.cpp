// Periodic/all-live native Pair10 motional kernel. The caller supplies the
// physical current W=Jdep-JAmpere, with JAmpere formed by the matched C*.
// No Q correction, curl evaluation, pressure, resistivity or field publishing
// is performed here.
#include "core/pair10_ohm.h"
#include "core/field_solver.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace PIC {

namespace {

using Position10        = std::array<index_t, 3>;
using PeriodicIndices10 = std::array<std::vector<std::array<index_t, 11>>, 3>;

// Lagrange values at 1/2 on integer nodes -4..5. Equivalently these
// interpolate to zero from native source offsets -9/2,-7/2,...,+9/2.
constexpr double source_weight10[10] = {35.0 / 65536,
                                        -405.0 / 65536,
                                        2268.0 / 65536,
                                        -8820.0 / 65536,
                                        39690.0 / 65536,
                                        39690.0 / 65536,
                                        -8820.0 / 65536,
                                        2268.0 / 65536,
                                        -405.0 / 65536,
                                        35.0 / 65536};

// Lagrange values at 1/4 on integer nodes -4..5. Values at 3/4 are the
// reverse array. All constants are exact binary rationals; the exact
// Fraction script verifies every polynomial moment through degree nine.
constexpr double quarter_weight10[10]  = {13585.0 / 33554432,
                                          -159885.0 / 33554432,
                                          923780.0 / 33554432,
                                          -3879876.0 / 33554432,
                                          29099070.0 / 33554432,
                                          9699690.0 / 33554432,
                                          -2771340.0 / 33554432,
                                          755820.0 / 33554432,
                                          -138567.0 / 33554432,
                                          12155.0 / 33554432};
constexpr double linear_weight10[2][2] = {{.75, .25}, {.25, .75}};

// Wraps an index onto the interior 1..N-2, whose period is N-2.
index_t wrap10(long long value, index_t full_extent)
{
    const auto period  = static_cast<long long>(full_extent) - 2;
    auto       residue = (value - 1) % period;
    if (residue < 0)
        residue += period;
    return static_cast<index_t>(1 + residue);
}

std::size_t flat10(const Grid& g, index_t i, index_t j, index_t k)
{
    return (static_cast<std::size_t>(i) * g.size_y() + j) * g.size_z() + k;
}

PeriodicIndices10 periodic_indices10(const Grid& g)
{
    const std::array<index_t, 3> extent{g.size_x(), g.size_y(), g.size_z()};
    PeriodicIndices10            wrapped;
    for (int axis = 0; axis < 3; ++axis) {
        wrapped[axis].resize(extent[axis]);
        // Include coordinate zero: a midpoint's cell-density base can be
        // one node below its interior magnetic base. Column offset+5 covers
        // every reconstruction, source and coefficient-cache offset.
        for (index_t node = 0; node < extent[axis]; ++node)
            for (int offset = -5; offset <= 5; ++offset)
                wrapped[axis][node][offset + 5] = wrap10(static_cast<long long>(node) + offset, extent[axis]);
    }
    return wrapped;
}

// The quarter-point weight at 1/4 (quarter 0) or 3/4 (quarter 1).
double weight10(int quarter, int sample)
{
    return quarter_weight10[quarter == 0 ? sample : 9 - sample];
}

// B[axis]/n at the midpoint (qu, qv) of the transverse quarter lattice of an
// edge. B is sampled at the quarter (qu, qv) from its own base and n at the
// complementary quarter from the cell base, so both land on the same point.
double midpoint10(const Grid& g, const PeriodicIndices10& wrapped, Position10 magnetic_base, int axis, int qu, int qv)
{
    const int u = axis == 0 ? 1 : 0, v = axis == 2 ? 1 : 2; // ascending transverse axes
    auto      density_base = magnetic_base;
    if (qu == 0)
        --density_base[u];
    if (qv == 0)
        --density_base[v];
    const int nu = 1 - qu, nv = 1 - qv;
    double    magnetic = 0, density = 0;
    for (int du = 0; du < 10; ++du)
        for (int dv = 0; dv < 10; ++dv) {
            auto bm = magnetic_base, nm = density_base;
            bm[u] = wrapped[u][magnetic_base[u]][du + 1];
            bm[v] = wrapped[v][magnetic_base[v]][dv + 1];
            nm[u] = wrapped[u][density_base[u]][du + 1];
            nm[v] = wrapped[v][density_base[v]][dv + 1];
            magnetic += weight10(qu, du) * weight10(qv, dv) * g(bm[0], bm[1], bm[2]).B[axis];
            density += weight10(nu, du) * weight10(nv, dv) * g(nm[0], nm[1], nm[2]).NP;
        }
    if (density > 0 && std::isfinite(density) && std::isfinite(magnetic)) {
        const double q = magnetic / density;
        if (std::isfinite(q))
            return q;
    }

    // One shared fallback decision for the unordered pair. Reconstruct BOTH
    // B and n at the SAME physical midpoint with positive bilinear weights.
    // The 100 source-pair weights remain Pair10. Tenth-order consistency is
    // not claimed at a fallback midpoint.
    magnetic = 0;
    density  = 0;
    for (int du = 0; du < 2; ++du)
        for (int dv = 0; dv < 2; ++dv) {
            auto bm = magnetic_base, nm = density_base;
            bm[u] = wrapped[u][magnetic_base[u]][du + 5];
            bm[v] = wrapped[v][magnetic_base[v]][dv + 5];
            nm[u] = wrapped[u][density_base[u]][du + 5];
            nm[v] = wrapped[v][density_base[v]][dv + 5];
            magnetic += linear_weight10[qu][du] * linear_weight10[qv][dv] * g(bm[0], bm[1], bm[2]).B[axis];
            density += linear_weight10[nu][du] * linear_weight10[nv][dv] * g(nm[0], nm[1], nm[2]).NP;
        }
    if (density > 0 && std::isfinite(density) && std::isfinite(magnetic)) {
        const double q = magnetic / density;
        if (std::isfinite(q))
            return q;
    }
    return std::numeric_limits<double>::quiet_NaN();
}

} // namespace

// Full vectors use the Grid's flat xyz layout, including one ghost shell.
// Only the unique interior [1,N-2]^3 tile is read. Every coefficient/source
// access wraps that tile; supplied ghosts are ignored and output ghosts zero.
// input/output alias is supported. Exceptions leave output_E unchanged.
void calc_pair10_motional(Grid&                         grid,
                          const Config::Parameters&     p,
                          const std::vector<DblVector>& physical_W,
                          std::vector<DblVector>&       output_E)
{
    const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
    if (nx < 3 || ny < 3 || nz < 3 || !(p.h > 0) || !std::isfinite(p.h) || grid.step() != p.h)
        throw std::invalid_argument("periodic Pair10 requires a valid matching grid spacing and an interior tile");
    if (physical_W.size() != grid.raw_size())
        throw std::invalid_argument("periodic Pair10 physical-current size mismatch");
    int invalid = 0;
#pragma omp parallel for collapse(3) reduction(| : invalid)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto& cell = grid(i, j, k);
                if (field_is_held(cell, p))
                    invalid |= 1;
                if (!std::isfinite(cell.NP) || cell.NP < 0)
                    invalid |= 2;
                for (int a = 0; a < 3; ++a) {
                    if (!std::isfinite(cell.B[a]))
                        invalid |= 4;
                    if (!std::isfinite(physical_W[flat10(grid, i, j, k)][a]))
                        invalid |= 8;
                }
            }
    if (invalid & 1)
        throw std::invalid_argument("Pair10 supports only an all-live periodic tile");
    if (invalid & 2)
        throw std::invalid_argument("periodic Pair10 needs finite nonnegative cell densities");
    if (invalid & 4)
        throw std::invalid_argument("periodic Pair10 needs finite native B");
    if (invalid & 8)
        throw std::invalid_argument("periodic Pair10 needs finite physical face current");

    // Pass 1: B/n at the four transverse midpoints of every edge, cached per
    // base cell as coefficient[2 * qu + qv].
    const auto                            wrapped = periodic_indices10(grid);
    std::array<std::vector<DblVector>, 4> coefficient;
    for (auto& values : coefficient)
        values.resize(grid.raw_size(), DblVector{0, 0, 0});
    invalid = 0;
#pragma omp parallel for collapse(3) reduction(| : invalid)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto n = flat10(grid, i, j, k);
                for (int qu = 0; qu < 2; ++qu)
                    for (int qv = 0; qv < 2; ++qv)
                        for (int axis = 0; axis < 3; ++axis) {
                            const auto value                  = midpoint10(grid, wrapped, {i, j, k}, axis, qu, qv);
                            coefficient[2 * qu + qv][n][axis] = value;
                            if (!std::isfinite(value))
                                invalid |= 1;
                        }
            }
    if (invalid)
        throw std::runtime_error("periodic Pair10 midpoint has invalid B/n even after shared bilinear fallback");

    // Pass 2: E_a gathers W_b from a 10 x 10 block of source faces around the
    // target. Source pair (sa, sb) lies at offsets source_a[sa], source_b[sb]
    // along a and b; its midpoint lies in the cached cell base_a, base_b at the
    // quarter fraction_a, fraction_b. The two orderings of a and b read the
    // same midpoint, which keeps the map antisymmetric (W^T E = 0).
    constexpr int          source_a[10]   = {-5, -4, -3, -2, -1, 0, 1, 2, 3, 4};
    constexpr int          source_b[10]   = {-4, -3, -2, -1, 0, 1, 2, 3, 4, 5};
    constexpr int          base_a[10]     = {-3, -2, -2, -1, -1, 0, 0, 1, 1, 2};
    constexpr int          base_b[10]     = {-2, -2, -1, -1, 0, 0, 1, 1, 2, 2};
    constexpr int          fraction_a[10] = {1, 0, 1, 0, 1, 0, 1, 0, 1, 0};
    constexpr int          fraction_b[10] = {0, 1, 0, 1, 0, 1, 0, 1, 0, 1};
    const double           inv_ec         = 1.0 / (Constants::e() * Constants::c());
    std::vector<DblVector> result(grid.raw_size(), DblVector{0, 0, 0});
    invalid = 0;
#pragma omp parallel for collapse(3) reduction(| : invalid)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                DblVector        value{0, 0, 0};
                const Position10 target{i, j, k};
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b)
                        if (a != b) {
                            const int    axis = 3 - a - b;
                            const double sign = a == (axis + 1) % 3 ? -1.0 : 1.0;
                            for (int sa = 0; sa < 10; ++sa)
                                for (int sb = 0; sb < 10; ++sb) {
                                    auto source       = target;
                                    auto base         = source;
                                    source[a]         = wrapped[a][target[a]][source_a[sa] + 5];
                                    source[b]         = wrapped[b][target[b]][source_b[sb] + 5];
                                    base[a]           = wrapped[a][target[a]][base_a[sa] + 5];
                                    base[b]           = wrapped[b][target[b]][base_b[sb] + 5];
                                    const int quarter = a < b ? 2 * fraction_a[sa] + fraction_b[sb]
                                                              : 2 * fraction_b[sb] + fraction_a[sa];
                                    const double q = coefficient[quarter][flat10(grid, base[0], base[1], base[2])][axis];
                                    const double c = inv_ec * (source_weight10[sa] * source_weight10[sb]) * q;
                                    value[a] += sign * c * physical_W[flat10(grid, source[0], source[1], source[2])][b];
                                }
                        }
                for (int a = 0; a < 3; ++a)
                    if (!std::isfinite(value[a]))
                        invalid |= 1;
                result[flat10(grid, i, j, k)] = value;
            }
    if (invalid)
        throw std::runtime_error("periodic Pair10 electric field overflowed");
    output_E.swap(result);
}

} // namespace PIC
