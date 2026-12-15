#include "core/ohm_edge_adjoint.h"
#include "core/field_solver.h"
#include "core/hall_spectral_correction.h"
#include "core/pair10_ohm.h"
#include "core/particle_mass_coupling.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>

namespace PIC {
namespace {

// Cubic weights [-7,105,35,-5]/128 put a value a quarter cell (row 0) or three
// quarters (row 1) past the second of four equally spaced nodes; the linear
// rows are the same two points on a 2-node stencil.
constexpr double cubic_quarter[2][4]  = {{-7.0 / 128, 105.0 / 128, 35.0 / 128, -5.0 / 128},
                                         {-5.0 / 128, 35.0 / 128, 105.0 / 128, -7.0 / 128}};
constexpr double linear_quarter[2][2] = {{0.75, 0.25}, {0.25, 0.75}};

// The Pair4 face-pair stencil. Along each of the two in-plane axes a pair
// couples four source offsets, at -3h/2, -h/2, h/2, 3h/2 from the target, with
// the cubic midpoint weights [-1,9,9,-1]/16. base_* and fraction_* locate the
// shared midpoint of target and source on the quarter-point B lattice.
constexpr double pair4_weights[4]    = {-1.0 / 16, 9.0 / 16, 9.0 / 16, -1.0 / 16};
constexpr int    pair4_source_a[4]   = {-2, -1, 0, 1};
constexpr int    pair4_source_b[4]   = {-1, 0, 1, 2};
constexpr int    pair4_base_a[4]     = {-1, -1, 0, 0};
constexpr int    pair4_base_b[4]     = {-1, 0, 0, 1};
constexpr int    pair4_fraction_a[4] = {0, 1, 0, 1};
constexpr int    pair4_fraction_b[4] = {1, 0, 1, 0};

size_t flat(const Grid& g, index_t i, index_t j, index_t k)
{
    return (static_cast<size_t>(i) * g.size_y() + j) * g.size_z() + k;
}

bool live_face(const Grid& g, const Config::Parameters& p, index_t i, index_t j, index_t k, int axis)
{
    // index_t is unsigned: a negative stencil offset can wrap. Test the
    // coordinate itself, not coordinate+1, before any grid access.
    if (i < 1 || j < 1 || k < 1 || i >= g.size_x() - 1 || j >= g.size_y() - 1 || k >= g.size_z() - 1)
        return false;
    return face_has_plasma(g(i, j, k), g(i - (axis == 0), j - (axis == 1), k - (axis == 2)), p);
}

// Writes the interior E from a per-cell buffer; the boundary hook owns the rest.
void publish_interior_field(Grid& g, const std::vector<DblVector>& field)
{
    const index_t nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
#pragma omp parallel for collapse(3)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k)
                g(i, j, k).E = field[flat(g, i, j, k)];
}

// B_axis at one edge as the pair coefficient reads it. The pair interpolates
// in the plane transverse to the edge only; with the axial option it also
// takes the neighbouring edges along the axis with weights 1/6, 2/3, 1/6.
// With q=1/3 in the transverse plane this makes the second-order transport
// error isotropic for every direction of B, u and k. Without it the
// components transverse to the cavity field keep the Standard anisotropy
// (docs/paper/check_pair2_3d_error.py). The value is shared by both faces
// of the pair, so the coupling stays skew and the transport does no work.
double pair_edge_field(const Grid& g, index_t x, index_t y, index_t z, int axis, bool axial)
{
    const double centre = g(x, y, z).B[axis];
    if (!axial)
        return centre;
    return (2.0 / 3.0) * centre
           + (1.0 / 6.0)
                 * (g(x - (axis == 0), y - (axis == 1), z - (axis == 2)).B[axis]
                    + g(x + (axis == 0), y + (axis == 1), z + (axis == 2)).B[axis]);
}

// Pair4 midpoint coordinates are quarter integers in the two axes transverse
// to B_axis. Canonical ascending axes make the reconstructed coefficient
// independent of which face is the target. A reversed pair reads the SAME
// cache entry, rather than merely repeating an algebraically equal sum.
struct PairMidpointValue
{
    double magnetic;
    double density;
};

// This is the same contrast-independent endpoint bound provided by Pair2's
// arithmetic face density. It is inactive on sufficiently resolved smooth
// positive profiles, and uses exactly the same inputs for the reverse pair.
double bounded_pair_coefficient(double magnetic, double density, double na, double nb)
{
    return magnetic / std::max(density, 0.5 * std::max(na, nb));
}

PairMidpointValue pair_cubic_midpoint(const Grid& g, index_t i, index_t j, index_t k, int axis, int quarter_u, int quarter_v)
{
    const int                    u = axis == 0 ? 1 : 0, v = axis == 2 ? 1 : 2;
    const std::array<index_t, 3> size{g.size_x(), g.size_y(), g.size_z()};
    const std::array<index_t, 3> magnetic_base{i, j, k};
    auto                         density_base = magnetic_base;
    const double                 nan          = std::numeric_limits<double>::quiet_NaN();
    const PairMidpointValue      unavailable{nan, nan};
    // Density lives half a cell above the integer B lattice in both axes.
    // At B fractions 1/4,3/4 its own fractions are respectively 3/4,1/4.
    if (quarter_u == 0) {
        if (density_base[u] == 0)
            return unavailable;
        --density_base[u];
    }
    if (quarter_v == 0) {
        if (density_base[v] == 0)
            return unavailable;
        --density_base[v];
    }
    const int  density_quarter_u = 1 - quarter_u, density_quarter_v = 1 - quarter_v;
    const auto bilinear_complete = [&](const std::array<index_t, 3>& base) {
        return size[u] >= 2 && size[v] >= 2 && base[u] < size[u] - 1 && base[v] < size[v] - 1 && base[axis] < size[axis];
    };
    if (!bilinear_complete(magnetic_base) || !bilinear_complete(density_base))
        return unavailable;
    const auto complete = [&](const std::array<index_t, 3>& base) {
        return size[u] >= 3 && size[v] >= 3 && base[u] >= 1 && base[v] >= 1 && base[u] < size[u] - 2
               && base[v] < size[v] - 2;
    };
    if (complete(magnetic_base) && complete(density_base)) {
        double magnetic = 0, density = 0;
        for (int du = -1; du <= 2; ++du)
            for (int dv = -1; dv <= 2; ++dv) {
                auto bm = magnetic_base, nm = density_base;
                bm[u] += static_cast<index_t>(du);
                bm[v] += static_cast<index_t>(dv);
                nm[u] += static_cast<index_t>(du);
                nm[v] += static_cast<index_t>(dv);
                magnetic +=
                    cubic_quarter[quarter_u][du + 1] * cubic_quarter[quarter_v][dv + 1] * g(bm[0], bm[1], bm[2]).B[axis];
                density += cubic_quarter[density_quarter_u][du + 1] * cubic_quarter[density_quarter_v][dv + 1]
                           * g(nm[0], nm[1], nm[2]).NP;
            }
        if (density > 0 && std::isfinite(density) && std::isfinite(magnetic))
            return {magnetic, density};
    }
    // Shared local fallback: reconstruct BOTH B and n with positive bilinear
    // weights at the SAME midpoint. The face-pair weights remain cubic, so
    // this is not a switch to Pair2. At such points fourth-order consistency
    // is not claimed, but reciprocal coefficients still agree exactly.
    // For midpoints between live interior faces both 2x2 stencils fit.
    double magnetic = 0, density = 0;
    for (int du = 0; du <= 1; ++du)
        for (int dv = 0; dv <= 1; ++dv) {
            auto bm = magnetic_base, nm = density_base;
            bm[u] += static_cast<index_t>(du);
            bm[v] += static_cast<index_t>(dv);
            nm[u] += static_cast<index_t>(du);
            nm[v] += static_cast<index_t>(dv);
            magnetic += linear_quarter[quarter_u][du] * linear_quarter[quarter_v][dv] * g(bm[0], bm[1], bm[2]).B[axis];
            density += linear_quarter[density_quarter_u][du] * linear_quarter[density_quarter_v][dv]
                       * g(nm[0], nm[1], nm[2]).NP;
        }
    if (density > 0 && std::isfinite(density) && std::isfinite(magnetic))
        return {magnetic, density};
    // A completely empty midpoint can be unused, e.g. under a held mask.
    // Reject it only if the gather actually couples two live faces through it.
    return unavailable;
}

// Periodicity belongs to the independent 1..N-2 tile. Ghost values alone are
// insufficient: Pair4 reaches beyond the single ghost layer. Use signed
// coordinates before wrapping every endpoint and coefficient sample.
bool spectral_node(const Grid&                          g,
                   const std::array<std::ptrdiff_t, 3>& coordinate,
                   int                                  periodic_axes,
                   bool                                 interior,
                   std::array<index_t, 3>&              result)
{
    const std::array<index_t, 3> sizes{g.size_x(), g.size_y(), g.size_z()};
    for (int axis = 0; axis < 3; ++axis) {
        auto       n    = coordinate[axis];
        const auto size = static_cast<std::ptrdiff_t>(sizes[axis]);
        if (periodic_axes & (1 << axis)) {
            const auto count = size - 2;
            n                = (n - 1) % count;
            if (n < 0)
                n += count;
            n += 1;
        } else if (n < (interior ? 1 : 0) || n >= size - (interior ? 1 : 0)) {
            return false;
        }
        result[axis] = static_cast<index_t>(n);
    }
    return true;
}

const Cell& spectral_lower(const Grid& g, index_t i, index_t j, index_t k, int axis, int periodic_axes)
{
    std::array<std::ptrdiff_t, 3> coordinate{static_cast<std::ptrdiff_t>(i),
                                             static_cast<std::ptrdiff_t>(j),
                                             static_cast<std::ptrdiff_t>(k)};
    --coordinate[axis];
    std::array<index_t, 3> lower{};
    // Called only for an interior face, so even a nonperiodic lower ghost fits.
    spectral_node(g, coordinate, periodic_axes, false, lower);
    return g(lower[0], lower[1], lower[2]);
}

// pair_cubic_midpoint with periodic wrapping of every sample.
PairMidpointValue spectral_pair_midpoint(
    const Grid& g, index_t i, index_t j, index_t k, int axis, int quarter_u, int quarter_v, int periodic_axes)
{
    if (!periodic_axes)
        return pair_cubic_midpoint(g, i, j, k, axis, quarter_u, quarter_v);
    const int                           u = axis == 0 ? 1 : 0, v = axis == 2 ? 1 : 2;
    const std::array<std::ptrdiff_t, 3> magnetic_base{static_cast<std::ptrdiff_t>(i),
                                                      static_cast<std::ptrdiff_t>(j),
                                                      static_cast<std::ptrdiff_t>(k)};
    auto                                density_base = magnetic_base;
    if (quarter_u == 0)
        --density_base[u];
    if (quarter_v == 0)
        --density_base[v];
    const auto reconstruct = [&](bool high_order, double& magnetic, double& density) {
        magnetic        = 0.0;
        density         = 0.0;
        const int begin = high_order ? -1 : 0, end = high_order ? 2 : 1;
        for (int du = begin; du <= end; ++du)
            for (int dv = begin; dv <= end; ++dv) {
                auto bc = magnetic_base, nc = density_base;
                bc[u] += du;
                bc[v] += dv;
                nc[u] += du;
                nc[v] += dv;
                std::array<index_t, 3> bn{}, nn{};
                if (!spectral_node(g, bc, periodic_axes, false, bn) || !spectral_node(g, nc, periodic_axes, false, nn))
                    return false;
                const double bw = high_order ? cubic_quarter[quarter_u][du + 1] * cubic_quarter[quarter_v][dv + 1]
                                             : linear_quarter[quarter_u][du] * linear_quarter[quarter_v][dv];
                const double nw = high_order
                                      ? cubic_quarter[1 - quarter_u][du + 1] * cubic_quarter[1 - quarter_v][dv + 1]
                                      : linear_quarter[1 - quarter_u][du] * linear_quarter[1 - quarter_v][dv];
                magnetic += bw * g(bn[0], bn[1], bn[2]).B[axis];
                density += nw * g(nn[0], nn[1], nn[2]).NP;
            }
        return true;
    };
    for (const bool high_order : {true, false}) {
        double magnetic = 0.0, density = 0.0;
        if (reconstruct(high_order, magnetic, density) && density > 0.0 && std::isfinite(density)
            && std::isfinite(magnetic))
            return {magnetic, density};
    }
    const double nan = std::numeric_limits<double>::quiet_NaN();
    return {nan, nan};
}

// The quarter-point midpoint samples of every interior cell, cached so that a
// pair and its reverse read the same entry.
template <typename Sampler> void fill_midpoint_samples(Grid& g, SolverWorkspace& ws, Sampler sample_at)
{
    const index_t nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
    auto&         midpoint_samples = ws.ohm_pair_midpoint_samples;
    for (auto& values : midpoint_samples)
        values.resize(g.raw_size());
#pragma omp parallel for collapse(3)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto target = flat(g, i, j, k);
                for (int u = 0; u < 2; ++u)
                    for (int v = 0; v < 2; ++v)
                        for (int axis = 0; axis < 3; ++axis) {
                            const auto sample                                  = sample_at(i, j, k, axis, u, v);
                            midpoint_samples[2 * u + v][target].magnetic[axis] = sample.magnetic;
                            midpoint_samples[2 * u + v][target].density[axis]  = sample.density;
                        }
            }
}

// Pair4 wrapped in the Hall spectral correction Q: E = P Q P K P Q P W.
void calc_pair4_spectral(Grid& g, const Config::Parameters& p, SolverWorkspace& ws)
{
    const index_t                    nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
    const std::array<std::size_t, 3> shape{nx, ny, nz};
    const int                        periodic_axes = p.ohm_spectral_periodic_axes;
    const auto&                      physical_w    = ws.ohm_face_current;
    const auto&                      face_density  = ws.ohm_face_density;
    auto&                            filtered      = ws.ohm_edge_second;
    auto&                            first         = ws.ohm_edge_first;
    apply_hall_spectral_correction(physical_w, filtered, shape, periodic_axes);
    for (std::size_t n = 0; n < filtered.size(); ++n)
        for (int axis = 0; axis < 3; ++axis)
            if (!(face_density[n][axis] > 0.0))
                filtered[n][axis] = 0.0;
    first.assign(g.raw_size(), DblVector{0.0, 0.0, 0.0});
    fill_midpoint_samples(g, ws, [&](index_t i, index_t j, index_t k, int axis, int u, int v) {
        return spectral_pair_midpoint(g, i, j, k, axis, u, v, periodic_axes);
    });
    const auto&  midpoint_samples = ws.ohm_pair_midpoint_samples;
    const double inv_ec           = 1.0 / (Constants::e() * Constants::c());
    int          invalid_pair     = 0;
#pragma omp parallel for collapse(3) reduction(| : invalid_pair)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto                          target = flat(g, i, j, k);
                auto&                               result = first[target];
                const std::array<std::ptrdiff_t, 3> origin{static_cast<std::ptrdiff_t>(i),
                                                           static_cast<std::ptrdiff_t>(j),
                                                           static_cast<std::ptrdiff_t>(k)};
                for (int a = 0; a < 3; ++a) {
                    if (!(face_density[target][a] > 0.0))
                        continue;
                    for (int b = 0; b < 3; ++b) {
                        if (a == b)
                            continue;
                        const int    axis = 3 - a - b;
                        const double sign = (a == (axis + 1) % 3) ? -1.0 : 1.0;
                        for (int sa = 0; sa < 4; ++sa)
                            for (int sb = 0; sb < 4; ++sb) {
                                auto source_coordinate = origin;
                                source_coordinate[a] += pair4_source_a[sa];
                                source_coordinate[b] += pair4_source_b[sb];
                                std::array<index_t, 3> source{};
                                if (!spectral_node(g, source_coordinate, periodic_axes, true, source))
                                    continue;
                                const auto source_index = flat(g, source[0], source[1], source[2]);
                                if (!(face_density[source_index][b] > 0.0))
                                    continue;
                                auto base_coordinate = origin;
                                base_coordinate[a] += pair4_base_a[sa];
                                base_coordinate[b] += pair4_base_b[sb];
                                std::array<index_t, 3> base{};
                                if (!spectral_node(g, base_coordinate, periodic_axes, true, base)) {
                                    invalid_pair |= 4;
                                    continue;
                                }
                                const int    quarter = a < b ? 2 * pair4_fraction_a[sa] + pair4_fraction_b[sb]
                                                             : 2 * pair4_fraction_b[sb] + pair4_fraction_a[sa];
                                const auto&  sample  = midpoint_samples[quarter][flat(g, base[0], base[1], base[2])];
                                const double q       = bounded_pair_coefficient(sample.magnetic[axis],
                                                                                sample.density[axis],
                                                                                face_density[target][a],
                                                                                face_density[source_index][b]);
                                if (!std::isfinite(q)) {
                                    invalid_pair |= 2;
                                    continue;
                                }
                                const double coefficient = inv_ec * (pair4_weights[sa] * pair4_weights[sb]) * q;
                                result[a] += sign * coefficient * filtered[source_index][b];
                            }
                    }
                }
                if (!is_finite(result))
                    invalid_pair |= 1;
            }
    if (invalid_pair & 4)
        throw std::runtime_error("Hall spectral Pair4 midpoint escaped the interior cache");
    if (invalid_pair & 2)
        throw std::runtime_error("Hall spectral Pair4 requires a finite shared midpoint B/n on every live pair");
    if (invalid_pair & 1)
        throw std::runtime_error("Hall spectral Pair4 electric field overflowed");
    apply_hall_spectral_correction(first, filtered, shape, periodic_axes);
    // This is P Q P K P Q P, with the original physical W retained for the
    // work diagnostic. No E is published before both transforms succeed.
#pragma omp parallel for collapse(3)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto n = flat(g, i, j, k);
                for (int axis = 0; axis < 3; ++axis)
                    if (!(face_density[n][axis] > 0.0))
                        filtered[n][axis] = 0.0;
                g(i, j, k).E = filtered[n];
            }
}

// Turns the curl that calc_electric_field left in ws.ohm_face_current into
// W = J_deposited - c curl(B)/(4 pi) on live interior faces (zero elsewhere),
// and stores the face density the paired law divides by.
void form_face_current(
    Grid& g, const Config::Parameters& p, SolverWorkspace& ws, bool spectral, bool density_split, bool pair_midpoint)
{
    auto&         w               = ws.ohm_face_current;
    auto&         inverse_density = ws.ohm_face_inverse_sqrt_density;
    auto&         face_density    = ws.ohm_face_density;
    const auto&   deposited       = ws.deposited_face_momentum;
    const index_t nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
    const double  dep_factor  = Constants::e() / g.cell_volume();
    const double  curl_factor = Constants::c() / (4.0 * Constants::pi() * p.h);
    if (!deposited.empty() && deposited.size() != g.raw_size())
        throw std::invalid_argument("edge-adjoint Ohm deposited momentum snapshot size mismatch");
    int invalid_moment = 0;
#pragma omp parallel for collapse(3) reduction(| : invalid_moment)
    for (index_t i = 0; i < nx; ++i)
        for (index_t j = 0; j < ny; ++j)
            for (index_t k = 0; k < nz; ++k) {
                // The buffer arrives holding the curl calc_electric_field
                // took with the case's Ohm stencil, and leaves holding W.
                auto&           current = w[flat(g, i, j, k)];
                const DblVector curl    = current;
                current                 = {0.0, 0.0, 0.0};
                if (density_split)
                    inverse_density[flat(g, i, j, k)] = {0.0, 0.0, 0.0};
                if (pair_midpoint)
                    face_density[flat(g, i, j, k)] = {0.0, 0.0, 0.0};
                if (i < 1 || j < 1 || k < 1 || i + 1 >= nx || j + 1 >= ny || k + 1 >= nz)
                    continue;
                const auto& cell = g(i, j, k);
                for (int axis = 0; axis < 3; ++axis) {
                    if (spectral) {
                        if (!face_has_plasma(cell, spectral_lower(g, i, j, k, axis, p.ohm_spectral_periodic_axes), p))
                            continue;
                    } else if (!live_face(g, p, i, j, k, axis)) {
                        continue;
                    }
                    const double weight = cell.UP_NP[axis], velocity = cell.UP[axis];
                    if (!std::isfinite(weight) || weight < 0.0 || !std::isfinite(velocity)) {
                        invalid_moment |= 1;
                        continue;
                    }
                    double deposited_current = dep_factor * weight * velocity;
                    if (weight <= 1.0e-6) {
                        // The production finalizer saved the deposit before
                        // fallback normalization could change or zero it.
                        // Direct/frozen callers without that snapshot still
                        // cannot reconstruct a nonempty fallback face safely.
                        if (!deposited.empty()) {
                            deposited_current = dep_factor * deposited[flat(g, i, j, k)][axis];
                        } else if (weight > 0.0 || velocity != 0.0) {
                            invalid_moment |= 2;
                            continue;
                        }
                    }
                    current[axis] = deposited_current - curl_factor * curl[axis];
                    if (!std::isfinite(current[axis]))
                        invalid_moment |= 4;
                    if (density_split || pair_midpoint) {
                        // Use the same positive cell-density mean as ordinary
                        // Ohm on this face, including the existing density floor.
                        const double ne =
                            spectral
                                ? 0.5 * (cell.NP + spectral_lower(g, i, j, k, axis, p.ohm_spectral_periodic_axes).NP)
                                : 0.5 * (cell.NP + g(i - (axis == 0), j - (axis == 1), k - (axis == 2)).NP);
                        if (!(ne > 0.0) || !std::isfinite(ne)) {
                            invalid_moment |= 8;
                            continue;
                        }
                        if (pair_midpoint) {
                            face_density[flat(g, i, j, k)][axis] = ne;
                        } else {
                            const double scale                      = 1.0 / std::sqrt(ne);
                            inverse_density[flat(g, i, j, k)][axis] = scale;
                            current[axis] *= scale;
                            if (!std::isfinite(current[axis]))
                                invalid_moment |= 4;
                        }
                    }
                }
            }
    if (invalid_moment & 1)
        throw std::runtime_error("edge-adjoint Ohm requires finite nonnegative face weights and finite ion velocities");
    if (invalid_moment & 2)
        throw std::runtime_error(
            "edge-adjoint Ohm cannot reconstruct deposited current on nonempty normalization-fallback faces");
    if (invalid_moment & 4)
        throw std::runtime_error("edge-adjoint Ohm face current overflowed");
    if (invalid_moment & 8)
        throw std::runtime_error("symmetric face-density Ohm requires positive finite density on every active face");
}

// Pair order 4: each live face couples 16 perpendicular sources through the
// B/n reconstructed at their shared midpoint.
void calc_pair4_midpoint(Grid& g, SolverWorkspace& ws)
{
    const index_t nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
    const auto&   w            = ws.ohm_face_current;
    const auto&   face_density = ws.ohm_face_density;
    auto&         first        = ws.ohm_edge_first;
    fill_midpoint_samples(g, ws, [&](index_t i, index_t j, index_t k, int axis, int u, int v) {
        return pair_cubic_midpoint(g, i, j, k, axis, u, v);
    });
    const auto& midpoint_samples = ws.ohm_pair_midpoint_samples;
    // A pair spans d_a,d_b in {-3/2,-1/2,1/2,3/2} h. Its reciprocal
    // has (-d_b,-d_a), hence the same tensor weight and cached midpoint.
    // The zeroth moment is 1, both second moments vanish, and M4=-9/16.
    // Negative interpolation weights do not affect skew-adjointness.
    const double inv_ec       = 1.0 / (Constants::e() * Constants::c());
    int          invalid_pair = 0;
#pragma omp parallel for collapse(3) reduction(| : invalid_pair)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto target = flat(g, i, j, k);
                auto&      result = first[target];
                result            = {0, 0, 0};
                for (int a = 0; a < 3; ++a) {
                    if (!(face_density[target][a] > 0))
                        continue;
                    for (int b = 0; b < 3; ++b) {
                        if (a == b)
                            continue;
                        const int    axis = 3 - a - b;
                        const double sign = (a == (axis + 1) % 3) ? -1.0 : 1.0;
                        for (int sa = 0; sa < 4; ++sa)
                            for (int sb = 0; sb < 4; ++sb) {
                                std::array<index_t, 3> source{i, j, k};
                                source[a] += static_cast<index_t>(pair4_source_a[sa]);
                                source[b] += static_cast<index_t>(pair4_source_b[sb]);
                                // Unsigned offset wrap is rejected before flat/grid access.
                                if (source[0] < 1 || source[1] < 1 || source[2] < 1 || source[0] >= nx - 1
                                    || source[1] >= ny - 1 || source[2] >= nz - 1)
                                    continue;
                                const auto source_index = flat(g, source[0], source[1], source[2]);
                                if (!(face_density[source_index][b] > 0))
                                    continue;
                                std::array<index_t, 3> base{i, j, k};
                                base[a] += static_cast<index_t>(pair4_base_a[sa]);
                                base[b] += static_cast<index_t>(pair4_base_b[sb]);
                                const int    quarter = a < b ? 2 * pair4_fraction_a[sa] + pair4_fraction_b[sb]
                                                             : 2 * pair4_fraction_b[sb] + pair4_fraction_a[sa];
                                const auto&  sample  = midpoint_samples[quarter][flat(g, base[0], base[1], base[2])];
                                const double q       = bounded_pair_coefficient(sample.magnetic[axis],
                                                                                sample.density[axis],
                                                                                face_density[target][a],
                                                                                face_density[source_index][b]);
                                if (!std::isfinite(q)) {
                                    invalid_pair |= 2;
                                    continue;
                                }
                                const double coefficient = inv_ec * (pair4_weights[sa] * pair4_weights[sb]) * q;
                                result[a] += sign * coefficient * w[source_index][b];
                            }
                    }
                }
                if (!is_finite(result))
                    invalid_pair |= 1;
            }
    if (invalid_pair & 2)
        throw std::runtime_error("Pair order 4 requires positive finite midpoint density "
                                 "and finite B/n on every coupled live pair, including its bilinear reconstruction "
                                 "fallback");
    if (invalid_pair & 1)
        throw std::runtime_error("Pair order 4 electric field overflowed");
    publish_interior_field(g, first);
}

// Pair order 2 with the particle mass coupling: the face-pair weight is the
// deposited mass the two faces share, read from ParticleMass.
void calc_pair2_mass_coupling(Grid& g, const Config::Parameters& p, SolverWorkspace& ws)
{
    // W_ab has the exact deposited face-density marginals. The same
    // cached entry is read in both directions, hence A=D^-1 K D^-1
    // is skew even for arbitrary positive particle weights.
    const index_t                       nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
    const auto&                         w     = ws.ohm_face_current;
    auto&                               first = ws.ohm_edge_first;
    const auto&                         mass  = ParticleMass::weights(g);
    const bool                          axial = p.ohm_pair_axial_isotropy;
    std::vector<std::array<double, 12>> coefficients(g.raw_size());

    // The four mass corners that touch a face must add up to the face weight
    // the production deposit wrote; otherwise the cache is stale.
    double max_marginal_error = 0.;
#pragma omp parallel for collapse(3) reduction(max : max_marginal_error)
    for (index_t i = 2; i < nx - 2; ++i)
        for (index_t j = 2; j < ny - 2; ++j)
            for (index_t k = 2; k < nz - 2; ++k) {
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        if (a == b)
                            continue;
                        const int axis = 3 - a - b;
                        double    sum  = 0.;
                        for (int t = 0; t < 2; ++t)
                            for (int s = 0; s < 2; ++s) {
                                const auto edge   = flat(g, i + t * (b == 0), j + t * (b == 1), k + t * (b == 2));
                                const int  corner = a == (axis + 1) % 3 ? 2 * s + t : 2 * t + s;
                                sum += mass[edge][4 * axis + corner];
                            }
                        const double exact = g(i, j, k).UP_NP[a];
                        max_marginal_error = std::max(max_marginal_error, std::abs(sum - exact) / std::max(1., exact));
                    }
            }
    Config::logger() << "mass_coupling step=" << Config::current_time_step()
                     << " marginal_relative_error=" << max_marginal_error << '\n';
    if (max_marginal_error > 1.e-10)
        throw std::runtime_error("Mass coupling disagrees with the production deposited face density");

    // One coefficient per edge corner: B weighted 4:2:2:1 from the edge and its
    // three neighbours, times the shared mass, over the product of the two
    // face densities. Each B is the edge value pair_edge_field reads, which
    // with the axial option also averages along the edge.
#pragma omp parallel for collapse(3)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto n = flat(g, i, j, k);
                for (int axis = 0; axis < 3; ++axis) {
                    const int a = (axis + 1) % 3, b = (axis + 2) % 3;
                    for (int s = 0; s < 2; ++s)
                        for (int t = 0; t < 2; ++t) {
                            const index_t ai = i - t * (b == 0), aj = j - t * (b == 1), ak = k - t * (b == 2);
                            const index_t bi = i - s * (a == 0), bj = j - s * (a == 1), bk = k - s * (a == 2);
                            if (!live_face(g, p, ai, aj, ak, a) || !live_face(g, p, bi, bj, bk, b))
                                continue;
                            const double na = std::max(p.dens_cutoff, g(ai, aj, ak).UP_NP[a] / g.cell_volume());
                            const double nb = std::max(p.dens_cutoff, g(bi, bj, bk).UP_NP[b] / g.cell_volume());
                            const int    da = 1 - 2 * s, db = 1 - 2 * t;
                            const double bp =
                                (4. / 9) * pair_edge_field(g, i, j, k, axis, axial)
                                + (2. / 9)
                                      * pair_edge_field(
                                          g, i + da * (a == 0), j + da * (a == 1), k + da * (a == 2), axis, axial)
                                + (2. / 9)
                                      * pair_edge_field(
                                          g, i + db * (b == 0), j + db * (b == 1), k + db * (b == 2), axis, axial)
                                + (1. / 9)
                                      * pair_edge_field(g,
                                                        i + da * (a == 0) + db * (b == 0),
                                                        j + da * (a == 1) + db * (b == 1),
                                                        k + da * (a == 2) + db * (b == 2),
                                                        axis,
                                                        axial);
                            coefficients[n][4 * axis + 2 * s + t] =
                                bp * (mass[n][4 * axis + 2 * s + t] / g.cell_volume()) / (na * nb);
                        }
                }
            }

    const double factor = 1. / (Constants::e() * Constants::c());
#pragma omp parallel for collapse(3)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto target = flat(g, i, j, k);
                auto&      result = first[target];
                result            = {0, 0, 0};
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        if (a == b)
                            continue;
                        const int    axis = 3 - a - b;
                        const double sign = a == (axis + 1) % 3 ? -1. : 1.;
                        for (int t = 0; t < 2; ++t)
                            for (int s = 0; s < 2; ++s) {
                                const index_t x = i + t * (b == 0), y = j + t * (b == 1), z = k + t * (b == 2);
                                const auto    edge   = flat(g, x, y, z);
                                const auto    source = flat(g, x - s * (a == 0), y - s * (a == 1), z - s * (a == 2));
                                const int     corner = a == (axis + 1) % 3 ? 2 * s + t : 2 * t + s;
                                result[a] += sign * factor * coefficients[edge][4 * axis + corner] * w[source][b];
                            }
                    }
                g(i, j, k).E = result;
            }
}

// Pair order 2: each pair of perpendicular live faces shares one coefficient,
// B bilinear at their midpoint over the mean of the two face densities. With
// axial set, each edge B is first averaged along the edge (pair_edge_field).
void calc_pair2_midpoint(Grid& g, SolverWorkspace& ws, bool axial)
{
    // Reversing the pair reverses only the cross-product sign: density,
    // B interpolation and 1/4 weight stay identical.
    const index_t nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
    const auto&   w            = ws.ohm_face_current;
    const auto&   face_density = ws.ohm_face_density;
    auto&         first        = ws.ohm_edge_first;
    const double  factor       = 0.25 / (Constants::e() * Constants::c());
    int           invalid_pair = 0;
#pragma omp parallel for collapse(3) reduction(| : invalid_pair)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto target = flat(g, i, j, k);
                auto&      result = first[target];
                result            = {0, 0, 0};
                for (int a = 0; a < 3; ++a) {
                    const double na = face_density[target][a];
                    if (!(na > 0))
                        continue;
                    for (int b = 0; b < 3; ++b) {
                        if (a == b)
                            continue;
                        const int    axis = 3 - a - b;
                        const double sign = (a == (axis + 1) % 3) ? -1.0 : 1.0;
                        for (int t = 0; t <= 1; ++t)
                            for (int s = 0; s <= 1; ++s) {
                                const index_t x = i + t * (b == 0), y = j + t * (b == 1), z = k + t * (b == 2);
                                const auto    source = flat(g, x - s * (a == 0), y - s * (a == 1), z - s * (a == 2));
                                const double  nb     = face_density[source][b];
                                if (!(nb > 0))
                                    continue; // projected/ghost face
                                const int    da = 1 - 2 * s, db = 1 - 2 * t;
                                const double bp =
                                    (9.0 / 16.0) * pair_edge_field(g, x, y, z, axis, axial)
                                    + (3.0 / 16.0)
                                          * pair_edge_field(
                                              g, x + da * (a == 0), y + da * (a == 1), z + da * (a == 2), axis, axial)
                                    + (3.0 / 16.0)
                                          * pair_edge_field(
                                              g, x + db * (b == 0), y + db * (b == 1), z + db * (b == 2), axis, axial)
                                    + (1.0 / 16.0)
                                          * pair_edge_field(g,
                                                            x + da * (a == 0) + db * (b == 0),
                                                            y + da * (a == 1) + db * (b == 1),
                                                            z + da * (a == 2) + db * (b == 2),
                                                            axis,
                                                            axial);
                                result[a] += sign * factor * bp / (0.5 * na + 0.5 * nb) * w[source][b];
                            }
                    }
                }
                if (!is_finite(result))
                    invalid_pair = 1;
            }
    if (invalid_pair)
        throw std::runtime_error("Ohm face-pair electric field overflowed");
    publish_interior_field(g, first);
}

// AdjointA2: E = -P A^T K A P W. A takes the two face currents perpendicular
// to each edge there, K = B x /(e c n_edge) crosses them with the edge B, and
// A^T brings the two resulting components back to the faces.
void calc_adjoint_a2(Grid& g, const Config::Parameters& p, SolverWorkspace& ws, bool fourth_order, bool density_split)
{
    const index_t nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
    const auto&   w               = ws.ohm_face_current;
    const auto&   inverse_density = ws.ohm_face_inverse_sqrt_density;
    auto&         first           = ws.ohm_edge_first;
    auto&         second          = ws.ohm_edge_second;
    auto&         cubic           = ws.ohm_edge_cubic;

    // first/second contain the two electric components created at each edge.
    // For Bx they are (Hy,Hz), for By (Hz,Hx), for Bz (Hx,Hy).
    // All edges touching P's support are visited, including the high boundary
    // edges. This matters: truncating those edges alone destroys A^T pairing.
    const double inv_ec       = 1.0 / (Constants::e() * Constants::c());
    int          invalid_edge = 0;
#pragma omp parallel for collapse(3) reduction(| : invalid_edge)
    for (index_t i = 0; i < nx; ++i)
        for (index_t j = 0; j < ny; ++j)
            for (index_t k = 0; k < nz; ++k) {
                const auto n = flat(g, i, j, k);
                first[n]     = {0.0, 0.0, 0.0};
                second[n]    = {0.0, 0.0, 0.0};
                if (fourth_order)
                    cubic[n] = 0;
                if (i < 1 || j < 1 || k < 1)
                    continue;
                for (int axis = 0; axis < 3; ++axis) {
                    const int     a = (axis + 1) % 3, b = (axis + 2) % 3;
                    const index_t ia = i - (a == 0), ja = j - (a == 1), ka = k - (a == 2);
                    const index_t ib = i - (b == 0), jb = j - (b == 1), kb = k - (b == 2);
                    double        wa   = 0.5 * (w[n][a] + w[flat(g, ib, jb, kb)][a]);
                    double        wb   = 0.5 * (w[n][b] + w[flat(g, ia, ja, ka)][b]);
                    const bool    live = live_face(g, p, i, j, k, a) || live_face(g, p, ib, jb, kb, a)
                                         || live_face(g, p, i, j, k, b) || live_face(g, p, ia, ja, ka, b);
                    if (!live)
                        continue;
                    if (fourth_order) {
                        // Select a single stencil for both currents at this
                        // edge. The transpose below reads this same decision.
                        bool complete = true;
                        for (int s = -2; s <= 1; ++s) {
                            complete = complete
                                       && live_face(g, p, i + s * (b == 0), j + s * (b == 1), k + s * (b == 2), a)
                                       && live_face(g, p, i + s * (a == 0), j + s * (a == 1), k + s * (a == 2), b);
                        }
                        if (complete) {
                            cubic[n] |= static_cast<unsigned char>(1u << axis);
                            auto interpolate = [&](int component, int direction) {
                                auto sample = [&](int s) {
                                    return w[flat(
                                        g, i + s * (direction == 0), j + s * (direction == 1), k + s * (direction == 2))]
                                            [component];
                                };
                                return (-sample(-2) + 9.0 * sample(-1) + 9.0 * sample(0) - sample(1)) / 16.0;
                            };
                            wa = interpolate(a, b);
                            wb = interpolate(b, a);
                        }
                    }
                    const double ne =
                        0.25
                        * (g(i, j, k).NP + g(ia, ja, ka).NP + g(ib, jb, kb).NP
                           + g(i - (a == 0) - (b == 0), j - (a == 1) - (b == 1), k - (a == 2) - (b == 2)).NP);
                    if (!(ne > 0.0) || !std::isfinite(ne)) {
                        invalid_edge |= 1;
                        continue;
                    }
                    const double coefficient = g(i, j, k).B[axis] * inv_ec / (density_split ? 1.0 : ne);
                    first[n][axis]           = -coefficient * wb;
                    second[n][axis]          = coefficient * wa;
                    if (!std::isfinite(first[n][axis]) || !std::isfinite(second[n][axis]))
                        invalid_edge |= 2;
                }
            }
    if (invalid_edge & 1)
        throw std::runtime_error("edge-adjoint Ohm requires positive finite density on every active edge");
    if (invalid_edge & 2)
        throw std::runtime_error("edge-adjoint Ohm edge electric field overflowed");

    if (fourth_order) {
        // E = P A^T K A P W. Each contributing edge supplies its own
        // interpolation weight, including mixed A2/A4 near held/outer faces.
#pragma omp parallel for collapse(3)
        for (index_t i = 1; i < nx - 1; ++i)
            for (index_t j = 1; j < ny - 1; ++j)
                for (index_t k = 1; k < nz - 1; ++k) {
                    auto gather = [&](const std::vector<DblVector>& values, int axis, int direction) {
                        double result = 0.0;
                        for (int t = -1; t <= 2; ++t) {
                            const index_t x = i + t * (direction == 0), y = j + t * (direction == 1),
                                          z = k + t * (direction == 2);
                            if (x >= nx || y >= ny || z >= nz)
                                continue;
                            const auto   n      = flat(g, x, y, z);
                            const double weight = (cubic[n] & (1u << axis))
                                                      ? ((t == 0 || t == 1) ? 9.0 / 16.0 : -1.0 / 16.0)
                                                      : ((t == 0 || t == 1) ? 0.5 : 0.0);
                            result += weight * values[n][axis];
                        }
                        return result;
                    };
                    auto& e = g(i, j, k).E;
                    e.x     = live_face(g, p, i, j, k, 0) ? gather(second, 1, 2) + gather(first, 2, 1) : 0.0;
                    e.y     = live_face(g, p, i, j, k, 1) ? gather(first, 0, 2) + gather(second, 2, 0) : 0.0;
                    e.z     = live_face(g, p, i, j, k, 2) ? gather(second, 0, 1) + gather(first, 1, 0) : 0.0;
                }
        return;
    }

    // Gather, rather than scatter, makes each output face belong to one thread.
    // Outer ghost values remain the responsibility of the boundary callback.
#pragma omp parallel for collapse(3)
    for (index_t i = 1; i < nx - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const auto n        = flat(g, i, j, k);
                auto&      electric = g(i, j, k).E;
                electric.x          = live_face(g, p, i, j, k, 0) ? 0.5
                                                                        * (second[n].y + second[flat(g, i, j, k + 1)].y
                                                                           + first[n].z + first[flat(g, i, j + 1, k)].z)
                                                                  : 0.0;
                electric.y = live_face(g, p, i, j, k, 1) ? 0.5
                                                               * (first[n].x + first[flat(g, i, j, k + 1)].x
                                                                  + second[n].z + second[flat(g, i + 1, j, k)].z)
                                                         : 0.0;
                electric.z = live_face(g, p, i, j, k, 2) ? 0.5
                                                               * (second[n].x + second[flat(g, i, j + 1, k)].x
                                                                  + first[n].y + first[flat(g, i + 1, j, k)].y)
                                                         : 0.0;
                if (density_split) {
                    // Same diagonal scaling on both sides preserves skew:
                    // E = P S A^T K A S P W, with K = B cross/(e c).
                    for (int axis = 0; axis < 3; ++axis)
                        electric[axis] *= inverse_density[n][axis];
                }
            }
}

} // namespace

void validate_ohm_edge_adjoint_parameters(const Config::Parameters& p)
{
    // The Lua schema is not the only entry point: direct parameter setters
    // can supply an integer that does not name any implemented operator.
    if (p.ohm_law != OhmLaw::Standard && p.ohm_law != OhmLaw::AdjointA2 && p.ohm_law != OhmLaw::Pair)
        throw std::invalid_argument("ohm_law must be Standard, AdjointA2 or Pair; the supplied "
                                    "value does not select an implemented Ohm operator.");

    if (p.ohm_spectral_periodic_axes < 0 || p.ohm_spectral_periodic_axes > 7)
        throw std::invalid_argument("ohm_spectral_periodic_axes must be a bit mask in [0,7]");
    if (p.ohm_spectral_periodic_axes && !p.ohm_experimental_spectral_correction && !p.ohm_experimental_compatible_curl)
        throw std::invalid_argument("ohm_spectral_periodic_axes requires ohm_experimental_spectral_correction");
    if (p.ohm_experimental_spectral_correction
        && (p.ohm_law != OhmLaw::Pair || p.ohm_experimental_interpolation_order != 4 || p.ohm_experimental_density_split
            || p.magnetic_field_alg != MagneticFieldAlg::FDTD || p.isotropic_curl_enabled
            || p.curl_grid_filter_strength != 0.0 || p.ohm_face_B_isotropic_enabled))
        throw std::invalid_argument("Hall spectral correction requires Pair order 4 with ordinary FDTD Yee curls, "
                                    "no density split, no isotropic curl, no curl grid filter, and no face-B smoothing");

    if (p.ohm_experimental_compatible_curl
        && (p.ohm_law != OhmLaw::Pair || p.ohm_experimental_interpolation_order != 10
            || p.ohm_spectral_periodic_axes != 7 || p.ohm_experimental_spectral_correction
            || p.ohm_experimental_density_split || p.magnetic_field_alg != MagneticFieldAlg::FDTD
            || p.isotropic_curl_enabled || p.curl_grid_filter_strength != 0.0 || p.use_filtering
            || p.ohm_face_B_isotropic_enabled || !p.cold_electrons_enabled || p.resistivity != 0.0
            || p.kappa_friction != 0.0 || p.hyper_resistivity != 0.0 || p.save_energy_budget))
        throw std::invalid_argument("compatible Hall curl requires periodic all-live Pair/order10, cold FDTD, "
                                    "zero dissipation, no filters or Q correction, and the legacy energy ledger "
                                    "disabled");

    // Both paired laws have explicit order-2 and order-4 transfers. Density
    // splitting remains an AdjointA2 option; Pair has its own shared density.
    if (p.ohm_experimental_interpolation_order != 2 && p.ohm_experimental_interpolation_order != 4
        && !(p.ohm_experimental_interpolation_order == 10 && p.ohm_experimental_compatible_curl))
        throw std::invalid_argument("ohm_experimental_interpolation_order is the order of the "
                                    "paired face/edge interpolation: 2 (nearest averages), 4 (cubic reconstruction), "
                                    "or 10 only with the periodic compatible Hall curl.");
    if (p.ohm_experimental_interpolation_order == 4 && p.ohm_law == OhmLaw::Standard)
        throw std::invalid_argument("The order 4 interpolation requires ohm_law = AdjointA2 "
                                    "or Pair. Standard has no paired transfer to reweight.");
    if (p.ohm_experimental_density_split && p.ohm_law != OhmLaw::AdjointA2)
        throw std::invalid_argument("The symmetric face-density normalization changes how the "
                                    "adjoint A2 paired transfer divides by density, so it requires ohm_law = "
                                    "AdjointA2. Standard has no paired transfer to normalize, and Pair already "
                                    "shares one density between the two coupled components.");
    if (p.ohm_experimental_density_split && p.ohm_experimental_interpolation_order == 4)
        throw std::invalid_argument("The symmetric face-density normalization and the order 4 "
                                    "interpolation both rewrite the weights of the same paired transfer, and no "
                                    "branch applies one on top of the other. Each was measured on its own; ask for "
                                    "one.");
    if (p.ohm_pair_axial_isotropy
        && (p.ohm_law != OhmLaw::Pair || p.ohm_experimental_interpolation_order != 2
            || p.ohm_experimental_spectral_correction || p.ohm_experimental_compatible_curl))
        throw std::invalid_argument("ohm_pair_axial_isotropy adds the axial 1/6, 2/3, 1/6 weights "
                                    "to B in the shared coefficient of the second-order face pair, so it "
                                    "requires ohm_law = Pair with ohm_experimental_interpolation_order = 2. "
                                    "Standard and AdjointA2 have no face pair, and the order 4, spectral and "
                                    "compatible-curl variants build their coefficient by other reconstructions.");
    // The face-B pass is a variant of Standard's own interpolation of B to the
    // face; the paired laws interpolate B at the edge or at the pair midpoint
    // and have no such face average to smooth.
    if (p.ohm_face_B_isotropic_enabled && p.ohm_edge_adjoint())
        throw std::invalid_argument("ohm_face_B_isotropic_enabled smooths the face average of B in "
                                    "Standard's motional term. AdjointA2 and Pair take B at the edge or at the "
                                    "midpoint of two faces instead, so the pass would be logged and then not run; "
                                    "ask for it only with ohm_law = Standard.");
    // Nothing else is refused. The paired laws replace only the motional term;
    // pressure and resistivity are added to it by calc_electric_field exactly
    // as for Standard, the current is formed with the curl the case chose, and
    // the rest of the scheme (pusher, integrator, filters, MPI's replicated
    // grid) hands them the same moments and fields it hands Standard.
}

void calc_electric_field_edge_adjoint(Grid& g, const Config::Parameters& p, SolverWorkspace& ws)
{
    validate_ohm_edge_adjoint_parameters(p);
    if (!p.ohm_edge_adjoint())
        throw std::invalid_argument("edge-adjoint Ohm helper requires ohm_law = AdjointA2 or Pair");
    if (g.size_x() < 3 || g.size_y() < 3 || g.size_z() < 3 || !std::isfinite(p.h) || !(p.h > 0.0) || g.step() != p.h)
        throw std::invalid_argument("edge-adjoint Ohm requires a 3D interior and matching positive grid step");

    // No exceptions escape OpenMP regions, and E is untouched until validation
    // and both scratch stages have succeeded.
    int invalid_grid = 0;
#pragma omp parallel for reduction(| : invalid_grid)
    for (index_t n = 0; n < g.raw_size(); ++n) {
        const auto& cell = g.raw_get_unchecked(n);
        if (!std::isfinite(cell.NP) || cell.NP < 0.0)
            invalid_grid |= 2;
        if (!is_finite(cell.B))
            invalid_grid |= 4;
    }
    if (invalid_grid & 2)
        throw std::runtime_error("edge-adjoint Ohm requires finite nonnegative cell density");
    if (invalid_grid & 4)
        throw std::runtime_error("edge-adjoint Ohm requires finite magnetic field");

    if (ws.ohm_face_current.size() != g.raw_size())
        throw std::invalid_argument("edge-adjoint Ohm expects the curl of B in its face-current buffer");
    const bool spectral      = p.ohm_experimental_spectral_correction || p.ohm_experimental_compatible_curl;
    const bool fourth_order  = p.ohm_experimental_interpolation_order == 4;
    const bool pair_midpoint = p.ohm_pair_midpoint();
    const bool density_split = p.ohm_experimental_density_split;
    ws.ohm_edge_first.resize(g.raw_size());
    ws.ohm_edge_second.resize(g.raw_size());
    if (fourth_order && !pair_midpoint)
        ws.ohm_edge_cubic.resize(g.raw_size());
    if (density_split)
        ws.ohm_face_inverse_sqrt_density.resize(g.raw_size());
    if (pair_midpoint)
        ws.ohm_face_density.resize(g.raw_size());

    form_face_current(g, p, ws, spectral, density_split, pair_midpoint);

    if (p.ohm_experimental_compatible_curl) {
        calc_pair10_motional(g, p, ws.ohm_face_current, ws.ohm_edge_first);
        publish_interior_field(g, ws.ohm_edge_first);
        return;
    }
    if (spectral) {
        calc_pair4_spectral(g, p, ws);
        return;
    }
    if (pair_midpoint) {
        if (fourth_order)
            calc_pair4_midpoint(g, ws);
        else if (ParticleMass::prepare(g))
            calc_pair2_mass_coupling(g, p, ws);
        else
            calc_pair2_midpoint(g, ws, p.ohm_pair_axial_isotropy);
        return;
    }
    calc_adjoint_a2(g, p, ws, fourth_order, density_split);
}

} // namespace PIC
