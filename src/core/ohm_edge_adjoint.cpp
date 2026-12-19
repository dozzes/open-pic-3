#include "core/ohm_edge_adjoint.h"
#include "core/field_solver.h"
#include "core/particle_mass_coupling.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace PIC {
namespace {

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

// Turns the curl that calc_electric_field left in ws.ohm_face_current into
// W = J_deposited - c curl(B)/(4 pi) on live interior faces (zero elsewhere),
// and stores in ws.ohm_face_density the face density the pair divides by.
void form_face_current(Grid& g, const Config::Parameters& p, SolverWorkspace& ws)
{
    auto&         w            = ws.ohm_face_current;
    auto&         face_density = ws.ohm_face_density;
    const auto&   deposited    = ws.deposited_face_momentum;
    const index_t nx = g.size_x(), ny = g.size_y(), nz = g.size_z();
    const double  dep_factor  = Constants::e() / g.cell_volume();
    const double  curl_factor = Constants::c() / (4.0 * Constants::pi() * p.h);
    if (!deposited.empty() && deposited.size() != g.raw_size())
        throw std::invalid_argument("Pair Ohm deposited momentum snapshot size mismatch");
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
                face_density[flat(g, i, j, k)] = {0.0, 0.0, 0.0};
                if (i < 1 || j < 1 || k < 1 || i + 1 >= nx || j + 1 >= ny || k + 1 >= nz)
                    continue;
                const auto& cell = g(i, j, k);
                for (int axis = 0; axis < 3; ++axis) {
                    if (!live_face(g, p, i, j, k, axis))
                        continue;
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
                    // Use the same positive cell-density mean as ordinary
                    // Ohm on this face, including the existing density floor.
                    const double ne = 0.5 * (cell.NP + g(i - (axis == 0), j - (axis == 1), k - (axis == 2)).NP);
                    if (!(ne > 0.0) || !std::isfinite(ne)) {
                        invalid_moment |= 8;
                        continue;
                    }
                    face_density[flat(g, i, j, k)][axis] = ne;
                }
            }
    if (invalid_moment & 1)
        throw std::runtime_error("Pair Ohm requires finite nonnegative face weights and finite ion velocities");
    if (invalid_moment & 2)
        throw std::runtime_error(
            "Pair Ohm cannot reconstruct deposited current on nonempty normalization-fallback faces");
    if (invalid_moment & 4)
        throw std::runtime_error("Pair Ohm face current overflowed");
    if (invalid_moment & 8)
        throw std::runtime_error("Pair Ohm requires positive finite density on every active face");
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

} // namespace

void validate_ohm_edge_adjoint_parameters(const Config::Parameters& p)
{
    // The Lua schema is not the only entry point: direct parameter setters
    // can supply an integer that does not name any implemented operator,
    // including the value 1 that named the AdjointA2 law before its removal.
    if (p.ohm_law != OhmLaw::Standard && p.ohm_law != OhmLaw::Pair)
        throw std::invalid_argument("ohm_law must be Standard or Pair; the supplied value does not select an "
                                    "implemented Ohm operator (AdjointA2 and the experimental Pair variants were "
                                    "removed from the release).");
    if (p.ohm_pair_axial_isotropy && p.ohm_law != OhmLaw::Pair)
        throw std::invalid_argument("ohm_pair_axial_isotropy adds the axial 1/6, 2/3, 1/6 weights "
                                    "to B in the shared coefficient of the face pair, so it requires "
                                    "ohm_law = Pair. Standard has no face pair.");
    // The face-B pass is a variant of Standard's own interpolation of B to the
    // face; Pair interpolates B at the midpoint of two faces and has no such
    // face average to smooth.
    if (p.ohm_face_B_isotropic_enabled && p.ohm_edge_adjoint())
        throw std::invalid_argument("ohm_face_B_isotropic_enabled smooths the face average of B in "
                                    "Standard's motional term. Pair takes B at the midpoint of two faces "
                                    "instead, so the pass would be logged and then not run; ask for it only "
                                    "with ohm_law = Standard.");
    // Nothing else is refused. Pair replaces only the motional term; pressure
    // and resistivity are added to it by calc_electric_field exactly as for
    // Standard, the current is formed with the curl the case chose, and the
    // rest of the scheme (pusher, integrator, filters, MPI's replicated grid)
    // hands it the same moments and fields it hands Standard.
}

void calc_electric_field_edge_adjoint(Grid& g, const Config::Parameters& p, SolverWorkspace& ws)
{
    validate_ohm_edge_adjoint_parameters(p);
    if (!p.ohm_edge_adjoint())
        throw std::invalid_argument("Pair Ohm helper requires ohm_law = Pair");
    if (g.size_x() < 3 || g.size_y() < 3 || g.size_z() < 3 || !std::isfinite(p.h) || !(p.h > 0.0) || g.step() != p.h)
        throw std::invalid_argument("Pair Ohm requires a 3D interior and matching positive grid step");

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
        throw std::runtime_error("Pair Ohm requires finite nonnegative cell density");
    if (invalid_grid & 4)
        throw std::runtime_error("Pair Ohm requires finite magnetic field");

    if (ws.ohm_face_current.size() != g.raw_size())
        throw std::invalid_argument("Pair Ohm expects the curl of B in its face-current buffer");
    ws.ohm_edge_first.resize(g.raw_size());
    ws.ohm_face_density.resize(g.raw_size());

    form_face_current(g, p, ws);

    if (ParticleMass::prepare(g))
        calc_pair2_mass_coupling(g, p, ws);
    else
        calc_pair2_midpoint(g, ws, p.ohm_pair_axial_isotropy);
}

} // namespace PIC
