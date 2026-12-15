#include "core/field_solver.h"
#include "core/filters.h"
#include "core/electron_pressure_face.h"
#include "core/field_stage_diagnostics.h"
#include "core/field_energy_budget.h"
#include "core/ohm_edge_adjoint.h"
#include "core/compatible_hall_curl.h"
#include "io/io_utilities.h"

#define _USE_MATH_DEFINES
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <vector>

#include "pocketfft_hdronly.h"

namespace PIC {

namespace {

// ---------------------------------------------------------------------------
// Stencil vocabulary. Every curl below is assembled from the same first
// differences; the templates exist so that the three curl variants (plain,
// transversely smoothed, taken of a smoothed copy) are one expression each,
// with the floating-point grouping of the hand-written stencils they replace.
// ---------------------------------------------------------------------------

enum Axis { X, Y, Z };

struct Node
{
    index_t i, j, k;
};

// The node d cells away along A. index_t is unsigned, so d = -1 wraps and the
// addition wraps back: the same index as writing i - 1.
template <Axis A> Node shift(Node n, int d)
{
    const auto step = static_cast<index_t>(d);
    if constexpr (A == X)
        n.i += step;
    else if constexpr (A == Y)
        n.j += step;
    else
        n.k += step;
    return n;
}

template <Axis C, class V> auto& comp(V& v)
{
    if constexpr (C == X)
        return v.x;
    else if constexpr (C == Y)
        return v.y;
    else
        return v.z;
}

template <Axis A> constexpr Axis next_axis = static_cast<Axis>((A + 1) % 3);

Cell& at(Grid& grid, Node n)
{
    return grid(n.i, n.j, n.k);
}
const Cell& at(const Grid& grid, Node n)
{
    return grid(n.i, n.j, n.k);
}

// A vector field of the grid, read at a node.
template <DblVector Cell::* Field> struct GridField
{
    const Grid&      grid;
    const DblVector& operator()(Node n) const { return at(grid, n).*Field; }
};

// The copy build_curl_source leaves in the workspace, flat [x][y][z].
struct FlatField
{
    const std::vector<DblVector>& data;
    index_t                       ny, nz;
    const DblVector&              operator()(Node n) const { return data[(n.i * ny + n.j) * nz + n.k]; }
};

FlatField flat_field(const Grid& grid, const std::vector<DblVector>& data)
{
    return {data, grid.size_y(), grid.size_z()};
}

// The new compatible curl is defined on the all-live periodic interior tile.
// Refuse a held mask before publishing either UE, E or B: projecting a curl
// and subsequently dropping held magnetic components would destroy div(C)=0.
void require_compatible_grid(const Grid& grid, const Config::Parameters& params)
{
    validate_ohm_edge_adjoint_parameters(params);
    if (grid.size_x() < 3 || grid.size_y() < 3 || grid.size_z() < 3 || grid.step() != params.h || !(params.h > 0)
        || !std::isfinite(params.h))
        throw std::invalid_argument("compatible Hall curl requires an interior tile and matching positive h");
    for (index_t n = 0; n < grid.raw_size(); ++n) {
        const auto& cell = grid.raw_get_unchecked(n);
        if (field_is_held(cell, params) || !(cell.NP > 0) || !std::isfinite(cell.NP) || !is_finite(cell.B)
            || cell.eta != 0.0)
            throw std::invalid_argument(
                "compatible Hall curl requires all-live positive-density finite data and cell eta=0");
    }
}

std::vector<DblVector> compatible_grid_curl(const Grid&               grid,
                                            const Config::Parameters& params,
                                            DblVector Cell::* member,
                                            bool              adjoint)
{
    require_compatible_grid(grid, params);
    std::vector<DblVector> input(grid.raw_size()), output;
    for (index_t n = 0; n < grid.raw_size(); ++n)
        input[n] = grid.raw_get_unchecked(n).*member;
    double scale = 0;
    for (index_t i = 1; i < grid.size_x() - 1; ++i)
        for (index_t j = 1; j < grid.size_y() - 1; ++j)
            for (index_t k = 1; k < grid.size_z() - 1; ++k)
                for (int a = 0; a < 3; ++a)
                    scale = std::max(scale, std::abs((grid(i, j, k).*member)[a]));
    const double tolerance = 64 * std::numeric_limits<double>::epsilon() * scale;
    // Check the actual input boundary, not just the periodic-axis declaration.
    // Field callbacks must synchronize the same independent tile before each
    // curl. Absorbing/held callbacks cannot silently enter this experiment.
    for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
            for (index_t k = 0; k < grid.size_z(); ++k) {
                if (i > 0 && j > 0 && k > 0 && i + 1 < grid.size_x() && j + 1 < grid.size_y() && k + 1 < grid.size_z())
                    continue;
                const auto wrap = [](index_t x, index_t n) {
                    return x == 0 ? n - 2 : x == n - 1 ? 1 : x;
                };
                const auto& actual = grid(i, j, k).*member;
                const auto& expected =
                    grid(wrap(i, grid.size_x()), wrap(j, grid.size_y()), wrap(k, grid.size_z())).*member;
                if (!is_finite(actual) || std::abs(actual.x - expected.x) > tolerance
                    || std::abs(actual.y - expected.y) > tolerance || std::abs(actual.z - expected.z) > tolerance)
                    throw std::invalid_argument(
                        "compatible Hall curl requires synchronized periodic B/E ghosts; boundary data disagree with the N-2 tile");
            }
    apply_compatible_hall_curl(input, output, {grid.size_x(), grid.size_y(), grid.size_z()}, adjoint);
    return output;
}

const Cell& periodic_lower(const Grid& grid, Node n, int axis)
{
    index_t       coordinate[3] = {n.i, n.j, n.k};
    const index_t size[3]       = {grid.size_x(), grid.size_y(), grid.size_z()};
    coordinate[axis]            = coordinate[axis] == 1 ? size[axis] - 2 : coordinate[axis] - 1;
    return grid(coordinate[0], coordinate[1], coordinate[2]);
}

const Cell& electron_lower(const Grid& grid, Node n, int axis, const Config::Parameters& params)
{
    const bool spectral = params.ohm_experimental_spectral_correction || params.ohm_experimental_compatible_curl;
    return spectral && (params.ohm_spectral_periodic_axes & (1 << axis))
               ? periodic_lower(grid, n, axis)
               : grid(n.i - (axis == 0), n.j - (axis == 1), n.k - (axis == 2));
}

// Faraday differences E on faces into B on edges (backward differences),
// Ampere differences B on edges into currents on faces (forward ones).
enum class Stagger { FacesToEdges, EdgesToFaces };

// d_A of component C.
template <Stagger S, Axis A, Axis C, class Field> double difference(const Field& f, Node n)
{
    if constexpr (S == Stagger::FacesToEdges)
        return comp<C>(f(n)) - comp<C>(f(shift<A>(n, -1)));
    else
        return comp<C>(f(shift<A>(n, 1))) - comp<C>(f(n));
}

// The same difference on the four lines around this one, across the two axes
// transverse to A in ascending order, -1 before +1.
template <Stagger S, Axis A, Axis C, class Field> double transverse_ring(const Field& f, Node n)
{
    constexpr Axis T1 = A == X ? Y : X;
    constexpr Axis T2 = A == Z ? Y : Z;
    return difference<S, A, C>(f, shift<T1>(n, -1)) + difference<S, A, C>(f, shift<T1>(n, 1))
           + difference<S, A, C>(f, shift<T2>(n, -1)) + difference<S, A, C>(f, shift<T2>(n, 1));
}

template <class Field> struct PlainDerivative
{
    Field field;
};

// Weights (1-4g, g, g, g, g) with g = isotropic_curl_weight. Only g = 1/24
// cancels the leading O(h^2 k^4) anisotropy of curl-curl, and only when both
// curls carry it, so Faraday and Ampere always share one g. The increment it
// gives B is not divergence-free: d_y E_z is smoothed over x and z, d_x E_z over
// y and z, so the two never meet as one operator (isotropic_curl.plain_divergence).
template <class Field> struct SmoothedDerivative
{
    Field  field;
    double w0;
    double g;
};

template <class Field> PlainDerivative<Field> plain(Field field)
{
    return {field};
}

template <class Field> SmoothedDerivative<Field> smoothed(Field field, const Config::Parameters& params)
{
    const double g = params.isotropic_curl_weight;
    return {field, 1.0 - 4.0 * g, g};
}

template <Stagger S, Axis A, Axis C, class Field> double derivative(const PlainDerivative<Field>& d, Node n)
{
    return difference<S, A, C>(d.field, n);
}

template <Stagger S, Axis A, Axis C, class Field> double derivative(const SmoothedDerivative<Field>& d, Node n)
{
    return d.w0 * difference<S, A, C>(d.field, n) + d.g * transverse_ring<S, A, C>(d.field, n);
}

// Unscaled curl: component a is d_b F_c - d_c F_b for cyclic (a, b, c).
template <Stagger S, class Derivative> DblVector curl(const Derivative& d, Node n)
{
    return DblVector(derivative<S, Y, Z>(d, n) - derivative<S, Z, Y>(d, n),
                     derivative<S, Z, X>(d, n) - derivative<S, X, Z>(d, n),
                     derivative<S, X, Y>(d, n) - derivative<S, Y, X>(d, n));
}

// Every node the solvers update; the outermost layer belongs to the boundary
// conditions.
template <class Body> void for_each_interior(const Grid& grid, const Body& body)
{
    const index_t nx = grid.size_x() - 1;
    const index_t ny = grid.size_y() - 1;
    const index_t nz = grid.size_z() - 1;
#pragma omp parallel for collapse(3)
    for (index_t i = 1; i < nx; ++i)
        for (index_t j = 1; j < ny; ++j)
            for (index_t k = 1; k < nz; ++k)
                body(Node{i, j, k});
}

// Which components of a cell's B the induction step may move. Each B edge is
// driven by the four E faces of its plain stencil; one whose four faces are all
// held has no equation behind it. The rim of a held region stays driven: there
// the body acts as an inner boundary on the plasma around it. The plain curl
// asks too, because the floor mask can change between Ohm's law and the
// closing Faraday step; the smoothed curl reaches one cell past the stencil and
// the spectral one has no stencil at all.
struct DrivenComponents
{
    bool x = false;
    bool y = false;
    bool z = false;

    bool any() const { return x || y || z; }
};

// The face normal to A between n and its lower neighbour along A.
template <Axis A> bool live_face(const Grid& grid, const Config::Parameters& params, Node n)
{
    return face_has_plasma(at(grid, n), at(grid, shift<A>(n, -1)), params);
}

DrivenComponents driven_components(const Grid& grid, const Config::Parameters& params, Node n)
{
    const auto x_face = [&](Node m) {
        return live_face<X>(grid, params, m);
    };
    const auto y_face = [&](Node m) {
        return live_face<Y>(grid, params, m);
    };
    const auto z_face = [&](Node m) {
        return live_face<Z>(grid, params, m);
    };

    DrivenComponents driven;
    driven.x = z_face(n) || z_face(shift<Y>(n, -1)) || y_face(n) || y_face(shift<Z>(n, -1));
    driven.y = x_face(n) || x_face(shift<Z>(n, -1)) || z_face(n) || z_face(shift<X>(n, -1));
    driven.z = y_face(n) || y_face(shift<X>(n, -1)) || x_face(n) || x_face(shift<Y>(n, -1));
    return driven;
}

// B -= c*tau/2/h * dt_fraction * curl(E), component by component.
template <class Derivative>
void faraday_sweep(Grid& grid, const Config::Parameters& params, const Derivative& d, double ctau_2h, bool masked)
{
    for_each_interior(grid, [&](Node n) {
        const DrivenComponents driven = masked ? driven_components(grid, params, n) : DrivenComponents{true, true, true};
        if (!driven.any())
            return;
        const DblVector curl_E = curl<Stagger::FacesToEdges>(d, n);
        DblVector&      B      = at(grid, n).B;
        if (driven.x)
            B.x -= ctau_2h * curl_E.x;
        if (driven.y)
            B.y -= ctau_2h * curl_E.y;
        if (driven.z)
            B.z -= ctau_2h * curl_E.z;
    });
}

// Ue on face A, the one shared with the lower neighbour along A.
template <Axis A>
void set_face_electron_velocity(
    Cell& cell, const Cell& lower, double curl_B, double c_4pi_e_h, const Config::Parameters& params)
{
    const double ne_f = 0.5 * (cell.NP + lower.NP);
    // A paired Ohm law uses the deposited particle current, not n_face*UP.
    // Its ion contribution is installed below from that same raw moment.
    const double ion_velocity = params.ohm_edge_adjoint() ? 0.0 : comp<A>(cell.UP);
    comp<A>(cell.UE)          = face_has_plasma(cell, lower, params) ? ion_velocity - (c_4pi_e_h / ne_f) * curl_B : 0.0;
}

// Complete Ue=(J_deposited-J_Ampere)/(e*n_face) for the paired laws. Their
// motional field already uses this physical W, while thermal transport and
// pressure work consume Ue. Normalizing the ion part by UP_NP instead would
// use a different electron flux whenever the face deposit and the cell-density
// mean differ. Standard retains its existing interpolation convention.
void add_paired_deposited_velocity(Grid& grid, const Config::Parameters& params, SolverWorkspace& ws)
{
    if (!params.ohm_edge_adjoint())
        return;
    const auto& deposited = ws.deposited_face_momentum;
    if (!deposited.empty() && deposited.size() != grid.raw_size())
        throw std::invalid_argument("paired electron velocity deposited momentum snapshot size mismatch");
    const auto   ny = grid.size_y(), nz = grid.size_z();
    const double volume  = grid.cell_volume();
    int          invalid = 0;
#pragma omp parallel for collapse(3) reduction(| : invalid)
    for (index_t i = 1; i < grid.size_x() - 1; ++i)
        for (index_t j = 1; j < ny - 1; ++j)
            for (index_t k = 1; k < nz - 1; ++k) {
                const Node   n{i, j, k};
                auto&        cell = at(grid, n);
                const size_t slot = (static_cast<size_t>(i) * ny + j) * nz + k;
                for (int axis = 0; axis < 3; ++axis) {
                    const auto& lower = electron_lower(grid, n, axis, params);
                    if (!face_has_plasma(cell, lower, params))
                        continue;
                    const double ne     = 0.5 * (cell.NP + lower.NP);
                    const double weight = cell.UP_NP[axis], velocity = cell.UP[axis];
                    if (!(ne > 0.0) || !std::isfinite(ne) || !std::isfinite(weight) || weight < 0.0
                        || !std::isfinite(velocity)) {
                        invalid |= 1;
                        continue;
                    }
                    double momentum = weight * velocity;
                    if (weight <= 1.0e-6) {
                        if (!deposited.empty())
                            momentum = deposited[slot][axis];
                        else if (weight > 0.0 || velocity != 0.0) {
                            invalid |= 2;
                            continue;
                        }
                    }
                    const double updated = cell.UE[axis] + momentum / (volume * ne);
                    if (!std::isfinite(updated)) {
                        invalid |= 4;
                        continue;
                    }
                    cell.UE[axis] = updated;
                }
            }
    if (invalid & 1)
        throw std::runtime_error("paired electron velocity requires positive face density and finite deposited moments");
    if (invalid & 2)
        throw std::runtime_error("paired electron velocity cannot reconstruct a nonempty normalization-fallback deposit");
    if (invalid & 4)
        throw std::runtime_error("paired electron velocity overflowed");
}

template <class Derivative>
void electron_velocity_sweep(Grid& grid, const Config::Parameters& params, const Derivative& d)
{
    const double c_4pi_e_h = params.c_4pi_e_h();
    for_each_interior(grid, [&](Node n) {
        const DblVector curl_B = curl<Stagger::EdgesToFaces>(d, n);
        Cell&           cell   = at(grid, n);
        set_face_electron_velocity<X>(cell, electron_lower(grid, n, 0, params), curl_B.x, c_4pi_e_h, params);
        set_face_electron_velocity<Y>(cell, electron_lower(grid, n, 1, params), curl_B.y, c_4pi_e_h, params);
        set_face_electron_velocity<Z>(cell, electron_lower(grid, n, 2, params), curl_B.z, c_4pi_e_h, params);
    });
}

// d_A1 F_C1 - d_A2 F_C2 as Ohm's law has always grouped it, term by term:
// w0*d1 + g*ring1 - w0*d2 - g*ring2. That rounds differently from the
// difference of two smoothed derivatives in curl(), so it is kept apart.
template <Axis A1, Axis C1, Axis A2, Axis C2, class Field>
double ohm_smoothed_component(const SmoothedDerivative<Field>& s, Node n)
{
    constexpr Stagger S = Stagger::EdgesToFaces;
    return s.w0 * difference<S, A1, C1>(s.field, n) + s.g * transverse_ring<S, A1, C1>(s.field, n)
           - s.w0 * difference<S, A2, C2>(s.field, n) - s.g * transverse_ring<S, A2, C2>(s.field, n);
}

template <class Field> DblVector ohm_smoothed_curl(const SmoothedDerivative<Field>& s, Node n)
{
    return DblVector(ohm_smoothed_component<Y, Z, Z, Y>(s, n),
                     ohm_smoothed_component<Z, X, X, Z>(s, n),
                     ohm_smoothed_component<X, Y, Y, X>(s, n));
}

struct OhmTerms
{
    double c_4pi;
    double e_charge;
    double k_B;
    double inv_c;
    double inv_h;
    bool   cold;          // no pressure term at all, not a zero Te times one
    bool   face_B_across; // ohm_face_B_isotropic_enabled
    bool   paired;        // AdjointA2 or Pair: E arrives holding the motional term
};

// B.C on face A for the motional term: the two-point average along the third
// axis, optionally smoothed across the face along A with weights (1/8, 3/4, 1/8).
template <Axis A, Axis C> double face_B(const Grid& grid, Node n, bool across)
{
    constexpr Axis P       = static_cast<Axis>(3 - A - C);
    const auto     average = [&](int d) {
        const Node m = shift<A>(n, d);
        return 0.5 * (comp<C>(at(grid, m).B) + comp<C>(at(grid, shift<P>(m, 1)).B));
    };
    const double mid = average(0);
    return across ? 0.125 * average(-1) + 0.75 * mid + 0.125 * average(+1) : mid;
}

// Ue.C on face A: the mean of the four C faces around it.
template <Axis A, Axis C> double face_UE(const Grid& grid, Node n)
{
    const Node lower = shift<A>(n, -1);
    return 0.25
           * (comp<C>(at(grid, n).UE) + comp<C>(at(grid, shift<C>(n, 1)).UE) + comp<C>(at(grid, lower).UE)
              + comp<C>(at(grid, shift<C>(lower, 1)).UE));
}

// E on face A; adds the face's resistive power eta*j^2 to `dissipation` and,
// when given one, to its slot of the Joule deposit. A face without plasma gets
// E = 0 and dissipates nothing. Under a paired law E already holds the motional
// term, which calc_electric_field_edge_adjoint wrote; Standard's is formed here
// from Ue. Pair2's pressure uses its thermodynamic face mean; the ordinary
// resistive term and its Joule deposit keep their shared face current.
template <Axis A>
void set_face_electric_field(Grid&                     grid,
                             Node                      n,
                             double                    curl_B,
                             const OhmTerms&           t,
                             const Config::Parameters& params,
                             double&                   dissipation,
                             DblVector*                deposit,
                             DblVector*                ion_push)
{
    constexpr Axis P     = next_axis<A>;
    constexpr Axis Q     = next_axis<P>;
    Cell&          cell  = at(grid, n);
    const Cell&    lower = at(grid, shift<A>(n, -1));
    if (!face_has_plasma(cell, lower, params)) {
        comp<A>(cell.E) = 0.0;
        if (ion_push)
            comp<A>(*ion_push) = 0.0;
        return;
    }

    const double ne       = electron_pressure_face_density(cell, lower, params);
    const double grad_Pe  = t.cold ? 0.0 : t.k_B * (cell.NP * cell.Te - lower.NP * lower.Te) * t.inv_h;
    const double motional = t.paired ? comp<A>(cell.E)
                                     : (face_UE<A, Q>(grid, n) * face_B<A, P>(grid, n, t.face_B_across)
                                        - face_UE<A, P>(grid, n) * face_B<A, Q>(grid, n, t.face_B_across))
                                           * t.inv_c;
    const double eta_f    = 0.5 * (cell.eta + lower.eta);
    const double j        = t.c_4pi * curl_B;

    const double nonresistive = motional - grad_Pe / (t.e_charge * ne);
    comp<A>(cell.E)           = nonresistive + eta_f * j;
    if (ion_push)
        comp<A>(*ion_push) = nonresistive;
    const double power = eta_f * j * j;
    dissipation += power;
    if (deposit)
        comp<A>(*deposit) = power;
}

} // namespace

// Faraday's law applied once, B -= c*tau/2/h * dt_fraction * curl(E), on the
// Yee stencil: B on edges, E on faces. Which E it is handed and how the calls
// are staged in time is advance_magnetic_field_piece's business.
//
// isotropic_curl_enabled smooths each difference transversely
// (SmoothedDerivative); curl_grid_filter_strength keeps the plain differences
// and takes them of a copy of E smoothed along every axis (build_curl_source).
// is_valid() refuses both at once. Smoothing E here removes small-scale content
// from B itself, unlike the Ohm-side sites, and breaks the discrete Poynting
// identity: a filtered run's energy budget is an observation, not a guarantee.
void calc_magnetic_field_half_time(Grid& grid, const Config::Parameters& params, SolverWorkspace& ws, double dt_fraction)
{
    print_tm("calc_magnetic_field_half_time");

    // The whole step enters through this one prefactor, so a fraction of the
    // half step is the same stencil with a smaller coefficient.
    const double              ctau_2h = params.ctau_2h() * dt_fraction;
    const GridField<&Cell::E> E{grid};

    if (params.ohm_experimental_compatible_curl) {
        const auto values = compatible_grid_curl(grid, params, &Cell::E, false);
        const auto field  = flat_field(grid, values);
        for_each_interior(grid, [&](Node n) { at(grid, n).B -= ctau_2h * field(n); });
        return;
    }

    if (params.curl_grid_filter_in_faraday()) {
        // restore_zeros puts back the zeros of the held faces under the current
        // mask, so an undriven edge differences zeros and needs no mask here.
        build_curl_source(grid, &Cell::E, params, HeldFaces::restore_zeros, ws.curl_src_E);
        faraday_sweep(grid, params, plain(flat_field(grid, ws.curl_src_E)), ctau_2h, false);
    } else if (params.isotropic_curl_enabled) {
        faraday_sweep(grid, params, smoothed(E, params), ctau_2h, true);
    } else {
        faraday_sweep(grid, params, plain(E), ctau_2h, true);
    }
}

// The spectral counterpart of the function above, used in the same place: the
// Faraday uses exact k instead of Yee 2*sin(k*h/2)/h; Ampere remains Yee.
// On the C-grid E sits at (j+1/2)*h and B at j*h, so the
// derivative carries the backward-difference phase:
//   ik_stag = i*k*exp(-i*k*h/2) = (k*sin(k*h/2), k*cos(k*h/2)),
// which tends to ik as kh -> 0 and matches the Yee sign at Nyquist. The time
// discretisation is the caller's; CFL is set by the fast wave,
// tau*V_fast/h <= 2/(sqrt(3)*pi) (PSTD_tau in the Lua script). The FFT assumes
// periodic fields, so open boundaries wrap around; the boundary sweep after
// the step reduces that but does not remove it.
void calc_magnetic_field_pstd_half_time(Grid& grid, const Config::Parameters& params, SolverWorkspace& ws, double dt_fraction)
{
    if (params.ohm_experimental_compatible_curl)
        throw std::invalid_argument("compatible Hall curl uses the FDTD production dispatch");
    print_tm("calc_magnetic_field_pstd_half_time");

    using cd = std::complex<double>;
    using namespace pocketfft;

    const double  ctau_2 = params.ctau_2() * dt_fraction;
    const index_t Nx     = grid.size_x();
    const index_t Ny     = grid.size_y();
    const index_t Nz     = grid.size_z();
    const double  h      = grid.step();
    const size_t  N      = Nx * Ny * Nz;
    const auto    flat   = [Ny, Nz](index_t i, index_t j, index_t k) -> size_t {
        return i * Ny * Nz + j * Nz + k;
    };

    // Complex-to-complex keeps the spectral layout explicit on every axis; this
    // is an experimental solver, so clarity beats the smaller r2c storage.
    const stride_t sc    = {(ptrdiff_t)(Ny * Nz * sizeof(cd)), (ptrdiff_t)(Nz * sizeof(cd)), (ptrdiff_t)(sizeof(cd))};
    const shape_t  shape = {Nx, Ny, Nz};
    const shape_t  axes  = {0, 1, 2};
    const auto     fft   = [&](const std::vector<cd>& in, std::vector<cd>& out, bool forward, double scale) {
        c2c(shape, sc, sc, axes, forward, in.data(), out.data(), scale);
    };

    for (auto buffer : {&SolverWorkspace::pstd_Ex_r,
                        &SolverWorkspace::pstd_Ey_r,
                        &SolverWorkspace::pstd_Ez_r,
                        &SolverWorkspace::pstd_Ex_c,
                        &SolverWorkspace::pstd_Ey_c,
                        &SolverWorkspace::pstd_Ez_c,
                        &SolverWorkspace::pstd_dBx_c,
                        &SolverWorkspace::pstd_dBy_c,
                        &SolverWorkspace::pstd_dBz_c,
                        &SolverWorkspace::pstd_dBx_r,
                        &SolverWorkspace::pstd_dBy_r,
                        &SolverWorkspace::pstd_dBz_r})
        (ws.*buffer).resize(N);

#pragma omp parallel for collapse(3)
    for (index_t i = 0; i < Nx; ++i)
        for (index_t j = 0; j < Ny; ++j)
            for (index_t k = 0; k < Nz; ++k) {
                const size_t idx  = flat(i, j, k);
                ws.pstd_Ex_r[idx] = cd(grid(i, j, k).E.x, 0.0);
                ws.pstd_Ey_r[idx] = cd(grid(i, j, k).E.y, 0.0);
                ws.pstd_Ez_r[idx] = cd(grid(i, j, k).E.z, 0.0);
            }

    fft(ws.pstd_Ex_r, ws.pstd_Ex_c, true, 1.0);
    fft(ws.pstd_Ey_r, ws.pstd_Ey_c, true, 1.0);
    fft(ws.pstd_Ez_r, ws.pstd_Ez_c, true, 1.0);

    const double dkx = 2.0 * M_PI / (Nx * h);
    const double dky = 2.0 * M_PI / (Ny * h);
    const double dkz = 2.0 * M_PI / (Nz * h);
    const double h2  = 0.5 * h;

    const auto wavenumber = [](index_t m, index_t n, double dk) {
        return (m <= n / 2) ? dk * m : dk * (static_cast<long>(m) - static_cast<long>(n));
    };
    const auto staggered_ik = [h2](double k) {
        return cd(k * std::sin(k * h2), k * std::cos(k * h2));
    };

    // The curl grid filter enters as its Fourier symbol rather than a real-space
    // pass: the (1,2,1)/4 kernel blended at weight s is (1 - s*sin^2(kh/2)) per
    // axis and pass, and (1 - s^2*sin^4(kh/2)) with compensation -- what
    // build_curl_source does to an interior cell. Skipping it would propagate a
    // different curl than lua_params.txt reports. With the filter off the factor
    // is exactly 1.0 and changes no bit.
    const int  filter_passes = params.curl_grid_filter_in_faraday() ? params.curl_grid_filter_passes : 0;
    const bool compensated   = params.curl_grid_filter_in_faraday() && params.curl_grid_filter_compensate();
    const auto axis_response = [s = params.curl_grid_filter_strength, filter_passes, compensated, h2](double k) {
        const double sn       = std::sin(k * h2);
        const double u        = sn * sn;
        const double per_pass = compensated ? 1.0 - s * s * u * u : 1.0 - s * u;
        double       r        = 1.0;
        for (int p = 0; p < filter_passes; ++p)
            r *= per_pass;
        return r;
    };

    // Only the outer loop is parallel: the per-axis factors are hoisted out of
    // the inner ones, so the nest is not perfect enough to collapse.
#pragma omp parallel for
    for (index_t mi = 0; mi < Nx; ++mi) {
        const double kx    = wavenumber(mi, Nx, dkx);
        const cd     ikx_s = staggered_ik(kx);
        const double rx    = axis_response(kx);
        for (index_t mj = 0; mj < Ny; ++mj) {
            const double ky    = wavenumber(mj, Ny, dky);
            const cd     iky_s = staggered_ik(ky);
            const double rxy   = rx * axis_response(ky);
            for (index_t mk = 0; mk < Nz; ++mk) {
                const double kz    = wavenumber(mk, Nz, dkz);
                const cd     ikz_s = staggered_ik(kz);
                const size_t idx   = flat(mi, mj, mk);
                // The filter acts on E before the curl, so it factors out.
                const double f  = rxy * axis_response(kz);
                const cd     ex = ws.pstd_Ex_c[idx] * f, ey = ws.pstd_Ey_c[idx] * f, ez = ws.pstd_Ez_c[idx] * f;

                ws.pstd_dBx_c[idx] = -ctau_2 * (iky_s * ez - ikz_s * ey);
                ws.pstd_dBy_c[idx] = -ctau_2 * (ikz_s * ex - ikx_s * ez);
                ws.pstd_dBz_c[idx] = -ctau_2 * (ikx_s * ey - iky_s * ex);
            }
        }
    }

    fft(ws.pstd_dBx_c, ws.pstd_dBx_r, false, 1.0 / N);
    fft(ws.pstd_dBy_c, ws.pstd_dBy_r, false, 1.0 / N);
    fft(ws.pstd_dBz_c, ws.pstd_dBz_r, false, 1.0 / N);

    // A transform has no stencil: what it returns inside a body is a sum over
    // every mode of the box, so undriven components discard it. That restores
    // the inner boundary but does not make the solver masked -- the ringing of
    // the hole in E still lands on live cells, as at an open boundary.
    for_each_interior(grid, [&](Node n) {
        const size_t           idx    = flat(n.i, n.j, n.k);
        const DrivenComponents driven = driven_components(grid, params, n);
        DblVector&             B      = at(grid, n).B;
        if (driven.x)
            B.x += ws.pstd_dBx_r[idx].real();
        if (driven.y)
            B.y += ws.pstd_dBy_r[idx].real();
        if (driven.z)
            B.z += ws.pstd_dBz_r[idx].real();
    });
}

// Ue = Ui - curl(B)/(4*pi*e*n) on the faces of the Yee stencil, with the
// face-averaged density. A face is asked of its two cells, not of their
// average: the average clears any threshold as soon as one cell is real, which
// would leave a rim around every emptied region computed from half a
// placeholder density -- exactly where the region meets the flow.
//
// This curl turns structure in B into a force on the front (through Ue and
// Ohm's law). curl_grid_filter_strength makes it differentiate a copy of B
// smoothed along every axis. That also attenuates resolved scales (0.854 at 8h,
// 0.962 at 16h per pass), so it is not a clean scale separation. Filtering
// here blinds the force without touching how B is built; filtering in Faraday
// changes how B is built -- curl_grid_filter_sites keeps the two apart.
void calc_electrons_velocity(Grid& grid, const Config::Parameters& params, SolverWorkspace& ws)
{
    print_tm("calc_electrons_velocity");

    if (params.ohm_experimental_compatible_curl) {
        const auto values = compatible_grid_curl(grid, params, &Cell::B, true);
        const auto field  = flat_field(grid, values);
        for_each_interior(grid, [&](Node n) {
            const auto current = field(n);
            auto&      cell    = at(grid, n);
            set_face_electron_velocity<X>(cell, periodic_lower(grid, n, 0), current.x, params.c_4pi_e_h(), params);
            set_face_electron_velocity<Y>(cell, periodic_lower(grid, n, 1), current.y, params.c_4pi_e_h(), params);
            set_face_electron_velocity<Z>(cell, periodic_lower(grid, n, 2), current.z, params.c_4pi_e_h(), params);
        });
        add_paired_deposited_velocity(grid, params, ws);
        return;
    }

    const GridField<&Cell::B> B{grid};
    if (params.curl_grid_filter_in_ohm()) {
        build_curl_source(grid, &Cell::B, params, HeldFaces::keep_smoothed, ws.curl_src_B);
        electron_velocity_sweep(grid, params, plain(flat_field(grid, ws.curl_src_B)));
    } else if (params.isotropic_curl_enabled) {
        electron_velocity_sweep(grid, params, smoothed(B, params));
    } else {
        electron_velocity_sweep(grid, params, plain(B));
    }
    add_paired_deposited_velocity(grid, params, ws);
}

// E = -(Ue x B)/c - grad(Pe)/(e*ne) + eta*(c/4pi)*curl(B) on the faces, zero on
// a face whose field is held. Zero E freezes B through Faraday's law: inside a
// body that holds its dipole; outside one it is the choice
// freeze_empty_cell_field makes (config/config.h). Under ohm_law = AdjointA2 or
// Pair the first term is replaced by the paired motional term
// (core/ohm_edge_adjoint.h); the other two, and the heat they hand the
// electrons, are the ones written here.
void calc_electric_field(Grid& grid, Config::Parameters& params, SolverWorkspace& ws, double dissipation_dt)
{
    print_tm("calc_electric_field");

    // Anything but the plain production operator is validated, so an illegal
    // experimental knob is refused even under Standard.
    if (params.ohm_law != OhmLaw::Standard || params.ohm_experimental_interpolation_order != 2
        || params.ohm_experimental_density_split || params.ohm_experimental_spectral_correction
        || params.ohm_spectral_periodic_axes != 0 || params.ohm_experimental_compatible_curl
        || params.ohm_pair_axial_isotropy)
        validate_ohm_edge_adjoint_parameters(params);

    const OhmTerms terms{Constants::c_4pi(),
                         Constants::e(),
                         Constants::k_B(),
                         1.0 / Constants::c(),
                         1.0 / grid.step(),
                         params.cold_electrons_enabled,
                         params.ohm_face_B_isotropic_enabled,
                         params.ohm_edge_adjoint()};

    const index_t nx  = grid.size_x();
    const index_t ny  = grid.size_y();
    const index_t nz  = grid.size_z();
    const auto    idx = [ny, nz](index_t x, index_t y, index_t z) -> size_t {
        return ((size_t)x * ny + y) * nz + z;
    };

    // Face powers are kept, not only summed, so the electrons receive exactly
    // what the ledger records. Only the thermal closure can spend them.
    const size_t cell_count       = (size_t)nx * ny * nz;
    const bool   reciprocal_ohmic = params.ohmic_bulk_reaction();
    if (reciprocal_ohmic)
        ws.ion_push_E.assign(cell_count, DblVector(0.0, 0.0, 0.0));
    else
        ws.ion_push_E.clear();
    const bool deposit = params.electron_energy_evolves();
    if (deposit) {
        ws.face_dissipation.assign(cell_count, DblVector(0.0, 0.0, 0.0));
        if (ws.joule_energy.size() != cell_count)
            ws.joule_energy.assign(cell_count, 0.0);
    }
    std::vector<DblVector>& face_diss = ws.face_dissipation;

    // The resistive term takes the same curl(B) as calc_electrons_velocity, or
    // eta would damp a different discrete mode than the one propagated. The
    // filtered copy is rebuilt: B has moved since the electron velocity.
    const bool filt         = params.curl_grid_filter_in_ohm();
    const bool iso          = params.isotropic_curl_enabled;
    const auto compatible_B = params.ohm_experimental_compatible_curl
                                  ? compatible_grid_curl(grid, params, &Cell::B, true)
                                  : std::vector<DblVector>{};
    if (filt)
        build_curl_source(grid, &Cell::B, params, HeldFaces::keep_smoothed, ws.curl_src_B);
    const GridField<&Cell::B> B{grid};
    const auto                B_copy     = plain(flat_field(grid, ws.curl_src_B));
    const auto                B_plain    = plain(B);
    const auto                B_smoothed = smoothed(B, params);
    const auto                ohm_curl   = [&](Node n) {
        if (params.ohm_experimental_compatible_curl)
            return compatible_B[idx(n.i, n.j, n.k)];
        return filt   ? curl<Stagger::EdgesToFaces>(B_copy, n)
               : !iso ? curl<Stagger::EdgesToFaces>(B_plain, n)
                      : ohm_smoothed_curl(B_smoothed, n);
    };

    // A paired law forms its current W from this same curl, so a smoothed or
    // filtered curl enters its motional term as it enters Standard's through
    // Ue. It writes that term into E; the loop below adds the rest to it.
    if (terms.paired) {
        std::vector<DblVector>& curls = ws.ohm_face_current;
        curls.assign(cell_count, DblVector(0.0, 0.0, 0.0));
        for_each_interior(grid, [&](Node n) { curls[idx(n.i, n.j, n.k)] = ohm_curl(n); });
        calc_electric_field_edge_adjoint(grid, params, ws);
    }

    // Sum of eta*|j|^2 over faces, erg/(s*cm^3); each cell owns one face per axis.
    double dissipation = 0.0;

#pragma omp parallel for collapse(3) reduction(+ : dissipation)
    for (index_t kx = 1; kx < nx - 1; ++kx)
        for (index_t ky = 1; ky < ny - 1; ++ky)
            for (index_t kz = 1; kz < nz - 1; ++kz) {
                const Node       n{kx, ky, kz};
                const DblVector  curl_B = ohm_curl(n);
                DblVector* const slot   = deposit ? &face_diss[idx(kx, ky, kz)] : nullptr;
                DblVector* const push   = reciprocal_ohmic ? &ws.ion_push_E[idx(kx, ky, kz)] : nullptr;
                set_face_electric_field<X>(grid, n, curl_B.x * terms.inv_h, terms, params, dissipation, slot, push);
                set_face_electric_field<Y>(grid, n, curl_B.y * terms.inv_h, terms, params, dissipation, slot, push);
                set_face_electric_field<Z>(grid, n, curl_B.z * terms.inv_h, terms, params, dissipation, slot, push);
            }

    // The same dissipation handed to the electrons over the same interval: each
    // cell gathers half of each of its six faces (a gather, so no two threads
    // write one cell). The near face of each axis borders a cell nobody updates,
    // so its interior owner takes all of it; the far cell reads the zero left by
    // assign(). Summed over cells this is the sum over faces to the last bit.
    // Cells the energy equation skips (floored, or next to a floored face) drop
    // their share deliberately, against the Te runaway of
    // update_Spitzer_coefficients.
    if (deposit) {
        std::vector<double>& heat = ws.joule_energy;
#pragma omp parallel for collapse(3)
        for (index_t x = 1; x < nx - 1; ++x)
            for (index_t y = 1; y < ny - 1; ++y)
                for (index_t z = 1; z < nz - 1; ++z) {
                    const DblVector& own = face_diss[idx(x, y, z)];
                    const double     wx  = (x == 1) ? 1.0 : 0.5;
                    const double     wy  = (y == 1) ? 1.0 : 0.5;
                    const double     wz  = (z == 1) ? 1.0 : 0.5;
                    heat[idx(x, y, z)] += dissipation_dt
                                          * (wx * own.x + wy * own.y + wz * own.z + 0.5 * face_diss[idx(x + 1, y, z)].x
                                             + 0.5 * face_diss[idx(x, y + 1, z)].y + 0.5 * face_diss[idx(x, y, z + 1)].z);
                }
    }

    // With cold electrons this counter is the only place the energy is kept.
    // The caller's intervals must add up to the elapsed time.
    const double cell_volume = grid.step() * grid.step() * grid.step();
    params.resistive_dissipation += dissipation * cell_volume * dissipation_dt;
}

namespace {

// Whichever curl the case chose. The choice belongs here rather than at the
// driver, so a caller cannot advance the field with one curl and measure it
// with another.
void apply_faraday(
    Grid& grid, const Config::Parameters& params, SolverWorkspace& ws, double dt_fraction, const NativeFieldStage& stage)
{
    std::vector<DblVector> before;
    if (stage.enabled) {
        before.resize(grid.raw_size());
        for (index_t i = 0; i < grid.raw_size(); ++i)
            before[i] = grid.raw_get_unchecked(i).B;
    }
    const bool pstd = params.magnetic_field_alg == MagneticFieldAlg::PSTD;
    if (pstd)
        calc_magnetic_field_pstd_half_time(grid, params, ws, dt_fraction);
    else
        calc_magnetic_field_half_time(grid, params, ws, dt_fraction);
    if (!stage.enabled)
        return;

    NativeFieldStage after = stage;
    after.dt               = 0.5 * params.tau * dt_fraction;
    after.time             = stage.time + after.dt;
    native_field_stage_record(
        grid, params, after, "euler", &before, params.curl_grid_filter_in_faraday() && !pstd ? &ws.curl_src_E : nullptr);
}

// Ue, then E from Ohm's law, each followed by its boundary sweep and its trace.
void evaluate_ohm(Grid&                                  grid,
                  Config::Parameters&                    params,
                  SolverWorkspace&                       ws,
                  double                                 dissipation_dt,
                  const std::function<void(FieldStage)>& sync,
                  const NativeFieldStage&                trace)
{
    calc_electrons_velocity(grid, params, ws);
    sync(FieldStage::ElectronVelocity);
    native_field_stage_record(grid, params, trace, "ue");
    calc_electric_field(grid, params, ws, dissipation_dt);
}

// Shu-Osher SSPRK(3,3) with ion moments, Te and eta held by the caller:
//   B1 = B0 + dt L(B0),  B2 = B0 + 1/4 [B1 + dt L(B1) - B0],
//   B  = B0 + 2/3 [B2 + dt L(B2) - B0].
// Every RHS is fresh: a standing E may belong to the previous piece or to the
// particle push, and must not enter the method.
void ssprk3_piece(Grid&                                  grid,
                  Config::Parameters&                    params,
                  SolverWorkspace&                       ws,
                  double                                 dt_fraction,
                  double                                 dissipation_dt,
                  const std::function<void(FieldStage)>& sync,
                  const NativeFieldStage&                piece,
                  const std::vector<DblVector>&          start)
{
    const double  heat_weights[]  = {1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0};
    const double  rhs_abscissae[] = {0.0, 1.0, 0.5};
    const double  blends[]        = {1.0, 0.25, 2.0 / 3.0};
    const double  accepted_at[]   = {1.0, 0.5, 1.0};
    const index_t cells           = (index_t)grid.raw_size();

    for (int stage = 0; stage < 3; ++stage) {
        NativeFieldStage trace = piece;
        trace.stage            = stage;
        trace.time = trace.rhs_time = piece.time + rhs_abscissae[stage] * piece.dt;
        trace.blend                 = blends[stage];

        evaluate_ohm(grid, params, ws, dissipation_dt * heat_weights[stage], sync, trace);
        sync(FieldStage::ElectricField);
        native_field_stage_record(grid, params, trace, "ohm");
        apply_faraday(grid, params, ws, dt_fraction, trace);

        if (stage > 0) {
            const double blend = blends[stage];
#pragma omp parallel for
            for (index_t i = 0; i < cells; ++i) {
                DblVector& B = grid.raw_get_unchecked(i).B;
                // An unchanged (including held) component stays exactly
                // unchanged; summing two weighted copies need not do so.
                B = start[i] + blend * (B - start[i]);
            }
        }
        sync(FieldStage::MagneticField);
        trace.time = piece.time + accepted_at[stage] * piece.dt;
        native_field_stage_record(grid, params, trace, "accepted", &start);
    }
}

// Predictor to the middle with the E standing on the grid, fresh Ohm's law
// there, then the whole piece again from the saved B0 with that middle E.
void midpoint_piece(Grid&                                  grid,
                    Config::Parameters&                    params,
                    SolverWorkspace&                       ws,
                    double                                 dt_fraction,
                    double                                 dissipation_dt,
                    const std::function<void(FieldStage)>& sync,
                    const NativeFieldStage&                piece,
                    const std::vector<DblVector>&          start)
{
    const double half_step = 0.5 * params.tau * dt_fraction;

    // The predicted B is discarded, but the E raised from it reads the
    // outermost planes, so it needs its boundary sweep all the same. The
    // standing E may predate the latest deposit: no RHS time is invented for it.
    NativeFieldStage trace = piece;
    trace.stage            = 0;
    trace.rhs_time         = std::numeric_limits<double>::quiet_NaN();
    apply_faraday(grid, params, ws, 0.5 * dt_fraction, trace);
    sync(FieldStage::MagneticField);

    // The middle field drives the piece, so it alone is handed the interval
    // over which the resistive term takes its energy.
    trace.stage = 1;
    trace.time = trace.rhs_time = piece.time + 0.5 * piece.dt;
    evaluate_ohm(grid, params, ws, dissipation_dt, sync, trace);
    double spatial_before_boundary = 0.0;
    if (params.save_energy_budget)
        spatial_before_boundary = measure_field_ohm_work(grid, half_step, ws).spatial_current;
    sync(FieldStage::ElectricField);
    native_field_stage_record(grid, params, trace, "ohm");

    // The midpoint B, E and Ue together, before B0 is restored. No extra Ohm
    // evaluation: refreshing a field for a diagnostic would change the run.
    FieldOhmWork ohm_work;
    if (params.save_energy_budget) {
        ohm_work                                 = measure_field_ohm_work(grid, half_step, ws);
        ohm_work.spatial_current_before_boundary = spatial_before_boundary;
    }

    // Held cells were never moved by the predictor, so restoring B0 rewrites
    // what is already there.
    const index_t cells = (index_t)grid.raw_size();
#pragma omp parallel for
    for (index_t i = 0; i < cells; ++i)
        grid.raw_get_unchecked(i).B = start[i];

    trace.time = piece.time; // the corrector restarts from B0; its RHS is at the midpoint
    apply_faraday(grid, params, ws, dt_fraction, trace);
    FieldEnergyPiece energy;
    if (params.save_energy_budget)
        energy = energy_field_before_boundary(grid, params, start, half_step, ohm_work);
    sync(FieldStage::MagneticField);
    if (params.save_energy_budget)
        energy_field_after_boundary(grid, params, energy);
    trace.time = piece.time + piece.dt;
    native_field_stage_record(grid, params, trace, "accepted", &start);
}

} // namespace

void advance_magnetic_field_piece(Grid&                                  grid,
                                  Config::Parameters&                    params,
                                  SolverWorkspace&                       ws,
                                  double                                 dt_fraction,
                                  double                                 dissipation_dt,
                                  const std::function<void(FieldStage)>& sync)
{
    print_tm("advance_magnetic_field_piece");
    const NativeFieldStage piece  = native_field_stage_piece(params, dt_fraction);
    const bool             ssprk3 = params.field_time_integrator == FieldTimeIntegrator::SSPRK3;

    // SSPRK3 evaluates Ampere at once, so B needs current ghosts: a corrector
    // outside the piece (hyper-resistivity) may have moved it since its sweep.
    if (ssprk3)
        sync(FieldStage::MagneticField);

    const index_t           cells = (index_t)grid.raw_size();
    std::vector<DblVector>& start = ws.b_at_piece_start;
    start.resize(cells);
#pragma omp parallel for
    for (index_t i = 0; i < cells; ++i)
        start[i] = grid.raw_get_unchecked(i).B;
    native_field_stage_record(grid, params, piece, "piece_start");

    if (ssprk3)
        ssprk3_piece(grid, params, ws, dt_fraction, dissipation_dt, sync, piece, start);
    else
        midpoint_piece(grid, params, ws, dt_fraction, dissipation_dt, sync, piece, start);
}

} // namespace PIC
