#include "compatible_hall_curl.h"

#include "pocketfft_hdronly.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

namespace PIC {
namespace {

using Shape   = std::array<std::size_t, 3>;
using Complex = std::complex<double>;

std::size_t checked_product(std::size_t a, std::size_t b)
{
    if (b && a > std::numeric_limits<std::size_t>::max() / b)
        throw std::invalid_argument("Compatible Hall curl geometry overflows size_t");
    return a * b;
}

std::size_t flat(const Shape& shape, const Shape& node)
{
    return (node[0] * shape[1] + node[1]) * shape[2] + node[2];
}

// The node offset along one axis, wrapped periodically on the tile.
Shape shifted(Shape node, int axis, int offset, const Shape& shape)
{
    const auto count      = static_cast<std::ptrdiff_t>(shape[axis]);
    auto       coordinate = (static_cast<std::ptrdiff_t>(node[axis]) + offset) % count;
    if (coordinate < 0)
        coordinate += count;
    node[axis] = static_cast<std::size_t>(coordinate);
    return node;
}

// For a target on the native backward lattice these pair source offsets are
// (j,-j-1). Their coefficient is the fixed degree-nine Lagrange derivative
// weight at +/- (j+1/2), w_j/(j+1/2). The adjoint curl reverses/transposes
// every coupling, giving source offsets (j+1,-j), with unchanged coefficients.
constexpr double derivative_weights[5] = {
    19845.0 / 16384.0, -735.0 / 8192.0, 567.0 / 40960.0, -405.0 / 229376.0, 35.0 / 294912.0};

double derivative(
    const std::vector<DblVector>& field, const Shape& shape, const Shape& node, int direction, int component, bool adjoint)
{
    double result = 0.0;
    for (int j = 0; j < 5; ++j) {
        const int positive = adjoint ? j + 1 : j;
        const int negative = adjoint ? -j : -j - 1;
        result += derivative_weights[j]
                  * (field[flat(shape, shifted(node, direction, positive, shape))][component]
                     - field[flat(shape, shifted(node, direction, negative, shape))][component]);
    }
    return result;
}

// Component axis of the curl is d_b F_c - d_c F_b, with (axis, b, c) cyclic.
std::vector<DblVector> curl10(const std::vector<DblVector>& field, const Shape& shape, bool adjoint)
{
    std::vector<DblVector> result(field.size());
    for (std::size_t i = 0; i < shape[0]; ++i)
        for (std::size_t j = 0; j < shape[1]; ++j)
            for (std::size_t k = 0; k < shape[2]; ++k) {
                const Shape node{i, j, k};
                auto&       value = result[flat(shape, node)];
                for (int axis = 0; axis < 3; ++axis) {
                    const int b = (axis + 1) % 3, c = (axis + 2) % 3;
                    value[axis] =
                        derivative(field, shape, node, b, c, adjoint) - derivative(field, shape, node, c, b, adjoint);
                }
                if (!is_finite(value))
                    throw std::runtime_error("Compatible Hall tenth-order curl overflowed");
            }
    return result;
}

// An exact test rather than a tolerance: a field that is already solenoidal
// must come back from the projection unchanged to the bit.
bool has_exactly_zero_yee_divergence(const std::vector<DblVector>& field, const Shape& shape)
{
    for (std::size_t i = 0; i < shape[0]; ++i)
        for (std::size_t j = 0; j < shape[1]; ++j)
            for (std::size_t k = 0; k < shape[2]; ++k) {
                const Shape node{i, j, k};
                const auto& value      = field[flat(shape, node)];
                double      divergence = 0.0;
                for (int axis = 0; axis < 3; ++axis)
                    divergence += value[axis] - field[flat(shape, shifted(node, axis, -1, shape))][axis];
                if (divergence != 0.0)
                    return false;
            }
    return true;
}

// Symbol of the backward difference 1 - exp(-i k) of one mode:
// real part 2 sin^2(k/2), imaginary part sin k.
Complex native_backward_symbol(std::size_t mode, std::size_t count)
{
    if (mode == 0)
        return {0.0, 0.0};
    if (count % 2 == 0 && mode == count / 2)
        return {2.0, 0.0};
    // Build conjugate mode pairs with identical real parts, and make unpaired
    // Nyquist modes exactly real. This preserves the real native lattice.
    const double angle =
        2.0 * std::acos(-1.0) * static_cast<double>(std::min(mode, count - mode)) / static_cast<double>(count);
    const double half_sine = std::sin(0.5 * angle);
    return {2.0 * half_sine * half_sine, (mode <= count / 2 ? 1.0 : -1.0) * std::sin(angle)};
}

// Removes the part of the field with nonzero backward divergence, mode by mode.
void project_yee_solenoidal(std::vector<DblVector>& field, const Shape& tile)
{
    if (has_exactly_zero_yee_divergence(field, tile))
        return;
    const pocketfft::shape_t            shape{tile[0], tile[1], tile[2]}, axes{0, 1, 2};
    const pocketfft::stride_t           strides{static_cast<std::ptrdiff_t>(tile[1] * tile[2] * sizeof(Complex)),
                                                static_cast<std::ptrdiff_t>(tile[2] * sizeof(Complex)),
                                                static_cast<std::ptrdiff_t>(sizeof(Complex))};
    std::array<std::vector<Complex>, 3> spectra, symbols;
    for (int axis = 0; axis < 3; ++axis) {
        spectra[axis].resize(field.size());
        for (std::size_t n = 0; n < field.size(); ++n)
            spectra[axis][n] = field[n][axis];
        pocketfft::c2c(shape, strides, strides, axes, true, spectra[axis].data(), spectra[axis].data(), 1.0);
        symbols[axis].resize(tile[axis]);
        for (std::size_t n = 0; n < tile[axis]; ++n)
            symbols[axis][n] = native_backward_symbol(n, tile[axis]);
    }
    for (std::size_t i = 0; i < tile[0]; ++i)
        for (std::size_t j = 0; j < tile[1]; ++j)
            for (std::size_t k = 0; k < tile[2]; ++k) {
                const std::size_t            n = flat(tile, Shape{i, j, k});
                const std::array<Complex, 3> d{symbols[0][i], symbols[1][j], symbols[2][k]};
                const double                 norm = std::norm(d[0]) + std::norm(d[1]) + std::norm(d[2]);
                if (norm == 0.0)
                    continue; // P(0)=identity.
                const Complex divergence = d[0] * spectra[0][n] + d[1] * spectra[1][n] + d[2] * spectra[2][n];
                for (int axis = 0; axis < 3; ++axis)
                    spectra[axis][n] -= std::conj(d[axis]) * divergence / norm;
            }
    for (int axis = 0; axis < 3; ++axis) {
        pocketfft::c2c(shape,
                       strides,
                       strides,
                       axes,
                       false,
                       spectra[axis].data(),
                       spectra[axis].data(),
                       1.0 / static_cast<double>(field.size()));
        for (std::size_t n = 0; n < field.size(); ++n) {
            const auto value = spectra[axis][n];
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
                throw std::runtime_error("Compatible Hall divergence projection FFT overflowed");
            // The exact inverse is real; only complex-FFT roundoff is removed.
            field[n][axis] = value.real();
        }
    }
}

} // namespace

// The series is 2 arcsin(s) = kh cut after its fifth term, so the symbol
// matches the exact derivative to tenth order in kh.
double compatible_hall_derivative10(double kh)
{
    if (!std::isfinite(kh))
        throw std::invalid_argument("Compatible Hall derivative requires a finite dimensionless wavenumber");
    const double s = std::sin(0.5 * kh), s2 = s * s;
    return 2.0 * s * (1.0 + s2 * (1.0 / 6.0 + s2 * (3.0 / 40.0 + s2 * (5.0 / 112.0 + s2 * (35.0 / 1152.0)))));
}

void apply_compatible_hall_curl(const std::vector<DblVector>&     input,
                                std::vector<DblVector>&           output,
                                const std::array<std::size_t, 3>& full_shape,
                                bool                              adjoint)
{
    Shape       tile{};
    std::size_t full_count = 1, tile_count = 1;
    for (int axis = 0; axis < 3; ++axis) {
        if (full_shape[axis] < 3)
            throw std::invalid_argument("Compatible Hall curl requires a periodic interior in every axis");
        full_count = checked_product(full_count, full_shape[axis]);
        tile[axis] = full_shape[axis] - 2;
        tile_count = checked_product(tile_count, tile[axis]);
    }
    if (input.size() != full_count)
        throw std::invalid_argument("Compatible Hall curl vector size does not match its full grid shape");
    if (tile_count > static_cast<std::size_t>(std::numeric_limits<std::ptrdiff_t>::max()) / sizeof(Complex))
        throw std::invalid_argument("Compatible Hall curl FFT geometry overflows ptrdiff_t");
    // The tile is the interior: the full grid without its one-node ghost layer.
    const auto native_index = [&](std::size_t i, std::size_t j, std::size_t k) {
        return ((i + 1) * full_shape[1] + j + 1) * full_shape[2] + k + 1;
    };
    std::vector<DblVector> field(tile_count);
    for (std::size_t i = 0; i < tile[0]; ++i)
        for (std::size_t j = 0; j < tile[1]; ++j)
            for (std::size_t k = 0; k < tile[2]; ++k) {
                const auto value = input[native_index(i, j, k)];
                if (!is_finite(value))
                    throw std::runtime_error("Compatible Hall curl requires finite interior field values");
                field[flat(tile, Shape{i, j, k})] = value;
            }
    // C = P C10 projects the curl's output; its adjoint C* = C10* P projects
    // the input instead.
    if (adjoint)
        project_yee_solenoidal(field, tile);
    auto transformed = curl10(field, tile, adjoint);
    if (!adjoint)
        project_yee_solenoidal(transformed, tile);
    std::vector<DblVector> result(full_count, DblVector{0.0, 0.0, 0.0});
    for (std::size_t i = 0; i < tile[0]; ++i)
        for (std::size_t j = 0; j < tile[1]; ++j)
            for (std::size_t k = 0; k < tile[2]; ++k)
                result[native_index(i, j, k)] = transformed[flat(tile, Shape{i, j, k})];
    output.swap(result);
}

} // namespace PIC
