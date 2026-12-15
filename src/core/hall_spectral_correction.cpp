#include "core/hall_spectral_correction.h"

#include "pocketfft_hdronly.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

namespace PIC {
namespace {

std::size_t checked_product(std::size_t a, std::size_t b)
{
    if (b && a > std::numeric_limits<std::size_t>::max() / b)
        throw std::invalid_argument("Hall spectral correction geometry overflows size_t");
    return a * b;
}

} // namespace

DblVector hall_spectral_correction_symbol(const DblVector& kh)
{
    for (int axis = 0; axis < 3; ++axis)
        if (!std::isfinite(kh[axis]))
            throw std::invalid_argument("Hall spectral correction requires finite dimensionless wavenumbers");
    const DblVector x{std::abs(kh.x), std::abs(kh.y), std::abs(kh.z)};
    const double    radius = std::hypot(x.x, x.y, x.z);
    if (radius == 0.0 || radius >= 2.5)
        return {1.0, 1.0, 1.0};
    DblVector ratio{1.0, 1.0, 1.0}, yee{0.0, 0.0, 0.0}, transfer{};
    for (int axis = 0; axis < 3; ++axis) {
        // The limiting ratio is correctly rounded at these tiny arguments;
        // evaluating x/(2*sin(x/2)) directly can underflow for subnormals.
        yee[axis] = x[axis] < 1.0e-8 ? x[axis] : 2.0 * std::sin(0.5 * x[axis]);
        if (x[axis] >= 1.0e-8)
            ratio[axis] = x[axis] / yee[axis];
        const double c = std::cos(0.5 * x[axis]);
        transfer[axis] = 1.5 * c - 0.5 * c * c * c;
    }
    // Above |kh| = 2 the correction is blended to the identity with the
    // quintic smoothstep, reaching it at 2.5.
    const double common = radius / std::hypot(yee.x, yee.y, yee.z);
    double       blend  = 1.0;
    if (radius > 2.0) {
        const double u = (radius - 2.0) / 0.5;
        blend          = 1.0 - u * u * u * (10.0 + u * (-15.0 + 6.0 * u));
    }
    DblVector result{};
    for (int axis = 0; axis < 3; ++axis) {
        const int    b = (axis + 1) % 3, c = (axis + 2) % 3;
        const double target = std::sqrt(common * ratio[b] * ratio[c] / ratio[axis]) / transfer[axis];
        result[axis]        = 1.0 + blend * (target - 1.0);
    }
    return result;
}

void apply_hall_spectral_correction(const std::vector<DblVector>&     input,
                                    std::vector<DblVector>&           output,
                                    const std::array<std::size_t, 3>& full_shape,
                                    int                               periodic_axes)
{
    if (periodic_axes < 0 || periodic_axes > 7)
        throw std::invalid_argument("Hall spectral periodic axes must be a bit mask in [0,7]");
    std::array<std::size_t, 3> tile{}, fft_shape{};
    std::size_t                full_count = 1, fft_count = 1;
    for (int axis = 0; axis < 3; ++axis) {
        if (full_shape[axis] < 3)
            throw std::invalid_argument("Hall spectral correction requires an interior in every grid axis");
        full_count = checked_product(full_count, full_shape[axis]);
        tile[axis] = full_shape[axis] - 2;
        // A non-periodic axis is embedded in twice its length with zeros, so
        // the FFT does not wrap its two ends onto each other.
        fft_shape[axis] = checked_product(tile[axis], (periodic_axes & (1 << axis)) ? 1 : 2);
        fft_count       = checked_product(fft_count, fft_shape[axis]);
    }
    if (input.size() != full_count)
        throw std::invalid_argument("Hall spectral correction vector size does not match its full grid shape");
    using Complex = std::complex<double>;
    if (fft_count > static_cast<std::size_t>(std::numeric_limits<std::ptrdiff_t>::max()) / sizeof(Complex))
        throw std::invalid_argument("Hall spectral correction FFT byte strides overflow ptrdiff_t");
    const auto native_index = [&](std::size_t i, std::size_t j, std::size_t k) {
        return ((i + 1) * full_shape[1] + j + 1) * full_shape[2] + k + 1;
    };
    const auto fft_index = [&](std::size_t i, std::size_t j, std::size_t k) {
        return (i * fft_shape[1] + j) * fft_shape[2] + k;
    };
    for (std::size_t i = 0; i < tile[0]; ++i)
        for (std::size_t j = 0; j < tile[1]; ++j)
            for (std::size_t k = 0; k < tile[2]; ++k)
                if (!is_finite(input[native_index(i, j, k)]))
                    throw std::runtime_error("Hall spectral correction requires finite interior field values");

    // Commit only after every component succeeds; also permits input==output.
    std::vector<DblVector>    result(full_count, DblVector{0.0, 0.0, 0.0});
    std::vector<Complex>      data(fft_count);
    const pocketfft::shape_t  shape{fft_shape[0], fft_shape[1], fft_shape[2]}, axes{0, 1, 2};
    const pocketfft::stride_t strides{static_cast<std::ptrdiff_t>(fft_shape[1] * fft_shape[2] * sizeof(Complex)),
                                      static_cast<std::ptrdiff_t>(fft_shape[2] * sizeof(Complex)),
                                      static_cast<std::ptrdiff_t>(sizeof(Complex))};
    std::array<std::vector<double>, 3> frequencies;
    const double                       two_pi = 2.0 * std::acos(-1.0);
    for (int axis = 0; axis < 3; ++axis) {
        frequencies[axis].resize(fft_shape[axis]);
        for (std::size_t n = 0; n < fft_shape[axis]; ++n)
            frequencies[axis][n] =
                two_pi * static_cast<double>(std::min(n, fft_shape[axis] - n)) / static_cast<double>(fft_shape[axis]);
    }
    for (int component = 0; component < 3; ++component) {
        std::fill(data.begin(), data.end(), Complex{0.0, 0.0});
        for (std::size_t i = 0; i < tile[0]; ++i)
            for (std::size_t j = 0; j < tile[1]; ++j)
                for (std::size_t k = 0; k < tile[2]; ++k)
                    data[fft_index(i, j, k)] = input[native_index(i, j, k)][component];
        pocketfft::c2c(shape, strides, strides, axes, true, data.data(), data.data(), 1.0);
        for (std::size_t i = 0; i < fft_shape[0]; ++i)
            for (std::size_t j = 0; j < fft_shape[1]; ++j)
                for (std::size_t k = 0; k < fft_shape[2]; ++k) {
                    const auto q =
                        hall_spectral_correction_symbol({frequencies[0][i], frequencies[1][j], frequencies[2][k]});
                    data[fft_index(i, j, k)] *= q[component];
                }
        pocketfft::c2c(shape, strides, strides, axes, false, data.data(), data.data(), 1.0 / static_cast<double>(fft_count));
        for (std::size_t i = 0; i < tile[0]; ++i)
            for (std::size_t j = 0; j < tile[1]; ++j)
                for (std::size_t k = 0; k < tile[2]; ++k) {
                    const auto value = data[fft_index(i, j, k)];
                    if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
                        throw std::runtime_error("Hall spectral correction FFT overflowed");
                    // The exact inverse is real because q is even. Discard
                    // only the imaginary roundoff of the complex FFT.
                    result[native_index(i, j, k)][component] = value.real();
                }
    }
    output.swap(result);
}

} // namespace PIC
