#pragma once

#include "grid/vector_3d.h"

#include <array>
#include <cstddef>
#include <vector>

namespace PIC {

// Phase-aligned dimensionless tenth-order staggered derivative:
// 2*s*(1+s^2/6+3*s^4/40+5*s^6/112+35*s^8/1152), s=sin(kh/2).
// The native backward-difference symbol is i*derivative10(kh)*exp(-i*kh/2).
// Nonfinite arguments throw.
double compatible_hall_derivative10(double kh);

// All three axes are PERIODIC on the independent full_shape-2 tile. Native
// component origins are retained. Input ghosts are ignored, output ghosts zero.
// false: C=P_Y C10; true: C*=C10* P_Y. Both curls are dimensionless (no 1/h).
// P_Y is the orthogonal projector for the ordinary native backward divergence
// d_i=1-exp(-i*k_i), using P=I-conj(d)*d^T/sum|d_i|^2 and identity at DC.
// If actual periodic native divergence is exactly zero, projection returns
// immediately; this preserves the local extruded Bz/radial subproblem exactly.
// No finite-boundary or masked-domain projector is implemented by this helper.
// Integration must reject those geometries. Input/output may alias; any failure
// leaves output unchanged. The FFT is used only for the orthogonal projection.
void apply_compatible_hall_curl(const std::vector<DblVector>&     input,
                                std::vector<DblVector>&           output,
                                const std::array<std::size_t, 3>& full_shape,
                                bool                              adjoint);

} // namespace PIC
