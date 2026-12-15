#pragma once

#include "grid/vector_3d.h"

#include <array>
#include <cstddef>
#include <vector>

namespace PIC {

// Conservative analytic bound, including the smooth high-k continuation:
// ||Q||^2 <= 12. For |kh|<2.5, a_i,a <= (5/4)/sin(5/4)<4/3 and
// T4(k_i h) >= T4(2.5)>9/20, hence q_i^2 < 25600/2187 < 12.
inline constexpr double hall_spectral_correction_norm_squared_bound = 12.0;

// Real even component multipliers. kh is dimensionless. The exact Hall
// compensation is used at |kh|<=2; quintic blending gives identity at >=2.5.
// Nonfinite arguments throw. The zero mode and all Nyquist-containing modes
// are identity. There are no native-component phase shifts in this operator.
DblVector hall_spectral_correction_symbol(const DblVector& kh);

// Apply Q to the independent interior tile of a full native-grid vector field.
// Layout is flat [x][y][z], counts include the one-cell outer shell. The tile
// has counts full_shape-2. Bits x=1,y=2,z=4 select periodic FFT axes; remaining
// axes use double-length zero embedding followed by restriction. Thus either
// construction is self-adjoint in the ordinary constant-volume inner product.
// Input ghosts are ignored, output ghosts are zero, masks belong to the caller.
// Input/output may alias. Any failure leaves output unchanged.
void apply_hall_spectral_correction(const std::vector<DblVector>&     input,
                                    std::vector<DblVector>&           output,
                                    const std::array<std::size_t, 3>& full_shape,
                                    int                               periodic_axes);

} // namespace PIC
