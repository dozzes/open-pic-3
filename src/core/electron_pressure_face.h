#pragma once

#include "config/config.h"
#include "grid/grid.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace PIC {

inline double pressure_logarithmic_mean(double a, double b)
{
    if (a == b) return a;
    if (!(a > 0 && b > 0)) return 0;
    const double mean = 0.5 * a + 0.5 * b;
    const double t = (0.5 * b - 0.5 * a) / mean;
    const double t2 = t * t;
    // L(a,b)=mean*t/atanh(t). Ряд устраняет потерю точности при a≈b;
    // обычная формула здесь вычитала бы почти одинаковые логарифмы.
    if (std::abs(t) < 1e-3)
        return mean * (1 - t2 / 3 - 4 * t2 * t2 / 45 - 44 * t2 * t2 * t2 / 945);
    return (b - a) / (std::log(b) - std::log(a));
}

inline bool thermodynamic_pressure_enabled(const Config::Parameters& p)
{
    // Проверенная ветвь Pair2: обычный Yee и перенос тепла без удержания
    // эталонной температуры. Другие экспериментальные роторы и замыкания
    // требуют собственного согласования градиента и работы давления.
    return !p.cold_electrons_enabled && !p.kappa_mode() && p.ohm_law == OhmLaw::Pair
        && p.rarefied_thermal_profile == RarefiedThermalProfile::NoReferenceHold
        && p.ohm_experimental_interpolation_order == 2
        && p.magnetic_field_alg == MagneticFieldAlg::FDTD
        && !p.isotropic_curl_enabled && !p.curl_grid_filter_active()
        && !p.ohm_experimental_compatible_curl && !p.ohm_experimental_density_split
        && !p.ohm_experimental_spectral_correction;
}

inline double electron_pressure_face_density(const Cell& a, const Cell& b,
                                             const Config::Parameters& p)
{
    if (!thermodynamic_pressure_enabled(p) || !(a.NP > 0 && b.NP > 0))
        return 0.5 * a.NP + 0.5 * b.NP;
    if (a.NP == b.NP) return a.NP;
    if (a.Te == 0 && b.Te == 0) return 0.5 * a.NP + 0.5 * b.NP;
    if (a.Te == 0) return b.NP;
    if (b.Te == 0) return a.NP;

    // n*=L(n_L T_L,n_R T_R)/L(T_L,T_R), а не плотность массового потока.
    // Тождество Δ(nT)/n*=ΔT+L(T_L,T_R)Δln(n) даёт точный градиент
    // при постоянной T и при T∝n^(2/3). Его обычный Yee-ротор равен нулю:
    // баротропное давление не создаёт ложную магнитную батарею.
    // При непараллельных ∇n и ∇T физический источник Бирмана сохраняется.
    // Масштабирование T избегает переполнения произведений n*T.
    const double scale = std::max(a.Te, b.Te);
    const double ta = a.Te / scale, tb = b.Te / scale;
    const double result = pressure_logarithmic_mean(a.NP * ta, b.NP * tb)
                        / pressure_logarithmic_mean(ta, tb);
    if (!(result > 0) || !std::isfinite(result))
        throw std::runtime_error("Invalid thermodynamic pressure face density");
    return result;
}

} // namespace PIC
