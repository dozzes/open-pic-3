#pragma once

namespace PIC {

/*********************
 * Physical constants *
 *********************/
// Values are CODATA 2022 unless the SI definition fixes them exactly, in which
// case they are exact and carry no uncertainty at all: the speed of light and
// the Boltzmann constant have been definitions since the 2019 revision of the
// SI, and so, in SI units, has the elementary charge. The three that are
// measured -- the two masses -- are written to every digit CODATA gives, because
// a truncated constant is indistinguishable in the source from a rounded one and
// invites the next reader to round it further (docs/audits/Code_Audit_2026-09-05.md, 3).
class Constants
{
  public:
    // Light velocity in vacuum (cm/sec). Exact by definition of the metre.
    static constexpr double c() { return 2.99792458e+10; }

    // Elementary charge in statcoulombs (Fr). Exact: the SI value
    // 1.602176634e-19 C is a definition, and the Gaussian charge is that number
    // times c in cm/s divided by ten, which is 4.803204712570e-10 to the digits
    // a double can hold. The value here used to be the CODATA 2006 one, which
    // differs in the eighth digit.
    static constexpr double e() { return 4.803204713e-10; }

    // Proton mass (g). CODATA 2022.
    static constexpr double mp() { return 1.67262192595e-24; }

    // Electron mass (g). CODATA 2022.
    //
    // The model carries no electron inertia -- the electrons are a massless
    // fluid, and this number appears in no equation of motion. What reads it is
    // the Spitzer resistivity coefficient, where the mass enters through the
    // collision rate (groups/physics.lua), and the electron kinetic energy of the
    // diagnostics, which forms n*me*Ue^2/2 from the fluid velocity the solver
    // already has (groups/diag.lua).
    static constexpr double me() { return 9.1093837139e-28; }

    static constexpr double pi() { return 3.14159265358979323846; }

    // --- Derived constants used in OpenPIC formulas ---
    //
    // Written as expressions of the primaries above, never as typed-in numbers.
    // They used to be typed in, rounded to six digits, and the rounding was not
    // a labelling matter: e_mp multiplies the electric force in the particle
    // push, and its literal was 3.2e-5 below e()/mp(), so every trajectory in
    // the code carried that error.

    // Proton charge/mass ratio: e/mp
    static constexpr double e_mp() { return e() / mp(); }

    // Coefficient for current density in Maxwell equations: c / (4 * pi * e)
    // Used to convert current/fields
    static constexpr double c_4pi_e() { return c() / (4 * pi() * e()); }

    // c / (4 * pi) — prefactor in Ampere's law: J = (c/4π) * curl(B)
    // Units: cm/s
    static constexpr double c_4pi() { return c() / (4 * pi()); }

    // Electron charge/mass ratio: e/me. Nothing in the present model reads it --
    // the electrons are massless and there is no electron equation of motion --
    // and it stands here for the inertial closure being built on the side, which
    // is the one place it would belong.
    static constexpr double e_me() { return e() / me(); }

    // Boltzmann constant (erg/K). Exact by definition of the kelvin.
    static constexpr double k_B() { return 1.380649e-16; }
};

} // namespace PIC
