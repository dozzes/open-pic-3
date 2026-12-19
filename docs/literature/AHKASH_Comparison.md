# OpenPIC and AHKASH: Numerical Safeguards Compared

AHKASH is a hybrid particle-in-cell code for weakly collisional plasma
described by Achikanath Chirakkara, Federrath and Seta (2024). Like
OpenPIC, it treats ions as particles and electrons as a massless fluid
that closes the system through a generalized Ohm's law. This note sets
the numerical safeguards of that paper against those of OpenPIC, one
item at a time, and records the whistler dispersion test that the
comparison prompted. Section numbers in the form "AHKASH §x" refer to
the paper; file paths refer to this repository.

## 1. Scope

The comparison covers four points where the two codes make the same
kind of decision in different ways: how the time step is chosen
(Section 2), how grid-scale magnetic noise is damped (Section 3), how
the fields are advanced in time (Section 4) and how well the whistler
branch is reproduced at grid scale (Section 5). It does not compare
physics results, since the two codes have been run on different
problems.

## 2. Time-Step Constraints

AHKASH §2.12 lists seven time scales that the step must resolve: Larmor
gyration, particle crossing of a cell, Alfvén crossing, whistler
crossing, Ohmic diffusion over a cell, hyper-resistive diffusion over a
cell, and thermal crossing. The step is the minimum of the seven, each
multiplied by its own safety factor, eq. (51). All safety factors
default to 0.1, except the one for particle crossing, which defaults
to 0.5. The two dissipative scales are

```text
t_eta       = (Δl)^2 / eta
t_eta_hyper = (Δl)^4 / eta_hyper
```

so in AHKASH the dissipation coefficients set the step before the run
starts.

OpenPIC chooses the step from the Alfvén, cyclotron and whistler limits
in `sim/lib/physics.lua` (the whistler limit, `CFL_tau_loc`, is
derived in `docs/model/Hybrid_Condition_h_gt_cWpi.md`). The two
dissipative limits are enforced on the coefficients instead of on the
step:

- **Ohmic resistivity.** The ceiling
  `eta_stab = 0.1 * 4*pi*h^2 / (c^2 * tau_field)`
  (`resistive_stability_ceiling()` in `src/config/config.h`) is the same
  diffusion criterion as `t_eta` with safety factor 0.1, written for a
  given field step `tau_field` rather than solved for it. Depending on
  `state.resistive_closure.stability_policy`, a cell value above the
  ceiling is either capped at it (`cap_current`) or stops the run
  (`reject_on_exceed`). Check 3 of `sim/lib/groups/applicability.lua`
  reports the same criterion at start-up.
- **Hyper-resistivity.** With
  `d4 = eta4 * c^2 * tau / (4*pi*h^4)`, the configuration is rejected
  before the first step if `d4 > 1/72` (`src/config/config.cpp`). The
  bound uses the ion step `tau`, not the field substep, because the
  hyper-resistive correction is applied once per ion step.

The difference is one of direction, not of strength: AHKASH lowers the
step to fit the coefficients, OpenPIC refuses or caps coefficients that
do not fit the step.

## 3. Hyper-Resistivity

AHKASH §2.9 adds a hyper-resistive term to Ohm's law, eq. (34):

```text
E = ... + mu0 * eta * J - mu0 * eta_hyper * Lap(J)
```

Being fourth order in space, the term damps modes as k^4 and removes
grid-scale fluctuations of the magnetic field while leaving long
wavelengths nearly untouched. OpenPIC uses the same damping, with one
deliberate difference in where it acts. `apply_hyper_resistivity`
(`src/core/filters.cpp`) builds the auxiliary field
`E4 = -eta4 * Lap(J)` and uses it only in a separate induction step,
once per ion step. For a divergence-free field the increment is

```text
dB = -eta4 * c^2 * tau / (4*pi) * Lap(Lap(B))
```

The auxiliary field is not added to the electric field that pushes the
particles. The term is a numerical regularizer with no physical force
behind it, so OpenPIC keeps it out of the particle push and lets it act
on B alone.

## 4. Time Integration

AHKASH §2.7 advances the fields with a predictor–predictor–corrector
scheme. It is second-order accurate and is chosen because it
propagates both Alfvén and whistler waves stably. OpenPIC advances the
fields with an explicit leapfrog step on a staggered (Yee-type) grid.

A simpler time scheme raises a concrete question. When the grid
resolves the ion inertial length, `h <= d_i`, the whistler branch
enters the resolved band. Does the scheme then still reproduce the
whistler frequency, or does its error grow as `h` is refined? The
whistler test of Section 5 answers this.

## 5. Whistler Dispersion Test

### 5.1 Setup

The cases are `sim/tasks/04_VERIFICATION/WHISTLER_DISPERSION/COARSE` and
`.../FINE`. Both have a uniform background plasma with
`n0 = 1e15 cm^-3`, protons, `B0 = 100 G` along z, and no cloud. Both hold
seven wavelengths along z with `k * d_i = 0.5`. The only difference is
the cell size: `h = 2 d_i` in COARSE (coarse regime) and `h = d_i` in
FINE (resolving regime). The wave depends on z only, so 12 nodes across
are enough. The step is the same in both,
`tau = 0.02 / Omega_ci = 2.088e-8 s`. Each run makes 500 steps,
`10 / Omega_ci`.

The seed is a circularly polarized perturbation,

```text
Bx = 1e-6 * B0 * cos(k z),   By = 1e-6 * B0 * sin(k z)
```

with no velocity perturbation. AHKASH §3.2 uses the same seed, with
amplitude `1e-3 B0`. It is not an eigenmode of either parallel branch,
so it excites both:

```text
omega = V_A * k * ( sqrt(1 + (k d_i / 2)^2) +/- k d_i / 2 )
```

the whistler (`+`, `0.6404 Omega_ci`) and the ion-cyclotron wave (`-`,
`0.3904 Omega_ci`). The whistler relation in normalized units is
`omega_R^2 = k^2 (1 + omega_R)`, as quoted in AHKASH §3.2.

### 5.2 Method

`tools/make_verification_report.py` takes the plane mean of
`Bx + i By` at the box centre and fits it with two lines,
`A1 exp(-i w1 t) + A2 exp(-i w2 t)`. A Fourier transform of a record
about five periods long cannot separate the two lines, so the fit gives
the frequencies.

The scheme's discrete relation along `B0` is the formula above with `k`
replaced by the Yee symbol `(2/h) sin(kh/2)`. Along z the ions sit on the
planes of the transverse faces, so deposit and gather do not smooth
along the wave, and the face averages of Ohm's law run across it.

### 5.3 Results

Measured on 2026-12-16 (box 45³ for COARSE), fitted over the first
`10 / Omega_ci`:

| Case   | h / d_i | whistler, Omega_ci | ion cyclotron, Omega_ci |
|--------|---------|--------------------|-------------------------|
| theory | —       | 0.6404             | 0.3904                  |
| COARSE | 2.0     | 0.6080 (−5.1 %)    | 0.3781 (−3.1 %)         |
| FINE   | 1.0     | 0.6322 (−1.3 %)    | 0.3873 (−0.8 %)         |

The error falls by a factor of 3.9 on both lines when `h` is halved,
second order in `h`. Against the discrete relation, the measured
frequencies of the 12×12×45 COARSE box differ by +0.0045 % (whistler)
and +0.0064 % (ion cyclotron), the same as in FINE; that remainder is
the time step's.

### 5.4 Conclusion

The dispersion error of the parallel branches is the spatial error of
the Yee differences, and it falls with `h` at second order. Refining the
grid from `2 d_i` to `d_i` improves the result instead of degrading it;
the time integration loses no accuracy in the resolving regime.

Both cases are part of `tools/Run-VerificationBenchmarks.ps1`. The
report applies the criterion: both frequencies within 0.1 % of the
discrete ones, and, in FINE, a convergence order between 1.5 and 2.5 on
both lines.

## Sources

- R. Achikanath Chirakkara, C. Federrath, A. Seta, "AHKASH: a new Hybrid
  particle-in-cell code for simulations of astrophysical collisionless
  plasma", MNRAS 534, 3761–3782 (2024), doi:10.1093/mnras/stae2188.
