# The Grid Step and the Ion Inertial Length

This note explains how the grid step `h` of OpenPIC's explicit
massless-electron hybrid scheme relates to the ion inertial length
`d_i = c / omega_pi`. It derives the parallel whistler dispersion relation
that the verification cases `sim/tasks/04_VERIFICATION/WHISTLER_DISPERSION`
compare against.

## Ion Inertial Length

The ion inertial length is

$$
d_i = \frac{c}{\omega_{pi}},
\qquad
\omega_{pi}^2 = \frac{4\pi n e^2}{m_i}.
$$

Every grid dump carries it in the `c_Wpi` column, in centimetres, evaluated
with the local density.

In a massless-electron hybrid model the electric field is not advanced in
time, as in a full particle-in-cell model. It is obtained from Ohm's law:

$$
\mathbf{E}
= -\frac{\mathbf{U_i} \times \mathbf{B}}{c}
+ \frac{\mathbf{J} \times \mathbf{B}}{e n c}
- \frac{\nabla P_e}{e n}
+ \eta \mathbf{J},
\qquad
\mathbf{J} = \frac{c}{4\pi}\nabla \times \mathbf{B}.
$$

## Size of the Hall Term

The ratio of the Hall term to the ideal MHD term is

$$
\frac{\left|(\mathbf{J}\times\mathbf{B})/(e n c)\right|}
     {\left|(\mathbf{U_i}\times\mathbf{B})/c\right|}
\sim
\frac{|\mathbf{J}|}{e n |\mathbf{U_i}|}.
$$

For an Alfvenic perturbation of scale `L`, `|J| ~ cB/(4 pi L)` and
`|U_i| ~ V_A`. With

$$
V_A = \frac{B}{\sqrt{4\pi n m_i}} = \Omega_{ci} d_i,
$$

the ratio becomes

$$
\frac{\text{Hall}}{\text{ideal}} \sim \frac{d_i}{L}.
$$

On scales much larger than `d_i` the plasma behaves as in MHD. On scales
comparable to `d_i` the Hall term matters, and ion-cyclotron and whistler
waves appear. On scales smaller than `d_i` the dispersive whistler branch
dominates.

## The Parallel Whistler Branch

For a cold plasma with a single ion population and a massless electron fluid,
waves propagating along the background field obey

$$
\omega
= V_A k
\left(
\sqrt{1 + \frac{k^2 d_i^2}{4}}
\pm \frac{k d_i}{2}
\right).
$$

The upper sign gives the right-hand (whistler) branch, and the lower sign
gives the left-hand (ion-cyclotron) branch. Both follow from the linearized
cold-ion momentum equation, Ohm's law with the Hall term and Faraday's law,
written for circularly polarized perturbations `exp[i(kz - omega t)]`.
With that phase convention and `omega > 0`, the whistler is carried by
`B_x - i B_y` and the ion-cyclotron wave by `B_x + i B_y`. For `k d_i << 1` both branches reduce to
the Alfven wave, `omega = V_A k`. For `k d_i >> 1` the whistler branch grows
quadratically:

$$
\omega \simeq V_A d_i k^2 = \Omega_{ci} d_i^2 k^2.
$$

## What the Grid Admits

The largest wavenumber the grid represents is about `k_max ~ pi / h`. The
highest whistler frequency on the grid is therefore

$$
\omega_{\max} \sim \Omega_{ci}\left(\frac{\pi d_i}{h}\right)^2 .
$$

When `h < d_i`, this frequency exceeds the ion cyclotron frequency by the
factor `(pi d_i / h)^2`, and the explicit field step has to resolve it. When
`h > d_i`, the grid cuts the dispersive part of the branch off.

## Two Regimes

These estimates divide the grid steps into two working regimes and a
marginal strip between them:

- **Coarse regime, `h >= 2 d_i`.** The grid cuts the whistler branch off. The
  Alfven condition limits the time step. Results are meaningful on scales
  much larger than `d_i`.
- **Resolving regime, `h <= d_i`.** Whistlers are represented, and the field
  step must satisfy the dispersive condition. `sim/lib/groups/physics.lua`
  computes this limit as `CFL_tau_loc`, which scales as `(h/d_i)^2 / Omega_ci`.
  This is the usual choice in hybrid codes that resolve ion scales. Noise at
  the grid scale then has to be damped by finite resistivity or
  hyper-resistivity.
- **Marginal strip, `d_i < h < 2 d_i`.** Whistlers are present but poorly
  resolved.

Check 1 of `sim/lib/groups/applicability.lua` prints which regime a case is
in. In the resolving regime it also compares the field step with
`CFL_tau_loc`. A case sets the step through exactly one of `h`, `h_over_di`
or `h_over_RL` (see `sim/lib/groups/state_schema.lua`). No minimum step
relative to `d_i` is imposed.

## What the Condition Does Not Guarantee

`h > d_i` means that the simulation deliberately leaves ion-inertial scales
unresolved. It keeps the explicit scheme out of the stiff whistler regime. It
does not guarantee that a sharp front is resolved. It also does not guarantee
that the front propagates isotropically on a Cartesian grid.

## Verification Cases

- `sim/tasks/04_VERIFICATION/WHISTLER_DISPERSION/COARSE` (`h = 2 d_i`) and
  `.../FINE` (`h = d_i`) seed a circularly polarized `B` perturbation with
  `k d_i = 0.5`. The seed is not an eigenmode and excites both branches:
  the whistler (`0.6404 Omega_ci`) and the ion-cyclotron wave
  (`0.3904 Omega_ci`). `tools/make_verification_report.py` fits the two
  frequencies and compares them with the scheme's discrete relation, the
  formula above with `k` replaced by `(2/h) sin(kh/2)`: both must lie within
  0.1 %. Against the formula itself the error falls from about 5 % at
  `h = 2 d_i` to about 1.3 % at `h = d_i`, second order in `h`.
  See `docs/literature/AHKASH_Comparison.md`, section 5.

## Sources

- D. Winske, L. Yin, N. Omidi, H. Karimabadi, K. Quest, *Hybrid simulation
  codes: past, present and future -- a tutorial*, in: J. Buechner, C. Dum,
  M. Scholer (eds.), *Space Plasma Simulation*, Lecture Notes in Physics 615,
  Springer, 136--165 (2003), doi:10.1007/3-540-36530-3_8: the
  massless-electron hybrid formulation.
- A. Stanier, L. Chacon, A. Le, *A cancellation problem in hybrid
  particle-in-cell schemes due to finite particle size*, J. Comput. Phys.
  420, 109705 (2020), <https://arxiv.org/abs/1912.04860>: a
  cancellation problem in hybrid schemes caused by finite particle size.
