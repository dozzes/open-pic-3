"""Linear dispersion of a cold core + cold beam in the hybrid model.

Units: Omega_ci = d_i = V_A = 1. Waves exp[i(k z - omega t)] along B0 = z.
Core at rest (density 1 - f_b), beam at V_b (density f_b), massless
electrons drifting at U_e0 = f_b V_b. Equations: see ion_beam_instability_derivation.tex.

Usage: python ion_beam_dispersion.py [V_b f_b]
"""
import sys

import numpy as np
import sympy as sp


def dispersion_polynomial():
    w, k, Vb, fb = sp.symbols("omega k V_b f_b")
    z = sp.Matrix([0, 0, 1])
    Ex, Ey, cx, cy, bx, by = sp.symbols("Ex Ey cx cy bx by")
    E = sp.Matrix([Ex, Ey, 0])
    vc = sp.Matrix([cx, cy, 0])
    vb = sp.Matrix([bx, by, 0])
    B = (k / w) * z.cross(E)                       # Faraday
    J = (1 / (4 * sp.pi)) * (sp.I * k) * z.cross(B)  # Ampere, 4 pi n e = 1
    n = 1 / (4 * sp.pi)

    def momentum(v, V):
        return (-sp.I * w + sp.I * k * V) * v - (E + v.cross(z) + V * z.cross(B))

    Ui = (1 - fb) * vc + fb * vb
    ohm = E - (-Ui.cross(z) + J.cross(z) / n - fb * Vb * z.cross(B))
    eqs = list(momentum(vc, 0)[:2]) + list(momentum(vb, Vb)[:2]) + list(ohm[:2])
    X = (Ex, Ey, cx, cy, bx, by)
    M = sp.Matrix([[sp.diff(q, s) for s in X] for q in eqs])
    num = sp.numer(sp.together(sp.expand(M.det())))
    coeffs = sp.Poly(sp.expand(num), w).all_coeffs()
    return sp.lambdify((k, Vb, fb), coeffs)


def roots(f, k, Vb, fb):
    return np.roots(np.array(f(k, Vb, fb), dtype=complex))


def main():
    Vb = float(sys.argv[1]) if len(sys.argv) > 2 else 10.0
    fb = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
    f = dispersion_polynomial()

    # The empty population keeps its decoupled cyclotron roots: omega = +-1
    # for an empty core, omega = k V +- 1 for an empty beam. Drop them.
    def without(r, centre):
        return r[np.abs(np.abs(r - centre) - 1.0) > 1e-8]

    print("Galilean check (f_b = 1 must equal f_b = 0 shifted by k V_b):")
    for k, V in ((0.7, 2.0), (-1.3, 5.0)):
        a = np.sort_complex(without(roots(f, k, V, 1.0), 0.0))
        b = np.sort_complex(without(roots(f, k, V, 0.0), k * V) + k * V)
        print(f"  k={k:+.2f} V={V}: max |difference| = {np.abs(a - b).max():.2e}")

    print(f"\nV_b = {Vb} V_A, f_b = {fb}:  gamma and omega_r of the fastest root")
    ks = np.linspace(0.01, 1.0, 991)
    g = [roots(f, k, Vb, fb).imag.max() for k in ks]
    i = int(np.argmax(g))
    print(f"  fastest: |k| d_i = {ks[i]:.4f}, gamma = {g[i]:.4f} Omega_ci")
    L = 4 * 2 * np.pi / ks[i]
    print(f"  box of 4 wavelengths, L = {L:.2f} d_i; its modes:")
    for m in range(1, 9):
        k = 2 * np.pi * m / L
        r = roots(f, k, Vb, fb)
        j = int(np.argmax(r.imag))
        print(f"    m={m}: k d_i={k:.4f}  gamma={r.imag[j]:.4f}  omega_r={r.real[j]:+.4f}")


if __name__ == "__main__":
    main()
