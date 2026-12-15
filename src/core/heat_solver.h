#pragma once

#include "io/io_utilities.h"
#include "grid/grid.h"
#include "config/config.h"
#include "core/electron_model.h" // near_density_floor: the cells this must not conduct into
#include <vector>
#include <algorithm>

namespace PIC {

namespace detail {

// Implicit tridiagonal sweep (Thomas algorithm) for one grid line of the heat
// equation: (I - coeff*D[chi_face]D) T_new = rhs, chi at faces as harmonic
// mean. Endpoints [first-1] and [last+1] enter the RHS as Dirichlet values
// taken from T_old. Free function (not a HeatSolver member) so unit tests can
// verify it against a dense solve.
inline void run_Thomas(const std::vector<double>& chi,
                       const std::vector<double>& T_old,
                       std::vector<double>&       T_new,
                       int                        first,
                       int                        last,
                       double                     coeff,
                       std::vector<double>&       p,
                       std::vector<double>&       q,
                       const std::vector<double>* capacity = nullptr)
{
    if (last < first)
        return;

    // p/q are caller-owned scratch: run_Thomas fires once per grid line
    // (nx*ny lines per sweep), so allocating here would dominate the sweep.
    const int K = last - first + 1;
    p.resize(K);
    q.resize(K);

    // HARMONIC MEAN for chi at cell faces (ensures flux symmetry).
    auto get_chi_face = [&](int k1, int k2) {
        return 2.0 * (chi[k1] * chi[k2]) / (chi[k1] + chi[k2] + 1e-20);
    };
    auto get_capacity = [&](int k) {
        return capacity == nullptr ? 1.0 : std::max((*capacity)[k], 1e-30);
    };

    {
        const int    k   = first;
        const double ak  = -coeff * get_chi_face(k - 1, k) / get_capacity(k);
        const double ck  = -coeff * get_chi_face(k, k + 1) / get_capacity(k);
        const double bk  = 1.0 - ak - ck;
        const double rhs = T_old[k] - ak * T_old[k - 1];
        p[0]             = -ck / bk;
        q[0]             = rhs / bk;
    }

    for (int k = first + 1; k < last; ++k) {
        const int n  = k - first;
        double    ak = -coeff * get_chi_face(k - 1, k) / get_capacity(k);
        double    ck = -coeff * get_chi_face(k, k + 1) / get_capacity(k);
        double    bk = 1.0 - ak - ck;
        double    m  = bk + ak * p[n - 1];
        p[n]         = -ck / m;
        q[n]         = (T_old[k] - ak * q[n - 1]) / m;
    }

    if (K == 1) {
        const int    k  = first;
        const double ak = -coeff * get_chi_face(k - 1, k) / get_capacity(k);
        const double ck = -coeff * get_chi_face(k, k + 1) / get_capacity(k);
        const double bk = 1.0 - ak - ck;
        T_new[k]        = (T_old[k] - ak * T_old[k - 1] - ck * T_old[k + 1]) / bk;
        return;
    }

    {
        const int k   = last;
        const int n   = K - 1;
        double    ak  = -coeff * get_chi_face(k - 1, k) / get_capacity(k);
        double    ck  = -coeff * get_chi_face(k, k + 1) / get_capacity(k);
        double    bk  = 1.0 - ak - ck;
        double    rhs = T_old[k] - ck * T_old[k + 1];
        T_new[k]      = (rhs - ak * q[n - 1]) / (bk + ak * p[n - 1]);
    }

    for (int k = last - 1; k >= first; --k) {
        const int n = k - first;
        T_new[k]    = p[n] * T_new[k + 1] + q[n];
    }
}

} // namespace detail

class HeatSolver
{
  public:
    // `step` is the global time-step number: solve() runs exactly once per
    // step (starting at 1), so using it for the sweep alternation reproduces
    // the former hidden static call counter -- without state that silently
    // carried over between runs in the same process.
    static void solve(Grid& grid, index_t step)
    {
        print_tm("HeatSolver::solve");

        // Cold electrons have no internal energy to conduct: Te is zero for the
        // whole run (zeroed in simulate()) and nothing else writes it. The chi
        // test below is not enough on its own -- the library sets chi = 0 for
        // this closure, but a case may state its own chi afterwards, and the
        // sweep would then write the temperature floor over the whole interior,
        // contradicting the model and the line the run just logged.
        // Isothermal electrons have a uniform Te that nothing may change.
        if (!Config::parameters().electron_energy_evolves())
            return;

        double chi_base = Config::electron_thermal_diffusivity();
        if (chi_base <= 0.0)
            return;

        // The whole step, in each of the three sweeps. Splitting by direction is
        // not splitting the step: the three backward-Euler sweeps form a
        // first-order approximation to the full operator. Even commuting
        // directional operators do not make their resolvent product an exact
        // time advance; constant chi alone does not imply commutation at
        // variable density. Handing each sweep a third of the step conducts heat at
        // chi/3 along every axis -- which is what this line used to do, and what
        // the five cases with a non-zero chi were actually computed with, while
        // their logs recorded chi (docs/audits/Code_Audit_2026-09-05.md, 1.2).
        const double dt    = Config::tau();
        const double h     = grid.step();
        const double coeff = (chi_base * dt) / (h * h);

        const int nx = (int)grid.size_x();
        const int ny = (int)grid.size_y();
        const int nz = (int)grid.size_z();

        // Conservative heat flux with constant isotropic thermal diffusivity
        // chi_base [cm^2/s]: C_e dT/dt = div(C_e chi_base grad T), where
        // C_e=(3/2)n_e k_B.  The common constant cancels, so the transport
        // coefficient and heat capacity below are both proportional to n_e.
        std::vector<double> chi_snap((size_t)nx * ny * nz);
        std::vector<double> capacity_snap((size_t)nx * ny * nz);
        const double        dens_cutoff = Config::dens_cutoff();

        // With a reference temperature declared, the electron closure holds the
        // cells at the density floor and their face-neighbours at that value for
        // the whole step. Conduction has to respect the hold rather than work
        // against it: heat it moves into such a cell is thrown away when the
        // temperature is restored, and heat it draws out of one is created from
        // nothing, since the hold refills the cell at no cost. That second
        // direction is a standing source, not a rounding error -- the held shell
        // wraps every cavity, and a temperature difference across it drives a
        // flux for as long as the run lasts. The model document states this
        // exclusion (docs/model/OpenPIC_Model_and_Algorithm.md:249); the code did not
        // (docs/audits/Code_Audit_2026-09-05.md, 1.2).
        const bool hold_near_floor = Config::parameters().hold_rarefied_temperature();
#pragma omp parallel for collapse(3) schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int iz = 0; iz < nz; ++iz) {
                    const Cell& c = grid(ix, iy, iz);
                    // No plasma → no electron heat flux. Asking the cell whether
                    // grid_threshold floored it, rather than comparing its NP
                    // against the floor, is the only test that answers: the
                    // floor is assigned, so a floored cell compares equal to it,
                    // not below it, and heat used to diffuse into vacuum anyway.
                    const bool no_flux =
                        hold_near_floor ? near_density_floor(grid, (index_t)ix, (index_t)iy, (index_t)iz) : c.floored();
                    const size_t idx   = (ix * ny + iy) * nz + iz;
                    chi_snap[idx]      = no_flux ? 0.0 : c.NP;
                    capacity_snap[idx] = std::max(c.NP, dens_cutoff);
                }
            }
        }

        // Sweep direction alternates each step to suppress directional bias.
        const bool flip = (step % 2 != 0);

        // Axis order also alternates each step.
        if (step % 2 == 0) {
            solve_sweep(grid, chi_snap, capacity_snap, coeff, 0, flip);
            solve_sweep(grid, chi_snap, capacity_snap, coeff, 1, flip);
            solve_sweep(grid, chi_snap, capacity_snap, coeff, 2, flip);
        } else {
            solve_sweep(grid, chi_snap, capacity_snap, coeff, 2, flip);
            solve_sweep(grid, chi_snap, capacity_snap, coeff, 1, flip);
            solve_sweep(grid, chi_snap, capacity_snap, coeff, 0, flip);
        }
    }

  private:
    static void solve_sweep(Grid&                      grid,
                            const std::vector<double>& chi_snap,
                            const std::vector<double>& capacity_snap,
                            double                     coeff,
                            int                        dir,
                            bool                       flip)
    {
        const int nx = (int)grid.size_x();
        const int ny = (int)grid.size_y();
        const int nz = (int)grid.size_z();

        int K_max, I_max, J_max;
        if (dir == 0) {
            K_max = nx;
            I_max = ny;
            J_max = nz;
        } else if (dir == 1) {
            K_max = ny;
            I_max = nx;
            J_max = nz;
        } else {
            K_max = nz;
            I_max = nx;
            J_max = ny;
        }

#pragma omp parallel
        {
            std::vector<double> chi_l(K_max), capacity_l(K_max), T_old(K_max), T_new(K_max);
            std::vector<double> p_buf(K_max), q_buf(K_max); // run_Thomas scratch, reused per line
#pragma omp for collapse(2) schedule(static)
            for (int i = 2; i < I_max - 2; ++i) {
                for (int j = 2; j < J_max - 2; ++j) {
                    for (int k = 0; k < K_max; ++k) {
                        int ix, iy, iz;
                        if (dir == 0) {
                            ix = k;
                            iy = i;
                            iz = j;
                        } else if (dir == 1) {
                            ix = i;
                            iy = k;
                            iz = j;
                        } else {
                            ix = i;
                            iy = j;
                            iz = k;
                        }

                        T_old[k]         = grid(ix, iy, iz).Te;
                        const size_t idx = (ix * ny + iy) * nz + iz;
                        chi_l[k]         = chi_snap[idx];
                        capacity_l[k]    = capacity_snap[idx];
                    }

                    if (flip) {
                        std::reverse(chi_l.begin(), chi_l.end());
                        std::reverse(capacity_l.begin(), capacity_l.end());
                        std::reverse(T_old.begin(), T_old.end());
                    }

                    T_new = T_old;

                    const int first = 2;
                    const int last  = K_max - 3;
                    detail::run_Thomas(chi_l, T_old, T_new, first, last, coeff, p_buf, q_buf, &capacity_l);

                    if (flip) {
                        std::reverse(T_new.begin(), T_new.end());
                    }

                    for (int k = 2; k < K_max - 2; ++k) {
                        int ix, iy, iz;
                        if (dir == 0) {
                            ix = k;
                            iy = i;
                            iz = j;
                        } else if (dir == 1) {
                            ix = i;
                            iy = k;
                            iz = j;
                        } else {
                            ix = i;
                            iy = j;
                            iz = k;
                        }
                        grid(ix, iy, iz).Te = std::max(T_new[k], min_electron_temperature);
                    }
                }
            }
        }
    }
};
} // namespace PIC
