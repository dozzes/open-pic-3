#pragma once

#include "config/config.h"
#include "core/solver_workspace.h"
#include "grid/boundary_sync.h"
#include "grid/grid.h"
#include "io/io_utilities.h"

#include <algorithm>
#include <vector>

namespace PIC {

// Hyperresistive k^4 induction filter; see the implementation for the physics
// rationale (deliberately NOT an Ohm's-law term) and the stability bound.
// Also records its signed, finite magnetic-energy change in params; the
// diagnostic does not participate in the field or particle equations.
void apply_hyper_resistivity(Grid& grid, Config::Parameters& params, SolverWorkspace& workspace);

// What the copy is to do about the faces of cells whose field is held. Ohm's
// law leaves E at exactly zero on such a face, and the smoothing does not know
// it: each pass carries the electric field of the live cells around a body one
// cell further into it, and the curl carries it one cell further still.
//
//   restore_zeros  -- put those zeros back after the passes. This is for E,
//                     and it changes nothing on the live side: the values being
//                     restored were zero before the smoothing as well, so they
//                     entered every neighbouring average as zero either way.
//
//   keep_smoothed  -- for a field that has no such faces. B inside a body is a
//                     real field, held rather than absent, and the copy is only
//                     ever differentiated to give the current of Ampere's law.
enum class HeldFaces { restore_zeros, keep_smoothed };

// Fills `out` with the copy of one vector field of the grid (`field` is
// &Cell::E or &Cell::B) that the curl stencils differentiate in place of the
// field itself: smoothed along every axis when curl_grid_filter_strength says
// so, a verbatim copy when it does not. See the implementation for what the
// smoothing does and why it is done to the field rather than to the field
// solver's differences.
void build_curl_source(const Grid& grid,
                       DblVector Cell::*         field,
                       const Config::Parameters& params,
                       HeldFaces                 held,
                       std::vector<DblVector>&   out);

/**
 *Applies a 3D Binomial Filter(1 - 2 - 1) to the current density(UP).
 * *PHYSICS RATIONALE :
 *At high magnetolaminar parameters(delta > 10), numerical dispersion
 * on a rectangular grid causes artificial anisotropy(e.g., a spherical
 * cloud expanding as a rhombus).This filter suppresses high - frequency
 * spectral noise and restores isotropy in the equatorial plane.
 *
 *IMPLEMENTATION:
 *Separable in - place 3D filter with O(1) additional memory per thread.
 */
template <class GridT> void filter_sources(GridT& grid)
{
    print_tm("filter_sources (NP, UP, UP_NP)");

    // The layers outside the wall first, and before anything is smoothed. This
    // runs on the raw accumulators, at a point in the step where the boundary
    // conditions have not been applied yet, so those layers hold what the
    // deposition happened to spill across the wall rather than a density: the
    // particle lattice starts a cell inside the box, so the outermost cell
    // carries an eighth of a cell's worth against the seven eighths of the one
    // it came from. Smoothed against that, the first live cell came out at
    // 0.969 of a uniform background -- a furrow one cell wide along every wall,
    // renewed on every filtering step, on a grid whose walls are supposed to be
    // where nothing happens. With the layers filled from the interior first,
    // the kernel is the zero-gradient extension the rest of the solver uses at
    // the same wall, and a constant passes through it unchanged
    // (docs/audits/Code_Audit_2026-09-05.md, 2.10).
    sync_boundary_sources(grid);

    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();

#pragma omp parallel
    {
        // Buffers for vector (UP, UP_NP) and scalar (NP) fields.
        // UP_NP MUST be smoothed with the same kernel as UP: this runs on the
        // raw accumulators BEFORE finalize_main_grid, where set_grid_UP
        // computes velocity as UP/UP_NP. Smoothing the momentum numerator but
        // not the weight denominator multiplies the velocity by
        // (smoothed w)/(raw w), which oscillates with cubic symmetry at the
        // steep cloud edge (observed as petal-shaped NP artifacts). With both
        // smoothed, UP/UP_NP is a proper weighted-average velocity.
        std::vector<DblVector> buffer_UP(std::max({nx, ny, nz}));
        std::vector<DblVector> buffer_UPNP(std::max({nx, ny, nz}));
        std::vector<double>    buffer_NP(std::max({nx, ny, nz}));

        // --- PHASE 1: Smoothing along X-axis ---
#pragma omp for
        for (index_t j = 0; j < ny; ++j) {
            for (index_t k = 0; k < nz; ++k) {
                for (index_t i = 1; i < nx - 1; ++i) {
                    buffer_UP[i] = (grid(i - 1, j, k).UP + grid(i, j, k).UP * 2.0 + grid(i + 1, j, k).UP) * 0.25;
                    buffer_UPNP[i] =
                        (grid(i - 1, j, k).UP_NP + grid(i, j, k).UP_NP * 2.0 + grid(i + 1, j, k).UP_NP) * 0.25;
                    buffer_NP[i] = (grid(i - 1, j, k).NP + grid(i, j, k).NP * 2.0 + grid(i + 1, j, k).NP) * 0.25;
                }
                for (index_t i = 1; i < nx - 1; ++i) {
                    grid(i, j, k).UP    = buffer_UP[i];
                    grid(i, j, k).UP_NP = buffer_UPNP[i];
                    grid(i, j, k).NP    = buffer_NP[i];
                }
            }
        }

        // --- PHASE 2: Smoothing along Y-axis ---
#pragma omp for
        for (index_t i = 0; i < nx; ++i) {
            for (index_t k = 0; k < nz; ++k) {
                for (index_t j = 1; j < ny - 1; ++j) {
                    buffer_UP[j] = (grid(i, j - 1, k).UP + grid(i, j, k).UP * 2.0 + grid(i, j + 1, k).UP) * 0.25;
                    buffer_UPNP[j] =
                        (grid(i, j - 1, k).UP_NP + grid(i, j, k).UP_NP * 2.0 + grid(i, j + 1, k).UP_NP) * 0.25;
                    buffer_NP[j] = (grid(i, j - 1, k).NP + grid(i, j, k).NP * 2.0 + grid(i, j + 1, k).NP) * 0.25;
                }
                for (index_t j = 1; j < ny - 1; ++j) {
                    grid(i, j, k).UP    = buffer_UP[j];
                    grid(i, j, k).UP_NP = buffer_UPNP[j];
                    grid(i, j, k).NP    = buffer_NP[j];
                }
            }
        }

        // --- PHASE 3: Smoothing along Z-axis ---
#pragma omp for
        for (index_t i = 0; i < nx; ++i) {
            for (index_t j = 0; j < ny; ++j) {
                for (index_t k = 1; k < nz - 1; ++k) {
                    buffer_UP[k] = (grid(i, j, k - 1).UP + grid(i, j, k).UP * 2.0 + grid(i, j, k + 1).UP) * 0.25;
                    buffer_UPNP[k] =
                        (grid(i, j, k - 1).UP_NP + grid(i, j, k).UP_NP * 2.0 + grid(i, j, k + 1).UP_NP) * 0.25;
                    buffer_NP[k] = (grid(i, j, k - 1).NP + grid(i, j, k).NP * 2.0 + grid(i, j, k + 1).NP) * 0.25;
                }
                for (index_t k = 1; k < nz - 1; ++k) {
                    grid(i, j, k).UP    = buffer_UP[k];
                    grid(i, j, k).UP_NP = buffer_UPNP[k];
                    grid(i, j, k).NP    = buffer_NP[k];
                }
            }
        }
    }
}

} // namespace PIC
