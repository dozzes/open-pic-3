#include "core/filters.h"

#include "core/field_solver.h" // face_has_plasma: which faces the equations are solved on
#include "grid/boundary_sync.h"

#include <algorithm>
#include <vector>

namespace PIC {

// The copy of a field that the curl stencils differentiate instead of the
// field, smoothed along each axis with the (1,2,1)/4 kernel blended into the
// identity at weight s = curl_grid_filter_strength, repeated curl_grid_filter_passes
// times.
//
// WHAT THE SMOOTHING BUYS. Its response along one axis is 1 - s*sin^2(k*h/2):
// tending to unity for k*h -> 0, and at s = 1 exactly zero for a
// corrugation of period 2h. For a one-dimensional wave and one pass, the
// filtered Yee derivative has magnitude 2*sin(k*h/2)*cos^2(k*h/2)/h.
// The collocated two-cell derivative has sin(k*h)/h: they share the Nyquist
// zero but are not the same operator. That zero alone does not determine
// the growth of a macroscopic m=4 deformation. The collocated stencil
// cannot simply be copied here: on a
// staggered grid a two-cell difference of B lands where B sits rather than where
// E does. This kernel is symmetric, so it shifts nothing and every component
// stays on its own Yee position.
//
// WHY THE FIELD AND NOT THE DIFFERENCES. Smoothing the field means the curl
// taken afterwards is still a plain Yee curl of *some* field, so its divergence
// telescopes to zero pointwise and exactly -- at any strength, any number of
// passes, and even in the boundary layer below, where the kernel is not
// translation-invariant. No diagnostic and no boundary condition has to know
// the filter is on. (isotropic_curl smooths each difference with a stencil that
// depends on that difference's axis, and so conserves its own smoothed
// divergence instead of the plain one.)
//
// EFFECT ON THE EVOLUTION. This function filters a copy, leaving the stored
// source field untouched. Its callers still change the evolution: Faraday
// advances stored B using the filtered E, while Ohm filters B only for curl(B),
// not for the B factor in Ue x B or for the particle gather. The filter also
// attenuates resolved short wavelengths and can broaden the front. It is not
// a passive diagnostic, an isolated test of every B-to-force path, or an
// energy-conservation guarantee.
//
// BOUNDARIES. The first and last index along each axis keep the raw value, as
// filter_sources does: the kernel would reach outside the grid there, and that
// layer is rewritten by the boundary conditions every step in any case.
//
// BODIES. The smoothing spreads across the surface of a body as readily as it
// spreads across anything else, and there it is spreading a field the equations
// were not solved for. What that costs, and what `held` does about it, is in
// the comment on HeldFaces in filters.h.
void build_curl_source(const Grid& grid,
                       DblVector Cell::*         field,
                       const Config::Parameters& params,
                       HeldFaces                 held,
                       std::vector<DblVector>&   out)
{
    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();

    out.resize((size_t)nx * ny * nz);
    const auto idx = [ny, nz](index_t x, index_t y, index_t z) -> size_t {
        return ((size_t)x * ny + y) * nz + z;
    };

#pragma omp parallel for collapse(3)
    for (index_t i = 0; i < nx; ++i)
        for (index_t j = 0; j < ny; ++j)
            for (index_t k = 0; k < nz; ++k)
                out[idx(i, j, k)] = grid(i, j, k).*field;

    // A verbatim copy is what the callers want when the filter is off: they
    // then take the plain-Yee path and never look at `out`. Copying anyway
    // keeps this function's contract single-valued rather than conditional.
    if (!params.curl_grid_filter_active())
        return;

    // f + (s/4)*(f[-1] - 2f + f[+1]); s = 1 is the plain (1,2,1)/4 kernel.
    const double w = 0.25 * params.curl_grid_filter_strength;

    // THE PRICE, AND HOW THE SECOND SWEEP PAYS LESS OF IT. The kernel above is
    // a low-pass, and its response 1 - s*sin^2(k*h/2) reaches far past the cell
    // it is aimed at: at s = 1 it is 0.854 for a 8h wave and 0.500 for a 4h one,
    // so the front's own ramp is attenuated along with the corrugation, and the
    // front comes out wider. Running the SAME kernel again at the opposite
    // weight -- which is the compensation stencil (-1, 6, -1)/4 -- undoes that
    // over-reach without touching what the pass was for, because the two
    // responses multiply to
    //     (1 - s*u) * (1 + s*u) = 1 - s^2*u^2,   u = sin^2(k*h/2).
    // At the coordinate-axis Nyquist u = 1, so at s = 1 the product is still
    // exactly zero. This does not describe every oblique short wavelength.
    // At intermediate wavelengths the product is larger than the single
    // pass -- 0.979 at 8h, 0.750 at 4h -- and it never exceeds one, so nothing
    // is amplified and no scale changes sign in this translation-invariant
    // Fourier analysis. The compensated response is larger pointwise, but that
    // does not establish a smaller angular error of the full Ohm/Faraday path
    // or a smaller Q4 in a nonlinear run. Its effect on front profiles and
    // particle/field energy exchange needs a separate matched comparison.
    //
    // PROVENANCE. The sweep is not ours. Written in the general three-point
    // form phi_j = a*phi_j + (1-a)*(phi_{j-1} + phi_{j+1})/2, the pass above is
    // a = 1/2 and the sweep is a = 3/2, which is the published compensation
    // coefficient for one bilinear pass; a series of n passes is compensated by
    // a = n/2 + 1 instead. See Birdsall & Langdon, Plasma Physics via Computer
    // Simulation (Adam-Hilger, 1991), and Vay, Geddes, Cormier-Michel & Grote,
    // J. Comput. Phys. 230(15), 5908-5929 (2011). Two things there are NOT what
    // we do. Those codes filter the SOURCES, charge and current density; we
    // filter the field a curl is about to differentiate, and that placement is
    // ours to justify. And for more than one pass we compensate each pass
    // separately, giving (1 - s^2*u^2)^passes rather than the single sweep's
    // (1 - s*u)^passes * (1 + passes*s*u); at one pass, which is what the runs
    // use, the two are the same operator.
    const int sweeps_per_pass = params.curl_grid_filter_compensate() ? 2 : 1;

    for (int pass = 0; pass < params.curl_grid_filter_passes; ++pass)
        for (int sweep = 0; sweep < sweeps_per_pass; ++sweep) {
            const double ws = (sweep == 0) ? w : -w;
#pragma omp parallel
            {
                // One line of results at a time, so each pass reads only values it
                // has not yet overwritten -- the same in-place trick, and the same
                // separable three-phase structure, as filter_sources. Threads own
                // disjoint lines, so nothing crosses between them.
                std::vector<DblVector> line(std::max({nx, ny, nz}));

            // --- PHASE 1: along X ---
#pragma omp for
                for (index_t j = 0; j < ny; ++j)
                    for (index_t k = 0; k < nz; ++k) {
                        for (index_t i = 1; i < nx - 1; ++i)
                            line[i] = out[idx(i, j, k)]
                                      + (out[idx(i - 1, j, k)] - out[idx(i, j, k)] * 2.0 + out[idx(i + 1, j, k)]) * ws;
                        for (index_t i = 1; i < nx - 1; ++i)
                            out[idx(i, j, k)] = line[i];
                    }

            // --- PHASE 2: along Y ---
#pragma omp for
                for (index_t i = 0; i < nx; ++i)
                    for (index_t k = 0; k < nz; ++k) {
                        for (index_t j = 1; j < ny - 1; ++j)
                            line[j] = out[idx(i, j, k)]
                                      + (out[idx(i, j - 1, k)] - out[idx(i, j, k)] * 2.0 + out[idx(i, j + 1, k)]) * ws;
                        for (index_t j = 1; j < ny - 1; ++j)
                            out[idx(i, j, k)] = line[j];
                    }

            // --- PHASE 3: along Z ---
#pragma omp for
                for (index_t i = 0; i < nx; ++i)
                    for (index_t j = 0; j < ny; ++j) {
                        for (index_t k = 1; k < nz - 1; ++k)
                            line[k] = out[idx(i, j, k)]
                                      + (out[idx(i, j, k - 1)] - out[idx(i, j, k)] * 2.0 + out[idx(i, j, k + 1)]) * ws;
                        for (index_t k = 1; k < nz - 1; ++k)
                            out[idx(i, j, k)] = line[k];
                    }
            }
        }

    if (held == HeldFaces::keep_smoothed)
        return;

    // The faces the smoothing has just written a field onto that the equations
    // never gave one. The rule is the solver's own, not a second opinion about
    // which faces those are.
#pragma omp parallel for collapse(3)
    for (index_t i = 1; i < nx; ++i)
        for (index_t j = 1; j < ny; ++j)
            for (index_t k = 1; k < nz; ++k) {
                const Cell& cell = grid(i, j, k);
                DblVector&  f    = out[idx(i, j, k)];
                if (!face_has_plasma(cell, grid(i - 1, j, k), params))
                    f.x = 0.0;
                if (!face_has_plasma(cell, grid(i, j - 1, k), params))
                    f.y = 0.0;
                if (!face_has_plasma(cell, grid(i, j, k - 1), params))
                    f.z = 0.0;
            }
}

// Hyperresistive induction filter: dB/dt = -nu4 * Lap(Lap(B)), where
// nu4 = eta4 * c^2 / (4*pi). Applied once per full step, AFTER the B corrector.
// Damping ~ k^4 leaves resolved scales nearly untouched, and drains the
// grid-scale (2h) content shot noise keeps reseeding.
// Explicit stability: d4 = eta4*c^2*tau/(4*pi*h^4) <= ~0.014.
//
// WHY IT IS BUILT AS AN INDUCTION STEP AND NOT AS A FOURTH DIFFERENCE OF B.
// Written the direct way -- take the Laplacian of B twice and subtract -- the
// operator is right only where it is applied everywhere its stencil reaches.
// It commutes with the divergence, so applied over the whole array it creates
// none; applied over a range two nodes narrower, the divergence read just
// outside that range differences a corrected value against an untouched
// neighbour, and nothing puts it back. The same objection is fatal in the
// interior: a cell whose field is held has to be left out, and leaving cells
// out of a fourth difference is exactly what breaks the commutation. Correct
// boundaries and correct bodies were therefore not both reachable in that form.
//
// Building the same damping as an induction step removes the objection instead
// of trading it. The corrector below computes the current density of Ampere's
// law, takes its Laplacian as an auxiliary electric field, and hands that field
// to the induction difference. Whatever that field is -- masked, zero, filled
// by the wall condition -- the increment is the curl of it, and the divergence
// of a curl telescopes to zero pointwise. Holding a cell now means putting
// zero on its faces, the one thing Ohm's law already does, rather than carving
// a hole out of a stencil.
//
// It reproduces the direct form exactly, not merely to the same order. On this
// staggering the two curls compose into curl(curl(B)) = grad(div B) - Lap(B)
// with the very 7-point Laplacian the direct form used, so for a field whose
// divergence is zero -- which is what the induction step maintains -- the
// increment is -eta4*c^2*tau/(4*pi) * Lap(Lap(B)), coefficient for coefficient.
//
// WHAT IS STILL NOT DONE. The auxiliary field is not added to the E of Ohm's
// law, although as a term there it would read as a resistivity acting on the
// Laplacian of the current. E is not only the induction equation: it is the
// field the particles are pushed by, and this one is a numerical regularizer
// with no force behind it. That version existed and was measured: at step 300
// the cavity carried a mean |E| of 9.8 and a maximum of 66 field units against
// 0.19 and 0.46 for the same run without it, per-cell ripple up by a factor of
// 350, and the front displaced by 4.8 % (docs/q4/M20D14_Analysis_Notes.md,
// 2026-07-04). The auxiliary field here never leaves this function.
void apply_hyper_resistivity(Grid& grid, Config::Parameters& params, SolverWorkspace& ws)
{
    const double eta4 = params.hyper_resistivity;
    if (eta4 <= 0.0)
        return;

    print_tm("apply_hyper_resistivity");

    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();

    const double inv_h  = params.inv_h();
    const double inv_h2 = inv_h * inv_h;
    const double c_4pi  = Constants::c() / (4.0 * Constants::pi());
    // The corrector is applied once per ion step, so its induction difference
    // carries the whole tau -- not the half step Faraday's own calls advance.
    const double ctau_h = Constants::c() * params.tau * inv_h;

    // Flat scratch, in the layout build_curl_source uses. Neither array is
    // cleared: every node either side reads is written first. The current is
    // written on [0, n-2], which is every node the Laplacian below asks for;
    // the auxiliary field is written on [1, n-3] and its remaining layers are
    // filled by the wall condition.
    std::vector<DblVector>& current = ws.hyper_current;
    std::vector<DblVector>& E4      = ws.hyper_efield;
    current.resize((size_t)nx * ny * nz);
    E4.resize((size_t)nx * ny * nz);
    const auto idx = [ny, nz](index_t x, index_t y, index_t z) -> size_t {
        return ((size_t)x * ny + y) * nz + z;
    };

    // Ampere's law on the faces, j = (c/4pi)*curl(B), with the same forward
    // difference calc_electrons_velocity and Ohm's law take.
#pragma omp parallel for collapse(3)
    for (index_t kx = 0; kx < nx - 1; ++kx)
        for (index_t ky = 0; ky < ny - 1; ++ky)
            for (index_t kz = 0; kz < nz - 1; ++kz) {
                const DblVector& B   = grid(kx, ky, kz).B;
                const DblVector& Bxp = grid(kx + 1, ky, kz).B;
                const DblVector& Byp = grid(kx, ky + 1, kz).B;
                const DblVector& Bzp = grid(kx, ky, kz + 1).B;

                DblVector& j = current[idx(kx, ky, kz)];
                j.x          = c_4pi * ((Byp.z - B.z) - (Bzp.y - B.y)) * inv_h;
                j.y          = c_4pi * ((Bzp.x - B.x) - (Bxp.z - B.z)) * inv_h;
                j.z          = c_4pi * ((Bxp.y - B.y) - (Byp.x - B.x)) * inv_h;
            }

    // The auxiliary field, -eta4*Lap(j), on the faces the equations are solved
    // on. A face between two cells of which one is held carries zero here for
    // the same reason it carries zero in Ohm's law, and by the same test.
#pragma omp parallel for collapse(3)
    for (index_t kx = 1; kx < nx - 2; ++kx)
        for (index_t ky = 1; ky < ny - 2; ++ky)
            for (index_t kz = 1; kz < nz - 2; ++kz) {
                const size_t     centre = idx(kx, ky, kz);
                const DblVector& jc     = current[centre];
                const DblVector  lap    = (current[idx(kx + 1, ky, kz)] + current[idx(kx - 1, ky, kz)]
                                           + current[idx(kx, ky + 1, kz)] + current[idx(kx, ky - 1, kz)]
                                           + current[idx(kx, ky, kz + 1)] + current[idx(kx, ky, kz - 1)] - 6.0 * jc)
                                          * inv_h2;

                const Cell& cell = grid(kx, ky, kz);
                DblVector&  E    = E4[centre];
                E.x              = face_has_plasma(cell, grid(kx - 1, ky, kz), params) ? -eta4 * lap.x : 0.0;
                E.y              = face_has_plasma(cell, grid(kx, ky - 1, kz), params) ? -eta4 * lap.y : 0.0;
                E.z              = face_has_plasma(cell, grid(kx, ky, kz - 1), params) ? -eta4 * lap.z : 0.0;
            }

    // The wall condition, given to the auxiliary field exactly as it is given
    // to E before the induction step reads it. Without it the increment below
    // would stop one node short of the range the divergence of B is taken over,
    // and that one node is the whole of what a curl otherwise guarantees.
    sync_boundary_face_vector(E4, nx, ny, nz);

    // Faraday's law of that field, the same three backward differences the
    // induction step takes of E.
    double magnetic_square_change = 0.0;
#pragma omp parallel for collapse(3) reduction(+ : magnetic_square_change)
    for (index_t kx = 1; kx < nx - 1; ++kx)
        for (index_t ky = 1; ky < ny - 1; ++ky)
            for (index_t kz = 1; kz < nz - 1; ++kz) {
                const DblVector& E   = E4[idx(kx, ky, kz)];
                const DblVector& Exm = E4[idx(kx - 1, ky, kz)];
                const DblVector& Eym = E4[idx(kx, ky - 1, kz)];
                const DblVector& Ezm = E4[idx(kx, ky, kz - 1)];

                DblVector&      B      = grid(kx, ky, kz).B;
                const DblVector before = B;
                B.x -= ctau_h * ((E.z - Eym.z) - (E.y - Ezm.y)); // Bx at Edge X
                B.y -= ctau_h * ((E.x - Ezm.x) - (E.z - Exm.z)); // By at Edge Y
                B.z -= ctau_h * ((E.y - Exm.y) - (E.x - Eym.x)); // Bz at Edge Z

                // Use the actual rounded new field. Factoring the difference
                // avoids subtracting two large background-energy reservoirs,
                // and includes the finite-update quadratic term as well as
                // 2*B*dB. All other grid nodes are unchanged by this call.
                magnetic_square_change += (B.x - before.x) * (B.x + before.x) + (B.y - before.y) * (B.y + before.y)
                                          + (B.z - before.z) * (B.z + before.z);
            }
    params.hyper_magnetic_energy_change +=
        magnetic_square_change * params.h * params.h * params.h / (8.0 * Constants::pi());
}

} // namespace PIC
