#pragma once

#include "grid/vector_3d.h"

#include <array>
#include <complex>
#include <vector>

namespace PIC {

// One cell's ion deposit as the scatter left it: weight, face momentum and face
// weight, before normalization, boundary conditions and the density floor.
struct RawMoments
{
    double    NP = 0.0;
    DblVector UP;
    DblVector UP_NP;
};

// Pair4 reconstructs B and n once at a shared midpoint, but bounds the
// denominator using the densities of the two faces actually coupled there.
struct OhmPairMidpointSample
{
    DblVector magnetic;
    DblVector density;
};

// Scratch buffers for the field/electron solvers. Owned by simulate() and
// passed down by reference. Replaces function-local static vectors, which
// were never freed, blocked re-entrancy (two runs in one process shared the
// same buffers), and -- for the hyper-resistivity filter -- abused a
// DensityGrid's UP field as Laplacian scratch storage.
// The vectors keep their capacity between steps, so the per-step allocation
// behavior is identical to the old statics.
struct SolverWorkspace
{
    // Rebuilt by every Ohm evaluation: E + the reciprocal bulk-ion friction
    // force per charge. For ordinary Ohmic closures this is E - eta*J, formed
    // before adding eta*J (avoids subtractive cancellation). Scratch only:
    // a restart rebuilds it before either particle pass; no Cell ABI change.
    std::vector<DblVector> ion_push_E;
    // Raw face momentum from the latest main-grid deposition, captured before
    // velocity normalization can replace its denominator or discard it. Used
    // only on normalization-fallback faces; regular faces retain UP_NP * UP,
    // including the existing velocity boundary conditions. Refreshed at every
    // finalize_main_grid call, and held fixed across field substeps. Allocated
    // only for adjoint Ohm or the field energy ledger.
    std::vector<DblVector> deposited_face_momentum;

    // The previous step's real deposit, raw (after the filter, before
    // finalize_main_grid). The push field of the next step averages it with the
    // trial deposit, which stands a whole step later, so that the moments it is
    // built from stand at the push itself (sim_loop.cpp, step 6). It carries a
    // quantity from one step into the next and therefore rides in the checkpoint.
    // Same flat layout as the grid's own storage.
    std::vector<RawMoments> previous_deposit;
    // The previous accepted raw mass, needed for the same time-centred push.
    std::vector<std::array<double, 27>> previous_mass_deposit;

    // E, UE, eta and Te as step 6 found them before building the push field, put
    // back once the push is done. The induction that follows then starts from
    // the same inputs as it would without the trial pass, and Te -- which the
    // Spitzer update may write in held cells -- is never changed by it. Step 11
    // borrows them the same way for the frame's field, so a save step leaves
    // the next step's inputs as they were.
    std::vector<DblVector> held_E;
    std::vector<DblVector> held_UE;
    std::vector<double>    held_eta;
    std::vector<double>    held_Te;

    // PSTD spectral buffers (calc_magnetic_field_pstd_half_time):
    // real-space input, spectrum, dB spectrum, dB real-space.
    std::vector<std::complex<double>> pstd_Ex_r, pstd_Ey_r, pstd_Ez_r;
    std::vector<std::complex<double>> pstd_Ex_c, pstd_Ey_c, pstd_Ez_c;
    std::vector<std::complex<double>> pstd_dBx_c, pstd_dBy_c, pstd_dBz_c;
    std::vector<std::complex<double>> pstd_dBx_r, pstd_dBy_r, pstd_dBz_r;

    // The two face-centred fields the hyper-resistive corrector builds on its
    // way from B to the increment of B (apply_hyper_resistivity): the current
    // density of Ampere's law, and the auxiliary electric field that is the
    // Laplacian of that current. Flat [nx*ny*nz] layout, index (x*ny + y)*nz + z.
    // Both are allocated on first use, so a run that leaves the corrector off --
    // which is most of them -- pays nothing for them; a run that switches it on
    // pays for two arrays where the earlier form, which damped the fourth
    // difference of B directly, needed one.
    std::vector<DblVector> hyper_current;
    std::vector<DblVector> hyper_efield;

    // The smoothed copies of E and B that the curl stencils differentiate when
    // curl_grid_filter_strength is non-zero (build_curl_source), same flat
    // layout. Each is rebuilt by the solver that reads it, at the top of the
    // call, so their contents matter only inside one solver; they are kept
    // apart so that neither name can stand for two different fields. Allocated
    // on first use, hence not at all in a run that leaves the filter off.
    std::vector<DblVector> curl_src_E;
    std::vector<DblVector> curl_src_B;

    // Opt-in edge-adjoint Ohm (AdjointA2, Pair). calc_electric_field fills the
    // face current with the case's Ohm curl of B, and the paired pass turns it
    // in place into the projected deposited-minus-Ampere face current; the
    // edge buffers hold the two perpendicular electric contributions per B
    // edge. Never allocated by the default Ohm path. Same flat layout as the grid.
    std::vector<DblVector> ohm_face_current;
    std::vector<DblVector> ohm_edge_first;
    std::vector<DblVector> ohm_edge_second;
    // One bit per B component: this edge uses A4 in both A and A^T.
    // Allocated only for order 4; fallback is selected at the edge, never face.
    std::vector<unsigned char> ohm_edge_cubic;
    std::vector<DblVector>     ohm_face_inverse_sqrt_density;
    std::vector<DblVector>     ohm_face_density;
    // Pair order 4: B_k and n at the four quarter-point classes in the plane
    // perpendicular to k, indexed on the lower integer B_k lattice node.
    // A cache entry is shared by the two orientations of every face pair.
    // Rebuilt before the gather; allocated only when Pair order 4 is used.
    // Explicitly omitted from format-3 checkpoints and cleared on restore.
    // Keeping the operands separate avoids dividing by a small reconstructed
    // density before the symmetric endpoint bound has been applied.
    std::array<std::vector<OhmPairMidpointSample>, 4> ohm_pair_midpoint_samples;

    // The magnetic field as one induction piece found it, kept while the
    // predictor walks B to the middle of that piece so that the piece itself can
    // then be taken from where it started (advance_magnetic_field_piece). Same
    // flat layout as the grid's own storage, allocated on first use.
    //
    // It is three doubles per cell against the tens a Cell already carries, and
    // it is what a time-centred step costs in memory: the electric field in the
    // middle of the piece cannot be known before B has been moved there, and B
    // must be moved back before the piece is taken with it.
    std::vector<DblVector> b_at_piece_start;

    // Binomially smoothed Te fed into eta(Te) (update_Spitzer_coefficients)
    // and the ping-pong pass buffers of smooth_te_binomial.
    std::vector<double> te_smooth;
    std::vector<double> te_pass_a;
    std::vector<double> te_pass_b;

    // Conservative electron internal-energy transport. Values include the
    // physical factor (3/2)*n*k_B*T and persist across the ion-density
    // update so Te can be reconstructed with the new quasineutral density.
    std::vector<double> electron_energy;
    std::vector<double> electron_energy_next;

    // Resistive heat owed to the electrons, per cell, in erg/cm^3, same flat
    // layout. calc_electric_field fills it from the very face quantities its
    // dissipation ledger is made of; apply_electron_thermodynamics spends it and
    // clears it. Handing the number over instead of recomputing the current in
    // the energy equation is what makes the heat the electrons receive equal the
    // energy the field gives up: the two were computed from different curls and
    // by different quadratures, and differed by 7.4 % and 1.3 % respectively
    // (docs/audits/Code_Audit_2026-09-05.md, 1.4).
    //
    // It accumulates over the several Ohm's-law calls a subcycled field makes
    // between two visits to the energy equation, each weighted by the interval
    // its E is in force, so what the energy equation finds is one tau's worth.
    std::vector<double> joule_energy;

    // Dissipation of the three faces a cell owns, in erg/(s*cm^3), rebuilt by
    // every calc_electric_field call. It exists so that the deposit into
    // joule_energy can be a gather over each cell's six faces rather than a
    // scatter into the two cells sharing each face, which would have two threads
    // writing one cell. Allocated only for the thermal closure -- cold electrons
    // have nowhere to put the heat, so nothing would ever spend it.
    std::vector<DblVector> face_dissipation;
};

} // namespace PIC
