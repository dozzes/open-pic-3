#include "core/field_energy_budget.h"
#include "core/field_solver.h"

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace PIC {

namespace {

// Kahan-compensated sum. The budget subtracts sums of similar size, so plain
// summation error would show up as a residual. Compensation also works with
// MSVC, where long double is only binary64.
struct Sum
{
    double value = 0.0, correction = 0.0;
    void   add(double x)
    {
        const double y = x - correction;
        const double t = value + y;
        correction     = (t - value) - y;
        value          = t;
    }
};

// The open CSV and the position within the current step: piece counts the
// field sub-steps of a step and elapsed their accumulated time.
struct Ledger
{
    std::ofstream out;
    index_t       step    = std::numeric_limits<index_t>::max();
    int           piece   = 0;
    double        elapsed = 0.0;
};
Ledger ledger;

double component(const DblVector& v, int a)
{
    return a == 0 ? v.x : a == 1 ? v.y : v.z;
}

double dot(const DblVector& a, const DblVector& b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

size_t flat(const Grid& g, index_t i, index_t j, index_t k)
{
    return (static_cast<size_t>(i) * g.size_y() + j) * g.size_z() + k;
}

// The cells whose energy the interior columns count: all but the ghost shell.
bool interior(const Grid& g, index_t i, index_t j, index_t k)
{
    return i > 0 && j > 0 && k > 0 && i + 1 < g.size_x() && j + 1 < g.size_y() && k + 1 < g.size_z();
}

// The undivided Yee curls: forward differences of B give J at the faces,
// backward differences of E give dB/dt at the edges.
template <class B> DblVector curl_forward(const B& b, index_t i, index_t j, index_t k)
{
    const auto c = b(i, j, k), xp = b(i + 1, j, k), yp = b(i, j + 1, k), zp = b(i, j, k + 1);
    return {(yp.z - c.z) - (zp.y - c.y), (zp.x - c.x) - (xp.z - c.z), (xp.y - c.y) - (yp.x - c.x)};
}

DblVector curl_backward_e(const Grid& g, index_t i, index_t j, index_t k)
{
    const auto& c  = g(i, j, k).E;
    const auto& xm = g(i - 1, j, k).E;
    const auto& ym = g(i, j - 1, k).E;
    const auto& zm = g(i, j, k - 1).E;
    return {(c.z - ym.z) - (c.y - zm.y), (c.x - zm.x) - (c.z - xm.z), (c.y - xm.y) - (c.x - ym.x)};
}

// Same four physical faces per edge as driven_components in field_solver.cpp.
// The diagnostic must retain the correction even if E was computed before the
// held mask changed; this is why simply using E=0 in held cells is insufficient.
std::array<bool, 3> driven(const Grid& g, const Config::Parameters& p, index_t i, index_t j, index_t k)
{
    const auto fx = [&](index_t x, index_t y, index_t z) {
        return face_has_plasma(g(x, y, z), g(x - 1, y, z), p);
    };
    const auto fy = [&](index_t x, index_t y, index_t z) {
        return face_has_plasma(g(x, y, z), g(x, y - 1, z), p);
    };
    const auto fz = [&](index_t x, index_t y, index_t z) {
        return face_has_plasma(g(x, y, z), g(x, y, z - 1), p);
    };
    return {fz(i, j, k) || fz(i, j - 1, k) || fy(i, j, k) || fy(i, j, k - 1),
            fx(i, j, k) || fx(i, j, k - 1) || fz(i, j, k) || fz(i - 1, j, k),
            fy(i, j, k) || fy(i - 1, j, k) || fx(i, j, k) || fx(i, j - 1, k)};
}

} // namespace

MagneticEnergy measure_magnetic_energy(const Grid& grid)
{
    Sum all, in;
    for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
            for (index_t k = 0; k < grid.size_z(); ++k) {
                const auto&  b  = grid(i, j, k).B;
                const double b2 = dot(b, b);
                all.add(b2);
                if (interior(grid, i, j, k))
                    in.add(b2);
            }
    const double factor = grid.cell_volume() / (8.0 * Constants::pi());
    return {factor * all.value, factor * in.value};
}

void energy_field_require_supported(const Grid& grid, const Config::Parameters& p)
{
    if (!p.save_energy_budget)
        return;
    if (p.process_num != 1 || p.process_rank != 0 || p.magnetic_field_alg != MagneticFieldAlg::FDTD
        || p.field_time_integrator != FieldTimeIntegrator::MidpointPredictorCorrector || p.isotropic_curl_enabled
        || p.curl_grid_filter_active() || p.use_filtering
        || !p.cold_electrons_enabled || p.resistivity != 0.0 || p.kappa_mode() || p.hyper_resistivity != 0.0)
        throw std::runtime_error(
            "save_energy_budget field ledger requires one rank, cold eta=0, unfiltered ordinary Yee, MidpointPredictorCorrector");
    if (grid.size_x() < 3 || grid.size_y() < 3 || grid.size_z() < 3 || !(grid.step() > 0.0))
        throw std::runtime_error("save_energy_budget requires a three-dimensional grid with interior cells");
    if (grid.step() != p.h)
        throw std::runtime_error("save_energy_budget requires grid and solver spatial steps to match");
    for (index_t n = 0; n < grid.raw_size(); ++n)
        if (grid.raw_get_unchecked(n).eta != 0.0)
            throw std::runtime_error("save_energy_budget field ledger requires cell eta=0");
}

void energy_field_diagnostics_begin(const Grid& grid, const Config::Parameters& p)
{
    ledger = Ledger{};
    if (!p.save_energy_budget)
        return;
    energy_field_require_supported(grid, p);
    const std::filesystem::path file("energy_budget_field.csv");
    if (std::filesystem::exists(file))
        throw std::runtime_error("energy_budget_field.csv already exists; use a new run directory");
    ledger.out.open(file);
    ledger.out << "step,piece,time_begin_s,dt_s,ohm_face_B_isotropic_enabled,"
                  "WB_before_all_erg,WB_before_interior_erg,WB_pre_sync_all_erg,WB_pre_sync_interior_erg,"
                  "WB_after_sync_all_erg,WB_after_sync_interior_erg,"
                  "delta_WB_faraday_all_erg,delta_WB_faraday_interior_erg,"
                  "delta_WB_sync_all_erg,delta_WB_sync_interior_erg,"
                  "work_Javg_E_erg,boundary_out_sbp_erg,held_correction_erg,faraday_closure_residual_erg,"
                  "work_ohm_Jcurl_E_erg,work_ohm_Jdep_E_erg,work_ohm_ion_nA_E_erg,work_ohm_electron_nA_E_erg,"
                  "work_ohm_density_mismatch_erg,ohm_current_identity_residual_erg,"
                  "work_Javg_minus_ohm_Jcurl_erg,normalization_fallback_faces,nonzero_work_fallback_faces,"
                  // These four provenance columns keep the names the flags had before
                  // ohm_law replaced them. They are an on-disk format: seven analysis
                  // programs read them, several pinned inside the _runtime snapshots of
                  // finished series, and the energy CSVs of series 37-43 already carry
                  // these headings. Renaming them to match the parameters would make
                  // those existing results unreadable, so the names stay and the values
                  // are derived from the law. ohm_edge_interpolation_order and
                  // ohm_edge_density_split_enabled are written as the constants 2 and 0:
                  // the experimental variants they told apart are removed, and every
                  // operator of the release runs the order-2 transfer without a split.
                  "ohm_edge_adjoint_enabled,work_ohm_spatial_before_boundary_erg,work_ohm_spatial_after_boundary_erg,"
                  "work_ohm_spatial_boundary_change_erg,ohm_edge_interpolation_order,ohm_edge_density_split_enabled,ohm_pair_midpoint_enabled,"
                  "fallback_current_from_deposit\n"
               << std::setprecision(17);
    if (!ledger.out)
        throw std::runtime_error("cannot open energy_budget_field.csv");
}

FieldOhmWork measure_field_ohm_work(const Grid& grid, double dt, const SolverWorkspace& workspace)
{
    Sum           jc, jd, ji, je, dm, identity, spatial;
    std::uint64_t fallback = 0, active_fallback = 0;
    const double  jfactor = Constants::c() / (4.0 * Constants::pi() * grid.step());
    const double  e = Constants::e(), volume = grid.cell_volume();
    const auto&   deposited = workspace.deposited_face_momentum;
    if (!deposited.empty() && deposited.size() != grid.raw_size())
        throw std::invalid_argument("field energy deposited momentum snapshot size mismatch");
    const auto b = [&](index_t i, index_t j, index_t k) {
        return grid(i, j, k).B;
    };
    // The work of E against each current Ohm's law involves, face by face:
    // Ampere's current (jc), the deposited ion current (jd), and the ion and
    // electron currents with the face-averaged density (ji, je). dm and
    // identity are the two gaps that should vanish; spatial is jd - jc.
    for (index_t i = 1; i + 1 < grid.size_x(); ++i)
        for (index_t j = 1; j + 1 < grid.size_y(); ++j)
            for (index_t k = 1; k + 1 < grid.size_z(); ++k) {
                const auto&  c       = grid(i, j, k);
                const auto   current = jfactor * curl_forward(b, i, j, k);
                const double na[3]   = {0.5 * (c.NP + grid(i - 1, j, k).NP),
                                        0.5 * (c.NP + grid(i, j - 1, k).NP),
                                        0.5 * (c.NP + grid(i, j, k - 1).NP)};
                for (int a = 0; a < 3; ++a) {
                    const double electric               = component(c.E, a);
                    const double jcurl                  = component(current, a);
                    const bool   normalization_fallback = component(c.UP_NP, a) <= 1.0e-6;
                    const double momentum               = normalization_fallback && !deposited.empty()
                                                              ? component(deposited[flat(grid, i, j, k)], a)
                                                              : component(c.UP_NP, a) * component(c.UP, a);
                    const double jdep                   = normalization_fallback && !deposited.empty()
                                                              ? e / volume * momentum
                                                              : e * component(c.UP_NP, a) / volume * component(c.UP, a);
                    const double ion                    = e * na[a] * component(c.UP, a);
                    const double electron               = e * na[a] * component(c.UE, a);
                    // Count normalization fallbacks even when the production
                    // snapshot supplies their exact deposited current. A zeroed
                    // velocity can still have nonzero deposited-current work.
                    if (normalization_fallback) {
                        ++fallback;
                        if ((deposited.empty() ? component(c.UP, a) : momentum) * electric != 0.0)
                            ++active_fallback;
                    }
                    jc.add(jcurl * electric);
                    jd.add(jdep * electric);
                    ji.add(ion * electric);
                    je.add(electron * electric);
                    dm.add((jdep - ion) * electric);
                    identity.add((ion - jcurl - electron) * electric);
                    spatial.add((jdep - jcurl) * electric);
                }
            }
    const double f = dt * volume;
    return {f * jc.value,
            f * jd.value,
            f * ji.value,
            f * je.value,
            f * dm.value,
            f * identity.value,
            fallback,
            active_fallback,
            f * spatial.value,
            0.0,
            !deposited.empty()};
}

FieldEnergyPiece energy_field_before_boundary(
    const Grid& g, const Config::Parameters& p, const std::vector<DblVector>& before, double dt, const FieldOhmWork& ohm)
{
    if (before.size() != g.raw_size())
        throw std::runtime_error("field energy B snapshot size mismatch");
    FieldEnergyPiece result;
    result.dt  = dt;
    result.ohm = ohm;
    Sum        start_all, start_in, end_all, end_in, delta_all, delta_in, work, held, boundary;
    const auto bavg = [&](index_t i, index_t j, index_t k) {
        return 0.5 * (before[flat(g, i, j, k)] + g(i, j, k).B);
    };
    // Faraday's change of W_B over the piece, against the work of E on the
    // current of the time-averaged B. What separates the two in the interior is
    // the energy leaving through the boundary and the edges where Ohm's law
    // holds E (held), so their sum closes to roundoff.
    const double norm = g.cell_volume() / (8.0 * Constants::pi());
    const double f    = dt * Constants::c() * g.step() * g.step() / (4.0 * Constants::pi());
    for (index_t i = 0; i < g.size_x(); ++i)
        for (index_t j = 0; j < g.size_y(); ++j)
            for (index_t k = 0; k < g.size_z(); ++k) {
                const auto&  b0    = before[flat(g, i, j, k)];
                const auto&  b1    = g(i, j, k).B;
                const double start = dot(b0, b0), end = dot(b1, b1), delta = dot(b1 - b0, b1 + b0);
                start_all.add(start);
                end_all.add(end);
                delta_all.add(delta);
                if (!interior(g, i, j, k))
                    continue;
                start_in.add(start);
                end_in.add(end);
                delta_in.add(delta);
                work.add(dot(g(i, j, k).E, curl_forward(bavg, i, j, k)));
                const auto mask = driven(g, p, i, j, k);
                const auto curl = curl_backward_e(g, i, j, k), avg = bavg(i, j, k);
                for (int a = 0; a < 3; ++a)
                    if (!mask[a])
                        held.add(component(avg, a) * component(curl, a));
            }
    // Independent surface evaluation of discrete summation by parts:
    // sum_I A_i (e_i-e_{i-1}) = sum_I e_i(A_i-A_{i+1})
    //                              + A_{U+1}e_U - A_L e_{L-1}.
    // Six signed derivatives of curl(E), each on its own pair of faces.
    const index_t hi[3]    = {g.size_x() - 2, g.size_y() - 2, g.size_z() - 2};
    const int     baxis[6] = {0, 0, 1, 1, 2, 2};
    const int     eaxis[6] = {2, 1, 0, 2, 1, 0};
    const int     daxis[6] = {1, 2, 2, 0, 0, 1};
    const int     sign[6]  = {1, -1, 1, -1, 1, -1};
    for (int term = 0; term < 6; ++term) {
        const int d = daxis[term], u = (d + 1) % 3, v = (d + 2) % 3;
        for (index_t x = 1; x <= hi[u]; ++x)
            for (index_t y = 1; y <= hi[v]; ++y) {
                index_t q[3]   = {1, 1, 1};
                q[u]           = x;
                q[v]           = y;
                const auto atb = [&](index_t z) {
                    q[d] = z;
                    return component(bavg(q[0], q[1], q[2]), baxis[term]);
                };
                const auto ate = [&](index_t z) {
                    q[d] = z;
                    return component(g(q[0], q[1], q[2]).E, eaxis[term]);
                };
                const double upper_b = atb(hi[d] + 1), upper_e = ate(hi[d]);
                const double lower_b = atb(1), lower_e = ate(0);
                const double upper = upper_b * upper_e;
                const double lower = lower_b * lower_e;
                boundary.add(sign[term] * (upper - lower));
            }
    }
    result.before          = {norm * start_all.value, norm * start_in.value};
    result.before_boundary = {norm * end_all.value, norm * end_in.value};
    result.faraday_delta   = {norm * delta_all.value, norm * delta_in.value};
    result.work_javg       = f * work.value;
    result.boundary_out    = f * boundary.value;
    result.held_correction = f * held.value;
    result.closure_residual =
        result.faraday_delta.interior + result.work_javg + result.boundary_out - result.held_correction;
    return result;
}

void energy_field_after_boundary(const Grid& g, const Config::Parameters& p, const FieldEnergyPiece& x)
{
    if (!p.save_energy_budget)
        return;
    if (!ledger.out.is_open())
        throw std::runtime_error("energy field diagnostics not initialized");
    // A new step restarts the piece count and the time within the step.
    if (ledger.step != p.current_time_step) {
        ledger.step    = p.current_time_step;
        ledger.piece   = 0;
        ledger.elapsed = 0.0;
    }
    const auto after = measure_magnetic_energy(g);
    ledger.out << p.current_time_step << ',' << ledger.piece++ << ','
               << (static_cast<double>(p.current_time_step) - 1.0) * p.tau + ledger.elapsed << ',' << x.dt << ','
               << p.ohm_face_B_isotropic_enabled << ',' << x.before.all << ',' << x.before.interior << ','
               << x.before_boundary.all << ',' << x.before_boundary.interior << ',' << after.all << ','
               << after.interior << ',' << x.faraday_delta.all << ',' << x.faraday_delta.interior << ','
               << after.all - x.before_boundary.all << ',' << after.interior - x.before_boundary.interior << ','
               << x.work_javg << ',' << x.boundary_out << ',' << x.held_correction << ',' << x.closure_residual << ','
               << x.ohm.jcurl << ',' << x.ohm.jdep << ',' << x.ohm.ion_na << ',' << x.ohm.electron_na << ','
               << x.ohm.density_mismatch << ',' << x.ohm.current_identity_residual << ',' << x.work_javg - x.ohm.jcurl
               << ',' << x.ohm.normalization_fallback_faces << ',' << x.ohm.nonzero_work_fallback_faces << ','
               << p.ohm_edge_adjoint() << ',' << x.ohm.spatial_current_before_boundary << ',' << x.ohm.spatial_current
               << ',' << x.ohm.spatial_current - x.ohm.spatial_current_before_boundary << ','
               << 2 << ',' << false << ','
               << p.ohm_pair_midpoint() << ',' << x.ohm.fallback_current_from_deposit << '\n';
    ledger.elapsed += x.dt;
    ledger.out.flush();
    if (!ledger.out)
        throw std::runtime_error("cannot write energy_budget_field.csv");
}

} // namespace PIC
