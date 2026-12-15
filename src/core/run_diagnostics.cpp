#include "core/run_diagnostics.h"
#include "config/config.h"
#include "core/field_solver.h"
#include "io/binary_io.h"
#include "io/io_utilities.h"
#include "mpi/mpi_runtime.h"
#include "util/cache_line.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

#include <fmt/core.h>
#include <omp.h>

namespace PIC {

namespace {

// The margin is whistler_tau_limit / tau_field in one cell; below 1 the field
// step is past the local limit there. A run does not fail where the margin is
// thin but later, in a particle crossing a cell whose field has been growing
// for tens of steps, so the margin names the cause while it is still a margin.
//
// Held cells (field_is_held) are counted, not scanned: their B cannot move, and
// their NP is the floor constant, so they would win the minimum on every step.
// A growing held count beside a collapsing margin says the field is driven at
// the rim of the frozen region, not that the step is too long.
//
// The peak |B| cell is carried too: the margin is n/B up to constants, so a
// dense cell can hold a comfortable margin at a field far above anything
// physical (case 12 of 07_ZAKHAROV_COLLIMATED_FLOWS died on 2026-08-26 of such
// a cell while the floor cells looked flat).
struct CellMargin
{
    double  value = std::numeric_limits<double>::infinity();
    index_t i     = 0;
    index_t j     = 0;
    index_t k     = 0;
    double  NP    = 0.0;
    double  B     = 0.0;
};

struct MarginReport
{
    CellMargin worst;
    CellMargin peak;
    index_t    held = 0;
};

CellMargin cell_whistler_margin(const Cell& cell, index_t i, index_t j, index_t k)
{
    CellMargin margin;
    margin.i     = i;
    margin.j     = j;
    margin.k     = k;
    margin.NP    = cell.NP;
    margin.B     = cell.B.abs();
    margin.value = whistler_tau_limit(margin.NP, margin.B, Config::parameters()) / Config::tau_field();
    return margin;
}

// The layer from 1 to size-2, as in set_threshold: the outer layer holds the
// boundary condition's density and never gets a floored flag, so an empty one
// would take the minimum on every step (docs/audits/Code_Audit_2026-09-05.md, 3).
MarginReport worst_whistler_margin(const Grid& grid)
{
    // A report is 104 bytes, so neighbouring threads would share a line, and
    // the held count is bumped per cell.
    std::vector<PerThread<MarginReport>> by_thread(static_cast<size_t>(omp_get_max_threads()));
    const Config::Parameters&            params = Config::parameters();

    const index_t nx = grid.size_x() - 1;
    const index_t ny = grid.size_y() - 1;
    const index_t nz = grid.size_z() - 1;

#pragma omp parallel for
    for (index_t i = 1; i < nx; ++i) {
        MarginReport& mine = by_thread[static_cast<size_t>(omp_get_thread_num())].value;
        for (index_t j = 1; j < ny; ++j)
            for (index_t k = 1; k < nz; ++k) {
                const Cell& cell = grid.at(i, j, k);
                if (field_is_held(cell, params)) {
                    ++mine.held;
                    continue;
                }
                const CellMargin margin = cell_whistler_margin(cell, i, j, k);
                if (margin.value < mine.worst.value)
                    mine.worst = margin;
                if (margin.B > mine.peak.B)
                    mine.peak = margin;
            }
    }

    MarginReport report;
    for (const PerThread<MarginReport>& slot : by_thread) {
        const MarginReport& candidate = slot.value;
        report.held += candidate.held;
        if (candidate.worst.value < report.worst.value)
            report.worst = candidate.worst;
        if (candidate.peak.B > report.peak.B)
            report.peak = candidate.peak;
    }
    return report;
}

CellMargin window_margin{};
CellMargin window_peak{};
index_t    window_margin_first_step = 0;
bool       margin_below_one_seen    = false;

void write_whistler_margin_row(const MarginReport& report)
{
    FILE* f = fopen("whistler_margin.txt", "a");
    if (!f)
        return;

    fseek(f, 0, SEEK_END);
    if (ftell(f) == 0)
        fputs("step\tt\tmargin\tNP\tB\ti\tj\tk\theld\tBmax\tBmax_margin\tBmax_NP\tBmax_i\tBmax_j\tBmax_k\n", f);

    // The normalized time of energy.txt and energy_kin.txt, so all three join on it.
    const double T_scale = Config::parameters().T_scale;
    const double t_norm =
        T_scale > 0.0 ? static_cast<double>(Config::current_time_step()) * Config::tau() / T_scale : 0.0;

    const CellMargin& margin = report.worst;
    const CellMargin& peak   = report.peak;
    fprintf(f,
            "%lld\t%e\t%e\t%e\t%e\t%lld\t%lld\t%lld\t%lld\t%e\t%e\t%e\t%lld\t%lld\t%lld\n",
            static_cast<long long>(Config::current_time_step()),
            t_norm,
            margin.value,
            margin.NP,
            margin.B,
            static_cast<long long>(margin.i),
            static_cast<long long>(margin.j),
            static_cast<long long>(margin.k),
            static_cast<long long>(report.held),
            peak.B,
            peak.value,
            peak.NP,
            static_cast<long long>(peak.i),
            static_cast<long long>(peak.j),
            static_cast<long long>(peak.k));
    fclose(f);
}

bool cell_is_finite(const Cell& c)
{
    return std::isfinite(c.NP) && std::isfinite(c.Te) && std::isfinite(c.eta) && is_finite(c.E) && is_finite(c.B)
           && is_finite(c.UE) && is_finite(c.UP);
}

} // namespace

void save_whistler_window(std::ostream& out)
{
    BinaryIO::write_pod(out, window_margin);
    BinaryIO::write_pod(out, window_peak);
    BinaryIO::write_pod<std::uint64_t>(out, window_margin_first_step);
    BinaryIO::write_pod<std::uint8_t>(out, margin_below_one_seen ? 1 : 0);
}

void load_whistler_window(std::istream& in)
{
    BinaryIO::read_pod(in, window_margin);
    BinaryIO::read_pod(in, window_peak);
    window_margin_first_step = static_cast<index_t>(BinaryIO::read_pod<std::uint64_t>(in));
    margin_below_one_seen    = BinaryIO::read_pod<std::uint8_t>(in) != 0;
}

void report_whistler_margin(const Grid& grid)
{
    if (!Mpi::is_root())
        return;

    const MarginReport report = worst_whistler_margin(grid);
    const CellMargin&  margin = report.worst;
    write_whistler_margin_row(report);

    if (window_margin_first_step == 0) {
        window_margin_first_step = Config::current_time_step();
        window_margin            = margin;
        window_peak              = report.peak;
    } else {
        if (margin.value < window_margin.value)
            window_margin = margin;
        if (report.peak.B > window_peak.B)
            window_peak = report.peak;
    }

    // The crossing is worth interrupting for once, on the step it happens;
    // the window summary waits for the save step.
    if (!margin_below_one_seen && margin.value < 1.0) {
        margin_below_one_seen = true;
        Config::logger() << "WARNING: step " << Config::current_time_step() << ": whistler margin " << margin.value
                         << " at cell (" << margin.i << ", " << margin.j << ", " << margin.k << "), NP = " << margin.NP
                         << ", |B| = " << margin.B << ", cells held = " << report.held
                         << " -- the field step is past the local stability limit here. A shorter field step is the"
                            " remedy only if the margin was falling steadily; if it collapsed within a few steps"
                            " while the held count grew, the field is being driven at the rim of the frozen"
                            " region and shortening the step will not move the failure.\n";
    }

    if (!Config::is_on_save_step())
        return;

    Config::logger() << "steps " << window_margin_first_step << "-" << Config::current_time_step()
                     << ": whistler margin >= " << window_margin.value << ", worst at cell (" << window_margin.i << ", "
                     << window_margin.j << ", " << window_margin.k << "); peak |B| = " << window_peak.B << " at cell ("
                     << window_peak.i << ", " << window_peak.j << ", " << window_peak.k
                     << "), NP there = " << window_peak.NP << "; " << report.held << " cells held, field frozen there\n";

    window_margin_first_step = 0;
}

// Every cell, on save steps: one non-finite cell invalidates the run, and the
// sweep is negligible next to the output written on the same step.
void check_grid_finite(const Grid& grid)
{
    const index_t nx = grid.size_x();
    const index_t ny = grid.size_y();
    const index_t nz = grid.size_z();

    long long bad_count = 0;
#pragma omp parallel for collapse(3) reduction(+ : bad_count)
    for (index_t i = 0; i < nx; ++i)
        for (index_t j = 0; j < ny; ++j)
            for (index_t k = 0; k < nz; ++k)
                if (!cell_is_finite(grid(i, j, k)))
                    ++bad_count;

    if (bad_count == 0)
        return;

    // Serial rescan to name the first offenders; only reached on a fatal error.
    constexpr long long max_report = 8;
    long long           reported   = 0;
    for (index_t i = 0; i < nx && reported < max_report; ++i)
        for (index_t j = 0; j < ny && reported < max_report; ++j)
            for (index_t k = 0; k < nz && reported < max_report; ++k) {
                const Cell& c = grid(i, j, k);
                if (cell_is_finite(c))
                    continue;
                ++reported;
                log(fmt::format("Non-finite cell ({}, {}, {}): NP={} Te={} eta={} E=({}, {}, {}) "
                                "B=({}, {}, {}) UE=({}, {}, {}) UP=({}, {}, {})",
                                i,
                                j,
                                k,
                                c.NP,
                                c.Te,
                                c.eta,
                                c.E.x,
                                c.E.y,
                                c.E.z,
                                c.B.x,
                                c.B.y,
                                c.B.z,
                                c.UE.x,
                                c.UE.y,
                                c.UE.z,
                                c.UP.x,
                                c.UP.y,
                                c.UP.z),
                    true);
            }

    throw std::domain_error(fmt::format("{} non-finite grid cell(s) detected at step {} (first {} logged).",
                                        bad_count,
                                        Config::current_time_step(),
                                        std::min(bad_count, max_report)));
}

} // namespace PIC
