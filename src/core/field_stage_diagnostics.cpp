#include "core/field_stage_diagnostics.h"
#include "core/field_solver.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>

namespace PIC {
namespace {

// One trace per process, reset by native_field_diagnostics_begin. The window
// [lo, hi] is the box of cells written to each stage file.
struct TraceState
{
    bool               enabled  = false;
    int                min_step = 0;
    int                max_step = 3;
    int                stride   = 1;
    int                step     = -1; // step whose pieces are being counted
    int                piece    = 0;
    double             elapsed  = 0.0; // field time already covered in that step
    int                serial   = 0;   // running number of the stage files
    std::array<int, 3> lo{}, hi{};
    std::ofstream      index, norms;
};
TraceState trace;

// The column order of a stage file. value() and scale() index it by number,
// and schema.json lists the staggered offset of each column in the same order.
constexpr int         fields        = 20;
constexpr const char* names[fields] = {
    // clang-format off
    "NP",
    "UP_x", "UP_y", "UP_z",
    "UE_x", "UE_y", "UE_z",
    "E_x", "E_y", "E_z",
    "B_x", "B_y", "B_z",
    "delta_B_x", "delta_B_y", "delta_B_z",
    "curl_source_E_x", "curl_source_E_y", "curl_source_E_z",
    "held_cell",
    // clang-format on
};

int trace_integer(const char* name, int fallback, int minimum)
{
    const char* raw = std::getenv(name);
    if (!raw)
        return fallback;
    size_t used   = 0;
    int    result = 0;
    try {
        result = std::stoi(raw, &used);
    } catch (const std::exception&) {
        throw std::runtime_error(std::string(name) + " must be an integer");
    }
    if (used != std::string(raw).size() || result < minimum)
        throw std::runtime_error(std::string(name) + " is outside its diagnostic range");
    return result;
}

double component(const DblVector& value, int axis)
{
    return axis == 0 ? value.x : axis == 1 ? value.y : value.z;
}

size_t flat(const Grid& grid, int i, int j, int k)
{
    return (static_cast<size_t>(i) * grid.size_y() + j) * grid.size_z() + k;
}

// Field number f of cell (i,j,k), as listed in names. delta_B needs the B the
// increment started from; without it the column is NaN rather than zero.
double value(const Grid&                   grid,
             const Config::Parameters&     params,
             int                           i,
             int                           j,
             int                           k,
             int                           f,
             const std::vector<DblVector>* before,
             const std::vector<DblVector>* source)
{
    const Cell& c = grid(i, j, k);
    if (f == 0)
        return c.NP;
    if (f <= 3)
        return component(c.UP, f - 1);
    if (f <= 6)
        return component(c.UE, f - 4);
    if (f <= 9)
        return component(c.E, f - 7);
    if (f <= 12)
        return component(c.B, f - 10);
    if (f <= 15)
        return before ? component(c.B - (*before)[flat(grid, i, j, k)], f - 13)
                      : std::numeric_limits<double>::quiet_NaN();
    if (f <= 18)
        return component(source ? (*source)[flat(grid, i, j, k)] : c.E, f - 16);
    return field_is_held(c, params) ? 1.0 : 0.0;
}

// The unit that turns field f into the normalized columns of norms.tsv.
double scale(const Config::Parameters& p, int f)
{
    if (f == 0)
        return p.N_scale;
    if (f <= 6)
        return p.U_scale;
    if (f <= 9 || f >= 16)
        return p.E_scale;
    return p.B_scale;
}

} // namespace

void native_field_diagnostics_begin(const Grid& grid, const Config::Parameters& params)
{
    trace               = TraceState{};
    const char* setting = std::getenv("OPENPIC_NATIVE_STAGE_DIAGNOSTICS");
    if (!setting || std::string(setting) == "0")
        return;
    if (std::string(setting) != "1")
        throw std::runtime_error("OPENPIC_NATIVE_STAGE_DIAGNOSTICS must be 0 or 1");
    if (params.process_rank != 0 || params.process_num != 1)
        throw std::runtime_error("native field-stage diagnostics require a serial (non-MPI) run");
    const std::filesystem::path dir("native_field_stages");
    if (std::filesystem::exists(dir / "index.tsv"))
        throw std::runtime_error("native_field_stages/index.tsv already exists; use a new run directory");
    std::filesystem::create_directories(dir);
    trace.enabled       = true;
    trace.min_step      = trace_integer("OPENPIC_NATIVE_STAGE_MIN_STEP", 0, 0);
    trace.max_step      = trace_integer("OPENPIC_NATIVE_STAGE_MAX_STEP", 3, 0);
    trace.stride        = trace_integer("OPENPIC_NATIVE_STAGE_STRIDE", 1, 1);
    const int full_grid = trace_integer("OPENPIC_NATIVE_STAGE_FULL_GRID", 0, 0);
    if (trace.min_step > trace.max_step || full_grid > 1)
        throw std::runtime_error("invalid native field-stage step range or FULL_GRID (0/1)");
    const int sizes[3] = {static_cast<int>(grid.size_x()),
                          static_cast<int>(grid.size_y()),
                          static_cast<int>(grid.size_z())};
    // By default a 29 x 29 x 7 box around the domain centre: enough to see
    // grid-scale structure without writing the whole grid at every stage.
    for (int a = 0; a < 3; ++a) {
        const int half_width = a == 2 ? 3 : 14;
        trace.lo[a]          = std::max(1, (sizes[a] - 1) / 2 - half_width);
        trace.hi[a]          = std::min(sizes[a] - 2, (sizes[a] - 1) / 2 + half_width);
        if (full_grid) {
            trace.lo[a] = 0;
            trace.hi[a] = sizes[a] - 1;
        }
    }
    std::ofstream schema(dir / "schema.json");
    schema << std::setprecision(17)
           << "{\n\"schema\":1,\n\"dtype\":\"little-endian float64\",\n\"order\":\"i,j,k,field; field fastest\",\n"
           << "\"h\":" << params.h << ",\n\"tau\":" << params.tau << ",\n\"L_scale\":" << params.L_scale
           << ",\n\"N_scale\":" << params.N_scale << ",\n\"U_scale\":" << params.U_scale
           << ",\n\"E_scale\":" << params.E_scale << ",\n\"B_scale\":" << params.B_scale
           << ",\n\"min_step\":" << trace.min_step << ",\n\"max_step\":" << trace.max_step
           << ",\n\"stride\":" << trace.stride << ",\n\"lo\":[" << trace.lo[0] << ',' << trace.lo[1] << ','
           << trace.lo[2] << "],\n\"hi\":[" << trace.hi[0] << ',' << trace.hi[1] << ',' << trace.hi[2]
           << "],\n\"grid_shape\":[" << sizes[0] << ',' << sizes[1] << ',' << sizes[2] << "],\n\"fields\":[";
    for (int f = 0; f < fields; ++f)
        schema << (f ? "," : "") << '"' << names[f] << '"';
    schema << "],\n\"offsets\":[[0.5,0.5,0.5],[0,0.5,0.5],[0.5,0,0.5],[0.5,0.5,0],"
           << "[0,0.5,0.5],[0.5,0,0.5],[0.5,0.5,0],[0,0.5,0.5],[0.5,0,0.5],[0.5,0.5,0],"
           << "[0.5,0,0],[0,0.5,0],[0,0,0.5],[0.5,0,0],[0,0.5,0],[0,0,0.5],"
           << "[0,0.5,0.5],[0.5,0,0.5],[0.5,0.5,0],[0.5,0.5,0.5]],\n"
           << "\"notes\":\"Raw native values, no gather. delta_B is present only for euler/accepted records and references the named pre-increment/pre-piece B. Intermediate RK times are formal abscissae, not independent physical snapshots. HP_a=(2f-f_minus-f_plus)/4; 3D hp_rms averages squares over three axes. A high-pass proxy, not a mode-specific instability detector.\"\n}\n";
    trace.index.open(dir / "index.tsv");
    trace.norms.open(dir / "norms.tsv");
    trace.index << "serial\tstep\tpiece\tstage\tevent\ttime\trhs_time\tdt\tblend\tdelta_reference\tcurl_source\tfile\n"
                << std::setprecision(17);
    trace.norms << "serial\tfield\tcount\tmean\trms\tmax_abs\thp_rms\tnorm_rms\tnorm_hp_rms\n" << std::setprecision(17);
    if (!schema || !trace.index || !trace.norms)
        throw std::runtime_error("cannot open native field-stage trace outputs");
}

NativeFieldStage native_field_stage_at(const Config::Parameters& params, double time)
{
    NativeFieldStage result;
    result.step    = static_cast<int>(params.current_time_step);
    result.enabled = trace.enabled && result.step >= trace.min_step && result.step <= trace.max_step
                     && (result.step - trace.min_step) % trace.stride == 0;
    result.time = result.rhs_time = time;
    return result;
}

// A field-integration piece covers dt_fraction of half an ion step. Pieces of
// one step are numbered from zero and timed from the start of that step.
NativeFieldStage native_field_stage_piece(const Config::Parameters& params, double dt_fraction)
{
    auto result = native_field_stage_at(params, 0.0);
    if (!result.enabled)
        return result;
    if (trace.step != result.step) {
        trace.step    = result.step;
        trace.piece   = 0;
        trace.elapsed = 0.0;
    }
    result.piece = trace.piece++;
    result.dt    = 0.5 * params.tau * dt_fraction;
    result.time = result.rhs_time = (result.step - 1) * params.tau + trace.elapsed;
    trace.elapsed += result.dt;
    return result;
}

void native_field_stage_record(const Grid&                   grid,
                               const Config::Parameters&     params,
                               const NativeFieldStage&       stage,
                               const char*                   event,
                               const std::vector<DblVector>* before_B,
                               const std::vector<DblVector>* curl_source_E)
{
    if (!stage.enabled)
        return;
    if ((before_B && before_B->size() != grid.raw_size()) || (curl_source_E && curl_source_E->size() != grid.raw_size()))
        throw std::runtime_error("native field-stage source size mismatch");
    const int         serial   = trace.serial++;
    const std::string filename = "stage_" + std::to_string(serial) + ".bin";
    std::ofstream     out(std::filesystem::path("native_field_stages") / filename, std::ios::binary);
    static_assert(sizeof(double) == 8, "native trace requires binary64");
    std::array<double, fields> row;
    for (int i = trace.lo[0]; i <= trace.hi[0]; ++i)
        for (int j = trace.lo[1]; j <= trace.hi[1]; ++j)
            for (int k = trace.lo[2]; k <= trace.hi[2]; ++k) {
                for (int f = 0; f < fields; ++f)
                    row[f] = value(grid, params, i, j, k, f, before_B, curl_source_E);
                out.write(reinterpret_cast<const char*>(row.data()), sizeof(row));
            }
    if (!out)
        throw std::runtime_error("cannot write native field-stage array");
    trace.index << serial << '\t' << stage.step << '\t' << stage.piece << '\t' << stage.stage << '\t' << event << '\t'
                << stage.time << '\t' << stage.rhs_time << '\t' << stage.dt << '\t' << stage.blend << '\t'
                << (before_B ? (std::string(event) == "accepted" ? "piece_start" : "before_euler") : "none") << '\t'
                << (curl_source_E ? "production_filtered_copy" : "raw_E") << '\t' << filename << '\n';
    // Norms skip a three-cell margin, so that the high-pass stencil and the
    // boundary hooks' ghost layers stay out of them. held_cell is not normed.
    const int nx = static_cast<int>(grid.size_x()) - 3, ny = static_cast<int>(grid.size_y()) - 3,
              nz = static_cast<int>(grid.size_z()) - 3;
    for (int f = 0; f < fields - 1; ++f) {
        if (f >= 13 && f <= 15 && !before_B)
            continue;
        double    sum = 0.0, sq = 0.0, peak = 0.0, hp = 0.0;
        long long count = 0;
#pragma omp parallel for collapse(3) reduction(+ : sum, sq, hp, count) reduction(max : peak)
        for (int i = 3; i < nx; ++i)
            for (int j = 3; j < ny; ++j)
                for (int k = 3; k < nz; ++k) {
                    // HP_a = (2f - f_minus - f_plus)/4 along each axis: zero for a
                    // linear profile, f itself for a checkerboard.
                    const double v  = value(grid, params, i, j, k, f, before_B, curl_source_E);
                    const double hx = (2 * v - value(grid, params, i - 1, j, k, f, before_B, curl_source_E)
                                       - value(grid, params, i + 1, j, k, f, before_B, curl_source_E))
                                      * 0.25;
                    const double hy = (2 * v - value(grid, params, i, j - 1, k, f, before_B, curl_source_E)
                                       - value(grid, params, i, j + 1, k, f, before_B, curl_source_E))
                                      * 0.25;
                    const double hz = (2 * v - value(grid, params, i, j, k - 1, f, before_B, curl_source_E)
                                       - value(grid, params, i, j, k + 1, f, before_B, curl_source_E))
                                      * 0.25;
                    sum += v;
                    sq += v * v;
                    peak = std::max(peak, std::abs(v));
                    hp += hx * hx + hy * hy + hz * hz;
                    ++count;
                }
        const double rms = std::sqrt(sq / count), hprms = std::sqrt(hp / (3 * count)), unit = scale(params, f);
        trace.norms << serial << '\t' << names[f] << '\t' << count << '\t' << sum / count << '\t' << rms << '\t' << peak
                    << '\t' << hprms << '\t' << rms / unit << '\t' << hprms / unit << '\n';
    }
    trace.index.flush();
    trace.norms.flush();
    if (!trace.index || !trace.norms)
        throw std::runtime_error("cannot write native field-stage metadata");
}

} // namespace PIC
