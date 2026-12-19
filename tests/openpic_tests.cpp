#include "config/config.h"
#include "config/constants.h"
#include "config/diagnostics.h"
#include "core/gather_scatter.h"
#include "core/check_particle.h"
#include "core/electron_model.h"
#include "core/field_solver.h"
#include "core/magnetic_diagnostics.h"
#include "core/ohm_edge_adjoint.h"
#include "core/filters.h"
#include "core/grid_moments.h"
#include "core/particle_mass_coupling.h"
#include "core/solver_workspace.h"
#include "grid/boundary_sync.h"
#include "grid/grid.h"
#include "io/checkpoint.h"
#include "io/io_utilities.h"
#include "io/save_grid.h"
#include "core/heat_solver.h"
#include "mpi/mpi_runtime.h"
#include "particles/marker_particles.h"
#include "particles/particle_groups.h"
#include "particles/particle_placement.h"
#include "particles/particles.h"
#include "core/simulate.h"
#include "lua/bind_to_lua.h"
#include "lua/call_lua_function.h"
#include "lua/use_lua.h"
#include "util/utility.h"
#include "util/cache_line.h"
#include "pocketfft_hdronly.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <array>
#include <csignal>
#include <complex>
#include <cstdint>
#include <cstring>
#include <deque>
#include <exception>
#include <functional>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <omp.h>

namespace {

int g_failures = 0;

void expect_true(const std::string& name, bool condition);
// Defined with the audit checks below, where it was first needed; declared here
// because a check anywhere in the file may want to print what it measured.
void report_measured(const std::string& name, double measured, const char* against, double reference);

class ScopedTemporaryDirectory
{
  public:
    explicit ScopedTemporaryDirectory(const std::string& tag)
        : original_path_(std::filesystem::current_path())
        , initial_failures_(g_failures)
    {
        const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
        const auto root  = std::filesystem::temp_directory_path();

        for (int attempt = 0; attempt < 100; ++attempt) {
            std::error_code ec;
            const auto candidate = root / ("openpic_tests_" + tag + "_" + std::to_string(stamp) + "_"
                                           + std::to_string(attempt));
            if (std::filesystem::create_directory(candidate, ec)) {
                path_ = candidate;
                std::filesystem::current_path(path_);
                return;
            }
            if (ec)
                throw std::runtime_error("Cannot create temporary test directory: " + ec.message());
        }

        throw std::runtime_error("Cannot allocate a unique temporary test directory");
    }

    ~ScopedTemporaryDirectory()
    {
        const bool failed = std::uncaught_exceptions() > 0 || g_failures > initial_failures_;
        if (failed && !path_.empty()) {
            // Production movers report their concrete error in a per-thread
            // file and throw a summary. Keep the failed fixture and include
            // those files before unwinding discards the only useful evidence.
            std::cerr << "Failed test artifacts retained at " << path_.string() << '\n';
            std::error_code scan_error;
            for (const auto& entry : std::filesystem::directory_iterator(path_, scan_error)) {
                const std::string name = entry.path().filename().string();
                if (name.find("opic_thread_") == 0 && name.find("_err.log") != std::string::npos) {
                    std::ifstream input(entry.path());
                    std::cerr << name << ":\n" << input.rdbuf();
                }
            }
        }
        std::error_code ec;
        std::filesystem::current_path(original_path_, ec);
        ec.clear();
        if (!path_.empty() && !failed)
            std::filesystem::remove_all(path_, ec);
    }

    ScopedTemporaryDirectory(const ScopedTemporaryDirectory&)            = delete;
    ScopedTemporaryDirectory& operator=(const ScopedTemporaryDirectory&) = delete;

  private:
    std::filesystem::path original_path_;
    std::filesystem::path path_;
    int initial_failures_;
};

std::vector<std::string> split_tab_line(std::string line)
{
    if (!line.empty() && line.back() == '\r')
        line.pop_back();

    std::vector<std::string> fields;
    std::istringstream       input(line);
    std::string              field;
    while (std::getline(input, field, '\t'))
        fields.push_back(field);
    return fields;
}

size_t find_column(const std::vector<std::string>& columns, const std::string& name)
{
    for (size_t i = 0; i < columns.size(); ++i)
        if (columns[i] == name)
            return i;
    throw std::runtime_error("Missing column '" + name + "' in saved grid");
}

struct SavedGroupMoments
{
    double x;
    double y;
    double z;
    double np;
    double up;
    double upx;
    double upy;
    double upz;
};

std::vector<SavedGroupMoments> read_saved_group_moments(const std::filesystem::path& path)
{
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("Cannot read saved group grid: " + path.string());

    std::string header_line;
    if (!std::getline(input, header_line))
        throw std::runtime_error("Saved group grid has no header: " + path.string());

    const auto columns = split_tab_line(header_line);
    const auto ix      = find_column(columns, "X");
    const auto iy      = find_column(columns, "Y");
    const auto iz      = find_column(columns, "Z");
    const auto inp     = find_column(columns, "NP");
    const auto iup     = find_column(columns, "UP");
    const auto iupx    = find_column(columns, "UPx");
    const auto iupy    = find_column(columns, "UPy");
    const auto iupz    = find_column(columns, "UPz");
    const size_t last_required = std::max({ix, iy, iz, inp, iup, iupx, iupy, iupz});

    std::vector<SavedGroupMoments> rows;
    std::string                    line;
    while (std::getline(input, line)) {
        if (line.empty())
            continue;
        const auto fields = split_tab_line(line);
        if (fields.size() <= last_required)
            throw std::runtime_error("Malformed row in saved group grid: " + path.string());
        rows.push_back({std::stod(fields[ix]),
                        std::stod(fields[iy]),
                        std::stod(fields[iz]),
                        std::stod(fields[inp]),
                        std::stod(fields[iup]),
                        std::stod(fields[iupx]),
                        std::stod(fields[iupy]),
                        std::stod(fields[iupz])});
    }
    return rows;
}

struct SavedEnergyRow
{
    long long step;
    double    time;
    double    energy;
};

SavedEnergyRow read_single_group_energy(const std::filesystem::path& path, const std::string& group_name)
{
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("Cannot read kinetic-energy diagnostic: " + path.string());

    std::string header_line;
    std::string data_line;
    if (!std::getline(input, header_line) || !std::getline(input, data_line))
        throw std::runtime_error("Incomplete kinetic-energy diagnostic: " + path.string());

    const auto header = split_tab_line(header_line);
    if (header.size() != 3 || header[0] != "step" || header[1] != "t" || header[2] != "W_" + group_name)
        throw std::runtime_error("Unexpected kinetic-energy header: " + header_line);

    SavedEnergyRow row{};
    std::istringstream values(data_line);
    if (!(values >> row.step >> row.time >> row.energy))
        throw std::runtime_error("Malformed kinetic-energy row: " + data_line);

    std::string extra_line;
    while (std::getline(input, extra_line))
        if (!extra_line.empty())
            throw std::runtime_error("Kinetic-energy diagnostic contains more than one data row");

    return row;
}

double sum_density_np(const std::vector<PIC::DensityGrid>& grids)
{
    double total = 0.0;
    for (const auto& grid : grids)
        for (size_t i = 0; i < grid.raw_size(); ++i)
            total += grid.raw_get(i).NP;
    return total;
}

double sum_density_np_x_layer(const std::vector<PIC::DensityGrid>& grids, index_t x)
{
    double total = 0.0;
    for (const auto& grid : grids)
        for (index_t y = 0; y < grid.size_y(); ++y)
            for (index_t z = 0; z < grid.size_z(); ++z)
                total += grid(x, y, z).NP;
    return total;
}

void expect_near(const std::string& name, double actual, double expected, double abs_tol, double rel_tol = 0.0)
{
    const double scale = std::max(std::fabs(expected), 1.0);
    const double tol   = std::max(abs_tol, rel_tol * scale);
    if (std::fabs(actual - expected) > tol) {
        std::cerr << "FAIL " << name << ": actual=" << actual << " expected=" << expected << " tol=" << tol << "\n";
        ++g_failures;
    }
}

void expect_vector_near(const std::string& name,
                        const DblVector&  actual,
                        const DblVector&  expected,
                        double            abs_tol,
                        double            rel_tol = 0.0)
{
    expect_near(name + ".x", actual.x, expected.x, abs_tol, rel_tol);
    expect_near(name + ".y", actual.y, expected.y, abs_tol, rel_tol);
    expect_near(name + ".z", actual.z, expected.z, abs_tol, rel_tol);
}

int reset_single_ion_group()
{
    ParticleGroups groups;
    groups.clear();
    groups.create_group("ion", 1.0, 1.0, PIC::no_diag);
    return ParticleGroups::get_id_by_name("ion");
}

void reset_test_config(double h, double tau)
{
    // Config is a process-wide singleton: rebuild it from defaults so a field
    // forgotten here cannot leak from the previous test.
    PIC::Config::parameters()     = PIC::Config::Parameters();
    PIC::Config::parameters().h   = h;
    PIC::Config::parameters().tau = tau;
}

Grid make_uniform_grid(const DblVector& e, const DblVector& b)
{
    Grid grid(8, 8, 8, PIC::Config::h());
    for (index_t i = 0; i < grid.size_x(); ++i) {
        for (index_t j = 0; j < grid.size_y(); ++j) {
            for (index_t k = 0; k < grid.size_z(); ++k) {
                grid(i, j, k).E = e;
                grid(i, j, k).B = b;
            }
        }
    }
    return grid;
}

void test_Boris_uniform_e()
{
    reset_test_config(1.0, 1.0e-15);
    const int group_id = reset_single_ion_group();

    const DblVector e(0.75, -0.25, 0.5);
    const DblVector b(0.0, 0.0, 0.0);
    const Grid grid = make_uniform_grid(e, b);

    const DblVector v0(1.0e5, -2.0e5, 3.0e5);
    Particle particle(group_id, DblVector(3.25, 3.35, 3.45), v0, 1.0);

    PIC::push_particle_Boris(grid, particle);

    const double qm = PIC::Constants::e_mp();
    const DblVector expected = v0 + PIC::Config::tau() * qm * e;
    expect_vector_near("Boris_uniform_e.velocity", particle.v, expected, 1.0e-9, 1.0e-14);
}

void test_Boris_uniform_b_preserves_speed()
{
    reset_test_config(1.0, 1.0e-12);
    const int group_id = reset_single_ion_group();

    const DblVector e(0.0, 0.0, 0.0);
    const DblVector b(0.0, 0.0, 100.0);
    const Grid grid = make_uniform_grid(e, b);

    Particle particle(group_id, DblVector(3.25, 3.35, 3.45), DblVector(1.0e5, 2.0e5, -0.5e5), 1.0);
    const double speed0 = particle.v.get_len();

    for (int i = 0; i < 1000; ++i) {
        PIC::push_particle_Boris(grid, particle);
    }

    expect_near("Boris_uniform_b.speed", particle.v.get_len(), speed0, 1.0e-7, 1.0e-12);
}

void test_cic_scatter_weight_sum()
{
    reset_test_config(1.0, 1.0e-12);
    const int group_id = reset_single_ion_group();

    const std::vector<DblVector> positions = {
        DblVector(3.5, 3.5, 3.5),
        DblVector(3.0, 3.5, 3.5),
        DblVector(3.23, 3.41, 3.67),
    };

    for (size_t case_idx = 0; case_idx < positions.size(); ++case_idx) {
        PIC::DensityGrid density_grid(8, 8, 8, PIC::Config::h());
        const DblVector  velocity(1.2, -0.4, 0.8);
        const double     ni = 2.5;
        const Particle   particle(group_id, positions[case_idx], velocity, ni);

        PIC::scatter_particle_snapshot(particle, density_grid);

        double    np_sum = 0.0;
        DblVector up_sum(0.0, 0.0, 0.0);
        DblVector up_np_sum(0.0, 0.0, 0.0);
        for (size_t i = 0; i < density_grid.raw_size(); ++i) {
            const Density& cell = density_grid.raw_get(i);
            np_sum += cell.NP;
            up_sum += cell.UP;
            up_np_sum += cell.UP_NP;
        }

        const std::string prefix = "cic_case_" + std::to_string(case_idx);
        expect_near(prefix + ".NP_sum", np_sum, ni, 1.0e-12, 1.0e-13);
        expect_vector_near(prefix + ".UP_sum", up_sum, ni * velocity, 1.0e-12, 1.0e-13);
        expect_vector_near(prefix + ".UP_NP_sum", up_np_sum, DblVector(ni, ni, ni), 1.0e-12, 1.0e-13);
    }
}

void test_ngp_staggered_gather_and_scatter()
{
    reset_test_config(1.0, 1.0e-12);
    PIC::Config::parameters().scatter_alg = PIC::ScatterAlg::NGP;
    const int group_id = reset_single_ion_group();

    Grid grid(8, 8, 8, 1.0);
    for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
            for (index_t k = 0; k < grid.size_z(); ++k) {
                const double code = 100.0 * i + 10.0 * j + k;
                grid(i, j, k).NP = code;
                grid(i, j, k).E  = DblVector(code, code, code);
                grid(i, j, k).B  = DblVector(code, code, code);
            }

    // The deliberately asymmetric z coordinate makes the nearest integer
    // lattice point differ from the nearest half-integer lattice point.
    const DblVector p(3.23, 3.41, 3.67);
    DblVector       gathered;

    PIC::gather_face(grid, p, &Cell::E, gathered);
    expect_vector_near("ngp_gather.face", gathered, DblVector(333.0, 333.0, 334.0), 0.0);

    PIC::gather_edge(grid, p, &Cell::B, gathered);
    expect_vector_near("ngp_gather.edge", gathered, DblVector(334.0, 334.0, 333.0), 0.0);

    expect_near("ngp_gather.center", PIC::gather_center(grid, p, &Cell::NP), 333.0, 0.0);

    const DblVector velocity(1.2, -0.4, 0.8);
    const double    ni = 2.5;
    const Particle  particle(group_id, p, velocity, ni);
    PIC::DensityGrid density_grid(8, 8, 8, 1.0);
    PIC::scatter_particle_snapshot(particle, density_grid);

    expect_near("ngp_scatter.NP", density_grid(3, 3, 3).NP, ni, 0.0);
    expect_near("ngp_scatter.UPx", density_grid(3, 3, 3).UP.x, ni * velocity.x, 0.0);
    expect_near("ngp_scatter.UPy", density_grid(3, 3, 3).UP.y, ni * velocity.y, 0.0);
    expect_near("ngp_scatter.UPz", density_grid(3, 3, 4).UP.z, ni * velocity.z, 0.0);
    expect_near("ngp_scatter.UP_NPx", density_grid(3, 3, 3).UP_NP.x, ni, 0.0);
    expect_near("ngp_scatter.UP_NPy", density_grid(3, 3, 3).UP_NP.y, ni, 0.0);
    expect_near("ngp_scatter.UP_NPz", density_grid(3, 3, 4).UP_NP.z, ni, 0.0);

    double    np_sum = 0.0;
    DblVector up_sum(0.0, 0.0, 0.0);
    DblVector up_np_sum(0.0, 0.0, 0.0);
    for (size_t i = 0; i < density_grid.raw_size(); ++i) {
        const Density& node = density_grid.raw_get(i);
        np_sum += node.NP;
        up_sum += node.UP;
        up_np_sum += node.UP_NP;
    }
    expect_near("ngp_scatter.NP_sum", np_sum, ni, 0.0);
    expect_vector_near("ngp_scatter.UP_sum", up_sum, ni * velocity, 0.0);
    expect_vector_near("ngp_scatter.UP_NP_sum", up_np_sum, DblVector(ni, ni, ni), 0.0);
}

void test_tsc_staggered_gather_and_scatter()
{
    reset_test_config(1.0, 1.0e-12);
    PIC::Config::parameters().scatter_alg = PIC::ScatterAlg::TSC;
    const int group_id = reset_single_ion_group();

    const DblVector field_value(2.0, -3.0, 4.0);
    Grid            grid(8, 8, 8, 1.0);
    for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
            for (index_t k = 0; k < grid.size_z(); ++k) {
                grid(i, j, k).NP = 7.0;
                grid(i, j, k).E  = field_value;
                grid(i, j, k).B  = field_value;
            }

    const DblVector p(3.23, 3.41, 3.67);
    DblVector       gathered;
    PIC::gather_face(grid, p, &Cell::E, gathered);
    expect_vector_near("tsc_gather.face", gathered, field_value, 1.0e-12, 1.0e-13);
    PIC::gather_edge(grid, p, &Cell::B, gathered);
    expect_vector_near("tsc_gather.edge", gathered, field_value, 1.0e-12, 1.0e-13);
    expect_near("tsc_gather.center", PIC::gather_center(grid, p, &Cell::NP), 7.0, 1.0e-12, 1.0e-13);

    const DblVector velocity(1.2, -0.4, 0.8);
    const double    ni = 2.5;
    const Particle  particle(group_id, p, velocity, ni);
    PIC::DensityGrid density_grid(8, 8, 8, 1.0);
    PIC::scatter_particle_snapshot(particle, density_grid);

    double    np_sum = 0.0;
    DblVector up_sum(0.0, 0.0, 0.0);
    DblVector up_np_sum(0.0, 0.0, 0.0);
    int       np_nodes = 0;
    for (size_t i = 0; i < density_grid.raw_size(); ++i) {
        const Density& node = density_grid.raw_get(i);
        np_sum += node.NP;
        up_sum += node.UP;
        up_np_sum += node.UP_NP;
        if (node.NP > 0.0)
            ++np_nodes;
    }
    expect_near("tsc_scatter.NP_sum", np_sum, ni, 1.0e-12, 1.0e-13);
    expect_vector_near("tsc_scatter.UP_sum", up_sum, ni * velocity, 1.0e-12, 1.0e-13);
    expect_vector_near("tsc_scatter.UP_NP_sum", up_np_sum, DblVector(ni, ni, ni), 1.0e-12, 1.0e-13);
    expect_true("tsc_scatter.27_density_nodes", np_nodes == 27);

    // Discrete adjoint check: depositing a particle moment and taking its dot
    // product with an arbitrary grid field must equal gathering that field to
    // the particle and multiplying by the same particle moment.
    Grid adjoint_grid(8, 8, 8, 1.0);
    for (index_t i = 0; i < adjoint_grid.size_x(); ++i)
        for (index_t j = 0; j < adjoint_grid.size_y(); ++j)
            for (index_t k = 0; k < adjoint_grid.size_z(); ++k) {
                const double code = 0.7 * i - 0.2 * j + 0.13 * k + 0.01 * i * j;
                adjoint_grid(i, j, k).NP = code;
                adjoint_grid(i, j, k).E = DblVector(code + 1.0, 2.0 * code - 0.5, -0.3 * code + 0.2);
            }
    DblVector gathered_e;
    PIC::gather_face(adjoint_grid, p, &Cell::E, gathered_e);
    const double gathered_np = PIC::gather_center(adjoint_grid, p, &Cell::NP);
    double       np_dot = 0.0;
    DblVector    up_dot(0.0, 0.0, 0.0);
    for (size_t i = 0; i < density_grid.raw_size(); ++i) {
        const Density& deposited = density_grid.raw_get(i);
        const Cell&    field = adjoint_grid.raw_get(i);
        np_dot += deposited.NP * field.NP;
        up_dot.x += deposited.UP.x * field.E.x;
        up_dot.y += deposited.UP.y * field.E.y;
        up_dot.z += deposited.UP.z * field.E.z;
    }
    expect_near("tsc_adjoint.NP", np_dot, ni * gathered_np, 1.0e-12, 1.0e-13);
    expect_vector_near("tsc_adjoint.UP", up_dot,
                       DblVector(ni * velocity.x * gathered_e.x,
                                 ni * velocity.y * gathered_e.y,
                                 ni * velocity.z * gathered_e.z),
                       1.0e-12, 1.0e-13);
}

// What the grid holds in NP is the charge density, not the ion density.
//
// Deposition weights every ion by its charge number, and the division that
// follows it only turns accumulated weights into a per-volume quantity. So a
// background of doubly charged ions at ion density n fills the cells with 2n,
// and every number the script layer compares against a cell -- the density the
// boundary layers are written with, the floor, the scale the dumps divide by --
// has to carry the same charge number. Until 2026-09-07 all three took the ion
// density, which for such a background left a step of exactly Z at the wall.
//
// The lattice is one macroparticle per cell placed on the cell centre, where
// the interpolation weight is one and the deposited amount is therefore exact
// rather than merely close.
void test_deposited_density_carries_the_ion_charge()
{
    const double h = 1.0;
    reset_test_config(h, 1.0e-12);

    const double charge_number = 2.0;
    ParticleGroups groups;
    groups.clear();
    groups.create_group("ion", charge_number, 1.0, PIC::no_diag);
    const int group_id = ParticleGroups::get_id_by_name("ion");

    constexpr index_t n           = 8;
    const double      ion_density = 3.0;
    const double      cell_volume = h * h * h;

    PIC::DensityGrid density_grid(n, n, n, h);
    for (index_t i = 0; i < n; ++i)
        for (index_t j = 0; j < n; ++j)
            for (index_t k = 0; k < n; ++k) {
                const DblVector centre(((double)i + 0.5) * h, ((double)j + 0.5) * h, ((double)k + 0.5) * h);
                const Particle  particle(group_id, centre, DblVector(0.0, 0.0, 0.0), ion_density * cell_volume);
                PIC::scatter_particle_std(particle, density_grid, DblVector(0.0, 0.0, 0.0));
            }

    // The division the main loop performs after the sweep: accumulated weights
    // into a density. Nothing else stands between deposition and the cell the
    // script layer overwrites.
    const double deposited = density_grid(n / 2, n / 2, n / 2).NP / cell_volume;

    report_measured("deposition.density_is_the_charge_density", deposited,
                    "must be Z times the ion density", charge_number * ion_density);
    expect_near("deposition.density_is_the_charge_density", deposited, charge_number * ion_density, 1.0e-12,
                1.0e-12);
    // Control: the reading above would also hold for a code that ignored the
    // charge if the two densities happened to coincide.
    expect_true("deposition.charge_density_differs_from_the_ion_density",
                std::fabs(deposited - ion_density) > 1.0);
}

void test_pstd_plane_wave_Faraday_derivative()
{
    const double h   = 1.0;
    const double tau = 1.0e-13;
    reset_test_config(h, tau);

    constexpr index_t n = 8;
    Grid              grid(n, n, n, h);

    const int    mode = 1;
    const double ky   = 2.0 * PIC::Constants::pi() * mode / (n * h);
    expect_near("pstd_config.ctau_2", PIC::Config::ctau_2(), PIC::Constants::c() * tau * 0.5, 1.0e-18, 1.0e-14);

    for (index_t i = 0; i < n; ++i) {
        for (index_t j = 0; j < n; ++j) {
            for (index_t k = 0; k < n; ++k) {
                grid(i, j, k).E = DblVector(0.0, 0.0, std::sin(ky * (j + 0.5) * h));
                grid(i, j, k).B = DblVector(0.0, 0.0, 0.0);
            }
        }
    }

    PIC::SolverWorkspace pstd_workspace;
    PIC::calc_magnetic_field_pstd_half_time(grid, PIC::Config::parameters(), pstd_workspace);

    const double ctau_2 = PIC::Constants::c() * tau * 0.5;
    for (index_t i = 1; i < n - 1; ++i) {
        for (index_t j = 1; j < n - 1; ++j) {
            for (index_t k = 1; k < n - 1; ++k) {
                const double expected_bx = -ctau_2 * ky * std::cos(ky * j * h);
                const std::string prefix = "pstd_plane_wave.Bx_" + std::to_string(i) + "_" + std::to_string(j) + "_"
                                           + std::to_string(k);
                expect_near(prefix, grid(i, j, k).B.x, expected_bx, 1.0e-12, 1.0e-10);
                expect_near(prefix + ".By", grid(i, j, k).B.y, 0.0, 1.0e-12);
                expect_near(prefix + ".Bz", grid(i, j, k).B.z, 0.0, 1.0e-12);
            }
        }
    }

    // The compensated curl filter has its own production path in the PSTD
    // solver: unlike FDTD, it applies the filter by multiplying the Fourier
    // coefficients instead of calling build_curl_source.  Pin the complete
    // Faraday result here so the configuration flag cannot be logged as active
    // while that spectral path silently uses the uncompensated symbol.
    Grid compensated_grid(n, n, n, h);
    for (index_t i = 0; i < n; ++i)
        for (index_t j = 0; j < n; ++j)
            for (index_t k = 0; k < n; ++k) {
                compensated_grid(i, j, k).E =
                    DblVector(0.0, 0.0, std::sin(ky * (j + 0.5) * h));
                compensated_grid(i, j, k).B = DblVector(0.0, 0.0, 0.0);
            }

    auto& params                           = PIC::Config::parameters();
    params.curl_grid_filter_strength       = 1.0;
    params.curl_grid_filter_passes         = 1;
    params.curl_grid_filter_compensated    = true;
    PIC::calc_magnetic_field_pstd_half_time(compensated_grid, params, pstd_workspace);

    const double u                    = std::pow(std::sin(0.5 * ky * h), 2);
    const double compensated_response = 1.0 - u * u;
    for (index_t i = 1; i < n - 1; ++i)
        for (index_t j = 1; j < n - 1; ++j)
            for (index_t k = 1; k < n - 1; ++k) {
                const double expected_bx =
                    -ctau_2 * ky * compensated_response * std::cos(ky * j * h);
                const std::string prefix = "pstd_compensated_filter.Bx_"
                                           + std::to_string(i) + "_" + std::to_string(j)
                                           + "_" + std::to_string(k);
                expect_near(prefix, compensated_grid(i, j, k).B.x,
                            expected_bx, 1.0e-12, 1.0e-10);
                expect_near(prefix + ".By", compensated_grid(i, j, k).B.y, 0.0, 1.0e-12);
                expect_near(prefix + ".Bz", compensated_grid(i, j, k).B.z, 0.0, 1.0e-12);
            }

    params.curl_grid_filter_strength    = 0.0;
    params.curl_grid_filter_passes      = 1;
    params.curl_grid_filter_compensated = false;
}

// A body under the spectral solver.
//
// The difference curl leaves the field inside a held region where it was
// because the four faces around each of those edges carry no E. A transform has
// no such stencil: every mode of the box reaches every cell, so the increment it
// hands back inside a body is a sum over the whole domain. Until 2026-09-07 the
// apply loop added it, and an embedded body's own field drifted under the
// spectral solver while field_solver.h said no branch could move it.
//
// The block is 3x3x3 for the reason test_empty_cell_field_rule gives: only its
// innermost cell is enclosed on every side, which makes its B a statement about
// the rule and not about the stencil. The far cell is the control -- a solver
// that had simply stopped advancing anything would satisfy the first assertion.
void test_pstd_holds_the_field_in_a_body()
{
    const double h = 1.0;
    // tau such that c*tau/(2h) = 1, as in the difference-solver twin.
    const double tau = 2.0 * h / PIC::Constants::c();
    reset_test_config(h, tau);
    PIC::Config::Parameters& params = PIC::Config::parameters();
    params.magnetic_field_alg       = PIC::MagneticFieldAlg::PSTD;

    constexpr index_t n  = 12;
    constexpr index_t c0 = 6;

    std::mt19937                           gen(20260907u);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);

    Grid grid(n, n, n, h);
    for (size_t i = 0; i < grid.raw_size(); ++i) {
        Cell& cell = grid.raw_get(i);
        cell.NP    = 1.0;
        cell.eta   = 1.0e-3;
        cell.B     = DblVector(dist(gen), dist(gen), dist(gen));
    }

    for (index_t i = c0 - 1; i <= c0 + 1; ++i)
        for (index_t j = c0 - 1; j <= c0 + 1; ++j)
            for (index_t k = c0 - 1; k <= c0 + 1; ++k)
                grid(i, j, k).set_solid(true);

    const DblVector B_body_before = grid(c0, c0, c0).B;
    const DblVector B_far_before  = grid(2, 2, 2).B;

    // E comes from Ohm's law rather than from the test, so the zeros on the
    // body's faces are the ones the solver itself puts there.
    PIC::SolverWorkspace ws;
    PIC::calc_electrons_velocity(grid, params, ws);
    PIC::calc_electric_field(grid, params, ws, tau);
    PIC::calc_magnetic_field_pstd_half_time(grid, params, ws);

    expect_vector_near("pstd_held_field.body_interior_does_not_move", grid(c0, c0, c0).B, B_body_before, 0.0);

    const DblVector& B_far_after = grid(2, 2, 2).B;
    expect_true("pstd_held_field.plasma_far_from_the_body_still_moves",
                std::fabs(B_far_after.x - B_far_before.x) + std::fabs(B_far_after.y - B_far_before.y)
                        + std::fabs(B_far_after.z - B_far_before.z)
                    > 1.0e-12);

    params.magnetic_field_alg = PIC::MagneticFieldAlg::FDTD;
}

// Keep the configured historical whistler references in sync. The PSTD
// factor 4/pi^2 compares squared-wavevector envelopes; it is not a measured
// frequency ratio or a stability proof for the implemented mixed pair.
// Only Faraday is spectral, while Ampere remains Yee, so a uniform parallel
// 1-D Hall mode has omega proportional to k*K_Yee and Nyquist ratio pi/2.
void test_whistler_limit_follows_the_curl()
{
    reset_test_config(2.0, 1.0e-9);
    PIC::Config::Parameters& params = PIC::Config::parameters();

    const double NP = 3.0e12;
    const double B  = 250.0;

    params.magnetic_field_alg = PIC::MagneticFieldAlg::FDTD;
    const double fdtd         = PIC::whistler_tau_limit(NP, B, params);
    params.magnetic_field_alg = PIC::MagneticFieldAlg::PSTD;
    const double pstd         = PIC::whistler_tau_limit(NP, B, params);

    // The closed form the difference-solver value has to reproduce, written out
    // here so that editing the expression in the header fails the test rather
    // than redefining what it checks.
    const double expected_fdtd = 4.0 * params.h * params.h * NP * PIC::Constants::e()
                                 / (std::sqrt(3.0) * PIC::Constants::c() * B);
    // As a ratio, because the limit itself is of order a nanosecond and an
    // absolute tolerance on it would pass whatever the header computed.
    expect_near("whistler_limit.difference_solver_matches_the_documented_form", fdtd / expected_fdtd, 1.0, 1.0e-15);

    const double ratio    = fdtd / pstd;
    const double expected = PIC::Constants::pi() * PIC::Constants::pi() / 4.0;
    report_measured("whistler_limit.spectral_solver_is_tighter", ratio,
                    "configured conservative spectral-envelope ratio, pi^2/4", expected);
    expect_near("whistler_limit.spectral_solver_is_tighter", ratio, expected, 1.0e-18, 1.0e-14);

    // A cell with no field carries no whistler branch, and the margin built on
    // this must not divide by zero to find that out.
    expect_true("whistler_limit.unmagnetised_cell_has_no_limit", std::isinf(PIC::whistler_tau_limit(NP, 0.0, params)));

    params.magnetic_field_alg = PIC::MagneticFieldAlg::FDTD;
}

// The isotropic curl reshapes a finite-difference stencil, and the spectral
// solver has none to reshape: it differentiates with the exact wavenumber and
// the transverse smoothing has no counterpart there. A case asking for both
// used to be accepted, and the flag was then printed in the parameter log while
// the operator that ran knew nothing about it.
void test_config_refuses_the_isotropic_curl_under_pstd()
{
    reset_test_config(1.0, 1.0e-12);
    PIC::Config::Parameters& params = PIC::Config::parameters();

    // The fields is_valid() requires of any case at all, so that what the three
    // readings below differ by is the combination and nothing else.
    params.time_steps      = 1;
    params.save_time_steps = 1;
    params.grid_size_x     = 8;
    params.grid_size_y     = 8;
    params.grid_size_z     = 8;
    params.dens_cutoff     = 1.0;

    // A refusal explains itself on the error stream. The explanation is the
    // point of the guard and not of this test.
    std::ostringstream    sink;
    std::streambuf* const saved = std::cerr.rdbuf(sink.rdbuf());

    const bool plain              = params.is_valid();
    params.isotropic_curl_enabled = true;
    const bool isotropic_fdtd     = params.is_valid();
    params.magnetic_field_alg     = PIC::MagneticFieldAlg::PSTD;
    const bool isotropic_pstd     = params.is_valid();

    std::cerr.rdbuf(saved);

    expect_true("pstd_guard.a_case_asking_for_neither_is_accepted", plain);
    expect_true("pstd_guard.the_isotropic_curl_alone_is_accepted", isotropic_fdtd);
    expect_true("pstd_guard.the_isotropic_curl_under_pstd_is_refused", !isotropic_pstd);

    params.isotropic_curl_enabled = false;
    params.magnetic_field_alg     = PIC::MagneticFieldAlg::FDTD;
}

void test_field_time_integrator_configuration()
{
    reset_test_config(1.0, 1.0e-12);
    auto& params = PIC::Config::parameters();
    params.time_steps = 1;
    params.save_time_steps = 1;
    params.grid_size_x = params.grid_size_y = params.grid_size_z = 8;
    params.dens_cutoff = 1.0;
    expect_true("field_integrator.default_is_midpoint_predictor_corrector",
                params.field_time_integrator == PIC::FieldTimeIntegrator::MidpointPredictorCorrector);
    expect_true("field_integrator.baseline_is_valid", params.is_valid());
    params.field_time_integrator = PIC::FieldTimeIntegrator::SSPRK3;
    expect_true("field_integrator.ssprk3_is_valid", params.is_valid());
    params.field_time_integrator = static_cast<PIC::FieldTimeIntegrator>(99);
    std::ostringstream sink;
    std::streambuf* const saved = std::cerr.rdbuf(sink.rdbuf());
    const bool invalid_accepted = params.is_valid();
    std::cerr.rdbuf(saved);
    expect_true("field_integrator.unknown_value_is_refused", !invalid_accepted);

    // Use the actual binder and a configuration file, rather than creating a
    // parallel test-only enum table. Its default, assignment and setter all
    // reach the same C++ parameter. Output is confined to a temporary folder.
    params.field_time_integrator = PIC::FieldTimeIntegrator::MidpointPredictorCorrector;
    ScopedTemporaryDirectory directory("field_integrator_binding");
    {
        std::ofstream script("integrator.lua");
        script << "assert(pic_parameters.field_time_integrator == FieldTimeIntegrator.MidpointPredictorCorrector)\n"
                  "pic_parameters.field_time_integrator = FieldTimeIntegrator.SSPRK3\n"
                  "assert(pic_parameters.field_time_integrator == FieldTimeIntegrator.SSPRK3)\n"
                  "pic_config.set_field_time_integrator(FieldTimeIntegrator.MidpointPredictorCorrector)\n"
                  "assert(pic_parameters.field_time_integrator == FieldTimeIntegrator.MidpointPredictorCorrector)\n"
                  "pic_config.set_field_time_integrator(FieldTimeIntegrator.SSPRK3)\n";
    }
    sol::state lua;
    Grid grid(8,8,8,1.0);
    Particles particles;
    expect_true("field_integrator.lua_configuration_is_valid", bind_to_lua(lua, "integrator.lua", grid, particles));
    expect_true("field_integrator.lua_reaches_cpp", params.field_time_integrator == PIC::FieldTimeIntegrator::SSPRK3);
}

void test_hyper_energy_lua_is_read_only()
{
    reset_test_config(1.0, 1.0e-12);
    auto& params = PIC::Config::parameters();
    params.time_steps = params.save_time_steps = 1;
    params.grid_size_x = params.grid_size_y = params.grid_size_z = 8;
    params.dens_cutoff = 1.0;
    params.hyper_magnetic_energy_change = -2.5;

    ScopedTemporaryDirectory directory("hyper_energy_binding");
    {
        std::ofstream script("hyper_energy.lua");
        script << "assert(pic_parameters.hyper_magnetic_energy_change == -2.5)\n"
                  "local ok = pcall(function() pic_parameters.hyper_magnetic_energy_change = 10 end)\n"
                  "assert(not ok, 'the case must not overwrite the solver energy ledger')\n"
                  "assert(pic_parameters.hyper_magnetic_energy_change == -2.5)\n";
    }
    sol::state lua;
    Grid grid(8, 8, 8, 1.0);
    Particles particles;
    expect_true("hyper_energy.lua_binding_accepts_read_and_refuses_write",
                bind_to_lua(lua, "hyper_energy.lua", grid, particles));
    expect_true("hyper_energy.lua_write_left_cpp_unchanged", params.hyper_magnetic_energy_change == -2.5);
    params.hyper_magnetic_energy_change = 3.5;
    lua.script("assert(pic_parameters.hyper_magnetic_energy_change == 3.5)");
}

// AdjointA2 and the experimental Pair variants are removed from the release.
// Every way a case could still ask for one must stop it with a message naming
// the removal: the engine's law value 1, the Lua name OhmLaw.AdjointA2 (which a
// plain enum table would answer with nil, leaving the run on Standard without
// a word), and the state fields of the removed variants. The script runs
// through the real binder, so OhmLaw is the table a case sees, and through the
// real schema of sim/lib/groups.
void test_removed_ohm_laws_are_refused()
{
    reset_test_config(1.0, 1.0e-12);
    auto& params = PIC::Config::parameters();
    params.time_steps = params.save_time_steps = 1;
    params.grid_size_x = params.grid_size_y = params.grid_size_z = 8;
    params.dens_cutoff = 1.0;

    PIC::Config::Parameters removed = params;
    removed.ohm_law = static_cast<PIC::OhmLaw>(1);
    std::string message;
    try {
        PIC::validate_ohm_edge_adjoint_parameters(removed);
    } catch (const std::exception& e) {
        message = e.what();
    }
    expect_true("removed_ohm.law_value_1_is_refused_by_name", message.find("AdjointA2") != std::string::npos);

    const auto lib = std::filesystem::path(OPENPIC_TEST_SOURCE_DIR) / "sim/lib";
    ScopedTemporaryDirectory directory("removed_ohm_binding");
    {
        std::ofstream script("removed_ohm.lua");
        script << "package.path = [[" << (lib / "groups/?.lua").generic_string() << ";"
               << (lib / "?.lua").generic_string() << ";]] .. package.path\n"
               << R"(
assert(OhmLaw.Standard == 0 and OhmLaw.Pair == 2)
assert(pic_parameters.ohm_law == OhmLaw.Standard)
local function refusal(f)
    local ok, err = pcall(f)
    assert(not ok, "a removed Ohm variant was accepted")
    return tostring(err)
end
local function expect(message, ...)
    for _, part in ipairs({ ... }) do
        assert(message:find(part, 1, true), "message lacks '" .. part .. "': " .. message)
    end
end
expect(refusal(function() return OhmLaw.AdjointA2 end), "OhmLaw.AdjointA2 was removed")
expect(refusal(function() return OhmLaw.Pair4 end), "OhmLaw.Pair4 names no Ohm law")
refusal(function() OhmLaw.AdjointA2 = 1 end)
refusal(function() OhmLaw.Pair = 1 end)
assert(OhmLaw.Pair == 2)

local schema = require("state_schema")
local function schema_refusal(state) return refusal(function() schema.validate(state) end) end
for _, field in ipairs({ "ohm_experimental_interpolation_order", "ohm_experimental_density_split",
                         "ohm_experimental_spectral_correction", "ohm_experimental_compatible_curl",
                         "ohm_spectral_periodic_axes", "ohm_edge_interpolation_order",
                         "ohm_edge_density_split_enabled" }) do
    local value = (field:find("order") and 2) or (field:find("axes") and 0) or false
    expect(schema_refusal({ ohm_law = OhmLaw.Pair, [field] = value }), "state." .. field, "removed")
end
expect(schema_refusal({ ohm_edge_adjoint_enabled = true }), "AdjointA2 was removed")
)";
    }
    sol::state lua;
    Grid       grid(8, 8, 8, 1.0);
    Particles  particles;
    expect_true("removed_ohm.lua_refusals_hold", bind_to_lua(lua, "removed_ohm.lua", grid, particles));
    expect_true("removed_ohm.law_left_standard", params.ohm_law == PIC::OhmLaw::Standard);
}

// A slice index naming a plane the dump never walks. save_subgrid covers the
// interior only, so a case asking for plane 0 or for the last plane wrote a
// file of one header line per save step and nothing else -- a whole series
// producing empty diagnostics, found only when the analysis came up blank.
void test_config_refuses_a_slice_index_outside_the_interior()
{
    reset_test_config(1.0, 1.0e-12);
    PIC::Config::Parameters& params = PIC::Config::parameters();

    params.time_steps      = 1;
    params.save_time_steps = 1;
    params.grid_size_x     = 8;
    params.grid_size_y     = 8;
    params.grid_size_z     = 8;
    params.dens_cutoff     = 1.0;

    std::ostringstream    sink;
    std::streambuf* const saved = std::cerr.rdbuf(sink.rdbuf());

    // Off by default: the flag is what turns the index into a request.
    params.save_grid_z_plain_index = 0;
    const bool index_without_the_flag = params.is_valid();

    params.save_grid_z_plains = true;
    const bool first_plane    = params.is_valid();

    // The convention the whole-direction path uses for "every plane, and let
    // the dump decide which": it must stay accepted.
    params.save_grid_z_plain_index = -1;
    const bool every_plane         = params.is_valid();

    params.save_grid_z_plain_index = 1;
    const bool first_interior_plane = params.is_valid();

    params.save_grid_z_plain_index = 6;
    const bool last_interior_plane  = params.is_valid();

    params.save_grid_z_plain_index = 7;
    const bool last_plane           = params.is_valid();

    std::cerr.rdbuf(saved);

    expect_true("slice_index.an_index_the_case_never_asked_to_use_is_ignored", index_without_the_flag);
    expect_true("slice_index.the_boundary_plane_is_refused", !first_plane);
    expect_true("slice_index.every_plane_is_accepted", every_plane);
    expect_true("slice_index.the_first_interior_plane_is_accepted", first_interior_plane);
    expect_true("slice_index.the_last_interior_plane_is_accepted", last_interior_plane);
    expect_true("slice_index.the_far_boundary_plane_is_refused", !last_plane);

    params.save_grid_z_plains      = false;
    params.save_grid_z_plain_index = -1;
}

// The mass density behind a dump's Alfven speed and inertial length. The grid
// carries charge density, not number density, so the one number that turns it
// into a mass density is mass per unit charge -- and the dump assumed a proton,
// which is wrong by the square root of A/Z for every other species.
void test_dump_species_reference_follows_the_declared_species()
{
    const double mp = PIC::Constants::mp();

    {
        ParticleGroups groups;
        groups.clear();
        groups.create_group("ion", 1.0, 1.0, PIC::no_diag);

        const SpeciesReference proton = dump_species_reference(ParticleGroups::all_particles_name);
        expect_near("dump_species.a_proton_plasma_weighs_one_proton_per_charge", proton.plasma / mp, 1.0, 1.0e-15);
        expect_near("dump_species.a_proton_dump_weighs_the_same", proton.dumped / mp, 1.0, 1.0e-15);
    }

    {
        ParticleGroups groups;
        groups.clear();
        // Fully stripped helium: A = 4, Z = 2, so two proton masses per unit
        // charge and an Alfven speed lower than the assumed one by sqrt(2).
        groups.create_group("alpha", 2.0, 4.0, PIC::no_diag);

        const SpeciesReference alpha = dump_species_reference(ParticleGroups::all_particles_name);
        expect_near("dump_species.helium_weighs_two_protons_per_charge", alpha.plasma / mp, 2.0, 1.0e-15);
    }

    {
        ParticleGroups groups;
        groups.clear();
        // Declared cloud first, background second, so that a reader taking
        // "the first group" would get the cloud: the background has to be
        // found by what it is, not by where it sits in the deck.
        groups.create_group("cloud", 3.0, 27.0, PIC::no_diag);
        groups.create_group("backgr", 1.0, 1.0, PIC::no_diag);
        groups.set_boundary_kind("backgr", ParticleGroups::BoundaryKind::FlowBackground);

        std::ostringstream    sink;
        std::streambuf* const saved = std::cerr.rdbuf(sink.rdbuf());

        const SpeciesReference whole = dump_species_reference(ParticleGroups::all_particles_name);
        const SpeciesReference cloud = dump_species_reference("cloud");

        std::cerr.rdbuf(saved);

        expect_near("dump_species.mixed_species_take_the_background", whole.plasma / mp, 1.0, 1.0e-15);
        // The two members are different numbers on purpose: the Mach number
        // divides by the whole plasma's Alfven speed, the inertial length by
        // the density of the species the file is a dump of.
        expect_near("dump_species.a_cloud_dump_keeps_the_whole_plasma_for_Ma", cloud.plasma / mp, 1.0, 1.0e-15);
        expect_near("dump_species.a_cloud_dump_takes_its_own_species_for_c_over_wpi", cloud.dumped / mp, 9.0, 1.0e-14);
        expect_true("dump_species.mixed_species_say_so_once", !sink.str().empty());
    }

    reset_single_ion_group();
}

// Numerical-dispersion symbol of the FDTD Faraday step, measured exactly.
//
// The solver is local, so feeding it a single-component plane wave
// E ~ sin(k·r) (sampled at that component's staggered position) must return
// dB in which every first difference carries the Yee dispersion factor
// 2*sin(k_a*h/2)/h in place of the exact wavenumber k_a, and -- with the
// isotropized curl -- additionally the transverse smoothing factor
// s_a = 1 - 4g*[sin^2(k_b*h/2) + sin^2(k_c*h/2)], g = 1/24. Machine-precision
// agreement pins down the full dispersion symbol of the implementation: a
// wrong sign, index, or smoothing axis fails the test. The three cases below
// exercise all six first differences of the curl.
//
// With the grid filter the differentiated field is the smoothed copy, so every
// difference carries prod_a [1 - s*sin^2(k_a*h/2)]^passes over ALL THREE axes.
// Along the difference axis at s = 1 this makes the symbol
// 2*sin(k*h/2)*cos^2(k*h/2), which vanishes at the grid scale k*h = pi: that
// zero is the whole point of the knob, and it is what the m=4 front mode loses
// its seed to. The exponent is checked at two pass counts and the linearity in
// s at two strengths, because a filter applied once too often or with the wrong
// weight would still look plausible on a single case.
//
// From the verified symbol the test then derives the whistler-branch
// (omega ~ K^2) anisotropy numbers used in the m=4 front-mode analysis:
// the axis-vs-body-diagonal spread of K^2/k^2 is (kh)^2/18 for the plain
// curl, is cancelled to O((kh)^4) by the isotropized curl, and grows to the
// irreducible face-diagonal/axis ratio 2*sin^2(pi/(2*sqrt(2))) ~ 1.61 at
// the grid scale |k| = pi/h.
void test_fdtd_curl_dispersion_symbol()
{
    const double h = 1.0;
    // tau such that ctau_2h = c*tau/(2h) = 1: dB then equals the raw
    // (smoothed) curl of E and the symbol is read off directly.
    reset_test_config(h, 2.0 * h / PIC::Constants::c());

    constexpr index_t n  = 24;
    const double      k1 = 0.6 / h; // kh = 0.6 and 1.1: the front-relevant
    const double      k2 = 1.1 / h; // scales where the m=4 mode lives

    // One E component per case, oblique wave in its two curl-relevant axes.
    struct WaveCase {
        int    comp;       // 0 = Ex, 1 = Ey, 2 = Ez
        double kx, ky, kz;
    };
    const WaveCase wave_cases[] = {
        {2, k1, k2, 0.0}, // Ez: exercises dx_Ez, dy_Ez
        {0, 0.0, k1, k2}, // Ex: exercises dy_Ex, dz_Ex
        {1, k2, 0.0, k1}, // Ey: exercises dx_Ey, dz_Ey
    };

    // The curl variants whose symbol has to be pinned down. iso and the grid
    // filter are mutually exclusive by configuration validation, so no case
    // combines them; the filter appears at two strengths and two pass counts so
    // that the exponent is measured rather than merely its presence.
    struct Variant {
        const char* tag;
        bool        iso;
        double      s;      // curl_grid_filter_strength
        int         passes; // curl_grid_filter_passes
    };
    const Variant variants[] = {
        {"plain", false, 0.0, 1},
        {"iso", true, 0.0, 1},
        {"filt_s1", false, 1.0, 1},
        {"filt_s1x2", false, 1.0, 2},
        {"filt_s0p5", false, 0.5, 1},
    };

    PIC::SolverWorkspace workspace;

    for (const Variant& var : variants) {
        PIC::Config::parameters().isotropic_curl_enabled    = var.iso;
        PIC::Config::parameters().curl_grid_filter_strength = var.s;
        PIC::Config::parameters().curl_grid_filter_passes   = var.passes;
        const double g = var.iso ? 1.0 / 24.0 : 0.0;
        // Transverse smoothing factor of a first difference whose two
        // transverse wavenumbers are kb, kc.
        const auto s_of = [g, h](double kb, double kc) {
            const double sb = std::sin(0.5 * kb * h);
            const double sc = std::sin(0.5 * kc * h);
            return 1.0 - 4.0 * g * (sb * sb + sc * sc);
        };
        const auto yee = [h](double ka) { return 2.0 * std::sin(0.5 * ka * h); };
        // Response of the grid filter along one axis, all passes together. It
        // is applied to the FIELD, so every difference carries the response of
        // all three axes and not only of its own -- the property that makes the
        // divergence of the resulting curl telescope exactly (see
        // test_Faraday_div_curl_free). At s = 1 the factor along the difference
        // axis turns the Yee symbol into 2*sin(kh/2)*cos^2(kh/2), zero at the
        // grid scale kh = pi. At s = 0 it is exactly 1.0 and no bit moves.
        const auto f_of = [&var, h](double ka) {
            const double sa = std::sin(0.5 * ka * h);
            double       r  = 1.0;
            for (int p = 0; p < var.passes; ++p)
                r *= 1.0 - var.s * sa * sa;
            return r;
        };
        // build_curl_source leaves the outermost cell of each axis unsmoothed,
        // so one pass eats one index off each end and the curl reads one more.
        const index_t skirt = (var.s != 0.0) ? static_cast<index_t>(var.passes) : 0;

        for (const WaveCase& wc : wave_cases) {
            const double f_all = f_of(wc.kx) * f_of(wc.ky) * f_of(wc.kz);
            Grid grid(n, n, n, h);
            for (index_t i = 0; i < n; ++i)
                for (index_t j = 0; j < n; ++j)
                    for (index_t k = 0; k < n; ++k) {
                        // Staggered positions: Ex at (i, j+1/2, k+1/2),
                        // Ey at (i+1/2, j, k+1/2), Ez at (i+1/2, j+1/2, k).
                        double x = i * h, y = j * h, z = k * h;
                        if (wc.comp == 0) { y += 0.5 * h; z += 0.5 * h; }
                        if (wc.comp == 1) { x += 0.5 * h; z += 0.5 * h; }
                        if (wc.comp == 2) { x += 0.5 * h; y += 0.5 * h; }
                        const double e = std::sin(wc.kx * x + wc.ky * y + wc.kz * z);
                        Cell& cell = grid(i, j, k);
                        cell.E = DblVector(wc.comp == 0 ? e : 0.0,
                                           wc.comp == 1 ? e : 0.0,
                                           wc.comp == 2 ? e : 0.0);
                        cell.B = DblVector(0.0, 0.0, 0.0);
                    }

            PIC::calc_magnetic_field_half_time(grid, PIC::Config::parameters(), workspace);

            const std::string tag = std::string("fdtd_dispersion.") + var.tag
                                    + ".comp" + std::to_string(wc.comp) + ".";
            for (index_t i = 1 + skirt; i + 1 + skirt < n; ++i)
                for (index_t j = 1 + skirt; j + 1 + skirt < n; ++j)
                    for (index_t k = 1 + skirt; k + 1 + skirt < n; ++k) {
                        // dB = -curl(E) per component; each difference lands
                        // at the B position (half-cell back along its axis)
                        // and carries yee(k_a) and its smoothing factor.
                        double ebx = 0.0, eby = 0.0, ebz = 0.0;
                        if (wc.comp == 2) {
                            ebx = -f_all * s_of(wc.kx, 0.0) * yee(wc.ky)
                                  * std::cos(wc.kx * (i + 0.5) * h + wc.ky * j * h);
                            eby = f_all * s_of(wc.ky, 0.0) * yee(wc.kx)
                                  * std::cos(wc.kx * i * h + wc.ky * (j + 0.5) * h);
                        } else if (wc.comp == 0) {
                            eby = -f_all * s_of(wc.ky, 0.0) * yee(wc.kz)
                                  * std::cos(wc.ky * (j + 0.5) * h + wc.kz * k * h);
                            ebz = f_all * s_of(wc.kz, 0.0) * yee(wc.ky)
                                  * std::cos(wc.ky * j * h + wc.kz * (k + 0.5) * h);
                        } else {
                            ebx = f_all * s_of(wc.kx, 0.0) * yee(wc.kz)
                                  * std::cos(wc.kx * (i + 0.5) * h + wc.kz * k * h);
                            ebz = -f_all * s_of(wc.kz, 0.0) * yee(wc.kx)
                                  * std::cos(wc.kx * i * h + wc.kz * (k + 0.5) * h);
                        }
                        const Cell& cell = grid(i, j, k);
                        const std::string at = std::to_string(i) + "_" + std::to_string(j)
                                               + "_" + std::to_string(k);
                        expect_near(tag + "Bx_" + at, cell.B.x, ebx, 1.0e-12, 1.0e-12);
                        expect_near(tag + "By_" + at, cell.B.y, eby, 1.0e-12, 1.0e-12);
                        expect_near(tag + "Bz_" + at, cell.B.z, ebz, 1.0e-12, 1.0e-12);
                    }
        }
    }
    PIC::Config::parameters().isotropic_curl_enabled    = false;
    PIC::Config::parameters().curl_grid_filter_strength = 0.0;
    PIC::Config::parameters().curl_grid_filter_passes   = 1;

    // Whistler-branch symbol K^2 = sum_a [s_a * (2/h) sin(k_a h/2)]^2 built
    // from the factors verified above; R = K^2/k^2 is the dispersion error.
    const auto K2_over_k2 = [h](double kx, double ky, double kz, double g) {
        const auto d = [h](double ka) { return 2.0 / h * std::sin(0.5 * ka * h); };
        const auto s = [g, h](double kb, double kc) {
            const double sb = std::sin(0.5 * kb * h);
            const double sc = std::sin(0.5 * kc * h);
            return 1.0 - 4.0 * g * (sb * sb + sc * sc);
        };
        const double Dx = s(ky, kz) * d(kx);
        const double Dy = s(kz, kx) * d(ky);
        const double Dz = s(kx, ky) * d(kz);
        return (Dx * Dx + Dy * Dy + Dz * Dz) / (kx * kx + ky * ky + kz * kz);
    };

    // Long-wave anisotropy: body diagonal vs axis at |k|h = 0.3. The error
    // is LARGEST along a grid axis (each component carries the full k):
    // R_axis ~ 1-(kh)^2/12, R_diag ~ 1-(kh)^2/36, so waves along the body
    // diagonal are the fastest -- the classic FDTD result.
    const double kh = 0.3;
    const double kd = kh / std::sqrt(3.0);
    const double spread_plain = K2_over_k2(kd / h, kd / h, kd / h, 0.0)
                                - K2_over_k2(kh / h, 0.0, 0.0, 0.0);
    // Whistler omega ~ K^2, so this spread IS delta-omega/omega = (kh)^2/18.
    expect_near("fdtd_dispersion.spread_plain_kh0.3", spread_plain, kh * kh / 18.0,
                0.1 * kh * kh / 18.0);
    const double spread_iso = K2_over_k2(kd / h, kd / h, kd / h, 1.0 / 24.0)
                              - K2_over_k2(kh / h, 0.0, 0.0, 1.0 / 24.0);
    expect_true("fdtd_dispersion.iso_cancels_leading_term",
                std::fabs(spread_iso) < 0.05 * std::fabs(spread_plain));

    // Grid-scale anisotropy at |k| = pi/h: face diagonal vs axis. This is the
    // irreducible order-unity ratio no small-kh stencil correction removes.
    const double pi_h  = PIC::Constants::pi() / h;
    const double ratio = K2_over_k2(pi_h / std::sqrt(2.0), pi_h / std::sqrt(2.0), 0.0, 0.0)
                         / K2_over_k2(pi_h, 0.0, 0.0, 0.0);
    const double exact = 2.0 * std::pow(std::sin(PIC::Constants::pi() / (2.0 * std::sqrt(2.0))), 2);
    expect_near("fdtd_dispersion.nyquist_ratio_closed_form", ratio, exact, 1.0e-12, 1.0e-12);
    expect_near("fdtd_dispersion.nyquist_ratio_1.61", ratio, 1.61, 0.01);
}

void test_pocketfft_c2c_roundtrip()
{
    using cd = std::complex<double>;
    using namespace pocketfft;

    const shape_t  shape = {4, 4, 4};
    const stride_t stride = {
        static_cast<ptrdiff_t>(4 * 4 * sizeof(cd)),
        static_cast<ptrdiff_t>(4 * sizeof(cd)),
        static_cast<ptrdiff_t>(sizeof(cd)),
    };
    const shape_t axes = {0, 1, 2};

    std::vector<cd> input(64);
    std::vector<cd> spectrum(64);
    std::vector<cd> output(64);
    for (size_t i = 0; i < input.size(); ++i)
        input[i] = cd(std::sin(0.25 * static_cast<double>(i)), 0.0);

    c2c(shape, stride, stride, axes, true, input.data(), spectrum.data(), 1.0);
    c2c(shape, stride, stride, axes, false, spectrum.data(), output.data(), 1.0 / input.size());

    for (size_t i = 0; i < input.size(); ++i)
        expect_near("pocketfft_c2c_roundtrip_" + std::to_string(i), output[i].real(), input[i].real(), 1.0e-12, 1.0e-12);
}

void expect_true(const std::string& name, bool condition)
{
    if (!condition) {
        std::cerr << "FAIL " << name << "\n";
        ++g_failures;
    }
}

// The unified simulate() driver (serial + MPI merged) calls Mpi::allreduce_*
// and gates I/O on Mpi::is_root() unconditionally. Serial runs stay bit-exact
// only if, without MPI_Init: enabled() is false, is_root() is true, and the
// reductions leave every density moment untouched.
void test_mpi_serial_defaults_and_noop_reduction()
{
    reset_test_config(1.0, 1.0e-6);

    expect_true("mpi_serial.enabled_is_false", !PIC::Mpi::enabled());
    expect_true("mpi_serial.is_root_is_true", PIC::Mpi::is_root());

    // Deterministic per-cell pattern so any modification is detectable.
    const auto np_of    = [](size_t i) { return 1.5 * static_cast<double>(i) + 0.25; };
    const auto up_of    = [](size_t i) { return DblVector(1.0 * i, -2.0 * i, 3.0 * i + 0.5); };
    const auto up_np_of = [](size_t i) { return DblVector(0.5 * i, 0.25 * i, -1.0 * i); };

    Grid grid(4, 4, 4, 1.0);
    for (size_t i = 0; i < grid.raw_size(); ++i) {
        Cell& cell = grid.raw_get(i);
        cell.NP    = np_of(i);
        cell.UP    = up_of(i);
        cell.UP_NP = up_np_of(i);
    }
    PIC::Mpi::allreduce_grid_density(grid);
    for (size_t i = 0; i < grid.raw_size(); ++i) {
        const Cell&       cell   = grid.raw_get(i);
        const std::string prefix = "mpi_serial.grid_cell_" + std::to_string(i);
        expect_near(prefix + ".NP", cell.NP, np_of(i), 0.0);
        expect_vector_near(prefix + ".UP", cell.UP, up_of(i), 0.0);
        expect_vector_near(prefix + ".UP_NP", cell.UP_NP, up_np_of(i), 0.0);
    }

    PIC::DensityGrid density_grid(4, 4, 4, 1.0);
    for (size_t i = 0; i < density_grid.raw_size(); ++i) {
        Density& node = density_grid.raw_get(i);
        node.NP       = np_of(i);
        node.UP       = up_of(i);
        node.UP_NP    = up_np_of(i);
    }
    PIC::Mpi::allreduce_density_grid(density_grid);
    for (size_t i = 0; i < density_grid.raw_size(); ++i) {
        const Density&    node   = density_grid.raw_get(i);
        const std::string prefix = "mpi_serial.density_node_" + std::to_string(i);
        expect_near(prefix + ".NP", node.NP, np_of(i), 0.0);
        expect_vector_near(prefix + ".UP", node.UP, up_of(i), 0.0);
        expect_vector_near(prefix + ".UP_NP", node.UP_NP, up_np_of(i), 0.0);
    }
}

// simulate() invokes these hooks through set_boundary_conditions(), which
// throws if a hook is missing -- the stubs make the driver runnable without a
// full case script. The group hooks receive (density_grid, group_name); the
// stubs ignore both.
void register_stub_lua_callbacks()
{
    sol::state& lua = get_lua_state();
    lua.script(R"(
        function on_iteration_begin() end
        function on_iteration_end() end
        function on_particles_moved_full_time() end
        function on_set_boundary_MF() end
        function on_set_boundary_UE() end
        function on_set_boundary_EF() end
        function on_set_boundary_eta() end
        function on_set_boundary_Te() end
        function on_set_boundary_UP() end
        function on_set_boundary_NP() end
        function on_set_boundary_group_UP(dg, name) end
        function on_set_boundary_group_NP(dg, name) end
    )");
}

// End-to-end regression for the unified driver: step-0 scatter/finalize/save,
// the 11-step main loop, the save-step group diagnostics, and the serial-mode
// MPI gates all execute. With E = B = 0 and zero resistivity the exact
// solution is inertial drift, so both the trajectory and the velocity are
// checked against closed-form values. Field finiteness guards against
// NaN/Inf escaping any stage of the merged loop.
//
// The density MUST be realistic (ne ~ 1e13 cm^-3, as in production cases):
// the Te floor (1e-4 K) creates a tiny grad(Pe) seed field at the cloud
// edge, and the Hall term UE = UP - c/(4*pi*e*ne)*curl(B) amplifies that
// seed by ~5e18/ne per step. At toy densities (ne ~ 1) the whistler CFL is
// violated and the fields explode within a few steps (observed: UE ~ 1e16,
// CFL abort at step 4); at ne ~ 1e13 the seed stays ~1e-7 G over the run
// and the drift tolerances absorb it.
void test_simulate_serial_smoke()
{
    const double h   = 1.0;
    const double tau = 1.0e-6;
    reset_test_config(h, tau);
    const int group_id = reset_single_ion_group();
    register_stub_lua_callbacks();

    const index_t n     = 16;
    const index_t steps = 5;

    auto& params                     = PIC::Config::parameters();
    params.time_steps                = steps;
    params.save_time_steps           = 1000000; // only the final step saves
    params.grid_size_x               = n;
    params.grid_size_y               = n;
    params.grid_size_z               = n;
    params.dens_cutoff               = 1.0e12;
    params.save_particle_diagnostics = false;
    params.total_particles_num       = 8;

    Grid grid(n, n, n, h);

    const DblVector v0(1.0e3, -2.0e3, 1.5e3); // cm/s; tau*v << h keeps CFL happy
    const double    ni = 1.0e13;              // realistic weight: cloud NP ~ 1e13-1e14 >> dens_cutoff

    Particles particles;
    std::vector<DblVector> starts;
    for (int dx = 0; dx < 2; ++dx)
        for (int dy = 0; dy < 2; ++dy)
            for (int dz = 0; dz < 2; ++dz) {
                const DblVector r0(7.3 + 0.4 * dx, 7.3 + 0.4 * dy, 7.3 + 0.4 * dz);
                starts.push_back(r0);
                particles.add(Particle(group_id, r0, v0, ni));
            }

    PIC::simulate(grid, particles);

    // Inertial drift: r = r0 + steps*tau*v0, v unchanged.
    const DblVector drift = static_cast<double>(steps) * tau * v0;
    for (index_t p = 0; p < particles.size(); ++p) {
        const std::string prefix   = "simulate_smoke.particle_" + std::to_string(p);
        const DblVector   expected = starts[p] + drift;
        expect_vector_near(prefix + ".r", particles[p].r, expected, 1.0e-5);
        expect_vector_near(prefix + ".v", particles[p].v, v0, 0.1, 1.0e-4);
    }
    expect_true("simulate_smoke.no_particles_lost", particles.inactive_count() == 0);

    bool all_finite = true;
    for (size_t i = 0; i < grid.raw_size(); ++i) {
        const Cell& c = grid.raw_get(i);
        all_finite = all_finite && std::isfinite(c.NP) && std::isfinite(c.Te) && std::isfinite(c.eta)
                     && std::isfinite(c.E.x) && std::isfinite(c.E.y) && std::isfinite(c.E.z)
                     && std::isfinite(c.B.x) && std::isfinite(c.B.y) && std::isfinite(c.B.z)
                     && std::isfinite(c.UE.x) && std::isfinite(c.UE.y) && std::isfinite(c.UE.z)
                     && std::isfinite(c.UP.x) && std::isfinite(c.UP.y) && std::isfinite(c.UP.z);
    }
    expect_true("simulate_smoke.grid_fields_finite", all_finite);
}

// Faraday update must keep div(B) = 0 exactly: the forward-difference
// divergence of the backward-difference curl telescopes to zero, and the
// isotropic-curl smoothing factors commute with the differences (this is the
// discrete identity the m=4-mode analysis relies on). Random E, B = 0.
//
// The two curl modifications differ in WHICH divergence they conserve, and the
// test says so by measuring both against the same stencil. The isotropic curl
// smooths each difference with a stencil that depends on that difference's own
// axis, so what telescopes is its own smoothed divergence. The grid filter
// smooths the field before differentiating it, so what comes out is still a
// plain Yee curl -- of a different field -- and the PLAIN divergence vanishes,
// which is why no diagnostic and no boundary condition has to be told the
// filter is on. That holds where it is least obvious too: the innermost node
// measured below differences a B that was built from the outermost, unsmoothed
// cell of the copy, so the kernel is not translation-invariant there and no
// commuting argument applies. Telescoping does not care -- it needs only that
// every B came from the same array by the same formula.
void test_Faraday_div_curl_free()
{
    const double h = 1.0;
    // tau chosen so ctau_2h = c*tau/(2h) = 1: divergence residuals are then
    // pure floating-point cancellation error at O(1) field magnitude.
    reset_test_config(h, 2.0 * h / PIC::Constants::c());

    struct Variant {
        const char* tag;
        bool        iso;
        double      s;
        int         passes;
    };
    const Variant variants[] = {
        {"plain", false, 0.0, 1},
        {"iso", true, 0.0, 1},
        {"filt_s1", false, 1.0, 1},
        {"filt_s1x2", false, 1.0, 2},
    };

    PIC::SolverWorkspace workspace;
    unsigned             seed = 20260712u;

    for (const Variant& var : variants) {
        PIC::Config::parameters().isotropic_curl_enabled    = var.iso;
        PIC::Config::parameters().curl_grid_filter_strength = var.s;
        PIC::Config::parameters().curl_grid_filter_passes   = var.passes;

        constexpr index_t n = 12;
        Grid              grid(n, n, n, h);

        std::mt19937                           gen(seed++);
        std::uniform_real_distribution<double> dist(-1.0, 1.0);
        for (size_t i = 0; i < grid.raw_size(); ++i) {
            Cell& cell = grid.raw_get(i);
            cell.E     = DblVector(dist(gen), dist(gen), dist(gen));
            cell.B     = DblVector(0.0, 0.0, 0.0);
        }

        PIC::calc_magnetic_field_half_time(grid, PIC::Config::parameters(), workspace);

        // div(B) at the integer node (i, j, k): with Bx on Edge X (i+1/2, j, k)
        // etc. the conserved divergence uses BACKWARD differences (they
        // telescope against the backward differences inside the curl), and
        // each difference D_a must carry the SAME transverse smoothing as the
        // curl: the smoothed curl conserves the smoothed divergence, not the
        // plain one (constant-coefficient stencils commute). g = 0 reduces to
        // the plain 2-point divergence, which is what the grid filter conserves.
        const double g  = var.iso ? 1.0 / 24.0 : 0.0;
        const double w0 = 1.0 - 4.0 * g;

        const auto dx_Bx = [&grid](index_t i, index_t j, index_t k) { return grid(i, j, k).B.x - grid(i - 1, j, k).B.x; };
        const auto dy_By = [&grid](index_t i, index_t j, index_t k) { return grid(i, j, k).B.y - grid(i, j - 1, k).B.y; };
        const auto dz_Bz = [&grid](index_t i, index_t j, index_t k) { return grid(i, j, k).B.z - grid(i, j, k - 1).B.z; };

        // The isotropic divergence stencil reaches +/-1 transversally and -1
        // along the difference axis; every touched B must come from the updated
        // interior [1, n-2], so i, j, k run over [2, n-3]. That range is not a
        // retreat from the filter's boundary layer: node 2 differences Bx(1),
        // which the curl built out of the unsmoothed cell 0 of the copy.
        double max_abs_div = 0.0;
        for (index_t i = 2; i + 2 < n; ++i)
            for (index_t j = 2; j + 2 < n; ++j)
                for (index_t k = 2; k + 2 < n; ++k) {
                    const double Dx = w0 * dx_Bx(i, j, k)
                                      + g * (dx_Bx(i, j - 1, k) + dx_Bx(i, j + 1, k)
                                             + dx_Bx(i, j, k - 1) + dx_Bx(i, j, k + 1));
                    const double Dy = w0 * dy_By(i, j, k)
                                      + g * (dy_By(i - 1, j, k) + dy_By(i + 1, j, k)
                                             + dy_By(i, j, k - 1) + dy_By(i, j, k + 1));
                    const double Dz = w0 * dz_Bz(i, j, k)
                                      + g * (dz_Bz(i - 1, j, k) + dz_Bz(i + 1, j, k)
                                             + dz_Bz(i, j - 1, k) + dz_Bz(i, j + 1, k));
                    max_abs_div = std::max(max_abs_div, std::fabs(Dx + Dy + Dz));
                }

        expect_near(std::string("Faraday_div_curl.max_abs_div.") + var.tag, max_abs_div, 0.0, 1.0e-12);
    }

    PIC::Config::parameters().isotropic_curl_enabled    = false;
    PIC::Config::parameters().curl_grid_filter_strength = 0.0;
    PIC::Config::parameters().curl_grid_filter_passes   = 1;
}

// What the grid filter exists for, and what it must cost when it is off.
//
// The seed of the m=4 front mode is a corrugation one cell wide. On that
// pattern the plain Yee difference is not merely inaccurate, it is at its
// LOUDEST: its symbol 2*sin(k*h/2)/h peaks exactly at k*h = pi, so structure
// that carries no physics is turned into the largest force the operator can
// produce. The collocated two-cell difference of Hybrid-VPIC returns zero on
// the same pattern, and the field there is dirtier than ours, not cleaner --
// which is why the cure has to be blindness of the operator rather than
// smoothness of the field. The first block below measures both numbers on one
// corrugation: the plain curl returns the full 2, the filtered curl returns
// nothing at all, and half strength returns exactly half.
//
// The second block guards the other end. Every result obtained before this knob
// existed has to stay citable, so a run that does not ask for the filter must
// take the very same code path, bit for bit. The activation rule is the whole
// of that guarantee, so it is checked as a rule -- a zero strength cannot be
// overridden by a pass count, and a pass count of zero disarms any strength.
void test_curl_grid_filter_grid_mode()
{
    const double h = 1.0;
    // tau such that ctau_2h = c*tau/(2h) = 1: dB is then the raw curl of E.
    reset_test_config(h, 2.0 * h / PIC::Constants::c());

    constexpr index_t    n = 16;
    PIC::SolverWorkspace workspace;

    struct Case {
        const char* tag;
        double      s;
        int         passes;
        double      expected_amplitude; // |Bz| after the step
    };
    const Case cases[] = {
        {"plain", 0.0, 1, 2.0}, // the defect: maximal response at the grid scale
        {"s1", 1.0, 1, 0.0},    // 1 - sin^2(pi/2) = 0, exactly
        {"s1x2", 1.0, 2, 0.0},
        {"s0p5", 0.5, 1, 1.0}, // (1 - 0.5) * 2
    };

    for (const Case& c : cases) {
        PIC::Config::parameters().curl_grid_filter_strength = c.s;
        PIC::Config::parameters().curl_grid_filter_passes   = c.passes;

        // E = (0, (-1)^i, 0): a pure grid-scale corrugation along x, uniform in
        // y and z, so only Bz picks anything up, and only through d(Ey)/dx.
        Grid grid(n, n, n, h);
        for (index_t i = 0; i < n; ++i)
            for (index_t j = 0; j < n; ++j)
                for (index_t k = 0; k < n; ++k) {
                    grid(i, j, k).E = DblVector(0.0, (i % 2 == 0) ? 1.0 : -1.0, 0.0);
                    grid(i, j, k).B = DblVector(0.0, 0.0, 0.0);
                }

        PIC::calc_magnetic_field_half_time(grid, PIC::Config::parameters(), workspace);

        // One pass leaves the outermost cell of the copy raw and the backward
        // difference reaches one further, so the region where the filter is
        // fully in force starts at 1 + passes.
        const index_t skirt = (c.s != 0.0) ? static_cast<index_t>(c.passes) : 0;
        for (index_t i = 1 + skirt; i + 1 + skirt < n; ++i)
            for (index_t j = 1; j + 1 < n; ++j)
                for (index_t k = 1; k + 1 < n; ++k) {
                    const std::string at = std::string("curl_grid_filter.") + c.tag + "."
                                           + std::to_string(i) + "_" + std::to_string(j) + "_"
                                           + std::to_string(k);
                    const Cell& cell = grid(i, j, k);
                    expect_near(at + ".Bz", std::fabs(cell.B.z), c.expected_amplitude, 1.0e-13, 1.0e-13);
                    expect_near(at + ".Bx", cell.B.x, 0.0, 1.0e-13);
                    expect_near(at + ".By", cell.B.y, 0.0, 1.0e-13);
                }
    }

    // The activation rule, stated exhaustively.
    struct ActiveCase {
        double s;
        int    passes;
        bool   active;
    };
    const ActiveCase active_cases[] = {
        {0.0, 0, false}, {0.0, 1, false}, {0.0, 5, false},
        {1.0, 0, false}, {0.5, 1, true},  {1.0, 2, true},
    };
    for (const ActiveCase& ac : active_cases) {
        PIC::Config::parameters().curl_grid_filter_strength = ac.s;
        PIC::Config::parameters().curl_grid_filter_passes   = ac.passes;
        const std::string tag = "curl_grid_filter.active.s" + std::to_string(ac.s) + "_p"
                                + std::to_string(ac.passes);
        expect_true(tag, PIC::Config::parameters().curl_grid_filter_active() == ac.active);
    }

    // An inactive filter must not merely agree to some tolerance with the
    // untouched solver: it must be the same bits, because it is the same
    // branch. Random E and a random starting B, so an accidental extra
    // rounding anywhere in the path would show.
    Grid grid_default(n, n, n, h);
    std::mt19937                           gen(20260819u);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    for (size_t i = 0; i < grid_default.raw_size(); ++i) {
        Cell& cell = grid_default.raw_get(i);
        cell.E     = DblVector(dist(gen), dist(gen), dist(gen));
        cell.B     = DblVector(dist(gen), dist(gen), dist(gen));
    }
    Grid grid_disarmed = grid_default;

    PIC::Config::parameters().curl_grid_filter_strength = 0.0;
    PIC::Config::parameters().curl_grid_filter_passes   = 1;
    PIC::calc_magnetic_field_half_time(grid_default, PIC::Config::parameters(), workspace);

    PIC::Config::parameters().curl_grid_filter_strength = 1.0;
    PIC::Config::parameters().curl_grid_filter_passes   = 0;
    PIC::calc_magnetic_field_half_time(grid_disarmed, PIC::Config::parameters(), workspace);

    bool identical = true;
    for (size_t i = 0; i < grid_default.raw_size(); ++i) {
        const Cell& a = grid_default.raw_get(i);
        const Cell& b = grid_disarmed.raw_get(i);
        identical     = identical && a.B.x == b.B.x && a.B.y == b.B.y && a.B.z == b.B.z;
    }
    expect_true("curl_grid_filter.disarmed_is_bit_identical", identical);

    PIC::Config::parameters().curl_grid_filter_strength = 0.0;
    PIC::Config::parameters().curl_grid_filter_passes   = 1;
}

// Field subcycling: the field advance is cut into pieces within one ion step,
// so that the whistler limit -- which falls as h^2*n/B and can land far below
// anything the particles need -- constrains tau/N instead of tau. Two things
// have to hold for that to be a division of the same step rather than a
// different scheme.
//
// FIRST, the pieces have to add up. Faraday is linear in E and E does not move
// while B is being advanced, so N calls at 1/N must land where one call at 1
// lands, to round-off. This is what makes the substep count a free parameter
// rather than a physics setting: the answer at N pieces is the answer at one,
// plus the electric field each piece raises in its own middle
// (advance_magnetic_field_piece, which is what the driver actually calls).
//
// SECOND, asking for one piece has to leave the whole of a half step in one
// application of Faraday's law, with no arithmetic the un-subcycled path did
// not already do. c*tau/(2h) * 1.0 is exactly c*tau/(2h) in IEEE arithmetic, so
// the default path carries no extra rounding, and the test says so rather than
// leaving it to be assumed.
//
// The third block is the energy ledger. The resistive term of Ohm's law is the
// one place field energy leaves the system, and the total in energy.txt is a
// time integral, so it depends on how long each E is in force. The driver hands
// that time to the solver per call; whatever N is, the pieces have to integrate
// over the same step, or the W_eta column would depend on a setting that is not
// supposed to be physics.
void test_field_subcycling()
{
    const double h = 1.0;
    // tau such that ctau_2h = c*tau/(2h) = 1: dB is then the raw curl of E.
    const double tau = 2.0 * h / PIC::Constants::c();
    reset_test_config(h, tau);

    constexpr index_t    n = 12;
    PIC::SolverWorkspace workspace;

    // Random E and B: a smooth field could hide an error that cancels between
    // neighbours, and the curl of noise does not.
    std::mt19937                           gen(20260819u);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    Grid                                   grid_whole(n, n, n, h);
    for (size_t i = 0; i < grid_whole.raw_size(); ++i) {
        Cell& cell = grid_whole.raw_get(i);
        cell.NP    = 1.0;
        cell.E     = DblVector(dist(gen), dist(gen), dist(gen));
        cell.B     = DblVector(dist(gen), dist(gen), dist(gen));
        cell.eta   = 1.0e-3;
    }
    Grid grid_pieces = grid_whole;
    Grid grid_full_fraction = grid_whole;

    constexpr int N = 4;
    PIC::calc_magnetic_field_half_time(grid_whole, PIC::Config::parameters(), workspace);
    for (int s = 0; s < N; ++s)
        PIC::calc_magnetic_field_half_time(grid_pieces, PIC::Config::parameters(), workspace, 1.0 / N);
    PIC::calc_magnetic_field_half_time(grid_full_fraction, PIC::Config::parameters(), workspace, 1.0);

    double worst_gap  = 0.0;
    bool   identical  = true;
    for (size_t i = 0; i < grid_whole.raw_size(); ++i) {
        const DblVector& a = grid_whole.raw_get(i).B;
        const DblVector& b = grid_pieces.raw_get(i).B;
        const DblVector& c = grid_full_fraction.raw_get(i).B;
        worst_gap = std::max(worst_gap, std::fabs(a.x - b.x));
        worst_gap = std::max(worst_gap, std::fabs(a.y - b.y));
        worst_gap = std::max(worst_gap, std::fabs(a.z - b.z));
        identical = identical && a.x == c.x && a.y == c.y && a.z == c.z;
    }
    expect_near("field_subcycling.pieces_sum_to_the_whole", worst_gap, 0.0, 1.0e-13);
    expect_true("field_subcycling.one_piece_is_bit_identical", identical);

    // The step the field is advanced with, as the rest of the code asks for it.
    PIC::Config::parameters().set_field_substeps(N);
    expect_near("field_subcycling.tau_field", PIC::Config::parameters().tau_field(), tau / N, 0.0, 1.0e-15);
    PIC::Config::parameters().set_field_substeps(1);
    expect_true("field_subcycling.tau_field_at_one_substep",
                PIC::Config::parameters().tau_field() == PIC::Config::parameters().tau);

    // The ledger. Both grids start from the same B, and E is an output of the
    // solver rather than an input to it, so the two half-length calls dissipate
    // the same power the single full-length one does and only the time each is
    // in force differs.
    Grid grid_ohm  = grid_whole;
    Grid grid_ohm2 = grid_whole;

    PIC::Config::parameters().resistive_dissipation = 0.0;
    PIC::calc_electric_field(grid_ohm, PIC::Config::parameters(), workspace, tau);
    const double whole_step = PIC::Config::parameters().resistive_dissipation;

    PIC::Config::parameters().resistive_dissipation = 0.0;
    PIC::calc_electric_field(grid_ohm2, PIC::Config::parameters(), workspace, 0.5 * tau);
    PIC::calc_electric_field(grid_ohm2, PIC::Config::parameters(), workspace, 0.5 * tau);
    const double in_pieces = PIC::Config::parameters().resistive_dissipation;

    expect_true("field_subcycling.dissipation_is_nonzero", whole_step != 0.0);
    expect_near("field_subcycling.dissipation_ledger_is_blind_to_the_division",
                in_pieces, whole_step, 0.0, 1.0e-14);
}

// The resistivity a run starts with. Cells are built with eta = 0, and the
// first thing that ever filled it was step 3 of the first ion step. That was
// harmless only while nothing solved Ohm's law before step 3; subcycling put a
// solve inside the opening half-advance, so the first step of every subcycled
// run raised E with no resistive term in it -- neither the damping nor the
// Joule heat -- and the initial dump reported a resistivity of zero for a run
// whose subject may be that very resistivity.
//
// The check runs the driver with no ion steps at all, which leaves exactly the
// path taken before the loop, and asks what eta the run would have entered its
// first solve with. Cold electrons make the answer a number the case itself
// states: eta is uniform over the box and equal to the declared resistivity,
// provided that stays under the explicit-diffusion ceiling -- which the
// parameters here keep it under by three orders, and the test says so rather
// than leaving the clamp to be trusted.
void test_resistivity_is_ready_before_the_first_step()
{
    ScopedTemporaryDirectory output("initial_resistivity");

    const double h   = 1.0;
    const double tau = 1.0e-9;
    reset_test_config(h, tau);
    const int group_id = reset_single_ion_group();
    register_stub_lua_callbacks();

    const double declared_eta = 1.0e-13;

    auto& params = PIC::Config::parameters();
    params.set_field_substeps(2); // the arrangement that made the gap reachable
    params.resistivity               = declared_eta;
    params.cold_electrons_enabled    = true;
    params.time_steps                = 0; // nothing but the pre-loop path runs
    params.save_time_steps           = 1000000;
    params.grid_size_x               = 8;
    params.grid_size_y               = 8;
    params.grid_size_z               = 8;
    params.dens_cutoff               = 1.0e12;
    params.save_particle_diagnostics = false;
    params.total_particles_num       = 1;

    expect_true("initial_resistivity.declared_value_is_below_the_stability_ceiling",
                declared_eta < PIC::resistive_stability_ceiling(params));

    Grid grid(params.grid_size_x, params.grid_size_y, params.grid_size_z, h);

    // What the grid holds before the driver touches it, so that the value found
    // afterwards is evidence the run filled it rather than an accident of how a
    // cell is built.
    bool starts_at_zero = true;
    for (size_t i = 0; i < grid.raw_size(); ++i)
        starts_at_zero = starts_at_zero && grid.raw_get(i).eta == 0.0;
    expect_true("initial_resistivity.a_fresh_cell_carries_none", starts_at_zero);

    Particles particles;
    particles.add(Particle(group_id, DblVector(3.3, 3.3, 3.3), DblVector(0.0, 0.0, 0.0), 1.0e13));

    PIC::simulate(grid, particles);

    // Measured as a fraction of the declared value: eta is ~1e-13 in these
    // units, so an absolute tolerance would pass on a grid still holding zero.
    double worst_gap = 0.0;
    for (size_t i = 0; i < grid.raw_size(); ++i)
        worst_gap = std::max(worst_gap, std::fabs(grid.raw_get(i).eta - declared_eta) / declared_eta);
    expect_near("initial_resistivity.is_the_declared_value_before_the_first_step",
                worst_gap, 0.0, 1.0e-12);
}

// The clamp order, checked where a case meets it. update_Spitzer_coefficients
// raises eta to the floor before it cuts eta to the ceiling, so a floor set at
// or above the ceiling leaves every cell at the ceiling and the run measures a
// constant resistivity under a name that promises a raised floor -- two cases
// of the remedy survey spent months in the wrong column of the tables for
// exactly that reason.
//
// Both halves are asserted, because the startup warning and the config dump
// that now announce this outcome announce it by calling Parameters'
// spitzer_eta_ceil(): the run has to come out uniform, AND it has to come out
// at the value those two predict. Swapping the order of the clamps, or letting
// the prediction drift from the law, fails here.
void test_eta_clamp_order_collapses_to_the_ceiling()
{
    ScopedTemporaryDirectory output("eta_clamp_order");

    const double h   = 1.0;
    const double tau = 1.0e-9;
    reset_test_config(h, tau);
    const int group_id = reset_single_ion_group();
    register_stub_lua_callbacks();

    auto& params = PIC::Config::parameters();
    params.resistivity               = 1.0e-13;
    params.cold_electrons_enabled    = false; // the thermal closure is the one with clamps
    params.Spitzer_Te_ref            = 1.0e5;
    params.Spitzer_eta_floor_mult    = 5.0;   // above the ceiling multiplier below
    params.Spitzer_eta_ceil_mult     = 2.5;
    params.time_steps                = 0;     // nothing but the pre-loop path runs
    params.save_time_steps           = 1000000;
    params.grid_size_x               = 8;
    params.grid_size_y               = 8;
    params.grid_size_z               = 8;
    params.dens_cutoff               = 1.0e12;
    params.save_particle_diagnostics = false;
    params.total_particles_num       = 1;

    expect_true("eta_clamp_order.the_floor_stands_above_the_ceiling",
                params.spitzer_eta_floor() >= params.spitzer_eta_ceil());

    Grid grid(params.grid_size_x, params.grid_size_y, params.grid_size_z, h);

    Particles particles;
    particles.add(Particle(group_id, DblVector(3.3, 3.3, 3.3), DblVector(0.0, 0.0, 0.0), 1.0e13));

    PIC::simulate(grid, particles);

    const double predicted = params.spitzer_eta_ceil();
    double worst_gap = 0.0;
    for (size_t i = 0; i < grid.raw_size(); ++i)
        worst_gap = std::max(worst_gap, std::fabs(grid.raw_get(i).eta - predicted) / predicted);

    expect_near("eta_clamp_order.every_cell_sits_at_the_predicted_ceiling", worst_gap, 0.0, 1.0e-12);
}

// Isothermal electrons (Hybrid-VPIC's eos_gamma = 1): Te is the stated value in
// every cell before the loop and after moving ions have changed the density, and
// eta stays the stated constant. Each condition the validation demands of the
// mode is refused on its own.
void test_isothermal_electrons_hold_the_stated_temperature()
{
    ScopedTemporaryDirectory output("isothermal_electrons");

    const double h   = 1.0;
    const double tau = 1.0e-9;
    reset_test_config(h, tau);
    const int group_id = reset_single_ion_group();
    register_stub_lua_callbacks();

    auto& params = PIC::Config::parameters();
    const double Te = 2.0e4;
    params.resistivity               = 1.0e-13;
    params.cold_electrons_enabled    = false;
    params.isothermal_Te             = Te;
    params.Spitzer_Te_ref            = 0.0;
    params.electron_thermal_diffusivity = 0.0;
    params.time_steps                = 3;
    params.save_time_steps           = 1000000;
    params.grid_size_x               = 8;
    params.grid_size_y               = 8;
    params.grid_size_z               = 8;
    params.dens_cutoff               = 1.0e12;
    params.save_particle_diagnostics = false;
    params.total_particles_num       = 2;

    Grid grid(params.grid_size_x, params.grid_size_y, params.grid_size_z, h);
    Particles particles;
    particles.add(Particle(group_id, DblVector(3.3, 3.3, 3.3), DblVector(1.0e7, 0.0, 0.0), 1.0e13));
    particles.add(Particle(group_id, DblVector(4.6, 3.7, 4.1), DblVector(0.0, -1.0e7, 0.0), 1.0e13));

    PIC::simulate(grid, particles);

    double worst_Te = 0.0, worst_eta = 0.0;
    for (size_t i = 0; i < grid.raw_size(); ++i) {
        worst_Te  = std::max(worst_Te, std::fabs(grid.raw_get(i).Te - Te) / Te);
        worst_eta = std::max(worst_eta, std::fabs(grid.raw_get(i).eta - params.resistivity) / params.resistivity);
    }
    expect_near("isothermal_electrons.Te_is_the_stated_value_everywhere", worst_Te, 0.0, 0.0);
    expect_near("isothermal_electrons.eta_is_the_stated_constant", worst_eta, 0.0, 1.0e-12);

    const auto refused = [&](auto&& spoil) {
        PIC::Config::Parameters bad = params;
        spoil(bad);
        try {
            bad.validate_resistive_configuration();
        } catch (const std::exception&) {
            return true;
        }
        return false;
    };
    expect_true("isothermal_electrons.the_valid_combination_passes",
                !refused([](PIC::Config::Parameters&) {}));
    expect_true("isothermal_electrons.cold_is_refused",
                refused([](PIC::Config::Parameters& p) { p.cold_electrons_enabled = true; }));
    expect_true("isothermal_electrons.a_Spitzer_reference_is_refused",
                refused([](PIC::Config::Parameters& p) { p.Spitzer_Te_ref = 1.0e4; }));
    expect_true("isothermal_electrons.conduction_is_refused",
                refused([](PIC::Config::Parameters& p) { p.electron_thermal_diffusivity = 1.0; }));
}

// The driver owns the ledger, even with field subcycling and either integrator.
// Its last magnetic-boundary callback precedes the once-per-ion-step hyper
// corrector; on_iteration_end follows it. Independent full-array energies at
// these two existing production hooks isolate exactly that corrector. A counter
// written only into a copied Parameters, or forgotten at the second run's reset,
// cannot pass this check even if a direct apply_hyper_resistivity test passes.
void test_hyper_energy_survives_the_simulation_driver()
{
    ScopedTemporaryDirectory output("hyper_energy_driver");
    constexpr index_t n = 17;
    const double h = 1.0;
    const double tau = 1.0e-12;
    const auto magnetic_energy = [h](const Grid& grid) {
        double sum = 0.0, correction = 0.0;
        for (size_t i = 0; i < grid.raw_size(); ++i) {
            const double term = grid.raw_get(i).B.get_sqr_len();
            const double y = term - correction;
            const double next = sum + y;
            correction = (next - sum) - y;
            sum = next;
        }
        return sum * h * h * h / (8.0 * PIC::Constants::pi());
    };

    for (auto integrator : {PIC::FieldTimeIntegrator::MidpointPredictorCorrector,
                            PIC::FieldTimeIntegrator::SSPRK3}) {
        for (int substeps : {1, 3}) {
            reset_test_config(h, tau);
            const int group_id = reset_single_ion_group();
            auto& params = PIC::Config::parameters();
            params.field_time_integrator = integrator;
            params.field_substeps = substeps;
            params.cold_electrons_enabled = true;
            params.freeze_empty_cell_field = false;
            params.particle_push_alg = PIC::ParticlePushAlg::Boris;
            params.time_steps = 2;
            params.save_time_steps = 1000000;
            params.grid_size_x = params.grid_size_y = params.grid_size_z = n;
            params.dens_cutoff = 1.0e12;
            params.save_particle_diagnostics = false;
            params.total_particles_num = 1;
            params.hyper_resistivity = 0.002 * 4.0 * PIC::Constants::pi() * std::pow(h, 4)
                                       / (PIC::Constants::c() * PIC::Constants::c() * tau);
            params.hyper_magnetic_energy_change = 7.0;

            for (int run = 0; run < 2; ++run) {
                // Keep the preceding ledger on the second run: simulate itself
                // must reset it. Only the externally owned step index is reset.
                params.current_time_step = 0;
                register_stub_lua_callbacks();
                Grid grid(n, n, n, h);
                const auto az = [](index_t i, index_t j, index_t k) {
                    return i == n / 2 && j == n / 2 && k == n / 2 ? 1.0 : 0.0;
                };
                for (index_t i = 0; i < n; ++i)
                    for (index_t j = 0; j < n; ++j)
                        for (index_t k = 0; k < n; ++k)
                            grid(i, j, k).B = DblVector(0.25 + az(i, j, k) - az(i, j - 1, k),
                                                       -0.125 - az(i, j, k) + az(i - 1, j, k), 0.5);
                Particles particles;
                particles.add(Particle(group_id, DblVector(8.3, 8.3, 8.3), DblVector(0.0, 0.0, 0.0), 1.0e13));
                double before_hyper = std::numeric_limits<double>::quiet_NaN();
                double independently_accumulated = 0.0;
                int observed_steps = 0;
                const std::string tag = "hyper_energy.driver.integrator_"
                    + std::to_string(static_cast<int>(integrator)) + ".substeps_" + std::to_string(substeps)
                    + ".run_" + std::to_string(run);
                auto& lua = get_lua_state();
                lua.set_function("on_iteration_begin", [&]() {
                    if (params.current_time_step == 1)
                        expect_true(tag + ".run_resets_the_ledger", params.hyper_magnetic_energy_change == 0.0);
                });
                lua.set_function("on_set_boundary_MF", [&]() { before_hyper = magnetic_energy(grid); });
                lua.set_function("on_iteration_end", [&]() {
                    const double delta = magnetic_energy(grid) - before_hyper;
                    independently_accumulated += delta;
                    ++observed_steps;
                    expect_true(tag + ".corrector_removes_measurable_energy", delta < -1.0e-5);
                    expect_true(tag + ".finite_ledger", std::isfinite(params.hyper_magnetic_energy_change));
                    expect_near(tag + ".ledger_matches_independent_energy_difference",
                                params.hyper_magnetic_energy_change, independently_accumulated, 1.0e-10);
                });
                try {
                    PIC::simulate(grid, particles);
                } catch (...) {
                    register_stub_lua_callbacks();
                    throw;
                }
                // Remove callbacks capturing this run's grid before it dies.
                register_stub_lua_callbacks();
                expect_true(tag + ".all_ion_steps_observed", observed_steps == params.time_steps);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Checkpoint and restart. Every run below goes through the production driver,
// PIC::simulate(), on the same small case: a 17^3 box with a structured field,
// eight ions in the middle and four more next to the x = h face, moving out of
// it at 1e-3 cm per step so that one leaves the box after each of the steps
// 1..4 and its slot goes on the free list. A split run is compared with the
// run made in one piece exactly: every cell, every particle slot, where the
// next added particles land (the free list), the rows the engine and the
// script append to their files, and a counter held by the Lua script, which
// only the two script hooks can carry across. These serialization checks run
// each session with one thread: guided deposition changes the grouping of
// floating-point additions even between two uninterrupted multithreaded runs.
// The caller's OpenMP settings are restored before the next unrelated test.
namespace checkpoint_case {

constexpr index_t n     = 17;
constexpr index_t steps = 4;
constexpr double  h     = 1.0;
constexpr double  tau   = 1.0e-12;

struct RunResult
{
    Grid                  grid;
    std::vector<Particle> particles;
    std::vector<bool>     inactive;
    size_t                free_slots = 0;
    std::array<double, 4> ledgers{};
    std::string           div_b;
    std::string           whistler;
    std::string           energy_kin;
    std::string           script_rows;
    long long             lua_counter = -1;
};

struct Session
{
    PIC::SimulationOutcome outcome = PIC::SimulationOutcome::Completed;
    index_t                last_step = 0;
    RunResult              result;
};

class DeterministicSession
{
  public:
    DeterministicSession() : threads_(omp_get_max_threads()), dynamic_(omp_get_dynamic())
    {
        omp_get_schedule(&schedule_, &chunk_);
        omp_set_dynamic(0);
        omp_set_num_threads(1);
    }
    ~DeterministicSession()
    {
        omp_set_schedule(schedule_, chunk_);
        omp_set_num_threads(threads_);
        omp_set_dynamic(dynamic_);
    }
    DeterministicSession(const DeterministicSession&) = delete;
    DeterministicSession& operator=(const DeterministicSession&) = delete;

  private:
    int threads_, dynamic_, chunk_;
    omp_sched_t schedule_;
};

std::string read_file(const char* name)
{
    std::ifstream in(name, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

void write_file(const char* name, const std::string& bytes)
{
    std::ofstream(name, std::ios::binary | std::ios::trunc) << bytes;
}

std::string thrown_message(const std::function<void()>& action)
{
    try {
        action();
    } catch (const std::exception& error) {
        return error.what();
    }
    return {};
}

// Cold electrons carry hyper-resistivity (the hyper ledger); warm ones carry
// their energy density between steps in the solver workspace.
void configure_run(bool warm, index_t time_steps = steps)
{
    reset_test_config(h, tau);
    reset_single_ion_group();
    auto& params                     = PIC::Config::parameters();
    params.cold_electrons_enabled    = !warm;
    params.freeze_empty_cell_field   = false;
    params.particle_push_alg         = PIC::ParticlePushAlg::Boris;
    params.time_steps                = time_steps;
    params.save_time_steps           = 3;
    params.grid_size_x = params.grid_size_y = params.grid_size_z = n;
    params.dens_cutoff               = 1.0e12;
    params.save_particle_diagnostics = false;
    params.save_divb_diagnostics     = true;
    params.total_particles_num       = 12;
    if (!warm)
        params.hyper_resistivity = 0.002 * 4.0 * PIC::Constants::pi() * std::pow(h, 4)
                                   / (PIC::Constants::c() * PIC::Constants::c() * tau);
#ifdef OPENPIC_TEST_CHECKPOINT_PAIR2
    params.ohm_law = PIC::OhmLaw::Pair;
    params.scatter_alg = PIC::ScatterAlg::CompatibleQuadratic;
#endif
    params.current_time_step = 0;
}

// The hooks a case script provides: a counter as its state, and a file it
// appends one row to every step. It also names a file it never writes, which
// a resume must remove if it appeared after the checkpoint. `extra` is run
// after the script, to add to it.
void register_script(const std::string& extra = "")
{
    register_stub_lua_callbacks();
    get_lua_state().script(R"(
        ckpt_counter = 0
        function on_iteration_end()
            ckpt_counter = ckpt_counter + 1
            local file = assert(io.open("script_rows.txt", "a"))
            file:write(string.format("step %d\n", ckpt_counter))
            file:close()
        end
        function opic_checkpoint_save()
            return { state = string.format("return %q", ckpt_counter),
                     appended_files = { "script_rows.txt", "never_written.txt" } }
        end
        function opic_checkpoint_restore(text)
            ckpt_counter = load(text, "checkpoint", "t", {})()
        end
    )");
    if (!extra.empty())
        get_lua_state().script(extra);
}

void build(Grid& grid, Particles& particles)
{
    const int group_id = ParticleGroups::get_id_by_name("ion");
    grid               = Grid(n, n, n, h);
    const auto az      = [](index_t i, index_t j, index_t k) {
        return i == n / 2 && j == n / 2 && k == n / 2 ? 1.0 : 0.0;
    };
    for (index_t i = 0; i < n; ++i)
        for (index_t j = 0; j < n; ++j)
            for (index_t k = 0; k < n; ++k)
                grid(i, j, k).B = DblVector(0.25 + az(i, j, k) - az(i, j - 1, k),
                                           -0.125 - az(i, j, k) + az(i - 1, j, k), 0.5);
    const double speed = 1.0e9;
    for (int p = 0; p < 8; ++p)
        particles.add(Particle(group_id, DblVector(7.3 + 0.4 * (p & 1), 7.3 + 0.4 * ((p >> 1) & 1),
                                                   7.3 + 0.4 * ((p >> 2) & 1)),
                               DblVector(speed * (1 + p), -0.5 * speed, 0.25 * speed * p), 1.0e13));
    // speed * tau = 1e-3 cm: particle p crosses x = h during step p + 1.
    for (int p = 0; p < 4; ++p)
        particles.add(Particle(group_id, DblVector(h + (p + 0.5) * speed * tau, 8.0, 8.0),
                               DblVector(-speed, 0.0, 0.0), 1.0e13));
}

RunResult collect(Grid& grid, Particles& particles)
{
    RunResult result;
    result.grid = grid;
    for (index_t p = 0; p < particles.size(); ++p)
        result.inactive.push_back(particles.is_inactive(p));
    result.free_slots = particles.free_slot_count();
    // Where add() puts new particles is the free list's order.
    const int group_id = ParticleGroups::get_id_by_name("ion");
    for (int p = 0; p < 3; ++p)
        particles.add(Particle(group_id, DblVector(5.0 + p, 5.0, 5.0), DblVector(), 1.0e13));
    for (index_t p = 0; p < particles.size(); ++p)
        result.particles.push_back(particles[p]);
    const auto& params = PIC::Config::parameters();
    result.ledgers     = {params.resistive_dissipation, params.hyper_magnetic_energy_change,
                          params.electron_energy_floor_input, params.electron_heat_dropped};
    result.div_b       = read_file("div_b.txt");
    result.whistler    = read_file("whistler_margin.txt");
    result.energy_kin  = read_file("energy_kin.txt");
    result.script_rows = read_file("script_rows.txt");
    result.lua_counter = get_lua_state().get<long long>("ckpt_counter");
    return result;
}

// One session of a new process: the script runs again and builds everything
// from scratch, the Lua counter back at zero.
Session run_session(bool warm, const PIC::Checkpoint::Options& options, index_t time_steps = steps,
                    const std::string& extra = "")
{
    const DeterministicSession deterministic;
    configure_run(warm, time_steps);
    register_script(extra);
    PIC::Checkpoint::configure(options);
    Grid      grid;
    Particles particles;
    build(grid, particles);
    Session session;
    session.outcome   = PIC::simulate(grid, particles);
    session.last_step = PIC::Config::current_time_step();
    session.result    = collect(grid, particles);
    return session;
}

PIC::Checkpoint::Options stop_after(index_t step, bool resume = false)
{
    PIC::Checkpoint::Options options;
    options.stop_after_step = step;
    options.resume          = resume;
    return options;
}

PIC::Checkpoint::Options resume_to_end()
{
    PIC::Checkpoint::Options options;
    options.resume = true;
    return options;
}

// Leaves the process as the other tests expect it: no stop requested, the
// default Ctrl+C, and a script without the checkpoint hooks.
class Cleanup
{
  public:
    Cleanup() = default;
    ~Cleanup()
    {
        PIC::Checkpoint::configure({});
        std::signal(SIGINT, SIG_DFL);
        try {
            register_stub_lua_callbacks();
            get_lua_state().script("opic_checkpoint_save, opic_checkpoint_restore, ckpt_counter = nil, nil, nil");
        } catch (...) {
        }
    }
    Cleanup(const Cleanup&)            = delete;
    Cleanup& operator=(const Cleanup&) = delete;
};

RunResult straight_run(bool warm, index_t time_steps = steps)
{
    ScopedTemporaryDirectory output("checkpoint_straight");
    Cleanup                  cleanup;
    const Session            session = run_session(warm, {}, time_steps);
    expect_true("checkpoint.straight_run_completes", session.outcome == PIC::SimulationOutcome::Completed);
    return session.result;
}

void expect_same_run(const std::string& tag, const RunResult& split, const RunResult& straight,
                     index_t expected_steps)
{
    expect_true(tag + ".grid_bitwise_equal", split.grid == straight.grid);
#ifdef OPENPIC_TEST_CHECKPOINT_PAIR2
    expect_true(tag + ".mass_state_present", split.grid.particle_mass.has_value() && straight.grid.particle_mass.has_value());
    if (split.grid.particle_mass && straight.grid.particle_mass) {
        expect_true(tag + ".mass_grid_complete", split.grid.particle_mass->moments.size() == split.grid.raw_size());
        expect_true(tag + ".mass_deposit_bitwise_equal", split.grid.particle_mass->moments == straight.grid.particle_mass->moments);
    }
#endif
    bool particles_equal = split.particles.size() == straight.particles.size()
                           && split.inactive == straight.inactive && split.free_slots == straight.free_slots;
    for (size_t p = 0; particles_equal && p < split.particles.size(); ++p) {
        const Particle& a = split.particles[p];
        const Particle& b = straight.particles[p];
        particles_equal   = a.r == b.r && a.v == b.v && a.ni == b.ni && a.group_id == b.group_id;
    }
    expect_true(tag + ".particles_and_free_slots_equal", particles_equal);
    expect_true(tag + ".particles_left_the_box", straight.free_slots > 0);
    // Retain the existing ledger tolerance. A checkpoint that lost these sums
    // would leave only the resumed session's share, off by far more than
    // rounding. Grid, particles and diagnostic rows remain exact comparisons.
    bool ledgers_equal = true;
    for (size_t i = 0; i < split.ledgers.size(); ++i)
        ledgers_equal = ledgers_equal
                        && std::abs(split.ledgers[i] - straight.ledgers[i])
                               <= 1.0e-12 * std::max(std::abs(split.ledgers[i]), std::abs(straight.ledgers[i]));
    expect_true(tag + ".ledgers_equal", ledgers_equal);
    expect_true(tag + ".div_b_rows_equal", !straight.div_b.empty() && split.div_b == straight.div_b);
    expect_true(tag + ".whistler_rows_equal", !straight.whistler.empty() && split.whistler == straight.whistler);
    expect_true(tag + ".energy_kin_rows_equal", !straight.energy_kin.empty() && split.energy_kin == straight.energy_kin);
    expect_true(tag + ".script_rows_equal", !straight.script_rows.empty() && split.script_rows == straight.script_rows);
    expect_true(tag + ".lua_state_carried",
                straight.lua_counter == expected_steps && split.lua_counter == expected_steps);
}

} // namespace checkpoint_case

// A run split after step 2 is the run made in one piece. Between the sessions
// junk rows are appended to div_b.txt and to the script's own file, and the
// file the script names but never writes appears: that is what a session that
// crashed after writing its checkpoint leaves behind. The resumed run has to
// cut the rows off and remove the file.
void test_checkpoint_resume_reproduces_the_uninterrupted_run()
{
    using namespace checkpoint_case;
    for (const bool warm : {false, true}) {
        const std::string tag      = std::string("checkpoint_resume.") + (warm ? "warm" : "cold_hyper");
        const RunResult   straight = straight_run(warm);
        expect_true(tag + ".hyper_ledger_nonzero", warm || straight.ledgers[1] != 0.0);

        ScopedTemporaryDirectory output("checkpoint_split");
        Cleanup                  cleanup;
        const Session            first = run_session(warm, stop_after(2));
        expect_true(tag + ".first_session_stops", first.outcome == PIC::SimulationOutcome::Checkpointed);
        expect_true(tag + ".stops_after_step_2", first.last_step == 2);
        expect_true(tag + ".checkpoint_written", std::filesystem::exists(PIC::Checkpoint::file_name));
        expect_true(tag + ".no_temporary_left",
                    !std::filesystem::exists(std::string(PIC::Checkpoint::file_name) + ".tmp"));

        std::ofstream("div_b.txt", std::ios::app) << "row of a session that crashed\n";
        std::ofstream("script_rows.txt", std::ios::app) << "row of a session that crashed\n";
        std::ofstream("never_written.txt") << "written after the checkpoint\n";

        const Session second = run_session(warm, resume_to_end());
        expect_true(tag + ".second_session_completes", second.outcome == PIC::SimulationOutcome::Completed);
        // A later -resume would otherwise compute steps 3.. again over the
        // finished outputs.
        expect_true(tag + ".finished_run_deletes_checkpoint", !std::filesystem::exists(PIC::Checkpoint::file_name));
        expect_true(tag + ".file_born_after_checkpoint_removed", !std::filesystem::exists("never_written.txt"));
        expect_same_run(tag, second.result, straight, steps);
    }
}

// Each way a session can end with a checkpoint, and the one where it must
// not: a resumed session that stops again (three sessions of 1 + 2 + 1
// steps), Ctrl+C during step 2 (raised from the script, where a real one
// lands on any thread between two checks), a stop time already past when the
// run starts, and a stop requested at the last step, where the run is simply
// complete and no checkpoint is written.
void test_checkpoint_sessions_chain_and_every_stop_reason()
{
    using namespace checkpoint_case;
    const RunResult straight = straight_run(false);

    {
        const std::string        tag = "checkpoint_chain";
        ScopedTemporaryDirectory output(tag);
        Cleanup                  cleanup;
        const Session            first = run_session(false, stop_after(1));
        expect_true(tag + ".first_stops_after_step_1",
                    first.outcome == PIC::SimulationOutcome::Checkpointed && first.last_step == 1);
        const Session second = run_session(false, stop_after(3, true));
        expect_true(tag + ".resumed_session_stops_again_after_step_3",
                    second.outcome == PIC::SimulationOutcome::Checkpointed && second.last_step == 3);
        expect_true(tag + ".no_temporary_left",
                    !std::filesystem::exists(std::string(PIC::Checkpoint::file_name) + ".tmp"));
        const Session third = run_session(false, resume_to_end());
        expect_true(tag + ".third_completes", third.outcome == PIC::SimulationOutcome::Completed);
        expect_true(tag + ".finished_run_deletes_checkpoint", !std::filesystem::exists(PIC::Checkpoint::file_name));
        expect_same_run(tag, third.result, straight, steps);
    }

    {
        const std::string        tag = "checkpoint_ctrl_c";
        ScopedTemporaryDirectory output(tag);
        Cleanup                  cleanup;
        get_lua_state().set_function("raise_interrupt", [] { std::raise(SIGINT); });
        // A stop time far ahead: the session is checkpointed, as with -stop-at,
        // but only Ctrl+C can end it early.
        PIC::Checkpoint::Options options;
        options.stop_at            = std::chrono::system_clock::now() + std::chrono::hours(24);
        const std::string ctrl_c   = R"(
            local counted = on_iteration_end
            function on_iteration_end()
                counted()
                if ckpt_counter == 2 then raise_interrupt() end
            end
        )";
        const Session first        = run_session(false, options, steps, ctrl_c);
        expect_true(tag + ".stops_after_step_2",
                    first.outcome == PIC::SimulationOutcome::Checkpointed && first.last_step == 2);
        const Session second = run_session(false, resume_to_end());
        expect_true(tag + ".resumed_completes", second.outcome == PIC::SimulationOutcome::Completed);
        expect_same_run(tag, second.result, straight, steps);
        get_lua_state().script("raise_interrupt = nil");
    }

    {
        const std::string        tag = "checkpoint_stop_time_past";
        ScopedTemporaryDirectory output(tag);
        Cleanup                  cleanup;
        PIC::Checkpoint::Options options;
        options.stop_at     = std::chrono::system_clock::now() - std::chrono::hours(1);
        const Session first = run_session(false, options);
        expect_true(tag + ".stops_after_step_1",
                    first.outcome == PIC::SimulationOutcome::Checkpointed && first.last_step == 1);
        const Session second = run_session(false, resume_to_end());
        expect_true(tag + ".resumed_completes", second.outcome == PIC::SimulationOutcome::Completed);
        expect_same_run(tag, second.result, straight, steps);
    }

    {
        const std::string        tag = "checkpoint_stop_at_last_step";
        ScopedTemporaryDirectory output(tag);
        Cleanup                  cleanup;
        const Session            only = run_session(false, stop_after(steps));
        expect_true(tag + ".completes", only.outcome == PIC::SimulationOutcome::Completed && only.last_step == steps);
        expect_true(tag + ".writes_no_checkpoint", !std::filesystem::exists(PIC::Checkpoint::file_name));
        expect_same_run(tag, only.result, straight, steps);
    }
}

// The frame named for a step stands wholly at step*tau: its bytes are those of
// the state the run ends the step with, E, Ue and eta rebuilt from it the way
// the loop rebuilds them. While the frame was written between the two halves
// of the field advance, its B and E stood half a step back and the two dumps
// differed. Writing the frame changes nothing else: a run that saves every step
// ends where one that saves only the last does, bit for bit.
void test_frame_stands_at_the_end_of_the_step()
{
    using namespace checkpoint_case;
    for (const bool warm : {false, true}) {
        const std::string tag = std::string("frame_at_step_end.") + (warm ? "warm" : "cold_hyper");

        // The frame of the last step and its rebuild from the final state are
        // taken only when `frame` is given.
        const auto run = [&](index_t save_every, std::string* frame, std::string* rebuilt) {
            ScopedTemporaryDirectory   output("frame_at_step_end");
            Cleanup                    cleanup;
            const DeterministicSession deterministic;
            configure_run(warm);
            auto& params           = PIC::Config::parameters();
            params.save_time_steps = save_every;
            params.save_whole_grid = true;
            register_script();
            PIC::Checkpoint::configure({});
            Grid      grid;
            Particles particles;
            build(grid, particles);
            expect_true(tag + ".completes", PIC::simulate(grid, particles) == PIC::SimulationOutcome::Completed);
            const RunResult result = collect(grid, particles);
            if (frame) {
                const std::string name = create_out_file_name(
                    SaveAllGrid(ParticleGroups::all_particles_name).name(), "grd", PIC::Config::current_time_step());
                *frame = read_file(name.c_str());
                std::filesystem::remove(name);
                std::vector<double> Te(grid.raw_size());
                for (index_t i = 0; i < grid.raw_size(); ++i)
                    Te[i] = grid.raw_get_unchecked(i).Te;
                PIC::SolverWorkspace workspace;
                PIC::update_Spitzer_coefficients(grid, params, workspace);
                PIC::calc_electrons_velocity(grid, params, workspace);
                PIC::calc_electric_field(grid, params, workspace, 0.0);
                for (index_t i = 0; i < grid.raw_size(); ++i)
                    grid.raw_get_unchecked(i).Te = Te[i];
                save_grid(grid, grid, ParticleGroups::all_particles_name);
                *rebuilt = read_file(name.c_str());
            }
            return result;
        };

        std::string     frame, rebuilt;
        const RunResult every = run(1, &frame, &rebuilt);
        const RunResult last  = run(steps, nullptr, nullptr);
        expect_true(tag + ".frame_written", !frame.empty());
        expect_true(tag + ".frame_is_the_step_end_state", frame == rebuilt);

        // div_b.txt is left out: its half-step rows exist only on save steps.
        // energy_kin.txt too gets a row per save step; the last must agree.
        expect_true(tag + ".grid_bitwise_equal", every.grid == last.grid);
        bool particles_equal = every.particles.size() == last.particles.size() && every.inactive == last.inactive
                               && every.free_slots == last.free_slots;
        for (size_t p = 0; particles_equal && p < every.particles.size(); ++p) {
            const Particle& a = every.particles[p];
            const Particle& b = last.particles[p];
            particles_equal   = a.r == b.r && a.v == b.v && a.ni == b.ni && a.group_id == b.group_id;
        }
        expect_true(tag + ".particles_equal", particles_equal);
        expect_true(tag + ".ledgers_equal", every.ledgers == last.ledgers);
        expect_true(tag + ".whistler_rows_equal", !last.whistler.empty() && every.whistler == last.whistler);
        const auto last_row = [](const std::string& text) {
            const size_t end = text.find_last_not_of('\n');
            return end == std::string::npos ? std::string() : text.substr(text.rfind('\n', end) + 1);
        };
        expect_true(tag + ".last_energy_kin_row_equal",
                    !last.energy_kin.empty() && last_row(every.energy_kin) == last_row(last.energy_kin));
        expect_true(tag + ".script_rows_equal", every.script_rows == last.script_rows);
    }
}

// What a resume must refuse, and that a refused attempt leaves the checkpoint
// usable: no checkpoint at all, a changed configuration (the error names the
// changed line), a foreign file, a file cut short at its end and in its
// middle. After all of them the same checkpoint still resumes to the run made
// in one piece -- twice, the second time with more steps than the first
// session planned, which is the one change a resume allows. The finished run
// deletes the checkpoint, so the second time it is put back.
void test_checkpoint_resume_refuses_what_it_cannot_continue()
{
    using namespace checkpoint_case;
    const RunResult straight      = straight_run(false);
    const RunResult straight_long = straight_run(false, 6);

    {
        ScopedTemporaryDirectory output("checkpoint_missing");
        Cleanup                  cleanup;
        const std::string        message = thrown_message([] { run_session(false, resume_to_end()); });
        expect_true("checkpoint_missing.refused", message.find("no checkpoint.opic") != std::string::npos);
    }

    const std::string tag = "checkpoint_refusals";
    ScopedTemporaryDirectory output(tag);
    Cleanup                  cleanup;
    run_session(false, stop_after(2));
    const std::string saved = read_file(PIC::Checkpoint::file_name);
    expect_true(tag + ".checkpoint_written", !saved.empty());

    const std::string changed = thrown_message([] {
        const DeterministicSession deterministic;
        configure_run(false);
        PIC::Config::parameters().dens_cutoff = 2.0e12;
        register_script();
        PIC::Checkpoint::configure(resume_to_end());
        Grid      grid;
        Particles particles;
        build(grid, particles);
        PIC::simulate(grid, particles);
    });
    expect_true(tag + ".changed_configuration_refused", changed.find("different configuration") != std::string::npos);
    expect_true(tag + ".changed_line_named", changed.find("density cutoff") != std::string::npos);

    std::string foreign = saved;
    foreign[0]          = 'X';
    write_file(PIC::Checkpoint::file_name, foreign);
    expect_true(tag + ".foreign_file_refused",
                thrown_message([] { run_session(false, resume_to_end()); }).find("not an OpenPIC checkpoint")
                    != std::string::npos);

    write_file(PIC::Checkpoint::file_name, saved.substr(0, saved.size() - 4));
    expect_true(tag + ".missing_end_refused",
                thrown_message([] { run_session(false, resume_to_end()); }).find("no end marker")
                    != std::string::npos);

    write_file(PIC::Checkpoint::file_name, saved.substr(0, saved.size() / 2));
    expect_true(tag + ".truncated_refused",
                thrown_message([] { run_session(false, resume_to_end()); }).find("checkpoint") != std::string::npos);

    write_file(PIC::Checkpoint::file_name, saved);
    const Session resumed = run_session(false, resume_to_end());
    expect_true(tag + ".resumes_after_refusals", resumed.outcome == PIC::SimulationOutcome::Completed);
    expect_same_run(tag + ".after_refusals", resumed.result, straight, steps);

    // The same checkpoint once more, now to step 6: the rows the completed
    // session wrote after step 2 are cut back first.
    expect_true(tag + ".finished_run_deletes_checkpoint", !std::filesystem::exists(PIC::Checkpoint::file_name));
    write_file(PIC::Checkpoint::file_name, saved);
    const Session longer = run_session(false, resume_to_end(), 6);
    expect_true(tag + ".longer_run_accepted", longer.outcome == PIC::SimulationOutcome::Completed && longer.last_step == 6);
    expect_same_run(tag + ".longer", longer.result, straight_long, 6);
}

// A resume by other code is refused even when the configuration is the same.
// The script loads a module from the case directory; editing it between the
// sessions, deleting it, or a checkpoint written by another program (its
// recorded program hash altered here) each stop the resume with the cause
// named. With the code as it was, the same checkpoint resumes to the run made
// in one piece.
void test_checkpoint_resume_refuses_changed_code()
{
    using namespace checkpoint_case;
    const RunResult straight = straight_run(false);

    const std::string        tag = "checkpoint_changed_code";
    ScopedTemporaryDirectory output(tag);
    Cleanup                  cleanup;
    sol::state&              lua         = get_lua_state();
    const std::string        module_path = lua["package"]["path"];
    lua["package"]["path"]               = "./?.lua;" + module_path;
    struct RestorePath
    {
        sol::state&        lua;
        const std::string& path;
        ~RestorePath()
        {
            lua["package"]["path"]                       = path;
            lua["package"]["loaded"]["ckpt_test_module"] = sol::lua_nil;
            lua["ckpt_test_value"]                       = sol::lua_nil;
        }
    } restore_path{lua, module_path};

    const char*       module = "ckpt_test_module.lua";
    const std::string extra  = "ckpt_test_value = require('ckpt_test_module')";
    write_file(module, "return 1\n");
    run_session(false, stop_after(2), steps, extra);
    const std::string saved = read_file(PIC::Checkpoint::file_name);
    expect_true(tag + ".module_recorded", saved.find("module ckpt_test_module ") != std::string::npos);

    write_file(module, "return 2\n");
    const std::string edited = thrown_message([&] { run_session(false, resume_to_end(), steps, extra); });
    expect_true(tag + ".edited_module_refused",
                edited.find("ckpt_test_module") != std::string::npos && edited.find("has changed") != std::string::npos);

    std::filesystem::remove(module);
    const std::string removed = thrown_message([&] { run_session(false, resume_to_end(), steps, extra); });
    expect_true(tag + ".removed_module_refused", removed.find("no longer on the module path") != std::string::npos);

    write_file(module, "return 1\n");
    std::string  other_program = saved;
    const size_t hash_at       = other_program.find("program ") + sizeof("program ") - 1;
    other_program[hash_at]     = other_program[hash_at] == '0' ? '1' : '0';
    write_file(PIC::Checkpoint::file_name, other_program);
    expect_true(tag + ".other_program_refused",
                thrown_message([&] { run_session(false, resume_to_end(), steps, extra); })
                        .find("another build of the program")
                    != std::string::npos);

    write_file(PIC::Checkpoint::file_name, saved);
    const Session resumed = run_session(false, resume_to_end(), steps, extra);
    expect_true(tag + ".same_code_resumes", resumed.outcome == PIC::SimulationOutcome::Completed);
    expect_same_run(tag + ".same_code", resumed.result, straight, steps);
}

// Runs the checkpoint cannot carry are refused before the first step, not
// discovered wrong after the resume.
void test_checkpoint_refuses_unsupported_runs()
{
    using namespace checkpoint_case;
    {
        ScopedTemporaryDirectory output("checkpoint_no_hooks");
        Cleanup                  cleanup;
        const std::string        message = thrown_message([] {
            const DeterministicSession deterministic;
            configure_run(false);
            register_stub_lua_callbacks();
            get_lua_state().script("opic_checkpoint_save, opic_checkpoint_restore = nil, nil");
            PIC::Checkpoint::configure(stop_after(2));
            Grid      grid;
            Particles particles;
            build(grid, particles);
            PIC::simulate(grid, particles);
        });
        expect_true("checkpoint_no_hooks.refused", message.find("opic_checkpoint_save") != std::string::npos);
        expect_true("checkpoint_no_hooks.before_any_step", !std::filesystem::exists("div_b.txt")
                                                               && !std::filesystem::exists(PIC::Checkpoint::file_name));
    }

    Cleanup cleanup;
    register_script();
    PIC::Config::Parameters params;
    expect_true("checkpoint_supported.plain", thrown_message([&] { PIC::Checkpoint::require_supported(params); }).empty());

    params.save_energy_budget = true;
    expect_true("checkpoint_energy_budget.refused",
                thrown_message([&] { PIC::Checkpoint::require_supported(params); }).find("save_energy_budget")
                    != std::string::npos);
    params.save_energy_budget = false;

    const auto set_stages = [](const char* value) {
#ifdef _WIN32
        _putenv_s("OPENPIC_NATIVE_STAGE_DIAGNOSTICS", value);
#else
        if (*value)
            setenv("OPENPIC_NATIVE_STAGE_DIAGNOSTICS", value, 1);
        else
            unsetenv("OPENPIC_NATIVE_STAGE_DIAGNOSTICS");
#endif
    };
    const char* before       = std::getenv("OPENPIC_NATIVE_STAGE_DIAGNOSTICS");
    const std::string saved  = before ? before : "";
    set_stages("1");
    const std::string stages = thrown_message([&] { PIC::Checkpoint::require_supported(params); });
    set_stages("0");
    const std::string off    = thrown_message([&] { PIC::Checkpoint::require_supported(params); });
    set_stages(saved.c_str());
    expect_true("checkpoint_stage_diagnostics.refused", stages.find("OPENPIC_NATIVE_STAGE_DIAGNOSTICS") != std::string::npos);
    expect_true("checkpoint_stage_diagnostics.zero_accepted", off.empty());
}

// -stop-at HH:MM names the next such moment in local time, within a day.
void test_checkpoint_stop_at_reads_local_time()
{
    const auto now = std::chrono::system_clock::now();
    for (const char* text : {"00:00", "07:05", "23:59"}) {
        std::chrono::system_clock::time_point when;
        const std::string message = checkpoint_case::thrown_message([&] { when = PIC::Checkpoint::next_local_time(text); });
        // 25 h: a day that gains an hour when daylight saving ends.
        expect_true(std::string("checkpoint_stop_at.accepts_") + text,
                    message.empty() && when > now && when <= now + std::chrono::hours(25));
    }
    for (const char* text : {"24:00", "23:60", "2300", "23:00x", "23-00", "-1:00", "23:", ""})
        expect_true(std::string("checkpoint_stop_at.rejects_\"") + text + "\"",
                    !checkpoint_case::thrown_message([&] { PIC::Checkpoint::next_local_time(text); }).empty());
}

// The hooks the case library itself defines (sim/lib/groups/callbacks.lua),
// not a stand-in. A state is restored into one installation, saved, restored
// into a fresh one -- what a new session is -- and saved again: the text must
// come back unchanged and every value exact, including floats with no short
// decimal form, nil, booleans and the table of inflow planes still waiting.
// The state restored first is one a build that still measured the cavity wall
// during the run would have written: its observer's fields must be accepted
// and dropped, and only energy.txt is left for the engine to cut back.
void test_checkpoint_hooks_of_the_case_library_round_trip()
{
    checkpoint_case::Cleanup cleanup;
    sol::state&              lua = get_lua_state();
    const auto               lib = std::filesystem::path(OPENPIC_TEST_SOURCE_DIR) / "sim/lib";
    lua["checkpoint_test_path"]  = (lib / "groups/?.lua").generic_string() + ";" + (lib / "?.lua").generic_string()
                                  + ";" + lua["package"]["path"].get<std::string>();
    lua.script(R"(
        local saved_path = package.path
        package.path = checkpoint_test_path
        local modules = { "callbacks", "diag", "state_schema", "utils", "em_field", "print_mpi" }
        local ok, err = pcall(function()
            local callbacks = require("callbacks")
            local diag      = require("diag")
            local state     = { groups = { { name = "bg", role = "background" } } }

            callbacks.install(state)
            local fresh = load(opic_checkpoint_save().state, "fresh", "t", {})()
            ckpt_fresh_ok = fresh.inflow_accum == nil and #fresh.inflow_pending == 0
                            and fresh.inflow_warned == false

            opic_checkpoint_restore([[return {
                inflow_accum = 1/3, inflow_warned = true, inflow_lost_warned = false,
                inflow_pending = { 0.1 + 0.2, -2.5e-300, 7 },
                floor_announced = true, cavity_live_stem = "cavity_wall_live_001",
                cavity_live_failed = false, cavity_live_last_step = 42 }]])
            local first = opic_checkpoint_save()

            callbacks.install(state)
            diag.floor_announced = nil
            opic_checkpoint_restore(first.state)
            local second = opic_checkpoint_save()

            local s = load(second.state, "second", "t", {})()
            ckpt_text_same = second.state == first.state
            ckpt_values_exact = s.inflow_accum == 1/3 and s.inflow_warned == true and s.inflow_lost_warned == false
                and #s.inflow_pending == 3 and s.inflow_pending[1] == 0.1 + 0.2
                and s.inflow_pending[2] == -2.5e-300 and s.inflow_pending[3] == 7
                and s.floor_announced == true and s.cavity_live_stem == nil
                and s.cavity_live_failed == nil and s.cavity_live_last_step == nil
            ckpt_files = table.concat(second.appended_files, "|")
        end)
        for _, name in ipairs(modules) do package.loaded[name] = nil end
        package.path = saved_path
        if not ok then error(err, 0) end
    )");
    expect_true("checkpoint_library_hooks.fresh_state", lua.get<bool>("ckpt_fresh_ok"));
    expect_true("checkpoint_library_hooks.text_unchanged", lua.get<bool>("ckpt_text_same"));
    expect_true("checkpoint_library_hooks.values_exact", lua.get<bool>("ckpt_values_exact"));
    expect_true("checkpoint_library_hooks.appended_files",
                lua.get<std::string>("ckpt_files") == "energy.txt");
    lua.script("ckpt_fresh_ok, ckpt_text_same, ckpt_values_exact, ckpt_files, checkpoint_test_path = nil");
}

// The two things an empty cell can be. Until 2026-08-22 the solver asked one
// question -- is there plasma here -- and a planet's interior and a swept-out
// cavity both answered no, so both had their field held: E is zeroed on every
// face such a cell touches, and Faraday, which moves B by -c*curl(E), then
// leaves the B inside exactly where it was. Holding a body is what makes it an
// inner boundary carrying its own dipole. Holding a cavity is a claim about
// the plasma that nothing measured, and it builds a rim, a surface across
// which E falls to zero over a single face, where dB/dt ~ c*E/h -- an
// expression the time step does not enter, so no shortening of the step
// reaches it.
//
// field_is_held now asks two questions, and this test fixes all three answers:
// a floored cell held while freeze_empty_cell_field is on, the same cell live
// with the flag off, and a solid cell held either way. The last is what a
// dipole case rests on and the one answer that must never turn on a flag.
void test_empty_cell_field_rule()
{
    const double h = 1.0;
    // tau such that ctau_2h = c*tau/(2h) = 1: dB is then the raw curl of E.
    const double tau = 2.0 * h / PIC::Constants::c();
    reset_test_config(h, tau);

    constexpr index_t n = 12;

    // A body is a block, not a cell. B lives on cell edges, and an edge of a
    // lone held cell is shared with neighbours whose own faces still carry an
    // E, so its B would move whatever the rule says. The innermost cell of a
    // 3x3x3 block is enclosed on every side, which makes its B a statement
    // about the rule rather than about the stencil.
    constexpr index_t c0 = 6;

    // Random B: its curl is what drives UE and then Ohm's law, and the curl of
    // a smooth field can vanish where the curl of noise does not.
    std::mt19937                           gen(20260822u);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);

    Grid seed(n, n, n, h);
    for (size_t i = 0; i < seed.raw_size(); ++i) {
        Cell& cell = seed.raw_get(i);
        cell.NP    = 1.0;
        cell.eta   = 1.0e-3;
        cell.B     = DblVector(dist(gen), dist(gen), dist(gen));
    }

    enum class Mark { floored, solid };

    // One run: mark the block, ask for a rule, and report the largest |E| on
    // any face the block touches, the B the block's innermost cell ends with,
    // and the B of a cell far outside it.
    const auto run = [&](Mark mark, bool freeze, double& worst_face_E, DblVector& B_centre, DblVector& B_far) {
        Grid grid = seed;
        for (index_t i = c0 - 1; i <= c0 + 1; ++i)
            for (index_t j = c0 - 1; j <= c0 + 1; ++j)
                for (index_t k = c0 - 1; k <= c0 + 1; ++k) {
                    if (mark == Mark::floored)
                        grid(i, j, k).set_floored(true);
                    else
                        grid(i, j, k).set_solid(true);
                }

        PIC::Config::parameters().freeze_empty_cell_field = freeze;

        PIC::SolverWorkspace ws;
        PIC::calc_electrons_velocity(grid, PIC::Config::parameters(), ws);
        PIC::calc_electric_field(grid, PIC::Config::parameters(), ws, tau);

        // Six faces per block cell: the three the cell owns, on its low sides,
        // and the three its high-side neighbours own.
        worst_face_E = 0.0;
        for (index_t i = c0 - 1; i <= c0 + 1; ++i)
            for (index_t j = c0 - 1; j <= c0 + 1; ++j)
                for (index_t k = c0 - 1; k <= c0 + 1; ++k) {
                    const Cell& cell = grid(i, j, k);
                    worst_face_E     = std::max(worst_face_E, std::fabs(cell.E.x));
                    worst_face_E     = std::max(worst_face_E, std::fabs(cell.E.y));
                    worst_face_E     = std::max(worst_face_E, std::fabs(cell.E.z));
                    worst_face_E     = std::max(worst_face_E, std::fabs(grid(i + 1, j, k).E.x));
                    worst_face_E     = std::max(worst_face_E, std::fabs(grid(i, j + 1, k).E.y));
                    worst_face_E     = std::max(worst_face_E, std::fabs(grid(i, j, k + 1).E.z));
                }

        PIC::calc_magnetic_field_half_time(grid, PIC::Config::parameters(), ws);
        B_centre = grid(c0, c0, c0).B;
        B_far    = grid(2, 2, 2).B;
    };

    double    E_held = 0.0, E_live = 0.0, E_solid = 0.0;
    DblVector B_held, B_live, B_solid, far_held, far_live, far_solid;

    run(Mark::floored, true, E_held, B_held, far_held);
    run(Mark::floored, false, E_live, B_live, far_live);
    run(Mark::solid, false, E_solid, B_solid, far_solid);

    const DblVector& B0 = seed(c0, c0, c0).B;

    // The flag on: what every run before 2026-08-22 did, and what those runs
    // have to keep doing to stay reproducible.
    expect_near("empty_cell_field.floored_and_held.E_is_zero", E_held, 0.0, 0.0);
    expect_vector_near("empty_cell_field.floored_and_held.B_does_not_move", B_held, B0, 0.0);

    // The flag off: Ohm's law runs there, on the floored density, and Faraday
    // moves what it produces. Both halves are asserted -- an E left at zero
    // would mean the flag had merely moved the hold elsewhere.
    expect_true("empty_cell_field.floored_and_live.E_is_not_zero", E_live > 1.0e-12);
    expect_true("empty_cell_field.floored_and_live.B_moves",
                std::fabs(B_live.x - B0.x) + std::fabs(B_live.y - B0.y) + std::fabs(B_live.z - B0.z) > 1.0e-12);

    // A body is held whatever a case asks for. This is the guarantee a dipole
    // rests on, and the reason solid() is set by the deck instead of being
    // read off the density.
    expect_near("empty_cell_field.solid_with_the_flag_off.E_is_zero", E_solid, 0.0, 0.0);
    expect_vector_near("empty_cell_field.solid_with_the_flag_off.B_does_not_move", B_solid, B0, 0.0);

    // And the flag reaches the emptied region and the rim around it, nothing
    // further: three cells away the two runs are bit for bit the same.
    expect_vector_near("empty_cell_field.far_from_the_block_nothing_changes", far_live, far_held, 0.0);

    PIC::Config::parameters().freeze_empty_cell_field = true;
}

// CIC partition of unity: gathering a uniform field at any interior point
// must reproduce the constant exactly (weights sum to 1) for every staggering.
void test_gather_partition_of_unity()
{
    reset_test_config(1.0, 1.0e-6);

    const DblVector F0(1.7, -2.3, 0.9);
    const double    NP0 = 3.7;

    Grid grid(8, 8, 8, 1.0);
    for (size_t i = 0; i < grid.raw_size(); ++i) {
        Cell& cell = grid.raw_get(i);
        cell.E     = F0;
        cell.B     = F0;
        cell.NP    = NP0;
    }

    const std::vector<DblVector> points = {
        DblVector(3.5, 3.5, 3.5),  // cell centre
        DblVector(3.0, 3.5, 3.5),  // on a face
        DblVector(3.21, 3.47, 3.83),
        DblVector(2.5, 4.5, 3.5),
    };

    for (size_t pi = 0; pi < points.size(); ++pi) {
        const std::string prefix = "gather_unity.point_" + std::to_string(pi);

        DblVector out;
        PIC::gather_face(grid, points[pi], &Cell::E, out);
        expect_vector_near(prefix + ".face_E", out, F0, 1.0e-12, 1.0e-13);

        PIC::gather_edge(grid, points[pi], &Cell::B, out);
        expect_vector_near(prefix + ".edge_B", out, F0, 1.0e-12, 1.0e-13);

        const double np = PIC::gather_center(grid, points[pi], &Cell::NP);
        expect_near(prefix + ".center_NP", np, NP0, 1.0e-12, 1.0e-13);
    }
}

// Face-momentum identity behind set_grid_UP: the scatter deposits UP = v*w
// and UP_NP = w on the same faces, so UP/UP_NP must equal the particle
// velocity on every touched face (this is exactly the normalization
// finalize_main_grid performs).
void test_scatter_face_velocity()
{
    reset_test_config(1.0, 1.0e-12);
    const int group_id = reset_single_ion_group();

    const DblVector velocity(1.5e3, -2.5e3, 3.5e3);
    const Particle  particle(group_id, DblVector(3.37, 3.62, 3.18), velocity, 4.0);

    PIC::DensityGrid density_grid(8, 8, 8, 1.0);
    PIC::scatter_particle_snapshot(particle, density_grid);

    int touched_faces = 0;
    for (size_t i = 0; i < density_grid.raw_size(); ++i) {
        const Density& node = density_grid.raw_get(i);
        if (node.UP_NP.x > 1.0e-9) {
            expect_near("scatter_face_v.x_" + std::to_string(i), node.UP.x / node.UP_NP.x, velocity.x, 1.0e-9, 1.0e-12);
            ++touched_faces;
        }
        if (node.UP_NP.y > 1.0e-9) {
            expect_near("scatter_face_v.y_" + std::to_string(i), node.UP.y / node.UP_NP.y, velocity.y, 1.0e-9, 1.0e-12);
            ++touched_faces;
        }
        if (node.UP_NP.z > 1.0e-9) {
            expect_near("scatter_face_v.z_" + std::to_string(i), node.UP.z / node.UP_NP.z, velocity.z, 1.0e-9, 1.0e-12);
            ++touched_faces;
        }
    }
    expect_true("scatter_face_v.faces_touched", touched_faces >= 24); // 8 faces per component
}

// Thomas sweep against a dense Gaussian elimination on the same tridiagonal
// system, including the Dirichlet endpoint handling from T_old.
void test_Thomas_vs_dense()
{
    const int    K     = 12;
    const int    first = 2;
    const int    last  = K - 3;
    const double coeff = 0.35;

    std::mt19937                           gen(777);
    std::uniform_real_distribution<double> chi_dist(0.1, 3.0);
    std::uniform_real_distribution<double> te_dist(0.5, 2.0);

    std::vector<double> chi(K), T_old(K);
    for (int k = 0; k < K; ++k) {
        chi[k]   = chi_dist(gen);
        T_old[k] = te_dist(gen);
    }
    std::vector<double> T_new = T_old;

    std::vector<double> p_buf, q_buf;
    PIC::detail::run_Thomas(chi, T_old, T_new, first, last, coeff, p_buf, q_buf);

    // Dense reference: same coefficients, unknowns x[first..last].
    auto chi_face = [&](int k1, int k2) { return 2.0 * (chi[k1] * chi[k2]) / (chi[k1] + chi[k2] + 1e-20); };

    const int                        N = last - first + 1;
    std::vector<std::vector<double>> A(N, std::vector<double>(N, 0.0));
    std::vector<double>              rhs(N, 0.0);

    for (int k = first; k <= last; ++k) {
        const int    r  = k - first;
        const double ak = -coeff * chi_face(k - 1, k);
        const double ck = -coeff * chi_face(k, k + 1);
        A[r][r]         = 1.0 - ak - ck;
        rhs[r]          = T_old[k];
        if (k > first)
            A[r][r - 1] = ak;
        else
            rhs[r] -= ak * T_old[k - 1];
        if (k < last)
            A[r][r + 1] = ck;
        else
            rhs[r] -= ck * T_old[k + 1];
    }

    // Gaussian elimination with partial pivoting.
    for (int col = 0; col < N; ++col) {
        int piv = col;
        for (int r = col + 1; r < N; ++r)
            if (std::fabs(A[r][col]) > std::fabs(A[piv][col]))
                piv = r;
        std::swap(A[col], A[piv]);
        std::swap(rhs[col], rhs[piv]);
        for (int r = col + 1; r < N; ++r) {
            const double m = A[r][col] / A[col][col];
            for (int c2 = col; c2 < N; ++c2)
                A[r][c2] -= m * A[col][c2];
            rhs[r] -= m * rhs[col];
        }
    }
    std::vector<double> x(N);
    for (int r = N - 1; r >= 0; --r) {
        double s = rhs[r];
        for (int c2 = r + 1; c2 < N; ++c2)
            s -= A[r][c2] * x[c2];
        x[r] = s / A[r][r];
    }

    for (int r = 0; r < N; ++r)
        expect_near("Thomas_vs_dense.x_" + std::to_string(r), T_new[first + r], x[r], 1.0e-10, 1.0e-12);
}

// With variable electron density, the heat sweep must conserve
// sum(n_e*T_e) when the boundary heat flux is zero.  This is the discrete
// electron internal energy up to the constant factor (3/2)k_B.
void test_Thomas_weighted_energy_conservation()
{
    const int K = 12;
    const int first = 2;
    const int last = K - 3;
    const double coeff = 0.4;

    std::vector<double> density(K, 1.0);
    std::vector<double> transport(K, 0.0);
    std::vector<double> T_old(K, 1.0);
    for (int k = first; k <= last; ++k) {
        density[k] = 0.7 + 0.15 * k;
        transport[k] = density[k];
    }
    T_old[5] = 3.0;
    T_old[6] = 2.0;

    std::vector<double> T_new = T_old;
    std::vector<double> p_buf, q_buf;
    PIC::detail::run_Thomas(
        transport, T_old, T_new, first, last, coeff, p_buf, q_buf, &density);

    double energy_old = 0.0;
    double energy_new = 0.0;
    for (int k = first; k <= last; ++k) {
        energy_old += density[k] * T_old[k];
        energy_new += density[k] * T_new[k];
    }
    expect_near("Thomas_weighted.energy", energy_new, energy_old, 1.0e-12);
    expect_true("Thomas_weighted.diffuses", T_new[5] < T_old[5] && T_new[4] > T_old[4]);
}

// to_idx maps position -> home node index for each staggering offset;
// these are the exact conventions the gather/scatter stencils rely on.
void test_to_idx_centering()
{
    expect_true("to_idx.node_exact", to_idx(3.0, 1.0) == 3);
    expect_true("to_idx.below_node", to_idx(3.999999, 1.0) == 3);
    expect_true("to_idx.on_face_upper_cell", to_idx(4.0, 1.0) == 4);
    expect_true("to_idx.half_offset_below", to_idx(3.0, 1.0, 0.5) == 2);   // floor(2.5)
    expect_true("to_idx.half_offset_at_centre", to_idx(3.5, 1.0, 0.5) == 3);
    expect_true("to_idx.half_offset_just_below", to_idx(3.499999, 1.0, 0.5) == 2);
    expect_true("to_idx.fractional_h", to_idx(1.75, 0.5) == 3);
}

// Range and distribution sanity of the fixed rnd(min, max): the old formula
// u*max + min mapped rnd(2,5) onto [2,7].
void test_rnd_range()
{
    srand(20260711u);

    bool   in_bounds = true;
    double mn = 1.0e300, mx = -1.0e300, sum = 0.0;
    const int N = 10000;
    for (int i = 0; i < N; ++i) {
        const double v = rnd(2.0, 5.0);
        in_bounds      = in_bounds && v >= 2.0 && v <= 5.0;
        mn             = std::min(mn, v);
        mx             = std::max(mx, v);
        sum += v;
    }
    expect_true("rnd_range.in_bounds", in_bounds);
    expect_true("rnd_range.spans_interval", mn < 2.5 && mx > 4.5);
    expect_near("rnd_range.mean", sum / N, 3.5, 0.1);

    bool unit_in_bounds = true;
    for (int i = 0; i < 1000; ++i) {
        const double v = rnd();
        unit_in_bounds = unit_in_bounds && v >= 0.0 && v <= 1.0;
    }
    expect_true("rnd_range.default_unit", unit_in_bounds);
}

void test_electron_energy_advection()
{
    reset_test_config(1.0, 0.2);
    auto& params = PIC::Config::parameters();
    params.cold_electrons_enabled = false;
    params.dens_cutoff = 0.01;

    Grid grid(10, 8, 8, 1.0);
    for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
            for (index_t k = 0; k < grid.size_z(); ++k) {
                Cell& cell = grid(i, j, k);
                cell.NP = 1.0;
                cell.Te = 1.0;
                cell.eta = 0.0;
                cell.B = DblVector(0.0, 0.0, 0.0);
                cell.UE = DblVector(0.5, 0.0, 0.0);
            }
    grid(4, 4, 4).Te = 2.0;

    auto pulse_moments = [&]() {
        double amount = 0.0;
        double first = 0.0;
        for (index_t i = 1; i < grid.size_x() - 1; ++i)
            for (index_t j = 1; j < grid.size_y() - 1; ++j)
                for (index_t k = 1; k < grid.size_z() - 1; ++k) {
                    const double excess = grid(i, j, k).Te - 1.0;
                    amount += excess;
                    first += i * excess;
                }
        return std::pair<double, double>(amount, first / amount);
    };

    const auto before = pulse_moments();
    PIC::SolverWorkspace workspace;
    PIC::apply_electron_thermodynamics(grid, params, workspace);
    const auto after = pulse_moments();

    expect_near("electron_advection.excess_conserved", after.first, before.first, 1.0e-12);
    expect_near("electron_advection.centroid", after.second, before.second + 0.1, 1.0e-12);

    // A spatially uniform temperature must remain exactly uniform under a
    // divergence-free uniform electron flow.
    for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
            for (index_t k = 0; k < grid.size_z(); ++k)
                grid(i, j, k).Te = 3.0;
    PIC::apply_electron_thermodynamics(grid, params, workspace);
    expect_near("electron_advection.uniform", grid(5, 4, 4).Te, 3.0, 1.0e-12);

    // The transported internal energy, not Te itself, survives the subsequent
    // quasineutral density update. Doubling n at fixed cell energy must halve T.
    PIC::sync_electron_energy_after_conduction(grid, params, workspace);
    grid(5, 4, 4).NP = 2.0;
    PIC::finalize_electron_temperature_after_density_update(grid, params, workspace);
    expect_near("electron_advection.density_renormalization", grid(5, 4, 4).Te, 1.5, 1.0e-12);
}

// A stationary face transports exactly no energy even if its outside donor
// is vacuum. The outer shell is not density-floored by finalize_main_grid,
// and a reflecting/closed thermal face needs no value of e/n outside it.
// Exercise the production thermodynamic sweep, not a duplicate face helper.
void test_stationary_electron_energy_empty_ghost()
{
    reset_test_config(1.0, 0.2);
    auto& params = PIC::Config::parameters();
    params.cold_electrons_enabled = false;
    params.dens_cutoff = 0.01;
    Grid grid(8, 8, 8, 1.0);
    constexpr double temperature = 2.0;
    for (index_t n = 0; n < grid.raw_size(); ++n) {
        Cell& cell = grid.raw_get(n);
        cell.NP = 1.0;
        cell.Te = temperature;
        cell.UE = DblVector(0.0, 0.0, 0.0);
    }
    grid(0, 3, 3).NP = 0.0;
    grid(0, 3, 3).Te = 0.0;
    expect_true("stationary_electron.empty_ghost_is_not_a_floored_interior_cell",
                !grid(0, 3, 3).floored() && !PIC::near_density_floor(grid, 1, 3, 3));
    PIC::SolverWorkspace workspace;
    PIC::apply_electron_thermodynamics(grid, params, workspace);

    const double initial_energy = 1.5 * PIC::Constants::k_B() * temperature;
    bool finite = true, unchanged = true;
    for (index_t i = 1; i + 1 < grid.size_x(); ++i)
        for (index_t j = 1; j + 1 < grid.size_y(); ++j)
            for (index_t k = 1; k + 1 < grid.size_z(); ++k) {
                const double energy = workspace.electron_energy[grid.flat_index(i, j, k)];
                finite = finite && std::isfinite(energy) && std::isfinite(grid(i, j, k).Te);
                unchanged = unchanged && std::fabs(energy - initial_energy) <= 1.0e-12 * initial_energy
                            && std::fabs(grid(i, j, k).Te - temperature) <= 1.0e-12 * temperature;
            }
    expect_true("stationary_electron.empty_ghost_does_not_make_interior_NaN", finite);
    expect_true("stationary_electron.zero_flux_preserves_interior_energy", unchanged);
    expect_true("stationary_electron.no_floor_or_dropped_heat",
                params.electron_energy_floor_input == 0.0 && params.electron_heat_dropped == 0.0);
}

// Audit 2.4: the substep count of the electron energy equation has to measure
// the factor the update actually applies, and that factor carries the density
// jump the donor-cell flux crosses.
//
// The flux takes the density of the face and the specific energy of the donor
// cell, so a cell whose downstream neighbour is ten times denser gives up 5.5
// times its own energy per unit of velocity. Taking the count from the velocity
// alone left that cell integrated with a factor of 1 - 5.5*C where 1 - C had
// been measured. At the Courant number below one substep drives the internal
// energy through zero to -0.98 of what it started with, the temperature floor
// lifts it back, and the difference is heat made out of nothing. A tenfold jump
// across one cell is not a contrived configuration: it is the front of every
// cavity in the project.
void test_electron_energy_substeps_carry_the_density_jump()
{
    const double h   = 1.0;
    const double u   = 1.0;
    const double tau = 0.44; // 0.44 of a cell per step -- one substep by the old measure
    reset_test_config(h, tau);
    auto& params                  = PIC::Config::parameters();
    params.cold_electrons_enabled = false;
    params.dens_cutoff            = 1.0e-3;

    // Light upstream, ten times denser from x = 3 on, and a uniform flow along
    // x. The uniform flow is deliberate: it makes the compression term exactly
    // zero, so transport is the only mechanism in the reading.
    Grid grid(6, 6, 6, h);
    for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
            for (index_t k = 0; k < grid.size_z(); ++k) {
                Cell& cell = grid(i, j, k);
                cell.NP    = i >= 3 ? 10.0 : 1.0;
                cell.Te    = 1.0;
                cell.eta   = 0.0;
                cell.B     = DblVector(0.0, 0.0, 0.0);
                cell.UE    = DblVector(u, 0.0, 0.0);
            }

    // The cell that stands against the jump is (2, *, *), and its balance is
    // worked out here by hand rather than read from the solver: the lower face
    // brings energy in at the light density, the upper face takes energy out at
    // the mean of the two densities while dividing by the light one, and the
    // four transverse faces have no velocity. In units of the initial energy,
    // with h and u both one, a substep of length dt leaves
    //
    //   e <- e*(1 - jump*dt) + dt,
    //
    // whose closed form after n substeps is the lambda below.
    const double jump     = 0.5 * (1.0 + 10.0) / 1.0;
    const double courant  = tau * u * jump / h;
    const int    substeps = static_cast<int>(std::ceil(courant / 0.45));

    auto energy_after = [&](int n) {
        const double factor = 1.0 - jump * (tau / n);
        const double settle = 1.0 / jump; // the value the recurrence walks toward
        return std::pow(factor, n) + settle * (1.0 - std::pow(factor, n));
    };

    report_measured("electron_substeps.one_substep_leaves_the_energy_at", energy_after(1),
                    "and the floor under it sits at", 1.0e-4);
    expect_true("electron_substeps.the_old_count_broke_positivity", energy_after(1) < 0.0);

    PIC::SolverWorkspace workspace;
    PIC::apply_electron_thermodynamics(grid, params, workspace);

    report_measured("electron_substeps.temperature_against_the_jump", grid(2, 2, 2).Te,
                    "must be the value after the substeps the jump demands", energy_after(substeps));
    expect_near("electron_substeps.temperature_against_the_jump", grid(2, 2, 2).Te,
                energy_after(substeps), 1.0e-12);
    // The point of the whole fix: nothing had to be invented to keep the energy
    // positive, so the ledger of what the floor added is exactly empty.
    expect_true("electron_substeps.the_floor_never_fired",
                params.electron_energy_floor_input == 0.0);
    // Control. With the old count this cell would have left the step sitting on
    // the floor at 1e-4, so the reading above is not merely "some positive
    // number" that any substep count would have produced.
    expect_true("electron_substeps.the_cell_kept_its_heat", grid(2, 2, 2).Te > 0.1);
}

// Audit 2.3: when the floor has been applied, every interior cell either carries
// at least the declared floor or is marked as floored. That pair is an
// invariant, not a convenience: Ohm's law, the electron energy equation and the
// temperature reconstruction all divide by a cell's density unless the flag
// tells them the cell is empty, so a cell that breaks it is a division by zero
// three stages later.
//
// The Alfven-speed mode had a hole exactly where the field vanishes. Its floor
// goes as the square of B, so at B = 0 the floor is zero, a cell with nothing in
// it passed a comparison against zero, kept the density nothing had put there,
// and was left unmarked. The declared floor is that mode's lower bound now.
void test_density_floor_leaves_no_unmarked_empty_cell()
{
    const double h   = 1.0;
    const double tau = 1.0;
    reset_test_config(h, tau);
    reset_single_ion_group();
    auto& params          = PIC::Config::parameters();
    params.dens_cutoff    = 0.5;
    params.grid_threshold = PIC::GridThreshold::Local_CFL;

    // No field anywhere, so the Alfven part of the floor is identically zero and
    // the declared floor is the whole of what stands between an empty cell and
    // the divisions downstream.
    Grid grid(6, 6, 6, h);
    const auto fill = [&](double density, const DblVector& b) {
        for (index_t i = 0; i < grid.size_x(); ++i)
            for (index_t j = 0; j < grid.size_y(); ++j)
                for (index_t k = 0; k < grid.size_z(); ++k) {
                    Cell& cell = grid(i, j, k);
                    cell.NP    = density;
                    cell.B     = b;
                    cell.set_floored(false);
                }
    };

    fill(10.0, DblVector(0.0, 0.0, 0.0));
    grid(2, 2, 2).NP = 0.0; // swept clean -- the cell this mode could not see
    grid(3, 2, 2).NP = 0.1; // thin, but not empty

    PIC::set_threshold(grid);

    expect_true("density_floor.the_empty_cell_is_marked", grid(2, 2, 2).floored());
    expect_near("density_floor.the_empty_cell_is_filled", grid(2, 2, 2).NP, 0.5, 1.0e-12);
    expect_true("density_floor.the_thin_cell_is_marked", grid(3, 2, 2).floored());
    expect_near("density_floor.the_thin_cell_is_filled", grid(3, 2, 2).NP, 0.5, 1.0e-12);
    // Control: the floor is not simply flooring the whole grid.
    expect_true("density_floor.a_full_cell_is_left_alone", !grid(4, 2, 2).floored());
    expect_near("density_floor.a_full_cell_keeps_its_density", grid(4, 2, 2).NP, 10.0, 1.0e-12);

    // The Alfven part still governs where the field is strong, which is the
    // whole reason this mode exists: a cell the wave would cross within half a
    // field step is floored even though it holds twenty times the declared
    // floor. The mass is the lightest species in the box, so a run that mixes
    // species is guarded at the speed its fastest one actually has.
    const double Bz = 1.0e-10;
    fill(10.0, DblVector(0.0, 0.0, Bz));
    PIC::set_threshold(grid);

    const double half_field_step = 0.5 * tau;
    const double alfven_dens     = 1.5 * Bz * Bz * half_field_step * half_field_step
                               / (4.0 * PIC::Constants::pi() * h * h * PIC::Constants::mp());
    report_measured("density_floor.the_Alfven_floor", alfven_dens,
                    "and the density it is applied to is", 10.0);
    expect_true("density_floor.the_Alfven_floor_is_the_binding_one", alfven_dens > 10.0);
    expect_true("density_floor.the_fast_cell_is_marked", grid(2, 2, 2).floored());
    expect_near("density_floor.the_fast_cell_is_filled", grid(2, 2, 2).NP, alfven_dens, 1.0e-6);
}

// Audit 2.10 -- the source filter has to leave a uniform background uniform.
//
// The particle lattice starts one cell inside the box, so after the scatter the
// cells outside the wall hold not a density but the remainder of one: a cell
// centre half a cell beyond the last row of particles collects an eighth of a
// cell's worth, and the row it came from is left with seven eighths. Those
// numbers are correct -- they are what the deposition of a lattice with an edge
// looks like -- and the boundary conditions replace them later in the step with
// the value the wall is supposed to carry.
//
// The smoothing runs before that, on the raw accumulators, so until 2026-09-08
// its stencil read the remainder as data. The kernel is a weighted mean, and a
// mean taken against a neighbour holding seven eighths of the background gives
// 0.969 of it: a furrow one cell wide along every wall, cut afresh on every
// tenth step, on the one part of the box where the boundary condition promises
// that nothing happens.
//
// The profiles below are the deposition of a uniform lattice that stops one cell
// short of each wall, worked out as a product of one-dimensional factors: the
// cell centres carry 1/8 and 7/8 at the two outermost stations, the nodes on the
// walls carry 1/2 where the wall cuts their stencil in half. Every live cell
// holds exactly the background, which is what makes the assertion simple -- what
// comes out has to be what went in.
//
// The velocity is the control. Momentum and its weight carry the same
// deposition fraction, so their ratio is uniform even in the layers outside the
// wall, and smoothing both with one kernel preserves it; that check passed
// before the fix as well, and it is here to show that the finding is about the
// density and not about the filter in general.
void test_source_filter_keeps_a_uniform_background()
{
    reset_test_config(1.0, 1.0);

    // Deliberately not a cube: a cube hides one axis used in place of another.
    Grid          grid(9, 11, 13, 1.0);
    const index_t sx = grid.size_x() - 1;
    const index_t sy = grid.size_y() - 1;
    const index_t sz = grid.size_z() - 1;

    const double    background = 4.0;
    const DblVector velocity(0.25, -0.5, 0.75);

    // Weight left on a cell centre: full in the interior, 7/8 in the last cell
    // the lattice reaches, 1/8 in the one beyond it, nothing further out.
    const auto cell_share = [](index_t i, index_t last) {
        if (i == 0 || i == last - 1) return 0.125;
        if (i == 1 || i == last - 2) return 0.875;
        if (i == last) return 0.0;
        return 1.0;
    };
    // Weight left on a node standing on a cell face: the wall halves it.
    const auto node_share = [](index_t i, index_t last) {
        if (i == 0 || i == last) return 0.0;
        if (i == 1 || i == last - 1) return 0.5;
        return 1.0;
    };

    for (index_t i = 0; i <= sx; ++i)
        for (index_t j = 0; j <= sy; ++j)
            for (index_t k = 0; k <= sz; ++k) {
                Cell& cell = grid(i, j, k);
                cell.NP    = background * cell_share(i, sx) * cell_share(j, sy) * cell_share(k, sz);

                // A face-centred component is integer along its own axis and
                // half-integer across the other two.
                cell.UP_NP.x = background * node_share(i, sx) * cell_share(j, sy) * cell_share(k, sz);
                cell.UP_NP.y = background * cell_share(i, sx) * node_share(j, sy) * cell_share(k, sz);
                cell.UP_NP.z = background * cell_share(i, sx) * cell_share(j, sy) * node_share(k, sz);
                cell.UP.x    = velocity.x * cell.UP_NP.x;
                cell.UP.y    = velocity.y * cell.UP_NP.y;
                cell.UP.z    = velocity.z * cell.UP_NP.z;
            }

    // What one pass of the kernel used to make of the first live cell, computed
    // from the same profile the grid was filled with. This is the finding as a
    // number rather than as a reading of the source.
    const double edge_before =
        background * 0.25 * (cell_share(1, sx) + 2.0 * cell_share(2, sx) + cell_share(3, sx));
    report_measured("source_filter.the_first_live_cell_before_the_fix", edge_before,
                    "against the background it should have kept", background);
    expect_true("source_filter.the_unfilled_layer_cut_the_edge", edge_before < 0.97 * background);

    PIC::filter_sources(grid);

    // A cell-centred quantity is live between the two walls; a face-centred
    // component reaches one node further along the axis it is normal to,
    // because there its node lands on the wall plane itself.
    const auto live_cell = [](index_t i, index_t last) { return i >= 2 && i + 3 <= last; };
    const auto live_node = [](index_t i, index_t last) { return i >= 2 && i + 2 <= last; };

    double worst_density  = background;
    double worst_velocity = 0.0;
    for (index_t i = 0; i <= sx; ++i)
        for (index_t j = 0; j <= sy; ++j)
            for (index_t k = 0; k <= sz; ++k) {
                const Cell& cell = grid(i, j, k);
                if (live_cell(i, sx) && live_cell(j, sy) && live_cell(k, sz))
                    worst_density = std::min(worst_density, cell.NP);

                const bool live_x = live_node(i, sx) && live_cell(j, sy) && live_cell(k, sz);
                const bool live_y = live_cell(i, sx) && live_node(j, sy) && live_cell(k, sz);
                const bool live_z = live_cell(i, sx) && live_cell(j, sy) && live_node(k, sz);
                if (live_x)
                    worst_velocity = std::max(worst_velocity, std::fabs(cell.UP.x / cell.UP_NP.x - velocity.x));
                if (live_y)
                    worst_velocity = std::max(worst_velocity, std::fabs(cell.UP.y / cell.UP_NP.y - velocity.y));
                if (live_z)
                    worst_velocity = std::max(worst_velocity, std::fabs(cell.UP.z / cell.UP_NP.z - velocity.z));
            }

    report_measured("source_filter.the_thinnest_live_cell_after_the_filter", worst_density,
                    "against the background it went in with", background);
    expect_near("source_filter.a_constant_density_passes_through", worst_density, background, 1.0e-12);
    expect_near("source_filter.a_constant_velocity_passes_through", worst_velocity, 0.0, 1.0e-12);
}

void test_particle_can_move_single_lookup_path()
{
    reset_test_config(1.0, 0.1);
    Grid grid(6, 6, 6, 1.0);
    Particles particles;
    particles.resize(4);
    particles.set(0, 0, 2.25, 2.25, 2.25, 0.0, 0.0, 0.0, 1.0);
    particles.set(1, 0, -0.25, 2.25, 2.25, 0.0, 0.0, 0.0, 1.0);
    particles.set(2, 0, 3.25, 3.25, 3.25, 0.0, 0.0, 0.0, 1.0);
    // 6 nodes span cells 0..4, so 4.25 is in the LAST cell. The guard layer is
    // one cell at each face, and this end of it used to be missing: the test
    // read the node count as a cell count, so the high face had no guard and
    // the live region sat half a cell off the centre of the box.
    particles.set(3, 0, 4.25, 2.25, 2.25, 0.0, 0.0, 0.0, 1.0);
    grid(3, 3, 3).set_state(PIC::cs_absorptive);

    expect_true("particle_can_move.active", is_particle_can_move_standard(particles, 0, grid));
    expect_true("particle_can_move.negative_rejected", !is_particle_can_move_standard(particles, 1, grid));
    expect_true("particle_can_move.negative_marked", particles.is_inactive(1));
    expect_true("particle_can_move.absorptive_rejected", !is_particle_can_move_standard(particles, 2, grid));
    expect_true("particle_can_move.absorptive_marked", particles.is_inactive(2));
    expect_true("particle_can_move.last_cell_rejected", !is_particle_can_move_standard(particles, 3, grid));
    expect_true("particle_can_move.last_cell_marked", particles.is_inactive(3));
}

void test_move_particles_half_time_rejects_high_guard_before_scatter()
{
    reset_test_config(1.0, 1.0);
    const int group_id = reset_single_ion_group();

    auto& params           = PIC::Config::parameters();
    params.time_steps      = 1;
    params.save_time_steps = 1;
    PIC::Config::set_current_time_step(1);
    PIC::Config::set_CFL_severity(PIC::CFLSeverity::Ignore);
    PIC::Config::set_particle_push_alg(PIC::ParticlePushAlg::Direct);
    PIC::Config::set_scatter_alg(PIC::ScatterAlg::Standard);

    Grid grid(6, 6, 6, 1.0);
    Particles particles;
    particles.resize(2);
    // Half-step displacement is +0.5: cell 4 is the high guard on a six-node grid.
    particles.set(0, group_id, 3.75, 2.25, 2.25, 1.0, 0.0, 0.0, 1.0);
    // A stationary live control proves that the density buffers are functional.
    particles.set(1, group_id, 2.25, 2.25, 2.25, 0.0, 0.0, 0.0, 2.0);

    const int max_threads = omp_get_max_threads();
    std::vector<PIC::DensityGrid> density_grids(
        static_cast<size_t>(max_threads), PIC::DensityGrid(6, 6, 6, 1.0));

    PIC::move_particles_half_time(density_grids, grid, particles, "ion");

    expect_true("move_half_guard.rejected_inactive", particles.is_inactive(0));
    expect_true("move_half_guard.control_active", !particles.is_inactive(1));
    expect_near("move_half_guard.live_np_only", sum_density_np(density_grids), 2.0, 1.0e-12);
    expect_near("move_half_guard.dead_layer_empty", sum_density_np_x_layer(density_grids, 4), 0.0, 1.0e-12);
}

void test_energy_kin_excludes_rejected_particles()
{
    ScopedTemporaryDirectory output("energy_membership");
    reset_test_config(1.0, 1.0);
    const int group_id = reset_single_ion_group();

    auto& params           = PIC::Config::parameters();
    params.time_steps      = 1;
    params.save_time_steps = 1;
    params.T_scale         = 2.0;
    PIC::Config::set_current_time_step(1);
    PIC::Config::set_CFL_severity(PIC::CFLSeverity::Absorb);
    PIC::Config::set_particle_push_alg(PIC::ParticlePushAlg::Direct);
    PIC::Config::set_scatter_alg(PIC::ScatterAlg::Standard);

    Grid grid(8, 8, 8, 1.0);
    grid(4, 3, 3).set_state(PIC::cs_absorptive);

    const DblVector live_r(2.25, 2.25, 2.25);
    const DblVector live_v(0.2, 0.1, -0.1);
    Particles particles;
    particles.resize(4);
    particles.set(0, group_id, live_r.x, live_r.y, live_r.z, live_v.x, live_v.y, live_v.z, 2.0);
    // dr.x=0.6 exceeds h/2 and is absorbed by the configured CFL policy.
    particles.set(1, group_id, 2.25, 3.25, 2.25, 1.2, 0.0, 0.0, 3.0);
    // Cell 6 is the high guard on an eight-node grid.
    particles.set(2, group_id, 5.75, 2.25, 2.25, 0.5, 0.0, 0.0, 4.0);
    // The half-step ends in the absorptive cell (4,3,3).
    particles.set(3, group_id, 3.75, 3.25, 3.25, 0.5, 0.0, 0.0, 5.0);

    const DblVector rejected_r[] = {particles[1].r, particles[2].r, particles[3].r};
    const int max_threads = omp_get_max_threads();
    std::vector<PIC::DensityGrid> density_grids(
        static_cast<size_t>(max_threads), PIC::DensityGrid(8, 8, 8, 1.0));

    // A fresh run in an existing case directory must replace the preceding
    // run's diagnostic.  This seed makes the assertion exercise the production
    // writer through move_particles_half_time(): append-only behaviour leaves
    // an extra row and read_single_group_energy() rejects the file.
    {
        std::ofstream stale("energy_kin.txt");
        stale << "step\tt\tW_ion\n999\t999\t999\n";
    }

    PIC::move_particles_half_time(density_grids, grid, particles, ParticleGroups::all_particles_name);

    expect_true("energy_membership.live_active", !particles.is_inactive(0));
    for (index_t p = 1; p < particles.size(); ++p) {
        expect_true("energy_membership.rejected_" + std::to_string(p) + "_inactive", particles.is_inactive(p));
        expect_vector_near("energy_membership.rejected_" + std::to_string(p) + "_position",
                           particles[p].r,
                           rejected_r[p - 1],
                           0.0);
    }
    expect_vector_near("energy_membership.live_position",
                       particles[0].r,
                       live_r + PIC::Config::tau_2() * live_v,
                       1.0e-15);
    expect_near("energy_membership.live_np_only", sum_density_np(density_grids), 2.0, 1.0e-12);

    const SavedEnergyRow saved = read_single_group_energy("energy_kin.txt", "ion");
    expect_true("energy_membership.step", saved.step == 1);
    expect_near("energy_membership.normalized_time", saved.time, 0.5, 1.0e-12);

    const double group_mass = ParticleGroups::get_group(group_id).mass;
    const double expected = 0.5 * group_mass * PIC::Constants::mp() * particles[0].ni * live_v.get_sqr_len();
    expect_near("energy_membership.energy_ratio", saved.energy / expected, 1.0, 2.0e-6);
}

void test_group_diagnostics_skip_inactive_slots()
{
    ScopedTemporaryDirectory output("group_liveness");
    reset_test_config(1.0, 1.0);
    register_stub_lua_callbacks();

    ParticleGroups groups;
    groups.clear();
    groups.create_group("reference", 1.0, 1.0, PIC::save_grid_values);
    groups.create_group("observed", 1.0, 1.0, PIC::save_grid_values);
    const int reference_id = ParticleGroups::get_id_by_name("reference");
    const int observed_id  = ParticleGroups::get_id_by_name("observed");

    auto& params                     = PIC::Config::parameters();
    params.time_steps                = 0;
    params.save_time_steps           = 1;
    params.grid_size_x               = 8;
    params.grid_size_y               = 8;
    params.grid_size_z               = 8;
    params.dens_cutoff               = 1.0;
    params.Spitzer_Te_ref            = 1.0;
    params.save_particle_diagnostics = false;
    params.save_whole_grid           = true;
    params.total_particles_num       = 4;

    Grid grid = make_uniform_grid(DblVector(0.0, 0.0, 0.0), DblVector(0.0, 0.0, 1.0));
    const DblVector r(3.25, 3.35, 3.45);
    const DblVector live_v(1.0, 2.0, 3.0);

    Particles particles;
    particles.add(Particle(reference_id, r, live_v, 4.0));
    particles.add(Particle(observed_id, r, live_v, 4.0));
    particles.add(Particle(observed_id, r, DblVector(7.0, -2.0, 4.0), 4.0));
    particles.add(Particle(observed_id, r, DblVector(-5.0, 6.0, 1.0), 4.0));

    particles.remove_later(2);
    particles.remove_inactives(); // slot 2 becomes FreeSlot
    particles.remove_later(3);    // slot 3 remains MarkedInactive
    expect_true("group_liveness.two_inactive_before_save", particles.inactive_count() == 2);
    expect_true("group_liveness.one_free_before_save", particles.free_slot_count() == 1);

    PIC::simulate(grid, particles);

    expect_true("group_liveness.two_inactive_after_save", particles.inactive_count() == 2);
    expect_true("group_liveness.one_free_after_save", particles.free_slot_count() == 1);

    const auto reference = read_saved_group_moments("reference_xyz_grd_0.dat");
    const auto observed  = read_saved_group_moments("observed_xyz_grd_0.dat");
    expect_true("group_liveness.nonempty_output", !reference.empty());
    expect_true("group_liveness.same_row_count", observed.size() == reference.size());
    if (observed.size() != reference.size())
        return;

    double reference_np_sum = 0.0;
    for (size_t row = 0; row < reference.size(); ++row) {
        const std::string prefix = "group_liveness.row_" + std::to_string(row);
        expect_near(prefix + ".x", observed[row].x, reference[row].x, 0.0);
        expect_near(prefix + ".y", observed[row].y, reference[row].y, 0.0);
        expect_near(prefix + ".z", observed[row].z, reference[row].z, 0.0);
        expect_near(prefix + ".np", observed[row].np, reference[row].np, 0.0, 1.0e-12);
        expect_near(prefix + ".up", observed[row].up, reference[row].up, 0.0, 1.0e-12);
        expect_near(prefix + ".upx", observed[row].upx, reference[row].upx, 0.0, 1.0e-12);
        expect_near(prefix + ".upy", observed[row].upy, reference[row].upy, 0.0, 1.0e-12);
        expect_near(prefix + ".upz", observed[row].upz, reference[row].upz, 0.0, 1.0e-12);
        reference_np_sum += reference[row].np;
    }
    expect_true("group_liveness.reference_np_nonzero", reference_np_sum > 0.0);
}

// The box of the observer-turn tests: 21 x 21 x 6 nodes with h = 1 and the turn
// axis on node (10, 10), so the kept radius is 9 and the full radius
// 9 - 2*sqrt(2). The group is a random cloud at rest over x, y in [1, 19] and
// z in [1.5, 4.5]; returns the weight it holds within the kept radius.
double fill_observer_turn_box(Particles& particles, int group_id)
{
    PIC::Config::Parameters& params = PIC::Config::parameters();
    params.grid_size_x              = 21;
    params.grid_size_y              = 21;
    params.grid_size_z              = 6;
    params.observer_turn_axis_x     = 10.0;
    params.observer_turn_axis_y     = 10.0;

    std::mt19937                           rng(20261031);
    std::uniform_real_distribution<double> across(1.0, 19.0);
    std::uniform_real_distribution<double> along(1.5, 4.5);
    std::uniform_real_distribution<double> weight(0.5, 1.5);
    double                                 kept_weight = 0.0;
    for (int p = 0; p < 4000; ++p) {
        const double x  = across(rng);
        const double y  = across(rng);
        const double z  = along(rng);
        const double ni = weight(rng);
        particles.add(Particle(group_id, DblVector(x, y, z), DblVector(0.0, 0.0, 0.0), ni));
        // The engine's own test of the cut (deposit_group_observer), so that
        // no particle on its edge is counted by one and not the other.
        const double kept = params.observer_turn_kept_radius();
        if ((x - 10.0) * (x - 10.0) + (y - 10.0) * (y - 10.0) <= kept * kept)
            kept_weight += ni;
    }
    return kept_weight;
}

double observer_turn_node_np(const PIC::DensityGrid& dg, index_t i, index_t j, index_t k)
{
    return PIC::gather_scalar<PIC::CellCentering>(dg, DblVector(i * 1.0, j * 1.0, k * 1.0),
                                                  &PIC::DensityGrid::NodeType::NP);
}

// The turned planes of save_observer_turns stand for the dump the observer
// would write of the background turned as a rigid body about the axis. On the
// box of fill_observer_turn_box that takes three things:
//   * a turn by zero equals the plain deposit at every node of the full disk,
//     so no node there reads a particle the cut left out; beyond the disk the
//     two differ, so the cut is really made;
//   * a turn by 90 degrees about a node equals the plain deposit turned on the
//     grid, since cell centers then fall on cell centers;
//   * a turn by 45 degrees deposits exactly the weight within the kept radius.
// Checked with CIC and with TSC, the widest deposit the full radius allows for.
void test_observer_turns_deposit_the_turned_background()
{
    for (const PIC::ScatterAlg alg : {PIC::ScatterAlg::Standard, PIC::ScatterAlg::TSC}) {
        const std::string tag = alg == PIC::ScatterAlg::TSC ? "observer_turns.tsc" : "observer_turns.cic";
        reset_test_config(1.0, 1.0);
        register_stub_lua_callbacks();
        PIC::Config::parameters().scatter_alg = alg;

        ParticleGroups groups;
        groups.clear();
        groups.create_group("backgr", 1.0, 1.0, PIC::no_diag);
        Particles    particles;
        const double kept_weight = fill_observer_turn_box(particles, ParticleGroups::get_id_by_name("backgr"));

        const PIC::Config::Parameters& params = PIC::Config::parameters();
        const double                   kept   = params.observer_turn_kept_radius();
        const double                   full   = params.observer_turn_full_radius();
        expect_near(tag + ".kept_radius", kept, 9.0, 1.0e-12);
        expect_near(tag + ".full_radius", full, 9.0 - 2.0 * std::sqrt(2.0), 1.0e-12);

        Grid                          grid(21, 21, 6, 1.0);
        std::vector<PIC::DensityGrid> thread_grids = PIC::make_thread_density_grids(grid);
        PIC::DensityGrid              plain(21, 21, 6, 1.0);
        PIC::DensityGrid              turned(21, 21, 6, 1.0);
        PIC::deposit_group_observer(grid, plain, thread_grids, particles, "backgr");

        auto radius = [](index_t i, index_t j) { return std::hypot(i - 10.0, j - 10.0); };

        PIC::deposit_group_observer(grid, turned, thread_grids, particles, "backgr", 0.0);
        double inside = 0.0, beyond = 0.0;
        int    disk_nodes = 0;
        for (index_t i = 1; i < 20; ++i)
            for (index_t j = 1; j < 20; ++j) {
                const double gap =
                    std::fabs(observer_turn_node_np(turned, i, j, 3) - observer_turn_node_np(plain, i, j, 3));
                if (radius(i, j) <= full) {
                    inside = std::max(inside, gap);
                    ++disk_nodes;
                } else if (radius(i, j) <= kept + 2.0) {
                    beyond = std::max(beyond, gap);
                }
            }
        expect_true(tag + ".disk_has_nodes", disk_nodes > 100);
        expect_near(tag + ".zero_turn_inside_full_disk", inside, 0.0, 1.0e-12);
        expect_true(tag + ".zero_turn_cut_beyond_full_disk", beyond > 0.1);

        PIC::deposit_group_observer(grid, turned, thread_grids, particles, "backgr", 90.0);
        double quarter = 0.0;
        for (index_t i = 1; i < 20; ++i)
            for (index_t j = 1; j < 20; ++j)
                if (radius(i, j) <= full)
                    quarter = std::max(quarter, std::fabs(observer_turn_node_np(turned, 20 - j, i, 3)
                                                          - observer_turn_node_np(plain, i, j, 3)));
        expect_near(tag + ".quarter_turn_is_the_grid_turned", quarter, 0.0, 1.0e-12);

        PIC::deposit_group_observer(grid, turned, thread_grids, particles, "backgr", 45.0);
        double deposited = 0.0;
        for (size_t n = 0; n < turned.raw_size(); ++n)
            deposited += turned.raw_get(n).NP * grid.cell_volume();
        expect_near(tag + ".eighth_turn_keeps_the_kept_weight", deposited, kept_weight, 0.0, 1.0e-12);
    }
}

// The writer of save_observer_turns, driven through save_group_grids as a save
// step drives it: for the flow background only, one file per turn under
// ./observer_turns at the z level the ordinary planes are cut at, holding the
// nodes of the full disk and no others, in the units of the ordinary dumps.
void test_observer_turns_write_the_full_disk_only()
{
    ScopedTemporaryDirectory output("observer_turns");
    reset_test_config(1.0, 1.0);
    register_stub_lua_callbacks();

    ParticleGroups groups;
    groups.clear();
    groups.create_group("backgr", 1.0, 1.0, PIC::save_grid_values);
    groups.create_group("cloud", 1.0, 1.0, PIC::save_grid_values);
    groups.set_boundary_kind("backgr", ParticleGroups::BoundaryKind::FlowBackground);
    Particles particles;
    fill_observer_turn_box(particles, ParticleGroups::get_id_by_name("backgr"));
    particles.add(Particle(ParticleGroups::get_id_by_name("cloud"), DblVector(10.2, 10.3, 3.1), DblVector(), 1.0));

    PIC::Config::Parameters& params = PIC::Config::parameters();
    params.save_grid_z_plains       = true;
    params.save_grid_z_plain_index  = 3;
    params.save_observer_turns      = true;
    params.L_scale                  = 2.0;
    params.N_scale                  = 4.0;

    Grid                          grid(21, 21, 6, 1.0);
    std::vector<PIC::DensityGrid> thread_grids = PIC::make_thread_density_grids(grid);
    PIC::DensityGrid              dg(21, 21, 6, 1.0);
    PIC::save_group_grids(grid, dg, thread_grids, particles);

    const double                             full = params.observer_turn_full_radius();
    std::vector<std::pair<index_t, index_t>> disk;
    for (index_t i = 1; i < 20; ++i)
        for (index_t j = 1; j < 20; ++j)
            if (std::hypot(i - 10.0, j - 10.0) <= full)
                disk.emplace_back(i, j);

    expect_true("observer_turns.ordinary_plane_written",
                std::filesystem::exists(create_out_file_name("backgr_z_3", "grd", 0)));
    for (const double alpha : {22.5, 45.0, 67.5}) {
        const std::string tag = fmt::format("observer_turns.turn{:g}", alpha);
        auto turned_plane = [alpha](const char* group) {
            return create_out_file_name(fmt::format("observer_turns/{}_z_3_turn{:g}", group, alpha), "grd", 0);
        };
        const std::string name = turned_plane("backgr");
        expect_true(tag + ".no_turns_of_the_cloud", !std::filesystem::exists(turned_plane("cloud")));

        std::ifstream in(name);
        std::string   header;
        std::getline(in, header);
        expect_true(tag + ".header", header == "X\tY\tZ\tNP");
        std::vector<std::array<double, 4>> rows;
        std::array<double, 4>              row;
        while (in >> row[0] >> row[1] >> row[2] >> row[3])
            rows.push_back(row);
        expect_true(tag + ".one_row_per_disk_node", rows.size() == disk.size());
        if (rows.size() != disk.size())
            continue;

        PIC::deposit_group_observer(grid, dg, thread_grids, particles, "backgr", alpha);
        for (size_t n = 0; n < rows.size(); ++n) {
            const auto [i, j]    = disk[n];
            const std::string at = tag + ".row_" + std::to_string(n);
            expect_near(at + ".x", rows[n][0], i / 2.0, 1.0e-6, 1.0e-6);
            expect_near(at + ".y", rows[n][1], j / 2.0, 1.0e-6, 1.0e-6);
            expect_near(at + ".z", rows[n][2], 3 / 2.0, 1.0e-6, 1.0e-6);
            expect_near(at + ".np", rows[n][3], observer_turn_node_np(dg, i, j, 3) / 4.0, 0.0, 1.0e-6);
        }
    }
}

// The turned planes are cut where the z planes are and read particles only
// within the full radius, so a run asking for them must write z planes, must
// not filter the sources, and must leave a disk to write.
void test_config_refuses_observer_turns_it_cannot_write()
{
    reset_test_config(1.0, 1.0e-12);
    PIC::Config::Parameters& params = PIC::Config::parameters();
    params.time_steps               = 1;
    params.save_time_steps          = 1;
    params.grid_size_x              = 21;
    params.grid_size_y              = 21;
    params.grid_size_z              = 8;
    params.dens_cutoff              = 1.0;
    params.save_grid_z_plains       = true;
    params.save_observer_turns      = true;
    params.observer_turn_axis_x     = 10.0;
    params.observer_turn_axis_y     = 10.0;

    std::ostringstream    sink;
    std::streambuf* const saved = std::cerr.rdbuf(sink.rdbuf());

    const bool writable         = params.is_valid();
    params.use_filtering        = true;
    const bool filtered         = params.is_valid();
    params.use_filtering        = false;
    params.save_grid_z_plains   = false;
    const bool without_planes   = params.is_valid();
    params.save_grid_z_plains   = true;
    params.observer_turn_axis_x = 2.0;
    const bool off_center       = params.is_valid();

    std::cerr.rdbuf(saved);

    expect_true("observer_turns_guard.a_centered_axis_with_z_planes_is_accepted", writable);
    expect_true("observer_turns_guard.filtered_sources_are_refused", !filtered);
    expect_true("observer_turns_guard.no_z_planes_are_refused", !without_planes);
    expect_true("observer_turns_guard.an_axis_leaving_no_disk_is_refused", !off_center);
}

// Unit-level pin for the shared displacement rule. This test alone does not
// prove that the move loop uses the helper; the production-path test above does.
void test_particle_can_scatter_guard_rule()
{
    reset_test_config(1.0, 0.1);
    Grid grid(6, 6, 6, 1.0);
    Particles particles;
    particles.resize(4);
    // Every particle starts in a live cell; only the displacement decides.
    particles.set(0, 0, 2.25, 2.25, 2.25, 0.0, 0.0, 0.0, 1.0);
    particles.set(1, 0, 3.75, 2.25, 2.25, 0.0, 0.0, 0.0, 1.0);
    particles.set(2, 0, 1.25, 2.25, 2.25, 0.0, 0.0, 0.0, 1.0);
    particles.set(3, 0, 2.75, 3.25, 3.25, 0.0, 0.0, 0.0, 1.0);
    grid(3, 3, 3).set_state(PIC::cs_absorptive);

    expect_true("particle_can_scatter.live_step",
                is_particle_can_scatter(particles, 0, grid, DblVector(0.5, 0.0, 0.0)));
    // 6 nodes span cells 0..4; cell 4 is the high-face guard. 3.75 + 0.5 lands
    // exactly there -- the displacement the inlined comparison used to accept.
    expect_true("particle_can_scatter.into_last_cell_rejected",
                !is_particle_can_scatter(particles, 1, grid, DblVector(0.5, 0.0, 0.0)));
    expect_true("particle_can_scatter.into_last_cell_marked", particles.is_inactive(1));
    expect_true("particle_can_scatter.into_low_guard_rejected",
                !is_particle_can_scatter(particles, 2, grid, DblVector(-0.5, 0.0, 0.0)));
    expect_true("particle_can_scatter.into_low_guard_marked", particles.is_inactive(2));
    expect_true("particle_can_scatter.into_absorptive_rejected",
                !is_particle_can_scatter(particles, 3, grid, DblVector(0.5, 0.0, 0.0)));
    expect_true("particle_can_scatter.into_absorptive_marked", particles.is_inactive(3));
}

// The layers outside the box take the interior value with all three indices
// clamped at once, so a corner reads the diagonal interior node rather than a
// face node an earlier sweep has already written (the 2026-07-20 edge
// cascade). Stated here as plain index arithmetic, independent of the order
// the three face sweeps run in, and checked at every node of the grid --
// which is also what makes this a like-for-like check against the Lua sweeps
// this replaced.
// Both walls are the same physical planes for every quantity; what changes
// from one quantity to the next is which of its nodes fall outside them. A
// half-integer node never lands on a wall, so layers {0,1} and {s-2,s-1,s} are
// ghosts and mirror onto nodes 2 and s-3. An integer node lands on the wall
// exactly: nodes 2 and s-2 are the walls themselves and stay live, and the
// ghosts {0,1} and {s-1,s} mirror onto nodes 3 and s-3.
index_t ghost_source_index(index_t idx, index_t s, bool half_integer)
{
    const index_t src_lo = half_integer ? index_t(2) : index_t(3);
    if (idx < index_t(2))
        return src_lo;
    if (idx >= (half_integer ? s - 2 : s - 1))
        return s - 3;
    return idx;
}

// Which nodes lie outside the walls. Layers {0,1} are outside the low wall for
// every staggering -- the wall is at node 2 or just below it, never above --
// and it is only the high end and the source node that the staggering moves:
// a half-integer node has {s-2,s-1,s} outside and reads node 2 at the low end,
// an integer node has {s-1,s} outside, lands on the wall at node 2 and s-2, and
// reads node 3. Deriving the low threshold from the source node, as this did
// until 2026-09-07, called the wall node itself a ghost and demanded of an
// integer axis a value the wall condition does not produce there.
bool is_ghost_index(index_t idx, index_t s, bool half_integer)
{
    return idx < index_t(2) || idx >= (half_integer ? s - 2 : s - 1);
}

// The value a node ends up with: an untouched interior node keeps its own, and
// a node outside either wall along any axis takes the interior value with all
// three indices clamped at once, so a corner reads the diagonal interior node
// rather than a face node an earlier sweep has already written (the 2026-07-20
// edge cascade). Stated here as plain index arithmetic, independent of the
// order the three face sweeps run in, and checked at every node of the grid --
// which is also what makes this a like-for-like check against the Lua sweeps
// this replaced.
// Each node carries its own address as a value, so a wrong source shows up as
// a wrong number rather than as a plausible one.
double encoded_node(index_t i, index_t j, index_t k)
{
    return static_cast<double>(i) * 10000.0 + static_cast<double>(j) * 100.0 + static_cast<double>(k);
}

double synced_node_value(index_t i, index_t j, index_t k, index_t sx, index_t sy, index_t sz, bool half_x,
                         bool half_y, bool half_z)
{
    if (!is_ghost_index(i, sx, half_x) && !is_ghost_index(j, sy, half_y) && !is_ghost_index(k, sz, half_z))
        return encoded_node(i, j, k);
    return encoded_node(ghost_source_index(i, sx, half_x), ghost_source_index(j, sy, half_y),
                        ghost_source_index(k, sz, half_z));
}

void test_boundary_sync_edge_clamp()
{
    // Deliberately not a cube: a cube hides one axis used in place of another.
    Grid grid(9, 11, 13, 1.0);
    for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
            for (index_t k = 0; k < grid.size_z(); ++k) {
                const double value = encoded_node(i, j, k);
                grid.at(i, j, k).Te = value;
                grid.at(i, j, k).B  = DblVector(value, value, value);
            }

    sync_boundary_scalar(grid, "Te");
    sync_boundary_vector(grid, "B");

    const index_t sx = grid.size_x() - 1;
    const index_t sy = grid.size_y() - 1;
    const index_t sz = grid.size_z() - 1;

    bool scalar_ok = true;
    bool vector_ok = true;
    for (index_t i = 0; i <= sx; ++i)
        for (index_t j = 0; j <= sy; ++j)
            for (index_t k = 0; k <= sz; ++k) {
                const Cell& cell = grid.at(i, j, k);
                // A scalar is cell centred: half-integer along all three axes.
                scalar_ok = scalar_ok && cell.Te == synced_node_value(i, j, k, sx, sy, sz, true, true, true);
                // The magnetic field sits on cell edges: half-integer along the
                // axis its component is parallel to, integer across the others.
                vector_ok = vector_ok
                            && cell.B.x == synced_node_value(i, j, k, sx, sy, sz, true, false, false)
                            && cell.B.y == synced_node_value(i, j, k, sx, sy, sz, false, true, false)
                            && cell.B.z == synced_node_value(i, j, k, sx, sy, sz, false, false, true);
            }
    expect_true("boundary_sync.scalar_diagonal_clamp", scalar_ok);
    expect_true("boundary_sync.vector_component_offsets", vector_ok);

    // A field name that does not exist has to fail loudly: a boundary left
    // unsynced is a run that goes on producing numbers.
    bool named_wrong = false;
    try {
        sync_boundary_scalar(grid, "Bz");
    } catch (const std::runtime_error&) {
        named_wrong = true;
    }
    expect_true("boundary_sync.unknown_field_throws", named_wrong);

    // Below seven nodes a sweep would read outside the grid, unsigned indices
    // wrapping instead of failing.
    bool too_thin = false;
    try {
        Grid small(9, 6, 9, 1.0);
        sync_boundary_scalar(small, "Te");
    } catch (const std::runtime_error&) {
        too_thin = true;
    }
    expect_true("boundary_sync.too_thin_throws", too_thin);
}

// ===========================================================================
// Checks written for the findings of docs/audits/Code_Audit_2026-09-05.md.
//
// Every check below asserts the property the scheme is supposed to have, never
// the behaviour the code has today. A check that fails is therefore the audit's
// claim reproduced as a number on this machine rather than a conclusion drawn
// from reading the source. Each one names the section of the audit it belongs
// to, and says in its comment whether it is expected to pass or to fail. The
// ones expected to pass are controls: they run the same measurement on a
// configuration where the finding does not apply, so a failure there would mean
// the measurement is wrong rather than the scheme.
// ===========================================================================

// Informational line printed beside a check: what was measured, next to the
// value the finding predicts. It decides nothing -- that is the assertion's
// job -- but it turns a failure into a diagnosis instead of a complaint.
void report_measured(const std::string& name, double measured, const char* against, double reference)
{
    const std::streamsize saved = std::cout.precision();
    std::cout << "  [audit] " << name << ": measured " << std::setprecision(10) << measured << ", " << against
              << " " << reference << "\n";
    std::cout.precision(saved);
}

// A genuinely periodic closure for the field-only tests below and for the two
// series of the whistler measurement. The production sync_boundary_vector
// extrapolates its interior and is not periodic, so it keeps raising a little
// of every wavelength the grid carries at its outermost planes. That is
// harmless where the phase advance is small, and fatal where it is not: the
// shortest mode of the grid advances by a far larger phase than the seeded one,
// and whatever is raised at that scale outgrows the measurement within three
// steps. Here [1,n-2] is one period and every ghost reads a canonical interior
// node, including edges and corners, so hundreds of field stages see the same
// mode and nothing else.
void sync_periodic_test_field(Grid& grid, DblVector Cell::*member)
{
    const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
    const auto source = [](index_t q, index_t n) { return q == 0 ? n - 2 : q == n - 1 ? 1 : q; };
    for (index_t i = 0; i < nx; ++i)
        for (index_t j = 0; j < ny; ++j)
            for (index_t k = 0; k < nz; ++k)
                if (i == 0 || j == 0 || k == 0 || i == nx - 1 || j == ny - 1 || k == nz - 1)
                    grid(i, j, k).*member = grid(source(i, nx), source(j, ny), source(k, nz)).*member;
}

void sync_periodic_test_stage(Grid& grid, PIC::FieldStage stage)
{
    sync_periodic_test_field(grid, stage == PIC::FieldStage::MagneticField ? &Cell::B
                                  : stage == PIC::FieldStage::ElectronVelocity ? &Cell::UE : &Cell::E);
}

// Audit 1.1 -- the whistler branch has to be advanced by a step centred in time.
//
// E is not an independent field in this model: Ohm's law makes it an algebraic
// function of B, so induction is the single system dB/dt = -c*curl(E(B)) and
// its stability is the stability of whatever integrates that system. Until
// 2026-09-07 each induction half differentiated the electric field standing on
// the grid when it began, which is the explicit Euler step. For a wave the
// eigenvalue of the linearised operator is imaginary, so the multiplier of that
// step was 1 + i*theta, of modulus sqrt(1 + theta*theta): every whistler in the
// box gained theta*theta/2 in amplitude per step, in a model that has no source
// of energy for it. Each half is now a piece driven by the field of its own
// MIDDLE (advance_magnetic_field_piece). A fresh predictor gives the usual
// midpoint multiplier 1 + i*theta - theta*theta/2, but production carries the
// previous midpoint E into the next piece. The two-state recurrence below
// gives the actual macrostep multiplier and its fourth-order amplitude gain.
//
// The measurement isolates one linear whistler and nothing else. A uniform
// field along x carries a circularly polarised transverse perturbation; there
// are no particles at all, the electrons are cold and the resistivity is zero,
// so Ohm's law keeps only the term in Ue x B. In that configuration the
// discrete system is exactly linear: the electric field along x is quadratic
// in the perturbation but never enters the update of the transverse
// components, because it depends on x alone and those updates take its
// derivatives across y and z. The ratio of the complex transverse field after
// two successive steps is then the multiplier itself, measured to round-off.
//
// Three things are checked. The phase is the control: it fixes the frequency
// against the whistler dispersion relation of this model, c*B0*k*k/(4*pi*e*n)
// with k the Yee symbol 2*sin(k*h/2)/h, and so shows that what is being
// measured is the branch in question. The modulus is the finding, and the
// allowance is the cube of the phase advance -- met by any step centred in
// time, missed by the square by a first-order one. The third is what
// distinguishes a centred step from a merely second-order one: halving the
// phase advance has to divide the gain by sixteen, not by four and not by two.
void test_whistler_amplitude_per_step()
{
    const double h  = 1.0;
    const double B0 = 1.0e3;  // G, guide field along x
    const double b  = 1.0;    // G, transverse perturbation
    const double n0 = 1.0e13; // cm^-3

    // The whistler frequency this model carries at a given wavelength, with the
    // Yee symbol 2*sin(k*h/2)/h standing in for the wavenumber. It is a function
    // rather than a constant because the second series below holds the step and
    // varies the wavelength instead.
    const auto frequency = [&](double wavelength) {
        const double kw = 2.0 * PIC::Constants::pi() / wavelength;
        const double kd = 2.0 * std::sin(0.5 * kw * h) / h;
        return PIC::Constants::c() * B0 * kd * kd
               / (4.0 * PIC::Constants::pi() * PIC::Constants::e() * n0);
    };

    // The multiplier the scheme owes, exactly, at any phase advance whatever.
    //
    // A piece of the magnetic advance is a midpoint predictor-corrector whose
    // predictor differentiates the electric field STANDING on the grid, left
    // there by whatever ran before it. What a step carries forward is therefore
    // two quantities, not one: the magnetic field and that standing field. Write
    // the transverse perturbation as a single complex number; the spatial
    // operator is then multiplication by i*Omega, and over a piece of length
    // tau/2 it is multiplication by a = i*theta/2. With g the standing
    // right-hand side scaled by the piece length, the piece is
    //     B <- (1 + a)*B + (a/2)*g,   g <- a*B + (a/2)*g,
    // and the field raised for the particle push between the two pieces
    // overwrites g <- a*B. A step is piece, push, piece. The push matrix is
    // singular, so the step matrix has a zero eigenvalue and its only surviving
    // eigenvalue is its trace:
    //     lambda = 1 + 2*a + 2*a^2 + (3/4)*a^3.
    // That is algebra and not an expansion: it holds at every phase advance.
    // Near zero it gives |lambda| = 1 + theta^4/32, which is where the fourth
    // power quoted by the audit comes from, and it is also why that gain is half
    // of what two independently centred halves would suggest.
    const auto predicted = [](double theta) {
        const std::complex<double> a(0.0, 0.5 * theta);
        return 1.0 + 2.0 * a + 2.0 * a * a + 0.75 * a * a * a;
    };

    // Long along x, thin across it: the mode is one-dimensional, and the
    // transverse directions only have to be wide enough for the boundary sweeps.
    // The periodic closure makes [1,nx-2] one period, so 64 interior cells carry
    // a whole number of waves at every wavelength measured below -- sixteen
    // cells per wave down to two -- and the seeded mode closes on itself exactly.
    constexpr index_t nx = 66;
    constexpr index_t nt = 8;

    // One run of the scheme at the requested phase advance per step, returning
    // the multiplier of the transverse field over one whole step together with
    // the spread of that multiplier across the box.
    //
    // The sequence is the driver's, stage for stage (sim_loop.cpp): a seeded
    // electric field before the loop, then each step an opening half, the field
    // the particles would be pushed by, and a closing half. The push field
    // dissipates nothing and is handed a zero interval, exactly as it is there.
    // Reproducing the order matters here more than usual, because what the
    // predictor of a piece finds standing on the grid is decided by it.
    struct Measurement
    {
        std::complex<double> multiplier;
        double               spread;
    };
    const auto measure = [&](double theta, double wavelength) -> Measurement {
        const double kw  = 2.0 * PIC::Constants::pi() / wavelength;
        const double tau = theta / frequency(wavelength);

        reset_test_config(h, tau);
        PIC::Config::Parameters& params = PIC::Config::parameters();
        params.cold_electrons_enabled   = true;
        params.resistivity              = 0.0;

        Grid grid(nx, nt, nt, h);
        for (index_t i = 0; i < nx; ++i) {
            const double phase = kw * (double)i * h;
            for (index_t j = 0; j < nt; ++j)
                for (index_t k = 0; k < nt; ++k) {
                    Cell& cell = grid(i, j, k);
                    cell.NP    = n0;
                    cell.Te    = 0.0;
                    cell.eta   = 0.0;
                    cell.UP    = DblVector(0.0, 0.0, 0.0);
                    cell.UE    = DblVector(0.0, 0.0, 0.0);
                    cell.E     = DblVector(0.0, 0.0, 0.0);
                    cell.B     = DblVector(B0, b * std::cos(phase), b * std::sin(phase));
                }
        }

        PIC::SolverWorkspace workspace;

        // The boundary sweeps the piece asks its caller for. There are no Lua
        // callbacks in a unit test, so they are the periodic sweeps used
        // everywhere else in this file.
        const auto sync = [&grid](PIC::FieldStage stage) { sync_periodic_test_stage(grid, stage); };

        // One piece per half, which is what a run makes when the field is not
        // subcycled; the piece therefore covers a whole half step.
        const auto half = [&]() {
            PIC::advance_magnetic_field_piece(grid, params, workspace, 1.0, 0.5 * tau, sync);
        };
        const auto push_field = [&]() {
            PIC::calc_electrons_velocity(grid, params, workspace);
            sync_periodic_test_field(grid, &Cell::UE);
            PIC::calc_electric_field(grid, params, workspace, 0.0);
            sync_periodic_test_field(grid, &Cell::E);
        };

        // Resistivity belongs to the ion step and is held across the pieces, so
        // it is formed once here rather than inside them.
        PIC::update_Spitzer_coefficients(grid, params, workspace);
        push_field();

        std::vector<std::complex<double>> psi_prev, psi_curr;
        const index_t                     jc = nt / 2, kc = nt / 2;
        const index_t                     first = 24, last = 40;
        for (int step = 1; step <= 3; ++step) {
            half();
            push_field();
            half();

            psi_prev = psi_curr;
            psi_curr.clear();
            for (index_t i = first; i <= last; ++i)
                psi_curr.emplace_back(grid(i, jc, kc).B.y, grid(i, jc, kc).B.z);
        }

        std::complex<double> mean_lambda(0.0, 0.0);
        for (size_t i = 0; i < psi_curr.size(); ++i)
            mean_lambda += psi_curr[i] / psi_prev[i];
        mean_lambda /= (double)psi_curr.size();

        double spread = 0.0;
        for (size_t i = 0; i < psi_curr.size(); ++i)
            spread = std::max(spread, std::abs(psi_curr[i] / psi_prev[i] - mean_lambda));

        return Measurement{mean_lambda, spread};
    };

    const double      theta  = 0.02; // phase advance per step we aim for
    const Measurement full   = measure(theta, 16.0 * h);
    const Measurement halved = measure(0.5 * theta, 16.0 * h);

    const double measured_phase = std::arg(full.multiplier);
    const double modulus        = std::abs(full.multiplier);

    // Control: one clean mode, advancing at the frequency the model prescribes.
    expect_near("whistler.mode_is_uniform_across_the_box", full.spread, 0.0, 1.0e-9);
    expect_near("whistler.phase_per_step", measured_phase, theta, 0.02 * theta);

    // The finding.
    report_measured("whistler.gain_per_step", modulus - 1.0, "explicit Euler would give",
                    0.5 * measured_phase * measured_phase);
    expect_near("whistler.amplitude_per_step", modulus, 1.0, std::pow(measured_phase, 3.0));

    // The order. A gain that falls by sixteen when the step is halved is the
    // fourth power of the phase advance and nothing else: a second-order scheme
    // would give four here and the first-order step this replaced would give two.
    const double gain_ratio = (modulus - 1.0) / (std::abs(halved.multiplier) - 1.0);
    report_measured("whistler.gain_order", gain_ratio, "fourth order predicts", 16.0);
    expect_near("whistler.gain_falls_as_the_fourth_power", gain_ratio, 16.0, 2.0);

    // The series over the phase advance, up to the value the runs of the article
    // actually reach. The control on the phase above belongs to small advances
    // alone -- the argument of the multiplier stops being the phase advance as
    // soon as it is not small -- and is deliberately not repeated here. Each
    // point is held against the closed form instead, so the law of growth is
    // confirmed across the whole working range rather than only near zero.
    //
    // The series walks up the phase advance on the SHORTEST mode the grid
    // carries, two cells to the wave, and not on the sixteen-cell mode measured
    // above. The reason is that the phase advance is fixed by the step and the
    // wavelength together, and every other mode present shares the same step:
    // bringing a sixteen-cell mode to a phase advance of 2.3 puts the two-cell
    // mode at 60, where the same closed form gives thousands per step, and three
    // steps of that outgrow anything seeded deliberately. At two cells to the
    // wave there is nothing shorter for the grid to hold, every companion mode
    // advances by a smaller phase than the measured one, and the measurement
    // stays clean. This tests the radial grid scales that can seed a distorted
    // front; it does not identify the azimuthal m = 4 harmonic with a 2h wave.
    const auto against_closed_form = [&](const std::string& label, double point, double wavelength) {
        const Measurement          m    = measure(point, wavelength);
        const std::complex<double> want = predicted(point);
        report_measured("whistler.phase_advance." + label, point, "gives a gain per step of",
                        std::abs(want) - 1.0);
        report_measured("whistler.gain." + label, std::abs(m.multiplier) - 1.0, "closed form gives",
                        std::abs(want) - 1.0);
        expect_true("whistler.mode_stays_uniform." + label, m.spread <= 1.0e-6 * std::abs(want));
        expect_near("whistler.matches_closed_form." + label, std::abs(m.multiplier - want), 0.0,
                    1.0e-6 * std::abs(want));
    };

    const double phase_points[] = {0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.2, 1.6, 2.0, 2.3};
    for (double point : phase_points) {
        std::ostringstream label;
        label << "theta_" << std::fixed << std::setprecision(2) << point;
        against_closed_form(label.str(), point, 2.0 * h);
    }

    // The series over the wavelength, at one and the same step in time. Every
    // point carries its own phase advance through the same dispersion relation,
    // and its gain has to fall on the curve above. That is what makes it lawful
    // to turn the whistler margin a run prints into a rate of growth for any
    // mode of the grid, which is the whole purpose of these two series.
    //
    // Two cells per wavelength is the shortest the grid holds, and it is
    // reported whatever it shows: the question it answers is whether the growth
    // reaches the scale of the grid itself or stops short of it.
    const double tau_fixed = 0.1 / frequency(16.0 * h);
    const double cells_per_wave[] = {16.0, 8.0, 4.0, 2.0};
    for (double cells : cells_per_wave) {
        std::ostringstream label;
        label << "wavelength_" << (int)cells << "h";
        against_closed_form(label.str(), frequency(cells * h) * tau_fixed, cells * h);
    }
}

// This exercises the production dispatcher, Faraday, Ampere, Ohm, the periodic
// callbacks and both halves of the driver. The independent reference is the
// linear stability polynomial, not a second implementation of the RK stages.
// A finite interval makes residual growth measurable and prevents an Euler or
// predictor-corrector fallback from passing a loose "near one" assertion.
void test_ssprk3_whistler_production()
{
    for (int mode : {2, 4}) {
    constexpr index_t nx = 18, nt = 8;
    const double h = 1.0, B0 = 1.0e3, n0 = 1.0e13;
    const double kw = 2.0 * PIC::Constants::pi() * mode / (nx - 2);
    const double kd = 2.0 * std::sin(0.5 * kw) / h;
    const double omega = PIC::Constants::c() * B0 * kd * kd
                         / (4.0 * PIC::Constants::pi() * PIC::Constants::e() * n0);
    const double theta = mode == 2 ? 0.12 : 0.4, tau = theta / omega;
    // Resolving the seeded mode is not sufficient: rounding can seed every
    // mesh mode. Bound the entire 3-D Yee curl-curl symbol (12/h^2) at N=1,
    // the largest piece. Both wavelengths therefore remain inside SSPRK3's
    // imaginary-axis interval even for unseeded short-wave perturbations.
    const double omega_bound = PIC::Constants::c() * B0 * 12.0
                               / (4.0 * PIC::Constants::pi() * PIC::Constants::e() * n0 * h * h);
    expect_true("ssprk3.whistler.entire_grid_spectrum_is_resolved",
                omega_bound * tau / 2.0 < std::sqrt(3.0));
    constexpr int steps = 32;

    const auto run = [&](PIC::FieldTimeIntegrator integrator, int substeps, bool iso, bool stale_E) {
        reset_test_config(h, tau);
        auto& params = PIC::Config::parameters();
        params.field_time_integrator = integrator;
        params.field_substeps = substeps;
        params.isotropic_curl_enabled = iso;
        params.cold_electrons_enabled = true;
        params.resistivity = 0.0;
        Grid grid(nx, nt, nt, h);
        for (index_t i = 0; i < nx; ++i)
            for (index_t j = 0; j < nt; ++j)
                for (index_t k = 0; k < nt; ++k) {
                    Cell& cell = grid(i, j, k);
                    const double phase = kw * (static_cast<double>(i) - 1.0);
                    cell.NP = n0;
                    cell.B = DblVector(B0, std::cos(phase), std::sin(phase));
                    cell.Te = 0.0;
                    cell.eta = 0.0;
                    cell.UP = DblVector(0.0, 0.0, 0.0);
                }
        PIC::SolverWorkspace ws;
        const auto sync = [&](PIC::FieldStage stage) { sync_periodic_test_stage(grid, stage); };
        sync(PIC::FieldStage::MagneticField);
        const auto refresh_E = [&]() {
            PIC::calc_electrons_velocity(grid, params, ws);
            sync(PIC::FieldStage::ElectronVelocity);
            PIC::calc_electric_field(grid, params, ws, 0.0);
            sync(PIC::FieldStage::ElectricField);
        };
        refresh_E();
        for (int step = 0; step < steps; ++step) {
            for (int half = 0; half < 2; ++half) {
                if (half == 1)
                    refresh_E(); // the particle-push field in the production driver
                for (int s = 0; s < substeps; ++s) {
                    if (stale_E)
                        for (size_t i = 0; i < grid.raw_size(); ++i)
                            grid.raw_get(i).E = DblVector(1.0e4 + i, -2.0e4, 3.0e4);
                    PIC::advance_magnetic_field_piece(grid, params, ws, 1.0 / substeps,
                                                      0.5 * tau / substeps, sync);
                }
            }
        }
        std::complex<double> amplitude(0.0, 0.0);
        for (index_t i = 1; i < nx - 1; ++i) {
            const Cell& cell = grid(i, nt / 2, nt / 2);
            amplitude += std::complex<double>(cell.B.y, cell.B.z)
                         * std::polar(1.0, -kw * (i - 1));
        }
        return amplitude / static_cast<double>(nx - 2);
    };

    for (bool iso : {false, true})
        for (int substeps : {1, 2}) {
            const std::string tag = std::string("ssprk3.whistler.") + (iso ? "isotropic" : "yee")
                                    + ".N" + std::to_string(substeps) + ".mode" + std::to_string(mode);
            const std::complex<double> z(0.0, theta / (2 * substeps));
            const auto expected = std::pow(1.0 + z + z * z / 2.0 + z * z * z / 6.0,
                                           2 * substeps * steps);
            const auto measured = run(PIC::FieldTimeIntegrator::SSPRK3, substeps, iso, false);
            expect_near(tag + ".complex_error", std::abs(measured - expected), 0.0, 2.0e-11);
            expect_true(tag + ".does_not_grow", std::abs(measured) < 1.0);
            report_measured(tag + ".amplitude", std::abs(measured), "RK polynomial predicts", std::abs(expected));
            const auto stale = run(PIC::FieldTimeIntegrator::SSPRK3, substeps, iso, true);
            expect_near(tag + ".ignores_standing_E", std::abs(stale - measured), 0.0, 0.0);
        }

    // The old path is a control, not overwritten by the new scheme. Its first
    // full step is two fresh midpoint pieces; subsequent steps carry the E of
    // the previous closing midpoint into the opening predictor.
    const std::complex<double> z(0.0, theta / 2.0);
    const auto first = std::pow(1.0 + z + z * z / 2.0, 2);
    const auto later = 1.0 + 2.0 * z + 2.0 * z * z + 0.75 * z * z * z;
    const auto expected = first * std::pow(later, steps - 1);
    const auto baseline = run(PIC::FieldTimeIntegrator::MidpointPredictorCorrector, 1, false, false);
    expect_near("midpoint_predictor_corrector.whistler.complex_error", std::abs(baseline - expected), 0.0, 2.0e-11);
    expect_true("midpoint_predictor_corrector.whistler.growth_control", std::abs(baseline) > 1.0);
    }
}

// With a Faraday-only source filter, a linear 1-D whistler has frequency
// omega_filtered = omega_Yee * cos^2(kh/2). Ohm still differentiates the raw
// B, so a second factor would be wrong. Check the actual SSPRK3 dispatcher,
// all three stages and both driver halves at N=1/2 against that symbol.
//
// The source filter deliberately retains the outermost planes unsmoothed;
// therefore a global periodic Fourier eigenmode is not exact at those planes.
// We use periodic callbacks but measure a full wavelength deep in a wide box
// before the boundary stencil can reach it: at most 12 pieces * 3 RK stages
// * 2 cells = 72 cells at N=2, against more than 100 cells of clearance.
void test_ssprk3_faraday_filter_production()
{
    constexpr index_t nx = 258, nt = 8;
    constexpr int steps = 3;
    const double h = 1.0, B0 = 1.0e3, n0 = 1.0e13;
    for (int wavelength : {8, 4, 2}) {
        const double kw = 2.0 * PIC::Constants::pi() / wavelength;
        const double kd = 2.0 * std::sin(kw / 2.0) / h;
        const double omega = PIC::Constants::c() * B0 * kd * kd
                             / (4.0 * PIC::Constants::pi() * PIC::Constants::e() * n0);
        const double theta = wavelength == 8 ? 0.12 : 0.4;
        const double tau = theta / omega;
        const double transfer = wavelength == 2 ? 0.0 : std::pow(std::cos(kw / 2.0), 2.0);
        const double omega_bound = PIC::Constants::c() * B0 * 12.0
                                   / (4.0 * PIC::Constants::pi() * PIC::Constants::e() * n0 * h * h);
        expect_true("ssprk3.faraday_filter.entire_unfiltered_spectrum_is_resolved",
                    omega_bound * tau / 2.0 < std::sqrt(3.0));
        for (int substeps : {1, 2}) {
            const std::string tag = "ssprk3.faraday_filter.lambda" + std::to_string(wavelength)
                                    + ".N" + std::to_string(substeps);
            const auto run = [&](double strength) {
                reset_test_config(h, tau);
                auto& params = PIC::Config::parameters();
                params.field_time_integrator = PIC::FieldTimeIntegrator::SSPRK3;
                params.field_substeps = substeps;
                params.isotropic_curl_enabled = false;
                params.cold_electrons_enabled = true;
                params.resistivity = 0.0;
                params.curl_grid_filter_strength = strength;
                params.curl_grid_filter_passes = 1;
                params.curl_grid_filter_sites = PIC::CurlFilterSites::Faraday;
                params.curl_grid_filter_compensated = false;
                Grid grid(nx, nt, nt, h);
                for (index_t i = 0; i < nx; ++i)
                    for (index_t j = 0; j < nt; ++j)
                        for (index_t k = 0; k < nt; ++k) {
                            Cell& cell = grid(i,j,k);
                            const double phase = kw * (static_cast<double>(i) - 1.0);
                            cell.NP = n0;
                            cell.B = DblVector(B0, std::cos(phase), std::sin(phase));
                            cell.eta = 0.0;
                            cell.Te = 0.0;
                            cell.UP = DblVector(0.0,0.0,0.0);
                        }
                PIC::SolverWorkspace ws;
                std::vector<DblVector> electric_before_curl;
                bool stored_E_unchanged = true;
                int checked_curls = 0;
                const auto sync = [&](PIC::FieldStage stage) {
                    if (stage == PIC::FieldStage::MagneticField && !electric_before_curl.empty()) {
                        for (size_t i = 0; i < grid.raw_size(); ++i)
                            stored_E_unchanged = stored_E_unchanged
                                                 && grid.raw_get(i).E == electric_before_curl[i];
                        ++checked_curls;
                        electric_before_curl.clear();
                    }
                    sync_periodic_test_stage(grid, stage);
                    if (stage == PIC::FieldStage::ElectricField) {
                        electric_before_curl.resize(grid.raw_size());
                        for (size_t i = 0; i < grid.raw_size(); ++i)
                            electric_before_curl[i] = grid.raw_get(i).E;
                    }
                };
                sync(PIC::FieldStage::MagneticField);
                for (int step = 0; step < steps; ++step)
                    for (int half = 0; half < 2; ++half) {
                        if (half == 1) {
                            PIC::calc_electrons_velocity(grid, params, ws);
                            sync_periodic_test_stage(grid, PIC::FieldStage::ElectronVelocity);
                            PIC::calc_electric_field(grid, params, ws, 0.0);
                            sync_periodic_test_stage(grid, PIC::FieldStage::ElectricField);
                        }
                        for (int s = 0; s < substeps; ++s)
                            PIC::advance_magnetic_field_piece(grid, params, ws, 1.0 / substeps,
                                                              0.5 * tau / substeps, sync);
                    }
                expect_true(tag + ".Faraday_does_not_overwrite_stored_E", stored_E_unchanged);
                expect_true(tag + ".all_RK_curls_checked", checked_curls == 3 * 2 * substeps * steps);
                std::complex<double> amplitude(0.0,0.0);
                for (index_t i = 120; i < 120 + static_cast<index_t>(wavelength); ++i) {
                    const Cell& cell = grid(i,nt/2,nt/2);
                    amplitude += std::complex<double>(cell.B.y,cell.B.z) * std::polar(1.0,-kw*(i-1));
                }
                return amplitude / static_cast<double>(wavelength);
            };
            const auto filtered = run(1.0), plain = run(0.0);
            const auto expected = [&](double response) {
                const std::complex<double> z(0.0,theta * response / (2 * substeps));
                return std::pow(1.0 + z + z*z/2.0 + z*z*z/6.0, 2 * substeps * steps);
            };
            expect_near(tag + ".filtered_complex_error", std::abs(filtered-expected(transfer)), 0.0, 3e-12);
            expect_near(tag + ".plain_complex_error", std::abs(plain-expected(1.0)), 0.0, 3e-12);
            expect_true(tag + ".filter_changes_production_evolution", std::abs(filtered-plain) > .01);
            expect_true(tag + ".filtered_amplitude_does_not_grow", std::abs(filtered) <= 1.0 + 3e-12);
            report_measured(tag + ".amplitude", std::abs(filtered), "filtered RK polynomial predicts", std::abs(expected(transfer)));
            report_measured(tag + ".phase", std::arg(filtered), "filtered RK polynomial predicts", std::arg(expected(transfer)));
        }
    }
}

// The Faraday source may vary arbitrarily (including near the filter's raw
// boundary planes), but a shared E followed by the Yee curl still has zero
// ordinary divergence. Include genuinely 3-D data and N=1/2, then ensure the
// enabled filter changes the actual dispatcher result rather than only scratch.
void test_ssprk3_faraday_filter_divergence()
{
    constexpr index_t n = 12;
    const double h = .7, tau = 1e-10;
    for (int substeps : {1, 2}) {
      for (int mask : {0, 1, 2}) {
        reset_test_config(h,tau);
        auto& params = PIC::Config::parameters();
        params.field_time_integrator = PIC::FieldTimeIntegrator::SSPRK3;
        params.field_substeps = substeps;
        params.isotropic_curl_enabled = false;
        params.cold_electrons_enabled = true;
        params.curl_grid_filter_passes = 1;
        params.curl_grid_filter_sites = PIC::CurlFilterSites::Faraday;
        params.curl_grid_filter_compensated = false;
        Grid seed(n,n,n,h);
        std::mt19937 gen(20260910u);
        std::uniform_real_distribution<double> random(-1.0,1.0);
        for (size_t i = 0; i < seed.raw_size(); ++i) {
            Cell& cell = seed.raw_get(i);
            cell.NP = 1e13;
            cell.B = DblVector(1e3+random(gen),random(gen),random(gen));
            cell.UP = DblVector(.1*random(gen),.1*random(gen),.1*random(gen));
            cell.eta = 0.0;
            cell.Te = 0.0;
        }
        if (mask != 0)
            for (index_t i = 3; i <= 8; ++i)
                for (index_t j = 3; j <= 8; ++j)
                    for (index_t k = 3; k <= 8; ++k)
                        if (mask == 1)
                            seed(i,j,k).set_solid(true);
                        else
                            seed(i,j,k).set_floored(true);
        sync_periodic_test_field(seed,&Cell::B);
        const auto run = [&](double strength) {
            params.curl_grid_filter_strength = strength;
            Grid grid = seed;
            PIC::SolverWorkspace ws;
            const auto sync = [&](PIC::FieldStage stage) { sync_periodic_test_stage(grid,stage); };
            for (int piece = 0; piece < 2 * substeps; ++piece)
                PIC::advance_magnetic_field_piece(grid,params,ws,1.0/substeps,0.5*tau/substeps,sync);
            return grid;
        };
        const Grid filtered = run(1.0), plain = run(0.0);
        double divergence_change = 0.0, field_difference = 0.0;
        for (index_t i = 2; i < n-2; ++i)
            for (index_t j = 2; j < n-2; ++j)
                for (index_t k = 2; k < n-2; ++k) {
                    divergence_change = std::max(divergence_change,
                        std::abs(PIC::native_magnetic_divergence(filtered,i,j,k)
                                 - PIC::native_magnetic_divergence(seed,i,j,k)));
                    field_difference = std::max(field_difference,(filtered(i,j,k).B-plain(i,j,k).B).get_len());
                }
        const std::string tag = "ssprk3.faraday_filter.divergence.N" + std::to_string(substeps)
                                + (mask == 0 ? ".live" : mask == 1 ? ".solid" : ".floored");
        expect_near(tag + ".ordinary_D_preserved",divergence_change,0.0,3e-12);
        expect_true(tag + ".filter_changes_B",field_difference > 1e-5);
        if (mask != 0)
            expect_vector_near(tag + ".held_interior_unchanged",filtered(5,5,5).B,seed(5,5,5).B,0.0);
        report_measured(tag,divergence_change,"roundoff ceiling",3e-12);
      }
    }
}

// Neither changing the integrator nor accepting RK convex combinations may
// create ordinary divergence for a Yee curl. The isotropic spatial operator
// remains an explicit positive control: SSPRK3 must not hide its div source.
void test_ssprk3_divergence_and_held_fields()
{
    constexpr index_t n = 12;
    const double h = 1.0, tau = 1.0e-10;
    for (bool iso : {false, true}) {
        reset_test_config(h, tau);
        auto& params = PIC::Config::parameters();
        params.field_time_integrator = PIC::FieldTimeIntegrator::SSPRK3;
        params.isotropic_curl_enabled = iso;
        params.cold_electrons_enabled = true;
        Grid seed(n, n, n, h);
        std::mt19937 gen(20260909u);
        std::uniform_real_distribution<double> random(-1.0, 1.0);
        for (size_t i = 0; i < seed.raw_size(); ++i) {
            Cell& cell = seed.raw_get(i);
            cell.NP = 1.0e13;
            cell.B = DblVector(1.0e3 + random(gen), random(gen), random(gen));
            cell.eta = 0.0;
            cell.UP = DblVector(0.0, 0.0, 0.0);
        }
        sync_periodic_test_field(seed, &Cell::B);
        Grid grid = seed;
        PIC::SolverWorkspace ws;
        const auto sync = [&](PIC::FieldStage stage) { sync_periodic_test_stage(grid, stage); };
        PIC::advance_magnetic_field_piece(grid, params, ws, 1.0, 0.5 * tau, sync);
        const auto div = [](const Grid& g, index_t i, index_t j, index_t k) {
            return g(i,j,k).B.x - g(i-1,j,k).B.x + g(i,j,k).B.y - g(i,j-1,k).B.y
                   + g(i,j,k).B.z - g(i,j,k-1).B.z;
        };
        double change = 0.0;
        for (index_t i = 1; i < n - 1; ++i)
            for (index_t j = 1; j < n - 1; ++j)
                for (index_t k = 1; k < n - 1; ++k)
                    change = std::max(change, std::abs(div(grid,i,j,k) - div(seed,i,j,k)));
        if (iso)
            expect_true("ssprk3.isotropic_still_has_ordinary_div_source", change > 1.0e-5);
        else
            expect_near("ssprk3.yee_preserves_ordinary_div", change, 0.0, 1.0e-12);

        for (bool solid : {false, true}) {
            grid = seed;
            params.freeze_empty_cell_field = !solid;
            for (index_t i = 4; i <= 6; ++i)
                for (index_t j = 4; j <= 6; ++j)
                    for (index_t k = 4; k <= 6; ++k) {
                        if (solid) grid(i,j,k).set_solid(true);
                        else grid(i,j,k).set_floored(true);
                    }
            PIC::advance_magnetic_field_piece(grid, params, ws, 1.0, 0.5 * tau, sync);
            const std::string tag = std::string("ssprk3.held.") + (iso ? "isotropic." : "yee.")
                                    + (solid ? "solid" : "floored");
            expect_vector_near(tag, grid(5,5,5).B, seed(5,5,5).B, 0.0);
            expect_true(tag + ".live_field_moves", (grid(2,2,2).B - seed(2,2,2).B).get_len() > 1.0e-6);
        }
    }
}

// A circular transverse mode with no guide field has an exactly linear
// resistive transverse update, even though the production Hall term is still
// evaluated. The current magnitude is uniform. Thus the three stage powers
// and their weighted integral are known independently of the implementation.
void test_ssprk3_resistive_stage_weights()
{
    constexpr index_t nx = 18, nt = 8;
    const double h = 1.0, dt = 2.0e-10, decay = 0.2;
    const double kw = 2.0 * PIC::Constants::pi() / (nx - 2);
    const double kd = 2.0 * std::sin(kw / 2.0) / h;
    const double c = PIC::Constants::c();
    const double eta = decay * 4.0 * PIC::Constants::pi() / (c * c * kd * kd * dt);
    reset_test_config(h, 2.0 * dt);
    auto& params = PIC::Config::parameters();
    params.field_time_integrator = PIC::FieldTimeIntegrator::SSPRK3;
    params.cold_electrons_enabled = false;
    Grid grid(nx, nt, nt, h);
    for (index_t i = 0; i < nx; ++i)
        for (index_t j = 0; j < nt; ++j)
            for (index_t k = 0; k < nt; ++k) {
                Cell& cell = grid(i,j,k);
                const double phase = kw * (static_cast<double>(i) - 1.0);
                cell.B = DblVector(0.0, std::cos(phase), std::sin(phase));
                cell.NP = 1.0e13;
                cell.Te = 10.0;
                cell.eta = eta;
                cell.UP = DblVector(0.0,0.0,0.0);
            }
    sync_periodic_test_field(grid, &Cell::B);
    PIC::SolverWorkspace ws;
    params.resistive_dissipation = 0.0;
    const auto sync = [&](PIC::FieldStage stage) { sync_periodic_test_stage(grid, stage); };
    PIC::advance_magnetic_field_piece(grid, params, ws, 1.0, dt, sync);

    const double s1 = 1.0 - decay, s2 = 1.0 - decay / 2.0 + decay * decay / 4.0;
    const double volume = (nx - 2) * (nt - 2) * (nt - 2) * h * h * h;
    const double j2 = std::pow(PIC::Constants::c_4pi() * kd, 2.0);
    const double expected_heat = eta * j2 * volume * dt * (1.0 / 6.0 + s1*s1 / 6.0 + 2.0*s2*s2 / 3.0);
    double deposited = 0.0;
    for (double heat : ws.joule_energy) deposited += heat * h * h * h;
    expect_near("ssprk3.resistive_weighted_ledger", params.resistive_dissipation / expected_heat, 1.0, 2.0e-12);
    expect_near("ssprk3.resistive_weighted_joule", deposited / expected_heat, 1.0, 2.0e-12);
    const double expected_B = 1.0 - decay + decay*decay / 2.0 - decay*decay*decay / 6.0;
    expect_near("ssprk3.resistive_mode_amplitude", grid(1,nt/2,nt/2).B.y, expected_B, 2.0e-13);
}

void test_native_magnetic_diagnostics_output()
{
    for (index_t n : {7u, 12u}) {
        ScopedTemporaryDirectory directory("native_magnetic_diagnostics_" + std::to_string(n));
        const double h = 0.7, tau = 0.012345678901234567;
        reset_test_config(h, tau);
        auto& params = PIC::Config::parameters();
        params.B_scale = 3.7;
        params.T_scale = 0.125;
        Grid grid(n,n,n,h);
        const double ax = 0.12345678901234567, ay = -0.37, az = 0.01587654321098765;
        for (index_t i = 0; i < n; ++i)
            for (index_t j = 0; j < n; ++j)
                for (index_t k = 0; k < n; ++k) {
                    grid(i,j,k).B = DblVector(ax * i * h, ay * j * h, az * k * h);
                    grid(i,j,k).NP = 1.0e13;
                }
        const index_t held_lo = n == 7 ? 2 : 4;
        for (index_t i = held_lo; i <= held_lo + 1; ++i)
            for (index_t j = held_lo; j <= held_lo + 1; ++j)
                for (index_t k = held_lo; k <= held_lo + 1; ++k)
                    grid(i,j,k).set_solid(true);
        expect_near("native_div.linear_field", PIC::native_magnetic_divergence(grid,3,3,3), ax+ay+az, 5.0e-16);
        expect_true("native_div.held_uses_eight_centres",
                    PIC::native_magnetic_held_neighbors(grid,params,held_lo+1,held_lo+1,held_lo+1) == 8);
        Grid before = grid;
        PIC::MagneticDiagnostics diagnostics;
        diagnostics.begin(grid, params);
        bool unchanged = true;
        for (size_t i = 0; i < grid.raw_size(); ++i)
            unchanged = unchanged && grid.raw_get(i).B == before.raw_get(i).B
                        && grid.raw_get(i).NP == before.raw_get(i).NP;
        expect_true("native_div.begin_is_read_only", unchanged);

        const index_t probe = n / 2;
        grid(probe,probe,probe).B.x += 0.12345678901234567;
        diagnostics.record(grid,params,1,PIC::MagneticDiagnosticPhase::HalfStep,true);
        diagnostics.record(grid,params,1,PIC::MagneticDiagnosticPhase::FullStep);
        std::ifstream log("div_b.txt");
        std::string line;
        std::getline(log,line);
        const auto columns = split_tab_line(line);
        const auto col = [&](const char* name) { return find_column(columns,name); };
        size_t rows = 0;
        while (std::getline(log,line)) {
            if (line.empty()) continue;
            const auto values = split_tab_line(line);
            const std::string phase = values[col("phase")], region = values[col("region")];
            const size_t count = std::stoull(values[col("count")]);
            const size_t physical = (n-4)*(n-4)*(n-4), interior = (n-6)*(n-6)*(n-6);
            const size_t eroded = n > 8 ? (n-8)*(n-8)*(n-8) : 0;
            const size_t mixed = n == 7 ? 0 : 26;
            const size_t expected_count = region == "physical" ? physical : region == "interior" ? interior
                : region == "boundary" ? physical-interior : region == "eroded" ? eroded
                : region == "interior_live" ? interior-mixed-1 : region == "interior_mixed" ? mixed : 1;
            expect_true("native_div.region_count."+region, count == expected_count);
            const double time = phase == "initial" ? 0.0 : phase == "half" ? tau/2.0 : tau;
            expect_near("native_div.time."+phase, std::stod(values[col("t_seconds")]), time, 0.0);
            expect_near("native_div.normalized_time."+phase, std::stod(values[col("t_normalized")]), time/params.T_scale, 0.0);
            if (count == 0) {
                expect_true("native_div.empty_region_is_nan", std::isnan(std::stod(values[col("rms")])));
            } else if (phase == "initial") {
                expect_near("native_div.initial_delta", std::stod(values[col("delta_max_abs")]), 0.0, 0.0);
            }
            ++rows;
        }
        expect_true("native_div.three_phases_seven_regions", rows == 21);

        const std::string map_name = "div_b_z_"+std::to_string(probe)+"_half_1.tsv";
        std::ifstream map(map_name);
        std::getline(map,line);
        const auto map_columns = split_tab_line(line);
        const auto mc = [&](const char* name) { return find_column(map_columns,name); };
        bool found = false;
        while (std::getline(map,line)) {
            const auto values = split_tab_line(line);
            if (std::stoul(values[mc("i")]) != probe || std::stoul(values[mc("j")]) != probe) continue;
            const double actual = PIC::native_magnetic_divergence(grid,probe,probe,probe);
            const double initial = PIC::native_magnetic_divergence(before,probe,probe,probe);
            expect_near("native_div.map_roundtrips_native_double", std::stod(values[mc("div_b")]), actual, 0.0);
            expect_near("native_div.map_roundtrips_delta", std::stod(values[mc("delta_div_b")]), actual-initial, 0.0);
            expect_near("native_div.map_normalization", std::stod(values[mc("norm_div_b")]), h/params.B_scale*actual, 0.0);
            found = true;
        }
        expect_true("native_div.map_contains_probe", found);
    }
}

// Audit 1.2 -- the heat solver runs each directional sweep with a third of the
// time step, so the electron thermal diffusivity in force is a third of the one
// the case states.
//
// The three sweeps of the directional splitting are not three parts of one
// step: each is a complete implicit step for its own direction, and applying
// them in turn advances the full three-dimensional operator by the step each
// one used. Dividing the step by three therefore divides the diffusivity by
// three as well.
//
// The measurement uses the exact moment identity of the discrete diffusion
// operator. With a uniform electron density the face-averaged coefficient is
// uniform too, the implicit sweep is (I - chi*dt*D2), and multiplying it by the
// square of the coordinate and summing gives the variance of the temperature
// perturbation growing by exactly 2*chi*dt per sweep, whatever the shape of the
// profile. A sweep across one direction leaves the variances along the other
// two untouched, so after one call each of the three variances must have grown
// by 2*chi*tau. The profile is a narrow Gaussian nine widths away from the wall,
// so the boundary values the sweep treats as fixed carry no weight.
//
// Expected to fail on all three axes, by exactly a factor of three.
void test_heat_solver_effective_diffusivity()
{
    const double h   = 1.0;
    const double tau = 1.0e-8;
    reset_test_config(h, tau);
    PIC::Config::Parameters& params       = PIC::Config::parameters();
    params.cold_electrons_enabled         = false;
    params.electron_thermal_diffusivity   = 0.6 * h * h / tau; // diffusion number 0.6
    const double chi                      = params.electron_thermal_diffusivity;

    constexpr index_t n      = 41;
    const double      centre = 20.0;
    const double      sigma  = 2.0 * h;
    Grid              grid(n, n, n, h);
    for (index_t i = 0; i < n; ++i)
        for (index_t j = 0; j < n; ++j)
            for (index_t k = 0; k < n; ++k) {
                const double dx = ((double)i - centre) * h;
                const double dy = ((double)j - centre) * h;
                const double dz = ((double)k - centre) * h;
                Cell&        cell = grid(i, j, k);
                cell.NP           = 1.0;
                cell.Te           = 1.0 + std::exp(-0.5 * (dx * dx + dy * dy + dz * dz) / (sigma * sigma));
                cell.UE           = DblVector(0.0, 0.0, 0.0);
                cell.UP           = DblVector(0.0, 0.0, 0.0);
                cell.B            = DblVector(0.0, 0.0, 0.0);
                cell.E            = DblVector(0.0, 0.0, 0.0);
            }

    // Second moment of the temperature perturbation about the centre, per axis.
    auto axis_variance = [&](int axis) {
        double m0 = 0.0, m2 = 0.0;
        for (index_t i = 0; i < n; ++i)
            for (index_t j = 0; j < n; ++j)
                for (index_t k = 0; k < n; ++k) {
                    const double w = grid(i, j, k).Te - 1.0;
                    const double d = (((axis == 0) ? (double)i : (axis == 1) ? (double)j : (double)k) - centre) * h;
                    m0 += w;
                    m2 += w * d * d;
                }
        return m2 / m0;
    };

    // Two calls with the opposite sweep order, so that a failure cannot be
    // blamed on which direction happens to go first.
    const char* axis_name[3] = {"x", "y", "z"};
    for (index_t step = 2; step <= 3; ++step) {
        const double before[3] = {axis_variance(0), axis_variance(1), axis_variance(2)};
        PIC::HeatSolver::solve(grid, step);
        for (int axis = 0; axis < 3; ++axis) {
            const double growth = axis_variance(axis) - before[axis];
            const std::string name =
                std::string("heat_solver.variance_growth_") + axis_name[axis] + "_step" + std::to_string(step);
            if (axis == 0)
                report_measured(name, growth, "the stated diffusivity requires", 2.0 * chi * tau);
            expect_near(name, growth, 2.0 * chi * tau, 1.0e-5);
        }
    }
}

// Audit 2.11 -- the transversely smoothed curl conserves the smoothed
// divergence of B, not the divergence of B.
//
// The existing check Faraday_div_curl_free measures, for that option, the
// divergence taken with the same transverse smoothing built into the stencil,
// and it is zero because a smoothed curl is divergence-free in the smoothed
// sense. The divergence that matters for the field the particles are pushed
// with is the plain one, and this check measures that.
//
// The plain scheme is the control and its increment is divergence-free to
// round-off: the divergence and the curl are the same backward differences
// taken in the two orders, so they telescope whatever E is handed to them.
//
// The smoothed scheme's is not, and this does not merely note that -- it pins
// the leak to the expression it is derived from, so the number cannot drift
// without the derivation drifting with it. Grouping the divergence of the
// increment by which component of E each term reads gives
//
//   div dB = -g * [ dx dy (D2x - D2y) Ez
//                 + dy dz (D2y - D2z) Ex
//                 + dz dx (D2z - D2x) Ey ]
//
// with dx the backward difference along x and D2x the second difference along
// it. What stands in each bracket is the difference of the two transverse
// smoothers that meet in that component of E: in the plain curl the same pair
// of operators arrives in the other order and cancels term by term, whereas
// here d_y E_z is smoothed over x and z while d_x E_z is smoothed over y and
// z, and nothing cancels. The centre weight 1 - 4g drops out of every bracket,
// which is why the leak is exactly first order in g -- measured by the second
// smoothed variant, and the reason a scan over the weight moves the
// solenoidality of B along with the anisotropy of the operator
// (docs/audits/Code_Audit_2026-09-05.md, section 2.11).
// The magnetic field that the motional term of Ohm's law needs at a face is
// carried there by a two-point average along ONE axis, and a two-point average
// leaves one eighth of the second derivative along that same axis and nothing
// along the others. The remainder is therefore one-sided, and a one-sided
// remainder of an axially symmetric field carries a two-fold angular component
// that the outer curl turns into the four-fold one.
//
// The statement is put here without any angle at all, in the form it is true
// in: the same component of B reaches two different faces by averages along two
// different axes, so the two carry different remainders. With
// ohm_face_B_isotropic_enabled the three-point pass across the interpolation
// direction adds the missing second derivative and the two remainders become
// equal -- one eighth of the plane Laplacian in both cases.
//
// Everything here is quadratic, so both statements hold to round-off rather
// than to a discretisation order, and the coordinates are measured from the
// probe cell, so the remainder is the whole of what is measured instead of a
// small difference of large numbers.
void test_ohm_face_B_isotropic()
{
    const double h = 0.5;
    const double U = 1.0e8; // cm/s, the electron flow that exposes a face value

    constexpr index_t n  = 12;
    constexpr index_t p  = 5; // the probe cell, well inside the solved region
    const double      cc = PIC::Constants::c();

    // B_a = sum over axes of coef[a][axis] * (coordinate along that axis)^2,
    // with nine different coefficients so that no two remainders coincide by
    // accident.
    const double coef[3][3] = {{1.0, 2.0, 3.0}, {5.0, 7.0, 11.0}, {13.0, 17.0, 19.0}};

    // Which face average each probe exposes, and how. `carried` is the axis the
    // production two-point average runs along; `across` is the axis the new
    // pass runs along, which is the face's own axis.
    struct Probe
    {
        const char* tag;
        int         flow;   // the one non-zero component of UE
        int         e_comp; // the component of E that shows the face value
        double      sign;   // E[e_comp] = sign * U * B_face / c
        int         comp;   // which component of B is carried
        int         carried;
        int         across;
    };
    const Probe probes[] = {
        {"face_y.Bz", 0, 1, +1.0, 2, 0, 1}, {"face_z.By", 0, 2, -1.0, 1, 0, 2},
        {"face_x.Bz", 1, 0, -1.0, 2, 1, 0}, {"face_z.Bx", 1, 2, +1.0, 0, 1, 2},
        {"face_x.By", 2, 0, +1.0, 1, 2, 0}, {"face_y.Bx", 2, 1, -1.0, 0, 2, 1},
    };
    constexpr int probe_count = (int)(sizeof(probes) / sizeof(probes[0]));

    double residual[2][probe_count] = {};

    for (int on = 0; on < 2; ++on) {
        for (int pr = 0; pr < probe_count; ++pr) {
            const Probe& probe = probes[pr];

            reset_test_config(h, 1.0e-12);
            PIC::Config::Parameters& params     = PIC::Config::parameters();
            params.cold_electrons_enabled       = true;
            params.resistivity                  = 0.0;
            params.hyper_resistivity            = 0.0;
            params.ohm_face_B_isotropic_enabled = (on == 1);

            DblVector UE(0.0, 0.0, 0.0);
            UE[(size_t)probe.flow] = U;

            Grid grid(n, n, n, h);
            for (index_t i = 0; i < n; ++i)
                for (index_t j = 0; j < n; ++j)
                    for (index_t k = 0; k < n; ++k) {
                        const double r[3] = {((double)i - p) * h, ((double)j - p) * h, ((double)k - p) * h};
                        Cell&        cell  = grid(i, j, k);
                        cell.NP            = 1.0e13;
                        cell.Te            = 0.0;
                        cell.eta           = 0.0;
                        cell.UP            = DblVector(0.0, 0.0, 0.0);
                        cell.UE            = UE;
                        cell.E             = DblVector(0.0, 0.0, 0.0);
                        for (size_t a = 0; a < 3; ++a)
                            cell.B[a] = coef[a][0] * r[0] * r[0] + coef[a][1] * r[1] * r[1]
                                      + coef[a][2] * r[2] * r[2];
                    }

            PIC::SolverWorkspace workspace;
            PIC::calc_electric_field(grid, params, workspace, PIC::Config::tau());

            // The face value the solver used, read back out of the one term of
            // Ohm's law that is not zero here.
            const double measured = probe.sign * cc * grid(p, p, p).E[(size_t)probe.e_comp] / U;

            // The continuous field at the midpoint of the two samples the
            // production average took: half a cell along the carried axis.
            double r[3]        = {0.0, 0.0, 0.0};
            r[probe.carried]   = 0.5 * h;
            const double exact = coef[probe.comp][0] * r[0] * r[0] + coef[probe.comp][1] * r[1] * r[1]
                               + coef[probe.comp][2] * r[2] * r[2];

            residual[on][pr] = measured - exact;

            // A two-point average leaves h^2/8 of the second derivative along
            // the axis it ran on, which for this field is h^2/4 times the
            // coefficient; the transverse pass adds the same share of the
            // second derivative along the face's own axis.
            const double predicted = 0.25 * h * h
                                   * (coef[probe.comp][probe.carried]
                                      + (on == 1 ? coef[probe.comp][probe.across] : 0.0));
            const std::string name =
                std::string("ohm_face_B_isotropic.") + (on == 1 ? "on." : "off.") + probe.tag;
            report_measured(name, residual[on][pr], "the derivation predicts", predicted);
            expect_near(name, residual[on][pr] - predicted, 0.0, 1.0e-12);
        }
    }

    // The isotropy itself: one and the same component of B carried to two
    // different faces. With the flag off the two remainders are as far apart as
    // the two second derivatives are; with it on they agree exactly.
    struct Pair
    {
        const char* tag;
        int         a;
        int         b;
    };
    const Pair pairs[] = {{"Bz", 0, 2}, {"By", 1, 4}, {"Bx", 3, 5}};
    for (const Pair& pair : pairs) {
        const double      off  = residual[0][pair.a] - residual[0][pair.b];
        const double      onn  = residual[1][pair.a] - residual[1][pair.b];
        const std::string base = std::string("ohm_face_B_isotropic.two_faces_agree.") + pair.tag;

        report_measured(base + ".off", off, "must differ from zero by at least", 1.0e-3 * h * h);
        expect_true(base + ".off", std::fabs(off) > 1.0e-3 * h * h);
        report_measured(base + ".on", onn, "must be", 0.0);
        expect_near(base + ".on", onn, 0.0, 1.0e-12);
    }
}

void test_isotropic_curl_plain_divergence()
{
    const double h = 1.0;

    constexpr index_t n   = 12;
    const auto        idx = [](index_t i, index_t j, index_t k) { return ((size_t)i * n + j) * n + k; };

    struct Variant
    {
        const char* tag;
        bool        iso;
        double      g;
    };
    // The second smoothed variant is the first one's weight doubled, which the
    // derivation says has to double the leak and nothing else about it.
    const Variant variants[] = {{"plain", false, 0.0}, {"isotropic", true, 1.0 / 24.0}, {"isotropic_2g", true, 1.0 / 12.0}};

    double leak[3] = {0.0, 0.0, 0.0};
    int    v       = 0;

    for (const Variant& var : variants) {
        // tau such that c*tau/(2h) = 1: the increment of B is then the raw curl of E.
        reset_test_config(h, 2.0 * h / PIC::Constants::c());
        PIC::Config::Parameters& params = PIC::Config::parameters();
        params.isotropic_curl_enabled   = var.iso;
        if (var.iso)
            params.isotropic_curl_weight = var.g;

        // The same seed every time, so the variants differ by the operator and
        // by nothing else.
        std::mt19937                           gen(20260906u);
        std::uniform_real_distribution<double> dist(-1.0, 1.0);
        Grid                                   grid(n, n, n, h);
        for (size_t i = 0; i < grid.raw_size(); ++i) {
            Cell& cell = grid.raw_get(i);
            cell.NP    = 1.0;
            cell.E     = DblVector(dist(gen), dist(gen), dist(gen));
            cell.B     = DblVector(0.0, 0.0, 0.0);
        }

        // The three brackets of the derivation, one per component of E. The
        // -2*f of each second difference cancels between the two, so only the
        // four neighbours are written out.
        std::vector<double> bx_Ez(n * n * n, 0.0); // (D2x - D2y) Ez
        std::vector<double> by_Ex(n * n * n, 0.0); // (D2y - D2z) Ex
        std::vector<double> bz_Ey(n * n * n, 0.0); // (D2z - D2x) Ey
        for (index_t i = 1; i + 1 < n; ++i)
            for (index_t j = 1; j + 1 < n; ++j)
                for (index_t k = 1; k + 1 < n; ++k) {
                    bx_Ez[idx(i, j, k)] = (grid(i + 1, j, k).E.z + grid(i - 1, j, k).E.z)
                                        - (grid(i, j + 1, k).E.z + grid(i, j - 1, k).E.z);
                    by_Ex[idx(i, j, k)] = (grid(i, j + 1, k).E.x + grid(i, j - 1, k).E.x)
                                        - (grid(i, j, k + 1).E.x + grid(i, j, k - 1).E.x);
                    bz_Ey[idx(i, j, k)] = (grid(i, j, k + 1).E.y + grid(i, j, k - 1).E.y)
                                        - (grid(i + 1, j, k).E.y + grid(i - 1, j, k).E.y);
                }

        PIC::SolverWorkspace workspace;
        PIC::calc_magnetic_field_half_time(grid, params, workspace);

        double worst      = 0.0; // the leak itself
        double worst_pred = 0.0; // the same quantity from the derivation
        double worst_gap  = 0.0; // how far the two are apart
        for (index_t i = 2; i + 2 < n; ++i)
            for (index_t j = 2; j + 2 < n; ++j)
                for (index_t k = 2; k + 2 < n; ++k) {
                    const double div = (grid(i, j, k).B.x - grid(i - 1, j, k).B.x)
                                     + (grid(i, j, k).B.y - grid(i, j - 1, k).B.y)
                                     + (grid(i, j, k).B.z - grid(i, j, k - 1).B.z);

                    // Each bracket closed by its own pair of backward differences.
                    const double tx = bx_Ez[idx(i, j, k)] - bx_Ez[idx(i - 1, j, k)]
                                    - bx_Ez[idx(i, j - 1, k)] + bx_Ez[idx(i - 1, j - 1, k)];
                    const double ty = by_Ex[idx(i, j, k)] - by_Ex[idx(i, j - 1, k)]
                                    - by_Ex[idx(i, j, k - 1)] + by_Ex[idx(i, j - 1, k - 1)];
                    const double tz = bz_Ey[idx(i, j, k)] - bz_Ey[idx(i, j, k - 1)]
                                    - bz_Ey[idx(i - 1, j, k)] + bz_Ey[idx(i - 1, j, k - 1)];
                    const double predicted = -var.g * (tx + ty + tz);

                    worst      = std::max(worst, std::fabs(div));
                    worst_pred = std::max(worst_pred, std::fabs(predicted));
                    worst_gap  = std::max(worst_gap, std::fabs(div - predicted));
                }
        leak[v++] = worst;

        // For the plain curl the derived expression is identically zero, so
        // this one comparison is both the control and the identity check.
        const std::string name = std::string("isotropic_curl.plain_divergence.") + var.tag;
        report_measured(name, worst, var.iso ? "the derivation predicts" : "a plain curl telescopes to", worst_pred);
        expect_near(name, worst_gap, 0.0, 1.0e-12);
    }

    // First order in g, exactly: the weight multiplies the whole expression and
    // appears nowhere else in it.
    const double ratio = leak[2] / leak[1];
    report_measured("isotropic_curl.plain_divergence.grows_with_the_weight", ratio, "doubling the weight predicts", 2.0);
    expect_near("isotropic_curl.plain_divergence.grows_with_the_weight", ratio, 2.0, 1.0e-9);
}

// A magnetic field whose discrete divergence is zero to round-off: the curl of
// an analytic vector potential sampled at the electric-field positions, taken
// with the same backward differences the induction step uses. The zero is exact
// rather than small, which is what lets the two tests below read a divergence
// of 1e-12 as a defect instead of as discretisation error. Both use the field,
// so it is built here once.
void fill_divergence_free_B(Grid& grid, int n, double h)
{
    auto Ax = [](double x, double y, double z) { return std::sin(0.7 * x) * std::cos(0.4 * y) * std::sin(0.3 * z); };
    auto Ay = [](double x, double y, double z) { return std::cos(0.5 * x) * std::sin(0.6 * y) * std::cos(0.2 * z); };
    auto Az = [](double x, double y, double z) { return std::sin(0.3 * x) * std::sin(0.5 * y) * std::cos(0.7 * z); };
    // The staggering of E: x-component at (i, j+1/2, k+1/2) and so on round.
    auto AX = [&](int i, int j, int k) { return Ax((double)i * h, ((double)j + 0.5) * h, ((double)k + 0.5) * h); };
    auto AY = [&](int i, int j, int k) { return Ay(((double)i + 0.5) * h, (double)j * h, ((double)k + 0.5) * h); };
    auto AZ = [&](int i, int j, int k) { return Az(((double)i + 0.5) * h, ((double)j + 0.5) * h, (double)k * h); };

    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                Cell& cell = grid((index_t)i, (index_t)j, (index_t)k);
                cell.NP    = 1.0;
                cell.B.x   = (AZ(i, j, k) - AZ(i, j - 1, k)) - (AY(i, j, k) - AY(i, j, k - 1));
                cell.B.y   = (AX(i, j, k) - AX(i, j, k - 1)) - (AZ(i, j, k) - AZ(i - 1, j, k));
                cell.B.z   = (AY(i, j, k) - AY(i - 1, j, k)) - (AX(i, j, k) - AX(i, j - 1, k));
            }
}

// Audit 2.12b -- the hyper-resistive corrector must leave the divergence of B
// alone everywhere, the edge of the range it updates included.
//
// Written as a constant multiple of the fourth difference of B, which is how
// the corrector stood until 2026-09-07, it commutes with the divergence and
// creates none where it is applied on every node its stencil reaches. It is
// applied on a range two nodes narrower than the array, however, and the
// divergence taken at the first node outside that range differenced an updated
// value against an untouched neighbour; nothing in that form restored it.
//
// The form it was rewritten into cannot do this whatever range it covers,
// because the increment is the curl of an auxiliary electric field and the
// divergence of a curl telescopes to zero at every node the increment reaches
// on both sides. Reaching them is the other half: the auxiliary field is given
// the same wall layers the electric field of the induction step is given, so
// the increment covers the whole range the divergence below is read over. The
// deep interior, where the old form was already right, stays as the control.
void test_hyper_resistivity_boundary_divergence()
{
    const double h   = 1.0;
    const double tau = 1.0e-10;
    reset_test_config(h, tau);
    PIC::Config::Parameters& params = PIC::Config::parameters();

    constexpr int n = 16;
    Grid          grid((index_t)n, (index_t)n, (index_t)n, h);
    fill_divergence_free_B(grid, n, h);

    auto divergence = [&](int i, int j, int k) {
        const Cell& c = grid((index_t)i, (index_t)j, (index_t)k);
        return (c.B.x - grid((index_t)(i - 1), (index_t)j, (index_t)k).B.x)
             + (c.B.y - grid((index_t)i, (index_t)(j - 1), (index_t)k).B.y)
             + (c.B.z - grid((index_t)i, (index_t)j, (index_t)(k - 1)).B.z);
    };

    double before = 0.0;
    for (int i = 1; i < n; ++i)
        for (int j = 1; j < n; ++j)
            for (int k = 1; k < n; ++k)
                before = std::max(before, std::fabs(divergence(i, j, k)));
    expect_near("hyper_resistivity.initial_field_is_divergence_free", before, 0.0, 1.0e-12);

    // A fourth-difference damping number of one per cent per step: small enough
    // to be a correction, large enough that its trace is nowhere near round-off.
    const double d4          = 0.01;
    params.hyper_resistivity = d4 * 4.0 * PIC::Constants::pi() * std::pow(h, 4.0)
                               / (PIC::Constants::c() * PIC::Constants::c() * tau);

    PIC::SolverWorkspace workspace;
    PIC::apply_hyper_resistivity(grid, params, workspace);

    double interior = 0.0, shell = 0.0;
    for (int i = 2; i <= n - 2; ++i)
        for (int j = 2; j <= n - 2; ++j)
            for (int k = 2; k <= n - 2; ++k) {
                const bool deep = (i >= 3 && i <= n - 3) && (j >= 3 && j <= n - 3) && (k >= 3 && k <= n - 3);
                const double d  = std::fabs(divergence(i, j, k));
                if (deep)
                    interior = std::max(interior, d);
                else
                    shell = std::max(shell, d);
            }

    // Control: deep inside, where even the form this replaced was right.
    expect_near("hyper_resistivity.divergence_deep_inside", interior, 0.0, 1.0e-12);
    // The row the rewrite was made for: the outermost shell the divergence can
    // be read at, where the old form left 3.1e-3 of it.
    report_measured("hyper_resistivity.divergence_at_the_edge_of_its_range", shell, "must be", 0.0);
    expect_near("hyper_resistivity.divergence_at_the_edge_of_its_range", shell, 0.0, 1.0e-12);
}

// Audit 2.12 -- in a divergence-free, unmasked interior the rewritten
// corrector damps exactly what the earlier one damped.
//
// The correction is taken as an induction step: the current of Ampere's law is
// built from the field, its Laplacian becomes an auxiliary electric field, and
// the curl of that field is the increment. That this is the same operator as
// the fourth difference it replaced follows from the two curls composing into
// the gradient of the divergence minus the Laplacian, and it holds only for a
// field whose divergence is zero -- which is the field the induction step
// maintains, and which is the field built here.
//
// The equality is measured rather than trusted because everything known about
// what this filter does to the square mode was measured with the earlier form.
// The comparison is made three nodes in from each face, where the auxiliary
// field is its own formula rather than a wall layer copied inward. It does not
// certify old full-run Q4 factors: masking and boundary behaviour changed on
// purpose, so those runs must be repeated before their numerical factors are
// attributed to this implementation.
void test_hyper_resistivity_matches_the_fourth_difference()
{
    const double h   = 1.0;
    const double tau = 1.0e-10;
    reset_test_config(h, tau);
    PIC::Config::Parameters& params = PIC::Config::parameters();

    constexpr int n = 16;
    Grid          grid((index_t)n, (index_t)n, (index_t)n, h);
    fill_divergence_free_B(grid, n, h);

    const double d4          = 0.01;
    params.hyper_resistivity = d4 * 4.0 * PIC::Constants::pi() * std::pow(h, 4.0)
                               / (PIC::Constants::c() * PIC::Constants::c() * tau);

    const Grid           before = grid;
    PIC::SolverWorkspace workspace;
    PIC::apply_hyper_resistivity(grid, params, workspace);

    // The form the corrector had until 2026-09-07, written out here and nowhere
    // else in the engine: two successive seven-point Laplacians of the field as
    // it stood, times minus eta4*c^2*tau/(4*pi*h^4).
    const double coef = params.hyper_resistivity * PIC::Constants::c() * PIC::Constants::c() * tau
                        / (4.0 * PIC::Constants::pi() * std::pow(h, 4.0));

    const auto flat = [](int i, int j, int k) { return ((size_t)i * n + j) * n + k; };
    const auto laplacian = [](const std::vector<DblVector>& f, size_t centre, size_t sx, size_t sy, size_t sz) {
        return f[centre + sx] + f[centre - sx] + f[centre + sy] + f[centre - sy] + f[centre + sz] + f[centre - sz]
               - 6.0 * f[centre];
    };
    const size_t sx = (size_t)n * n, sy = (size_t)n, sz = 1;

    std::vector<DblVector> field((size_t)n * n * n, DblVector(0.0, 0.0, 0.0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                field[flat(i, j, k)] = before((index_t)i, (index_t)j, (index_t)k).B;

    std::vector<DblVector> lap((size_t)n * n * n, DblVector(0.0, 0.0, 0.0));
    for (int i = 1; i < n - 1; ++i)
        for (int j = 1; j < n - 1; ++j)
            for (int k = 1; k < n - 1; ++k)
                lap[flat(i, j, k)] = laplacian(field, flat(i, j, k), sx, sy, sz);

    double worst = 0.0, damping = 0.0;
    for (int i = 3; i <= n - 4; ++i)
        for (int j = 3; j <= n - 4; ++j)
            for (int k = 3; k <= n - 4; ++k) {
                const DblVector  expected = laplacian(lap, flat(i, j, k), sx, sy, sz) * (-coef);
                const DblVector& a        = before((index_t)i, (index_t)j, (index_t)k).B;
                const DblVector& z        = grid((index_t)i, (index_t)j, (index_t)k).B;
                const DblVector  actual   = z - a;

                worst = std::max(worst, std::fabs(actual.x - expected.x));
                worst = std::max(worst, std::fabs(actual.y - expected.y));
                worst = std::max(worst, std::fabs(actual.z - expected.z));
                damping = std::max(damping, std::max(std::fabs(expected.x), //
                                                     std::max(std::fabs(expected.y), std::fabs(expected.z))));
            }

    // Without this the row above would also pass on a corrector that did
    // nothing at all, since zero matches zero.
    expect_true("hyper_resistivity.fourth_difference_is_not_zero", damping > 1.0e-6);
    // Read against the size of the damping itself, and loosely, because the two
    // sides reach the same operator by different orders of the same differences
    // and each order cancels its leading digits somewhere else. A stencil that
    // disagreed would disagree in the first digit, not the eleventh.
    report_measured("hyper_resistivity.matches_the_fourth_difference", worst / damping, "must be", 0.0);
    expect_near("hyper_resistivity.matches_the_fourth_difference", worst / damping, 0.0, 1.0e-10);
}

// Audit 2.12a and 2.12c -- no field operator may change B inside cells whose
// field is declared frozen.
//
// A cell marked solid, or emptied of plasma while the model is set to freeze
// the field there, is a place where Ohm's law is not solved: the electric field
// on all of its faces is set to zero. The plain induction step leaves the
// magnetic field of that cell alone for that reason alone, because every
// difference it takes is a difference of zeros. Three other operators used to
// reach past it, each because it reads something wider than those faces.
//
// The smoothing applied to the electric field before the curl carried a value
// one layer of cells into the body per pass, and the induction difference
// carried it one cell further; the transversely smoothed curl reached one layer
// in the same way; and the hyper-resistive corrector never asked the question at
// all, damping the fourth difference of B over the whole interior of the array
// with frozen cells included. All three now apply the solver's own rule at their
// own stencil: the smoothing puts the zeros back on the dead faces afterwards,
// the transverse branch skips an edge no live face touches, and the corrector
// masks its auxiliary field the way Ohm's law masks the real one.
//
// The block is six cells across, and each component of B is checked only at the
// positions that lie strictly inside its outer surface, since a component
// sitting on the surface belongs to the live cell outside as much as to the
// frozen one inside. The plain difference scheme is the control: it was exactly
// zero before any of this and has to stay so.
void test_frozen_cells_are_left_alone_by_field_operators()
{
    const double  h   = 1.0;
    const double  tau = 1.0e-10;
    constexpr int n   = 16;
    constexpr int lo = 5, hi = 10; // the frozen block, inclusive

    struct Variant
    {
        const char* tag;
        bool        iso;
        double      strength;
        int         passes;
        bool        hyper;
        bool        floored; // mark the block empty-and-frozen rather than solid
    };
    const Variant variants[] = {
        {"plain_curl", false, 0.0, 1, false, false},        //
        {"grid_filter_one_pass", false, 1.0, 1, false, false},  //
        {"grid_filter_two_passes", false, 1.0, 2, false, false}, //
        {"isotropic_curl", true, 0.0, 1, false, false},     //
        {"hyper_resistivity_solid", false, 0.0, 1, true, false}, //
        {"hyper_resistivity_empty", false, 0.0, 1, true, true},  //
    };

    for (const Variant& var : variants) {
        reset_test_config(h, tau);
        PIC::Config::Parameters& params = PIC::Config::parameters();
        params.cold_electrons_enabled   = true;
        params.resistivity              = 0.0;
        params.freeze_empty_cell_field  = true;
        params.isotropic_curl_enabled   = var.iso;
        params.curl_grid_filter_strength = var.strength;
        params.curl_grid_filter_passes   = var.passes;
        if (var.hyper)
            params.hyper_resistivity = 0.01 * 4.0 * PIC::Constants::pi() * std::pow(h, 4.0)
                                       / (PIC::Constants::c() * PIC::Constants::c() * tau);

        std::mt19937                           gen(20260906u);
        std::uniform_real_distribution<double> dist(-1.0, 1.0);
        Grid                                   grid((index_t)n, (index_t)n, (index_t)n, h);
        for (size_t i = 0; i < grid.raw_size(); ++i) {
            Cell& cell = grid.raw_get(i);
            cell.NP    = 1.0e13;
            cell.Te    = 0.0;
            cell.eta   = 0.0;
            cell.UP    = DblVector(0.0, 0.0, 0.0);
            cell.UE    = DblVector(0.0, 0.0, 0.0);
            cell.E     = DblVector(0.0, 0.0, 0.0);
            cell.B     = DblVector(dist(gen), dist(gen), dist(gen));
        }
        for (int i = lo; i <= hi; ++i)
            for (int j = lo; j <= hi; ++j)
                for (int k = lo; k <= hi; ++k) {
                    Cell& cell = grid((index_t)i, (index_t)j, (index_t)k);
                    if (var.floored)
                        cell.set_floored(true);
                    else
                        cell.set_solid(true);
                }

        PIC::SolverWorkspace workspace;
        PIC::calc_electrons_velocity(grid, params, workspace);
        PIC::calc_electric_field(grid, params, workspace, tau);

        Grid before = grid;
        if (var.hyper)
            PIC::apply_hyper_resistivity(grid, params, workspace);
        else
            PIC::calc_magnetic_field_half_time(grid, params, workspace);

        // Each component is checked where its own position lies strictly inside
        // the block: half-integer along its own axis, integer across the other
        // two, so the range starts one cell later across than along.
        double worst = 0.0;
        for (int i = lo; i <= hi; ++i)
            for (int j = lo; j <= hi; ++j)
                for (int k = lo; k <= hi; ++k) {
                    const Cell& a = before((index_t)i, (index_t)j, (index_t)k);
                    const Cell& z = grid((index_t)i, (index_t)j, (index_t)k);
                    if (j > lo && k > lo)
                        worst = std::max(worst, std::fabs(z.B.x - a.B.x));
                    if (i > lo && k > lo)
                        worst = std::max(worst, std::fabs(z.B.y - a.B.y));
                    if (i > lo && j > lo)
                        worst = std::max(worst, std::fabs(z.B.z - a.B.z));
                }

        const std::string name = std::string("frozen_cells.field_unchanged.") + var.tag;
        report_measured(name, worst, "must be", 0.0);
        expect_near(name, worst, 0.0, 1.0e-14);
    }

    // The floor mask is rebuilt from the newly scattered density before the
    // closing Faraday half-step. E still belongs to the earlier mask at that
    // point. A plain curl used to rely only on Ohm having zeroed held faces and
    // therefore consumed this stale, nonzero E after a cell became floored;
    // filtered, isotropic, and PSTD branches already asked the current mask.
    // Exercise that production call directly, with a live control proving the
    // planted E has a nonzero curl.
    reset_test_config(h, tau);
    PIC::Config::Parameters& params = PIC::Config::parameters();
    params.cold_electrons_enabled  = true;
    params.freeze_empty_cell_field = true;
    Grid changed((index_t)n, (index_t)n, (index_t)n, h);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                Cell& cell = changed((index_t)i, (index_t)j, (index_t)k);
                cell.NP = 1.0e13;
                cell.E = DblVector(0.0, 0.0, static_cast<double>(j));
                cell.B = DblVector(0.0, 0.0, 0.0);
            }
    Grid live = changed;
    PIC::SolverWorkspace changed_workspace, live_workspace;
    PIC::calc_magnetic_field_half_time(live, params, live_workspace);
    for (int i = lo; i <= hi; ++i)
        for (int j = lo; j <= hi; ++j)
            for (int k = lo; k <= hi; ++k)
                changed((index_t)i, (index_t)j, (index_t)k).set_floored(true);
    PIC::calc_magnetic_field_half_time(changed, params, changed_workspace);

    const double live_increment = std::fabs(live(7, 7, 7).B.x);
    const double held_increment = std::fabs(changed(7, 7, 7).B.x);
    expect_true("frozen_cells.new_floor_mask.control_curl_is_nonzero", live_increment > 1.0e-12);
    report_measured("frozen_cells.new_floor_mask.blocks_stale_E", held_increment, "must be", 0.0);
    expect_near("frozen_cells.new_floor_mask.blocks_stale_E", held_increment, 0.0, 0.0);
}

// Audit 2.1 -- the boundary copy uses the staggering of an edge-centred field
// for the face-centred ones as well.
//
// The wall condition mirrors the interior outward about one pair of planes
// shared by every quantity. Which nodes fall outside those planes depends on
// where the component sits: a half-integer node never lands on a wall and is a
// ghost in layers {0,1} and {s-2,s-1,s}, mirroring onto nodes 2 and s-3; an
// integer node lands on the wall exactly, so nodes 2 and s-2 are the walls
// themselves and only {0,1} and {s-1,s} are ghosts, mirroring onto 3 and s-3.
//
// The magnetic field sits on cell edges: half-integer along its own axis and
// integer across the other two, and boundary_sync_edge_clamp checks that
// pattern. The electric field and the two velocities sit on cell faces, which
// is the other way round -- integer along their own axis, half-integer across.
// The code applied the edge pattern to both until 2026-09-07.
void test_boundary_sync_face_centred_offsets()
{
    const char* fields[] = {"E", "UE", "UP"};
    for (const char* field : fields) {
        Grid grid(9, 11, 13, 1.0);
        for (index_t i = 0; i < grid.size_x(); ++i)
            for (index_t j = 0; j < grid.size_y(); ++j)
                for (index_t k = 0; k < grid.size_z(); ++k) {
                    const double v = encoded_node(i, j, k);
                    Cell&        c = grid.at(i, j, k);
                    if (std::string(field) == "E")
                        c.E = DblVector(v, v, v);
                    else if (std::string(field) == "UE")
                        c.UE = DblVector(v, v, v);
                    else
                        c.UP = DblVector(v, v, v);
                }

        sync_boundary_vector(grid, field);

        const index_t sx = grid.size_x() - 1, sy = grid.size_y() - 1, sz = grid.size_z() - 1;
        double        worst = 0.0;
        for (index_t i = 0; i < grid.size_x(); ++i)
            for (index_t j = 0; j < grid.size_y(); ++j)
                for (index_t k = 0; k < grid.size_z(); ++k) {
                    const Cell&      c = grid.at(i, j, k);
                    const DblVector& v = (std::string(field) == "E")    ? c.E
                                         : (std::string(field) == "UE") ? c.UE
                                                                        : c.UP;
                    // Integer along its own axis, half-integer across the two
                    // it spans.
                    const double want_x = synced_node_value(i, j, k, sx, sy, sz, false, true, true);
                    const double want_y = synced_node_value(i, j, k, sx, sy, sz, true, false, true);
                    const double want_z = synced_node_value(i, j, k, sx, sy, sz, true, true, false);
                    worst = std::max(worst, std::fabs(v.x - want_x));
                    worst = std::max(worst, std::fabs(v.y - want_y));
                    worst = std::max(worst, std::fabs(v.z - want_z));
                }
        expect_near(std::string("boundary_sync.face_centred_offsets.") + field, worst, 0.0, 0.5);
    }
}

// Zero normal derivative at the wall is the whole content of this boundary
// condition, and it is the one statement that reads the same for every
// staggering: where a node lies half a cell off the wall it is the difference
// of the two nodes straddling the plane, where a node lies on the plane it is
// the centred difference about it. A field that ramps across the wall is what
// makes the check bite -- a uniform field satisfies it whatever the offsets
// are, which is why the wrong table went unnoticed for so long.
void test_boundary_sync_normal_derivative()
{
    struct FieldSpec
    {
        const char*      name;
        bool             edge;
        DblVector Cell::*member;
    };
    const FieldSpec specs[] = {
        {"E", false, &Cell::E},
        {"UE", false, &Cell::UE},
        {"UP", false, &Cell::UP},
        {"B", true, &Cell::B},
    };
    double DblVector::*const comps[3] = {&DblVector::x, &DblVector::y, &DblVector::z};

    for (const FieldSpec& spec : specs) {
        double worst = 0.0;
        for (int axis = 0; axis < 3; ++axis) {
            // Deliberately not a cube: a cube hides one axis used in place of
            // another.
            Grid          grid(9, 11, 13, 1.0);
            const index_t n[3] = {grid.size_x(), grid.size_y(), grid.size_z()};
            const index_t s    = n[axis] - 1;

            // A face-centred component is integer along the axis it is normal
            // to, an edge-centred one along the two it crosses.
            const auto half = [&spec, axis](int comp) { return spec.edge ? (comp == axis) : (comp != axis); };

            const auto node = [&grid, axis](index_t along, index_t t1, index_t t2) -> Cell& {
                index_t idx[3];
                idx[axis]           = along;
                idx[(axis + 1) % 3] = t1;
                idx[(axis + 2) % 3] = t2;
                return grid.at(idx[0], idx[1], idx[2]);
            };

            for (index_t a = 0; a < n[axis]; ++a)
                for (index_t t1 = 0; t1 < n[(axis + 1) % 3]; ++t1)
                    for (index_t t2 = 0; t2 < n[(axis + 2) % 3]; ++t2)
                        for (int comp = 0; comp < 3; ++comp)
                            ((node(a, t1, t2).*spec.member).*comps[comp])
                                = static_cast<double>(a) + (half(comp) ? 0.5 : 0.0);

            sync_boundary_vector(grid, spec.name);

            const index_t t1 = n[(axis + 1) % 3] / 2;
            const index_t t2 = n[(axis + 2) % 3] / 2;
            for (int comp = 0; comp < 3; ++comp) {
                const auto value
                    = [&](index_t a) { return (node(a, t1, t2).*spec.member).*comps[comp]; };
                // Walls at 2h and (s-2)h. Half-integer: the plane falls between
                // nodes 1 and 2, and between s-3 and s-2. Integer: the plane
                // falls on nodes 2 and s-2, so the derivative there is centred.
                const double low  = half(comp) ? value(2) - value(1) : value(3) - value(1);
                const double high = half(comp) ? value(s - 2) - value(s - 3) : value(s - 1) - value(s - 3);
                worst             = std::max(worst, std::max(std::fabs(low), std::fabs(high)));
            }
        }
        expect_near(std::string("boundary_sync.normal_derivative.") + spec.name, worst, 0.0, 1e-12);
    }
}

// A live integer wall is also a valid SOURCE when a different coordinate is
// outside the box. Poison all ghosts and encode every live source separately:
// a tangential shift 2->3 or s-2->s-3 must not pass as a zero-gradient boundary.
// This exercises every axis, both ends and all intersections, through the
// production vector and flat-array entry points, with one and four threads.
void test_boundary_sync_live_wall_sources()
{
    checkpoint_case::DeterministicSession restore_threads;
    struct FieldSpec { const char* name; bool edge; DblVector Cell::*member; };
    const FieldSpec specs[] = {
        {"B", true, &Cell::B}, {"E", false, &Cell::E},
        {"UE", false, &Cell::UE}, {"UP", false, &Cell::UP},
    };
    double DblVector::*const comps[] = {&DblVector::x, &DblVector::y, &DblVector::z};
    for (int threads : {1, 4}) {
        omp_set_num_threads(threads);
        for (const FieldSpec& spec : specs) {
            Grid grid(9, 11, 13, 1.0);
            const index_t sx = grid.size_x() - 1, sy = grid.size_y() - 1, sz = grid.size_z() - 1;
            for (index_t i = 0; i <= sx; ++i)
                for (index_t j = 0; j <= sy; ++j)
                    for (index_t k = 0; k <= sz; ++k)
                        for (int c = 0; c < 3; ++c) {
                            const bool hx = spec.edge ? c == 0 : c != 0;
                            const bool hy = spec.edge ? c == 1 : c != 1;
                            const bool hz = spec.edge ? c == 2 : c != 2;
                            const bool ghost = is_ghost_index(i, sx, hx) || is_ghost_index(j, sy, hy)
                                               || is_ghost_index(k, sz, hz);
                            (grid(i, j, k).*spec.member).*comps[c]
                                = ghost ? std::numeric_limits<double>::quiet_NaN() : encoded_node(i, j, k);
                        }
            // Check the auxiliary electric-field entry point against exactly
            // the same untouched input, rather than a pre-synchronized array.
            std::vector<DblVector> flat;
            if (!spec.edge) {
                flat.resize(grid.raw_size());
                for (size_t q = 0; q < flat.size(); ++q)
                    flat[q] = grid.raw_get(q).*spec.member;
                sync_boundary_face_vector(flat, grid.size_x(), grid.size_y(), grid.size_z());
            }
            sync_boundary_vector(grid, spec.name);
            bool correct = true;
            for (index_t i = 0; i <= sx; ++i)
                for (index_t j = 0; j <= sy; ++j)
                    for (index_t k = 0; k <= sz; ++k)
                        for (int c = 0; c < 3; ++c) {
                            const double expected = synced_node_value(i, j, k, sx, sy, sz,
                                spec.edge ? c == 0 : c != 0, spec.edge ? c == 1 : c != 1,
                                spec.edge ? c == 2 : c != 2);
                            correct = correct && (grid(i, j, k).*spec.member).*comps[c] == expected;
                            if (!spec.edge)
                                correct = correct && flat[((size_t)i * grid.size_y() + j) * grid.size_z() + k].*comps[c] == expected;
                        }
            expect_true(std::string("boundary_sync.live_wall_sources.") + spec.name + ".t"
                        + std::to_string(threads), correct);
        }
    }
}

// Unlike an interior-only div(curl) test, this includes both real boundary
// calls surrounding the real ordinary Faraday sweep. Uniform initial B is
// compatible with the boundary; all cells/faces are live. It tests that this
// particular boundary-compatible curl increment remains solenoidal, not that
// projecting an arbitrary incompatible magnetic field must preserve div B.
void test_boundary_sync_after_Faraday_preserves_divergence()
{
    checkpoint_case::DeterministicSession restore_threads;
    const double h = 1.0;
    reset_test_config(h, 2.0 * h / PIC::Constants::c());
    auto& params = PIC::Config::parameters();
    params.isotropic_curl_enabled = false;
    params.curl_grid_filter_strength = 0.0;
    params.freeze_empty_cell_field = true;
    const auto maximum_divergence = [](const Grid& grid) {
        double result = 0.0;
        // Exactly the native diagnostic's physical domain, including walls,
        // edges and corners: no removal of boundary nodes from the assertion.
        for (index_t i = 2; i + 2 < grid.size_x(); ++i)
            for (index_t j = 2; j + 2 < grid.size_y(); ++j)
                for (index_t k = 2; k + 2 < grid.size_z(); ++k)
                    result = std::max(result, std::fabs(PIC::native_magnetic_divergence(grid, i, j, k)));
        return result;
    };
    std::vector<DblVector> serial_result;
    for (int threads : {1, 4}) {
        omp_set_num_threads(threads);
        Grid grid(9, 11, 13, h);
        for (index_t i = 0; i < grid.size_x(); ++i)
            for (index_t j = 0; j < grid.size_y(); ++j)
                for (index_t k = 0; k < grid.size_z(); ++k) {
                    Cell& cell = grid(i, j, k);
                    cell.NP = 1.0;
                    cell.B = DblVector(2.0, 3.0, 5.0);
                    // Exact integer polynomials produce nonzero curl in all
                    // components and nonuniform data on every wall.
                    cell.E = DblVector(double(i*j + 2*k*k), double(j*k + 3*i*i), double(k*i + 5*j*j));
                }
        sync_boundary_vector(grid, "B");
        sync_boundary_vector(grid, "E");
        PIC::SolverWorkspace workspace;
        PIC::calc_magnetic_field_half_time(grid, params, workspace);
        expect_near("boundary_sync.Faraday.before_sync.t" + std::to_string(threads),
                    maximum_divergence(grid), 0.0, 1.0e-12);
        sync_boundary_vector(grid, "B");
        const double after = maximum_divergence(grid);
        report_measured("boundary_sync.Faraday.after_sync.t" + std::to_string(threads), after, "must be", 0.0);
        expect_near("boundary_sync.Faraday.after_sync.t" + std::to_string(threads), after, 0.0, 1.0e-12);
        if (threads == 1) {
            serial_result.resize(grid.raw_size());
            for (size_t q = 0; q < grid.raw_size(); ++q)
                serial_result[q] = grid.raw_get(q).B;
        } else {
            bool equal = true;
            for (size_t q = 0; q < grid.raw_size(); ++q)
                equal = equal && serial_result[q] == grid.raw_get(q).B;
            expect_true("boundary_sync.Faraday.serial_equals_threaded", equal);
        }
    }
}

// Audit 1.3 -- the ion friction of the closure no longer cancels the force the
// same closure puts into Ohm's law once the resistivity ceiling is reached.
//
// The closure adds two terms that are meant to be one physical effect seen from
// two sides: a resistivity in Ohm's law, which accelerates the ions through the
// electric field, and a friction in the particle push, which decelerates them
// towards the electron velocity. They cancel exactly when the resistivity is
// the value the closure prescribes, because the current is the electron
// velocity times the charge density and the two coefficients are then the same
// number. The resistivity is clamped from above by a stability ceiling and the
// friction is not, so wherever the ceiling binds the ions receive a net force
// that no physical process accounts for.
//
// The measurement puts one ion in a field that is force-free on this grid: a
// uniform transverse field rotating along x, for which the term in Ue x B of
// Ohm's law vanishes identically component by component, leaving the electric
// field exactly equal to the resistive one. In the dense case the prescribed
// resistivity is far below the ceiling and the two velocity increments cancel
// to five decimal places. In the rarefied case the ceiling binds, and they do
// not.
//
// The second part of the check is the friction beside a cell with no electrons
// in it. The electron velocity on the faces of such a cell is set to zero, and
// zero is not a velocity the ion should be dragged towards: it is the frame the
// grid happens to be written in. An ion inside such a cell feels no electric
// force, because Ohm's law is not solved there, and yet the friction pulls it.
//
// The dense case and the control far from the empty cell are expected to pass;
// the rarefied case and the ion inside the empty cell are expected to fail.
void test_kappa_closure_momentum_balance()
{
    const double h     = 1.0;
    const double tau   = 1.0e-11;
    const double kappa = 1.0;
    const double B_ref = 100.0; // G
    const double b     = 1.0;   // G, amplitude of the force-free field
    const double kw    = 2.0 * PIC::Constants::pi() / (16.0 * h);

    auto length = [](const DblVector& a, const DblVector& z) {
        const double dx = z.x - a.x, dy = z.y - a.y, dz = z.z - a.z;
        return std::sqrt(dx * dx + dy * dy + dz * dz);
    };

    struct Case
    {
        const char* tag;
        double      ne;
    };
    // The ceiling is 0.1*4*pi*h*h/(c*c*tau); the prescribed resistivity is
    // kappa*B_ref/(c*e*ne). The first density leaves it two thousand times
    // below the ceiling, the second puts it fifty times above.
    const Case cases[] = {{"dense", 1.0e14}, {"rarefied", 1.0e9}};

    for (const Case& cs : cases) {
        reset_test_config(h, tau);
        PIC::Config::Parameters& params = PIC::Config::parameters();
        params.cold_electrons_enabled   = true;
        params.resistivity              = 0.0;
        params.kappa_friction           = kappa;
        params.kappa_B_ref              = B_ref;
        params.kappa_vacuum_gate        = false;
        const int group_id              = reset_single_ion_group();

        constexpr index_t n = 10;
        Grid              grid(n, n, n, h);
        for (index_t i = 0; i < n; ++i) {
            const double phase = kw * (double)i * h;
            for (index_t j = 0; j < n; ++j)
                for (index_t k = 0; k < n; ++k) {
                    Cell& cell = grid(i, j, k);
                    cell.NP    = cs.ne;
                    cell.Te    = 0.0;
                    cell.UP    = DblVector(0.0, 0.0, 0.0);
                    cell.UE    = DblVector(0.0, 0.0, 0.0);
                    cell.E     = DblVector(0.0, 0.0, 0.0);
                    cell.B     = DblVector(0.0, b * std::cos(phase), b * std::sin(phase));
                }
        }

        PIC::SolverWorkspace workspace;
        PIC::calc_electrons_velocity(grid, params, workspace);
        PIC::update_Spitzer_coefficients(grid, params, workspace);
        PIC::calc_electric_field(grid, params, workspace, tau);

        Particle        ion(group_id, DblVector(4.5, 4.5, 4.5), DblVector(0.0, 0.0, 0.0), 1.0);
        const DblVector v0 = ion.v;
        PIC::push_particle_Boris(grid, ion);
        const DblVector v1 = ion.v;
        PIC::apply_kappa_ion_friction(grid, ion);
        const DblVector v2 = ion.v;

        const double from_field    = length(v0, v1);
        const double from_friction = length(v1, v2);
        const double net           = length(v0, v2);
        const double scale         = std::max(from_field, from_friction);

        const std::string name = std::string("kappa_closure.momentum_balance.") + cs.tag;

        // The guard comes before the division, not after it: with both channels
        // inert the ratio would be 0/0, and expect_near() compares with >, which
        // a NaN fails -- so a measurement that never happened would be reported
        // as a balance that holds.
        if (!(scale > 0.0)) {
            expect_true(std::string("kappa_closure.both_channels_act.") + cs.tag, false);
            continue;
        }
        report_measured(name, net / scale, "must be at most", 0.01);
        expect_near(name, net / scale, 0.0, 0.01);
    }

    // Friction against a cell that has no electrons in it.
    {
        reset_test_config(h, tau);
        PIC::Config::Parameters& params = PIC::Config::parameters();
        params.cold_electrons_enabled   = true;
        params.resistivity              = 0.0;
        params.kappa_friction           = kappa;
        params.kappa_B_ref              = B_ref;
        params.kappa_vacuum_gate        = false;
        params.freeze_empty_cell_field  = true;
        const int group_id              = reset_single_ion_group();

        constexpr index_t n = 10;
        const double      U = 1.0e7; // cm/s, the plasma streams along x
        Grid              grid(n, n, n, h);
        for (size_t i = 0; i < grid.raw_size(); ++i) {
            Cell& cell = grid.raw_get(i);
            cell.NP    = 1.0e13;
            cell.Te    = 0.0;
            cell.UP    = DblVector(U, 0.0, 0.0);
            cell.UE    = DblVector(0.0, 0.0, 0.0);
            cell.E     = DblVector(0.0, 0.0, 0.0);
            cell.B     = DblVector(0.0, 0.0, 0.0);
        }
        grid(5, 4, 4).set_floored(true);

        PIC::SolverWorkspace workspace;
        PIC::calc_electrons_velocity(grid, params, workspace);
        PIC::update_Spitzer_coefficients(grid, params, workspace);
        PIC::calc_electric_field(grid, params, workspace, tau);

        // With no magnetic field and no current there is no electric force at
        // all, so whatever the two channels do together is what the friction
        // did on its own.
        struct Probe
        {
            const char* tag;
            DblVector   at;
        };
        const Probe probes[] = {{"far_from_the_empty_cell", DblVector(2.5, 2.5, 2.5)},
                                {"inside_the_empty_cell", DblVector(5.5, 4.5, 4.5)}};
        for (const Probe& probe : probes) {
            Particle        ion(group_id, probe.at, DblVector(U, 0.0, 0.0), 1.0);
            const DblVector v0 = ion.v;
            PIC::push_particle_Boris(grid, ion);
            PIC::apply_kappa_ion_friction(grid, ion);
            const double net = length(v0, ion.v) / U;

            const std::string name = std::string("kappa_closure.drag_towards_the_grid_frame.") + probe.tag;
            report_measured(name, net, "must be", 0.0);
            expect_near(name, net, 0.0, 1.0e-12);
        }
    }
}

// Audit 1.4 -- the energy the resistive term takes out of the magnetic field
// must be the energy the electrons receive as heat.
//
// The two used to be computed twice over, from different ingredients, and so
// came out different. Ohm's law and the induction step take the current from a
// smoothed magnetic field when the smoothing option is on, while the electron
// energy equation took it from the plain cell-averaged difference scheme; and
// Ohm's law adds up the squares of the face currents themselves, each weighted
// by the resistivity averaged onto that face, while the energy equation formed
// a cell-centred current by averaging two neighbouring faces, squared the
// average, and weighted it by the resistivity of the cell. The first
// discrepancy handed the electrons 7.4 % too much, the second 1.3 % too little,
// and on a production run the two partly cancelled, so neither could be read
// off the total energy drift. The repair makes the question moot: Ohm's law now
// keeps each face's dissipated power, hands each of the two cells sharing a
// face its half, and the energy equation spends that instead of forming a
// current of its own. Same numbers, rearranged -- so the identity holds for any
// curl and any resistivity profile, and these three variants are what says so.
//
// The measurement uses uniform density and temperature so that neither the
// pressure term nor conduction contributes, and sets the ion flux so that the
// electron velocity is identically zero, which removes the advection of
// electron energy and the work of compression as well. Three numbers are then
// compared: the running total the solver keeps, the energy the electrons
// actually gain over one step, and the energy the magnetic field loses over one
// induction step.
//
// The three variants are the three ways the old pair of computations could come
// apart. The first carries a field varying along one direction only, with the
// smoothing off: there the two currents and the two quadratures all coincided
// even before the repair, so it is the control. The second turns the smoothing
// on, which used to separate the curl sources. The third switches the smoothing
// back off and gives the field a second direction of variation, so that the
// current is no longer constant along the axis the old term averaged over,
// which used to separate the quadratures. All three must now read one.
void test_resistive_energy_ledger_and_joule_heating()
{
    const double h   = 1.0;
    const double tau = 1.0e-9;

    constexpr index_t n   = 28;
    const index_t     y0  = 6;
    const index_t     len = 16;
    const double      amp = 1.0;   // G
    const double      ne  = 1.0e13;
    const double      Te0 = 1.0e-2;

    struct Variant
    {
        const char* tag;
        double      strength;
        bool        two_directions;
    };
    const Variant variants[] = {
        {"no_smoothing", 0.0, false}, {"grid_filter", 1.0, false}, {"two_directions", 0.0, true}};

    // A bump that reaches zero smoothly at both ends and is contained well
    // inside the box, so that no part of the structure sits in the outermost
    // layer the field solver leaves to the boundary condition.
    const auto bump = [y0, len](index_t q) {
        if (q < y0 || q > y0 + len)
            return 0.0;
        const double s = std::sin(PIC::Constants::pi() * (double)(q - y0) / (double)len);
        return s * s;
    };

    for (const Variant& var : variants) {
        reset_test_config(h, tau);
        PIC::Config::Parameters& params      = PIC::Config::parameters();
        params.cold_electrons_enabled        = false;
        params.electron_thermal_diffusivity  = 0.0;
        params.curl_grid_filter_strength     = var.strength;
        params.curl_grid_filter_passes       = 1;
        // A diffusion number of one part in a million: the increment of B is
        // then far enough below B that the quadratic part of the energy change
        // is negligible against the linear one.
        const double eta = 1.0e-6 * 8.0 * PIC::Constants::pi() * h * h
                           / (PIC::Constants::c() * PIC::Constants::c() * tau);

        Grid grid(n, n, n, h);
        for (index_t i = 0; i < n; ++i)
            for (index_t j = 0; j < n; ++j)
                for (index_t k = 0; k < n; ++k) {
                    Cell& cell = grid(i, j, k);
                    cell.NP    = ne;
                    cell.Te    = Te0;
                    cell.eta   = eta;
                    cell.UP    = DblVector(0.0, 0.0, 0.0);
                    cell.UE    = DblVector(0.0, 0.0, 0.0);
                    cell.E     = DblVector(0.0, 0.0, 0.0);
                    // Bz(y) alone leaves the current on the x faces only, and
                    // constant along x, which is what makes the two quadratures
                    // agree. Multiplying by the same bump in x makes it vary
                    // along the very axis the Joule term averages over, and
                    // brings a second current component with it.
                    double bz = amp * bump(j);
                    if (var.two_directions)
                        bz *= bump(i);
                    cell.B = DblVector(0.0, 0.0, bz);
                }

        PIC::SolverWorkspace workspace;
        // Set the ion flux to the current, so that the electron velocity the
        // solver computes next is zero on every face.
        PIC::calc_electrons_velocity(grid, params, workspace);
        for (size_t i = 0; i < grid.raw_size(); ++i) {
            Cell& cell = grid.raw_get(i);
            cell.UP    = DblVector(-cell.UE.x, -cell.UE.y, -cell.UE.z);
        }
        PIC::calc_electrons_velocity(grid, params, workspace);

        double residual_flow = 0.0;
        for (size_t i = 0; i < grid.raw_size(); ++i)
            residual_flow = std::max(residual_flow, grid.raw_get(i).UE.get_len());
        expect_near(std::string("resistive_energy.electron_flow_removed.") + var.tag, residual_flow, 0.0, 1.0e-6);

        params.resistive_dissipation = 0.0;
        // A whole step's worth, because the heat the solver hands the electrons
        // carries the same weight: both sides of the comparison are energies.
        PIC::calc_electric_field(grid, params, workspace, tau);
        // The main loop synchronises the boundary after Ohm's law and before
        // induction, and this check cannot skip it: Ohm fills only the interior,
        // so the smoothing pass would mix untouched zeros into the outermost
        // planes, drop their weight from 1 to 3/4 on each transverse axis and
        // take 3.8 % off the field energy -- an artefact of the omission, not of
        // the smoothing.
        sync_boundary_vector(grid, "E");
        const double ledger_energy = params.resistive_dissipation;
        expect_true(std::string("resistive_energy.ledger_is_nonzero.") + var.tag, ledger_energy > 0.0);

        // What the electrons actually receive over one step.
        const double thermal = 1.5 * PIC::Constants::k_B() * h * h * h;
        double       before  = 0.0;
        for (size_t i = 0; i < grid.raw_size(); ++i)
            before += thermal * grid.raw_get(i).NP * grid.raw_get(i).Te;
        PIC::apply_electron_thermodynamics(grid, params, workspace);
        double after = 0.0;
        for (size_t i = 0; i < grid.raw_size(); ++i)
            after += thermal * grid.raw_get(i).NP * grid.raw_get(i).Te;
        const double joule_energy = after - before;

        // What the magnetic field loses over one induction half-step, which is
        // in force for half a step.
        Grid field_before = grid;
        PIC::calc_magnetic_field_half_time(grid, params, workspace);
        double field_loss = 0.0;
        for (size_t i = 0; i < grid.raw_size(); ++i) {
            const DblVector& a = field_before.raw_get(i).B;
            const DblVector& z = grid.raw_get(i).B;
            field_loss += ((a.x * a.x - z.x * z.x) + (a.y * a.y - z.y * z.y) + (a.z * a.z - z.z * z.z)) * h * h * h
                          / (8.0 * PIC::Constants::pi());
        }

        // Control: the running total is what the field pays, whichever curl the
        // solver uses, because the ledger and the induction step use the same one.
        // The half is because the induction half-step holds this E for half a
        // step while the ledger was told a whole one.
        expect_near(std::string("resistive_energy.field_loss_matches_the_ledger.") + var.tag,
                    field_loss / (0.5 * ledger_energy), 1.0, 1.0e-4);

        // The closure: what the electrons receive is the same number.
        const std::string name = std::string("resistive_energy.joule_matches_the_ledger.") + var.tag;
        report_measured(name, joule_energy / ledger_energy, "must be", 1.0);
        expect_near(name, joule_energy / ledger_energy, 1.0, 1.0e-6);
    }
}

// Audit 2.6 -- the randomness in particle placement must be tied to the seed
// the case states.
//
// The lattice jitter and the azimuth of every shell are drawn in the script
// layer, from Lua's own generator, which Lua 5.4 seeds from the clock unless it
// is told otherwise. Until 2026-09-07 nothing told it otherwise, so two runs of
// the same case started from different particle positions and a run could not
// be repeated -- while the parameter log printed a seed as though it had been
// used. The seeding call now stands in sim/lib/groups/sim_core.lua, immediately
// before placement, and this check keeps it there.
//
// This is a check of the source text rather than of behaviour: the script layer
// is not reachable from this executable without standing up an interpreter and
// a case. The first assertion is the control -- it fails if the script library
// was not found, so that a missing directory cannot be mistaken for a passing
// check. The second requires the seed to come from the case's own parameter and
// not merely from somewhere, since a call seeded off the clock would restore
// exactly the behaviour this exists to forbid.
void test_particle_scatter_generator_is_seeded()
{
    // The library is located without help from the build system. MSVC leaves
    // __FILE__ exactly as the compiler was handed it, so a generator that passes
    // the source relatively would collapse the two parent steps to nothing and
    // fail the control for a reason that says nothing about the finding.
    // Absolutise it first; if that still misses, walk up from the working
    // directory.
    const auto locate = []() -> std::filesystem::path {
        const std::filesystem::path tail = std::filesystem::path("sim") / "lib";

        std::error_code             ec;
        const std::filesystem::path here = std::filesystem::absolute(std::filesystem::path(__FILE__), ec);
        if (!ec) {
            const std::filesystem::path candidate = here.parent_path().parent_path() / tail;
            if (std::filesystem::is_directory(candidate, ec))
                return candidate;
        }

        for (std::filesystem::path dir = std::filesystem::current_path(ec); !dir.empty(); dir = dir.parent_path()) {
            const std::filesystem::path candidate = dir / tail;
            if (std::filesystem::is_directory(candidate, ec))
                return candidate;
            if (dir == dir.parent_path())
                break;
        }
        return {};
    };

    // The whole library is scanned, not only the group definitions. The call
    // stands in one place today, but the check is about the property and not
    // about that line's address: a library that seeds from somewhere else still
    // satisfies it, and one that stops seeding fails wherever the call used to
    // be.
    const std::filesystem::path groups = locate();
    const bool                  found  = !groups.empty();
    expect_true("particle_scatter_seed.script_library_found", found);
    if (!found)
        return;

    // A seeding call, and the seed it is given, have to be on the same line for
    // this to read them; they are, and keeping them so is cheaper than parsing
    // Lua here. The comment above the call is not mistaken for the call itself,
    // because a comment line carries no parenthesis after the function name.
    bool seeded = false;
    for (const std::filesystem::directory_entry& entry : std::filesystem::recursive_directory_iterator(groups)) {
        if (entry.path().extension() != ".lua")
            continue;
        std::ifstream in(entry.path());
        std::string   line;
        while (std::getline(in, line)) {
            if (line.find("math.randomseed(") != std::string::npos
                && line.find("random_seed") != std::string::npos) {
                seeded = true;
                break;
            }
        }
        if (seeded)
            break;
    }
    expect_true("particle_scatter_seed.generator_is_seeded_from_the_case", seeded);
}

// Audit 3 -- the temperature the resistivity model pins around an empty cell is
// discarded before the step ends, while the resistivity computed from it stays.
//
// The resistivity model is called twice in one step. Both times it holds the
// temperature of an empty cell and of its neighbours at the reference value,
// and computes the resistivity there from that value. The second call happens
// after the electron energy buffer has been refreshed from the temperature the
// conduction step left, and the last act of the step rewrites every temperature
// from that buffer. The second pinning therefore survives in the resistivity
// but not in the temperature, and the two stop describing the same electron
// population.
//
// The check runs the sequence of one step in the order the main loop runs it,
// and asks whether the temperature the model wrote is still there at the end.
// The first assertion is the control: the pinning does happen. The second is
// the finding, and is expected to fail.
//
// Removing the second call is as good a repair as making it stick; what the
// check shows is that the two cannot both be right.
void test_reference_temperature_pin_survives_the_step()
{
    const double h   = 1.0;
    const double tau = 1.0e-9;
    reset_test_config(h, tau);
    PIC::Config::Parameters& params     = PIC::Config::parameters();
    params.cold_electrons_enabled       = false;
    params.Spitzer_Te_ref               = 1.0e4;
    params.resistivity                  = 1.0e-13;
    params.electron_thermal_diffusivity = 0.5 * h * h / tau;

    constexpr index_t n  = 14;
    constexpr index_t c0 = 7;
    Grid              grid(n, n, n, h);
    for (size_t i = 0; i < grid.raw_size(); ++i) {
        Cell& cell = grid.raw_get(i);
        cell.NP    = 1.0e13;
        cell.Te    = 2.0e4;
        cell.UP    = DblVector(0.0, 0.0, 0.0);
        cell.UE    = DblVector(0.0, 0.0, 0.0);
        cell.E     = DblVector(0.0, 0.0, 0.0);
        cell.B     = DblVector(0.0, 0.0, 0.0);
    }
    grid(c0, c0, c0).set_floored(true);

    PIC::SolverWorkspace workspace;
    PIC::update_Spitzer_coefficients(grid, params, workspace);
    PIC::apply_electron_thermodynamics(grid, params, workspace);
    PIC::HeatSolver::solve(grid, 1);
    PIC::sync_electron_energy_after_conduction(grid, params, workspace);
    PIC::update_Spitzer_coefficients(grid, params, workspace);

    const double pinned = grid(c0 + 1, c0, c0).Te;
    expect_near("reference_temperature.pin_is_written", pinned, params.Spitzer_Te_ref, 1.0e-6, 1.0e-12);

    // Scatter changes density after the energy buffer was synchronised. Without
    // the neighbour-aware production finalizer below, reconstruction from that
    // old energy would halve Te and the test would expose the lost pin. Keeping
    // NP unchanged made the defective and repaired implementations identical.
    grid(c0 + 1, c0, c0).NP *= 2.0;
    PIC::finalize_electron_temperature_after_density_update(grid, params, workspace);
    const double at_the_end = grid(c0 + 1, c0, c0).Te;

    report_measured("reference_temperature.pin_survives_the_step", at_the_end, "was pinned at", pinned);
    expect_near("reference_temperature.pin_survives_the_step", at_the_end, pinned, 1.0e-6, 1.0e-9);
}

// Audit 3 -- the guard that keeps the resistivity formula away from a vanishing
// temperature hands very cold cells the base value instead of the ceiling.
//
// The resistivity of this model rises as the temperature falls, so a cell far
// below the reference temperature must end at the ceiling the model states. The
// formula is guarded against a temperature near zero, and the guard returns the
// base value rather than the ceiling, so the resistivity is not a monotone
// function of temperature: it climbs to the ceiling as the cell cools, and then
// drops by the ceiling's factor the moment the cell crosses the guard.
//
// The two cells here straddle the guard by one part in ten. Both are far enough
// below the reference temperature for the formula to demand more than the
// ceiling. The warmer one is the control and reaches the ceiling; the colder one
// is the finding.
//
// The guard is read from the model's own temperature floor rather than written
// out here, because that is the whole of the second half of this finding: the
// guard used to stand a hundred times above the floor, so a cell between the two
// was empty to the reconstruction and warm to the resistivity. Straddling a
// literal would leave the test passing whichever of the two numbers the code
// happened to keep.
void test_resistivity_guard_for_very_cold_cells()
{
    const double h   = 1.0;
    const double tau = 1.0e-9;
    reset_test_config(h, tau);
    PIC::Config::Parameters& params = PIC::Config::parameters();
    params.cold_electrons_enabled   = false;
    params.Spitzer_Te_ref           = 1.0e4;
    params.resistivity              = 1.0e-13;
    params.Spitzer_Te_smooth_passes = 0;

    constexpr index_t n = 8;
    Grid              grid(n, n, n, h);
    for (size_t i = 0; i < grid.raw_size(); ++i) {
        Cell& cell = grid.raw_get(i);
        cell.NP    = 1.0e13;
        cell.Te    = 1.0e4;
        cell.B     = DblVector(0.0, 0.0, 0.0);
    }
    grid(3, 3, 3).Te = 1.1 * PIC::min_electron_temperature; // just above the guard
    grid(4, 3, 3).Te = 0.9 * PIC::min_electron_temperature; // just below it

    PIC::SolverWorkspace workspace;
    PIC::update_Spitzer_coefficients(grid, params, workspace);

    // The stability ceiling here is 1.4e-12, well above the ceiling the model
    // states, so the model's own ceiling is the one in force.
    const double ceiling = params.Spitzer_eta_ceil_mult * params.resistivity;
    expect_near("resistivity_guard.above_the_guard", grid(3, 3, 3).eta, ceiling, 1.0e-6 * ceiling);
    report_measured("resistivity_guard.below_the_guard", grid(4, 3, 3).eta, "the ceiling is", ceiling);
    expect_near("resistivity_guard.below_the_guard", grid(4, 3, 3).eta, ceiling, 1.0e-6 * ceiling);
}

// Audit 2.7 -- the failure contract every named callback shares.
//
// A callback that is missing or that raises stops the run, rather than letting
// it continue with an undefined boundary state
// (docs/model/OpenPIC_Model_and_Algorithm.md, section 10). The rule lives in one
// place, require_lua_function() in src/lua/call_lua_function.cpp, and this is
// where the rule itself is measured: a hook that works runs and is not
// disturbed, a hook the script never defined stops the run, and a hook that
// raises stops it too. The call sites are measured separately below.
void test_lua_callback_failure_contract()
{
    sol::state& lua = get_lua_state();

    // The contract prints the underlying reason before it stops the run, and
    // this check and the next one provoke it five times between them. Printed,
    // those five look exactly like a crashed run -- a Lua stack trace apiece --
    // and a passing harness must not put that in front of a reader. The channel
    // is silenced for as long as they are provoked, and each check says in one
    // line what it required instead. Failures are unaffected: expect_true writes
    // to the error stream, which the mute does not touch.
    const ScopedConsoleMute quiet;
    std::cout << "  [audit] callback_contract: a missing hook and a raising one,"
                 " both required to stop the run\n";

    // The raising hook records that its body ran before it raises. Without that
    // record the check passed for any reason the call failed at all -- and it did
    // pass for the wrong one, on a state with no standard library, where the hook
    // never reached its own error() and died calling a nil global instead.
    lua.script(R"(
        audit_hook_ran = false
        audit_raising_hook_reached_its_body = false
        function audit_hook_that_works() audit_hook_ran = true end
        function audit_hook_that_raises()
            audit_raising_hook_reached_its_body = true
            error("deliberate failure")
        end
    )");

    bool working_stopped = false;
    try {
        require_lua_function("audit_hook_that_works");
    } catch (const std::exception&) {
        working_stopped = true;
    }
    expect_true("callback_contract.a_working_hook_is_left_alone", !working_stopped);
    expect_true("callback_contract.a_working_hook_actually_runs",
                lua["audit_hook_ran"].get<bool>());

    bool missing_stopped = false;
    try {
        require_lua_function("audit_hook_that_was_never_written");
    } catch (const std::exception&) {
        missing_stopped = true;
    }
    expect_true("callback_contract.a_missing_hook_stops_the_run", missing_stopped);

    bool raising_stopped = false;
    try {
        require_lua_function("audit_hook_that_raises");
    } catch (const std::exception&) {
        raising_stopped = true;
    }
    expect_true("callback_contract.a_raising_hook_stops_the_run", raising_stopped);
    expect_true("callback_contract.the_raising_hook_stopped_it_by_raising",
                lua["audit_raising_hook_reached_its_body"].get<bool>());
}

// Audit 2.7 -- the three iteration hooks honour that contract at their own call
// sites.
//
// The boundary hooks have stopped the run since they were written. The three
// iteration hooks called the same function and threw its answer away, so a step
// whose hook never ran carried on into the next one. The first of them is where
// a moving background injects its inflow plane, so what the discarded answer hid
// was a hole in the upstream density, and the run went on to write a file that
// looks like a result.
//
// Each hook is made to raise in turn, in an otherwise sound one-step run; the
// control is the same run with the plain stubs, which must finish. Without the
// control the three checks would pass for any run that fails for any reason.
void test_iteration_hooks_stop_the_run()
{
    ScopedTemporaryDirectory workdir("iteration_hooks");

    // Three of the four runs below are required to stop on a raising hook, and
    // the engine reports each one with a stack trace. See the mute in
    // test_lua_callback_failure_contract for why the harness silences them.
    const ScopedConsoleMute quiet;
    std::cout << "  [audit] iteration_hooks: three hooks in turn, each required"
                 " to stop the run, against a control run required to finish\n";

    // The smoke-test configuration, cut to a single step: a realistic density,
    // eight particles drifting inertially, and no dump but the initial one.
    const auto run_one_step = [](const char* raising_hook) {
        reset_test_config(1.0, 1.0e-6);
        const int group_id = reset_single_ion_group();
        register_stub_lua_callbacks();
        if (raising_hook != nullptr)
            get_lua_state().script(std::string("function ") + raising_hook
                                   + "() error(\"deliberate failure\") end");

        constexpr index_t n = 8;

        auto& params                     = PIC::Config::parameters();
        params.time_steps                = 1;
        params.save_time_steps           = 1000000;
        params.grid_size_x               = n;
        params.grid_size_y               = n;
        params.grid_size_z               = n;
        params.dens_cutoff               = 1.0e12;
        params.save_particle_diagnostics = false;
        params.total_particles_num       = 8;

        Grid      grid(n, n, n, 1.0);
        Particles particles;
        for (int dx = 0; dx < 2; ++dx)
            for (int dy = 0; dy < 2; ++dy)
                for (int dz = 0; dz < 2; ++dz)
                    particles.add(Particle(group_id,
                                           DblVector(3.3 + 0.4 * dx, 3.3 + 0.4 * dy, 3.3 + 0.4 * dz),
                                           DblVector(1.0e3, -2.0e3, 1.5e3), 1.0e13));

        bool stopped = false;
        try {
            PIC::simulate(grid, particles);
        } catch (const std::exception&) {
            stopped = true;
        }
        return stopped;
    };

    expect_true("iteration_hooks.the_control_run_finishes", !run_one_step(nullptr));

    const char* const hooks[] = {"on_iteration_begin", "on_particles_moved_full_time",
                                 "on_iteration_end"};
    for (const char* hook : hooks)
        expect_true(std::string("iteration_hooks.") + hook + "_stops_the_run", run_one_step(hook));

    // The stubs are shared with every later check that drives the solver, and
    // three of them are left raising by the loop above.
    register_stub_lua_callbacks();
}

// Audit 3 -- a marker names a slot of this rank's container, never a lattice
// site.
//
// A case script counts lattice sites, and that count is the number it hands
// set() and the number it hands MarkerParticles:add. Under MPI one rank in every
// partition_size holds the particle placed at a given site, and it holds it at a
// slot of its own -- site divided by partition_size. The marker lists are the one
// thing that writes an index down to use on a later step, so a marker recorded as
// the site named whatever particle happened to sit at that slot, and for the last
// sites of the box it named a slot past the end of the container.
// Particles::slot_of_global_index() is the single place that translation lives,
// and both writers -- the native placement here and the Lua binding of add() --
// go through it and record nothing for a site this rank does not hold.
//
// The serial pass is the control: with one rank the two numberings coincide, so
// it fixes what the lattice and the marker rule produce independently of any
// partition. The partitioned pass then walks the same lattice as rank 1 of 3 and
// requires that exactly the marked sites that rank holds are recorded, at its own
// slots, and that the slot recorded really holds the particle placed at the site.
void test_marker_indices_follow_the_rank_partition()
{
    // origin 2, length 4, no boundary layer, one unit between sites. The lattice
    // is measured out from the wall and re-registered into the middle half of a
    // spacing, so on every axis the sites stand at 0.5, 1.5, 2.5 and 3.5 and the
    // origin is the third of them. That is 64 sites, walked x-outermost and
    // z-innermost, numbered 0..63 in that order.
    const auto place_the_lattice = [](Particles& particles) {
        ParticleGroups groups;
        groups.clear();
        MarkerParticles markers;
        markers.clear();
        ExclusionRegions nothing_excluded;
        return place_uniform_lattice_native(particles, groups, markers, "lattice",
                                            1.0, 1.0,      // charge, mass in proton units
                                            2.0, 2.0, 2.0, // origin
                                            4.0, 4.0, 4.0, // length
                                            0.0, 0.0, 0.0, // boundary width
                                            1.0, 1.0e12,   // spacing, ions per macroparticle
                                            0.0, 0.0, 0.0, // velocity
                                            nothing_excluded, 0);
    };

    const auto expect_marker_list = [](const std::string& check, const char* marker,
                                       const std::vector<index_t>& expected) {
        MarkerParticles           markers;
        const std::deque<index_t> actual = markers[marker];
        expect_true(check + ".count", actual.size() == expected.size());
        if (actual.size() != expected.size())
            return;
        bool same = true;
        for (size_t i = 0; i < expected.size(); ++i)
            same = same && actual[i] == expected[i];
        expect_true(check + ".indices", same);
    };

    // The marked sites are those on the origin plane of z at or beyond the origin
    // along x and y: (jx,jy) in {2,3}x{2,3} with jz = 2, which is
    // 16*jx + 4*jy + 2 = 42, 46, 58 and 62. The second list keeps the two of them
    // that also stand on the origin plane of x.
    Particles serial;
    serial.resize(64);
    const index_t sites = place_the_lattice(serial);
    expect_true("marker_partition.serial_site_count", sites == index_t(64));
    expect_marker_list("marker_partition.serial_z0", "lattice_nominal_z=0", {42, 46, 58, 62});
    expect_marker_list("marker_partition.serial_z0_x0", "lattice_nominal_z=0_x=0", {42, 46});
    expect_true("marker_partition.serial_slot_holds_the_marked_site",
                serial[46].r == DblVector(2.5, 3.5, 2.5));

    // Rank 1 of 3 holds the sites congruent to 1 modulo 3, so of the four marked
    // ones it holds 46 and 58, at slots 15 and 19. The container it holds them in
    // has 21 slots, and site 62 -- which it does not hold -- would have been
    // written down as an index past the end of it.
    Particles rank_one_of_three;
    rank_one_of_three.use_rank_partition(1, 3);
    rank_one_of_three.resize(64);
    expect_true("marker_partition.partitioned_local_size", rank_one_of_three.size() == index_t(21));
    place_the_lattice(rank_one_of_three);
    expect_marker_list("marker_partition.partitioned_z0", "lattice_nominal_z=0", {15, 19});
    expect_marker_list("marker_partition.partitioned_z0_x0", "lattice_nominal_z=0_x=0", {15});
    expect_true("marker_partition.partitioned_slot_holds_the_marked_site",
                rank_one_of_three[15].r == DblVector(2.5, 3.5, 2.5));

    // The rule itself, apart from the lattice that exercises it.
    Particles undivided;
    expect_true("marker_partition.one_rank_leaves_the_index_alone",
                undivided.slot_of_global_index(7) == index_t(7));
    expect_true("marker_partition.rank_owns_its_congruence_class",
                rank_one_of_three.slot_of_global_index(4) == index_t(1)
                    && rank_one_of_three.slot_of_global_index(46) == index_t(15));
    expect_true("marker_partition.rank_disowns_the_rest",
                rank_one_of_three.slot_of_global_index(0) == Particles::not_owned
                    && rank_one_of_three.slot_of_global_index(2) == Particles::not_owned);

    MarkerParticles markers;
    markers.clear();
    ParticleGroups groups;
    groups.clear();
}

// Audit 3 -- erase() refuses the two things it cannot do correctly.
//
// The call is exported to Lua, so its argument is whatever a case script passed
// in. An index past the end used to walk off the container, which is undefined
// behaviour rather than a diagnosable error. And erase() is the one operation in
// the container that renumbers survivors, while the MPI ownership rule -- a rank
// holds the placement indices congruent to its own number -- is stated over the
// numbering the ranks agreed on at placement. Closing the gap leaves every rank
// owning a different set than it did a moment before, with no exchange to move
// the particles to match, so under more than one rank the call is refused and
// remove_later() is what frees a slot without moving anything.
//
// A single-rank run has no rule to break and the call goes on working. That is
// the control here, and it also pins the renumbering of the marker lists that
// goes with a closed gap.
void test_erase_refuses_what_it_cannot_do()
{
    MarkerParticles markers;
    markers.clear();

    Particles serial;
    serial.resize(4);
    for (index_t p = 0; p < 4; ++p)
        serial.set(p, 0, 0.5 + double(p), 0.5, 0.5, 0.0, 0.0, 0.0, 1.0e12);

    bool past_the_end_threw = false;
    try {
        serial.erase(4);
    } catch (const std::out_of_range&) {
        past_the_end_threw = true;
    }
    expect_true("erase.past_the_end_throws", past_the_end_threw);
    expect_true("erase.past_the_end_left_the_container_alone", serial.size() == index_t(4));

    markers.insert_idx("watched", 1);
    markers.insert_idx("watched", 3);
    serial.erase(1);
    expect_true("erase.serial_closes_the_gap", serial.size() == index_t(3));
    expect_true("erase.serial_moved_the_survivor_down", serial[1].r.x == 2.5);
    const std::deque<index_t> watched = markers["watched"];
    expect_true("erase.serial_dropped_the_erased_marker", watched.size() == size_t(1));
    expect_true("erase.serial_renumbered_the_marker", watched.size() == size_t(1) && watched[0] == index_t(2));
    markers.clear();

    // Six sites over three ranks: rank 1 holds sites 1 and 4, at slots 0 and 1.
    Particles rank_one_of_three;
    rank_one_of_three.use_rank_partition(1, 3);
    rank_one_of_three.resize(6);
    expect_true("erase.partitioned_local_size", rank_one_of_three.size() == index_t(2));

    bool refused_under_mpi = false;
    try {
        rank_one_of_three.erase(0);
    } catch (const std::runtime_error&) {
        refused_under_mpi = true;
    }
    expect_true("erase.refused_under_mpi", refused_under_mpi);
    expect_true("erase.refusal_left_the_container_alone", rank_one_of_three.size() == index_t(2));
}

// Audit 2.9 -- the group grids are smoothed on the steps the main grid is.
//
// Smoothing runs on the accumulated moments every tenth step, never on the
// initial state. The main grid has always had it; the group grids are a
// decomposition of that grid and used to be written unsmoothed, so on a
// smoothing step the parts no longer added up to the whole they decompose. The
// kernel is linear and every particle belongs to exactly one group, so with
// both paths smoothed the group densities sum to the main density term for
// term, and the sum is what the check below measures.
//
// The run is built to stand still: a uniform magnetic field has no curl, so the
// electron velocity equals the ion velocity, which is zero; with cold electrons
// and no resistivity Ohm's law then returns a zero electric field, the field
// stays as it was laid down and no particle moves. The density is therefore the
// same at step 10 as at step 0, and it is deliberately far from uniform: a
// uniform density would have made the whole check vacuous, because a constant
// passes the kernel unchanged and an unsmoothed decomposition of it would have
// summed correctly anyway.
//
// The same run with smoothing switched off is the control. It pins two things:
// that the sum holds there as well, so the check is not merely reporting that
// both paths do the same nothing, and that smoothing moves the density by far
// more than the tolerance the sum is held to -- which is what a group path that
// skipped it would have to survive.
void test_group_grids_pass_the_same_source_filter()
{
    // The schedule itself, apart from the two paths that consult it.
    reset_test_config(1.0, 1.0);
    PIC::Config::parameters().use_filtering = true;
    const index_t filtering_steps[]  = {10, 20, 100};
    const index_t quiet_steps[]      = {0, 1, 5, 9, 11, 15};
    for (const index_t step : filtering_steps) {
        PIC::Config::set_current_time_step(step);
        expect_true("filter_step.every_tenth_step_" + std::to_string(step), PIC::Config::is_on_filter_step());
    }
    for (const index_t step : quiet_steps) {
        PIC::Config::set_current_time_step(step);
        expect_true("filter_step.no_other_step_" + std::to_string(step), !PIC::Config::is_on_filter_step());
    }
    PIC::Config::parameters().use_filtering = false;
    for (const index_t step : filtering_steps) {
        PIC::Config::set_current_time_step(step);
        expect_true("filter_step.switched_off_" + std::to_string(step), !PIC::Config::is_on_filter_step());
    }

    const double  h    = 1.0;
    const double  tau  = 1.0e-6;
    const index_t n    = 16;   // cells 0..14; the outermost of them are guards
    const index_t save = 10;   // a save step and a smoothing step at once

    struct SavedRun
    {
        std::vector<SavedGroupMoments> total;
        std::vector<SavedGroupMoments> alpha;
        std::vector<SavedGroupMoments> beta;
    };

    const auto run_once = [&](const char* tag, bool filtering) {
        ScopedTemporaryDirectory output(tag);
        reset_test_config(h, tau);
        register_stub_lua_callbacks();

        ParticleGroups groups;
        groups.clear();
        groups.create_group("alpha", 1.0, 1.0, PIC::save_grid_values);
        groups.create_group("beta", 1.0, 1.0, PIC::save_grid_values);
        const int alpha_id = ParticleGroups::get_id_by_name("alpha");
        const int beta_id  = ParticleGroups::get_id_by_name("beta");

        // Two particles per cell along each axis, as a case deck lays them
        // down. The quarter-cell offsets are what puts weight into the two
        // outermost cell layers as well, so no cell comes out empty and the
        // density floor -- which the main grid has and the group grids
        // deliberately do not -- never fires and never has to be excluded from
        // the comparison.
        const double offsets[] = {0.25, 0.75};

        // A square wave four cells long on each axis, which is the structure
        // this run is built around. It has to survive two averagings to be
        // measurable at all -- the deposition spreads a particle over two cells
        // and the dump reads the moments at the nodes between cell centres --
        // and both of those annihilate the shortest wave the grid can hold,
        // which is why the density does not simply alternate from cell to cell.
        // Four cells passes both and is still cut in half per axis by the
        // kernel, so the two runs below come out well apart; how far apart is
        // measured and printed rather than asserted from this reasoning.
        const auto square_wave = [](index_t a) { return ((a % 4) < 2) ? 1.0 : -1.0; };

        Particles particles;
        for (index_t i = 1; i + 2 < n; ++i)
            for (index_t j = 1; j + 2 < n; ++j)
                for (index_t k = 1; k + 2 < n; ++k) {
                    const double ni =
                        1.0e12 * (1.0 + 0.3 * (square_wave(i) + square_wave(j) + square_wave(k)));
                    // A membership rule with a period of its own, so that
                    // neither group is the smooth half of the pair: each
                    // carries structure the kernel acts on.
                    const int group = (((i + 2 * j + k) % 3) == 0) ? alpha_id : beta_id;
                    for (const double dx : offsets)
                        for (const double dy : offsets)
                            for (const double dz : offsets)
                                particles.add(Particle(group,
                                                       DblVector(h * (double(i) + dx),
                                                                 h * (double(j) + dy),
                                                                 h * (double(k) + dz)),
                                                       DblVector(0.0, 0.0, 0.0),
                                                       ni));
                }

        auto& params                     = PIC::Config::parameters();
        params.time_steps                = save;
        params.save_time_steps           = save;
        params.grid_size_x               = n;
        params.grid_size_y               = n;
        params.grid_size_z               = n;
        params.dens_cutoff               = 1.0; // far under the lowest density: the floor never fires
        params.save_particle_diagnostics = false;
        params.save_whole_grid           = true;
        params.use_filtering             = filtering;
        params.total_particles_num       = particles.size();

        // A uniform field, and uniform is the load-bearing word: its curl is
        // zero, so the electron velocity never parts from the ion velocity and
        // nothing drives the field off the value set here.
        Grid grid(n, n, n, h);
        for (index_t i = 0; i < grid.size_x(); ++i)
            for (index_t j = 0; j < grid.size_y(); ++j)
                for (index_t k = 0; k < grid.size_z(); ++k) {
                    grid(i, j, k).E = DblVector(0.0, 0.0, 0.0);
                    grid(i, j, k).B = DblVector(0.0, 0.0, 1.0);
                }

        PIC::simulate(grid, particles);

        expect_true(std::string(tag) + ".no_particle_was_rejected", particles.inactive_count() == 0);

        const std::string step = std::to_string(save);
        SavedRun          saved;
        saved.total = read_saved_group_moments("all_xyz_grd_" + step + ".dat");
        saved.alpha = read_saved_group_moments("alpha_xyz_grd_" + step + ".dat");
        saved.beta  = read_saved_group_moments("beta_xyz_grd_" + step + ".dat");
        return saved;
    };

    const SavedRun smoothed = run_once("group_filter_on", true);
    const SavedRun plain    = run_once("group_filter_off", false);

    // A grid dump writes only the interior nodes, so the row count is the cube
    // of the node count less the two outermost layers.
    const size_t expected_rows = size_t(n - 2) * size_t(n - 2) * size_t(n - 2);
    expect_true("group_filter.row_count", smoothed.total.size() == expected_rows);
    expect_true("group_filter.same_row_count",
                smoothed.alpha.size() == smoothed.total.size() && smoothed.beta.size() == smoothed.total.size()
                    && plain.total.size() == smoothed.total.size()
                    && plain.alpha.size() == smoothed.total.size()
                    && plain.beta.size() == smoothed.total.size());
    if (smoothed.alpha.size() != smoothed.total.size() || smoothed.beta.size() != smoothed.total.size()
        || plain.total.size() != smoothed.total.size() || plain.alpha.size() != smoothed.total.size()
        || plain.beta.size() != smoothed.total.size())
        return;

    // The dump holds seven significant digits, so a sum of two of its numbers
    // against a third can differ from it by about one part in a million.
    const double sum_tolerance = 1.0e-5;

    // The three files are written by one loop over one set of nodes, so equal
    // row numbers name the same node -- which is checked rather than assumed,
    // because a sum compared across misaligned rows would fail for a reason
    // that has nothing to do with the kernel.
    const auto worst_sum_mismatch = [&](const SavedRun& run) {
        double worst = 0.0;
        for (size_t row = 0; row < run.total.size(); ++row) {
            const bool aligned = run.alpha[row].x == run.total[row].x && run.alpha[row].y == run.total[row].y
                                 && run.alpha[row].z == run.total[row].z && run.beta[row].x == run.total[row].x
                                 && run.beta[row].y == run.total[row].y && run.beta[row].z == run.total[row].z;
            const double total = run.total[row].np;
            if (!aligned || !(total > 0.0))
                return std::numeric_limits<double>::infinity();
            worst = std::max(worst, std::fabs(run.alpha[row].np + run.beta[row].np - total) / total);
        }
        return worst;
    };

    const double smoothed_mismatch = worst_sum_mismatch(smoothed);
    const double plain_mismatch    = worst_sum_mismatch(plain);
    report_measured("group_filter.worst_sum_mismatch_with_smoothing", smoothed_mismatch,
                    "against the tolerance the dump's precision allows", sum_tolerance);
    report_measured("group_filter.worst_sum_mismatch_without_smoothing", plain_mismatch,
                    "against the tolerance the dump's precision allows", sum_tolerance);
    expect_true("group_filter.groups_sum_to_the_whole_on_a_smoothing_step", smoothed_mismatch <= sum_tolerance);
    expect_true("group_filter.groups_sum_to_the_whole_without_smoothing", plain_mismatch <= sum_tolerance);

    // What the group path would have had to survive had it kept its own,
    // unsmoothed moments: the density the kernel actually moves on this run.
    double worst_change = 0.0;
    for (size_t row = 0; row < smoothed.total.size(); ++row) {
        const double before = plain.total[row].np;
        const double after  = smoothed.total[row].np;
        if (before > 0.0)
            worst_change = std::max(worst_change, std::fabs(after - before) / before);
    }
    report_measured("group_filter.density_moved_by_the_kernel", worst_change,
                    "against the tolerance the sum is held to", sum_tolerance);
    expect_true("group_filter.the_kernel_is_not_a_no_op_here", worst_change > 0.05);

    // The group list and the parameters are process-wide, so the two groups this
    // test registered do not outlive it.
    ParticleGroups groups;
    groups.clear();
    reset_test_config(1.0, 1.0);
}

// A periodic closure over `layers` ghost planes on every face, for the driver
// runs below: [layers, n-1-layers] is one period and every other node reads its
// image there. One ghost plane, as in sync_periodic_test_field, is not enough
// once the Pair Ohm law runs: it zeroes its face current on the outermost
// planes, and a stencil one plane in from the period would carry that zero into
// it.
template <typename Value>
void sync_periodic_test_layers(Grid& grid, index_t layers, Value Cell::*member)
{
    const auto image = [layers](index_t q, index_t n) -> index_t {
        const long long g      = static_cast<long long>(layers);
        const long long period = static_cast<long long>(n) - 2 * g;
        const long long offset = (static_cast<long long>(q) - g) % period;
        return static_cast<index_t>(g + (offset < 0 ? offset + period : offset));
    };
    const index_t nx = grid.size_x(), ny = grid.size_y(), nz = grid.size_z();
    for (index_t i = 0; i < nx; ++i)
        for (index_t j = 0; j < ny; ++j)
            for (index_t k = 0; k < nz; ++k) {
                const index_t si = image(i, nx), sj = image(j, ny), sk = image(k, nz);
                if (si != i || sj != j || sk != k)
                    grid(i, j, k).*member = grid(si, sj, sk).*member;
            }
}

// Sixth provenance boundary (2026-09-28): the ions are coupled to the field at
// second order in the step.
//
// Until then the field the ions were pushed by was Ohm's law on B at the push
// and on ion moments half a step older, because the particles had not moved yet
// when it was built. A linear analysis of the whole step put the error of the
// whistler frequency, and a growth of the branch at 0.22*tau*Omega^2 for
// k*d_i = 1, at first order in the step, whatever integrator advances B
// (docs/model/OpenPIC_Model_and_Algorithm.md, 8.1). The step is now drift, kick,
// drift, and the push field is built from the half-sum of the deposit the
// previous step kept and a trial deposit of copies of the particles pushed
// ahead: the two stand half a step either side of the push.
//
// The measurement runs the production driver on the one configuration whose
// answer is known in closed form. A guide field along x carries a parallel
// circularly polarised whistler; the electrons are cold, the resistivity is
// zero and the ions move. One ion sits in each cell of a line at (i+1/4)h. With
// NGP it gathers and deposits every x-staggered quantity at node i, so the line
// of particles is exactly a line of fluid elements of the lattice, with B
// transverse on the edges at x = i*h and the ion velocity on the faces at
// (i+1/2)*h. Writing both transverse pairs as complex numbers, psi = By + i*Bz
// and v = vy + i*vz, the lattice system in continuous time is
//     dv/dt   = B0/(4*pi*n*m) * D psi,
//     dpsi/dt = B0 * D (v - i*c/(4*pi*e*n) * D psi),
// with D the Yee difference, whose symbol is i*k_d, k_d = 2*sin(k*h/2)/h. A mode
// exp(i*(k*x - omega*t)) then has w = omega/Omega_ci solving
// w^2 + K^2*w - K^2 = 0 with K = k_d*d_i, and ion velocity
// v = -(k_d*B0/(4*pi*n*m*omega))*psi. The density is chosen for K = 1, where
// the whistler has w = -(1 + sqrt 5)/2; frozen ions would give w = -1, so a run
// whose ions did not follow the field would end nearly two amplitudes away.
// The three Ohm laws share this symbol along x: across it the mode is uniform
// and their transverse averages are exact.
//
// The mode is laid down at t = 0 with positions and velocities both at t = 0:
// the driver itself has to bring them to the push, so a start out of step with
// the field would show here as well. Three runs to one physical time at tau,
// tau/2 and tau/4 give the order of the step as the log2 of the ratio of
// successive differences, separately for the phase (the frequency) and for the
// modulus (the growth). A linear model of the whole step predicts 2.00 and
// 1.93-1.94 for them at these phase advances, and 0.93-1.02 for the step this
// replaced; 1.7 lies between. The closed form is the control: the finest run
// has to lie within 1e-3 of the amplitude of it, and no farther than the last
// difference, where a second-order step puts it at a third of that.
void test_ion_field_coupling_order()
{
    ScopedTemporaryDirectory output("ion_field_coupling_order");

    constexpr index_t layers = 3;
    constexpr index_t period = 64;
    constexpr index_t nx     = period + 2 * layers;
    // A single transverse node per period: the mode is one-dimensional, and
    // nothing across it can be raised, not even by rounding.
    constexpr index_t nt   = 1 + 2 * layers;
    constexpr index_t line = layers;

    const double pi = PIC::Constants::pi();
    const double e  = PIC::Constants::e();
    const double c  = PIC::Constants::c();
    const double mp = PIC::Constants::mp();

    const double h  = 1.0;
    const double B0 = 1.0e3;       // G, guide field along x
    const double b  = 1.0e-4 * B0; // G, small enough that the run stays linear
    const double kw = 2.0 * pi * 4.0 / (static_cast<double>(period) * h);
    const double kd = 2.0 * std::sin(0.5 * kw * h) / h;
    const double n0 = c * c * mp * kd * kd / (4.0 * pi * e * e); // K = kd*d_i = 1

    const double Omega = e * B0 / (mp * c);
    const double omega = -0.5 * (1.0 + std::sqrt(5.0)) * Omega;
    const double ion_velocity_per_field = -kd * B0 / (4.0 * pi * n0 * mp * omega);

    // Every run covers the same time, 6.4 rad of the whistler's phase.
    const double              phase_covered = 6.4;
    const double              T             = phase_covered / std::fabs(omega);
    const std::complex<double> exact        = std::polar(b, -omega * T);
    const std::complex<double> frozen_ions  = std::polar(b, Omega * T);

    const auto run = [&](PIC::FieldTimeIntegrator integrator, PIC::OhmLaw law, index_t steps) {
        const double tau = T / static_cast<double>(steps);
        reset_test_config(h, tau);
        const int group_id = reset_single_ion_group();
        register_stub_lua_callbacks();

        auto& params                     = PIC::Config::parameters();
        params.field_time_integrator     = integrator;
        params.field_substeps            = 2;
        params.ohm_law                   = law;
        params.cold_electrons_enabled    = true;
        params.resistivity               = 0.0;
        params.freeze_empty_cell_field   = false;
        params.particle_push_alg         = PIC::ParticlePushAlg::Boris;
        params.scatter_alg               = PIC::ScatterAlg::NGP;
        params.time_steps                = steps;
        params.save_time_steps           = 1000000;
        params.grid_size_x               = nx;
        params.grid_size_y               = nt;
        params.grid_size_z               = nt;
        params.dens_cutoff               = 1.0e10;
        params.save_particle_diagnostics = false;
        params.total_particles_num       = period;

        Grid grid(nx, nt, nt, h);
        for (index_t i = 0; i < nx; ++i) {
            const double phase = kw * (static_cast<double>(i) - layers) * h;
            for (index_t j = 0; j < nt; ++j)
                for (index_t k = 0; k < nt; ++k)
                    grid(i, j, k).B = DblVector(B0, b * std::cos(phase), b * std::sin(phase));
        }

        Particles particles;
        for (index_t i = layers; i < nx - layers; ++i) {
            const std::complex<double> v =
                ion_velocity_per_field * std::polar(b, kw * (static_cast<double>(i) - layers + 0.5) * h);
            particles.add(Particle(group_id,
                                   DblVector((i + 0.25) * h, (line + 0.25) * h, (line + 0.25) * h),
                                   DblVector(0.0, v.real(), v.imag()),
                                   n0 * h * h * h));
        }

        const auto periodic = [&](auto member) { sync_periodic_test_layers(grid, layers, member); };
        auto&      lua      = get_lua_state();
        lua.set_function("on_set_boundary_MF", [&]() { periodic(&Cell::B); });
        lua.set_function("on_set_boundary_UE", [&]() { periodic(&Cell::UE); });
        lua.set_function("on_set_boundary_EF", [&]() { periodic(&Cell::E); });
        lua.set_function("on_set_boundary_eta", [&]() { periodic(&Cell::eta); });
        lua.set_function("on_set_boundary_Te", [&]() { periodic(&Cell::Te); });
        lua.set_function("on_set_boundary_UP", [&]() {
            periodic(&Cell::UP);
            periodic(&Cell::UP_NP);
        });
        lua.set_function("on_set_boundary_NP", [&]() { periodic(&Cell::NP); });
        try {
            PIC::simulate(grid, particles);
        } catch (...) {
            register_stub_lua_callbacks();
            throw;
        }
        // Remove callbacks capturing this run's grid before it dies.
        register_stub_lua_callbacks();

        std::complex<double> amplitude(0.0, 0.0);
        for (index_t i = layers; i < nx - layers; ++i) {
            const Cell& cell = grid(i, line, line);
            amplitude += std::complex<double>(cell.B.y, cell.B.z)
                         * std::polar(1.0, -kw * (static_cast<double>(i) - layers) * h);
        }
        return amplitude / static_cast<double>(period);
    };

    struct Configuration
    {
        PIC::FieldTimeIntegrator integrator;
        PIC::OhmLaw              law;
        const char*              name;
    };
    const Configuration configurations[] = {
        {PIC::FieldTimeIntegrator::MidpointPredictorCorrector, PIC::OhmLaw::Standard, "midpoint.standard"},
        {PIC::FieldTimeIntegrator::SSPRK3, PIC::OhmLaw::Standard, "ssprk3.standard"},
        {PIC::FieldTimeIntegrator::MidpointPredictorCorrector, PIC::OhmLaw::Pair, "midpoint.pair"},
    };

    for (const Configuration& configuration : configurations) {
        const std::string tag = std::string("ion_field_coupling.") + configuration.name;

        // 0.05, 0.025 and 0.0125 rad of the whistler's phase per step.
        const std::complex<double> A1 = run(configuration.integrator, configuration.law, 128);
        const std::complex<double> A2 = run(configuration.integrator, configuration.law, 256);
        const std::complex<double> A4 = run(configuration.integrator, configuration.law, 512);

        const double phase_12   = std::fabs(std::arg(A1 / A2));
        const double phase_24   = std::fabs(std::arg(A2 / A4));
        const double modulus_12 = std::fabs(std::abs(A1) - std::abs(A2));
        const double modulus_24 = std::fabs(std::abs(A2) - std::abs(A4));

        // The model puts both finest differences near 1e-4 of the amplitude; a
        // difference at rounding would make any ratio of them meaningless.
        expect_true(tag + ".differences_stand_above_rounding", phase_24 > 1.0e-9 && modulus_24 > 1.0e-9 * b);

        const double phase_order   = std::log2(phase_12 / phase_24);
        const double modulus_order = std::log2(modulus_12 / modulus_24);
        report_measured(tag + ".phase_order", phase_order, "second order predicts", 2.0);
        report_measured(tag + ".modulus_order", modulus_order, "second order predicts", 2.0);
        expect_true(tag + ".frequency_is_second_order", phase_order >= 1.7);
        expect_true(tag + ".growth_is_second_order", modulus_order >= 1.7);

        const double distance = std::abs(A4 - exact);
        report_measured(tag + ".distance_from_closed_form", distance / b, "frozen ions would give",
                        std::abs(frozen_ions - exact) / b);
        expect_true(tag + ".ions_follow_the_field", distance <= 1.0e-3 * b);
        expect_true(tag + ".converges_to_the_closed_form", distance <= std::abs(A2 - A4));
    }

    ParticleGroups groups;
    groups.clear();
    reset_test_config(1.0, 1.0);
}

// Routes Config::logger() into memory while the object lives. The log is one
// file per process, opened in whichever directory was current at its first
// line, so a test cannot count on finding it on disk.
class LoggerCapture
{
  public:
    LoggerCapture()
        : previous_(static_cast<std::ostream&>(PIC::Config::logger()).rdbuf(&buffer_))
    {
    }
    ~LoggerCapture() { static_cast<std::ostream&>(PIC::Config::logger()).rdbuf(previous_); }
    LoggerCapture(const LoggerCapture&)            = delete;
    LoggerCapture& operator=(const LoggerCapture&) = delete;

    std::string text() const { return buffer_.str(); }

  private:
    std::stringbuf  buffer_;
    std::streambuf* previous_;
};

size_t count_occurrences(const std::string& text, const std::string& needle)
{
    size_t count = 0;
    for (size_t at = text.find(needle); at != std::string::npos; at = text.find(needle, at + needle.size()))
        ++count;
    return count;
}

// The push field is built from the half-sum of two raw deposits: the one kept
// from the last move pass and the trial one (sim_loop.cpp, step 6). A cloud
// moving 0.9 cell per step leaves nodes whose weight falls far more than
// threefold in one step, where a centring by extrapolation -- 3/2 of the new
// deposit less 1/2 of the old -- turns negative. With E = B = 0 the trial copies
// land exactly where the move pass then puts the particles, so the centred
// density must be the mean of two consecutive deposits of the move pass, node by
// node and empty nodes included: a kept deposit taken after the floor would put
// half the cutoff there. The floor of the centred moments writes one summary
// line per step; the per-cell floor lines stay those of the move pass alone.
void test_push_moments_through_a_sharp_density_drop()
{
    ScopedTemporaryDirectory output("push_moments_drop");
    reset_test_config(1.0, 1.0);
    const int group_id = reset_single_ion_group();
    register_stub_lua_callbacks();

    const index_t nx     = 16;
    const index_t nt     = 8;
    const index_t steps  = 4;
    const double  cutoff = 1.0e12;

    auto& params                     = PIC::Config::parameters();
    params.cold_electrons_enabled    = true;
    params.resistivity               = 0.0;
    params.grid_threshold            = PIC::GridThreshold::Min_Density;
    params.scatter_alg               = PIC::ScatterAlg::Standard;
    params.particle_push_alg         = PIC::ParticlePushAlg::Boris;
    params.time_steps                = steps;
    params.save_time_steps           = 1000000;
    params.grid_size_x               = nx;
    params.grid_size_y               = nt;
    params.grid_size_z               = nt;
    params.dens_cutoff               = cutoff;
    params.save_particle_diagnostics = false;
    params.total_particles_num       = 8;

    Grid      grid(nx, nt, nt, 1.0);
    Particles particles;
    for (int dx = 0; dx < 2; ++dx)
        for (int dy = 0; dy < 2; ++dy)
            for (int dz = 0; dz < 2; ++dz)
                particles.add(Particle(group_id,
                                       DblVector(3.05 + 0.5 * dx, 3.3 + 0.4 * dy, 3.3 + 0.4 * dz),
                                       DblVector(0.9, 0.0, 0.0),
                                       1.0e13));

    // Every call of the density hook, in order: the step-0 deposit, then per
    // step the centred moments and the move pass's deposit. The hook runs after
    // the division by the cell volume (1 here) and before the floor.
    std::vector<std::vector<double>> densities;
    get_lua_state().set_function("on_set_boundary_NP", [&]() {
        std::vector<double> snapshot;
        snapshot.reserve(nx * nt * nt);
        for (index_t i = 0; i < nx; ++i)
            for (index_t j = 0; j < nt; ++j)
                for (index_t k = 0; k < nt; ++k)
                    snapshot.push_back(grid(i, j, k).NP);
        densities.push_back(std::move(snapshot));
    });
    std::string log;
    {
        LoggerCapture capture;
        try {
            PIC::simulate(grid, particles);
        } catch (...) {
            register_stub_lua_callbacks();
            throw;
        }
        register_stub_lua_callbacks();
        log = capture.text();
    }

    expect_true("push_moments_drop.density_hook_calls", densities.size() == 1 + 2 * steps);
    if (densities.size() != 1 + 2 * steps)
        return;

    const auto is_interior = [&](index_t i, index_t j, index_t k) {
        return i >= 1 && i < nx - 1 && j >= 1 && j < nt - 1 && k >= 1 && k < nt - 1;
    };
    double peak = 0.0;
    for (const double value : densities[0])
        peak = std::max(peak, value);

    bool sharp_drop_seen = false;
    for (index_t s = 1; s <= steps; ++s) {
        const std::string          tag       = "push_moments_drop.step_" + std::to_string(s);
        const std::vector<double>& kept      = densities[2 * s - 2];
        const std::vector<double>& centred   = densities[2 * s - 1];
        const std::vector<double>& deposited = densities[2 * s];

        bool    mean_of_deposits = true;
        bool    non_negative     = true;
        index_t centred_floored  = 0;
        index_t deposit_floored  = 0;
        size_t  n                = 0;
        for (index_t i = 0; i < nx; ++i)
            for (index_t j = 0; j < nt; ++j)
                for (index_t k = 0; k < nt; ++k, ++n) {
                    mean_of_deposits = mean_of_deposits
                                       && std::fabs(centred[n] - 0.5 * (kept[n] + deposited[n])) <= 1.0e-12 * peak;
                    non_negative     = non_negative && centred[n] >= 0.0;
                    sharp_drop_seen  = sharp_drop_seen || (kept[n] > 0.0 && 3.0 * deposited[n] < kept[n]);
                    if (is_interior(i, j, k)) {
                        centred_floored += centred[n] < cutoff ? 1 : 0;
                        deposit_floored += deposited[n] < cutoff ? 1 : 0;
                    }
                }
        expect_true(tag + ".centred_is_the_mean_of_two_deposits", mean_of_deposits);
        expect_true(tag + ".centred_is_non_negative", non_negative);

        // The summary line is written only when some cell was floored; the
        // cloud leaves most of the box empty, so here it always is.
        const std::string step_prefix = "time step = " + std::to_string(s) + ": ";
        expect_true(tag + ".centred_moments_floor_somewhere", centred_floored > 0);
        expect_true(tag + ".one_push_field_floor_line",
                    count_occurrences(log, step_prefix + "particle push field: ") == 1);
        expect_true(tag + ".push_field_floor_count",
                    log.find(step_prefix + "particle push field: " + std::to_string(centred_floored) + " cells floored")
                        != std::string::npos);
        expect_true(tag + ".per_cell_lines_only_from_the_deposit",
                    count_occurrences(log, step_prefix + "backgr_fracture: ") == deposit_floored);
    }
    expect_true("push_moments_drop.sharp_drop_exercised", sharp_drop_seen);
}

// A case's validator decides the fate of every particle in a cell it declared
// custom. The trial pass asks it and keeps the answer by particle slot; the
// move pass uses that answer and does not ask again (check_particle.cpp,
// passes_custom_cell). Asked in both passes, the hook would run twice per
// particle and step, and one that counts, samples or answers by the step would
// meet every particle twice. Two particles rest in custom cells and a third in
// an active one, which is never asked. The hook rejects the second particle in
// step 3: it must be removed in that step and not be asked again.
void test_validator_asked_once_per_step()
{
    ScopedTemporaryDirectory output("validator_once");
    reset_test_config(1.0, 1.0);
    const int group_id = reset_single_ion_group();
    register_stub_lua_callbacks();

    const index_t n     = 8;
    const index_t steps = 5;

    auto& params                     = PIC::Config::parameters();
    params.time_steps                = steps;
    params.save_time_steps           = 1000000;
    params.grid_size_x               = n;
    params.grid_size_y               = n;
    params.grid_size_z               = n;
    params.dens_cutoff               = 1.0e12;
    params.save_particle_diagnostics = false;
    params.total_particles_num       = 3;

    Grid grid(n, n, n, 1.0);
    grid(3, 3, 3).set_state(PIC::cs_custom);
    grid(3, 4, 3).set_state(PIC::cs_custom);
    Particles particles;
    particles.add(Particle(group_id, DblVector(3.5, 3.5, 3.5), DblVector(0.0, 0.0, 0.0), 1.0e13));
    particles.add(Particle(group_id, DblVector(3.5, 4.5, 3.5), DblVector(0.0, 0.0, 0.0), 1.0e13));
    particles.add(Particle(group_id, DblVector(4.5, 4.5, 4.5), DblVector(0.0, 0.0, 0.0), 1.0e13));

    sol::state& lua = get_lua_state();
    // The shared test interpreter has standard Lua libraries but no Particle
    // usertype. Use the production binder before the Lua hook reads p.r.y;
    // otherwise this fixture fails before testing validator call counts.
    {
        std::ofstream script("validator.lua");
        script << R"(
        validator_step = 0
        validator_calls = {}
        function on_iteration_begin() validator_step = validator_step + 1 end
        function validate_particle(p)
            validator_calls[validator_step] = (validator_calls[validator_step] or 0) + 1
            return not (p.r.y > 4 and validator_step == 3)
        end
    )";
    }
    const auto forget_the_hook = [&] {
        lua.script("validate_particle = nil validator_calls = nil validator_step = nil "
                   "pic_grid = nil pic_particles = nil pic_place_background_lattice = nil");
        PIC::Config::parameters().cfg_script_name.clear();
        register_stub_lua_callbacks();
    };
    try {
        if (!bind_to_lua(lua, "validator.lua", grid, particles))
            throw std::runtime_error("validator fixture failed to bind production Particle types");
        PIC::simulate(grid, particles);
    } catch (...) {
        forget_the_hook();
        throw;
    }
    std::vector<int> calls;
    const sol::table recorded = lua["validator_calls"];
    for (index_t s = 1; s <= steps; ++s)
        calls.push_back(recorded.get_or(static_cast<int>(s), 0));
    forget_the_hook();

    const int expected[] = {2, 2, 2, 1, 1};
    for (index_t s = 1; s <= steps; ++s)
        expect_true("validator_once.step_" + std::to_string(s) + "_asks_each_particle_once",
                    calls[s - 1] == expected[s - 1]);
    expect_true("validator_once.rejected_particle_removed", particles.is_inactive(1));
    expect_true("validator_once.accepted_particles_kept", !particles.is_inactive(0) && !particles.is_inactive(2));
}

// A measurement, not yet a requirement: which electron pressure the push field
// of warm electrons stands on.
//
// The ion moments of the push field are centred on the push; the electron
// energy is not. Step 3 advances it over the whole step and rebuilds Te from it
// and the density of the step's start (electron_model.cpp,
// apply_electron_thermodynamics). The push field keeps that Te and multiplies it
// by the centred density (field_solver.cpp, the pressure term), so its pressure
// is 2/3 of the energy at the step's end times n_centred/n_start, where the
// midpoint of the step has 2/3 of the mean of the energies at its two ends.
// For a density profile carried at speed v the two differ by tau*v*dln(n)/dx of
// the pressure: first order in the step, and in every step. Centring the ion
// moments alone therefore leaves the push field of warm electrons first order;
// the cold ones the order test runs have no pressure.
//
// One step of such a profile, at tau and tau/2: the energy at the start is read
// from the first deposit (Te is uniform), the pressure of the push field from
// the first field solved on the centred moments, the energy at the end from the
// Te the step closes with. Far from the faces of the box, where the density
// falls to half and a field grows, the profile depends on x alone. The present
// scheme prints an order of 1; one that centred the electron energy on the push
// would print 2, and this would then become a requirement (docs/WORK_LOG.md,
// 2026-09-28).
void measure_warm_electron_push_pressure()
{
    constexpr index_t nx = 24;
    constexpr index_t nt = 12;

    const double h     = 1.0;
    const double n0    = 1.0e13;
    const double T0    = 1.0e4; // K
    const double L     = 20.0 * h;
    const double tau   = 1.0e-7;
    const double speed = 0.05 * h / tau;
    const double pi    = PIC::Constants::pi();
    const double k_B   = PIC::Constants::k_B();

    const auto density_profile = [&](double x) { return 1.0 + 0.3 * std::cos(2.0 * pi * x / L); };
    const auto measured        = [&](index_t i, index_t j, index_t k) {
        return i >= 5 && i + 5 < nx && j >= nt / 2 - 1 && j <= nt / 2 && k >= nt / 2 - 1 && k <= nt / 2;
    };

    // The largest |p_push - p_mid| / p_mid over the measured nodes.
    const auto deviation = [&](double step) {
        ScopedTemporaryDirectory output("warm_push_pressure");
        reset_test_config(h, step);
        const int group_id = reset_single_ion_group();
        register_stub_lua_callbacks();

        auto& params                        = PIC::Config::parameters();
        params.cold_electrons_enabled       = false;
        params.resistivity                  = 0.0;
        params.Spitzer_Te_ref               = 0.0;
        params.electron_thermal_diffusivity = 0.0;
        params.particle_push_alg            = PIC::ParticlePushAlg::Boris;
        params.scatter_alg                  = PIC::ScatterAlg::Standard;
        params.time_steps                   = 1;
        params.save_time_steps              = 1000000;
        params.grid_size_x                  = nx;
        params.grid_size_y                  = nt;
        params.grid_size_z                  = nt;
        params.dens_cutoff                  = 1.0e10;
        params.save_particle_diagnostics    = false;

        Grid grid(nx, nt, nt, h);
        for (index_t i = 0; i < nx; ++i)
            for (index_t j = 0; j < nt; ++j)
                for (index_t k = 0; k < nt; ++k)
                    grid(i, j, k).Te = T0;

        // Two ions per cell along x and one across, in every live cell.
        Particles particles;
        for (index_t i = 1; i < nx - 2; ++i)
            for (int half = 0; half < 2; ++half) {
                const double x      = (static_cast<double>(i) + 0.25 + 0.5 * half) * h;
                const double weight = 0.5 * n0 * h * h * h * density_profile(x);
                for (index_t j = 1; j < nt - 2; ++j)
                    for (index_t k = 1; k < nt - 2; ++k)
                        particles.add(Particle(group_id, DblVector(x, (j + 0.5) * h, (k + 0.5) * h),
                                               DblVector(speed, 0.0, 0.0), weight));
            }
        params.total_particles_num = particles.size();

        // factor * k_B * n * Te at every node: 1.5 gives the energy density, 1 the
        // pressure.
        const size_t        nodes = nx * nt * nt;
        std::vector<double> start_energy(nodes), push_pressure(nodes), end_energy(nodes);
        const auto sample = [&](std::vector<double>& target, double factor) {
            size_t n = 0;
            for (index_t i = 0; i < nx; ++i)
                for (index_t j = 0; j < nt; ++j)
                    for (index_t k = 0; k < nt; ++k, ++n)
                        target[n] = factor * k_B * grid(i, j, k).NP * grid(i, j, k).Te;
        };
        // The density hook runs three times: the step-0 deposit, the centred
        // moments, the move pass's deposit. The first field after the second is
        // the push field; the first Te after the third is the step's closing one.
        int  density_calls = 0;
        bool push_read = false, end_read = false;
        auto& lua = get_lua_state();
        // The thermal transport reads ghost-cell e/n. Empty no-op ghosts
        // produce 0/0, although the measurement is taken in the interior.
        // Use the same complete open-boundary fills as a production case;
        // the measured cells are beyond all these boundary layers.
        lua.set_function("on_set_boundary_MF", [&]() { sync_boundary_vector(grid, "B"); });
        lua.set_function("on_set_boundary_UE", [&]() { sync_boundary_vector(grid, "UE"); });
        lua.set_function("on_set_boundary_UP", [&]() { sync_boundary_vector(grid, "UP"); });
        lua.set_function("on_set_boundary_eta", [&]() { sync_boundary_scalar(grid, "eta"); });
        lua.set_function("on_set_boundary_NP", [&]() {
            sync_boundary_scalar(grid, "NP");
            if (++density_calls == 1)
                sample(start_energy, 1.5);
        });
        lua.set_function("on_set_boundary_EF", [&]() {
            sync_boundary_vector(grid, "E");
            if (density_calls == 2 && !push_read) {
                push_read = true;
                sample(push_pressure, 1.0);
            }
        });
        lua.set_function("on_set_boundary_Te", [&]() {
            sync_boundary_scalar(grid, "Te");
            if (density_calls == 3 && !end_read) {
                end_read = true;
                sample(end_energy, 1.5);
            }
        });
        try {
            PIC::simulate(grid, particles);
        } catch (...) {
            register_stub_lua_callbacks();
            throw;
        }
        register_stub_lua_callbacks();
        expect_true("warm_push_pressure.stages_read", density_calls == 3 && push_read && end_read);

        double worst = 0.0;
        size_t n     = 0;
        for (index_t i = 0; i < nx; ++i)
            for (index_t j = 0; j < nt; ++j)
                for (index_t k = 0; k < nt; ++k, ++n)
                    if (measured(i, j, k)) {
                        const double midpoint = (start_energy[n] + end_energy[n]) / 3.0;
                        worst = std::max(worst, std::fabs(push_pressure[n] - midpoint) / midpoint);
                    }
        return worst;
    };

    // tau*v*|dln(n)/dx| at the measured nodes.
    double predicted = 0.0;
    for (index_t i = 5; i + 5 < nx; ++i) {
        const double x = static_cast<double>(i) * h;
        const double slope = 0.3 * (2.0 * pi / L) * std::sin(2.0 * pi * x / L) / density_profile(x);
        predicted = std::max(predicted, tau * speed * std::fabs(slope));
    }

    const double at_tau  = deviation(tau);
    const double at_half = deviation(0.5 * tau);
    expect_true("warm_push_pressure.deviation_above_rounding", at_half > 1.0e-9);
    report_measured("warm_push_pressure.deviation_at_tau", at_tau, "tau*v*dln(n)/dx gives", predicted);
    report_measured("warm_push_pressure.order", std::log2(at_tau / at_half), "a centred electron energy gives", 2.0);

    ParticleGroups groups;
    groups.clear();
    reset_test_config(1.0, 1.0);
}

// An escaped exception (e.g. the CFL abort thrown by move_particles_half_time)
// must show up as a named FAIL, not as a silent process abort with no output.
// The per-thread deposit buffers must share no cache line with anything
// another thread writes. Each buffer starts on a line (the allocator's
// alignment); until 2026-09-29 it did not own its last line: 27 nodes of 56
// bytes end 40 bytes into a line, and the heap was free to place a block that a
// different thread writes in the remaining 24. The allocation is now rounded
// up to whole lines, which only the allocator's record of the block can show,
// hence the MSVC-only query.
//
// The reduction that reads those buffers now hands each thread a slice that
// starts on a line of the shared grid. The second half checks that the new
// slicing still visits every node once, on a node count that is no multiple of
// the slice, so a slice cut at the end or a node summed twice would show.
void test_thread_density_grids_own_their_cache_lines()
{
    constexpr std::size_t line = cache_line_bytes;
    static_assert(sizeof(Density) % line != 0, "the tail check needs a node that does not fill whole lines");

    const Grid tiny(3, 3, 3, 1.0);
    const std::vector<PIC::DensityGrid> buffers = PIC::make_thread_density_grids(tiny);
    expect_true("thread_density_grids.one_per_thread",
                buffers.size() == static_cast<std::size_t>(omp_get_max_threads()));
    for (std::size_t t = 0; t < buffers.size(); ++t) {
        const std::string tag   = "thread_density_grids.thread_" + std::to_string(t);
        const Density&    first = buffers[t].raw_get(0);
        const std::size_t bytes = buffers[t].raw_size() * sizeof(Density);
        expect_true(tag + ".size", buffers[t].raw_size() == tiny.raw_size());
        expect_true(tag + ".first_line_owned", reinterpret_cast<std::uintptr_t>(&first) % line == 0);
        bool zeroed = true;
        for (std::size_t n = 0; n < buffers[t].raw_size(); ++n)
            zeroed = zeroed && buffers[t].raw_get(n) == Density();
        expect_true(tag + ".zeroed", zeroed);
#if defined(_MSC_VER)
        const std::size_t block = _aligned_msize(const_cast<Density*>(&first), line, 0);
        expect_true(tag + ".last_line_owned", block >= bytes && block % line == 0);
#else
        (void)bytes;
#endif
    }

    Grid target(7, 5, 3, 1.0);
    std::vector<PIC::DensityGrid> deposits = PIC::make_thread_density_grids(target);
    const std::size_t nodes = target.raw_size();
    const index_t     chunk = target.line_aligned_chunk();
    expect_true("thread_density_grids.slice_starts_on_a_line", chunk * sizeof(Cell) % line == 0);
    expect_true("thread_density_grids.slice_does_not_divide_the_grid", nodes % static_cast<std::size_t>(chunk) != 0);
    for (std::size_t t = 0; t < deposits.size(); ++t)
        for (std::size_t n = 0; n < nodes; ++n) {
            Density& node = deposits[t].raw_get(n);
            node.NP       = static_cast<double>(n + 1);
            node.UP       = DblVector(static_cast<double>(t + 1), 0.0, 0.0);
        }
    for (std::size_t n = 0; n < nodes; ++n)
        target.raw_get(n).NP = -1.0;
    PIC::collect_to_main_grid(target, deposits);
    const double threads = static_cast<double>(deposits.size());
    bool summed = true;
    for (std::size_t n = 0; n < nodes; ++n) {
        const Cell& cell = target.raw_get(n);
        summed = summed && cell.NP == threads * static_cast<double>(n + 1)
              && cell.UP.x == threads * (threads + 1.0) / 2.0;
    }
    expect_true("thread_density_grids.every_node_summed_once", summed);
}

// CompatibleQuadratic gathers E and B and deposits the face current over the
// node planes whose weight is nonzero. The result must be, to the bit, the
// former sum over all 27 nodes, written out below. Positions include nodes,
// half nodes and points next to the grid edge, where the stencil is cut.
void test_compatible_quadratic_skips_only_zero_weights()
{
    constexpr index_t N = 7;
    const double      h = .7;
    reset_test_config(h, 1e-9);
    PIC::Config::parameters().scatter_alg = PIC::ScatterAlg::CompatibleQuadratic;
    const int group_id = reset_single_ion_group();

    std::mt19937_64                        rng(20261213);
    std::uniform_real_distribution<double> unit(-1., 1.);
    Grid                                   grid(N, N, N, h);
    for (index_t n = 0; n < grid.raw_size(); ++n) {
        grid.raw_get(n).E = DblVector(unit(rng), unit(rng), unit(rng));
        grid.raw_get(n).B = DblVector(unit(rng), unit(rng), unit(rng));
    }
    const auto full = [&](double ox, double oy, double oz, const DblVector& r, auto value) {
        const auto pi = static_cast<long long>(std::floor(r.x / h - ox + 0.5));
        const auto pj = static_cast<long long>(std::floor(r.y / h - oy + 0.5));
        const auto pk = static_cast<long long>(std::floor(r.z / h - oz + 0.5));
        double     sum = 0.0;
        for (long long i = pi - 1; i <= pi + 1; ++i)
            for (long long j = pj - 1; j <= pj + 1; ++j)
                for (long long k = pk - 1; k <= pk + 1; ++k) {
                    if (i < 0 || j < 0 || k < 0 || i >= static_cast<long long>(N) || j >= static_cast<long long>(N) || k >= static_cast<long long>(N))
                        continue;
                    sum += value(index_t(i), index_t(j), index_t(k))
                           * PIC::compatible_particle_axis(ox, (i + ox) * h - r.x, h)
                           * PIC::compatible_particle_axis(oy, (j + oy) * h - r.y, h)
                           * PIC::compatible_particle_axis(oz, (k + oz) * h - r.z, h);
                }
        return sum;
    };
    const auto same = [](double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; };

    std::uniform_real_distribution<double> inside(0., (N - 1) * h);
    std::vector<DblVector>                 points;
    for (int p = 0; p < 400; ++p)
        points.emplace_back(inside(rng), inside(rng), inside(rng));
    for (int m = 0; m < int(N) - 1; ++m) {
        points.emplace_back(m * h, (m + .5) * h, 2.3 * h);
        points.emplace_back((m + .5) * h, m * h, (m + .5) * h);
        points.emplace_back(.1 * h, (N - 1.2) * h, m * h);
    }
    bool gathered = true;
    for (const DblVector& r : points) {
        DblVector e, b;
        PIC::gather_face(grid, r, &Cell::E, e);
        PIC::gather_edge(grid, r, &Cell::B, b);
        using namespace PIC;
        gathered = gathered
                   && same(e.x, full(FaceXCentering::x(), FaceXCentering::y(), FaceXCentering::z(), r,
                                     [&](index_t i, index_t j, index_t k) { return grid(i, j, k).E.x; }))
                   && same(e.y, full(FaceYCentering::x(), FaceYCentering::y(), FaceYCentering::z(), r,
                                     [&](index_t i, index_t j, index_t k) { return grid(i, j, k).E.y; }))
                   && same(e.z, full(FaceZCentering::x(), FaceZCentering::y(), FaceZCentering::z(), r,
                                     [&](index_t i, index_t j, index_t k) { return grid(i, j, k).E.z; }))
                   && same(b.x, full(EdgeXCentering::x(), EdgeXCentering::y(), EdgeXCentering::z(), r,
                                     [&](index_t i, index_t j, index_t k) { return grid(i, j, k).B.x; }))
                   && same(b.y, full(EdgeYCentering::x(), EdgeYCentering::y(), EdgeYCentering::z(), r,
                                     [&](index_t i, index_t j, index_t k) { return grid(i, j, k).B.y; }))
                   && same(b.z, full(EdgeZCentering::x(), EdgeZCentering::y(), EdgeZCentering::z(), r,
                                     [&](index_t i, index_t j, index_t k) { return grid(i, j, k).B.z; }));
    }
    expect_true("compatible_quadratic.gather_matches_27_nodes", gathered);

    // Deposit: the scatter's grid against the face current of all 27 nodes.
    PIC::DensityGrid deposited(N, N, N, h), reference(N, N, N, h);
    for (const DblVector& r : points) {
        const Particle particle(group_id, r, DblVector(unit(rng), unit(rng), unit(rng)), 1.0 + unit(rng) * .5);
        PIC::scatter_particle_compatible(particle, deposited, DblVector(0, 0, 0));
        const double q = particle.ni * ParticleGroups::groups_by_id_table()[particle.group_id]->charge;
        const double offsets[3][3] = {{PIC::FaceXCentering::x(), PIC::FaceXCentering::y(), PIC::FaceXCentering::z()},
                                      {PIC::FaceYCentering::x(), PIC::FaceYCentering::y(), PIC::FaceYCentering::z()},
                                      {PIC::FaceZCentering::x(), PIC::FaceZCentering::y(), PIC::FaceZCentering::z()}};
        for (int c = 0; c < 3; ++c) {
            const double ox = offsets[c][0], oy = offsets[c][1], oz = offsets[c][2];
            const auto   pi = static_cast<long long>(std::floor(r.x / h - ox + 0.5));
            const auto   pj = static_cast<long long>(std::floor(r.y / h - oy + 0.5));
            const auto   pk = static_cast<long long>(std::floor(r.z / h - oz + 0.5));
            const double wx[3] = {PIC::compatible_particle_axis(ox, ((pi - 1) + ox) * h - r.x, h),
                                  PIC::compatible_particle_axis(ox, ((pi + 0) + ox) * h - r.x, h),
                                  PIC::compatible_particle_axis(ox, ((pi + 1) + ox) * h - r.x, h)};
            const double wy[3] = {PIC::compatible_particle_axis(oy, ((pj - 1) + oy) * h - r.y, h),
                                  PIC::compatible_particle_axis(oy, ((pj + 0) + oy) * h - r.y, h),
                                  PIC::compatible_particle_axis(oy, ((pj + 1) + oy) * h - r.y, h)};
            const double wz[3] = {PIC::compatible_particle_axis(oz, ((pk - 1) + oz) * h - r.z, h),
                                  PIC::compatible_particle_axis(oz, ((pk + 0) + oz) * h - r.z, h),
                                  PIC::compatible_particle_axis(oz, ((pk + 1) + oz) * h - r.z, h)};
            for (long long i = pi - 1; i <= pi + 1; ++i)
                for (long long j = pj - 1; j <= pj + 1; ++j)
                    for (long long k = pk - 1; k <= pk + 1; ++k) {
                        if (i < 0 || j < 0 || k < 0 || i >= static_cast<long long>(N) || j >= static_cast<long long>(N) || k >= static_cast<long long>(N))
                            continue;
                        const double w    = wx[i - pi + 1] * wy[j - pj + 1] * wz[k - pk + 1];
                        auto&        node = reference(index_t(i), index_t(j), index_t(k));
                        node.UP[c] += q * particle.v[c] * w;
                        node.UP_NP[c] += q * w;
                    }
        }
    }
    bool scattered = true;
    for (index_t n = 0; n < deposited.raw_size(); ++n)
        for (int c = 0; c < 3; ++c)
            scattered = scattered && same(deposited.raw_get(n).UP[c], reference.raw_get(n).UP[c])
                        && same(deposited.raw_get(n).UP_NP[c], reference.raw_get(n).UP_NP[c]);
    expect_true("compatible_quadratic.deposit_matches_27_nodes", scattered);
}

// Under CompatibleQuadratic a thread grid keeps its mass deposits as records,
// and ParticleMass::collect forms the 27 moments of each cell from them. The
// result must be the one a dense moment grid per thread gave, to the bit:
// each thread's sum from zero in the order deposited, then the thread sums
// added in thread order. dense() below is that former algorithm. Thread 0
// makes more deposits than one block holds, thread 3 makes none, the charges
// span six decades and some positions lie on cell faces. The ungrouped sum
// shows the set tells the two orders of addition apart.
void test_mass_moments_collect_matches_dense_thread_grids()
{
    using Moment    = std::array<double, 27>;
    constexpr int N = 5;
    const double  h = .7;
    reset_test_config(h, 1e-9);
    PIC::Config::parameters().scatter_alg = PIC::ScatterAlg::CompatibleQuadratic;

    struct Deposit
    {
        int       thread;
        DblVector r;
        double    q;
    };
    std::mt19937_64                        rng(20261025);
    std::uniform_real_distribution<double> unit(0., 1.);
    std::uniform_int_distribution<int>     which_cell(0, N - 1);
    const auto                             make = [&](int count) {
        std::vector<Deposit> list;
        for (int n = 0; n < count; ++n) {
            const auto coordinate = [&] { return (which_cell(rng) + (n % 8 == 0 ? 0. : .999 * unit(rng))) * h; };
            const DblVector r(coordinate(), coordinate(), coordinate());
            list.push_back({n % 2 == 0 ? 0 : n % 4 == 1 ? 1 : 2, r, std::pow(10., 6 * unit(rng) - 3)});
        }
        return list;
    };
    // The former ParticleMass::deposit, into one thread's dense moment grid.
    const auto add = [&](Moment& m, const Deposit& d) {
        double    x = d.r.x / h, y = d.r.y / h, z = d.r.z / h;
        const int i = int(std::floor(x)), j = int(std::floor(y)), k = int(std::floor(z));
        x -= i;
        y -= j;
        z -= k;
        const double bx[3] = {(1 - x) * (1 - x), 2 * x * (1 - x), x * x};
        const double by[3] = {(1 - y) * (1 - y), 2 * y * (1 - y), y * y};
        const double bz[3] = {(1 - z) * (1 - z), 2 * z * (1 - z), z * z};
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                for (int c = 0; c < 3; ++c)
                    m[(a * 3 + b) * 3 + c] += d.q * bx[a] * by[b] * bz[c];
    };
    const auto cell_of = [&](const Deposit& d) {
        return (size_t(std::floor(d.r.x / h)) * N + size_t(std::floor(d.r.y / h))) * N + size_t(std::floor(d.r.z / h));
    };
    const size_t cells = size_t(N) * N * N;
    const auto   dense = [&](const std::vector<Deposit>& list) {
        std::vector<std::vector<Moment>> thread(4, std::vector<Moment>(cells, Moment{}));
        for (const Deposit& d : list)
            add(thread[d.thread][cell_of(d)], d);
        std::vector<Moment> sum(cells, Moment{});
        for (size_t n = 0; n < cells; ++n)
            for (const auto& t : thread)
                for (int r = 0; r < 27; ++r)
                    sum[n][r] += t[n][r];
        return sum;
    };
    const auto ungrouped = [&](const std::vector<Deposit>& list) {
        std::vector<Moment> sum(cells, Moment{});
        for (int t = 0; t < 4; ++t)
            for (const Deposit& d : list)
                if (d.thread == t)
                    add(sum[cell_of(d)], d);
        return sum;
    };
    const auto same_bits = [](const std::vector<Moment>& a, const std::vector<Moment>& b) {
        return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(Moment)) == 0;
    };

    Grid                          grid(N, N, N, h);
    std::vector<PIC::DensityGrid> threads(4, PIC::DensityGrid(N, N, N, h));
    const auto                    pass = [&](const std::vector<Deposit>& list) {
        PIC::ParticleMass::reset(threads);
        for (const Deposit& d : list)
            PIC::ParticleMass::deposit(threads[d.thread], d.r, d.q);
    };

    const std::vector<Deposit> first = make(140000);
    pass(first);
    PIC::ParticleMass::collect(grid, threads);
    expect_true("mass_collect.thread_0_fills_two_blocks", threads[0].particle_mass->deposits.size() >= 2);
    expect_true("mass_collect.matches_dense_thread_grids", same_bits(grid.particle_mass->moments, dense(first)));
    expect_true("mass_collect.order_of_addition_is_visible", !same_bits(dense(first), ungrouped(first)));

    // A new pass forgets the previous one; refused deposits leave no trace.
    const std::vector<Deposit> second = make(3000);
    pass(second);
    bool negative = false, outside = false;
    try {
        PIC::ParticleMass::deposit(threads[1], DblVector(h, h, h), -1.);
    } catch (const std::domain_error&) {
        negative = true;
    }
    try {
        PIC::ParticleMass::deposit(threads[1], DblVector(N * h + .5 * h, h, h), 1.);
    } catch (const std::runtime_error&) {
        outside = true;
    }
    expect_true("mass_collect.negative_charge_throws", negative);
    expect_true("mass_collect.outside_throws", outside);
    PIC::ParticleMass::collect(grid, threads);
    expect_true("mass_collect.next_pass_matches_dense", same_bits(grid.particle_mass->moments, dense(second)));

    // A deposit that found no block stops the collection: the trial pass
    // swallows the exception, and the moments would be short of it.
    std::vector<PIC::DensityGrid> orphan(1, PIC::DensityGrid(N, N, N, h));
    orphan[0].particle_mass.emplace();
    bool unpooled = false, refused = false;
    try {
        PIC::ParticleMass::deposit(orphan[0], DblVector(h, h, h), 1.);
    } catch (const std::logic_error&) {
        unpooled = true;
    }
    try {
        PIC::ParticleMass::collect(grid, orphan);
    } catch (const std::runtime_error&) {
        refused = true;
    }
    expect_true("mass_collect.deposit_without_block_throws", unpooled);
    expect_true("mass_collect.lost_deposit_stops_collect", refused);
}

// The parameter dump writes two significant digits, by the rule of
// print_mpi.number (tests/print_mpi_number_tests.lua holds the same cases).
// The first case is eta_stability_ceiling_s, which the closure summary used to
// write to 17 digits.
void test_format_number_keeps_two_significant_digits()
{
    const std::pair<double, const char*> cases[] = {
        {2.0833846262809823e-12, "2.1e-12"}, // eta_stability_ceiling_s
        {136005057956.34, "1.4e+11"},        {2181203.4464052, "2.2e+06"},
        {2.2771076744392, "2.3e+00"},        {3.4798949760083e-09, "3.5e-09"},
        {-4.359329057688, "-4.4e+00"},       {1234.0, "1.2e+03"},
        {1e-9, "1.0e-09"},                   {2e6, "2.0e+06"},
        {15.0, "15"},                        {1.0, "1"},
        {0.5, "0.5"},                        {100.0, "100"},
        {0.0, "0"},                          {1500.0, "1500"},
        {0.001, "0.001"},
    };
    for (const auto& [value, expected] : cases) {
        const std::string text = format_number(value);
        expect_true(fmt::format("format_number.{:.17g}_is_{}_got_{}", value, expected, text), text == expected);
    }
    const double pi           = PIC::Constants::pi();
    bool         short_enough = true;
    for (const double value : {pi * 1e15, -pi * 1e-15, 123456.789, 0.00012345, 999999.9, 1.0 / 3.0, -1.23e-100})
        short_enough = short_enough && format_number(value).size() <= 9;
    expect_true("format_number.at_most_nine_characters", short_enough);
}

// The checkpoint fingerprint is taken from the parameter dump, which rounds to
// two significant digits; the fingerprint itself must not. h = 1.01 and
// h = 1.04 both print as 1.0e+00, and a run made with one must still refuse a
// resume with the other.
void test_checkpoint_fingerprint_keeps_full_precision()
{
    PIC::Config::Parameters&      params = PIC::Config::parameters();
    const PIC::Config::Parameters saved  = params;
    params.h                             = 1.01;
    const std::string first              = PIC::Checkpoint::configuration_fingerprint();
    params.h                             = 1.04;
    const std::string second             = PIC::Checkpoint::configuration_fingerprint();
    params                               = saved;

    expect_true("fingerprint.dump_prints_both_h_alike", format_number(1.01) == format_number(1.04));
    expect_true("fingerprint.tells_h_apart_beyond_two_digits", first != second);
    expect_true("fingerprint.full_precision_ends_with_it", format_number(1.01) == "1.0e+00");
}

// The parameter dump as the console shows it: every line under the two-space
// indent of its blocks, the "=" signs of the closure contract in one column,
// and no constants, which only opic_config.txt records.
void test_parameter_dump_layout()
{
    std::ostringstream dump;
    PIC::Config::to_stream(dump);
    const std::string text = dump.str();

    std::istringstream lines(text);
    bool               indented      = true;
    bool               in_contract   = false;
    bool               eq_aligned    = true;
    std::size_t        eq_column     = std::string::npos;
    std::size_t        contract_rows = 0;
    for (std::string line; std::getline(lines, line);) {
        indented = indented && (line.empty() || line.rfind("  ", 0) == 0);
        if (line == "  Resolved closure contract") {
            in_contract = true;
            continue;
        }
        if (!in_contract || line.rfind("  ---", 0) == 0)
            continue;
        const std::size_t eq = line.find(" = ");
        if (eq_column == std::string::npos)
            eq_column = eq;
        eq_aligned = eq_aligned && eq != std::string::npos && eq == eq_column;
        ++contract_rows;
    }
    expect_true("parameter_dump.every_line_indented", indented);
    expect_true("parameter_dump.contract_present", contract_rows > 10);
    expect_true("parameter_dump.contract_equals_aligned", eq_aligned);
    expect_true("parameter_dump.no_constants_on_console", text.find("c/4pi/e") == std::string::npos);

    std::ostringstream constants;
    PIC::Config::constants_to_stream(constants);
    expect_true("parameter_dump.constants_for_the_file", constants.str().find("c/4pi/e") != std::string::npos);
}

// Counter-test to a proposed linear instability: k perpendicular to B0 has
// omega_Hall = 0. Test the actual Ohm/midpoint/Faraday calls, with frozen,
// uniform ion moments. This does NOT test a moving, nonuniform cavity wall.
// The diagonal and axis have exactly the same physical |k| and grid spacing.
// Their periods need not fit the box: measure only the central patch, farther
// than the finite stencil can propagate in the four complete driver steps.
void test_standard_pair_perpendicular_diagonal_mode()
{
    constexpr index_t nx = 98, nz = 6;
    constexpr int steps = 4;
    const double h = 1.0, B0 = 100.0, n0 = 1.0e14, amplitude = 1.0e-6 * B0;
    const double k = 2.0 * PIC::Constants::pi() / (16.0 * h);
    const double hall_diffusivity = PIC::Constants::c() * B0
        / (4.0 * PIC::Constants::pi() * PIC::Constants::e() * n0);
    const double tau = 0.02 * h * h / hall_diffusivity;
    for (PIC::OhmLaw law : {PIC::OhmLaw::Standard, PIC::OhmLaw::Pair}) {
        for (bool diagonal : {false, true}) {
            reset_test_config(h, tau);
            auto& params = PIC::Config::parameters();
            params.ohm_law = law;
            params.scatter_alg = PIC::ScatterAlg::Standard; // CIC for BOTH operators
            params.cold_electrons_enabled = true;
            params.resistivity = 0.0;
            params.isotropic_curl_enabled = false;
            params.ohm_face_B_isotropic_enabled = false;
            params.curl_grid_filter_strength = 0.0;
            params.field_time_integrator = PIC::FieldTimeIntegrator::MidpointPredictorCorrector;
            const double kx = diagonal ? k / std::sqrt(2.0) : k;
            const double ky = diagonal ? k / std::sqrt(2.0) : 0.0;
            // Transverse polarization in the DISCRETE divergence-free subspace.
            const double Kx = 2.0 * std::sin(kx * h / 2.0) / h;
            const double Ky = 2.0 * std::sin(ky * h / 2.0) / h;
            const double Kn = std::sqrt(Kx*Kx + Ky*Ky);
            const auto seed = [&](index_t i, index_t j) {
                const double x = (static_cast<double>(i) - 49.0) * h;
                const double y = (static_cast<double>(j) - 49.0) * h;
                return DblVector(-amplitude * Ky/Kn * std::cos(kx*(x+0.5*h)+ky*y),
                                  amplitude * Kx/Kn * std::cos(kx*x+ky*(y+0.5*h)),
                                  amplitude * std::sin(kx*x+ky*y));
            };
            Grid grid(nx, nx, nz, h);
            for (index_t i=0; i<nx; ++i)
                for (index_t j=0; j<nx; ++j)
                    for (index_t z=0; z<nz; ++z) {
                        Cell& cell = grid(i,j,z);
                        cell.NP = n0;
                        cell.UP_NP = DblVector(n0*h*h*h, n0*h*h*h, n0*h*h*h);
                        cell.UP = DblVector(0.0,0.0,0.0);
                        cell.Te = cell.eta = 0.0;
                        cell.B = seed(i,j) + DblVector(0.0,0.0,B0);
                    }
            PIC::SolverWorkspace ws;
            const auto sync = [&](PIC::FieldStage stage) { sync_periodic_test_stage(grid, stage); };
            const auto push_field = [&]() {
                PIC::calc_electrons_velocity(grid, params, ws);
                sync(PIC::FieldStage::ElectronVelocity);
                PIC::calc_electric_field(grid, params, ws, 0.0);
                sync(PIC::FieldStage::ElectricField);
            };
            push_field();
            for (int step=0; step<steps; ++step) {
                PIC::advance_magnetic_field_piece(grid, params, ws, 1.0, 0.5*tau, sync);
                push_field(); // same opening-half / push-field / closing-half sequence as driver
                PIC::advance_magnetic_field_piece(grid, params, ws, 1.0, 0.5*tau, sync);
            }
            double before2=0.0, after2=0.0, change2=0.0;
            for (index_t i=44; i<=53; ++i)
                for (index_t j=44; j<=53; ++j) {
                    const auto initial = seed(i,j);
                    const auto final = grid(i,j,2).B - DblVector(0.0,0.0,B0);
                    for (int a=0; a<3; ++a) {
                        before2 += initial[a]*initial[a];
                        after2 += final[a]*final[a];
                        change2 += (final[a]-initial[a])*(final[a]-initial[a]);
                    }
                }
            const std::string tag = std::string("perpendicular.")
                + (law == PIC::OhmLaw::Standard ? "standard." : "pair.")
                + (diagonal ? "diagonal" : "axis");
            report_measured(tag + ".amplitude_N_over_0", std::sqrt(after2/before2),
                            "linear perpendicular Hall limit", 1.0);
            // Retain nonlinear O(amplitude/B0) effects and rounding tolerance;
            // do not assert an unphysical Standard-only growing Hall eigenmode.
            expect_near(tag + ".stationary_to_linear_order", std::sqrt(change2/before2), 0.0, 2.0e-5);
        }
    }
}

// Isolate the convective term by supplying UE=UP directly to the production
// Ohm call. A constant flow and Bz wave give a TWO-cell central derivative
// only after B's face average and Faraday are composed; Faraday itself is Yee.
void test_standard_convective_two_cell_symbol()
{
    const double h=1.0, tau=1.0e-9, B0=100.0, b=1.0, speed=1.0e5;
    for (bool diagonal : {false, true}) {
        reset_test_config(h,tau);
        auto& params=PIC::Config::parameters();
        params.cold_electrons_enabled=true;
        params.ohm_law=PIC::OhmLaw::Standard;
        const double k=PIC::Constants::pi()/h;
        const double kx=diagonal ? k/std::sqrt(2.0) : k;
        const double ky=diagonal ? k/std::sqrt(2.0) : 0.0;
        const double ux=speed*kx/k, uy=speed*ky/k;
        Grid grid(12,12,6,h);
        for (index_t i=0;i<12;++i)
            for (index_t j=0;j<12;++j)
                for (index_t z=0;z<6;++z) {
                    auto& cell=grid(i,j,z);
                    cell.NP=1.0e14;
                    cell.UP=cell.UE=DblVector(ux,uy,0.0);
                    cell.B=DblVector(0.0,0.0,B0+b*std::cos(kx*i*h+ky*j*h));
                }
        PIC::SolverWorkspace ws;
        PIC::calc_electric_field(grid,params,ws,0.0);
        PIC::calc_magnetic_field_half_time(grid,params,ws);
        double largest=0.0;
        for (index_t i=4;i<=7;++i)
            for (index_t j=4;j<=7;++j) {
                const double phase=kx*i*h+ky*j*h;
                const double initial=B0+b*std::cos(phase);
                const double delta=(grid(i,j,2).B.z-initial)/(0.5*tau);
                const double expected=b*(ux*std::sin(kx*h)+uy*std::sin(ky*h))/h*std::sin(phase);
                expect_near("standard.convective.central_symbol",delta/(b*speed/h),
                            expected/(b*speed/h),1.0e-8);
                largest=std::max(largest,std::abs(delta)/(b*speed/h));
            }
        if (diagonal) expect_true("standard.convective.diagonal_is_transported",largest>0.1);
        else expect_near("standard.convective.axis_Nyquist_is_stationary",largest,0.0,1.0e-8);
    }
}

// Exact native midpoint states from Q55, not manufactured radial profiles.
// Replay the accepted corrector through production Ampere -> Ohm -> Faraday,
// then remove each velocity contribution at the SAME B/n/UP. No particles
// are advanced and no predictor is repeated: the saved midpoint is the input.
// This identifies the immediate source of local growth, not the earlier
// feedback which formed the ion flow or the difference from a Pair trajectory.
void test_standard_native_hotspot_terms()
{
    const auto path = std::filesystem::path(OPENPIC_TEST_SOURCE_DIR)
                      / "tests/fixtures/standard_hotspot_q55.txt";
    std::ifstream input(path);
    std::string magic;
    int cases=0, n=0;
    double h=0.0, tau=0.0, Bscale=0.0, Escale=0.0;
    if (!(input >> magic >> cases >> n >> h >> tau >> Bscale >> Escale)
        || magic != "OPENPIC_STANDARD_HOTSPOT_V1" || cases != 4 || n != 7
        || !(h>0 && tau>0 && Bscale>0 && Escale>0))
        throw std::runtime_error("Missing or invalid native Standard hotspot fixture: " + path.string());
    const auto slot=[&](int i,int j,int k) { return (i*n+j)*n+k; };
    const auto vec=[](const std::array<double,20>& row,int first) {
        return DblVector(row[first],row[first+1],row[first+2]);
    };
    const auto dot=[](const DblVector& a,const DblVector& b) {
        return a.x*b.x+a.y*b.y+a.z*b.z;
    };
    const auto norm=[&](const DblVector& a) { return std::sqrt(dot(a,a)); };
    for (int sample=0;sample<cases;++sample) {
        int step=0,piece=0,x=0,y=0,z=0;
        if (!(input >> step >> piece >> x >> y >> z))
            throw std::runtime_error("Truncated native hotspot case header");
        std::vector<std::array<double,20>> data(n*n*n);
        for (auto& row:data)
            for (double& value:row)
                if (!(input>>value) || !std::isfinite(value))
                    throw std::runtime_error("Truncated/nonfinite native hotspot fixture");
        const std::string tag="native_hotspot.step"+std::to_string(step)+".piece"+std::to_string(piece);
        const auto& center=data[slot(3,3,3)];
        const auto before=vec(center,7), recorded_after=vec(center,10);
        // mode 0: all terms; mode 1: convection only; mode 2: Hall only.
        const auto advance=[&](int mode) {
            reset_test_config(h,tau);
            auto& params=PIC::Config::parameters();
            params.ohm_law=PIC::OhmLaw::Standard;
            params.scatter_alg=PIC::ScatterAlg::Standard;
            params.cold_electrons_enabled=true;
            params.resistivity=0.0;
            params.isotropic_curl_enabled=false;
            params.ohm_face_B_isotropic_enabled=false;
            params.curl_grid_filter_strength=0.0;
            Grid grid(n,n,n,h);
            for (int i=0;i<n;++i)
                for (int j=0;j<n;++j)
                    for (int k=0;k<n;++k) {
                        const auto& row=data[slot(i,j,k)];
                        auto& cell=grid(i,j,k);
                        cell.NP=row[0];
                        cell.UP=mode==2 ? DblVector(0,0,0) : vec(row,1);
                        cell.B=vec(row,4);
                        cell.Te=cell.eta=0.0;
                        cell.set_solid(row[19]!=0.0); // same held-face predicate, no particle motion
                        if (mode==1) cell.UE=cell.UP;
                    }
            PIC::SolverWorkspace ws;
            if (mode!=1) PIC::calc_electrons_velocity(grid,params,ws);
            PIC::calc_electric_field(grid,params,ws,0.0);
            if (mode==0) {
                expect_vector_near(tag+".native_UE",grid(3,3,3).UE,vec(center,13),1.0e-6,1.0e-11);
                // These faces include every E value used by the central curl.
                for (int i=2;i<=4;++i)
                    for (int j=2;j<=4;++j)
                        for (int k=2;k<=4;++k)
                            expect_vector_near(tag+".native_E",grid(i,j,k).E,
                                               vec(data[slot(i,j,k)],16),2.0e-11*Escale);
            }
            // The production corrector restores B at the beginning of the
            // piece, retaining E evaluated on the predicted midpoint B.
            for (int i=0;i<n;++i)
                for (int j=0;j<n;++j)
                    for (int k=0;k<n;++k)
                        grid(i,j,k).B=vec(data[slot(i,j,k)],7);
            PIC::calc_magnetic_field_half_time(grid,params,ws);
            return grid(3,3,3).B;
        };
        const auto full=advance(0), flow=advance(1), hall=advance(2);
        expect_vector_near(tag+".native_corrector_B",full,recorded_after,2.0e-11*Bscale);
        expect_vector_near(tag+".vector_terms_close",(flow-before)+(hall-before),full-before,2.0e-11*Bscale);
        const double gain=norm(full)-norm(before);
        const auto direction=(full+before)/(norm(full)+norm(before));
        const double flow_gain=dot(direction,flow-before), hall_gain=dot(direction,hall-before);
        expect_near(tag+".amplitude_terms_close",flow_gain+hall_gain,gain,2.0e-11*Bscale);
        expect_true(tag+".native_peak_grows",gain>0.0);
        expect_true(tag+".flow_provides_over_90_percent",flow_gain>0.9*gain);
        expect_true(tag+".Hall_is_under_10_percent",std::abs(hall_gain)<0.1*gain);
        expect_true(tag+".removing_flow_removes_most_growth",norm(hall)-norm(before)<0.1*gain);
        expect_true(tag+".removing_Hall_retains_growth",norm(flow)-norm(before)>0.9*gain);
        report_measured(tag+".delta_absB_G",gain,"recorded native gain",norm(recorded_after)-norm(before));
        report_measured(tag+".ion_flow_fraction",flow_gain/gain,"Hall fraction",hall_gain/gain);
    }
    std::string trailing;
    if (input>>trailing) throw std::runtime_error("Unexpected data after native hotspot fixture");
}

// Uniform-flow Fourier symbols of BOTH production operators. In particular,
// the axial Nyquist null is shared by Pair; it cannot alone distinguish it
// from Standard. High density suppresses Hall without replacing an Ohm call.
void test_standard_pair_convective_symbols()
{
    const double h=1.0,tau=1.e-9,B0=100.0,b=1.0,speed=1.e5,n0=1.e30;
    for(auto law : {PIC::OhmLaw::Standard,PIC::OhmLaw::Pair}) {
        for(bool diagonal : {false,true}) {
            reset_test_config(h,tau);
            auto& p=PIC::Config::parameters(); p.ohm_law=law; p.cold_electrons_enabled=true;
            const double k=PIC::Constants::pi()/h, kx=diagonal?k/std::sqrt(2.):k, ky=diagonal?k/std::sqrt(2.):0.;
            const double ux=speed*kx/k,uy=speed*ky/k;
            Grid grid(12,12,6,h);
            for(index_t i=0;i<12;++i) for(index_t j=0;j<12;++j) for(index_t z=0;z<6;++z) {
                auto& c=grid(i,j,z); c.NP=n0; c.UP_NP=DblVector(n0,n0,n0)*(h*h*h);
                c.UP=DblVector(ux,uy,0); c.B=DblVector(0,0,B0+b*std::cos(kx*i*h+ky*j*h));
                c.Te=c.eta=0;
            }
            PIC::SolverWorkspace ws;
            PIC::calc_electrons_velocity(grid,p,ws);
            PIC::calc_electric_field(grid,p,ws,0.0);
            PIC::calc_magnetic_field_half_time(grid,p,ws);
            const double mx=law==PIC::OhmLaw::Pair ? (3+std::cos(ky*h))/4 : 1;
            const double my=law==PIC::OhmLaw::Pair ? (3+std::cos(kx*h))/4 : 1;
            const double omega=(ux*std::sin(kx*h)*mx+uy*std::sin(ky*h)*my)/h;
            double largest=0;
            const std::string tag=std::string("convective_symbol.")+(law==PIC::OhmLaw::Standard?"standard.":"pair.")
                                 +(diagonal?"diagonal":"axis");
            for(index_t i=4;i<=7;++i) for(index_t j=4;j<=7;++j) {
                const double phase=kx*i*h+ky*j*h;
                const double got=(grid(i,j,2).B.z-B0-b*std::cos(phase))/(0.5*tau*b*speed/h);
                expect_near(tag+".matches_symbol",got,omega*h/speed*std::sin(phase),1.e-8);
                largest=std::max(largest,std::abs(got));
            }
            report_measured(tag+".max_normalized_rhs",largest,"axial Nyquist null",0.0);
            if(diagonal) expect_true(tag+".nonzero_transport",largest>0.1);
            else expect_near(tag+".shared_Nyquist_null",largest,0.0,1.e-8);
        }
    }
}

// The axial option reads B_m in the pair coefficient as 1/6, 2/3, 1/6 along
// its own axis m. Its contract is an identity: E with the option on equals E
// with the option off on a field whose every B_m is pre-weighted the same way.
// Hall and the electron drift are suppressed by the density (1e30), so only the
// pair coefficient reads B. The isotropy itself follows from the symbol
// (docs/paper/check_pair2_3d_error.py); this test fixes the stencil in code.
void test_pair_axial_isotropy_stencil()
{
    const double h=1.0,tau=1.e-9,n0=1.e30;
    const index_t n=9;
    std::mt19937 rng(20261211);
    std::uniform_real_distribution<double> unit(-1.0,1.0);
    std::vector<DblVector> field(n*n*n),flow(n*n*n);
    for(auto& v : field) v=DblVector(100+unit(rng),100+unit(rng),100+unit(rng));
    for(auto& v : flow) v=DblVector(1.e5*unit(rng),1.e5*unit(rng),1.e5*unit(rng));
    const auto at=[&](index_t i,index_t j,index_t z){return (i*n+j)*n+z;};
    const auto run=[&](bool axial,bool preweighted) {
        reset_test_config(h,tau);
        auto& p=PIC::Config::parameters();
        p.ohm_law=PIC::OhmLaw::Pair; p.cold_electrons_enabled=true;
        p.ohm_pair_axial_isotropy=axial;
        Grid grid(n,n,n,h);
        for(index_t i=0;i<n;++i) for(index_t j=0;j<n;++j) for(index_t z=0;z<n;++z) {
            auto& c=grid(i,j,z); c.NP=n0; c.UP_NP=DblVector(n0,n0,n0)*(h*h*h);
            c.UP=flow[at(i,j,z)]; c.B=field[at(i,j,z)]; c.Te=c.eta=0;
            if(!preweighted) continue;
            const index_t idx[3]={i,j,z};
            for(int m=0;m<3;++m) {
                if(idx[m]==0||idx[m]==n-1) continue;
                const index_t lo=at(i-(m==0),j-(m==1),z-(m==2)),hi=at(i+(m==0),j+(m==1),z+(m==2));
                c.B[m]=(2.0/3.0)*field[at(i,j,z)][m]+(1.0/6.0)*(field[lo][m]+field[hi][m]);
            }
        }
        PIC::SolverWorkspace ws;
        PIC::calc_electrons_velocity(grid,p,ws);
        PIC::calc_electric_field(grid,p,ws,0.0);
        std::vector<DblVector> e(n*n*n);
        for(index_t i=0;i<n;++i) for(index_t j=0;j<n;++j) for(index_t z=0;z<n;++z) e[at(i,j,z)]=grid(i,j,z).E;
        return e;
    };
    const auto plain=run(false,false),axial=run(true,false),reference=run(false,true);
    double scale=0,mismatch=0,change=0;
    for(index_t i=2;i<n-2;++i) for(index_t j=2;j<n-2;++j) for(index_t z=2;z<n-2;++z)
        for(int m=0;m<3;++m) {
            const auto c=at(i,j,z);
            scale=std::max(scale,std::abs(reference[c][m]));
            mismatch=std::max(mismatch,std::abs(axial[c][m]-reference[c][m]));
            change=std::max(change,std::abs(axial[c][m]-plain[c][m]));
        }
    expect_true("pair_axial_isotropy.field_is_nonzero",scale>0);
    expect_near("pair_axial_isotropy.equals_preweighted_field",mismatch/scale,0.0,1.e-12);
    expect_true("pair_axial_isotropy.changes_the_field",change/scale>1.e-4);

    const auto refused=[&](auto&& spoil) {
        reset_test_config(h,tau);
        PIC::Config::Parameters bad=PIC::Config::parameters();
        bad.ohm_law=PIC::OhmLaw::Pair; bad.ohm_pair_axial_isotropy=true;
        spoil(bad);
        try { PIC::validate_ohm_edge_adjoint_parameters(bad); }
        catch(const std::exception&) { return true; }
        return false;
    };
    expect_true("pair_axial_isotropy.pair_order2_passes",!refused([](PIC::Config::Parameters&){}));
    expect_true("pair_axial_isotropy.standard_is_refused",
                refused([](PIC::Config::Parameters& q){q.ohm_law=PIC::OhmLaw::Standard;}));
}

// Prescribed radial transport, with an independent characteristic solution.
// This is an induction audit, not a particle/cavity simulation. Uniform face
// and cell densities make the two operators consume exactly the same moments.
// Very large n suppresses Hall to rounding; no filter or modified curl is used.
// u_r = a*r/(1+(r/R)^4). The continuum field stays rotationally symmetric:
// log(r/r0)+(r^4-r0^4)/(4 R^4)=a*t, B/B0=(r0/r)^2*(1+s)/(1+s0).
void test_standard_pair_radial_transport_audit()
{
    const double R=8.0, a=1.0e6, B0=100.0, density=1.0e30, end_at=8.0;
    const auto exact=[&](double x,double y,double time) {
        const double s=std::pow(std::hypot(x,y)/R,4), at=a*time;
        double lo=-at, hi=0.0;
        for(int it=0;it<52;++it) {
            const double v=0.5*(lo+hi);
            if(v+0.25*s*std::expm1(4*v)+at>0.0) hi=v; else lo=v;
        }
        const double v=0.5*(lo+hi);
        return B0*std::exp(2*v)*(1+s)/(1+s*std::exp(4*v));
    };
    const auto velocity=[&](double x,double y) {
        return DblVector(x,y,0)*(a/(1+std::pow(std::hypot(x,y)/R,4)));
    };
    // A refinement control is essential: the physical compression itself
    // increases B, and an angular imprint is not by itself an instability.
    std::array<std::vector<double>,2> coarse_fields;
    // h, half-width of the physical box, extra timestep factor.
    // The larger box checks boundary contamination; dt/2 separates temporal
    // error from spatial refinement. Neither control changes the ion flow.
    // The first run's L=32 -> 48 control failed for Pair (4.64e-4 B0
    // in the unchanged +/-28 square). Move both boundaries farther away;
    // retain that square and the 1e-5 threshold, and print the worst location.
    // Do not infer a passed control from agreement of two shell averages.
    const double base_half_width=48.0, control_half_width=64.0;
    const std::array<std::array<double,3>,4> controls={{{1.,base_half_width,1.},{1.,control_half_width,1.},
                                                     {1.,base_half_width,0.5},{0.5,base_half_width,1.}}};
    for(const auto& control : controls) {
        const double h=control[0],half_width=control[1],dt_factor=control[2];
        const double tau=0.04*h*dt_factor/a;
        const int steps=static_cast<int>(std::lround(end_at/(a*tau)));
        const index_t n=static_cast<index_t>(std::lround(2*half_width/h))+3, nz=6;
        const double center=0.5*static_cast<double>(n-1);
        for(auto law : {PIC::OhmLaw::Standard,PIC::OhmLaw::Pair}) {
            reset_test_config(h,tau);
            auto& p=PIC::Config::parameters();
            p.ohm_law=law;
            p.scatter_alg=PIC::ScatterAlg::Standard;
            p.cold_electrons_enabled=true;
            p.resistivity=0.0;
            p.isotropic_curl_enabled=false;
            p.ohm_face_B_isotropic_enabled=false;
            p.curl_grid_filter_strength=0.0;
            p.field_time_integrator=PIC::FieldTimeIntegrator::MidpointPredictorCorrector;
            Grid grid(n,n,nz,h);
            for(index_t i=0;i<n;++i) for(index_t j=0;j<n;++j) for(index_t k=0;k<nz;++k) {
                auto& c=grid(i,j,k);
                const double x=(static_cast<double>(i)-center)*h, y=(static_cast<double>(j)-center)*h;
                c.NP=density;
                c.UP_NP=DblVector(density*h*h*h,density*h*h*h,density*h*h*h);
                c.UP=DblVector(velocity(x,y+0.5*h).x,velocity(x+0.5*h,y).y,0.0);
                c.B=DblVector(0,0,B0);
                c.Te=c.eta=0.0;
            }
            PIC::SolverWorkspace ws;
            double piece_time=0.0, boundary_time=0.0;
            int magnetic_syncs=0;
            const auto sync=[&](PIC::FieldStage stage) {
                if(stage==PIC::FieldStage::MagneticField) {
                    ++magnetic_syncs;
                    boundary_time=piece_time+(magnetic_syncs==1 ? 0.25 : 0.5)*tau;
                }
                for(index_t i=0;i<n;++i) for(index_t j=0;j<n;++j) {
                    // z is exactly homogeneous; copy only the synchronized field.
                    for(index_t k : {index_t(0),index_t(nz-1)}) {
                        const auto& source=grid(i,j,k==0 ? nz-2 : 1);
                        auto& c=grid(i,j,k);
                        if(stage==PIC::FieldStage::MagneticField) c.B=source.B;
                        if(stage==PIC::FieldStage::ElectronVelocity) c.UE=source.UE;
                        if(stage==PIC::FieldStage::ElectricField) c.E=source.E;
                    }
                    if(i!=0 && j!=0 && i+1!=n && j+1!=n) continue;
                    const double x=(static_cast<double>(i)-center)*h, y=(static_cast<double>(j)-center)*h;
                    const double bz=exact(x,y,boundary_time);
                    const auto ux=velocity(x,y+0.5*h), uy=velocity(x+0.5*h,y);
                    const DblVector electric(-ux.y*exact(x,y+0.5*h,boundary_time)/PIC::Constants::c(),
                                              uy.x*exact(x+0.5*h,y,boundary_time)/PIC::Constants::c(),0.0);
                    for(index_t k=0;k<nz;++k) {
                        auto& c=grid(i,j,k);
                        if(stage==PIC::FieldStage::MagneticField) c.B=DblVector(0,0,bz);
                        if(stage==PIC::FieldStage::ElectronVelocity) c.UE=c.UP;
                        if(stage==PIC::FieldStage::ElectricField) c.E=electric;
                    }
                }
            };
            const auto field=[&]() {
                PIC::calc_electrons_velocity(grid,p,ws);
                sync(PIC::FieldStage::ElectronVelocity);
                PIC::calc_electric_field(grid,p,ws,0.0);
                sync(PIC::FieldStage::ElectricField);
            };
            field();
            for(int step=0;step<steps;++step) {
                piece_time=step*tau; magnetic_syncs=0;
                PIC::advance_magnetic_field_piece(grid,p,ws,1.0,0.5*tau,sync);
                field();
                piece_time=(step+0.5)*tau; magnetic_syncs=0;
                PIC::advance_magnetic_field_piece(grid,p,ws,1.0,0.5*tau,sync);
            }
            double rms=0.0, maximum=0.0, exact_maximum=0.0, min_b=B0;
            double count=0.0;
            // Remove an arbitrary radial mean before fitting cos(4 phi).
            // Otherwise unequal radii sampled by the grid can imitate m=4.
            // N, sum(e), sum(c4), sum(c4^2), sum(e*c4), axis e/N, diagonal e/N.
            std::map<int,std::array<double,9>> rings;
            for(index_t i=2;i+2<n;++i) for(index_t j=2;j+2<n;++j) {
                const double x=(static_cast<double>(i)-center)*h,y=(static_cast<double>(j)-center)*h;
                const double r=std::hypot(x,y);
                if(r>28.0) continue;
                const double got=grid(i,j,2).B.z, want=exact(x,y,steps*tau);
                expect_true("radial_transport.finite",std::isfinite(got));
                maximum=std::max(maximum,got); exact_maximum=std::max(exact_maximum,want); min_b=std::min(min_b,got);
                // Compare with the exact value at EACH raw magnetic node.
                // The band and angular sectors are fixed before measurement.
                if(r<16.0 || r>22.0) continue;
                const double error=(got-want)/B0, c4=std::cos(4*std::atan2(y,x));
                rms+=error*error; count+=1;
                const int r2=static_cast<int>(std::lround((x*x+y*y)/(h*h)));
                auto& ring=rings[r2];
                ring[0]+=1; ring[1]+=error; ring[2]+=c4; ring[3]+=c4*c4; ring[4]+=error*c4;
                if(std::abs(c4)>=std::sqrt(0.5)) {
                    const int sector=c4<0 ? 1 : 0;
                    ring[5+2*sector]+=error; ring[6+2*sector]+=1;
                }
            }
            double cos4_numerator=0,cos4_denominator=0,axis_error=0,diagonal_error=0,paired_radii=0;
            for(const auto& entry:rings) {
                const auto& r=entry.second;
                cos4_numerator+=r[4]-r[1]*r[2]/r[0];
                cos4_denominator+=r[3]-r[2]*r[2]/r[0];
                if(r[6]>0 && r[8]>0) {
                    axis_error+=r[5]/r[6]; diagonal_error+=r[7]/r[8]; paired_radii+=1;
                }
            }
            const std::string tag=std::string("radial_transport.")+(law==PIC::OhmLaw::Standard ? "standard" : "pair")
                                  +".h"+std::to_string(h)+".L"+std::to_string(half_width)+".dt"+std::to_string(dt_factor);
            if(h==1.0) {
                auto& baseline=coarse_fields[law==PIC::OhmLaw::Standard ? 0 : 1];
                if(half_width==base_half_width && dt_factor==1.0) {
                    for(int x=-28;x<=28;++x) for(int y=-28;y<=28;++y)
                        baseline.push_back(grid(static_cast<index_t>(center+x),static_cast<index_t>(center+y),2).B.z);
                } else {
                    double difference=0.0, disk_difference=0.0, shell_difference=0.0;
                    int worst_x=0,worst_y=0;
                    size_t sample=0;
                    for(int x=-28;x<=28;++x) for(int y=-28;y<=28;++y) {
                        const double change=std::abs(grid(static_cast<index_t>(center+x),static_cast<index_t>(center+y),2).B.z-baseline[sample++]);
                        if(change>difference) { difference=change; worst_x=x; worst_y=y; }
                        const int radius2=x*x+y*y;
                        if(radius2<=28*28) disk_difference=std::max(disk_difference,change);
                        if(radius2>=16*16 && radius2<=22*22) shell_difference=std::max(shell_difference,change);
                    }
                    report_measured(tag+".change_from_coarse_over_B0",difference/B0,"unchanged physical input",0.0);
                    report_measured(tag+".disk_change_from_coarse_over_B0",disk_difference/B0,"same physical disk",0.0);
                    report_measured(tag+".shell_change_from_coarse_over_B0",shell_difference/B0,"same measurement shell",0.0);
                    std::cout << "  [audit] " << tag << ".largest_change_xy_cm: " << worst_x << ',' << worst_y << '\n';
                    if(half_width==control_half_width) expect_true(tag+".boundary_control",difference/B0<1.e-5);
                }
            }
            expect_true(tag+".measurement_populated",count>0 && paired_radii>0 && cos4_denominator>0);
            report_measured(tag+".max_B_over_B0",maximum/B0,"exact maximum on same nodes",exact_maximum/B0);
            report_measured(tag+".min_B_over_B0",min_b/B0,"continuum nonnegative lower bound",0.0);
            report_measured(tag+".shell_error_rms_over_B0",std::sqrt(rms/count),"continuum error",0.0);
            report_measured(tag+".axis_error_over_B0",axis_error/paired_radii,"diagonal error on same radii",diagonal_error/paired_radii);
            report_measured(tag+".error_cos4_coefficient_over_B0",cos4_numerator/cos4_denominator,
                            "rotationally symmetric exact field",0.0);
        }
    }
}

void run_test(const char* name, void (*test_fn)())
{
    try {
        test_fn();
    } catch (const std::exception& e) {
        std::cerr << "FAIL " << name << ": unhandled exception: " << e.what() << "\n";
        ++g_failures;
    } catch (...) {
        std::cerr << "FAIL " << name << ": unhandled non-standard exception\n";
        ++g_failures;
    }
}

} // namespace

int main(int argc, char** argv)
{
    // The one Lua state these checks share is the same static the engine binds,
    // but nothing here calls bind_to_lua(), so until this line the state had no
    // standard library at all: a snippet calling error() died on error() being
    // nil instead of on the failure it was written to provoke, and the callback
    // contract passed for the wrong reason. Granting the environment once, from
    // the engine's own list, is what makes a snippet in a check behave the way
    // the same snippet behaves in a case script.
    open_script_environment(get_lua_state());

    if (argc == 2 && std::string(argv[1]) == "--standard-radial") {
        run_test("standard_pair_convective_symbols",test_standard_pair_convective_symbols);
        run_test("standard_pair_radial_transport_audit",test_standard_pair_radial_transport_audit);
        std::cout << "standard-radial diagnostic failures: " << g_failures << '\n';
        return g_failures == 0 ? 0 : 1;
    }

    if (argc == 2 && std::string(argv[1]) == "--pair-axial") {
        run_test("pair_axial_isotropy_stencil",test_pair_axial_isotropy_stencil);
        std::cout << "pair-axial failures: " << g_failures << '\n';
        return g_failures == 0 ? 0 : 1;
    }

    if (argc == 2 && std::string(argv[1]) == "--standard-hotspot") {
        run_test("standard_native_hotspot_terms",test_standard_native_hotspot_terms);
        std::cout << "standard-hotspot failures: " << g_failures << '\n';
        return g_failures == 0 ? 0 : 1;
    }

    if (argc == 2 && std::string(argv[1]) == "--standard-diagonal") {
        run_test("standard_pair_perpendicular_diagonal_mode", test_standard_pair_perpendicular_diagonal_mode);
        run_test("standard_convective_two_cell_symbol", test_standard_convective_two_cell_symbol);
        std::cout << "standard-diagonal failures: " << g_failures << '\n';
        return g_failures == 0 ? 0 : 1;
    }

    run_test("standard_pair_perpendicular_diagonal_mode", test_standard_pair_perpendicular_diagonal_mode);
    run_test("standard_convective_two_cell_symbol", test_standard_convective_two_cell_symbol);
    run_test("standard_native_hotspot_terms",test_standard_native_hotspot_terms);
    run_test("pocketfft_c2c_roundtrip", test_pocketfft_c2c_roundtrip);
    run_test("fdtd_curl_dispersion_symbol", test_fdtd_curl_dispersion_symbol);
    run_test("pair_axial_isotropy_stencil", test_pair_axial_isotropy_stencil);
    run_test("Boris_uniform_e", test_Boris_uniform_e);
    run_test("Boris_uniform_b_preserves_speed", test_Boris_uniform_b_preserves_speed);
    run_test("cic_scatter_weight_sum", test_cic_scatter_weight_sum);
    run_test("ngp_staggered_gather_and_scatter", test_ngp_staggered_gather_and_scatter);
    run_test("tsc_staggered_gather_and_scatter", test_tsc_staggered_gather_and_scatter);
    run_test("deposited_density_carries_the_ion_charge", test_deposited_density_carries_the_ion_charge);
    run_test("pstd_plane_wave_Faraday_derivative", test_pstd_plane_wave_Faraday_derivative);
    run_test("pstd_holds_the_field_in_a_body", test_pstd_holds_the_field_in_a_body);
    run_test("whistler_limit_follows_the_curl", test_whistler_limit_follows_the_curl);
    run_test("config_refuses_the_isotropic_curl_under_pstd", test_config_refuses_the_isotropic_curl_under_pstd);
    run_test("field_time_integrator_configuration", test_field_time_integrator_configuration);
    run_test("hyper_energy_lua_is_read_only", test_hyper_energy_lua_is_read_only);
    run_test("removed_ohm_laws_are_refused", test_removed_ohm_laws_are_refused);
    run_test("config_refuses_a_slice_index_outside_the_interior",
             test_config_refuses_a_slice_index_outside_the_interior);
    run_test("dump_species_reference_follows_the_declared_species",
             test_dump_species_reference_follows_the_declared_species);
    run_test("Faraday_div_curl_free", test_Faraday_div_curl_free);
    run_test("curl_grid_filter_grid_mode", test_curl_grid_filter_grid_mode);
    run_test("field_subcycling", test_field_subcycling);
    run_test("resistivity_is_ready_before_the_first_step",
             test_resistivity_is_ready_before_the_first_step);
    run_test("eta_clamp_order_collapses_to_the_ceiling",
             test_eta_clamp_order_collapses_to_the_ceiling);
    run_test("isothermal_electrons_hold_the_stated_temperature",
             test_isothermal_electrons_hold_the_stated_temperature);
    run_test("hyper_energy_survives_the_simulation_driver", test_hyper_energy_survives_the_simulation_driver);
    run_test("checkpoint_resume_reproduces_the_uninterrupted_run", test_checkpoint_resume_reproduces_the_uninterrupted_run);
    run_test("checkpoint_sessions_chain_and_every_stop_reason", test_checkpoint_sessions_chain_and_every_stop_reason);
    run_test("frame_stands_at_the_end_of_the_step", test_frame_stands_at_the_end_of_the_step);
    run_test("checkpoint_resume_refuses_what_it_cannot_continue", test_checkpoint_resume_refuses_what_it_cannot_continue);
    run_test("checkpoint_resume_refuses_changed_code", test_checkpoint_resume_refuses_changed_code);
    run_test("checkpoint_refuses_unsupported_runs", test_checkpoint_refuses_unsupported_runs);
    run_test("checkpoint_stop_at_reads_local_time", test_checkpoint_stop_at_reads_local_time);
    run_test("checkpoint_hooks_of_the_case_library_round_trip", test_checkpoint_hooks_of_the_case_library_round_trip);
    run_test("empty_cell_field_rule", test_empty_cell_field_rule);
    run_test("gather_partition_of_unity", test_gather_partition_of_unity);
    run_test("scatter_face_velocity", test_scatter_face_velocity);
    run_test("Thomas_vs_dense", test_Thomas_vs_dense);
    run_test("Thomas_weighted_energy_conservation", test_Thomas_weighted_energy_conservation);
    run_test("to_idx_centering", test_to_idx_centering);
    run_test("rnd_range", test_rnd_range);
    run_test("electron_energy_advection", test_electron_energy_advection);
    run_test("stationary_electron_energy_empty_ghost", test_stationary_electron_energy_empty_ghost);
    run_test("electron_energy_substeps_carry_the_density_jump",
             test_electron_energy_substeps_carry_the_density_jump);
    run_test("density_floor_leaves_no_unmarked_empty_cell",
             test_density_floor_leaves_no_unmarked_empty_cell);
    run_test("source_filter_keeps_a_uniform_background", test_source_filter_keeps_a_uniform_background);
    run_test("particle_can_move_single_lookup_path", test_particle_can_move_single_lookup_path);
    run_test("move_particles_half_time_rejects_high_guard_before_scatter",
             test_move_particles_half_time_rejects_high_guard_before_scatter);
    run_test("energy_kin_excludes_rejected_particles", test_energy_kin_excludes_rejected_particles);
    run_test("group_diagnostics_skip_inactive_slots", test_group_diagnostics_skip_inactive_slots);
    run_test("observer_turns_deposit_the_turned_background", test_observer_turns_deposit_the_turned_background);
    run_test("observer_turns_write_the_full_disk_only", test_observer_turns_write_the_full_disk_only);
    run_test("config_refuses_observer_turns_it_cannot_write", test_config_refuses_observer_turns_it_cannot_write);
    run_test("particle_can_scatter_guard_rule", test_particle_can_scatter_guard_rule);
    run_test("boundary_sync_edge_clamp", test_boundary_sync_edge_clamp);
    run_test("mpi_serial_defaults_and_noop_reduction", test_mpi_serial_defaults_and_noop_reduction);
    run_test("simulate_serial_smoke", test_simulate_serial_smoke);

    // Checks written for docs/audits/Code_Audit_2026-09-05.md. Several of them are
    // expected to fail until the scheme is repaired; each says so in the
    // comment above it, and prints what it measured beside what it required.
    run_test("whistler_amplitude_per_step", test_whistler_amplitude_per_step);
    run_test("ssprk3_whistler_production", test_ssprk3_whistler_production);
    run_test("ion_field_coupling_order", test_ion_field_coupling_order);
    run_test("push_moments_through_a_sharp_density_drop", test_push_moments_through_a_sharp_density_drop);
    run_test("validator_asked_once_per_step", test_validator_asked_once_per_step);
    run_test("warm_electron_push_pressure", measure_warm_electron_push_pressure);
    run_test("ssprk3_faraday_filter_production", test_ssprk3_faraday_filter_production);
    run_test("ssprk3_faraday_filter_divergence", test_ssprk3_faraday_filter_divergence);
    run_test("ssprk3_divergence_and_held_fields", test_ssprk3_divergence_and_held_fields);
    run_test("ssprk3_resistive_stage_weights", test_ssprk3_resistive_stage_weights);
    run_test("native_magnetic_diagnostics_output", test_native_magnetic_diagnostics_output);
    run_test("heat_solver_effective_diffusivity", test_heat_solver_effective_diffusivity);
    run_test("ohm_face_B_isotropic", test_ohm_face_B_isotropic);
    run_test("isotropic_curl_plain_divergence", test_isotropic_curl_plain_divergence);
    run_test("hyper_resistivity_boundary_divergence", test_hyper_resistivity_boundary_divergence);
    run_test("hyper_resistivity_matches_the_fourth_difference", test_hyper_resistivity_matches_the_fourth_difference);
    run_test("frozen_cells_are_left_alone_by_field_operators",
             test_frozen_cells_are_left_alone_by_field_operators);
    run_test("boundary_sync_face_centred_offsets", test_boundary_sync_face_centred_offsets);
    run_test("boundary_sync_normal_derivative", test_boundary_sync_normal_derivative);
    run_test("boundary_sync_live_wall_sources", test_boundary_sync_live_wall_sources);
    run_test("boundary_sync_after_Faraday_preserves_divergence", test_boundary_sync_after_Faraday_preserves_divergence);
    run_test("kappa_closure_momentum_balance", test_kappa_closure_momentum_balance);
    run_test("resistive_energy_ledger_and_joule_heating", test_resistive_energy_ledger_and_joule_heating);
    run_test("particle_scatter_generator_is_seeded", test_particle_scatter_generator_is_seeded);
    run_test("reference_temperature_pin_survives_the_step", test_reference_temperature_pin_survives_the_step);
    run_test("resistivity_guard_for_very_cold_cells", test_resistivity_guard_for_very_cold_cells);
    run_test("lua_callback_failure_contract", test_lua_callback_failure_contract);
    run_test("iteration_hooks_stop_the_run", test_iteration_hooks_stop_the_run);
    run_test("marker_indices_follow_the_rank_partition", test_marker_indices_follow_the_rank_partition);
    run_test("erase_refuses_what_it_cannot_do", test_erase_refuses_what_it_cannot_do);
    run_test("group_grids_pass_the_same_source_filter", test_group_grids_pass_the_same_source_filter);
    run_test("thread_density_grids_own_their_cache_lines", test_thread_density_grids_own_their_cache_lines);
    run_test("compatible_quadratic_skips_only_zero_weights", test_compatible_quadratic_skips_only_zero_weights);
    run_test("mass_moments_collect_matches_dense_thread_grids", test_mass_moments_collect_matches_dense_thread_grids);
    run_test("format_number_keeps_two_significant_digits", test_format_number_keeps_two_significant_digits);
    run_test("checkpoint_fingerprint_keeps_full_precision", test_checkpoint_fingerprint_keeps_full_precision);
    run_test("parameter_dump_layout", test_parameter_dump_layout);

    if (g_failures != 0) {
        std::cerr << g_failures << " OpenPIC verification test(s) failed\n";
        return 1;
    }

    std::cout << "OpenPIC verification tests passed\n";
    return 0;
}
