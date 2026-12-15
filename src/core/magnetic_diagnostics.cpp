#include "core/magnetic_diagnostics.h"

#include "core/field_solver.h"
#include "io/binary_io.h"
#include "particles/particles.h"
#include "util/cache_line.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <locale>
#include <stdexcept>
#include <string>

#include <omp.h>

namespace PIC {

double native_magnetic_divergence(const Grid& grid, index_t i, index_t j, index_t k)
{
    const DblVector& b = grid(i, j, k).B;
    return ((b.x - grid(i - 1, j, k).B.x) + (b.y - grid(i, j - 1, k).B.y) + (b.z - grid(i, j, k - 1).B.z)) / grid.step();
}

unsigned native_magnetic_held_neighbors(const Grid& grid, const Config::Parameters& params, index_t i, index_t j, index_t k)
{
    unsigned held = 0;
    for (index_t x = i - 1; x <= i; ++x)
        for (index_t y = j - 1; y <= j; ++y)
            for (index_t z = k - 1; z <= k; ++z)
                held += field_is_held(grid(x, y, z), params) ? 1u : 0u;
    return held;
}

namespace {

// Every node from index 2 to n-3 is "physical". It is "boundary" in its
// outermost layer and "interior" otherwise; "eroded" drops one more layer.
// Interior nodes are further split by how many of their eight surrounding
// cells hold the field: none (live), all eight (held) or some (mixed).
enum RegionIndex : size_t
{
    physical,
    interior,
    boundary,
    eroded,
    interior_live,
    interior_mixed,
    interior_held,
    region_count
};
const char* const region_names[region_count] = {
    "physical", "interior", "boundary", "eroded", "interior_live", "interior_mixed", "interior_held"};

// Mean, rms and maximum of |value|, with the node where the maximum occurs.
struct Moments
{
    double sum_abs = 0.0;
    // Scaled sum of squares avoids overflow from squaring a finite field.
    double  scale = 0.0, scaled_squares = 0.0;
    double  maximum = -1.0;
    index_t i = 0, j = 0, k = 0;

    void add(double value, index_t x, index_t y, index_t z)
    {
        const double magnitude = std::abs(value);
        sum_abs += magnitude;
        if (magnitude > scale) {
            const double ratio = scale / magnitude;
            scaled_squares     = 1.0 + scaled_squares * ratio * ratio;
            scale              = magnitude;
        } else if (scale > 0.0) {
            const double ratio = magnitude / scale;
            scaled_squares += ratio * ratio;
        }
        if (magnitude > maximum) {
            maximum = magnitude;
            i       = x;
            j       = y;
            k       = z;
        }
    }

    void merge(const Moments& other)
    {
        sum_abs += other.sum_abs;
        if (other.scale > scale) {
            const double ratio = scale / other.scale;
            scaled_squares     = other.scaled_squares + scaled_squares * ratio * ratio;
            scale              = other.scale;
        } else if (scale > 0.0) {
            const double ratio = other.scale / scale;
            scaled_squares += other.scaled_squares * ratio * ratio;
        }
        if (other.maximum > maximum) {
            maximum = other.maximum;
            i       = other.i;
            j       = other.j;
            k       = other.k;
        }
    }

    void write(std::ostream& out, size_t count, double normalization) const
    {
        const double missing = std::numeric_limits<double>::quiet_NaN();
        const double mean    = count ? sum_abs / static_cast<double>(count) : missing;
        const double rms     = count ? scale * std::sqrt(scaled_squares / static_cast<double>(count)) : missing;
        const double max     = count ? maximum : missing;
        out << '\t' << mean << '\t' << rms << '\t' << max << '\t' << normalization * mean << '\t' << normalization * rms
            << '\t' << normalization * max << '\t' << (count ? static_cast<long long>(i) : -1) << '\t'
            << (count ? static_cast<long long>(j) : -1) << '\t' << (count ? static_cast<long long>(k) : -1);
    }
};

// The divergence itself and its change since the run began, over one region.
struct Region
{
    size_t  count = 0;
    Moments absolute, delta;
    void    add(double d, double change, index_t i, index_t j, index_t k)
    {
        ++count;
        absolute.add(d, i, j, k);
        delta.add(change, i, j, k);
    }
    void merge(const Region& other)
    {
        count += other.count;
        absolute.merge(other.absolute);
        delta.merge(other.delta);
    }
};

void prepare_output(std::ofstream& out, const std::string& path, bool append = false)
{
    out.open(path, std::ios::out | (append ? std::ios::app : std::ios::trunc));
    if (!out)
        throw std::runtime_error("cannot create magnetic diagnostics: " + path);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
}

void check_output(std::ofstream& out, const std::string& path)
{
    out.flush();
    if (!out)
        throw std::runtime_error("cannot write magnetic diagnostics: " + path);
}

// Fingerprints detect changed initial states; these are not cryptographic
// hashes. Doubles are consumed as IEEE bits, least-significant byte first,
// independently of the machine's byte order. Grid iteration is i, j, k.
struct Fingerprint
{
    std::uint64_t value = UINT64_C(14695981039346656037);
    void          byte(unsigned char b)
    {
        value ^= b;
        value *= UINT64_C(1099511628211);
    }
    void number(double v)
    {
        static_assert(sizeof(double) == sizeof(std::uint64_t), "fingerprints require 64-bit doubles");
        std::uint64_t bits;
        std::memcpy(&bits, &v, sizeof(bits));
        for (unsigned shift = 0; shift < 64; shift += 8)
            byte(static_cast<unsigned char>((bits >> shift) & UINT64_C(255)));
    }
    void vector(const DblVector& v)
    {
        number(v.x);
        number(v.y);
        number(v.z);
    }
    void integer(std::uint64_t v)
    {
        for (unsigned shift = 0; shift < 64; shift += 8)
            byte(static_cast<unsigned char>((v >> shift) & UINT64_C(255)));
    }
};

void write_initial_fingerprint(const Grid& grid, const Config::Parameters& params, const Particles* particles)
{
    Fingerprint b, np, up, held;
    for (index_t i = 0; i < grid.size_x(); ++i)
        for (index_t j = 0; j < grid.size_y(); ++j)
            for (index_t k = 0; k < grid.size_z(); ++k) {
                const Cell& cell = grid(i, j, k);
                b.vector(cell.B);
                np.number(cell.NP);
                up.vector(cell.UP);
                held.byte(field_is_held(cell, params) ? 1 : 0);
            }
    Fingerprint particle_state;
    size_t      particle_count = 0, inactive_count = 0;
    if (particles) {
        particle_count = particles->size();
        for (index_t p = 0; p < particles->size(); ++p) {
            const Particle& particle = (*particles)[p];
            particle_state.vector(particle.r);
            particle_state.vector(particle.v);
            particle_state.number(particle.ni);
            particle_state.integer(static_cast<std::uint64_t>(static_cast<std::int64_t>(particle.group_id)));
            const bool inactive = particles->is_inactive(p);
            inactive_count += inactive ? 1u : 0u;
            particle_state.byte(inactive ? 1 : 0);
        }
    }
    const std::string path = "div_b_initial_state.txt";
    std::ofstream     out;
    prepare_output(out, path);
    out << "nx\tny\tnz\th\tB_scale\tB_hash\tNP_hash\tUP_hash\theld_hash"
           "\tparticle_scope\tparticle_count\tparticle_inactive\tparticle_hash\n"
        << grid.size_x() << '\t' << grid.size_y() << '\t' << grid.size_z() << '\t' << grid.step() << '\t'
        << params.B_scale << '\t' << std::hex << std::setfill('0') << std::setw(16) << b.value << '\t' << std::setw(16)
        << np.value << '\t' << std::setw(16) << up.value << '\t' << std::setw(16) << held.value << '\t'
        << (particles ? "rank_local" : "not_recorded") << std::dec << '\t' << particle_count << '\t' << inactive_count
        << '\t';
    if (particles)
        out << std::hex << std::setw(16) << particle_state.value;
    else
        out << "not_recorded";
    out << '\n';
    check_output(out, path);
}

} // namespace

void MagneticDiagnostics::begin(const Grid& grid, const Config::Parameters& params, const Particles* particles)
{
    nx_      = grid.size_x();
    ny_      = grid.size_y();
    nz_      = grid.size_z();
    h_       = grid.step();
    b_scale_ = params.B_scale;
    if (nx_ < 7 || ny_ < 7 || nz_ < 7 || !(h_ > 0.0) || !std::isfinite(h_) || !(b_scale_ > 0.0)
        || !std::isfinite(b_scale_))
        throw std::runtime_error(
            "native div B diagnostics require at least 7 nodes per axis and finite positive h/B_scale");

    // Later rows report the change of div B from this state, so that the
    // divergence the initial field already has is not charged to the solver.
    initial_divergence_.assign(grid.raw_size(), 0.0);
    const index_t end_x = nx_ - 2, end_y = ny_ - 2, end_z = nz_ - 2;
#pragma omp parallel for collapse(3)
    for (index_t i = 2; i < end_x; ++i)
        for (index_t j = 2; j < end_y; ++j)
            for (index_t k = 2; k < end_z; ++k)
                initial_divergence_[(static_cast<size_t>(i) * ny_ + j) * nz_ + k] =
                    native_magnetic_divergence(grid, i, j, k);

    if (log_.is_open())
        log_.close();
    log_.clear();
    prepare_output(log_, "div_b.txt");
    log_ << "step\tphase\tt_seconds\tt_normalized\tregion\tcount"
            "\tmean_abs\trms\tmax_abs\tnorm_mean_abs\tnorm_rms\tnorm_max_abs\tmax_i\tmax_j\tmax_k"
            "\tdelta_mean_abs\tdelta_rms\tdelta_max_abs\tnorm_delta_mean_abs\tnorm_delta_rms\tnorm_delta_max_abs"
            "\tdelta_max_i\tdelta_max_j\tdelta_max_k\n";
    write_initial_fingerprint(grid, params, particles);
    record(grid, params, 0, MagneticDiagnosticPhase::Initial, true);
}

void MagneticDiagnostics::save_state(std::ostream& out) const
{
    BinaryIO::write_pod<std::uint8_t>(out, log_.is_open() ? 1 : 0);
    BinaryIO::write_pod<std::uint64_t>(out, nx_);
    BinaryIO::write_pod<std::uint64_t>(out, ny_);
    BinaryIO::write_pod<std::uint64_t>(out, nz_);
    BinaryIO::write_pod(out, h_);
    BinaryIO::write_pod(out, b_scale_);
    BinaryIO::write_vector(out, initial_divergence_);
}

void MagneticDiagnostics::resume(std::istream& in)
{
    const bool began = BinaryIO::read_pod<std::uint8_t>(in) != 0;
    nx_              = static_cast<index_t>(BinaryIO::read_pod<std::uint64_t>(in));
    ny_              = static_cast<index_t>(BinaryIO::read_pod<std::uint64_t>(in));
    nz_              = static_cast<index_t>(BinaryIO::read_pod<std::uint64_t>(in));
    BinaryIO::read_pod(in, h_);
    BinaryIO::read_pod(in, b_scale_);
    BinaryIO::read_vector(in, initial_divergence_, "initial div B");
    if (log_.is_open())
        log_.close();
    log_.clear();
    if (began)
        prepare_output(log_, "div_b.txt", true);
}

void MagneticDiagnostics::record(
    const Grid& grid, const Config::Parameters& params, index_t step, MagneticDiagnosticPhase phase, bool save_map)
{
    if (!log_.is_open())
        return;
    if (grid.size_x() != nx_ || grid.size_y() != ny_ || grid.size_z() != nz_ || grid.step() != h_
        || params.B_scale != b_scale_)
        throw std::runtime_error("native div B diagnostics: grid or B_scale changed within a run");
    if (!(params.T_scale > 0.0) || !std::isfinite(params.T_scale) || !(params.tau > 0.0) || !std::isfinite(params.tau))
        throw std::runtime_error("native div B diagnostics require finite positive tau/T_scale");
    if ((phase == MagneticDiagnosticPhase::Initial) != (step == 0))
        throw std::runtime_error("native div B diagnostics: initial phase must have step zero");

    const char*  tag = phase == MagneticDiagnosticPhase::Initial    ? "initial"
                       : phase == MagneticDiagnosticPhase::HalfStep ? "half"
                                                                    : "full";
    const double time =
        phase == MagneticDiagnosticPhase::Initial
            ? 0.0
            : (static_cast<double>(step) - (phase == MagneticDiagnosticPhase::HalfStep ? 0.5 : 0.0)) * params.tau;
    const double normalized_time = time / params.T_scale;
    const double normalization   = h_ / b_scale_;
    const auto   idx             = [this](index_t i, index_t j, index_t k) {
        return (static_cast<size_t>(i) * ny_ + j) * nz_ + k;
    };

    // Each thread's tallies on lines of their own: the slots are updated per cell.
    std::vector<PerThread<std::array<Region, region_count>>> partial(static_cast<size_t>(omp_get_max_threads()));
    int                                                      invalid = 0;
    const index_t                                            end_x = nx_ - 2, end_y = ny_ - 2, end_z = nz_ - 2;
#pragma omp parallel for collapse(3) schedule(static) reduction(| : invalid)
    for (index_t i = 2; i < end_x; ++i)
        for (index_t j = 2; j < end_y; ++j)
            for (index_t k = 2; k < end_z; ++k) {
                const double d      = native_magnetic_divergence(grid, i, j, k);
                const double change = d - initial_divergence_[idx(i, j, k)];
                if (!std::isfinite(d) || !std::isfinite(change)) {
                    invalid = 1;
                    continue;
                }
                auto& regions = partial[static_cast<size_t>(omp_get_thread_num())].value;
                regions[physical].add(d, change, i, j, k);
                const bool inside = i >= 3 && i < nx_ - 3 && j >= 3 && j < ny_ - 3 && k >= 3 && k < nz_ - 3;
                if (!inside) {
                    regions[boundary].add(d, change, i, j, k);
                    continue;
                }
                regions[interior].add(d, change, i, j, k);
                if (i >= 4 && i < nx_ - 4 && j >= 4 && j < ny_ - 4 && k >= 4 && k < nz_ - 4)
                    regions[eroded].add(d, change, i, j, k);
                const unsigned held = native_magnetic_held_neighbors(grid, params, i, j, k);
                regions[held == 0 ? interior_live : held == 8 ? interior_held : interior_mixed].add(d, change, i, j, k);
            }
    if (invalid)
        throw std::runtime_error("native div B diagnostics encountered non-finite divergence");

    std::array<Region, region_count> total;
    for (const auto& thread : partial)
        for (size_t r = 0; r < region_count; ++r)
            total[r].merge(thread.value[r]);
    for (size_t r = 0; r < region_count; ++r) {
        log_ << step << '\t' << tag << '\t' << time << '\t' << normalized_time << '\t' << region_names[r] << '\t'
             << total[r].count;
        total[r].absolute.write(log_, total[r].count, normalization);
        total[r].delta.write(log_, total[r].count, normalization);
        log_ << '\n';
    }
    check_output(log_, "div_b.txt");

    // The map is the middle z plane of the same nodes, one row per node.
    if (save_map) {
        const index_t     k    = nz_ / 2;
        const std::string path = "div_b_z_" + std::to_string(k) + "_" + tag + "_" + std::to_string(step) + ".tsv";
        std::ofstream     map;
        prepare_output(map, path);
        map << "step\tphase\tt_seconds\tt_normalized\ti\tj\tk\tx_cm\ty_cm\tz_cm"
               "\tdiv_b\tnorm_div_b\tdelta_div_b\tnorm_delta_div_b\theld_neighbors\theld_class\tregion\n";
        for (index_t i = 2; i < nx_ - 2; ++i)
            for (index_t j = 2; j < ny_ - 2; ++j) {
                const double   d        = native_magnetic_divergence(grid, i, j, k);
                const double   change   = d - initial_divergence_[idx(i, j, k)];
                const unsigned held     = native_magnetic_held_neighbors(grid, params, i, j, k);
                const bool     inside   = i >= 3 && i < nx_ - 3 && j >= 3 && j < ny_ - 3 && k >= 3 && k < nz_ - 3;
                map << step << '\t' << tag << '\t' << time << '\t' << normalized_time << '\t' << i << '\t' << j << '\t'
                    << k << '\t' << i * h_ << '\t' << j * h_ << '\t' << k * h_ << '\t' << d << '\t' << normalization * d
                    << '\t' << change << '\t' << normalization * change << '\t' << held << '\t'
                    << (held == 0   ? "live"
                        : held == 8 ? "held"
                                    : "mixed")
                    << '\t' << (inside ? "interior" : "boundary") << '\n';
            }
        check_output(map, path);
    }
}

} // namespace PIC
