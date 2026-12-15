#include "core/particle_mass_coupling.h"
#include "mpi/mpi_runtime.h"

#include <cmath>
#include <cstdint>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <omp.h>

namespace PIC {

// Blocks emptied by reset() wait here for the next pass, so a pass reuses the
// memory of the previous one instead of allocating it again.
struct MassDepositPool
{
    std::mutex                            mutex;
    std::vector<std::vector<MassDeposit>> free;
};

} // namespace PIC

namespace PIC::ParticleMass {

namespace {

// The 27 moments of one cell: the charge-weighted products of the quadratic
// Bernstein polynomials of the three offsets within the cell, at
// [(9 * a) + (3 * b) + c] for the powers a, b, c along x, y, z.
using Moment = std::array<double, 27>;

// Records are kept in blocks of block_size. Every block but a thread's last
// is full, so record n of a thread lies in its block n >> block_bits.
constexpr int    block_bits = 16;
constexpr size_t block_size = size_t(1) << block_bits;

template <class G> size_t flat(const G& g, int i, int j, int k)
{
    return (size_t(i) * g.size_y() + j) * g.size_z() + k;
}

template <class G> bool inside(const G& g, int i, int j, int k)
{
    return i >= 0 && j >= 0 && k >= 0 && i < int(g.size_x()) && j < int(g.size_y()) && k < int(g.size_z());
}

// The cell a record lies in. Its position is stored in cell units.
template <class G> size_t cell(const G& g, const MassDeposit& d)
{
    return flat(g, int(std::floor(d.x)), int(std::floor(d.y)), int(std::floor(d.z)));
}

void accumulate(Moment& m, const MassDeposit& d)
{
    const double x = d.x - int(std::floor(d.x)), y = d.y - int(std::floor(d.y)), z = d.z - int(std::floor(d.z));
    const double bx[3] = {(1 - x) * (1 - x), 2 * x * (1 - x), x * x};
    const double by[3] = {(1 - y) * (1 - y), 2 * y * (1 - y), y * y};
    const double bz[3] = {(1 - z) * (1 - z), 2 * z * (1 - z), z * z};
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            for (int c = 0; c < 3; ++c)
                m[(a * 3 + b) * 3 + c] += d.q * bx[a] * by[b] * bz[c];
}

std::vector<MassDeposit> take_block(MassDepositPool& pool)
{
    {
        std::lock_guard<std::mutex> lock(pool.mutex);
        if (!pool.free.empty()) {
            std::vector<MassDeposit> block = std::move(pool.free.back());
            pool.free.pop_back();
            return block;
        }
    }
    std::vector<MassDeposit> block;
    block.reserve(block_size);
    return block;
}

// The moment index whose power is r along axis and u, v along the transverse
// axes a and b.
int power(int axis, int a, int b, int r, int u, int v)
{
    int p[3];
    p[axis] = r;
    p[a]    = u;
    p[b]    = v;
    return (p[0] * 3 + p[1]) * 3 + p[2];
}
} // namespace

void reset(std::vector<DensityGrid>& grids)
{
    if (Config::scatter_alg() != ScatterAlg::CompatibleQuadratic) {
        for (auto& g : grids)
            g.particle_mass.reset();
        return;
    }

    // All thread grids share one pool; the first grid that has one supplies it.
    std::shared_ptr<MassDepositPool> pool;
    for (const auto& g : grids)
        if (g.particle_mass && g.particle_mass->pool) {
            pool = g.particle_mass->pool;
            break;
        }
    if (!pool)
        pool = std::make_shared<MassDepositPool>();
    for (auto& g : grids) {
        if (!g.particle_mass)
            g.particle_mass.emplace();
        auto& data = *g.particle_mass;
        for (auto& block : data.deposits) {
            block.clear();
            pool->free.push_back(std::move(block));
        }
        data.deposits.clear();
        data.pool = pool;
        data.lost = false;
    }
}

void deposit(DensityGrid& g, const DblVector& r, double q)
{
    if (!g.particle_mass)
        return;
    if (!(q >= 0.) || !std::isfinite(q))
        throw std::domain_error("CompatibleQuadratic requires finite nonnegative deposited ion charge");
    const double      h = g.step();
    const MassDeposit d{r.x / h, r.y / h, r.z / h, q};
    if (!inside(g, int(std::floor(d.x)), int(std::floor(d.y)), int(std::floor(d.z))))
        throw std::runtime_error("Mass deposit outside owned grid");

    // A failed allocation marks the grid as lost, so that collect() refuses
    // an incomplete mass instead of using it.
    auto& data = *g.particle_mass;
    if (data.deposits.empty() || data.deposits.back().size() == block_size) {
        try {
            if (!data.pool)
                throw std::logic_error("Mass deposit before ParticleMass::reset");
            data.deposits.push_back(take_block(*data.pool));
        } catch (...) {
            data.lost = true;
            throw;
        }
    }
    data.deposits.back().push_back(d);
}

void collect(Grid& g, const std::vector<DensityGrid>& thread)
{
    if (Config::scatter_alg() != ScatterAlg::CompatibleQuadratic) {
        g.particle_mass.reset();
        return;
    }
    size_t deposits = 0;
    for (const auto& t : thread) {
        if (!t.particle_mass || t.size_x() != g.size_x() || t.size_y() != g.size_y() || t.size_z() != g.size_z())
            throw std::logic_error("Missing thread mass deposit");
        if (t.particle_mass->lost)
            throw std::runtime_error("CompatibleQuadratic mass deposit lost: no memory for its block");
        for (const auto& block : t.particle_mass->deposits)
            deposits += block.size();
    }
    if (deposits > std::numeric_limits<std::uint32_t>::max())
        throw std::length_error("CompatibleQuadratic mass deposits exceed the 32-bit sort index");
    if (!g.particle_mass)
        g.particle_mass.emplace();
    auto& current = g.particle_mass->moments;
    current.assign(g.raw_size(), Moment{});
    g.particle_mass->dirty = true;

    // A cell sums each thread's deposits from zero in the order made and adds
    // the thread sums in thread order: the additions of one dense moment grid
    // per thread, so the result matches it to the bit. A stable counting sort
    // by cell lists every cell's deposits thread by thread; afterwards
    // run_end[t * cells + n] is where thread t's deposits in cell n end.
    const size_t               cells   = g.raw_size();
    const int                  threads = int(thread.size());
    std::vector<std::uint32_t> run_end(size_t(threads) * cells), start(cells + 1), order(deposits);
#pragma omp parallel for schedule(static)
    for (int t = 0; t < threads; ++t) {
        std::uint32_t* count = &run_end[size_t(t) * cells];
        for (const auto& block : thread[t].particle_mass->deposits)
            for (const auto& d : block)
                ++count[cell(g, d)];
    }
#pragma omp parallel for schedule(static)
    for (index_t n = 0; n < cells; ++n) {
        std::uint32_t total = 0;
        for (int t = 0; t < threads; ++t)
            total += run_end[size_t(t) * cells + n];
        start[n + 1] = total;
    }
    for (size_t n = 0; n < cells; ++n)
        start[n + 1] += start[n];
#pragma omp parallel for schedule(static)
    for (index_t n = 0; n < cells; ++n) {
        std::uint32_t next = start[n];
        for (int t = 0; t < threads; ++t) {
            const std::uint32_t count      = run_end[size_t(t) * cells + n];
            run_end[size_t(t) * cells + n] = next;
            next += count;
        }
    }
#pragma omp parallel for schedule(static)
    for (int t = 0; t < threads; ++t) {
        std::uint32_t* next  = &run_end[size_t(t) * cells];
        std::uint32_t  index = 0;
        for (const auto& block : thread[t].particle_mass->deposits)
            for (const auto& d : block)
                order[next[cell(g, d)]++] = index++;
    }
#pragma omp parallel for schedule(dynamic, 1024)
    for (index_t n = 0; n < cells; ++n) {
        std::uint32_t e = start[n];
        for (int t = 0; t < threads; ++t) {
            const std::uint32_t end = run_end[size_t(t) * cells + n];
            if (e == end)
                continue;
            const auto& blocks  = thread[t].particle_mass->deposits;
            Moment      partial = {};
            for (; e < end; ++e)
                accumulate(partial, blocks[order[e] >> block_bits][order[e] & (block_size - 1)]);
            for (int r = 0; r < 27; ++r)
                current[n][r] += partial[r];
        }
    }
}

void save(const Grid& g, SolverWorkspace& ws)
{
    if (Config::scatter_alg() == ScatterAlg::CompatibleQuadratic && g.particle_mass)
        ws.previous_mass_deposit = g.particle_mass->moments;
    else
        ws.previous_mass_deposit.clear();
}

void average(Grid& g, const SolverWorkspace& ws)
{
    if (Config::scatter_alg() != ScatterAlg::CompatibleQuadratic || !g.particle_mass)
        return;
    auto&       current  = g.particle_mass->moments;
    const auto& previous = ws.previous_mass_deposit;
    if (previous.size() != current.size())
        throw std::logic_error("Missing previous owned mass deposit");
#pragma omp parallel for
    for (index_t n = 0; n < g.raw_size(); ++n)
        for (int r = 0; r < 27; ++r)
            current[n][r] = .5 * (current[n][r] + previous[n][r]);
    g.particle_mass->dirty = true;
}

bool prepare(Grid& g)
{
    if (Config::scatter_alg() != ScatterAlg::CompatibleQuadratic)
        return false;
    if (!g.particle_mass)
        throw std::logic_error("CompatibleQuadratic Ohm requires the actual deposited particle mass");
    auto& data     = *g.particle_mass;
    auto& current  = data.moments;
    auto& coupling = data.coupling;
    auto& dirty    = data.dirty;
    if (current.size() != g.raw_size())
        throw std::logic_error("Owned mass grid size mismatch");
    const int nx = int(g.size_x()), ny = int(g.size_y()), nz = int(g.size_z());
    if (!dirty)
        return true;
    coupling.assign(g.raw_size(), std::array<double, 12>{});
    auto& first = data.first;
    first.resize(g.raw_size());
    auto& second = data.second;
    second.resize(g.raw_size());
    // For each edge axis, a positive separable contraction in three passes:
    // first reduces the power along the edge with the S2 weights, keeping the
    // two transverse powers; second and coupling then reduce the powers along
    // b and a with the nearest-neighbour S1/S2 couplings, leaving two corner
    // values per transverse axis. Cells outside the grid count as empty.
    for (int axis = 0; axis < 3; ++axis) {
        int a = (axis + 1) % 3, b = (axis + 2) % 3;
#pragma omp parallel for collapse(3)
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j)
                for (int k = 0; k < nz; ++k) {
                    int  c[3] = {i, j, k};
                    auto n    = flat(g, i, j, k);
                    auto M    = [&](int d, int r, int u, int v) {
                        int s[3] = {c[0], c[1], c[2]};
                        s[axis] += d;
                        return inside(g, s[0], s[1], s[2])
                                   ? current[flat(g, s[0], s[1], s[2])][power(axis, a, b, r, u, v)]
                                   : 0.;
                    };
                    for (int u = 0; u < 3; ++u)
                        for (int v = 0; v < 3; ++v)
                            first[n][3 * u + v] = .5 * M(1, 0, u, v) + .5 * M(0, 0, u, v) + M(0, 1, u, v)
                                                  + .5 * M(0, 2, u, v) + .5 * M(-1, 2, u, v);
                }
#pragma omp parallel for collapse(3)
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j)
                for (int k = 0; k < nz; ++k) {
                    int s[3] = {i, j, k};
                    s[b] -= 1;
                    auto n = flat(g, i, j, k);
                    for (int u = 0; u < 3; ++u) {
                        auto f = [&](int v) {
                            return inside(g, s[0], s[1], s[2]) ? first[flat(g, s[0], s[1], s[2])][3 * u + v] : 0.;
                        };
                        second[n][2 * u + 1] = .5 * first[n][3 * u] + .5 * (f(1) + f(2));
                        second[n][2 * u]     = .5 * (first[n][3 * u] + first[n][3 * u + 1]) + .5 * f(2);
                    }
                }
#pragma omp parallel for collapse(3)
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j)
                for (int k = 0; k < nz; ++k) {
                    int s[3] = {i, j, k};
                    s[a] -= 1;
                    auto n = flat(g, i, j, k);
                    for (int t = 0; t < 2; ++t) {
                        auto f = [&](int u) {
                            return inside(g, s[0], s[1], s[2]) ? second[flat(g, s[0], s[1], s[2])][2 * u + t] : 0.;
                        };
                        coupling[n][4 * axis + 2 + t] = .5 * second[n][t] + .5 * (f(1) + f(2));
                        coupling[n][4 * axis + t]     = .5 * (second[n][t] + second[n][2 + t]) + .5 * f(2);
                    }
                }
    }
    dirty = false;
    return true;
}

const std::vector<std::array<double, 12>>& weights(const Grid& g)
{
    return g.particle_mass.value().coupling;
}

} // namespace PIC::ParticleMass
