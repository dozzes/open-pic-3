#include "mpi/mpi_runtime.h"

#include <limits>    // the element count of an MPI call has to fit an int; see allreduce_density()
#include <stdexcept>
#include <string>
#include <vector>

#ifdef OPENPIC_ENABLE_MPI
#include <mpi.h>
#endif

namespace PIC::Mpi {
namespace {

bool g_enabled = false;
int  g_rank    = 0;
int  g_size    = 1;

// NP, UP.xyz, UP_NP.xyz — the 7 density fields reduced across ranks each step.
constexpr size_t density_width = 7;

template <class GridT> std::vector<double> pack_density(const GridT& grid)
{
    const size_t width = density_width + (grid.particle_mass ? 27 : 0);
    std::vector<double> buffer(grid.raw_size() * width);

    for (size_t i = 0; i < grid.raw_size(); ++i) {
        const auto&  cell = grid.raw_get(i);
        const size_t base = i * width;
        buffer[base + 0]  = cell.NP;
        buffer[base + 1]  = cell.UP.x;
        buffer[base + 2]  = cell.UP.y;
        buffer[base + 3]  = cell.UP.z;
        buffer[base + 4]  = cell.UP_NP.x;
        buffer[base + 5]  = cell.UP_NP.y;
        buffer[base + 6]  = cell.UP_NP.z;
        if (grid.particle_mass)
            for (size_t r=0;r<27;++r) buffer[base+density_width+r]=grid.particle_mass->moments[i][r];
    }

    return buffer;
}

template <class GridT> void unpack_density(GridT& grid, const std::vector<double>& buffer)
{
    const size_t width = density_width + (grid.particle_mass ? 27 : 0);
    if (grid.particle_mass) grid.particle_mass->dirty=true;
    for (size_t i = 0; i < grid.raw_size(); ++i) {
        auto&        cell = grid.raw_get(i);
        const size_t base = i * width;
        cell.NP           = buffer[base + 0];
        cell.UP.x         = buffer[base + 1];
        cell.UP.y         = buffer[base + 2];
        cell.UP.z         = buffer[base + 3];
        cell.UP_NP.x      = buffer[base + 4];
        cell.UP_NP.y      = buffer[base + 5];
        cell.UP_NP.z      = buffer[base + 6];
        if (grid.particle_mass)
            for (size_t r=0;r<27;++r) grid.particle_mass->moments[i][r]=buffer[base+density_width+r];
    }
}

template <class GridT> void allreduce_density([[maybe_unused]] GridT& grid)
{
    if (!g_enabled || g_size == 1)
        return;

#ifdef OPENPIC_ENABLE_MPI
    std::vector<double> send = pack_density(grid);
    std::vector<double> recv(send.size());

    // The element count of an MPI-1 call is an int. The buffer holds seven
    // doubles per cell, plus 27 when compatible particle mass is present,
    // so a sufficiently large grid has more elements
    // than the count can name. Truncating it silently is the one outcome that must
    // not happen: the call would then reduce a prefix of the buffer and return
    // success, every rank would unpack its own untouched density into the tail, and
    // the run would go on with a grid that is summed across ranks in one part of the
    // box and single-rank in the other (docs/audits/Code_Audit_2026-09-05.md, 3). Refusing
    // the step is the only honest answer -- the remedy is a different call, not a
    // different cast.
    if (send.size() > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("MPI density reduction needs " + std::to_string(send.size())
                                 + " elements, more than the " + std::to_string(std::numeric_limits<int>::max())
                                 + " an MPI element count can hold; this grid is too large for the replicated-grid "
                                   "MPI mode.");

    MPI_Allreduce(send.data(), recv.data(), static_cast<int>(send.size()), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    unpack_density(grid, recv);
#else
    throw std::runtime_error("MPI support is not compiled into this OpenPIC build.");
#endif
}

} // namespace

void init(int* argc, char*** argv)
{
#ifdef OPENPIC_ENABLE_MPI
    int provided = 0;
    // FUNNELED: OpenMP threads may call MPI only from the main thread.
    // MULTIPLE is unnecessary here because all MPI calls are in the main thread;
    // requiring it would exclude MS-MPI which only guarantees FUNNELED.
    MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided);
    if (provided < MPI_THREAD_FUNNELED)
        throw std::runtime_error("MPI implementation does not provide MPI_THREAD_FUNNELED.");

    MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &g_size);
    g_enabled = true;
#else
    (void)argc;
    (void)argv;
    throw std::runtime_error("This OpenPIC build was compiled without MPI support.");
#endif
}

void finalize()
{
#ifdef OPENPIC_ENABLE_MPI
    if (g_enabled) {
        MPI_Finalize();
        g_enabled = false;
        g_rank    = 0;
        g_size    = 1;
    }
#endif
}

void abort([[maybe_unused]] int error_code)
{
#ifdef OPENPIC_ENABLE_MPI
    if (g_enabled)
        MPI_Abort(MPI_COMM_WORLD, error_code);
#endif
}

bool enabled()
{
    return g_enabled;
}

int rank()
{
    return g_rank;
}

int size()
{
    return g_size;
}

bool is_root()
{
    return g_rank == 0;
}

void allreduce_grid_density(Grid& grid)
{
    allreduce_density(grid);
}

void allreduce_density_grid(DensityGrid& density_grid)
{
    allreduce_density(density_grid);
}

} // namespace PIC::Mpi
