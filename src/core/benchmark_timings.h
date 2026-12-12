#pragma once

// Stage timings printed as OPENPIC_BENCHMARK_V1 when the build defines
// OPENPIC_BENCHMARK_TIMINGS; otherwise timed() is a plain call.

#include <omp.h>

namespace PIC {

struct BenchmarkTimings
{
    double    reset_density_seconds = 0.0;
    double    move_half_seconds     = 0.0;
    double    collect_seconds       = 0.0;
    double    finalize_seconds      = 0.0;
    double    move_full_seconds     = 0.0;
    double    diagnostics_seconds   = 0.0;
    double    trial_seconds         = 0.0;
    long long particle_iterations   = 0;
    long long particles_scattered   = 0;
};

inline BenchmarkTimings benchmark_timings;

template <class Fn> void timed([[maybe_unused]] double BenchmarkTimings::* stage, Fn&& fn)
{
#ifdef OPENPIC_BENCHMARK_TIMINGS
    const double started = omp_get_wtime();
    fn();
    benchmark_timings.*stage += omp_get_wtime() - started;
#else
    fn();
#endif
}

} // namespace PIC
