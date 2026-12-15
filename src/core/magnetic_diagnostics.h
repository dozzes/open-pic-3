#pragma once

#include "config/config.h"
#include "grid/grid.h"

#include <fstream>
#include <istream>
#include <ostream>
#include <vector>

namespace PIC {

// B is stored at [HFF], [FHF], [FFH]. This divergence is at [FFF];
// interpolated plot columns are not inputs to this operator. Call only at
// indices with an existing lower neighbour in each direction.
double native_magnetic_divergence(const Grid& grid, index_t i, index_t j, index_t k);

// The eight cell centres surrounding a divergence node. The solver's own
// held-field rule classifies them, including the configurable density floor.
unsigned native_magnetic_held_neighbors(const Grid& grid, const Config::Parameters& params, index_t i, index_t j, index_t k);

enum class MagneticDiagnosticPhase { Initial, HalfStep, FullStep };

// One run owns the initial divergence and output stream. The driver calls
// begin only on the root rank when save_divb_diagnostics is enabled; an object
// that has not begun allocates no arrays and record() does nothing.
class MagneticDiagnostics
{
  public:
    // Optional particles are fingerprinted slot by slot, without padding.
    // Under MPI this records the root rank's local partition, explicitly
    // labelled in the state table; the driver does not gather other ranks.
    void begin(const Grid& grid, const Config::Parameters& params, const Particles* particles = nullptr);
    void record(const Grid&               grid,
                const Config::Parameters& params,
                index_t                   step,
                MagneticDiagnosticPhase   phase,
                bool                      save_map = false);

    // For the checkpoint (io/checkpoint.h): the divergence the run began with
    // is what every later row is measured against, so a resumed run carries it
    // over instead of taking the resumed state as its origin. resume() reopens
    // div_b.txt for appending; an object that never began stays inert.
    void save_state(std::ostream& out) const;
    void resume(std::istream& in);
    // Pushes buffered rows to div_b.txt, so the checkpoint records the length
    // the file really has at the checkpointed step.
    void flush()
    {
        if (log_.is_open())
            log_.flush();
    }

  private:
    index_t             nx_ = 0, ny_ = 0, nz_ = 0;
    double              h_ = 0.0, b_scale_ = 0.0;
    std::vector<double> initial_divergence_;
    std::ofstream       log_;
};

} // namespace PIC
