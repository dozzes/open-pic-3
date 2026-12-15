#pragma once

#include "config/config.h"
#include "grid/grid.h"

#include <vector>

namespace PIC {

// Read-only, opt-in trace for short experiments. No interpolation and no
// modification of a field or a moment. The environment switch is deliberately
// separate from physical configuration: OPENPIC_NATIVE_STAGE_DIAGNOSTICS=1.
// Optional MIN_STEP/MAX_STEP/STRIDE and FULL_GRID use the prefix
// OPENPIC_NATIVE_STAGE_. Defaults retain steps 0..3 and the central tile.
struct NativeFieldStage
{
    bool   enabled  = false;
    int    step     = 0;
    int    piece    = -1;
    int    stage    = -1;
    double time     = 0.0; // formal B/stage abscissa, seconds
    double rhs_time = 0.0; // time at which this RHS was evaluated
    double dt       = 0.0; // Euler increment interval, not the ion interval
    double blend    = 1.0; // accepted SSP combination with the piece's B0
};

void             native_field_diagnostics_begin(const Grid& grid, const Config::Parameters& params);
NativeFieldStage native_field_stage_piece(const Config::Parameters& params, double dt_fraction);
NativeFieldStage native_field_stage_at(const Config::Parameters& params, double time);
void             native_field_stage_record(const Grid&                   grid,
                                           const Config::Parameters&     params,
                                           const NativeFieldStage&       stage,
                                           const char*                   event,
                                           const std::vector<DblVector>* before_B      = nullptr,
                                           const std::vector<DblVector>* curl_source_E = nullptr);

} // namespace PIC
