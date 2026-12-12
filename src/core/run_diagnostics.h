#pragma once

// Per-step health checks of the field state: the local whistler stability
// margin and the zero-tolerance non-finite scan.

#include "grid/grid.h"

#include <istream>
#include <ostream>

namespace PIC {

// Appends this step's worst whistler margin and peak |B| to whistler_margin.txt,
// warns once when the margin first drops below 1 and summarizes the save window
// on save steps. Root rank only: the grid is replicated.
void report_whistler_margin(const Grid& grid);

// The margin window in progress and the once-only crossing flag, for the
// checkpoint (io/checkpoint.h), so a resumed run neither splits a window nor
// warns about a crossing it already reported.
void save_whistler_window(std::ostream& out);
void load_whistler_window(std::istream& in);

// Throws when any cell holds a non-finite value, naming the first few.
void check_grid_finite(const Grid& grid);

} // namespace PIC
