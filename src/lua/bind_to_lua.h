#pragma once

#include "util/opic_fwd.h"

// The environment every script and every hook runs in: the standard libraries
// the engine grants, the package path, and the console sinks. Separate from
// bind_to_lua() because it needs neither a grid nor particles, so a caller that
// has no simulation to bind -- the test binary -- can still put its snippets in
// the same environment a case script gets. Keeping one list is the point: a
// second one drifts, and a check written against a poorer environment measures
// something the engine never does.
void open_script_environment(sol::state& lua);

bool bind_to_lua(sol::state& lua, const char* lua_cfg_file_name, Grid& grid, Particles& particles);
