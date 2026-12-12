#pragma once

// Checkpoint and restart: a long run split into several sessions.
//
// A session started with -stop-at HH:MM (or -stop-after HOURS) runs until that
// time (or with -stop-after-step N, up to step N), finishes the step in
// progress, writes the whole state of the run to
// checkpoint.opic in the case directory and exits. The next session, started
// with -resume from the same directory and the same script, reads it back and
// continues with the next step. Ctrl+C in such a session asks for the same
// stop at the end of the current step; a second Ctrl+C ends the process at
// once, without a checkpoint.
//
// The state is everything the next step reads, taken after the step's last
// hook (on_iteration_end): the grid cells, the particles slot for slot, the
// solver buffers that persist between steps, the energy ledgers, the save
// windows of the run diagnostics, the div B origin, and the case script's own
// state through two Lua hooks, opic_checkpoint_save() and
// opic_checkpoint_restore(). A resumed run therefore makes the same steps the
// uninterrupted one would have made; the regression test compares the two bit
// for bit.
//
// The case script is run again on resume and rebuilds everything that is
// configuration. What it builds is compared with what the checkpoint was
// written under, and any difference other than the number of steps stops the
// run: a resume is a continuation, never a restart with changed physics. The
// code is held to the same rule: the checkpoint records a hash of the program
// file and of every Lua module the script loaded from a file, and a resume by
// another build or with an edited module is refused.

#include "config/config.h"
#include "core/magnetic_diagnostics.h"
#include "core/solver_workspace.h"
#include "grid/grid.h"
#include "particles/particles.h"

#include <chrono>
#include <optional>
#include <string>

namespace PIC::Checkpoint {

inline constexpr const char* file_name = "checkpoint.opic";

struct Options
{
    bool resume = false;
    // The session ends at the end of the first step that finishes at or after
    // this moment.
    std::optional<std::chrono::system_clock::time_point> stop_at;
    // The session ends after this step of the run (-stop-after-step); 0 is
    // none. The last step of the run ends it as usual, without a checkpoint.
    index_t stop_after_step = 0;
};

void           configure(const Options& options);
const Options& options();

// True when this session may write or read a checkpoint at all.
bool active();

// The next local time HH:MM from now, tomorrow if it has passed today.
std::chrono::system_clock::time_point next_local_time(const std::string& hh_mm);

// Refuses the configurations whose state the checkpoint does not carry, and a
// case script without the two Lua hooks. Called by simulate() when active().
void require_supported(const Config::Parameters& params);

// Catches the first Ctrl+C as a stop request; the second one is the default.
void install_interrupt_handler();

// Whether the session ends after `step`, which has just completed.
bool stop_requested(index_t step);

// What the configuration fingerprint is taken from: the parameters and the
// particle groups as the script built them, minus the step count (a resumed
// run may be given a longer or shorter one). Numbers are taken at full
// precision, not as the console rounds them.
std::string configuration_fingerprint();

struct RunState
{
    Grid&                grid;
    Particles&           particles;
    SolverWorkspace&     workspace;
    MagneticDiagnostics& magnetic;
};

// Writes the state after `step` atomically: to a temporary file, renamed over
// the previous checkpoint only once it is complete.
void write(const RunState& state, index_t step, const std::string& fingerprint);

// Called when the run has gone to its last step. That writes no checkpoint,
// so one left by an earlier session is stale: resuming from it would compute
// the tail again over the finished outputs. It is deleted, with any temporary
// file a crashed write left.
void discard_stale();

// Restores the state and returns the step it was taken after. A checkpoint of
// other code or another configuration is refused before anything is read into
// the run. Output files the
// run appends to are cut back to their length at that step, so rows written
// after the checkpoint by a session that then crashed are not repeated.
index_t read(const RunState& state, const std::string& fingerprint);

} // namespace PIC::Checkpoint
