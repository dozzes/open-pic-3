#pragma once

#include "config/config.h"

#include <fmt/core.h>
#include <fmt/ostream.h>

#include <omp.h>
#include <string>
#include <string_view>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <cstdio>

/************************************************************************/
/* print OpenPIC banner                                                 */
/************************************************************************/
void print_openpic_banner();

/************************************************************************/
/* timing functions                                                     */
/************************************************************************/
time_t elapsed_seconds();

// True when stdin is a live terminal. Gates every "press any key" style
// prompt: under a batch scheduler or redirected stdin such a prompt would
// block the job forever instead of informing anyone.
bool stdin_is_interactive();
bool stdout_is_interactive();

void print_console_status(const std::string& label, const std::string& detail = {});
void print_console_error(const std::string& message);
// A resumed run (io/checkpoint.h) starts its clock at the step it resumes
// from, so the rate and the ETA count only the steps this process has made.
void set_simulation_progress_origin(index_t steps_done);
void print_simulation_progress(index_t step, index_t total_steps);
void finish_simulation_progress();
std::string format_duration(double seconds);
// A number as the console and opic_config.txt show it: two significant digits.
// Written plainly when two digits state it exactly and %g needs no exponent for
// it (15, 0.5, 100); otherwise as %.1e (2.3e+00, 3.5e-09), so a rounded value
// shows that it is rounded. The rule of print_mpi.number on the Lua side; the
// full values are in lua_params.txt.
std::string format_number(double value);

// While one is alive, format_number on this thread writes every number at full
// precision (%.17g). The checkpoint fingerprint is the only user: it compares
// the parameter dump of the checkpointed run with that of the resuming one, and
// at two significant digits a run made with h = 1.04 would accept a resume
// with h = 1.01, since both print as 1.0e+00.
class ScopedExactNumbers
{
public:
    ScopedExactNumbers();
    ~ScopedExactNumbers();

    ScopedExactNumbers(const ScopedExactNumbers&)            = delete;
    ScopedExactNumbers& operator=(const ScopedExactNumbers&) = delete;

private:
    bool was_exact_;
};

// The one way anything reaches the console while a run is in progress -- the
// engine's own messages, and Lua's `print` and `io.write`, which bind_to_lua
// redirects here. The progress bar occupies the terminal's last line and is
// rewritten in place, so a message sent straight to stdout lands on top of it
// and both come out unreadable; this wipes the bar, puts the message on a line
// of its own, and draws the bar again underneath.
//
// Text is held back until it ends in a newline, because a caller may build one
// line from several pieces (sim/lib/print_mpi.lua writes one argument at a
// time) and half a line must not be published with the bar on top of it.
void console_write(std::string_view text);

// A transient status for a long operation that holds the step loop (packing a
// volume snapshot, mostly). With a live progress bar the note rides at the end
// of the bar line and vanishes when an empty string clears it, so the
// scrollback keeps no announcement that reads as a stall; with no bar --
// redirected output, or one not started yet -- a non-empty note is printed as
// an ordinary line instead. Bound to Lua as opic_progress_note.
void console_progress_note(const std::string& text);

// Drops whatever console_write is given for as long as it is alive, and puts
// the previous setting back afterwards. The verification harness is the only
// caller: two of its checks require a Lua handler to fail and the run to stop
// because of it, and the engine reports such a failure to the console by
// design, complete with a Lua stack trace. A passing run must not print what
// reads as a crash, so the harness silences the channel across those checks and
// says in one line of its own what each of them required.
//
// The progress bar is silenced with it. Interactive rendering does not go
// through console_write at all, so print_simulation_progress consults the mute
// itself; a bar left standing under a section header that has gone silent reads
// as output the harness lost track of.
//
// What is deliberately not silenced is failure: expect_true and
// print_console_error write to the error stream, which this does not touch.
class ScopedConsoleMute
{
public:
    ScopedConsoleMute();
    ~ScopedConsoleMute();

    ScopedConsoleMute(const ScopedConsoleMute&)            = delete;
    ScopedConsoleMute& operator=(const ScopedConsoleMute&) = delete;

private:
    bool was_muted_;
};

/************************************************************************/
/* messaging functions                                                  */
/************************************************************************/
// Profiling output levels:
// 0 = silent (no output)
// 1 = throttled progress with ETA and throughput
// 2 = progress + intermediate profiling timers
inline int verbosity_level()
{
    return PIC::Config::parameters().verbosity_level;
}

inline bool should_print_tm()
{
    // For intermediate timers (inside each step)
    return verbosity_level() >= 2;
}

inline bool should_print_step_marker()
{
    // For step markers (Step X of Y) at the start of each step
    return verbosity_level() >= 1;
}

// Console-bound output goes through console_write so that it cannot collide
// with the progress bar; a caller that named a file stream still gets its own
// stream, which is how log() writes the same message to both.
template <class MsgT> void print_tm(const MsgT& msg, std::ostream& os = std::cout)
{
    if (PIC::Config::process_rank() != 0 || !should_print_tm())
        return;

    // Determine the width once for efficiency
    static size_t time_steps_width = fmt::formatted_size("{}", PIC::Config::time_steps());

    // {0:>{1}} -> Argument 0 (seconds), right-aligned, width from Argument 1 (width)
    const std::string line = fmt::format("{:>{}} sec: {}\n", elapsed_seconds(), time_steps_width, msg);
    if (&os == &std::cout)
        console_write(line);
    else
        os << line;
}

template <class MsgPrefixT, class MsgSuffixT>
void print_tm(const MsgPrefixT& msg_prefix, const MsgSuffixT& msg_suffix, std::ostream& os = std::cout)
{
    if (PIC::Config::process_rank() != 0 || !should_print_tm())
        return;

    static size_t time_steps_width = fmt::formatted_size("{}", PIC::Config::time_steps());
    const std::string line
        = fmt::format("{:>{}} sec: {}{}\n", elapsed_seconds(), time_steps_width, msg_prefix, msg_suffix);
    if (&os == &std::cout)
        console_write(line);
    else
        os << line;
}

// Formatted through a stream rather than fmt, because callers pass whatever has
// an operator<< and log() sends the same message to a file as well.
template <class MsgT> void print(const MsgT& msg, std::ostream& os = std::cout)
{
    if (&os == &std::cout) {
        std::ostringstream text;
        text << "\n" << msg << "\n";
        console_write(text.str());
    } else {
        os << "\n" << msg << std::endl;
    }
}

/************************************************************************/
/* Create data file name for saving                                     */
/************************************************************************/
std::string create_out_file_name(const std::string& prefix, const std::string& type_name, index_t step);

/************************************************************************/
/* Logging function                                                     */
/************************************************************************/
template <class MsgT> void log(const MsgT& msg, bool duplicate_on_stdout = true)
{
    const int thread_num = omp_get_thread_num();

    // The thread number alone does not name a file under MPI: every rank runs the
    // whole program with a thread pool of its own, so thread 3 of each of them
    // would append to one file and the trace would splice ranks together with
    // nothing to separate them. Config::rank_suffix() adds the rank and is empty
    // in a serial run, which keeps the familiar names.
    const std::string log_file_name = fmt::format("opic_thread_{}{}.log", thread_num, PIC::Config::rank_suffix());
    std::ofstream     ofs_log(log_file_name, std::ios_base::app);

    if (!ofs_log) {
        console_write(fmt::format("Can't open \"{}\" file.", log_file_name));
        return;
    }

    ofs_log << std::setiosflags(std::ios_base::scientific);

    print(msg, ofs_log);

    if (duplicate_on_stdout) {
        print(msg);
    }
}
