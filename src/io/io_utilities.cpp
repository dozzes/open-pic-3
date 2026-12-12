#include "io/io_utilities.h"

#include <fmt/core.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <mutex>
#include <string>
#include <string_view>
#include <ctime>

#ifdef _WIN32
// windows.h is here for the console: its window width (the clamp in
// draw_progress_line) and the VT-processing flag (the erase in
// erase_progress_line). NOMINMAX, because this file uses std::max/std::clamp.
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <io.h>
#else
#include <sys/ioctl.h>
#include <unistd.h>
#endif

bool stdin_is_interactive()
{
#ifdef _WIN32
    return _isatty(_fileno(stdin)) != 0;
#else
    return isatty(fileno(stdin)) != 0;
#endif
}

bool stdout_is_interactive()
{
#ifdef _WIN32
    return _isatty(_fileno(stdout)) != 0;
#else
    return isatty(fileno(stdout)) != 0;
#endif
}

namespace {
using SteadyClock = std::chrono::steady_clock;
SteadyClock::time_point progress_started;
SteadyClock::time_point progress_last_rendered;
index_t last_progress_step = static_cast<index_t>(-1);
bool progress_active = false;
index_t progress_origin = 0;

// Fallback width for the in-place render, used only when the terminal will not
// say how wide it is; wide enough to cover the longest bar line.
constexpr int progress_line_width = 140;

// What the bar last put on the terminal, so a message can push it aside and
// then put it back exactly as it was. Empty whenever there is no bar to
// protect -- before the run, after it, and whenever output is redirected, where
// the bar is printed as ordinary whole lines and nothing is drawn in place.
std::string progress_line;
bool        progress_on_screen = false;

// What console_progress_note left to show at the end of the bar line -- the
// name of whatever is holding the step loop still right now.
std::string progress_note;

// How many columns the last in-place render occupied. The space-overwrite
// erase below wipes exactly this many; fewer would leave the tail of a longer
// previous render standing.
int last_render_width = 0;

// A line still being assembled by its caller. While the progress bar owns the
// terminal it is held back until its newline arrives, so the bar is never
// drawn over half a message; with no bar there is nothing to protect, and it
// goes out immediately -- that is what keeps the particle-placement heartbeat
// dots and the "Proceed? [y/n]" prompt visible as they are written.
std::string pending_line;

// Console output can come from a Lua callback on the main thread and from
// print_tm inside a parallel region, so the wipe/print/redraw sequence has to
// be indivisible.
std::mutex console_mutex;

// Set only by ScopedConsoleMute, and read under the same lock every writer
// takes. See the class comment in the header for who mutes the channel and why.
bool console_muted = false;

// How wide the window is right now, asked on every render because the user can
// resize mid-run. A render wider than the window wraps, and a wrapped line
// cannot be pulled back with \r: every redraw then lands one row lower, the
// bar crawls down the screen, and anything printed beside it reads as a crash.
int console_columns()
{
#ifdef _WIN32
    CONSOLE_SCREEN_BUFFER_INFO info;
    if (GetConsoleScreenBufferInfo(GetStdHandle(STD_OUTPUT_HANDLE), &info))
        return info.srWindow.Right - info.srWindow.Left + 1;
#else
    winsize size {};
    if (ioctl(STDOUT_FILENO, TIOCGWINSZ, &size) == 0)
        return size.ws_col;
#endif
    return 0;
}

// Erasing with the VT "erase to end of line" sequence cannot wrap however
// narrow the window is, which the fixed-width space overwrite it replaces
// could. Classic conhost wants the VT flag switched on once; where even that
// fails, the space overwrite remains, clamped to the window.
bool vt_console()
{
#ifdef _WIN32
    static const bool enabled = [] {
        HANDLE console = GetStdHandle(STD_OUTPUT_HANDLE);
        DWORD  mode = 0;
        if (!GetConsoleMode(console, &mode))
            return false;
        if (mode & ENABLE_VIRTUAL_TERMINAL_PROCESSING)
            return true;
        return SetConsoleMode(console, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING) != FALSE;
    }();
    return enabled;
#else
    return true;
#endif
}

void erase_progress_line()
{
    if (!progress_on_screen)
        return;
    if (vt_console())
        fmt::print("\r\x1b[K");
    else
        fmt::print("\r{:<{}}\r", "", last_render_width);
    progress_on_screen = false;
}

void draw_progress_line()
{
    if (progress_line.empty())
        return;
    std::string content = progress_note.empty()
                              ? progress_line
                              : fmt::format("{}  | {}", progress_line, progress_note);
    // One column short of the window: on some terminals a character in the
    // last column already triggers the wrap the clamp exists to prevent.
    const int    columns = console_columns();
    const size_t cap = columns > 1 ? static_cast<size_t>(columns - 1)
                                   : static_cast<size_t>(progress_line_width);
    if (content.size() > cap)
        content.resize(cap);
    if (vt_console()) {
        fmt::print("\r{}\x1b[K", content);
        last_render_width = static_cast<int>(content.size());
    } else {
        // Constant-width overwrite: padding to the cap wipes whatever the
        // previous render left in those columns.
        fmt::print("\r{:<{}}", content, cap);
        last_render_width = static_cast<int>(cap);
    }
    progress_on_screen = true;
}

// Everything already ends in a newline by the time it gets here.
void publish(std::string_view whole_lines)
{
    erase_progress_line();
    fmt::print("{}", whole_lines);
    draw_progress_line();
    std::fflush(stdout);
}

// The body of console_write, factored out so that console_progress_note can
// send a line while it already holds the mutex.
void console_write_locked(std::string_view text)
{
    pending_line.append(text);
    const size_t last_newline = pending_line.rfind('\n');
    if (last_newline != std::string::npos) {
        publish(std::string_view(pending_line).substr(0, last_newline + 1));
        pending_line.erase(0, last_newline + 1);
    }

    // See the pending_line comment: a partial line is only held while the bar
    // is on the terminal.
    if (!pending_line.empty() && progress_line.empty()) {
        fmt::print("{}", pending_line);
        std::fflush(stdout);
        pending_line.clear();
    }
}
}

std::string format_duration(double seconds)
{
    if (!std::isfinite(seconds) || seconds < 0.0)
        return "--:--";
    const auto total = static_cast<long long>(std::llround(seconds));
    const auto hours = total / 3600;
    const auto mins = (total % 3600) / 60;
    const auto secs = total % 60;
    return hours > 0 ? fmt::format("{}:{:02}:{:02}", hours, mins, secs)
                     : fmt::format("{:02}:{:02}", mins, secs);
}

namespace {
// Set only by ScopedExactNumbers. Per thread, so a fingerprint taken on one
// thread cannot change what another thread prints at the same moment.
thread_local bool exact_numbers = false;
}

std::string format_number(double value)
{
    if (exact_numbers)
        return fmt::format("{:.17g}", value);
    const double magnitude = std::abs(value);
    if (value == 0.0 || (magnitude >= 1e-3 && magnitude < 1e6
                         && std::strtod(fmt::format("{:.2g}", value).c_str(), nullptr) == value))
        return fmt::format("{:g}", value);
    return fmt::format("{:.1e}", value);
}

ScopedExactNumbers::ScopedExactNumbers()
    : was_exact_(exact_numbers)
{
    exact_numbers = true;
}

ScopedExactNumbers::~ScopedExactNumbers()
{
    exact_numbers = was_exact_;
}

void console_write(std::string_view text)
{
    const std::lock_guard<std::mutex> lock(console_mutex);
    if (console_muted)
        return;
    console_write_locked(text);
}

ScopedConsoleMute::ScopedConsoleMute()
{
    const std::lock_guard<std::mutex> lock(console_mutex);
    was_muted_ = console_muted;
    console_muted = true;
}

ScopedConsoleMute::~ScopedConsoleMute()
{
    const std::lock_guard<std::mutex> lock(console_mutex);
    console_muted = was_muted_;
}

void console_progress_note(const std::string& text)
{
    const std::lock_guard<std::mutex> lock(console_mutex);
    if (!progress_line.empty()) {
        // A live bar carries the note in place and drops it when the empty
        // string arrives -- nothing stays in the scrollback.
        progress_note = text;
        draw_progress_line();
        std::fflush(stdout);
    } else if (!text.empty()) {
        // No bar to ride -- output is redirected, or the bar has not started.
        // A plain line then, which is also the form a log file wants; clearing
        // a note that was never shown prints nothing.
        console_write_locked(fmt::format("  {}\n", text));
    }
}

void print_console_status(const std::string& label, const std::string& detail)
{
    console_write(fmt::format("  {:<12}{}{}\n", label, detail.empty() ? "" : " ", detail));
}

void print_console_error(const std::string& message)
{
    finish_simulation_progress();
    fmt::print(stderr, "\n  ERROR       {}\n", message);
}

void set_simulation_progress_origin(index_t steps_done)
{
    progress_origin = steps_done;
}

void print_simulation_progress(index_t step, index_t total_steps)
{
    if (!should_print_step_marker() || total_steps <= 0)
        return;

    // Interactive rendering goes straight to the terminal rather than through
    // console_write, so the bar has to consult the mute itself. Without this a
    // silenced run leaves a bar standing under no section header, the header
    // having gone through the channel that is silent.
    {
        const std::lock_guard<std::mutex> lock(console_mutex);
        if (console_muted)
            return;
    }

    // The "Simulation" section header is printed by the run loop itself
    // (sim_loop.cpp), where it can precede the startup warnings; here the bar
    // only starts its clock.
    if (!progress_active) {
        progress_started = SteadyClock::now();
        progress_last_rendered = progress_started;
        progress_active = true;
        last_progress_step = static_cast<index_t>(-1);
    }

    // Keep rendering off the hot path. Interactive output is capped at 4 Hz;
    // redirected output emits at most about 20 records for the whole run.
    // All expensive formatting happens only after this gate.
    static const bool terminal = stdout_is_interactive();
    const auto now = SteadyClock::now();
    if (step != total_steps && step != progress_origin + 1) {
        if (terminal) {
            constexpr auto refresh_period = std::chrono::milliseconds(250);
            if (now - progress_last_rendered < refresh_period)
                return;
        } else {
            const index_t interval = std::max<index_t>(1, total_steps / 20);
            if (last_progress_step != static_cast<index_t>(-1) && step - last_progress_step < interval)
                return;
        }
    }

    const double elapsed = std::chrono::duration<double>(now - progress_started).count();
    const double fraction = std::clamp(static_cast<double>(step) / total_steps, 0.0, 1.0);
    const bool estimate_ready = elapsed >= 0.5;
    const index_t done = step > progress_origin ? step - progress_origin : 0;
    const double eta = estimate_ready && done > 0 ? elapsed * (total_steps - step) / done : -1.0;
    const std::string rate = estimate_ready ? fmt::format("{:5.1f} step/s", done / elapsed)
                                            : "   -- step/s";
    constexpr int width = 28;
    const int filled = static_cast<int>(std::round(fraction * width));
    const std::string bar = std::string(filled, '=') +
                            (filled < width ? ">" + std::string(width - filled - 1, ' ') : "");
    const std::string line = fmt::format(
        "  [{:<{}}] {:6.2f}%  {}/{}  elapsed {}  ETA {}  {}",
        bar, width, fraction * 100.0, step, total_steps,
        format_duration(elapsed), format_duration(eta), rate);
    if (terminal) {
        const std::lock_guard<std::mutex> lock(console_mutex);
        progress_line = line;
        draw_progress_line();
        std::fflush(stdout);
    } else {
        // Redirected output has no line to rewrite, so the bar is just another
        // message and goes out through the same sink as everything else.
        console_write(fmt::format("{}\n", line));
    }
    last_progress_step = step;
    progress_last_rendered = now;
}

void finish_simulation_progress()
{
    const std::lock_guard<std::mutex> lock(console_mutex);
    if (progress_on_screen)
        fmt::print("\n");
    progress_line.clear();
    // A note still set here stays visible on the bar's final line above -- if
    // the run died mid-archive, that line says so -- but must not leak into
    // the next bar this process starts.
    progress_note.clear();
    progress_on_screen = false;
    progress_active = false;
    last_render_width = 0;

    // A caller that never finished its last line would otherwise lose it.
    if (!pending_line.empty()) {
        fmt::print("{}\n", pending_line);
        pending_line.clear();
    }
    std::fflush(stdout);
}

void print_openpic_banner()
{
    console_write(R"(
  ===========================================
  OpenPIC 3.0
  3D Hybrid Particle-in-Cell Plasma Simulator
  ===========================================

)");
}

time_t elapsed_seconds()
{
    static time_t start = time(0);
    return (time(0) - start);
}

std::string create_out_file_name(const std::string& prefix, const std::string& type_name, index_t step)
{
    static size_t time_steps_width = fmt::formatted_size("{}", PIC::Config::time_steps());
    return fmt::format("{}_{}_{:0{}}.dat", prefix, type_name, step, time_steps_width);
}
