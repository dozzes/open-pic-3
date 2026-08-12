#include "io/io_utilities.h"

#include <fmt/core.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <mutex>
#include <string>
#include <string_view>
#include <ctime>

#ifdef _WIN32
#include <io.h>
#else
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

// Wide enough to cover the longest bar line, so blanking it leaves nothing of
// the previous render behind.
constexpr int progress_line_width = 140;

// What the bar last put on the terminal, so a message can push it aside and
// then put it back exactly as it was. Empty whenever there is no bar to
// protect -- before the run, after it, and whenever output is redirected, where
// the bar is printed as ordinary whole lines and nothing is drawn in place.
std::string progress_line;
bool        progress_on_screen = false;

// A line still being assembled by its caller. Held back until its newline
// arrives so that the bar is never drawn over half a message.
std::string pending_line;

// Console output can come from a Lua callback on the main thread and from
// print_tm inside a parallel region, so the wipe/print/redraw sequence has to
// be indivisible.
std::mutex console_mutex;

void erase_progress_line()
{
    if (!progress_on_screen)
        return;
    fmt::print("\r{:<{}}\r", "", progress_line_width);
    progress_on_screen = false;
}

void draw_progress_line()
{
    if (progress_line.empty())
        return;
    fmt::print("\r{:<{}}", progress_line, progress_line_width);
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

void console_write(std::string_view text)
{
    const std::lock_guard<std::mutex> lock(console_mutex);

    pending_line.append(text);
    const size_t last_newline = pending_line.rfind('\n');
    if (last_newline == std::string::npos)
        return;

    publish(std::string_view(pending_line).substr(0, last_newline + 1));
    pending_line.erase(0, last_newline + 1);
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

void print_simulation_progress(index_t step, index_t total_steps)
{
    if (!should_print_step_marker() || total_steps <= 0)
        return;
    if (!progress_active) {
        progress_started = SteadyClock::now();
        progress_last_rendered = progress_started;
        progress_active = true;
        last_progress_step = static_cast<index_t>(-1);
        console_write("\n  Simulation\n");
    }

    // Keep rendering off the hot path. Interactive output is capped at 4 Hz;
    // redirected output emits at most about 20 records for the whole run.
    // All expensive formatting happens only after this gate.
    static const bool terminal = stdout_is_interactive();
    const auto now = SteadyClock::now();
    if (step != total_steps && step != 1) {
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
    const double eta = estimate_ready && step > 0 ? elapsed * (total_steps - step) / step : -1.0;
    const std::string rate = estimate_ready ? fmt::format("{:5.1f} step/s", step / elapsed)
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
    progress_on_screen = false;
    progress_active = false;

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
  OPEN-PIC  3.0
  3D Hybrid Particle-in-Cell Plasma Simulator
  ------------------------------------------------------------
  Institute of Radiophysics and Electronics, NAS RA
  irphe.am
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
