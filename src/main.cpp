#include "config/config.h"
#include "lua/use_lua.h"
#include "lua/bind_to_lua.h"
#include "io/io_utilities.h"
#include "particles/particles.h"
#include "grid/grid.h"
#include "core/simulate.h"
#include "io/checkpoint.h"
#include "mpi/mpi_runtime.h"

#include <fmt/core.h>

#include <chrono>
#include <stdexcept>
#include <string>

namespace {

struct CommandLine
{
    bool                     mpi_enabled = false;
    bool                     check_input = false;
    const char*              lua_script  = nullptr;
    PIC::Checkpoint::Options checkpoint;
};

double parse_hours(const std::string& text)
{
    size_t used  = 0;
    double hours = 0.0;
    try {
        hours = std::stod(text, &used);
    } catch (const std::exception&) {
        used = 0;
    }
    if (used != text.size() || !(hours > 0.0))
        throw std::runtime_error("-stop-after expects a positive number of hours, e.g. 9.5; got \"" + text + "\"");
    return hours;
}

index_t parse_step(const std::string& text)
{
    size_t    used = 0;
    long long step = 0;
    try {
        step = std::stoll(text, &used);
    } catch (const std::exception&) {
        used = 0;
    }
    if (used != text.size() || step <= 0)
        throw std::runtime_error("-stop-after-step expects a positive step number, e.g. 260; got \"" + text + "\"");
    return static_cast<index_t>(step);
}

CommandLine parse_command_line(int argc, char* argv[])
{
    CommandLine command_line;

    const auto value_of = [&](int& i, const std::string& option) -> std::string {
        if (i + 1 >= argc)
            throw std::runtime_error(option + " needs a value.");
        return argv[++i];
    };

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "-mpi") {
            command_line.mpi_enabled = true;
        } else if (arg == "-check-input") {
            command_line.check_input = true;
        } else if (arg == "-resume") {
            command_line.checkpoint.resume = true;
        } else if (arg == "-stop-at") {
            command_line.checkpoint.stop_at = PIC::Checkpoint::next_local_time(value_of(i, arg));
        } else if (arg == "-stop-after") {
            const double hours = parse_hours(value_of(i, arg));
            command_line.checkpoint.stop_at =
                std::chrono::system_clock::now()
                + std::chrono::duration_cast<std::chrono::system_clock::duration>(
                    std::chrono::duration<double, std::ratio<3600>>(hours));
        } else if (arg == "-stop-after-step") {
            command_line.checkpoint.stop_after_step = parse_step(value_of(i, arg));
        } else if (!command_line.lua_script) {
            command_line.lua_script = argv[i];
        } else {
            throw std::runtime_error("Too many command-line arguments.");
        }
    }

    const PIC::Checkpoint::Options& c = command_line.checkpoint;
    if (command_line.mpi_enabled && (c.resume || c.stop_at || c.stop_after_step != 0))
        throw std::runtime_error("-resume, -stop-at, -stop-after and -stop-after-step are not available with -mpi.");
    if (command_line.check_input && (c.resume || c.stop_at || c.stop_after_step != 0))
        throw std::runtime_error("-check-input cannot be combined with -resume, -stop-at, -stop-after or -stop-after-step.");

    return command_line;
}

void print_usage(bool wait_for_key)
{
    std::cerr << "Usage: open-pic [-mpi] [-check-input] [-stop-at HH:MM | -stop-after HOURS] [-stop-after-step N] [-resume] "
                 "<setup-script.lua>\n"
                 "\nOptions:\n"
                 "  -mpi                Run under MPI (launch with mpiexec/mpirun)\n"
                 "  -check-input        Execute and validate setup, then exit without simulation timesteps\n"
                 "  -stop-at HH:MM      At that local time finish the step, write checkpoint.opic, exit\n"
                 "  -stop-after HOURS   The same, that many hours after the start\n"
                 "  -stop-after-step N  The same, after step N of the run (counted from its start)\n"
                 "  -resume             Continue from checkpoint.opic in the current directory\n"
                 "  With a stop/resume option, Ctrl+C writes the checkpoint after the current step;\n"
                 "  a second Ctrl+C exits at once.\n";
    if (wait_for_key && stdin_is_interactive()) {
        // Only meaningful for a double-clicked serial run, where the console
        // window would otherwise close before the message can be read; an
        // MPI launch (mpiexec) has no single interactive console to wait on,
        // and a batch job with redirected stdin must never block on a prompt.
        std::cerr << "Press any key to exit ...";
        std::cin.get();
    }
}

} // namespace

int main(int argc, char* argv[])
{
    bool mpi_requested = false;
    int  exit_code     = 0;

    try {
        CommandLine command_line = parse_command_line(argc, argv);
        mpi_requested            = command_line.mpi_enabled;

        if (!command_line.lua_script) {
            print_usage(!mpi_requested);
            return -1;
        }

        PIC::Checkpoint::configure(command_line.checkpoint);
        // A resumed session continues the log of the sessions before it.
        if (command_line.checkpoint.resume)
            PIC::Config::set_logger_append(true);

        if (mpi_requested) {
            // MPI_Init must precede all other MPI calls, including any that print output.
            PIC::Mpi::init(&argc, &argv);
            PIC::Config::parameters().process_rank = PIC::Mpi::rank();
            PIC::Config::parameters().process_num  = PIC::Mpi::size();
        }

        // In replicated-grid MPI mode every rank runs this whole function, so
        // all console/log output not specific to a single rank is gated on
        // is_root() to avoid N-way duplicated banners, prompts, and logs.
        if (PIC::Mpi::is_root())
            print_openpic_banner();

        auto& lua = get_lua_state();

        Particles particles;
        Grid      grid;
        if (mpi_requested)
            // Partition must be set before bind_to_lua so that Lua injection callbacks
            // see the correct process_idx and skip particle creation on non-owner ranks.
            particles.use_rank_partition(PIC::Mpi::rank(), PIC::Mpi::size());

        if (PIC::Mpi::is_root()) {
            print_console_status("Config", command_line.lua_script);
            // Both facts are known before the Lua script runs, so the two
            // status rows come out together instead of "Mode" surfacing after
            // the whole Lua setup block.
            print_console_status("Mode", mpi_requested
                ? fmt::format("MPI ({} ranks)", PIC::Config::parameters().process_num)
                : "serial");
        }

        if (!bind_to_lua(lua, command_line.lua_script, grid, particles)) {
            if (PIC::Mpi::is_root()) {
                print_console_error("Lua configuration failed.");
                // Interactive pause only makes sense for a serial, console-attached
                // run; under MPI, Mpi::abort below tears down all ranks instead,
                // and with redirected stdin the prompt would hang a batch job.
                if (!mpi_requested && stdin_is_interactive()) {
                    std::cerr << "\nPress any key to exit ...";
                    std::cin.get();
                }
            }
            if (mpi_requested)
                PIC::Mpi::abort(-1);
            return -1;
        }

        if (PIC::Mpi::is_root()) {
            // Formatted into a string first: the parameter dump is many lines
            // long, and console_write is the only writer that knows about the
            // progress bar (see io_utilities.h).
            std::ostringstream params_text;
            PIC::Config::to_stream(params_text);
            console_write(params_text.str());

            std::ofstream ofs_params("opic_config.txt");
            if (ofs_params) {
                ofs_params << std::boolalpha;
                PIC::Config::to_stream(ofs_params);
                PIC::Config::constants_to_stream(ofs_params);
            }
        }

        if (command_line.check_input) {
            // The production Lua bindings and post-script validation above run
            // normally. Deliberately do not enter simulate(), even for step 0.
            // Fall through to the shared MPI finalization below.
            if (PIC::Mpi::is_root()) {
                console_write("\n  INPUT OK    Setup initialized and validated; no simulation timesteps executed.\n");
                PIC::Config::logger() << "\nInput check completed; simulate() was not called.\n";
            }
        } else {
            time_t start_time = elapsed_seconds();

            // simulate() handles both modes itself via Mpi::enabled().
            const PIC::SimulationOutcome outcome = PIC::simulate(grid, particles);

            time_t run_time = (elapsed_seconds() - start_time);

            if (PIC::Mpi::is_root()) {
                finish_simulation_progress();
                if (outcome == PIC::SimulationOutcome::Checkpointed) {
                    console_write(fmt::format("\n  STOPPED     Session ended after {} at step {} of {}; "
                                              "continue with -resume from this directory.\n",
                                              format_duration(static_cast<double>(run_time)),
                                              PIC::Config::current_time_step(), PIC::Config::time_steps()));
                    PIC::Config::logger() << "\nSession time: " << run_time << " sec.\nCheckpointed.\n";
                } else {
                    console_write(fmt::format("\n  SUCCESS     Simulation completed in {}\n",
                                              format_duration(static_cast<double>(run_time))));
                    PIC::Config::logger() << "\nRun time: " << run_time << " sec.\nFinished!";
                }
            }
        }
    } catch (const sol::error& e) {
        // sol::error derives from std::exception, so it must be caught first;
        // e.what() already holds the full Lua error message (sol2 copies it
        // into the exception at throw time), so no separate Lua-stack read
        // is needed or safe this far from the original throw site.
        if (PIC::Mpi::is_root()) {
            log(e.what(), false);
            print_console_error(e.what());
        }
        // Mpi::abort broadcasts the error across all ranks; a bare return would
        // leave other ranks spinning indefinitely in MPI_Allreduce.
        if (mpi_requested)
            PIC::Mpi::abort(-1);
        exit_code = -1;
    } catch (const std::exception& e) {
        if (PIC::Mpi::is_root()) {
            log(e.what(), false);
            print_console_error(e.what());
        }
        if (mpi_requested)
            PIC::Mpi::abort(-1);
        exit_code = -1;
    } catch (...) {
        if (PIC::Mpi::is_root())
            print_console_error("An unknown error occurred.");
        if (mpi_requested)
            PIC::Mpi::abort(-1);
        exit_code = -1;
    }

    // All catch blocks fall through to here rather than returning directly,
    // so MPI_Finalize always runs for a rank that reached MPI_Init — skipping
    // it leaves the process hanging or corrupts the next MPI job on shared
    // hardware. The early "no script given" path returns before MPI_Init, so
    // it does not need this and returns directly above.
    if (mpi_requested)
        PIC::Mpi::finalize();

    return exit_code;
}
