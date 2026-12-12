#include "io/checkpoint.h"
#include "core/particle_mover.h"
#include "core/run_diagnostics.h"
#include "io/binary_io.h"
#include "io/io_utilities.h"
#include "lua/use_lua.h"
#include "mpi/mpi_runtime.h"
#include "particles/particle_groups.h"

#include <algorithm>
#include <atomic>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <fmt/core.h>

#ifdef _WIN32
// windows.h is here for GetModuleFileNameW: the program's own file, whose hash
// the checkpoint records.
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#elif defined(__APPLE__)
#include <mach-o/dyld.h>
#endif

namespace PIC::Checkpoint {

namespace {

constexpr char          magic[16]      = "OPENPIC-CKPT-01";
// 2: the code identity (code_identity below) follows the step.
// 3: the previous raw deposit rides along, which the next step's push field is
//    built from (sim_loop.cpp, step 6); so do the held push-stage fields, though
//    each step refills them before use.
// 4: current and previous compatible-particle mass deposits are serialized;
//    derived coupling caches are rebuilt. Earlier formats are rejected.
constexpr std::uint32_t format_version = 4;
constexpr char          end_marker[8]  = "CKPTEND";

// Files the engine itself appends to, row by row, across steps. The case
// script names its own through opic_checkpoint_save().
const char* const engine_appended_files[] = {"energy_kin.txt", "whistler_margin.txt", "div_b.txt"};

Options           current_options;
std::atomic<bool> interrupted{false};

void on_interrupt(int)
{
    interrupted.store(true);
    // The next Ctrl+C is the default one and ends the process at once.
    std::signal(SIGINT, SIG_DFL);
#ifdef _WIN32
    // Windows runs the handler on a thread of its own, where writing is safe.
    std::fputs("\n  Ctrl+C: the run stops after this step and writes a checkpoint;"
               " Ctrl+C again aborts without one.\n",
               stderr);
#endif
}

static_assert(std::is_trivially_copyable_v<Cell>, "the grid is written as the bytes of its cells");
static_assert(std::is_trivially_copyable_v<Particle>, "particles are written as their bytes");

// The 36 buffers in the existing format-3 workspace layout. Some carry a quantity from
// one step into the next (electron_energy, joule_energy); the rest are rebuilt
// before they are read. Keep this serialized sequence unchanged. The four
// later ohm_pair_midpoint_samples buffers are an explicit rebuild-only exception:
// Pair4 overwrites every interior cache entry before its gather, and two live
// endpoints can only refer to interior entries. read() clears these caches
// after code/config validation. They add no state to format 3.
// The size check still rejects unclassified new workspace members.
template <class Visit> void for_each_workspace_buffer(SolverWorkspace& w, Visit&& visit)
{
    // ion_push_E is also rebuild-only: every trial/accepted particle field is
    // evaluated by calc_electric_field after restart, before the scope reads it.
    static_assert(sizeof(SolverWorkspace) == (36 + 4 + 1 + 1) * sizeof(std::vector<double>),
                  "SolverWorkspace gained or lost a member: classify its checkpoint/rebuild behavior");
    static_assert(sizeof(w.ohm_pair_midpoint_samples) == 4 * sizeof(std::vector<double>),
                  "the four Pair4 midpoint caches are the explicit format-3 exclusion");
    static_assert(sizeof(w.ion_push_E) == sizeof(std::vector<double>),
                  "ion_push_E is the additional rebuild-only format-3 exclusion");
    visit(w.deposited_face_momentum, "deposited_face_momentum");
    visit(w.previous_deposit, "previous_deposit");
    visit(w.previous_mass_deposit, "previous_mass_deposit");
    visit(w.held_E, "held_E");
    visit(w.held_UE, "held_UE");
    visit(w.held_eta, "held_eta");
    visit(w.held_Te, "held_Te");
    visit(w.pstd_Ex_r, "pstd_Ex_r");
    visit(w.pstd_Ey_r, "pstd_Ey_r");
    visit(w.pstd_Ez_r, "pstd_Ez_r");
    visit(w.pstd_Ex_c, "pstd_Ex_c");
    visit(w.pstd_Ey_c, "pstd_Ey_c");
    visit(w.pstd_Ez_c, "pstd_Ez_c");
    visit(w.pstd_dBx_c, "pstd_dBx_c");
    visit(w.pstd_dBy_c, "pstd_dBy_c");
    visit(w.pstd_dBz_c, "pstd_dBz_c");
    visit(w.pstd_dBx_r, "pstd_dBx_r");
    visit(w.pstd_dBy_r, "pstd_dBy_r");
    visit(w.pstd_dBz_r, "pstd_dBz_r");
    visit(w.hyper_current, "hyper_current");
    visit(w.hyper_efield, "hyper_efield");
    visit(w.curl_src_E, "curl_src_E");
    visit(w.curl_src_B, "curl_src_B");
    visit(w.ohm_face_current, "ohm_face_current");
    visit(w.ohm_edge_first, "ohm_edge_first");
    visit(w.ohm_edge_second, "ohm_edge_second");
    visit(w.ohm_edge_cubic, "ohm_edge_cubic");
    visit(w.ohm_face_inverse_sqrt_density, "ohm_face_inverse_sqrt_density");
    visit(w.ohm_face_density, "ohm_face_density");
    visit(w.b_at_piece_start, "b_at_piece_start");
    visit(w.te_smooth, "te_smooth");
    visit(w.te_pass_a, "te_pass_a");
    visit(w.te_pass_b, "te_pass_b");
    visit(w.electron_energy, "electron_energy");
    visit(w.electron_energy_next, "electron_energy_next");
    visit(w.joule_energy, "joule_energy");
    visit(w.face_dissipation, "face_dissipation");
}

void write_grid(std::ostream& out, const Grid& grid)
{
    BinaryIO::write_pod<std::uint64_t>(out, grid.size_x());
    BinaryIO::write_pod<std::uint64_t>(out, grid.size_y());
    BinaryIO::write_pod<std::uint64_t>(out, grid.size_z());
    BinaryIO::write_pod(out, grid.step());
    BinaryIO::write_pod<std::uint64_t>(out, grid.raw_size());
    out.write(reinterpret_cast<const char*>(&grid.raw_get_unchecked(0)),
              static_cast<std::streamsize>(sizeof(Cell) * grid.raw_size()));
    BinaryIO::require_stream(out, "write");
    // Only deposited state is serialized. Pair/contract caches are rebuilt.
    const std::vector<std::array<double,27>> empty;
    BinaryIO::write_vector(out,grid.particle_mass?grid.particle_mass->moments:empty);

}

void read_grid(std::istream& in, Grid& grid)
{
    const auto nx = BinaryIO::read_pod<std::uint64_t>(in);
    const auto ny = BinaryIO::read_pod<std::uint64_t>(in);
    const auto nz = BinaryIO::read_pod<std::uint64_t>(in);
    const auto h  = BinaryIO::read_pod<double>(in);
    const auto n  = BinaryIO::read_pod<std::uint64_t>(in);
    if (nx != grid.size_x() || ny != grid.size_y() || nz != grid.size_z() || h != grid.step()
        || n != grid.raw_size())
        throw std::runtime_error(fmt::format("checkpoint: it holds a {}x{}x{} grid with h = {}, the script built "
                                             "{}x{}x{} with h = {}",
                                             nx, ny, nz, h, grid.size_x(), grid.size_y(), grid.size_z(),
                                             grid.step()));
    in.read(reinterpret_cast<char*>(&grid.raw_get_unchecked(0)), static_cast<std::streamsize>(sizeof(Cell) * n));
    BinaryIO::require_stream(in, "read: the file is truncated");
    std::vector<std::array<double,27>> mass;
    BinaryIO::read_vector(in,mass,"particle_mass_moments");
    grid.particle_mass.reset();
    if(!mass.empty()){
        if(mass.size()!=grid.raw_size())throw std::runtime_error("checkpoint: particle mass grid size mismatch");
        grid.particle_mass.emplace();grid.particle_mass->moments=std::move(mass);
        grid.particle_mass->dirty=true;
    }

}

// The accumulators of Config::Parameters that the solvers add to every step.
void write_ledgers(std::ostream& out, const Config::Parameters& p)
{
    BinaryIO::write_pod(out, p.resistive_dissipation);
    BinaryIO::write_pod(out, p.hyper_magnetic_energy_change);
    BinaryIO::write_pod(out, p.electron_energy_floor_input);
    BinaryIO::write_pod(out, p.electron_heat_dropped);
}

void read_ledgers(std::istream& in, Config::Parameters& p)
{
    BinaryIO::read_pod(in, p.resistive_dissipation);
    BinaryIO::read_pod(in, p.hyper_magnetic_energy_change);
    BinaryIO::read_pod(in, p.electron_energy_floor_input);
    BinaryIO::read_pod(in, p.electron_heat_dropped);
}

bool lua_function_defined(const char* name)
{
    const sol::object object = get_lua_state()[name];
    return object.get_type() == sol::type::function;
}

struct LuaSnapshot
{
    std::string              state;
    std::vector<std::string> appended_files;
};

LuaSnapshot lua_save()
{
    sol::protected_function        save   = get_lua_state()["opic_checkpoint_save"];
    sol::protected_function_result result = save();
    if (!result.valid()) {
        const sol::error error = result;
        throw std::runtime_error(std::string("checkpoint: opic_checkpoint_save() failed: ") + error.what());
    }
    sol::table  table = result;
    LuaSnapshot snapshot;
    snapshot.state                  = table.get<std::string>("state");
    sol::optional<sol::table> files = table["appended_files"];
    if (files)
        for (size_t i = 1; i <= files->size(); ++i)
            snapshot.appended_files.push_back(files->get<std::string>(i));
    return snapshot;
}

void lua_restore(const std::string& state)
{
    sol::protected_function        restore = get_lua_state()["opic_checkpoint_restore"];
    sol::protected_function_result result  = restore(state);
    if (!result.valid()) {
        const sol::error error = result;
        throw std::runtime_error(std::string("checkpoint: opic_checkpoint_restore() failed: ") + error.what());
    }
}

// The length of each appended file at the checkpoint, -1 where it did not
// exist yet.
std::vector<std::pair<std::string, std::int64_t>> appended_file_lengths(const std::vector<std::string>& script_files)
{
    std::vector<std::string> names(std::begin(engine_appended_files), std::end(engine_appended_files));
    for (const std::string& name : script_files)
        if (std::find(names.begin(), names.end(), name) == names.end())
            names.push_back(name);

    std::vector<std::pair<std::string, std::int64_t>> lengths;
    for (const std::string& name : names) {
        std::error_code ec;
        const bool      exists = std::filesystem::is_regular_file(name, ec);
        lengths.emplace_back(name, exists ? static_cast<std::int64_t>(std::filesystem::file_size(name)) : -1);
    }
    return lengths;
}

// Rows written after the checkpoint belong to steps the resumed run makes
// again; left in place they would appear twice.
void cut_back_appended_files(const std::vector<std::pair<std::string, std::int64_t>>& lengths)
{
    for (const auto& [name, length] : lengths) {
        std::error_code ec;
        if (!std::filesystem::is_regular_file(name, ec))
            continue;
        const auto now = static_cast<std::int64_t>(std::filesystem::file_size(name));
        if (length < 0) {
            std::filesystem::remove(name);
        } else if (now > length) {
            std::filesystem::resize_file(name, static_cast<std::uintmax_t>(length));
        } else if (now < length) {
            console_write(fmt::format("  WARNING: {} is shorter than at the checkpoint ({} < {} bytes); "
                                      "its earlier rows are missing.\n",
                                      name, now, length));
        }
    }
}

std::vector<std::string> split_lines(const std::string& text)
{
    std::vector<std::string> lines;
    std::istringstream       stream(text);
    for (std::string line; std::getline(stream, line);)
        lines.push_back(line);
    return lines;
}

[[noreturn]] void refuse_changed_configuration(const std::string& saved, const std::string& now)
{
    const auto a = split_lines(saved);
    const auto b = split_lines(now);
    size_t     i = 0;
    while (i < a.size() && i < b.size() && a[i] == b[i])
        ++i;
    throw std::runtime_error(fmt::format(
        "checkpoint: the script now builds a different configuration than the one the checkpoint was written "
        "under.\n  checkpoint: {}\n  now:        {}\nA resume must continue the same run; only the number of "
        "steps may change.",
        i < a.size() ? a[i] : "(end)", i < b.size() ? b[i] : "(end)"));
}

// A resume must also run the same code, and the configuration fingerprint
// cannot see that: a rebuilt program or an edited library module builds the
// same parameters and then computes different steps. The first part of the run
// would come from one scheme and the rest from another, with nothing in the
// outputs to show where. So the checkpoint records a hash of the program file
// and of every Lua module the script loaded from a file, and a resume refuses
// when any of them differs. The case script itself is not among them: what it
// builds is already compared line by line.

// FNV-1a, 64 bits. It tells an edited file from the original, which is all
// that is asked of it; it is not a defence against a forged one.
std::string file_hash(const std::filesystem::path& path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("checkpoint: cannot read " + path.string() + " to compare it with the checkpoint");
    std::uint64_t     hash = 14695981039346656037ull;
    std::vector<char> buffer(std::size_t{1} << 20);
    while (in) {
        in.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
        for (std::streamsize i = 0; i < in.gcount(); ++i) {
            hash ^= static_cast<unsigned char>(buffer[static_cast<std::size_t>(i)]);
            hash *= 1099511628211ull;
        }
    }
    if (in.bad())
        throw std::runtime_error("checkpoint: reading " + path.string() + " failed");
    return fmt::format("{:016x}", hash);
}

std::filesystem::path program_path()
{
#ifdef _WIN32
    std::wstring buffer(32768, L'\0');
    const DWORD  length = GetModuleFileNameW(nullptr, buffer.data(), static_cast<DWORD>(buffer.size()));
    if (length == 0 || length >= buffer.size())
        throw std::runtime_error("checkpoint: cannot find the program's own file");
    buffer.resize(length);
    return std::filesystem::path(buffer);
#elif defined(__APPLE__)
    std::uint32_t size = 0;
    _NSGetExecutablePath(nullptr, &size);
    std::string buffer(size, '\0');
    if (_NSGetExecutablePath(buffer.data(), &size) != 0)
        throw std::runtime_error("checkpoint: cannot find the program's own file");
    return std::filesystem::canonical(buffer.c_str());
#else
    return std::filesystem::read_symlink("/proc/self/exe");
#endif
}

// The file require() finds for `name` on the current module path; empty for
// a module that is not a Lua file there (the standard libraries, C modules).
std::string module_file(const std::string& name)
{
    sol::state&                    lua        = get_lua_state();
    sol::protected_function        searchpath = lua["package"]["searchpath"];
    const std::string              path       = lua["package"]["path"];
    sol::protected_function_result found      = searchpath(name, path);
    if (!found.valid() || found.get_type() != sol::type::string)
        return {};
    return found.get<std::string>();
}

// One line for the program and one per loaded module, names sorted.
std::string code_identity()
{
    std::string              text = "program " + file_hash(program_path()) + '\n';
    std::vector<std::string> names;
    const sol::table         loaded = get_lua_state()["package"]["loaded"];
    loaded.for_each([&](const sol::object& key, const sol::object&) {
        if (key.get_type() == sol::type::string)
            names.push_back(key.as<std::string>());
    });
    std::sort(names.begin(), names.end());
    for (const std::string& name : names) {
        const std::string file = module_file(name);
        if (!file.empty())
            text += "module " + name + ' ' + file_hash(file) + '\n';
    }
    return text;
}

// Only what the checkpoint recorded is compared: a module the run has not
// loaded yet when it is resumed is still looked up and checked.
void require_same_code(const std::string& saved)
{
    for (const std::string& line : split_lines(saved)) {
        const size_t      first = line.find(' ');
        const size_t      last  = line.rfind(' ');
        const std::string kind  = line.substr(0, first);
        const std::string hash  = line.substr(last + 1);
        if (kind == "program") {
            const auto path = program_path();
            if (file_hash(path) != hash)
                throw std::runtime_error(fmt::format(
                    "checkpoint: it was written by another build of the program than {}.\nA resume must continue "
                    "the run with the code that began it. Resume with the executable that wrote the checkpoint "
                    "(sim/opic-session keeps a copy of it for the whole run), or start the run anew.",
                    path.string()));
        } else if (kind == "module") {
            const std::string name = line.substr(first + 1, last - first - 1);
            const std::string file = module_file(name);
            if (file.empty())
                throw std::runtime_error(fmt::format(
                    "checkpoint: the run was written with the Lua module {}, which is no longer on the module "
                    "path.\nResume with the library that wrote the checkpoint (sim/opic-session keeps a copy of it "
                    "for the whole run), or start the run anew.",
                    name));
            if (file_hash(file) != hash)
                throw std::runtime_error(fmt::format(
                    "checkpoint: the Lua module {} ({}) has changed since the checkpoint was written.\nA resume must "
                    "continue the run with the code that began it. Resume with the library that wrote the "
                    "checkpoint (sim/opic-session keeps a copy of it for the whole run), or start the run anew.",
                    name, file));
        }
    }
}

} // namespace

void configure(const Options& options)
{
    current_options = options;
    interrupted.store(false);
}

const Options& options()
{
    return current_options;
}

bool active()
{
    return current_options.resume || current_options.stop_at.has_value() || current_options.stop_after_step != 0;
}

std::chrono::system_clock::time_point next_local_time(const std::string& hh_mm)
{
    int  hours = -1, minutes = -1;
    char colon = 0, extra = 0;
    std::istringstream stream(hh_mm);
    stream >> hours >> colon >> minutes;
    const bool trailing = static_cast<bool>(stream >> extra);
    if (!stream.eof() || trailing || colon != ':' || hours < 0 || hours > 23 || minutes < 0 || minutes > 59)
        throw std::runtime_error("-stop-at expects a local time HH:MM, e.g. 23:00; got \"" + hh_mm + "\"");

    const std::time_t now = std::time(nullptr);
    std::tm           local{};
#ifdef _WIN32
    localtime_s(&local, &now);
#else
    localtime_r(&now, &local);
#endif
    for (int day = 0; day < 2; ++day) {
        std::tm target = local;
        target.tm_mday += day;
        target.tm_hour  = hours;
        target.tm_min   = minutes;
        target.tm_sec   = 0;
        target.tm_isdst = -1;
        const std::time_t when = std::mktime(&target);
        if (when > now)
            return std::chrono::system_clock::from_time_t(when);
    }
    throw std::runtime_error("-stop-at: cannot place " + hh_mm + " in local time");
}

void require_supported(const Config::Parameters& params)
{
    if (Mpi::enabled())
        throw std::runtime_error("checkpoint: not available under MPI; every rank holds its own particles");
    if (params.save_energy_budget)
        throw std::runtime_error(
            "checkpoint: not available with save_energy_budget; the budget keeps state the checkpoint does not carry");
    const char* stages = std::getenv("OPENPIC_NATIVE_STAGE_DIAGNOSTICS");
    if (stages && std::string(stages) != "0")
        throw std::runtime_error("checkpoint: not available with OPENPIC_NATIVE_STAGE_DIAGNOSTICS");
    for (const char* name : {"opic_checkpoint_save", "opic_checkpoint_restore"})
        if (!lua_function_defined(name))
            throw std::runtime_error(fmt::format(
                "checkpoint: the case script defines no {}(); its state between steps (the inflow of a moving "
                "background, for one) would be lost. sim/lib/groups/callbacks.lua defines both.",
                name));
}

void install_interrupt_handler()
{
    std::signal(SIGINT, on_interrupt);
}

bool stop_requested(index_t step)
{
    if (interrupted.load())
        return true;
    if (current_options.stop_after_step != 0 && step >= current_options.stop_after_step)
        return true;
    return current_options.stop_at && std::chrono::system_clock::now() >= *current_options.stop_at;
}

std::string configuration_fingerprint()
{
    Config::Parameters& params = Config::parameters();
    const index_t       steps  = params.time_steps;
    const index_t       step   = params.current_time_step;
    params.time_steps          = 0;
    params.current_time_step   = 0;
    std::ostringstream text;
    try {
        const ScopedExactNumbers exact;
        Config::to_stream(text);
    } catch (...) {
        params.time_steps        = steps;
        params.current_time_step = step;
        throw;
    }
    params.time_steps        = steps;
    params.current_time_step = step;

    for (const auto* group : ParticleGroups::groups_by_id_table())
        if (group)
            text << fmt::format("\ngroup {} {} charge={:.17g} mass={:.17g} boundary={}", group->id, group->name,
                                group->charge, group->mass, static_cast<int>(group->boundary_kind));
    return text.str();
}

void write(const RunState& state, index_t step, const std::string& fingerprint)
{
    const auto started = std::chrono::steady_clock::now();
    console_write(fmt::format("\n  Writing checkpoint after step {} ...\n", step));

    const LuaSnapshot lua = lua_save();
    state.magnetic.flush();
    const auto lengths = appended_file_lengths(lua.appended_files);

    const std::filesystem::path final_path(file_name);
    const std::filesystem::path temp_path(std::string(file_name) + ".tmp");
    {
        std::ofstream out(temp_path, std::ios::binary | std::ios::trunc);
        if (!out)
            throw std::runtime_error("checkpoint: cannot create " + temp_path.string());
        out.write(magic, sizeof magic);
        BinaryIO::write_pod(out, format_version);
        BinaryIO::write_pod<std::uint64_t>(out, sizeof(Cell));
        BinaryIO::write_pod<std::uint64_t>(out, sizeof(Particle));
        BinaryIO::write_pod<std::uint64_t>(out, step);
        BinaryIO::write_string(out, code_identity());
        BinaryIO::write_string(out, fingerprint);

        write_grid(out, state.grid);
        state.particles.save_state(out);
        for_each_workspace_buffer(state.workspace,
                                  [&](const auto& buffer, const char*) { BinaryIO::write_vector(out, buffer); });
        write_ledgers(out, Config::parameters());
        save_removal_window(out);
        save_whistler_window(out);
        state.magnetic.save_state(out);
        BinaryIO::write_string(out, lua.state);

        BinaryIO::write_pod<std::uint64_t>(out, lengths.size());
        for (const auto& [name, length] : lengths) {
            BinaryIO::write_string(out, name);
            BinaryIO::write_pod(out, length);
        }
        out.write(end_marker, sizeof end_marker);
        out.close();
        if (out.fail())
            throw std::runtime_error("checkpoint: cannot finish writing " + temp_path.string()
                                     + " (is the disk full?)");
    }
    // Only a complete file replaces the previous checkpoint.
    std::filesystem::rename(temp_path, final_path);

    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    const double gib     = static_cast<double>(std::filesystem::file_size(final_path)) / (1024.0 * 1024.0 * 1024.0);
    console_write(fmt::format("  Checkpoint written: {} ({:.2f} GiB, {:.0f} s)\n",
                              std::filesystem::absolute(final_path).string(), gib, seconds));
    Config::logger() << "Checkpoint written after step " << step << " to " << file_name << '\n';
    Config::logger().flush();
}

void discard_stale()
{
    std::error_code ec;
    std::filesystem::remove(std::string(file_name) + ".tmp", ec);
    if (!std::filesystem::exists(file_name))
        return;
    if (!std::filesystem::remove(file_name, ec) || ec)
        throw std::runtime_error(fmt::format("checkpoint: the run is finished, but the stale {} cannot be deleted: {}",
                                             std::filesystem::absolute(file_name).string(), ec.message()));
    console_write(fmt::format("  Run finished: deleted the earlier session's {}\n", file_name));
    Config::logger() << "Run finished: deleted the earlier session's " << file_name << '\n';
}

index_t read(const RunState& state, const std::string& fingerprint)
{
    std::ifstream in(file_name, std::ios::binary);
    if (!in)
        throw std::runtime_error(fmt::format("-resume: there is no {} in {}", file_name,
                                             std::filesystem::current_path().string()));
    console_write(fmt::format("\n  Reading checkpoint {} ...\n", std::filesystem::absolute(file_name).string()));

    char head[sizeof magic] = {};
    in.read(head, sizeof head);
    if (!in || std::memcmp(head, magic, sizeof magic) != 0)
        throw std::runtime_error(std::string("checkpoint: ") + file_name + " is not an OpenPIC checkpoint");
    const auto version = BinaryIO::read_pod<std::uint32_t>(in);
    // Named apart from the generic refusal: this is the old format a running
    // session is likely to meet, and continuing it is not only a layout
    // question -- the run it holds was made with the push field of the lagging
    // moments, and a continuation would join two schemes in one run.
    if (version == 2)
        throw std::runtime_error("checkpoint: written before the ion push field was time-centred (format 2). "
                                 "It holds no previous deposit, and the steps before it used the old push field, "
                                 "so this build cannot continue it; resume with the executable that wrote it "
                                 "(a session keeps its own copy) or start the case afresh");
    if (version != format_version)
        throw std::runtime_error("checkpoint: written by another version of the format");
    if (BinaryIO::read_pod<std::uint64_t>(in) != sizeof(Cell)
        || BinaryIO::read_pod<std::uint64_t>(in) != sizeof(Particle))
        throw std::runtime_error("checkpoint: written by a build with another cell or particle layout; "
                                 "resume with the executable that wrote it");
    const auto step = static_cast<index_t>(BinaryIO::read_pod<std::uint64_t>(in));
    // The code first: a changed program may also build its configuration text
    // differently, and the refusal should name the cause, not the symptom.
    require_same_code(BinaryIO::read_string(in));
    const std::string saved_fingerprint = BinaryIO::read_string(in);
    if (saved_fingerprint != fingerprint)
        refuse_changed_configuration(saved_fingerprint, fingerprint);

    // Initial case construction may already have filled these derived caches.
    // Format 3 carries no bytes for them; Pair4 rebuilds all readable entries
    // from the restored grid before use, even when this workspace is reused.
    for (auto& cache : state.workspace.ohm_pair_midpoint_samples) {
        cache.clear();
        cache.shrink_to_fit();
    }
    state.workspace.ion_push_E.clear();
    read_grid(in, state.grid);
    state.particles.load_state(in);
    for_each_workspace_buffer(state.workspace,
                              [&](auto& buffer, const char* name) { BinaryIO::read_vector(in, buffer, name); });
    read_ledgers(in, Config::parameters());
    load_removal_window(in);
    load_whistler_window(in);
    state.magnetic.resume(in);
    const std::string lua_state = BinaryIO::read_string(in);

    std::vector<std::pair<std::string, std::int64_t>> lengths(
        static_cast<size_t>(BinaryIO::read_pod<std::uint64_t>(in)));
    for (auto& [name, length] : lengths) {
        name = BinaryIO::read_string(in);
        BinaryIO::read_pod(in, length);
    }
    char tail[sizeof end_marker] = {};
    in.read(tail, sizeof tail);
    if (!in || std::memcmp(tail, end_marker, sizeof end_marker) != 0)
        throw std::runtime_error("checkpoint: the file is damaged (no end marker)");

    lua_restore(lua_state);
    cut_back_appended_files(lengths);
    Config::set_current_time_step(step);

    console_write(fmt::format("  Resumed after step {}\n", step));
    Config::logger() << "\nResumed from " << file_name << " after step " << step << '\n';
    return step;
}

} // namespace PIC::Checkpoint
