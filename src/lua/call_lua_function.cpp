#include "lua/call_lua_function.h"
#include "config/config.h"
#include "lua/use_lua.h"
#include "io/io_utilities.h"
#include "particles/particles.h"

#include <fmt/core.h>

#include <stdexcept>

ResistiveCallbackGuard::ResistiveCallbackGuard()
{
    const auto& params = PIC::Config::parameters();
    if (params.resistive_closure_kind != PIC::ResistiveClosureKind::Legacy)
        before_.emplace(params);
}

void ResistiveCallbackGuard::verify(const std::string& function_name) const
{
    if (before_ && !PIC::Config::parameters().same_resistive_configuration(*before_))
        throw std::domain_error(fmt::format(
            "Function '{}' changed the validated resistive configuration. "
            "Set closure parameters before startup; runtime callbacks may change fields, "
            "not the configured equations.", function_name));
}

namespace {

// Runs the hook and says whether it ran, printing the underlying reason itself:
// "not defined" and "raised" need different fixes in the case script, and only
// this frame knows which of the two happened. Internal on purpose -- see the
// header for why no caller may have the answer without acting on it.
bool call_lua_function(const char* func_name)
{
    auto&           lua = get_lua_state();
    sol::state_view sv(static_cast<lua_State*>(lua));

    try {
        sol::protected_function f = sv[func_name];
        if (!f.valid()) {
            console_write(fmt::format("Function '{}' not found in \"{}\"\n", func_name,
                                      PIC::Config::cfg_script_name()));
            return false;
        }

        const ResistiveCallbackGuard closure_guard;
        auto result = f();
        if (!result.valid()) {
            sol::error err = result;
            console_write(fmt::format("Lua Runtime Error in '{}': {}\n", func_name, err.what()));
            return false;
        }
        closure_guard.verify(func_name);
    } catch (const std::exception& e) {
        console_write(fmt::format("C++ Exception: {}\n", e.what()));
        return false;
    }
    return true;
}

} // unnamed namespace

void throw_lua_callback_error(const std::string& func_name)
{
    throw std::domain_error(fmt::format("Please check function \"{}\" in \"{}\" and restart.",
                                        func_name, PIC::Config::cfg_script_name()));
}

void require_lua_function(const char* func_name)
{
    // The reason is already on the console; the throw adds where to fix it.
    if (!call_lua_function(func_name))
        throw_lua_callback_error(func_name);
}

bool lua_validate_particle(const Particle& particle)
{
    // Taken here rather than at the call site, because the call site is inside
    // the OpenMP particle loop and there is exactly one interpreter; see
    // lua_access_mutex() for what happens without it and why the lock is one for
    // the whole program.
    const std::lock_guard<std::mutex> lock(lua_access_mutex());

    try {
        return ScriptBridge::Call<bool>(get_lua_state(), "validate_particle", particle);
    } catch (const std::exception& e) {
        // A hook that could not be called has not said no -- it has said
        // nothing. Reading the two as one answer is how a case that declares
        // custom cells and forgets the hook loses every particle that enters
        // one, quietly and at full speed (docs/audits/Code_Audit_2026-09-05.md, 3).
        // Missing and raising need different fixes in the case script, so the
        // reason travels with the throw; the caller cannot continue on either.
        throw std::domain_error(fmt::format(
            "Function <validate_particle()> failed in \"{}\": {}\n"
            "The case declares cells whose state is custom, and every particle in one is put to this "
            "function. Define it, or give those cells a state that does not ask.",
            PIC::Config::cfg_script_name(), e.what()));
    }
}
