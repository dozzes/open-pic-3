#pragma once

#include "lua/inc_lua.h"
#include <sol/sol.hpp>
#include <mutex>
#include <string>
#include <functional>

sol::state& get_lua_state();

// The one lock on the interpreter.
//
// There is a single interpreter for the whole run -- get_lua_state() above
// returns the same object to every caller -- and it is not reentrant: two
// threads inside it at once work on one stack and leave it in a state neither
// of them wrote. Most calls into a case script happen from the serial part of a
// step and need nothing. Two do not: the per-particle validity hook runs inside
// the OpenMP particle loop (core/check_particle.cpp) and a user save filter
// runs inside the OpenMP node loop of every dump (io/save_grid.h). Both have to
// hold this before they enter.
//
// It has to be this one and not a local. The particle path used to hold a mutex
// private to its own translation unit, which excludes the other particle
// threads and nothing else, so a save filter and a validity hook could still
// meet inside the interpreter, and the filter held no lock at all
// (docs/audits/Code_Audit_2026-09-05.md, 3).
//
// Holding it serializes the loop around it. That is what running a case script
// once per particle or once per node costs, and it is the case's decision to
// spend it; an interpreter entered without the lock is not the cheaper
// alternative, it is the one that produces a wrong answer.
std::mutex& lua_access_mutex();

namespace ScriptBridge {
template <typename Ret, typename... Args> Ret Call(sol::state_view lua, const std::string& functionName, Args&&... args)
{
    sol::protected_function func = lua[functionName];

    if (!func.valid()) {
        throw std::runtime_error("Script function not found: " + functionName);
    }

    auto result = func(std::forward<Args>(args)...);

    if (!result.valid()) {
        sol::error err = result;
        throw std::runtime_error(err.what());
    }

    // Use 'if constexpr' (C++17) to handle void return type
    if constexpr (std::is_void_v<Ret>) {
        return;
    } else {
        // `template` is required here: `result` depends on the enclosing
        // template's parameters, so GCC 15 parses `get<` as a comparison
        // without it. MSVC accepts either form.
        return result.template get<Ret>();
    }
}
} // namespace ScriptBridge