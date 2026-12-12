#pragma once

#include "config/config.h"

#include <optional>
#include <string>

// Explicit closures are fixed after startup validation. Boundary callbacks may
// update fields and diagnostics, but may not replace the validated equations.
// Legacy callbacks keep their old behaviour and do not copy Parameters.
// Call verify() explicitly after the Lua call; the destructor never throws.
class ResistiveCallbackGuard
{
public:
    ResistiveCallbackGuard();
    void verify(const std::string& function_name) const;

private:
    std::optional<PIC::Config::Parameters> before_;
};

// The failure contract every named hook shares: a missing or failing callback
// stops the run rather than letting it continue with an undefined boundary
// state (docs/model/OpenPIC_Model_and_Algorithm.md, section 10).
//
// It is one function because the hooks are called from three places -- the
// boundary wrappers, the iteration hooks in the main loop, and the finalize
// hook after the script -- and a run that stops for one hook and shrugs off
// another is worse than either rule applied consistently. The throw carries the
// name of the hook and of the script, which is what the reader needs to act on;
// main() prints it and, under MPI, aborts every rank.
[[noreturn]] void throw_lua_callback_error(const std::string& func_name);

// Calls a named Lua hook under that contract. Failure covers both a hook the
// script never defined and one that raised; the underlying reason is printed
// before the throw, so the exception carries only what the reader has to act on.
//
// There is deliberately no variant that reports failure and returns: the three
// iteration hooks used to call one and discard its answer, which is the defect
// this header exists to make unwritable.
void require_lua_function(const char* func_name);

struct Particle;

// The case's verdict on one particle standing in a cell whose state is custom:
// true keeps it, false is the case saying the particle does not belong there.
// Under the same contract as the hooks above -- a validator the script never
// defined, or one that raised, stops the run instead of being read as a no.
//
// The particle crosses into the script by value, so the hook can answer the
// question and nothing else: it cannot move the particle, change its velocity
// or put a new one anywhere. Keep or remove is the whole of what a custom cell
// can express.
//
// Takes the interpreter lock itself, because its caller is inside the OpenMP
// particle loop and must not be able to forget.
bool lua_validate_particle(const Particle& particle);
