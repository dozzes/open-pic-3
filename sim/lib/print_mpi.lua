--[[
NAME
  print_mpi

FUNCTIONS
  print_root
  fprint_root
  number

NOTES
    Package for printing to standard output (stdout) and files.
    Updated for Lua 5.4 compatibility.
]]

local P = {}

-- In modern Lua, we typically just return the table at the end, 
-- but keeping your global assignment logic:
if _REQUIREDNAME == nil then
    print_mpi = P
else
    _G[_REQUIREDNAME] = P
end

-- Which rank is calling. The rank is a property of the process, not of the
-- call, and passing it as an argument is how it came to be left out: the
-- verification library sets a global `proc_idx`, the group library keeps the
-- number on `state` instead, and four modules shared between them -- em_field,
-- groups/applicability, groups/callbacks, groups/diag -- read the global. Under
-- the group library that global is nil, `nil == 0` is false, and every line
-- those four write was dropped in silence: the whole applicability report, the
-- console energy row and the dipole summaries, in every one of the 207 group
-- decks (docs/audits/Code_Audit_2026-09-05.md, 3). The argument stays, so every
-- existing call site and every archival deck goes on working, but when it is
-- absent the engine's own rank answers rather than nothing at all.
local function calling_rank(proc_idx)
    if proc_idx ~= nil then return proc_idx end
    if pic_parameters ~= nil then return pic_parameters.process_idx end
    return 0
end

-- Use '...' directly and table.pack to handle arguments in Lua 5.x
-- No implicit newline: callers pass explicit "\n". An automatic one here
-- doubled every line break and produced blank-line-riddled startup output.
function P.print_root(proc_idx, ...)
    if calling_rank(proc_idx) == 0 then
        local args = table.pack(...)
        for i = 1, args.n do
            io.write(tostring(args[i]))
        end
    end
end

function P.fprint_root(proc_idx, out_file, ...)
    if calling_rank(proc_idx) == 0 and out_file then
        local args = table.pack(...)
        for i = 1, args.n do
           out_file:write(tostring(args[i]))
        end
    end
end

-- A value as the console tables show it. tostring() writes a float with up to
-- fourteen digits (136005057956.34, 2.2771076744392), which nobody reads at a
-- glance. An integer -- a count, a step, a size in MB -- is still written
-- whole; a float is written as %.1e unless two significant digits state it
-- exactly and %g needs no exponent for it (15, 0.5, 100). Anything else (the
-- case name, a preformatted string) passes through tostring(). The rule of
-- format_number (src/io/io_utilities.cpp), which writes the engine's parameter
-- dump. The console is for reading; lua_params.txt keeps every derived value
-- at full precision.
function P.number(value)
    if math.type(value) ~= "float" then return tostring(value) end
    local magnitude = math.abs(value)
    if value == 0.0 or (magnitude >= 1e-3 and magnitude < 1e6
                        and tonumber(string.format("%.2g", value)) == value) then
        return string.format("%g", value)
    end
    return string.format("%.1e", value)
end

return P