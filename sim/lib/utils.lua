-- utils.lua
local M = {}

-- Detect OS once
local is_windows = package.config:sub(1,1) == "\\"

-- Internal Command Mapping
M.is_windows = is_windows
M.CP   = is_windows and "copy /y" or "cp"
M.RM   = is_windows and "del /q"  or "rm -f"
M.MOVE = is_windows and "move"    or "mv"

-- Both copy and move complain on stdout about a pattern that matched nothing,
-- and a diagnostic step legitimately asks for patterns that may match nothing
-- -- `at*.dat` is written only by cases that place probes. The shell's
-- complaint is not the caller's business, so it is swallowed.
M.DEVNULL = is_windows and " > nul 2>&1" or " > /dev/null 2>&1"

-- 1. Portable Clear
function M.clear_cmd()
    os.execute(is_windows and "cls" or "clear")
end

-- 2. Portable Directory Creation
function M.ensure_dir(dir)
    local cmd = is_windows and 
        string.format('if not exist "%s" mkdir "%s"', dir, dir) or 
        string.format('mkdir -p "%s"', dir)
    os.execute(cmd)
end

-- 3. Collect files into a directory, in one shell
--
-- Every os.execute starts a shell of its own, and on Windows that start
-- (about 10 ms) costs far more than moving a few slice files. A save step used
-- to pay it seven times -- the directory, then a copy and a delete for each of
-- three patterns: 71 ms against 12 ms for the same files joined into one
-- command line. `&` (`;` on POSIX) runs the next part whether or not the
-- previous pattern matched anything, and each part keeps its own redirection.
local function collect_into(dir, patterns, verb)
    if is_windows then
        dir = dir:gsub("/", "\\")
        -- The parentheses close the `if` before the first `&`; without them cmd
        -- runs the rest of the line only when the directory is missing. The
        -- trailing backslash names a directory, so if the directory could not
        -- be made, a lone match stays where it is instead of being renamed to
        -- a file called like it.
        local parts = { string.format('(if not exist "%s" mkdir "%s")', dir, dir) }
        for _, pattern in ipairs(patterns) do
            parts[#parts + 1] = string.format('%s %s "%s\\"%s', verb, pattern, dir, M.DEVNULL)
        end
        return os.execute(table.concat(parts, " & "))
    end
    local parts = { string.format('mkdir -p "%s"', dir) }
    for _, pattern in ipairs(patterns) do
        parts[#parts + 1] = string.format('%s %s "%s/"%s', verb, pattern, dir, M.DEVNULL)
    end
    return os.execute(table.concat(parts, "; "))
end

-- /y: from a child shell, move asks before overwriting unless told not to.
function M.move_into(dir, patterns)
    return collect_into(dir, patterns, is_windows and "move /y" or "mv -f")
end

function M.copy_into(dir, patterns)
    return collect_into(dir, patterns, M.CP)
end

-- 4. Pack a save step's dumps
--
-- Lua 5.1 on Windows may return a non-zero numeric exit code from
-- os.execute(); every number is truthy in Lua, so testing the return value
-- alone would take a failed command for a successful one.
local function command_succeeded(ok, _, exit_code)
    return (ok == true and (exit_code == nil or exit_code == 0)) or ok == 0
end

-- 7-Zip is optional. Without it the dumps stay unpacked: every file name
-- carries its step, so nothing is overwritten, and the readers in tools/
-- take unpacked dumps as well. Asked once per run, and said once, so a run
-- without 7-Zip does not repeat the shell's "not recognized" at every save.
local archiver_present = nil
local function archiver_available()
    if archiver_present == nil then
        archiver_present = command_succeeded(os.execute("7z i" .. M.DEVNULL))
        if not archiver_present then
            print("NOTE: 7z not found on PATH; diagnostic dumps are kept unpacked")
        end
    end
    return archiver_present
end

-- Packs every *.dat of the current directory into archive_name and removes
-- the originals once the archive is there. LZMA2 at -mx3: groups/diag.lua
-- gives the measurements behind that choice. -bso0 -bsp0 silence 7-Zip's
-- banner, file list and progress meter, which would otherwise write over the
-- progress bar; its errors are left on stderr, because when packing fails
-- the reason is worth more than a clean bar.
function M.pack_dat_files(archive_name)
    if not archiver_available() then return false end
    local packed = command_succeeded(os.execute(string.format(
        "7z a -t7z -mx3 -mmt16 -bso0 -bsp0 %s *.dat", archive_name)))
    local probe = packed and io.open(archive_name, "rb") or nil
    if probe == nil then
        print("WARNING: diagnostics archive was not created; keeping *.dat files")
        return false
    end
    probe:close()
    os.execute(M.RM .. " *.dat")
    return true
end

return M
