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

return M
