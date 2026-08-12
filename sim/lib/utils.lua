-- utils.lua
local M = {}

-- Detect OS once
local is_windows = package.config:sub(1,1) == "\\"

-- Internal Command Mapping
M.is_windows = is_windows
M.CP   = is_windows and "copy /y" or "cp"
M.RM   = is_windows and "del /q"  or "rm -f"
M.MOVE = is_windows and "move"    or "mv"

-- Both copy and del announce a pattern that matched nothing ("Could Not Find
-- ...") on stdout, and a diagnostic step legitimately asks for patterns that
-- may match nothing -- `at*.dat` is written only by cases that place probes.
-- The shell's complaint is not the caller's business, so it is swallowed; the
-- exit status still comes back, which is what a caller would test.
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

-- 3. Portable Bulk Copy
function M.copy_pattern(pattern, destination)
    -- Normalize destination slashes for Windows shells
    local dest = destination
    if is_windows then dest = dest:gsub("/", "\\") end

    local cmd = string.format('%s %s %s%s', M.CP, pattern, dest, M.DEVNULL)
    return os.execute(cmd)
end

-- 4. Portable Bulk Delete
function M.remove_pattern(pattern)
    return os.execute(string.format('%s %s%s', M.RM, pattern, M.DEVNULL))
end

return M
