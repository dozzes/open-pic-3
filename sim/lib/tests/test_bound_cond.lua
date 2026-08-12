-- Unit test for sim/lib/verification_bound_cond.lua's edge/corner boundary sync.
--
-- Uses a pure-Lua mock grid (no C++ engine, no real sim case) so it runs in
-- milliseconds against the project's own vendored Lua interpreter:
--   build/3rdparty/lua-5.4.8/Release/lua_shell.exe sim/lib/tests/test_bound_cond.lua
--
-- Regression coverage for the 2026-07-20 fix: sync_centered/sync_component
-- used to run three sequential Z/Y/X passes over the live grid, each
-- spanning the full range of the other two axes. At an edge or corner a
-- later pass's source cell could be one an earlier pass had just
-- overwritten (a copy-of-a-copy), and even without that hazard, extending
-- along a single axis at a corner is the wrong boundary condition -- d/dn=0
-- along every outward normal at once means the source must be the diagonal
-- interior neighbor. The fix clamps all three axis indices simultaneously
-- for every cell each pass touches. This test encodes each cell's own
-- (i,j,k) into its value so a wrong source shows up as a wrong number.

package.path = package.path .. ";../?.lua"
local bound_cond = require("verification_bound_cond")

local function enc(i, j, k) return i * 10000 + j * 100 + k end

local function make_grid(n)
    local g = { cells = {} }
    for i = 0, n - 1 do
        g.cells[i] = {}
        for j = 0, n - 1 do
            g.cells[i][j] = {}
            for k = 0, n - 1 do
                local v = enc(i, j, k)
                g.cells[i][j][k] = { Te = v, eta = v, B = { x = v, y = v, z = v } }
            end
        end
    end
    function g:size_x() return n end
    function g:size_y() return n end
    function g:size_z() return n end
    function g:at(i, j, k) return self.cells[i][j][k] end
    return g
end

local n = 10  -- sx=sy=sz=9; interior for cell-centered fields is [2,6]
local all_ok = true

local function check(label, got, expected)
    local ok = (got == expected)
    all_ok = all_ok and ok
    print(string.format("%-4s %-32s got=%-6d expected=%-6d", ok and "OK" or "FAIL", label, got, expected))
end

-- --- sync_centered (via nonperturbed_Te) ---
local g1 = make_grid(n)
bound_cond.nonperturbed_Te(g1)

check("corner (0,0,0)",   g1:at(0,0,0).Te, enc(2,2,2))   -- true corner, all 3 axes lo
check("corner (9,9,9)",   g1:at(9,9,9).Te, enc(6,6,6))   -- true corner, all 3 axes hi
check("face (5,5,0)",     g1:at(5,5,0).Te, enc(5,5,2))   -- only Z boundary
check("edge (0,5,0)",     g1:at(0,5,0).Te, enc(2,5,2))   -- X+Z boundary, Y interior
check("edge (5,0,9)",     g1:at(5,0,9).Te, enc(5,2,6))   -- Y+Z boundary, X interior
check("interior (5,5,5)", g1:at(5,5,5).Te, enc(5,5,5))   -- untouched

-- --- sync_component (via nonperturbed_MF, comp="x") ---
local g2 = make_grid(n)
bound_cond.nonperturbed_MF(g2)

check("MF corner Bx (0,0,0)", g2:at(0,0,0).B.x, enc(2,3,3))
check("MF corner Bx (9,9,9)", g2:at(9,9,9).B.x, enc(7,6,6))  -- offX=2 (own axis) vs offY=offZ=3

print(all_ok and "\nALL PASS" or "\nSOME FAILED")
if not all_ok then os.exit(1) end
