--[[
NAME: groups/bound_cond
NOTES: Boundary conditions for the Staggered C-Grid topology. The sweep that
       fills the layers outside the box lives in the engine
       (src/grid/boundary_sync.{h,cpp}, bound as grid:sync_boundary_scalar and
       grid:sync_boundary_vector), where the rule is written down once; it used
       to be a pair of Lua loops here, and at ~60k boundary nodes per face
       sweep, nine sweeps per field substep, crossing into the engine for every
       node was most of a substep's cost. What stays here is what is not a
       fixed rule: which quantity gets which boundary, and the flow layers,
       whose values come from the deck.

       The flow-boundary functions take the role="background" GROUP table
       directly (flow_boundary_cells_x/yz, density, vx/vy/vz) instead of the
       whole `state`, since those are per-group fields rather than
       backgr_*-prefixed state fields.
]]

local P = {}

local function for_boundary_layers(grid, background, fn)
    local sx, sy, sz = grid:size_x() - 1, grid:size_y() - 1, grid:size_z() - 1
    local x_width = background.flow_boundary_cells_x or 2
    local yz_width = background.flow_boundary_cells_yz or 1

    for i = 0, sx do
    for j = 0, sy do
    for k = 0, sz do
        if i < x_width or i > sx - x_width or
           j < yz_width or j > sy - yz_width or
           k < yz_width or k > sz - yz_width then
            fn(grid:at(i, j, k))
        end
    end
    end
    end
end

-- Public Interface
function P.nonperturbed_NP(grid) grid:sync_boundary_scalar("NP") end
function P.nonperturbed_Te(grid) grid:sync_boundary_scalar("Te") end
function P.nonperturbed_eta(grid) grid:sync_boundary_scalar("eta") end

function P.nonperturbed_flow_NP(grid, background)
    P.nonperturbed_NP(grid)

    -- The charge density, not the ion density: the cells this overwrites were
    -- filled by deposition, which weights every ion by Z (physics.lua).
    local density = background.charge_density
    if density == nil then return end

    for_boundary_layers(grid, background, function(cell)
        cell.NP = density
    end)
end

function P.nonperturbed_UP(grid) grid:sync_boundary_vector("UP") end

function P.nonperturbed_flow_UP(grid, background)
    P.nonperturbed_UP(grid)

    local vx = background.vx or 0.0
    local vy = background.vy or 0.0
    local vz = background.vz or 0.0
    if vx == 0.0 and vy == 0.0 and vz == 0.0 then return end

    for_boundary_layers(grid, background, function(cell)
        cell.UP.x = vx
        cell.UP.y = vy
        cell.UP.z = vz
    end)
end

function P.nonperturbed_UE(grid) grid:sync_boundary_vector("UE") end
function P.nonperturbed_MF(grid) grid:sync_boundary_vector("B") end
function P.nonperturbed_EF(grid) grid:sync_boundary_vector("E") end

-- Aliases for groups
P.nonperturbed_grp_NP = P.nonperturbed_NP
P.nonperturbed_grp_UP = P.nonperturbed_UP

return P
