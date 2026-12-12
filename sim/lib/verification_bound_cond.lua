--[[
NAME: verification_bound_cond
NOTES: Boundary conditions for the Staggered C-Grid topology, for
verification_common.lua-based cases (sim/tasks/04_VERIFICATION,
07_ZAKHAROV_COLLIMATED_FLOWS). The sweep that fills the layers outside the
box is the engine's (src/grid/boundary_sync.{h,cpp}, bound as
grid:sync_boundary_scalar and grid:sync_boundary_vector), the same one
groups/bound_cond.lua calls -- the rule is written down once. What stays here
is the deck-facing half: which quantity gets which boundary, and the flow
layers, whose values come from the backgr_* globals.
]]

local P = {}

local function for_boundary_layers(grid, fn)
    local sx, sy, sz = grid:size_x() - 1, grid:size_y() - 1, grid:size_z() - 1
    local x_width = rawget(_G, "backgr_flow_boundary_cells_x") or 2
    local yz_width = rawget(_G, "backgr_flow_boundary_cells_yz") or 1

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

function P.nonperturbed_flow_NP(grid)
    P.nonperturbed_NP(grid)

    -- The charge density, not the ion density: the cells this overwrites were
    -- filled by deposition, which weights every ion by its charge number.
    local dens = rawget(_G, "backgr_charge_dens")
    if dens == nil then
        local ion_dens = rawget(_G, "backgr_dens")
        if ion_dens == nil then return end
        dens = ion_dens * (rawget(_G, "backgr_Z") or 1.0)
    end

    for_boundary_layers(grid, function(cell)
        cell.NP = dens
    end)
end

function P.nonperturbed_UP(grid) grid:sync_boundary_vector("UP") end

function P.nonperturbed_flow_UP(grid)
    P.nonperturbed_UP(grid)

    local vx = rawget(_G, "backgr_vx") or 0.0
    local vy = rawget(_G, "backgr_vy") or 0.0
    local vz = rawget(_G, "backgr_vz") or 0.0
    if vx == 0.0 and vy == 0.0 and vz == 0.0 then return end

    for_boundary_layers(grid, function(cell)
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
