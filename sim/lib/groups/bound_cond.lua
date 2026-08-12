--[[
NAME: groups/bound_cond
NOTES: Boundary conditions optimized for Staggered C-Grid topology. The
       flow-boundary functions take the role="background" GROUP table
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

-- No state dependency; see the diagonal-clamp design notes below.
local function sync_centered(grid, field)
    local sx, sy, sz = grid:size_x() - 1, grid:size_y() - 1, grid:size_z() - 1

    local function clampX(idx)
        if idx < 2 then return 2 end
        if idx > sx - 3 then return sx - 3 end
        return idx
    end
    local function clampY(idx)
        if idx < 2 then return 2 end
        if idx > sy - 3 then return sy - 3 end
        return idx
    end
    local function clampZ(idx)
        if idx < 2 then return 2 end
        if idx > sz - 3 then return sz - 3 end
        return idx
    end

    for i = 0, sx do
        local si = clampX(i)
        for j = 0, sy do
            local sj = clampY(j)
            local v_top = grid:at(si, sj, sz-3)[field]
            grid:at(i,j,sz-2)[field], grid:at(i,j,sz-1)[field], grid:at(i,j,sz)[field] = v_top, v_top, v_top
            local v_bot = grid:at(si, sj, 2)[field]
            grid:at(i,j,0)[field], grid:at(i,j,1)[field] = v_bot, v_bot
        end
    end
    for i = 0, sx do
        local si = clampX(i)
        for k = 0, sz do
            local sk = clampZ(k)
            local v_top = grid:at(si, sy-3, sk)[field]
            grid:at(i,sy-2,k)[field], grid:at(i,sy-1,k)[field], grid:at(i,sy,k)[field] = v_top, v_top, v_top
            local v_bot = grid:at(si, 2, sk)[field]
            grid:at(i,1,k)[field], grid:at(i,0,k)[field] = v_bot, v_bot
        end
    end
    for j = 0, sy do
        local sj = clampY(j)
        for k = 0, sz do
            local sk = clampZ(k)
            local v_top = grid:at(sx-3, sj, sk)[field]
            grid:at(sx-2, j, k)[field], grid:at(sx-1, j, k)[field], grid:at(sx, j, k)[field] = v_top, v_top, v_top
            local v_bot = grid:at(2, sj, sk)[field]
            grid:at(1, j, k)[field], grid:at(0, j, k)[field] = v_bot, v_bot
        end
    end
end

local function sync_component(grid, field_name, comp)
    local sx, sy, sz = grid:size_x() - 1, grid:size_y() - 1, grid:size_z() - 1

    local offX = (comp == "x") and 2 or 3
    local offY = (comp == "y") and 2 or 3
    local offZ = (comp == "z") and 2 or 3

    local function clampX(idx)
        if idx < 2 then return offX end
        if idx > sx - 2 then return sx - offX end
        return idx
    end
    local function clampY(idx)
        if idx < 2 then return offY end
        if idx > sy - 2 then return sy - offY end
        return idx
    end
    local function clampZ(idx)
        if idx < 2 then return offZ end
        if idx > sz - 2 then return sz - offZ end
        return idx
    end

    for i = 0, sx do
        local si = clampX(i)
        for j = 0, sy do
            local sj = clampY(j)
            local v = grid:at(si, sj, sz - offZ)[field_name][comp]
            grid:at(i,j,sz-1)[field_name][comp], grid:at(i,j,sz)[field_name][comp] = v, v
            v = grid:at(si, sj, offZ)[field_name][comp]
            grid:at(i,j,0)[field_name][comp], grid:at(i,j,1)[field_name][comp] = v, v
        end
    end

    for i = 0, sx do
        local si = clampX(i)
        for k = 0, sz do
            local sk = clampZ(k)
            local v = grid:at(si, sy - offY, sk)[field_name][comp]
            grid:at(i,sy-1,k)[field_name][comp], grid:at(i,sy,k)[field_name][comp] = v, v
            v = grid:at(si, offY, sk)[field_name][comp]
            grid:at(i,0,k)[field_name][comp], grid:at(i,1,k)[field_name][comp] = v, v
        end
    end

    for j = 0, sy do
        local sj = clampY(j)
        for k = 0, sz do
            local sk = clampZ(k)
            local v = grid:at(sx - offX, sj, sk)[field_name][comp]
            grid:at(sx-1, j, k)[field_name][comp], grid:at(sx, j, k)[field_name][comp] = v, v
            v = grid:at(offX, sj, sk)[field_name][comp]
            grid:at(0, j, k)[field_name][comp], grid:at(1, j, k)[field_name][comp] = v, v
        end
    end
end

-- Public Interface
function P.nonperturbed_NP(grid) sync_centered(grid, "NP") end
function P.nonperturbed_Te(grid) sync_centered(grid, "Te") end
function P.nonperturbed_eta(grid) sync_centered(grid, "eta") end

function P.nonperturbed_flow_NP(grid, background)
    P.nonperturbed_NP(grid)

    local density = background.density
    if density == nil then return end

    for_boundary_layers(grid, background, function(cell)
        cell.NP = density
    end)
end

function P.nonperturbed_UP(grid)
    sync_component(grid, "UP", "x")
    sync_component(grid, "UP", "y")
    sync_component(grid, "UP", "z")
end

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

function P.nonperturbed_UE(grid)
    sync_component(grid, "UE", "x")
    sync_component(grid, "UE", "y")
    sync_component(grid, "UE", "z")
end

function P.nonperturbed_MF(grid)
    sync_component(grid, "B", "x")
    sync_component(grid, "B", "y")
    sync_component(grid, "B", "z")
end

function P.nonperturbed_EF(grid)
    sync_component(grid, "E", "x")
    sync_component(grid, "E", "y")
    sync_component(grid, "E", "z")
end

-- Aliases for groups
P.nonperturbed_grp_NP = P.nonperturbed_NP
P.nonperturbed_grp_UP = P.nonperturbed_UP

return P
