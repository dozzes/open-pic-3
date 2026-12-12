-- groups/init_field.lua -- Electromagnetic field / Te initialization, generalized over state.groups[].
--
-- Field-shape dispatch and Te/eta initialization, generalized so field
-- shapes that need "the" beam position (dipole/planet shapes) use the
-- first role="beam" group instead of a hardcoded cloud_x/y/z -- or the box
-- center, in a case that has no beam -- and the per-cell Te fill checks
-- membership against EVERY beam's region instead of just one -- through
-- init_particles, which owns what "inside" means for each shape.

local P = {}

function P.init(state)
    local ef = require("em_field")
    local schema = require("state_schema")
    local init_particles = require("init_particles")

    local background = schema.group_by_role(state, "background")
    local beams = schema.groups_by_role(state, "beam")
    -- The shapes that need a position are anchored to the first beam when there
    -- is one -- that is what makes a cloud expand ON the dipole rather than
    -- beside it -- and to the box center when there is none, which is where a
    -- body standing in a flow belongs.
    local anchor = beams[1] or { x = state.center_x, y = state.center_y, z = state.center_z }

    local field = state.magnetic_field
    local shape = field.shape
    local h     = state.h

    -- -----------------------------------------------------------------------
    -- Select and apply the magnetic field initialization.
    --
    -- Each branch reads only the fields its own shape declares (see
    -- state_schema.lua's FIELD_SCHEMA_BY_SHAPE), and the per-shape defaults are
    -- already filled in by validation, so no branch needs a fallback of its own.
    -- A uniform field is the declared vector itself, which physics.lua has
    -- already copied onto the background group together with the motional E.
    -- -----------------------------------------------------------------------
    if shape == "uniform" then
        ef.uniform(pic_grid, background.Ex0, background.Ey0, background.Ez0,
                             background.Bx0, background.By0, background.Bz0)

    elseif shape == "dipole_pole" then
        ef.dipole_pole(pic_grid, field.B_ref, field.Bratio)

    elseif shape == "dipole_equator" then
        ef.dipole_equator(pic_grid, field.B_ref, field.Bratio, field.dipole_x)

    elseif shape == "planet_dipole" then
        local Rp = field.planet_radius_h * h
        local px = anchor.x
        if field.planet_at_Rt then
            if beams[1] == nil then
                error("groups/init_field.lua: planet_at_Rt offsets the planet by a "
                      .. "beam's braking radius and this case has no beam")
            end
            px = anchor.x + beams[1].Rt
        end
        ef.planet_dipole(pic_grid, field.B_ref, Rp, px, anchor.y, anchor.z)

    elseif shape == "planet_dipole_imf" then
        -- The body stands where the anchor is, and the wind's own field and
        -- motional E come from the background, which physics.lua has already
        -- built them on -- the same two vectors the inflow boundary injects, so
        -- what the box starts with and what keeps arriving are one statement.
        --
        -- Its position and radius come back through schema.field_body rather
        -- than being worked out here, because groups/diag.lua has to find the
        -- same body to keep it out of the field energy sums, and one answer read
        -- twice cannot disagree with itself.
        local body = schema.field_body(state)
        local Rp = body.R
        ef.planet_dipole_imf(pic_grid, field.B_ref, Rp, body.x, body.y, body.z,
                             { x = background.Bx0, y = background.By0, z = background.Bz0 },
                             { x = background.Ex0, y = background.Ey0, z = background.Ez0 })

    elseif shape == "center_magnetic_dipole_field" then
        ef.center_magnetic_dipole_field(pic_grid, field.moment, field.B_ref,
                                        anchor.x, anchor.y, anchor.z)

    elseif shape == "coils" then
        -- The coils are placed relative to the anchor, so the nozzle stands
        -- where the plasma is released whatever the box.
        ef.coils(pic_grid, field.coils, field.wire_radius_h * h,
                 anchor.x, anchor.y, anchor.z)

    else
        error("groups/init_field.lua: unknown magnetic field shape = '" .. tostring(shape) .. "'")
    end

    -- -----------------------------------------------------------------------
    -- Initialize electron temperature Te and resistivity eta at every cell:
    -- inside any beam's region -> that group's Te, else background Te.
    -- -----------------------------------------------------------------------
    local backgr_Te = background.Te

    for kx = 0, (pic_grid:size_x() - 1) do
    for ky = 0, (pic_grid:size_y() - 1) do
    for kz = 0, (pic_grid:size_z() - 1) do
        local px = (kx + 0.5)*h
        local py = (ky + 0.5)*h
        local pz = (kz + 0.5)*h
        local cell = pic_grid:at(kx, ky, kz)

        local Te = backgr_Te
        for _, group in ipairs(beams) do
            if init_particles.point_in_region(group.region, px, py, pz, true) then
                Te = group.Te
                break
            end
        end

        cell.Te  = Te
        cell.eta = pic_parameters.resistivity
    end
    end
    end
end

return P
