-- em_field.lua -- Magnetic and electric field initialization
--
-- FIELD GEOMETRY LIBRARY
-- ----------------------
-- Six initialization functions correspond to six physical scenarios:
--
--   uniform          -- constant B and E everywhere (solar-wind benchmark, simple expansion)
--   dipole_pole      -- cloud expands ABOVE the magnetic pole of a distant dipole
--   dipole_equator   -- cloud expands in the EQUATORIAL PLANE of a distant dipole
--   planet_dipole    -- full 3D planetary dipole; planet body is made absorptive
--   planet_dipole_imf -- planetary dipole in a wind that carries its own uniform field
--   center_magnetic_dipole_field    -- dipole at the center of the box, uniform B0 superimposed
--
-- All dipole functions use the Yee C-grid staggering: each B component is
-- placed at the center of the appropriate cell edge, so Bx, By, Bz are
-- evaluated at slightly different positions within the same cell.
--
-- CGS-Gaussian units throughout. B in Gauss, distances in cm.

local P = {}

if _REQUIREDNAME == nil then
    em_field = P
else
    _G[_REQUIREDNAME] = P
end

require("print_mpi")

local pow = math.pow or function(x, y) return x ^ y end

-- ---------------------------------------------------------------------------
-- uniform -- constant B and E everywhere
--
-- Use this for:
--   - cloud expansion into a uniform ambient field (most standard cases)
--   - background flow cases where E = -(v x B)/c gives the motional field
--
-- Parameters: Ex,Ey,Ez [esu/cm], Bx,By,Bz [Gauss]
-- Returns: |B| at center (= sqrt(Bx^2+By^2+Bz^2), same everywhere)
-- ---------------------------------------------------------------------------
function P.uniform(grid, Ex, Ey, Ez, Bx, By, Bz)
    for kx = 0, (grid:size_x() - 1) do
    for ky = 0, (grid:size_y() - 1) do
    for kz = 0, (grid:size_z() - 1) do
        grid:at(kx, ky, kz).E.x = Ex
        grid:at(kx, ky, kz).E.y = Ey
        grid:at(kx, ky, kz).E.z = Ez
        grid:at(kx, ky, kz).B.x = Bx
        grid:at(kx, ky, kz).B.y = By
        grid:at(kx, ky, kz).B.z = Bz
    end
    end
    end
    return math.sqrt(Bx*Bx + By*By + Bz*Bz)
end

-- ---------------------------------------------------------------------------
-- dipole_pole -- cloud above the magnetic POLE of a distant dipole
--
-- Physical picture: the dipole source is placed below the simulation box
-- at z = -dipole_z. Field lines emerge from the south pole at the bottom of
-- the box, converge toward the center at the top, and look like a fan of
-- nearly-parallel z-directed lines at the box center (the cloud location).
--
-- The field magnitude along the z-axis goes as 1/z^3 from the dipole.
-- Bratio = B_bottom / B_top along z, which determines how far below the
-- box the dipole is placed.
--
-- Parameters:
--   Bcloud  [G]  -- B magnitude at the cloud center (= box center along z)
--   Bratio  [-]  -- Bmax/Bmin ratio along the z-axis; determines dipole distance
--                   Typical value: 100-200 (field at bottom is 100-200x stronger)
-- Returns: maximum |B| in the grid
-- ---------------------------------------------------------------------------
function P.dipole_pole(grid, Bcloud, Bratio)
    local h = grid.step

    local center_x = h * math.floor(0.5 * grid:size_x())
    local center_y = h * math.floor(0.5 * grid:size_y())
    local center_z = h * math.floor(0.5 * grid:size_z())

    -- dipole_z: distance from bottom of box to the dipole source.
    -- Derived from Bratio: B(0)/B(Lz) = ((dipole_z+Lz)/dipole_z)^3 = Bratio.
    local dipole_z = grid:length_z() / (pow(Bratio, 1.0/3.0) - 1.0)
    -- Dipole moment p such that Bz(center) = Bcloud on the dipole axis.
    local p = 0.5 * Bcloud * pow(dipole_z + center_z, 3.0)

    local B_max = 0.0

    for kx = 0, (grid:size_x() - 1) do
    for ky = 0, (grid:size_y() - 1) do
    for kz = 0, (grid:size_z() - 1) do
        grid:at(kx, ky, kz).E.x = 0.0
        grid:at(kx, ky, kz).E.y = 0.0
        grid:at(kx, ky, kz).E.z = 0.0

        -- Staggered position for each B component.
        -- Dipole at (center_x, center_y, -dipole_z) in grid coordinates.
        local x = kx*h - center_x
        local y = ky*h - center_y
        local z = kz*h + dipole_z     -- shift so dipole is at z=0 in local coords

        local r2, r5, Bx, By, Bz

        r2 = (x + 0.5*h)*(x + 0.5*h) + y*y + z*z
        r5 = pow(r2, 2.5)
        Bx = 3.0 * (x + 0.5*h) * z * p / r5
        grid:at(kx, ky, kz).B.x = Bx

        r2 = x*x + (y + 0.5*h)*(y + 0.5*h) + z*z
        r5 = pow(r2, 2.5)
        By = 3.0 * (y + 0.5*h) * z * p / r5
        grid:at(kx, ky, kz).B.y = By

        r2 = x*x + y*y + (z + 0.5*h)*(z + 0.5*h)
        r5 = pow(r2, 2.5)
        Bz = (3.0*(z + 0.5*h)*(z + 0.5*h) - r2) * p / r5
        grid:at(kx, ky, kz).B.z = Bz

        B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
    end
    end
    end

    print_mpi.print_root(proc_idx, "dipole_pole: dipole_z = ", dipole_z,
                         "  B_max = ", B_max, "\n")
    return B_max
end

-- ---------------------------------------------------------------------------
-- dipole_equator -- cloud in the EQUATORIAL PLANE of a distant dipole
--
-- Physical picture: the dipole source is placed to the LEFT of the simulation
-- box (at x = dipole_x < 0). In the equatorial plane, the field is
-- purely along z (Bx=By=0), falling off as 1/r^3 from the dipole.
-- The cloud is at the box center; the dipole is to its left.
--
-- Parameters:
--   Bcloud    [G]  -- B magnitude at the cloud center
--   Bratio    [-]  -- Bmax/Bmin along the x-axis across the box
--   dipole_x  [cm] -- x-coordinate of the dipole (0 = auto-computed from Bratio)
--                    When 0, dipole is placed at distance Lx/(Bratio^(1/3)-1)
--                    to the left of the box.
-- Returns: maximum |B| in the grid
-- ---------------------------------------------------------------------------
function P.dipole_equator(grid, Bcloud, Bratio, dipole_x)
    local h = grid.step

    local center_y = h * math.floor(0.5 * grid:size_y())
    local center_z = h * math.floor(0.5 * grid:size_z())

    local Lx = grid:length_x()
    local B_ratio_m3 = pow(Bratio, 1.0/3.0)

    -- Dipole moment p from the equatorial field at the cloud center.
    local p = -0.125 * Bcloud * pow(Lx * (B_ratio_m3 + 1) / (B_ratio_m3 - 1), 3.0)

    -- Dipole x-position: auto (leftward of box) when dipole_x == 0.
    dipole_x = dipole_x or 0
    if dipole_x == 0 then
        dipole_x = -Lx / (B_ratio_m3 - 1.0)
    end

    local B_max = -math.huge

    for kx = 0, (grid:size_x() - 1) do
    for ky = 0, (grid:size_y() - 1) do
    for kz = 0, (grid:size_z() - 1) do
        grid:at(kx, ky, kz).E.x = 0.0
        grid:at(kx, ky, kz).E.y = 0.0
        grid:at(kx, ky, kz).E.z = 0.0

        local x = kx*h - dipole_x
        local y = ky*h - center_y
        local z = kz*h - center_z

        local r2, r5, Bx, By, Bz

        r2 = (x + 0.5*h)*(x + 0.5*h) + y*y + z*z
        r5 = pow(r2, 2.5)
        Bx = 3.0 * (x + 0.5*h) * z * p / r5
        grid:at(kx, ky, kz).B.x = Bx

        r2 = x*x + (y + 0.5*h)*(y + 0.5*h) + z*z
        r5 = pow(r2, 2.5)
        By = 3.0 * (y + 0.5*h) * z * p / r5
        grid:at(kx, ky, kz).B.y = By

        r2 = x*x + y*y + (z + 0.5*h)*(z + 0.5*h)
        r5 = pow(r2, 2.5)
        Bz = (3.0*(z + 0.5*h)*(z + 0.5*h) - r2) * p / r5
        grid:at(kx, ky, kz).B.z = Bz

        B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
    end
    end
    end

    print_mpi.print_root(proc_idx, "dipole_equator: dipole_x = ", dipole_x,
                         "  B_max = ", B_max, "\n")
    return B_max
end

-- ---------------------------------------------------------------------------
-- planet_dipole -- full 3D planetary dipole with an absorptive planet body
--
-- Physical picture: a planet with a dipole magnetic field. The planet body
-- (radius R, centered at center_x/y/z) is set to cs_absorptive: particles
-- that enter the body are removed from the simulation. The field is the
-- standard magnetic dipole field (axis along z) outside the body.
--
-- Parameters:
--   B0              [G]   -- field magnitude at the equatorial surface (r=R)
--   R               [cm]  -- planet body radius
--   center_x/y/z    [cm]  -- planet center position
-- Returns: maximum |B| in the grid
-- ---------------------------------------------------------------------------
function P.planet_dipole(grid, B0, R, center_x, center_y, center_z)
    local h  = grid.step
    -- Dipole moment: B_eq(R) = B0, B_eq(r) = B0*(R/r)^3.
    -- On the dipole axis Bz = 2*BR/r^3; at equator Bz = -BR/r^3.
    local BR = B0 * pow(R, 3)

    local B_max = -math.huge

    for i = 0, grid:size_x() - 1 do
    for j = 0, grid:size_y() - 1 do
    for k = 0, grid:size_z() - 1 do
        local x = i*h - center_x
        local y = j*h - center_y
        local z = k*h - center_z

        local r2, r5, Bx, By, Bz

        r2 = (x + 0.5*h)*(x + 0.5*h) + y*y + z*z
        r5 = pow(r2, 2.5)
        Bx = 3*BR*(x + 0.5*h)*z / r5
        grid:at(i,j,k).B.x = Bx

        r2 = x*x + (y + 0.5*h)*(y + 0.5*h) + z*z
        r5 = pow(r2, 2.5)
        By = 3*BR*(y + 0.5*h)*z / r5
        grid:at(i,j,k).B.y = By

        r2 = x*x + y*y + (z + 0.5*h)*(z + 0.5*h)
        r5 = pow(r2, 2.5)
        Bz = BR*(3*(z + 0.5*h)*(z + 0.5*h) - r2) / r5
        grid:at(i,j,k).B.z = Bz

        -- Cells inside the planet body become absorptive boundaries.
        local r = math.sqrt(x*x + y*y + z*z)
        if r < R then
            grid:at(i,j,k).state = CellState.cs_absorptive
        end

        B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
    end
    end
    end

    print_mpi.print_root(proc_idx, "planet_dipole: R = ", R,
                         "  B_max = ", B_max, "\n")
    return B_max
end

-- ---------------------------------------------------------------------------
-- planet_dipole_imf -- planetary dipole standing in a magnetized wind
--
-- Physical picture: a magnetized body in a flow that carries a field of its
-- own -- a planetary magnetosphere in the solar wind. Two fields are
-- superimposed:
--
--   * the body's dipole (axis along z), of magnitude B_ref at the equatorial
--     surface r = R and falling off as 1/r^3;
--   * the ambient interplanetary field B0, uniform, which is the field the
--     incoming plasma is magnetized by far from the body.
--
-- The two cancel where the dipole has fallen to the ambient level; with a flow
-- pressing on it, the boundary between them -- the magnetopause -- stands
-- closer in, at the radius where the dipole pressure balances the ram pressure
-- of the wind.
--
-- Two things distinguish this shape from planet_dipole. The ambient field is
-- stated separately instead of being absent, so the wind has an Alfven speed
-- and a gyrofrequency of its own rather than borrowing the body's surface
-- field. And the interior of the body is bounded instead of the bare 1/r^3
-- singularity: inside a sphere of radius R_mag the field is that of a
-- uniformly magnetized sphere, uniform and divergence-free and finite, which
-- keeps the central cell out of the magnetic energy sum where a bare 1/r^3
-- would outweigh the entire rest of the grid.
--
-- WHY THE MAGNETIZATION IS BURIED (R_mag < R)
-- A dipole field is a vacuum field: curl B = 0 everywhere it holds, so the
-- plasma outside the body carries no current on account of the body at all. A
-- uniformly magnetized sphere is not that: it is a dipole outside and a uniform
-- field inside, and the two meet in a surface current -- the magnetization
-- current that is the source of the whole field. Physically the current belongs
-- to the body, but a hybrid code has no way to be told so. It reads curl B and
-- calls the result an electron current, so a magnetization layer standing at
-- the body's own surface is handed to the solver as an electron fluid streaming
-- through the plasma at the surface, where the wind is.
--
-- Measured on a 10-cell body with B_ref = 1.85 mG in an IMF of 0.05 mG: the
-- layer, smeared to five or six cells by the staircase a sphere makes on a
-- cubic grid, carries curl B about a thousand times the value on either side of
-- it. That is an electron drift of ten times the wind speed and a motional
-- field of some 770 times the wind's own, present in the initial condition,
-- before a single step. It grows on itself and ends the run in a couple of
-- hundred steps, while the wind in that time covers less than half a cell.
--
-- So the magnetized sphere is made smaller than the body and its current is
-- buried where there is no plasma to hand it to: inside the absorptive region,
-- which empties of particles and where the solver holds E = 0. Nothing outside
-- changes, because the exterior field of a uniformly magnetized sphere is the
-- same dipole whatever the sphere's radius, as long as the moment is the same
-- -- and the moment is stated by B_ref at the body surface, not by R_mag. The
-- magnetopause stands where it stood, and so does the time step, which is sized
-- on the surface field the plasma can actually reach.
--
-- The price is the interior field, which grows as (R/R_mag)^3 and no longer
-- means anything physical. It has to be kept out of the magnetic energy sum;
-- groups/diag.lua does that using the body recorded by groups/init_field.lua.
--
-- E is the motional field of the wind, imposed everywhere outside the body and
-- zero inside it.
--
-- Parameters:
--   B_ref           [G]      -- |B| of the dipole at the equatorial surface r=R
--   R               [cm]     -- body radius
--   center_x/y/z    [cm]     -- body center position
--   B0              {x,y,z}  [G]       -- ambient (interplanetary) field
--   E0              {x,y,z}  [esu/cm]  -- motional electric field of the wind
-- Returns: maximum |B| outside the body
-- ---------------------------------------------------------------------------
function P.planet_dipole_imf(grid, B_ref, R, center_x, center_y, center_z, B0, E0)
    local h  = grid.step
    -- Dipole moment: B_eq(R) = B_ref, so BR = B_ref*R^3 with the moment along
    -- +z (B = +2*B_ref at the pole, -B_ref at the equator, both at r = R).
    local BR = B_ref * pow(R, 3)
    local R2 = R * R

    -- Five cells of burial. The magnetization layer is one cell thick in
    -- principle and about five in practice, because the sphere it sits on is a
    -- staircase on a cubic grid and the solver's curl reaches a cell further
    -- still; five cells put all of it inside the body with room to spare. Two
    -- cells is the smallest sphere that is a sphere at all rather than a
    -- handful of cells, so a body under seven cells cannot bury anything and
    -- says so instead of failing later at the surface.
    local R_mag = R - 5.0*h
    if R_mag < 2.0*h then
        error(string.format(
            "em_field.planet_dipole_imf: body radius %.3g cells is too small. "
            .. "The magnetization has to sit at least 5 cells inside the body "
            .. "and be at least 2 cells across, so the body needs 7; otherwise "
            .. "its surface current lands in the plasma and the run dies at the "
            .. "body surface within a few hundred steps.", R/h))
    end
    local R_mag2 = R_mag * R_mag
    -- Interior of the uniformly magnetized sphere: uniform, along the moment,
    -- equal to the polar field of the same moment at the sphere's own surface.
    -- With the sphere buried this is (R/R_mag)^3 times the body's surface value
    -- and is not a physical field of anything -- see the note above.
    local B_in = 2.0 * BR / pow(R_mag, 3)

    -- The strongest field the PLASMA can reach, which is the number worth
    -- printing and the one peak_field() in groups/state_schema.lua predicts.
    -- The buried interior is stronger by construction and no plasma is ever in
    -- it, so it is left out.
    local B_max = -math.huge

    for i = 0, grid:size_x() - 1 do
    for j = 0, grid:size_y() - 1 do
    for k = 0, grid:size_z() - 1 do
        local x = i*h - center_x
        local y = j*h - center_y
        local z = k*h - center_z

        local cell = grid:at(i,j,k)
        local xs, ys, zs, r2, Bx, By, Bz

        xs = x + 0.5*h
        r2 = xs*xs + y*y + z*z
        if r2 < R_mag2 then Bx = B0.x else Bx = 3*BR*xs*z / pow(r2, 2.5) + B0.x end
        cell.B.x = Bx

        ys = y + 0.5*h
        r2 = x*x + ys*ys + z*z
        if r2 < R_mag2 then By = B0.y else By = 3*BR*ys*z / pow(r2, 2.5) + B0.y end
        cell.B.y = By

        zs = z + 0.5*h
        r2 = x*x + y*y + zs*zs
        if r2 < R_mag2 then Bz = B_in + B0.z
                  else Bz = BR*(3*zs*zs - r2) / pow(r2, 2.5) + B0.z end
        cell.B.z = Bz

        -- The body itself: absorptive, so the wind that reaches it is taken out
        -- of the run instead of piling up inside a field it cannot be pushed
        -- through, and empty, so the solver zeroes E and UE there and the body
        -- acts as the inner boundary it is meant to be.
        if x*x + y*y + z*z < R2 then
            cell.state = CellState.cs_absorptive
            cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
        else
            cell.E.x, cell.E.y, cell.E.z = E0.x, E0.y, E0.z
            B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
        end
    end
    end
    end

    print_mpi.print_root(proc_idx, "planet_dipole_imf: R = ", R,
                         "  R_mag = ", R_mag, "  B_ref = ", B_ref,
                         "  B_max (outside the body) = ", B_max, "\n")
    return B_max
end

-- ---------------------------------------------------------------------------
-- center_magnetic_dipole_field -- dipole at box center superimposed on a uniform field B0z
--
-- Physical picture: a current loop at the box center creates the dipole;
-- a uniform external field B0z is added on top. The two fields cancel at
-- some distance (magnetopause) and reinforce at others.
-- The dipole moment p is a free parameter (dimensional: G*cm^3).
--
-- Parameters:
--   p       [G*cm^3] -- dipole moment (sets field strength)
--   B0z     [G]      -- superimposed uniform Bz (may be 0)
--   center_x/y/z [cm] -- dipole center position
-- Returns: maximum |B| in the grid
-- ---------------------------------------------------------------------------
function P.center_magnetic_dipole_field(grid, p, B0z, center_x, center_y, center_z)
    local h     = grid.step
    local B_max = 0.0

    for kx = 0, grid:size_x() - 1 do
    for ky = 0, grid:size_y() - 1 do
    for kz = 0, grid:size_z() - 1 do
        local x = kx*h - center_x
        local y = ky*h - center_y
        local z = kz*h - center_z

        local r2, r5, Bx, By, Bz

        r2 = (x + 0.5*h)*(x + 0.5*h) + y*y + z*z
        r5 = pow(r2, 2.5)
        Bx = 3*p*(x + 0.5*h)*z / r5
        grid:at(kx, ky, kz).B.x = Bx

        r2 = x*x + (y + 0.5*h)*(y + 0.5*h) + z*z
        r5 = pow(r2, 2.5)
        By = 3*p*(y + 0.5*h)*z / r5
        grid:at(kx, ky, kz).B.y = By

        r2 = x*x + y*y + (z + 0.5*h)*(z + 0.5*h)
        r5 = pow(r2, 2.5)
        Bz = p*(3*(z + 0.5*h)*(z + 0.5*h) - r2) / r5 + B0z
        grid:at(kx, ky, kz).B.z = Bz

        B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
    end
    end
    end

    print_mpi.print_root(proc_idx, "center_magnetic_dipole_field: p = ", p,
                         "  B0z = ", B0z, "  B_max = ", B_max, "\n")
    return B_max
end

return P
