-- em_field.lua -- Magnetic and electric field initialization
--
-- FIELD GEOMETRY LIBRARY
-- ----------------------
-- Seven initialization functions correspond to seven physical scenarios:
--
--   uniform          -- constant B and E everywhere (solar-wind benchmark, simple expansion)
--   dipole_pole      -- cloud expands ABOVE the magnetic pole of a distant dipole
--   dipole_equator   -- cloud expands in the EQUATORIAL PLANE of a distant dipole
--   planet_dipole    -- full 3D planetary dipole; planet body is made absorptive
--   planet_dipole_imf -- planetary dipole in a wind that carries its own uniform field
--   center_magnetic_dipole_field    -- dipole at the center of the box, uniform B0 superimposed
--   coils            -- coaxial circular current loops (magnetic nozzle)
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
-- cell_is_in_body -- does cell (i,j,k) belong to a spherical body?
--
-- The question is asked at the cell's own centre, which sits half a cell above
-- the node (i*h, j*h, k*h) the field offsets in this file are measured from. The
-- two things the answer decides are properties of the cell as a volume: the
-- absorptive state, which decides which particles are taken out of the run, and
-- a particle belongs to the cell that contains it; and the solid flag, which
-- tells the solver there is no plasma in that volume to write an E from. Cut at
-- the corner instead, the body sat half a cell low along every axis while the
-- dipole it belongs to stayed where it was put, so it reached half a cell too
-- far on one side of the centre and half a cell too short on the other
-- (docs/audits/Code_Audit_2026-09-05.md, 3).
--
-- One function rather than the same three lines at each site, because two of the
-- sites have to agree about the same body: the field initializer decides which
-- cells the body owns, and groups/diag.lua leaves exactly those out of the field
-- energy sums. A half-cell disagreement between them puts a shell of body cells
-- -- the strongest field in the box -- back into W_mf.
-- ---------------------------------------------------------------------------
function P.cell_is_in_body(h, i, j, k, center_x, center_y, center_z, R)
    local x = (i + 0.5)*h - center_x
    local y = (j + 0.5)*h - center_y
    local z = (k + 0.5)*h - center_z
    return x*x + y*y + z*z < R*R
end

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

    print_mpi.print_root(proc_idx, "  dipole_pole: dipole_z = ", dipole_z,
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

    print_mpi.print_root(proc_idx, "  dipole_equator: dipole_x = ", dipole_x,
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

        -- Cells inside the planet body become absorptive boundaries: the
        -- particles that reach them are taken out of the run, and `solid`
        -- tells the field solver that there is no plasma there to write an E
        -- from, which is what holds the body's own dipole in place.
        --
        -- Which cells those are is settled by cell_is_in_body at the top of this
        -- file, at the cell's centre and not at the corner it is indexed by.
        if P.cell_is_in_body(h, i, j, k, center_x, center_y, center_z, R) then
            grid:at(i,j,k).state = CellState.cs_absorptive
            grid:at(i,j,k).solid = true
        end

        B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
    end
    end
    end

    print_mpi.print_root(proc_idx, "  planet_dipole: R = ", R,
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
        -- through, and solid, so the solver zeroes E and UE there and the body
        -- acts as the inner boundary it is meant to be. Being empty used to be
        -- enough for that second half -- a body holds no particles, so every
        -- threshold sweep floors it -- but a case is now free to let Ohm's law
        -- run in floored cells (state.freeze_empty_cell_field), and a body is
        -- not one of the regions that means.
        --
        -- The same test as in planet_dipole, and the same function: the cell's
        -- centre, not the corner it is indexed by. groups/diag.lua asks it of
        -- this very shape when it leaves the body out of the field energy.
        if P.cell_is_in_body(h, i, j, k, center_x, center_y, center_z, R) then
            cell.state = CellState.cs_absorptive
            cell.solid = true
            cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0
        else
            cell.E.x, cell.E.y, cell.E.z = E0.x, E0.y, E0.z
            B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
        end
    end
    end
    end

    print_mpi.print_root(proc_idx, "  planet_dipole_imf: R = ", R,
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

    print_mpi.print_root(proc_idx, "  center_magnetic_dipole_field: p = ", p,
                         "  B0z = ", B0z, "  B_max = ", B_max, "\n")
    return B_max
end

-- ---------------------------------------------------------------------------
-- coils -- coaxial circular current loops, the magnetic nozzle of a pulsed
-- (laser-fusion) rocket
--
-- Physical picture: one or more thin circular coils share the z axis through
-- the anchor, the point where the plasma is released. Each is placed by its
-- axial offset from that point, its radius and its current; the field is the
-- exact vacuum field of the loops, superimposed. A positive current gives +z
-- on the axis.
--
-- The field of a thin loop grows as 1/d at distance d from the wire, so it is
-- bounded here by giving the wire a radius a (wire_radius_h cells): a point
-- closer than a to a wire takes the field at the nearest point of the tube
-- surface. The cells whose centres lie inside a tube are the coil itself, and
-- they are made absorptive and solid for the same reason the planet body is
-- (see planet_dipole_imf): curl B there is the coil current, a hybrid code
-- reads curl B as an electron current, and a solid cell is where the solver
-- holds E = 0 instead of turning that current into a motional field. A plasma
-- that reaches the coil is stopped by it, as it would be by a real winding.
--
-- CGS-Gaussian with the current in amperes: I[statA] = I[A]*c/10, so the
-- prefactor 2*I/c of the loop formula is 0.2*I[A].
--
-- Parameters:
--   coils      list of { z = [cm, offset from the anchor], radius = [cm],
--              current = [A] }
--   a          [cm] wire radius, the bound on the near-wire field
--   center_x/y/z [cm] anchor position
-- Returns: maximum |B| outside the coils
-- ---------------------------------------------------------------------------

-- Complete elliptic integrals K(m) and E(m), m = k^2 < 1, by the arithmetic-
-- geometric mean: quadratic convergence, so a handful of iterations reach
-- double precision for every m the grid can produce.
local function elliptic_KE(m)
    local a, b = 1.0, math.sqrt(1.0 - m)
    local sum, weight = 0.5 * m, 1.0
    for _ = 1, 40 do
        local c = 0.5 * (a - b)
        a, b = 0.5 * (a + b), math.sqrt(a * b)
        sum = sum + weight * c * c
        weight = 2.0 * weight
        if math.abs(c) < 1e-16 * a then break end
    end
    local K = math.pi / (2.0 * a)
    return K, K * (1.0 - sum)
end

-- Field (B_rho, B_z) in Gauss of one loop of radius R [cm] carrying I [A], at
-- cylindrical radius rho and axial distance zeta from the loop plane.
function P.loop_field(R, I, rho, zeta)
    local zeta2 = zeta * zeta
    local plus2 = (R + rho) * (R + rho) + zeta2
    local minus2 = (R - rho) * (R - rho) + zeta2
    local K, E = elliptic_KE(4.0 * R * rho / plus2)
    local pre = 0.2 * I / math.sqrt(plus2)
    local Bz = pre * (K + (R * R - rho * rho - zeta2) / minus2 * E)
    -- B_rho vanishes on the axis by symmetry, and the formula is 0/0 there.
    local Brho = 0.0
    if rho > 1e-9 * R then
        Brho = pre * zeta / rho * (-K + (R * R + rho * rho + zeta2) / minus2 * E)
    end
    return Brho, Bz
end

-- Field of all coils at (x, y, z) relative to the anchor, with every wire
-- bounded at radius a.
function P.coils_field_at(coils, a, x, y, z)
    local rho = math.sqrt(x * x + y * y)
    local Bx, By, Bz = 0.0, 0.0, 0.0
    for _, coil in ipairs(coils) do
        local r, zeta = rho, z - coil.z
        local dr = r - coil.radius
        local d = math.sqrt(dr * dr + zeta * zeta)
        if d < a then
            -- Pushed out to the tube surface along the same direction; a point
            -- on the wire itself has none and is taken on the inner side, where
            -- the field of a loop is strongest.
            if d > 0.0 then
                r, zeta = coil.radius + dr * a / d, zeta * a / d
            else
                r, zeta = coil.radius - a, 0.0
            end
        end
        local Brho, Bzc = P.loop_field(coil.radius, coil.current, r, zeta)
        if rho > 0.0 then
            Bx = Bx + Brho * x / rho
            By = By + Brho * y / rho
        end
        Bz = Bz + Bzc
    end
    return Bx, By, Bz
end

-- Is the centre of cell (i,j,k) inside a coil's wire tube? The same cell-centre
-- convention as cell_is_in_body.
local function cell_is_in_coil(coils, a, h, i, j, k, center_x, center_y, center_z)
    local x = (i + 0.5)*h - center_x
    local y = (j + 0.5)*h - center_y
    local z = (k + 0.5)*h - center_z
    local rho = math.sqrt(x * x + y * y)
    for _, coil in ipairs(coils) do
        local dr, dz = rho - coil.radius, z - coil.z
        if dr * dr + dz * dz < a * a then return true end
    end
    return false
end

function P.coils(grid, coils, a, center_x, center_y, center_z)
    local h = grid.step
    local B_max = 0.0
    local wire_cells = 0

    for i = 0, grid:size_x() - 1 do
    for j = 0, grid:size_y() - 1 do
    for k = 0, grid:size_z() - 1 do
        local x = i*h - center_x
        local y = j*h - center_y
        local z = k*h - center_z
        local cell = grid:at(i,j,k)

        -- Each component at its own Yee edge, as in the dipole shapes above.
        local Bx = P.coils_field_at(coils, a, x + 0.5*h, y, z)
        local _, By = P.coils_field_at(coils, a, x, y + 0.5*h, z)
        local _, _, Bz = P.coils_field_at(coils, a, x, y, z + 0.5*h)
        cell.B.x, cell.B.y, cell.B.z = Bx, By, Bz
        cell.E.x, cell.E.y, cell.E.z = 0.0, 0.0, 0.0

        if cell_is_in_coil(coils, a, h, i, j, k, center_x, center_y, center_z) then
            cell.state = CellState.cs_absorptive
            cell.solid = true
            wire_cells = wire_cells + 1
        else
            B_max = math.max(B_max, math.sqrt(Bx*Bx + By*By + Bz*Bz))
        end
    end
    end
    end

    print_mpi.print_root(proc_idx, "  coils: ", #coils, " coil(s), wire radius = ", a,
                         "  wire cells = ", wire_cells,
                         "  B_max (outside the coils) = ", B_max, "\n")
    return B_max
end

return P
