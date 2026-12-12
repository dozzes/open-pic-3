-- groups/init_particles.lua -- Particle placement, generalized over state.groups[].
--
-- 8-octant ellipsoidal lattice, spherical-shell packing, conical lattice, and
-- uniform background lattice placement, operating on an arbitrary group table
-- instead of a fixed "cloud"/"backgr" pair, dispatched on the pair
-- (`group.config.geometry`, `group.macro_packing`) -- the shape the population
-- occupies and the way macroparticles are packed into it are independent
-- choices, and only the first of them exists outside PIC.
--
-- Where a population sits is one question and where it is HEADED is another,
-- so `config.motion` is a third, independent choice: every placement here reads
-- it through a `velocity_at` of its own rather than hardwiring a velocity rule
-- into a shape. That is what lets one ellipsoid be an expanding release and
-- another a plasmoid, and one cone a collimated jet and another a plume.
--
-- This module also owns the two counting functions that
-- sim/lib/parts_count.lua provided for the legacy pipeline
-- (get_cloud_parts_num / get_backgr_parts_num). parts_count.lua is NOT
-- reused here: it depends on a global `cloud_R0` set by its caller, which
-- has no equivalent once there can be more than one spherical group -- see
-- the design plan's rationale for keeping this generalization self-contained
-- instead of adapting the legacy module's globals.

local P = {}

-- ParticleGroups stores charge and mass in proton units (Z and A), while a
-- groups/ case states the physical ion mass in grams.  Keep that conversion in
-- the one constructor used by every placement branch.  Passing (1, 1) here is
-- harmless only for a proton group; for any other species it changes both the
-- Lorentz acceleration and the kinetic-energy diagnostic while physics.lua
-- continues to report the requested species' RL/Wci.
local function engine_mass_mp(group)
    return group.mi / require("cgs").mp
end

-- The production-path guard against a future unit regression: the values used
-- by push_particle() must be the values the case declared.  It is a function
-- of its own rather than the tail of the constructor below because the native
-- fast path registers its group inside C++ and has to answer the same check.
local function verify_engine_group(group, mass_mp)
    local engine_group = pic_particle_groups:get_group(group.name)
    if engine_group.charge ~= group.Z or engine_group.mass ~= mass_mp then
        error(string.format(
            "particle group '%s' registered as Z=%g, A=%g; expected Z=%g, A=%g",
            group.name, engine_group.charge, engine_group.mass, group.Z, mass_mp))
    end
    return engine_group.id
end

local function create_engine_group(group)
    local mass_mp = engine_mass_mp(group)
    local diag = group.save_particles and Diagnostics.save_all
                 or Diagnostics.save_grid_values
    local created = pic_particle_groups:create_group(group.name, group.Z, mass_mp, diag)
    if not created then
        error("particle group '" .. group.name .. "' already exists")
    end
    return verify_engine_group(group, mass_mp)
end

local function random_offset(dist)
    return dist * (math.random() - 0.5)
end

-- Velocity plus a Maxwellian kick for a warm group; identity, no draws, for a cold one.
-- Applied after W0_num takes the bulk velocity; every MPI rank draws the same numbers.
local function thermal_kick(group)
    local sigma = group.v_th or 0.0
    if sigma <= 0.0 then
        return function(vx, vy, vz) return vx, vy, vz end
    end
    local thermal = require("thermal")
    return function(vx, vy, vz)
        return thermal.maxwellian(sigma, math.random, vx, vy, vz)
    end
end

-- A placement loop can run for minutes with nothing on stdout -- a background
-- lattice or a dense cloud both do this -- and a silent console reads as a
-- hang. One dot per DOT_STEP macroparticles placed is a heartbeat: each
-- placement opens a row labeled with its group's name, streams dots onto it
-- as the lattice fills, and closes it with a newline, so every dot run on the
-- screen says which group it belongs to. The dot itself is printed at the one
-- point in each placement function where pk already advances, so it costs one
-- integer comparison per particle rather than a call of its own.
local DOT_STEP = 2000000

-- Result rows in the same "  label value" grid as the setup table
-- (groups/sim_core.lua), so the whole startup screen shares one alignment and
-- one way of writing numbers (print_mpi.number).
local function row(proc_idx, name, value)
    print_mpi.print_root(proc_idx, string.format("  %-22s %s\n", name, print_mpi.number(value)))
end

-- ============================================================================
-- GEOMETRY (pure, no globals -- replaces parts_count.lua for groups/)
-- ============================================================================
-- A beam occupies an ellipsoid or a cone, sized by the three semi-axes
-- Rx/Ry/Rz the case declares in cm (see state_schema.lua). Everything that has
-- to agree about that region -- the volume the density is divided by, the
-- macroparticle count reserved for it, the points actually placed, and the
-- holes the background lattice must leave -- is derived from the helpers below,
-- so no two of them can disagree about where the surface is.
--
-- The ISOTROPIC ellipsoid and the CIRCULAR cylinder each get their own
-- expression rather than being evaluated as special cases of the general
-- formulas. Not for speed: (x/R)^2+(y/R)^2+(z/R)^2 <= 1 and x^2+y^2+z^2 <= R^2
-- are the same test in exact arithmetic but not in doubles, and a lattice point
-- sitting exactly on the surface would change side. Those two shapes are what
-- every completed run used, and their placement has to stay reproducible to the
-- bit.

-- A beam axis may carry a sign: "-z" is the same geometry as "z", travelled the
-- other way. The letter says which coordinate is the axis, the sign says which
-- end of it the beam is headed for. Everything below works in the axis's OWN
-- coordinate, which increases toward the direction of travel, and the sign is
-- applied once on the way back to (x,y,z). The sign lives here rather than on
-- `Ma`, which is a Mach NUMBER -- a ratio of speeds, with no direction in it.
-- The speed it states is also what sizes Rg, the beam's own W0 and, with no
-- other beam to outvote it in the maximum, the time step, so a negative one
-- would take those with it instead of only turning the beam around.
--
-- Multiplying by the +1.0 of an unsigned axis is exact for every double, so no
-- completed run moves by a bit.
local function axis_parts(axis)
    if axis:sub(1, 1) == "-" then return axis:sub(2), -1.0 end
    return axis, 1.0
end

-- Splits a displacement into (along-axis, transverse1, transverse2) so that
-- cone maths can be written once and reused for any of the three axes. The
-- along-axis component comes back measured toward where the beam is going, so
-- that a cone flares in its direction of travel and not behind it.
local function axis_split(axis, dx, dy, dz)
    local letter, sign = axis_parts(axis)
    if letter == "x" then return sign * dx, dy, dz end
    if letter == "y" then return sign * dy, dx, dz end
    return sign * dz, dx, dy
end

-- The same split applied to the semi-axes: which one is the cone's half-LENGTH,
-- and which two size its cross-section. Returned in axis_split's order so the
-- two can never disagree about which coordinate is which. The sign is dropped
-- before the split -- a semi-axis is a size, and a negative half-length would
-- put the cone's base beyond its own tip.
local function axis_semi_axes(axis, Rx, Ry, Rz)
    local letter = axis_parts(axis)
    return axis_split(letter, Rx, Ry, Rz)
end

-- Cross-section scale at axial coordinate `a`: 1 at the base (a = -half) and
-- `tip` at the tip (a = +half), linear in between. With tip = 1.0 the leading
-- factor is exactly zero, so this returns exactly 1.0 and a cone IS a cylinder,
-- down to the last bit of every radius it multiplies.
local function cone_scale(tip, a, half)
    return 1.0 + (tip - 1.0) * (a + half) / (2.0 * half)
end

-- Number of lattice points at spacing `dist` inside an ellipsoid of semi-axes
-- (Rx,Ry,Rz) centered at the origin, generated by 8-octant mirroring of the
-- (+,+,+) octant. With the three semi-axes equal this is the sphere count of
-- parts_count.get_cloud_parts_num, parameterized instead of reading the global
-- `cloud_R0`.
function P.count_ellipsoid(Rx, Ry, Rz, dist)
    local isotropic = (Rx == Ry) and (Ry == Rz)
    local Rx_Sq = Rx * Rx
    local macro_num = 0
    for x = 0.0, Rx + dist, dist do
    for y = 0.0, Ry + dist, dist do
    for z = 0.0, Rz + dist, dist do
        local inside
        if isotropic then
            inside = (x*x + y*y + z*z) <= Rx_Sq
        else
            local ax, ay, az = x/Rx, y/Ry, z/Rz
            inside = (ax*ax + ay*ay + az*az) <= 1.0
        end
        if inside then
            macro_num = macro_num + 1
            if z ~= 0.0 then macro_num = macro_num + 1 end
            if y ~= 0.0 then macro_num = macro_num + 1 end
            if x ~= 0.0 then macro_num = macro_num + 1 end
            if x ~= 0.0 and y ~= 0.0 then macro_num = macro_num + 1 end
            if x ~= 0.0 and z ~= 0.0 then macro_num = macro_num + 1 end
            if y ~= 0.0 and z ~= 0.0 then macro_num = macro_num + 1 end
            if x ~= 0.0 and y ~= 0.0 and z ~= 0.0 then macro_num = macro_num + 1 end
        end
    end
    end
    end
    return macro_num
end

-- Lattice nodes at spacing `dist` inside a cone: half-length `half` along
-- `axis`, cross-section semi-axes (s1,s2) at the base scaling to `tip` times
-- those at the tip. `visit` receives the offset in (x,y,z) and the local
-- (a, t1, t2, scale), which is what a velocity rule needs and would otherwise
-- have to re-derive. P.count_cone and place_cone both drive this iterator, so
-- the two can never disagree about how many macroparticles a jet holds.
local function iterate_cone(half, s1, s2, tip, dist, axis, visit)
    local letter, sign = axis_parts(axis)
    local circular = (s1 == s2)
    local base_Sq  = s1 * s1
    -- The transverse loop must reach the WIDEST cross-section, which is the tip
    -- when the cone flares and the base when it converges.
    local widest = math.max(s1, s2) * math.max(1.0, tip)
    local n_t = math.floor(widest / dist)
    local n_a = math.floor(half / dist)
    for i = -n_t, n_t do
    for j = -n_t, n_t do
        local t1, t2 = i * dist, j * dist
        for k = -n_a, n_a do
            local a = k * dist
            local f = cone_scale(tip, a, half)
            local inside
            if circular and f == 1.0 then
                inside = (t1*t1 + t2*t2) <= base_Sq
            else
                local a1, a2 = t1/(s1*f), t2/(s2*f)
                inside = (a1*a1 + a2*a2) <= 1.0
            end
            if inside then
                -- The offset goes back into the box's coordinates, where the
                -- sign matters; the local `a` handed to `visit` stays in the
                -- axis's own coordinate, which is where a velocity rule wants
                -- to be written.
                local da = sign * a
                if letter == "x" then
                    visit(da, t1, t2, a, t1, t2, f)
                elseif letter == "y" then
                    visit(t1, da, t2, a, t1, t2, f)
                else
                    visit(t1, t2, da, a, t1, t2, f)
                end
            end
        end
    end
    end
end

function P.count_cone(half, s1, s2, tip, dist, axis)
    local n = 0
    iterate_cone(half, s1, s2, tip, dist, axis, function() n = n + 1 end)
    return n
end

-- The volume the beam's ions are spread over, and the number of
-- macroparticles that fill it -- the two numbers physics.lua turns into
-- `group.density` and `group.ni`.
function P.region_volume(group)
    local pi = math.pi
    local Rx, Ry, Rz = group.Rx, group.Ry, group.Rz
    local config = group.config
    if config.geometry == "cone" then
        local half, s1, s2 = axis_semi_axes(config.axis, Rx, Ry, Rz)
        local tip = config.cone_tip_ratio
        local length = 2.0 * half
        if tip == 1.0 and s1 == s2 then
            return pi * s1^2 * length
        end
        -- integral of the elliptical cross-section pi*(s1*f)*(s2*f) along the
        -- axis, with f linear from 1 to tip: the mean of f^2 is (1+t+t^2)/3.
        return pi * s1 * s2 * length * (1.0 + tip + tip*tip) / 3.0
    end
    if (Rx == Ry) and (Ry == Rz) then
        return (4.0/3.0) * pi * Rx^3
    end
    return (4.0/3.0) * pi * Rx * Ry * Rz
end

-- Continuum <v^2> coefficient used by physics.lua for the initial kinetic
-- energy.  It belongs beside the placement formulas: changing how a shape is
-- aimed must change its energy normalization in the same module.
--
-- An ellipsoidal homologous release has one fifth of v_max^2 in each of its
-- three normalized coordinates, hence W/(M v_max^2) = 3/10.  A radial cone is
-- different: every particle has the same axial v_max and a transverse velocity
-- from the virtual apex.  Averaging a uniform elliptical cross-section gives
--
--   <v_perp^2>/v_max^2 = (s1^2+s2^2)(tip-1)^2/(16 half^2).
--
-- Directed populations have no transverse spread and retain the usual 1/2.
function P.kinetic_energy_factor(group)
    local config = group.config
    if config.motion == "directed" then return 0.5 end
    if config.geometry == "ellipsoid" then return 0.3 end
    if config.geometry == "cone" then
        local half, s1, s2 = axis_semi_axes(
            config.axis, group.Rx, group.Ry, group.Rz)
        local flare = config.cone_tip_ratio - 1.0
        local transverse = (s1*s1 + s2*s2) * flare*flare / (16.0 * half*half)
        return 0.5 * (1.0 + transverse)
    end
    error("group '" .. group.name .. "': no kinetic-energy factor for geometry '"
          .. tostring(config.geometry) .. "'")
end

-- Solid angle the release opens into, for the braking radius in physics.lua.
-- It lives here for the same reason the energy factor above does: the number
-- follows from how place_cone aims its particles, and that formula is here.
--
-- A radial cone drives field out of a CONE, not out of a sphere, so the
-- magnetic energy it has to displace to reach radius R is (B0^2/8pi)(Omega/3)R^3
-- rather than (B0^2/8pi)(4pi/3)R^3. Ignoring that is not a small error: at the
-- one steradian of a laser-plasma plume the swept volume is a twelfth of the
-- sphere's, so the sphere formula understates the radius by (4pi/Omega)^(1/3).
--
-- place_cone sends every ray from a virtual apex at 2*half/(tip-1) behind the
-- base center, so the half-angles are atan(s1/apex_len) and atan(s2/apex_len).
-- With the circular cross-section every case in the tree uses (s1 = s2),
-- Omega = 2pi(1 - cos(theta)) is exact; an elliptical one is carried on the
-- geometric mean of the two tangents, which is the same expression again when
-- they agree. A converging cone (tip < 1) puts its apex in front instead of
-- behind, and opens the same angle either way, hence the absolute value.
--
-- Everything else returns the full sphere, which leaves its braking radius
-- exactly as it stands: an ellipsoidal release does expand into 4pi, and a
-- directed population does not expand at all -- its Rb is a reference number
-- (see physics.lua) and giving it a solid angle would move a logged quantity
-- without making it mean any more.
function P.release_solid_angle(group)
    local config = group.config
    if config.geometry == "cone" and config.motion ~= "directed" then
        local half, s1, s2 = axis_semi_axes(
            config.axis, group.Rx, group.Ry, group.Rz)
        local apex_len = math.abs(2.0 * half / (config.cone_tip_ratio - 1.0))
        local tan_theta = math.sqrt((s1 / apex_len) * (s2 / apex_len))
        return 2.0 * math.pi
               * (1.0 - 1.0 / math.sqrt(1.0 + tan_theta * tan_theta))
    end
    return 4.0 * math.pi
end

function P.count_region(group)
    local config = group.config
    if config.geometry == "cone" then
        local half, s1, s2 = axis_semi_axes(config.axis, group.Rx, group.Ry, group.Rz)
        return P.count_cone(half, s1, s2, config.cone_tip_ratio,
                            group.macro_dist, config.axis)
    end
    return P.count_ellipsoid(group.Rx, group.Ry, group.Rz, group.macro_dist)
end

-- The region one beam occupies, in ABSOLUTE coordinates and with the shape
-- decisions already made -- everything P.point_in_region needs to answer
-- "inside?" without reaching back into the group's config on every point.
function P.region_of(group)
    local config = group.config
    local r = {
        geometry = config.geometry,
        x = group.x, y = group.y, z = group.z,
        Rx = group.Rx, Ry = group.Ry, Rz = group.Rz,
    }
    if config.geometry == "cone" then
        r.axis = config.axis
        r.tip  = config.cone_tip_ratio
        r.half, r.s1, r.s2 = axis_semi_axes(config.axis, group.Rx, group.Ry, group.Rz)
        r.circular = (r.s1 == r.s2)
    else
        r.isotropic = (group.Rx == group.Ry) and (group.Ry == group.Rz)
    end
    return r
end

-- The regions the background lattice must leave empty, one per beam.
-- physics.lua counts the background macroparticles and P.init places them, so
-- both call this rather than each building its own list: any divergence
-- between the two shows up only as a particle-count mismatch at startup.
function P.build_exclude_regions(beams)
    local regions = {}
    for _, group in ipairs(beams) do
        regions[#regions + 1] = P.region_of(group)
    end
    return regions
end

-- Is (px,py,pz) inside the region `s`?
--
-- `strict` picks the boundary convention, and with it the exact expression used
-- for the isotropic ellipsoid: the background lattice leaves out every point up
-- to and including the surface (sqrt(d2) <= R), while the Te fill in
-- init_field.lua fills only cells strictly inside it (d2 < R^2). The two agree
-- in exact arithmetic and differ only for a point landing exactly on the
-- surface -- each is kept in the form its own caller has always used, so that
-- no archived run can move a particle or a cell across the boundary.
function P.point_in_region(s, px, py, pz, strict)
    local dx, dy, dz = px - s.x, py - s.y, pz - s.z
    if s.geometry == "cone" then
        local a, t1, t2 = axis_split(s.axis, dx, dy, dz)
        if math.abs(a) > s.half then return false end
        local f = cone_scale(s.tip, a, s.half)
        if s.circular and f == 1.0 then
            if strict then return (t1*t1 + t2*t2) < s.s1 * s.s1 end
            return (t1*t1 + t2*t2) <= s.s1 * s.s1
        end
        local a1, a2 = t1/(s.s1*f), t2/(s.s2*f)
        if strict then return (a1*a1 + a2*a2) < 1.0 end
        return (a1*a1 + a2*a2) <= 1.0
    end
    if s.isotropic then
        if strict then return (dx*dx + dy*dy + dz*dz) < s.Rx * s.Rx end
        return math.sqrt(dx*dx + dy*dy + dz*dz) <= s.Rx
    end
    local ax, ay, az = dx/s.Rx, dy/s.Ry, dz/s.Rz
    if strict then return (ax*ax + ay*ay + az*az) < 1.0 end
    return (ax*ax + ay*ay + az*az) <= 1.0
end

local function point_excluded(px, py, pz, exclude_regions)
    for _, s in ipairs(exclude_regions) do
        if P.point_in_region(s, px, py, pz, false) then return true end
    end
    return false
end

-- The uniform lattice along one axis: the coordinate of its first site, how
-- many sites there are, and which of them lies nearest `origin_c`.
-- Site j is at `first + j*dist`, j = 0 .. sites-1.
--
-- Two rules and nothing else. The PHASE comes from `origin_c`, which keeps the
-- background registered to the beam (see P.lattice_origin). The EXTENT is the
-- cells a particle is allowed to live in: the engine kills a particle whose
-- home cell lies within `guard_cells` of either face (check_particle.cpp), so
-- the live span is `[boundary_width, length - boundary_width)` -- closed below,
-- open above, and centred on the box.
--
-- The open upper end is what makes the plasma uniform. A half-open interval one
-- cell long holds exactly `macro_on_step` sites whatever the lattice phase, so
-- every live cell receives the same number and the density is right up to the
-- guard layer. Closing that interval at its top instead, as the octant
-- construction here used to, put a site exactly on the last live cell's lower
-- edge and none above it, leaving that cell with one site where its neighbours
-- had four -- a permanently under-dense shell on the three far faces, and, in a
-- driven case, a box that filled itself up over the first crossing and looked
-- like a slow gain of background energy.
function P.axis_lattice(origin_c, length, boundary_width, dist)
    -- Measured out from the wall rather than as `origin_c + k*dist`: the direct
    -- form subtracts two large coordinates, so the site that belongs exactly on
    -- the wall comes out a few times 1e-14 cells below it and the engine
    -- deletes that whole boundary plane on the first step. Of 500000 randomly
    -- drawn (h, nodes, boundary width, macro_on_step, beam offset) combinations
    -- the direct form loses a plane in 20 % and this form in none.
    local phase = math.fmod(origin_c - boundary_width, dist)
    if phase < 0.0 then phase = phase + dist end

    -- Registration to `origin_c` admits two phases, not one: a site on the
    -- origin, or the origin midway between two sites. Both are symmetric about
    -- it, so take whichever falls in the middle half of a spacing. A site
    -- standing exactly on `boundary_width` is a coin toss -- the engine keeps a
    -- particle while its coordinate is >= boundary_width, and the first push
    -- moves it by roundoff, half the time downwards -- and a background run
    -- lost its whole outermost row that way on two faces. Sites at sub-cell
    -- centres are also the better quadrature of the density they stand for:
    -- the midpoint rule rather than the left-endpoint one.
    if phase < 0.25 * dist or phase >= 0.75 * dist then
        phase = math.fmod(phase + 0.5 * dist, dist)
    end

    -- Counted from the first site and not from the wall, so that the count
    -- cannot disagree with the placement about the phase. The rounding guard
    -- this used to need is gone with the same argument: the end sites now clear
    -- both walls by a quarter of a spacing, so the quotient is that far from a
    -- whole number and `floor` cannot fall the wrong way.
    local first = boundary_width + phase
    local sites = math.floor((length - boundary_width - first) / dist) + 1

    -- The site NEAREST the origin, there being none exactly on it: the marker
    -- plane and line registered to it sit up to half a spacing off the axis.
    return first, sites, math.floor((origin_c - first) / dist + 0.5)
end

-- Number of lattice points at spacing `dist` inside the live region, EXCLUDING
-- any point that falls inside one of `exclude_regions` (as built by
-- P.build_exclude_regions, in absolute coordinates) -- generalizes
-- parts_count.get_backgr_parts_num from "outside the one cloud sphere" to
-- "outside every beam's region".
--
-- Walks the same points in the same order as place_uniform_lattice and applies
-- the same test to each, which is the only way the reserved count and the
-- placed count can be guaranteed to agree.
function P.count_uniform_minus_regions(origin, length_x, length_y, length_z, dist,
                                        boundary_width_x, boundary_width_y, boundary_width_z,
                                        exclude_regions)
    local first_x, sites_x = P.axis_lattice(origin.x, length_x, boundary_width_x, dist)
    local first_y, sites_y = P.axis_lattice(origin.y, length_y, boundary_width_y, dist)
    local first_z, sites_z = P.axis_lattice(origin.z, length_z, boundary_width_z, dist)

    local macro_num = 0
    for jx = 0, sites_x - 1 do
    for jy = 0, sites_y - 1 do
    for jz = 0, sites_z - 1 do
        if not point_excluded(first_x + jx*dist, first_y + jy*dist, first_z + jz*dist,
                              exclude_regions) then
            macro_num = macro_num + 1
        end
    end
    end
    end
    return macro_num
end

-- ============================================================================
-- BEAM PLACEMENT -- "ellipsoid", macro_packing = "lattice"
--
-- A cubic lattice at spacing `macro_dist`, clipped to the ellipsoid.  The
-- 8-octant mirroring below is only a way to build it quickly -- it is not what
-- distinguishes this packing from "shells", which mirrors the same way and
-- fills the same region.
-- ============================================================================
local function place_ellipsoid(state, group, pk_start)
    local macro_dist = group.macro_dist
    local macro_num  = group.macro_num
    local Rx, Ry, Rz = group.Rx, group.Ry, group.Rz
    local isotropic  = (Rx == Ry) and (Ry == Rz)
    local Rx_Sq      = Rx * Rx
    local gx, gy, gz = group.x, group.y, group.z
    local v_max      = group.v_max
    local mi         = group.mi
    local ni         = group.ni
    local jitter_enabled = group.jitter_enabled

    local jitter_dist = 0.5 * macro_dist
    local to_Rx       = Rx + macro_dist
    local to_Ry       = Ry + macro_dist
    local to_Rz       = Rz + macro_dist
    local pk          = pk_start
    local W0_num      = 0.0
    local next_dot    = pk_start + DOT_STEP
    print_mpi.print_root(state.proc_idx, string.format("  %-22s ", group.name))

    local function inside(x, y, z)
        if isotropic then return (x*x + y*y + z*z) <= Rx_Sq end
        local ax, ay, az = x/Rx, y/Ry, z/Rz
        return (ax*ax + ay*ay + az*az) <= 1.0
    end

    local soft_edge   = group.config.soft_edge_enabled and true or false
    local preserve_core_density = soft_edge and
                                  (group.config.soft_edge_preserve_core_density and true or false)
    local edge_width  = soft_edge and (group.config.soft_edge_width_h or 1.0) * state.h or 0.0
    local R_in        = Rx - edge_width
    -- The taper is a shell of constant WIDTH below the surface, so on a sphere
    -- it is stated in the radius itself. On an ellipsoid a constant width is not
    -- a constant fraction of the radius, so the ramp runs in the normalized
    -- coordinate instead, over whatever fraction `edge_width` is of the
    -- SHORTEST semi-axis -- the direction in which the shell is thickest
    -- relative to the body, and the one that would otherwise taper away first.
    local s_in = 1.0 - edge_width / math.min(Rx, Ry, Rz)

    local function taper(x, y, z)
        if not soft_edge then return 1.0 end
        if isotropic then
            local r = math.sqrt(x*x + y*y + z*z)
            if r <= R_in then return 1.0 end
            local w = (Rx - r) / edge_width
            return (w > 0.0) and w or 0.0
        end
        local ax, ay, az = x/Rx, y/Ry, z/Rz
        local s = math.sqrt(ax*ax + ay*ay + az*az)
        if s <= s_in then return 1.0 end
        local w = (1.0 - s) / (1.0 - s_in)
        return (w > 0.0) and w or 0.0
    end

    -- Where a macroparticle at (x,y,z) is aimed. Evaluated per mirrored point
    -- rather than by negating the base octant's components, because a
    -- "directed" beam's bulk velocity does NOT change sign with the position
    -- while a "radial" one's does; for the radial case the two are the same
    -- double, since negation and multiplication commute exactly.
    local directed  = group.config.motion == "directed"
    local axis, axis_sign = axis_parts(group.config.axis)
    local function velocity_at(x, y, z)
        if not directed then
            return v_max * x / Rx, v_max * y / Ry, v_max * z / Rz
        end
        local v = axis_sign * v_max
        if axis == "x" then return v, 0.0, 0.0 end
        if axis == "y" then return 0.0, v, 0.0 end
        return 0.0, 0.0, v
    end

    local mode_seed = group.config.mode_seed_enabled and true or false
    local mode_an   = mode_seed and (group.config.mode_seed_amplitude or 0.0) or 0.0
    local mode_mn   = mode_seed and (group.config.mode_seed_number or 4) or 0
    local mode_phase = group.config.mode_seed_phase or 0.0
    if mode_seed and (mode_mn % 2) ~= 0 then
        error("group '" .. group.name .. "': mode_seed_number must be even (got " .. mode_mn ..
              "): odd mode numbers are not invariant under octant mirroring")
    end

    local function mode_weight(x, y)
        if not mode_seed then return 1.0 end
        local phi = math.atan(y, x)
        return 1.0 + mode_an * math.cos(mode_mn * phi - mode_phase)
    end

    -- The mode weight summed over the images the mirroring below makes of one
    -- base-octant point. Not the number of images times the weight at the base
    -- point: the pattern is a function of the azimuth, and every mirroring
    -- changes the azimuth. Reflecting y takes the azimuth to minus itself, which
    -- turns cos(m*phi - phase) into cos(m*phi + phase); reflecting x takes it to
    -- pi minus itself, which for an even mode number does the same. The two
    -- agree only when the phase is zero or a half turn, so a seeded pattern with
    -- any other phase used to be placed with the base octant's weight over all
    -- eight octants -- a pattern of the requested mode number, but standing at
    -- the base octant's phase everywhere and mirror-symmetric about every
    -- coordinate plane instead of rotated by the phase
    -- (docs/audits/Code_Audit_2026-09-05.md, 3). The code checks that the mode number is
    -- even, which is the other half of the same invariance; the phase went
    -- unchecked.
    --
    -- With no mode seeded every weight is one and this is the plain image count:
    -- eight for a point off every coordinate plane, four on a plane, two on an
    -- axis, one at the centre.
    local function mode_weight_sum(x, y, z)
        local s = mode_weight(x, y)
        if y ~= 0.0 then s = s + mode_weight(x, -y) end
        if x ~= 0.0 then s = s + mode_weight(-x, y) end
        if x ~= 0.0 and y ~= 0.0 then s = s + mode_weight(-x, -y) end
        -- Reflecting z leaves the azimuth alone, so it only doubles the count.
        return (z ~= 0.0) and 2.0 * s or s
    end

    local ni_norm = 1.0
    if (soft_edge or mode_seed) and not preserve_core_density then
        local weight_sum = 0.0
        for x = 0.0, to_Rx, macro_dist do
        for y = 0.0, to_Ry, macro_dist do
        for z = 0.0, to_Rz, macro_dist do
            if inside(x, y, z) then
                weight_sum = weight_sum + taper(x, y, z) * mode_weight_sum(x, y, z)
            end
        end
        end
        end
        ni_norm = macro_num / weight_sum
    end

    local group_id = create_engine_group(group)

    -- (sx,sy,sz) is the mirrored LATTICE point, which decides where the particle
    -- is aimed; (dx,dy,dz) is the same point after jitter, which is where it is
    -- put. They differ only when jitter is on, and the velocity deliberately
    -- follows the ideal lattice rather than the perturbed position.
    --
    -- The mode weight is taken here, at the mirrored point, for the reason set
    -- out at mode_weight_sum: it is a function of the azimuth, and every image
    -- stands at an azimuth of its own. `ni_base` is what the image shares with
    -- the base point -- the density and the edge taper, both of which depend on
    -- the coordinates only through their squares.
    local kick = thermal_kick(group)
    local function place_at(sx, sy, sz, dx, dy, dz, ni_base)
        local vx, vy, vz = kick(velocity_at(sx, sy, sz))
        local ni_here    = ni_base * mode_weight(sx, sy)
        pic_particles:set(pk, group_id, gx + dx, gy + dy, gz + dz, vx, vy, vz, ni_here)
        pk = pk + 1
        if pk >= next_dot then
            print_mpi.print_root(state.proc_idx, ".")
            next_dot = next_dot + DOT_STEP
        end
    end

    local marker_z0      = group.name .. "_nominal_z=0"
    local marker_z0_mrk  = group.name .. "_nominal_z=0_mrk"

    for x = 0.0, to_Rx, macro_dist do
    for y = 0.0, to_Ry, macro_dist do
    for z = 0.0, to_Rz, macro_dist do
        if inside(x, y, z) then

            if z == 0.0 then
                pic_marker_particles:add(marker_z0, pk)
                if (x == 0.0) or (y == 0.0) or (x == y) then
                    pic_marker_particles:add(marker_z0_mrk, pk)
                end
            end

            local xj, yj, zj = x, y, z
            if jitter_enabled then
                xj = (x == 0.0) and 0.0 or (x + random_offset(jitter_dist))
                yj = (y == 0.0) and 0.0 or (y + random_offset(jitter_dist))
                zj = (z == 0.0) and 0.0 or (z + random_offset(jitter_dist))
                if not inside(xj, yj, zj) then xj, yj, zj = x, y, z end
            end

            local ni_here = ni * ni_norm * taper(x, y, z)

            place_at( x,  y,  z,  xj,  yj,  zj, ni_here)
            if z ~= 0.0 then place_at( x,  y, -z,  xj,  yj, -zj, ni_here) end
            if y ~= 0.0 then
                place_at( x, -y,  z,  xj, -yj,  zj, ni_here)
                if z == 0.0 then
                    pic_marker_particles:add(marker_z0, pk-1)
                    if (x == 0.0) or (x == y) then
                        pic_marker_particles:add(marker_z0_mrk, pk-1)
                    end
                end
            end
            if y ~= 0.0 and z ~= 0.0 then place_at( x, -y, -z,  xj, -yj, -zj, ni_here) end
            if x ~= 0.0 then
                place_at(-x,  y,  z, -xj,  yj,  zj, ni_here)
                if z == 0.0 then
                    pic_marker_particles:add(marker_z0, pk-1)
                    if (y == 0.0) or (x == y) then
                        pic_marker_particles:add(marker_z0_mrk, pk-1)
                    end
                end
            end
            if x ~= 0.0 and z ~= 0.0 then place_at(-x,  y, -z, -xj,  yj, -zj, ni_here) end
            if x ~= 0.0 and y ~= 0.0 then
                place_at(-x, -y,  z, -xj, -yj,  zj, ni_here)
                if z == 0.0 then
                    pic_marker_particles:add(marker_z0, pk-1)
                    if (x == y) then
                        pic_marker_particles:add(marker_z0_mrk, pk-1)
                    end
                end
            end
            if x ~= 0.0 and y ~= 0.0 and z ~= 0.0 then
                place_at(-x, -y, -z, -xj, -yj, -zj, ni_here)
            end

            -- Every image of this base point carries the same speed -- a radial
            -- velocity only changes sign with the coordinate, a directed one
            -- does not change at all -- so the images differ in the energy sum
            -- only through their mode weights, which is what mode_weight_sum
            -- adds up. The factor used to be a flat eight images per base point,
            -- which counts the points on the coordinate planes two, four or eight
            -- times over: they have four images, or two, or one. The
            -- normalization a few lines above had the multiplicity right all
            -- along; only this sum did not
            -- (docs/audits/Code_Audit_2026-09-05.md, 3).
            local vx, vy, vz = velocity_at(x, y, z)
            W0_num = W0_num + mode_weight_sum(x, y, z) * (vx*vx + vy*vy + vz*vz) * ni_here
        end
    end
    end
    end

    W0_num = 0.5 * W0_num * mi
    print_mpi.print_root(state.proc_idx, "\n")
    row(state.proc_idx, group.name .. " particles", pk - pk_start)
    row(state.proc_idx, group.name .. " W0_num", W0_num)
    return pk, W0_num
end

-- ============================================================================
-- BEAM PLACEMENT -- "ellipsoid", macro_packing = "shells"
--
-- The same region as above, filled with concentric shells of equal-volume
-- cells instead of a cubic lattice.
-- ============================================================================
local function place_ellipsoid_shells(state, group, pk_start)
    local mi = group.mi
    local ni = group.ni
    local gx, gy, gz = group.x, group.y, group.z

    -- A shell is a sphere of constant radius, so this packing is defined only
    -- for the isotropic ellipsoid. Refusing the anisotropic case is the point:
    -- filling a sphere of radius Rx when the case asked for three different
    -- semi-axes would be a wrong run that still finishes and still looks
    -- plausible.
    if not ((group.Rx == group.Ry) and (group.Ry == group.Rz)) then
        error("group '" .. group.name .. "': macro_packing = 'shells' fills concentric "
              .. "SPHERES and so requires Rx = Ry = Rz; got "
              .. group.Rx .. ", " .. group.Ry .. ", " .. group.Rz)
    end

    local r0  = group.Rx
    local jmc = group.macro_num
    local sv  = group.v_max / r0
    local v0  = 4.0 * math.pi * r0*r0*r0 / (3.0 * jmc)
    local s8  = (v0 / 8.0) ^ (1.0 / 3.0)

    -- Same two aimings as the lattice packing, and for the same reason: where
    -- the shells put a macroparticle is one question, where it is headed is
    -- another. The radial branch keeps the `sv * component` form the shell
    -- packing has always used -- (v_max/r0)*s and v_max*(s/r0) are the same
    -- number in exact arithmetic but not in doubles.
    local directed = group.config.motion == "directed"
    local axis, axis_sign = axis_parts(group.config.axis)
    local function velocity_at(x, y, z)
        if not directed then return sv*x, sv*y, sv*z end
        local v = axis_sign * group.v_max
        if axis == "x" then return v, 0.0, 0.0 end
        if axis == "y" then return 0.0, v, 0.0 end
        return 0.0, 0.0, v
    end

    local random_phase = group.shell_random_phase_enabled
    if random_phase == nil then random_phase = true end

    local pk        = pk_start
    local W0_num    = 0.0
    local r1        = r0
    local next_dot  = pk_start + DOT_STEP
    print_mpi.print_root(state.proc_idx, string.format("  %-22s ", group.name))

    local group_id = create_engine_group(group)
    local kick = thermal_kick(group)

    while pk - pk_start < jmc and r1 > 0.0 do
        local x = s8
        while true do
            local s  = x / r1
            local x1 = s8 * (((1.0 - s)^2) / (1.0 - 2.0*s + (4.0/3.0)*s*s)) ^ (1.0/3.0)
            local s2 = math.abs(x1 - x)
            x = x1
            if s2 <= 1.0e-6 then break end
        end

        local r2 = r1 - x
        local s0 = 4.0 * math.pi * r2 * r2
        local k1 = 2 * math.floor(0.5 + s0 / (8.0 * x * x))
        if k1 < 2 then break end

        local v1  = k1 * r0*r0*r0 / jmc
        local s89 = r1*r1*r1 - v1
        if s89 < 0.0 then s89 = 0.0 end
        x  = (r1 - s89 ^ (1.0/3.0)) / 2.0
        r2 = r1 - x

        local t0 = math.pi / 2.0
        local s9 = 4.0 * math.pi / k1
        local d  = 0.0
        while true do
            local d1 = math.sqrt(s9 + d*(d - 2.0*math.sin(d/2.0)))
            local s2 = math.abs(d1 - d)
            d = d1
            if s2 <= 1.0e-6 then break end
        end
        local d_nom = d
        local s7    = k1 / 2.0

        local i1 = 0
        while i1 < k1 and (pk - pk_start) < jmc do
            local s89b = s7 * (math.cos(t0 - d_nom) - math.cos(t0))
            if s89b < 0.6 then s89b = 0.6 end
            local k2 = math.floor(0.5 + s89b)
            if k2 < 1 then k2 = 1 end

            local s = math.cos(t0) + k2 / s7
            if s > 1.0 then s = 1.0 end
            local d_band = t0 - math.acos(s)
            local s4 = r2 * math.sin(t0 - d_band/2.0)
            local s5 = r2 * math.cos(t0 - d_band/2.0)
            s = 2.0 * math.pi / k2

            local s3 = random_phase and (-s * math.random()) or (-s / 2.0)

            for _ = 1, k2 do
                if (pk - pk_start) >= jmc then break end
                s3 = s3 + s
                local s11 = s4 * math.cos(s3)
                local s22 = s4 * math.sin(s3)

                for _ = 1, 2 do
                    if (pk - pk_start) >= jmc then break end
                    local vx, vy, vz = velocity_at(s11, s22, s5)
                    local kx, ky, kz = kick(vx, vy, vz)
                    pic_particles:set(pk, group_id, gx + s11, gy + s22, gz + s5, kx, ky, kz, ni)
                    W0_num = W0_num + 0.5 * (vx*vx + vy*vy + vz*vz) * ni
                    pk = pk + 1
                    if pk >= next_dot then
                        print_mpi.print_root(state.proc_idx, ".")
                        next_dot = next_dot + DOT_STEP
                    end
                    s11, s22, s5 = -s11, -s22, -s5
                end
            end

            i1 = i1 + 2*k2
            t0 = t0 - d_band
        end

        r1 = r2 - x
    end

    W0_num = W0_num * mi
    print_mpi.print_root(state.proc_idx, "\n")
    row(state.proc_idx, group.name .. " particles", pk - pk_start)
    row(state.proc_idx, group.name .. " W0_num", W0_num)
    return pk, W0_num
end

-- ============================================================================
-- BACKGROUND GROUP PLACEMENT -- "uniform_lattice", macro_packing = "lattice",
-- MINUS THE BEAM SPHERES
-- ============================================================================
-- A lattice at spacing `macro_dist` filling every cell a particle may live in,
-- phased on `origin` (the first beam's position -- see this module's header
-- comment for why a single reference point is used even with several beams),
-- excluding any point that falls inside one of `exclude_regions`.
--
-- P.axis_lattice states both rules; this walks the product of the three axes.
-- It used to mirror an octant about `origin` instead, which cannot fill the live
-- cells evenly: the live span is not symmetric about a node, so a symmetric
-- interval either reaches into the dead layer or stops short of it.
local function place_uniform_lattice(state, group, origin, exclude_regions, pk_start)
    local macro_dist = group.macro_dist
    local length_x, length_y, length_z = state.length_x, state.length_y, state.length_z
    local bw_x = group.particle_boundary_width_x
    local bw_y = group.particle_boundary_width_y
    local bw_z = group.particle_boundary_width_z
    local ni = group.ni
    local jitter_enabled = group.jitter_enabled

    local jitter_dist = 0.5 * macro_dist
    local pk          = pk_start
    local next_dot    = pk_start + DOT_STEP
    print_mpi.print_root(state.proc_idx, string.format("  %-22s ", group.name))

    local first_x, sites_x, jx_origin = P.axis_lattice(origin.x, length_x, bw_x, macro_dist)
    local first_y, sites_y, jy_origin = P.axis_lattice(origin.y, length_y, bw_y, macro_dist)
    local first_z, sites_z, jz_origin = P.axis_lattice(origin.z, length_z, bw_z, macro_dist)

    local group_id = create_engine_group(group)
    pic_particle_groups:set_boundary_kind(group.name, BoundaryKind.FlowBackground)
    local vx, vy, vz = group.vx, group.vy, group.vz
    local kick = thermal_kick(group)

    local marker_z0    = group.name .. "_nominal_z=0"
    local marker_z0_x0 = group.name .. "_nominal_z=0_x=0"

    -- A jittered point is taken only if it is still somewhere a particle may
    -- be. Outside the live span the engine would delete it on the first step
    -- and the run would silently start a plane short of what was counted;
    -- inside a beam it would be background plasma placed where the beam is.
    -- Either way the lattice point stands instead.
    local function jitter_ok(px, py, pz)
        return px >= bw_x and px < length_x - bw_x
           and py >= bw_y and py < length_y - bw_y
           and pz >= bw_z and pz < length_z - bw_z
           and not point_excluded(px, py, pz, exclude_regions)
    end

    for jx = 0, sites_x - 1 do
    for jy = 0, sites_y - 1 do
    for jz = 0, sites_z - 1 do
        local x = first_x + jx * macro_dist
        local y = first_y + jy * macro_dist
        local z = first_z + jz * macro_dist

        -- Whether the particle exists at all is decided on the lattice point,
        -- never on the jittered one, so that this walk and the count reserved by
        -- count_uniform_minus_regions cannot come out different.
        if not point_excluded(x, y, z, exclude_regions) then
            if jitter_enabled then
                local xj = x + random_offset(jitter_dist)
                local yj = y + random_offset(jitter_dist)
                local zj = z + random_offset(jitter_dist)
                if jitter_ok(xj, yj, zj) then x, y, z = xj, yj, zj end
            end

            -- One quadrant of the plane through the origin: the trajectory files
            -- are read as a profile outwards from it, and the other three
            -- quadrants would only repeat it.
            if jz == jz_origin and jx >= jx_origin and jy >= jy_origin then
                pic_marker_particles:add(marker_z0, pk)
                if jx == jx_origin then pic_marker_particles:add(marker_z0_x0, pk) end
            end

            local kx, ky, kz = kick(vx, vy, vz)
            pic_particles:set(pk, group_id, x, y, z, kx, ky, kz, ni)
            pk = pk + 1
            if pk >= next_dot then
                print_mpi.print_root(state.proc_idx, ".")
                next_dot = next_dot + DOT_STEP
            end
        end
    end
    end
    end

    print_mpi.print_root(state.proc_idx, "\n")
    row(state.proc_idx, group.name .. " particles", pk - pk_start)
    return pk
end

-- Fast path for jitter_enabled = false backgrounds: the loop above, ported to
-- C++ (src/particles/particle_placement.cpp) to remove both the Lua
-- interpreter cost and the per-particle Lua/C++ boundary crossing, which
-- dominate particle-init time on a large box (macro_on_step^3 lattice points
-- per cell). P.init falls back to place_uniform_lattice itself whenever
-- jitter is on: the jitter draws from Lua's generator, seeded from the case's
-- seed in sim_core.lua, and the engine's C++ generator is a different one that
-- would produce a different sequence from the same number, so porting it would
-- be a behavior change and not a neutral speedup. It also accounts for none of
-- the cost this exists to remove.
--
-- No progress dots here, unlike place_uniform_lattice above: those exist only
-- because a multi-minute Lua loop reads as a hang, and this loop no longer
-- takes minutes.
local function place_uniform_lattice_native(state, group, origin, exclude_regions, pk_start)
    local excl = ExclusionRegions.new()
    for _, s in ipairs(exclude_regions) do
        if s.geometry == "cone" then
            excl:add_cone(s.x, s.y, s.z, s.axis, s.half, s.s1, s.s2, s.tip)
        else
            excl:add_ellipsoid(s.x, s.y, s.z, s.Rx, s.Ry, s.Rz)
        end
    end

    -- Z and A travel with the call for the same reason create_engine_group
    -- carries them: the C++ port registers the group itself, and registering
    -- it as a proton would pin the pusher to a proton whatever the case asked
    -- for -- silently, since every scale in the log would still describe the
    -- requested ion.
    local mass_mp = engine_mass_mp(group)

    local pk = pic_place_background_lattice(
        group.name, group.Z, mass_mp,
        origin.x, origin.y, origin.z,
        state.length_x, state.length_y, state.length_z,
        group.particle_boundary_width_x, group.particle_boundary_width_y, group.particle_boundary_width_z,
        group.macro_dist, group.ni,
        group.vx, group.vy, group.vz,
        excl, pk_start)

    verify_engine_group(group, mass_mp)

    row(state.proc_idx, group.name .. " particles", pk - pk_start)
    return pk
end

-- ============================================================================
-- BEAM PLACEMENT -- "cone", macro_packing = "lattice"
--
-- A lattice clipped to a cone: half-length `half` along the beam's axis, an
-- elliptical cross-section (s1,s2) at the base scaling to `cone_tip_ratio`
-- times that at the tip. With the ratio at 1 the cone IS a cylinder, bit for
-- bit -- see cone_scale -- so the collimated jet needs no branch of its own.
-- ============================================================================
local function place_cone(state, group, pk_start)
    local pk        = pk_start
    local next_dot  = pk_start + DOT_STEP
    print_mpi.print_root(state.proc_idx, string.format("  %-22s ", group.name))
    local gx, gy, gz = group.x, group.y, group.z
    local config  = group.config
    local axis    = config.axis
    local letter, axis_sign = axis_parts(axis)
    local tip     = config.cone_tip_ratio
    local half, s1, s2 = axis_semi_axes(axis, group.Rx, group.Ry, group.Rz)
    local ni      = group.ni
    local v_bulk  = group.v_max

    -- Two aimings, as everywhere else in this module.
    --
    -- "directed" is a collimated source: every macroparticle carries the same
    -- bulk velocity along the axis, whatever the cross-section does on the way.
    --
    -- "radial" is a plume expanding from the cone's own virtual apex, the point
    -- behind the base where the cross-section would close: the velocity of each
    -- macroparticle points from that apex through it, so the flow is
    -- self-similar and every particle stays on its own cone. A cylinder has no
    -- apex to diverge from, which is why the degenerate ratio is refused here
    -- rather than quietly producing a purely axial flow.
    local directed = config.motion == "directed"
    local apex_len = 0.0
    if not directed then
        if tip == 1.0 then
            error("group '" .. group.name .. "': motion = 'radial' needs a cone that flares or "
                  .. "converges, but cone_tip_ratio = 1 makes a cylinder, whose apex is at "
                  .. "infinity; use motion = 'directed' for a parallel beam, or state the "
                  .. "opening angle as cone_tip_ratio above 1")
        end
        -- Distance from the apex, measured along the axis, per unit of the
        -- local cross-section scale f: L(a) = 2*half*f/(tip-1).
        apex_len = 2.0 * half / (tip - 1.0)
    end

    local group_id = create_engine_group(group)
    local kick = thermal_kick(group)

    iterate_cone(half, s1, s2, tip, group.macro_dist, axis, function(dx, dy, dz, a, t1, t2, f)
        local va, vt1, vt2
        if directed then
            va, vt1, vt2 = v_bulk, 0.0, 0.0
        else
            local L = apex_len * f
            va, vt1, vt2 = v_bulk, v_bulk * t1 / L, v_bulk * t2 / L
        end
        -- va is stated along the direction of travel, like every other axial
        -- quantity in this module; the sign turns it back into a box velocity.
        local vs = axis_sign * va
        local vx, vy, vz
        if letter == "x" then     vx, vy, vz = vs, vt1, vt2
        elseif letter == "y" then vx, vy, vz = vt1, vs, vt2
        else                      vx, vy, vz = vt1, vt2, vs end
        vx, vy, vz = kick(vx, vy, vz)
        pic_particles:set(pk, group_id, gx + dx, gy + dy, gz + dz, vx, vy, vz, ni)
        pk = pk + 1
        if pk >= next_dot then
            print_mpi.print_root(state.proc_idx, ".")
            next_dot = next_dot + DOT_STEP
        end
    end)

    print_mpi.print_root(state.proc_idx, "\n")
    row(state.proc_idx, group.name .. " particles", pk - pk_start)
    return pk
end

-- ============================================================================
-- PUBLIC ENTRY POINT
-- ============================================================================
-- Keyed by "<config.geometry>/<macro_packing>": the shape a population occupies
-- and the way macroparticles are packed into it are separate choices, so not
-- every combination has to exist -- an absent key is a case error, not a
-- silent fallback.  The background is placed by place_uniform_lattice, which
-- takes the beam regions to exclude and so cannot share this signature; its
-- one supported combination is checked explicitly in P.init.
local BEAM_PLACEMENT = {
    ["ellipsoid/lattice"] = place_ellipsoid,
    ["ellipsoid/shells"]  = place_ellipsoid_shells,
    ["cone/lattice"]      = place_cone,
}
local BACKGROUND_PLACEMENT_KEY = "uniform_lattice/lattice"

local function placement_key(group)
    return tostring(group.config.geometry) .. "/" .. tostring(group.macro_packing)
end

-- Where the background's uniform lattice starts counting from. It is
-- registered to the first beam so that the lattice is in a fixed phase relative
-- to the plasma the case is about -- refine or shift the beam and the
-- background points around it move with it, instead of the beam sliding across
-- a lattice pinned to the box. With no beam to register to there is nothing to
-- be in phase with, and the box center is as good an origin as any.
--
-- physics.build_domain() counts the lattice and this module places it, so both
-- ask here rather than each writing the rule out.
function P.lattice_origin(state, beams)
    if beams[1] ~= nil then
        return { x = beams[1].x, y = beams[1].y, z = beams[1].z }
    end
    return { x = state.center_x, y = state.center_y, z = state.center_z }
end

function P.init(state)
    local schema = require("state_schema")
    pic_particles.size = state.total_macro_num

    print_mpi.print_root(state.proc_idx, "\n  Initializing particles\n")

    local beams = schema.groups_by_role(state, "beam")
    local background   = schema.group_by_role(state, "background")

    local pk = 0
    for _, group in ipairs(beams) do
        local key = placement_key(group)
        local placement_fn = BEAM_PLACEMENT[key]
        if not placement_fn then
            error("group '" .. group.name .. "': no beam placement for geometry/macro_packing '"
                  .. key .. "'")
        end
        pk = placement_fn(state, group, pk)
    end

    local origin = P.lattice_origin(state, beams)
    local exclude_regions = P.build_exclude_regions(beams)

    if placement_key(background) ~= BACKGROUND_PLACEMENT_KEY then
        error("group '" .. background.name .. "': no background placement for geometry/macro_packing '"
              .. placement_key(background) .. "'")
    end
    pk = place_uniform_lattice(state, background, origin, exclude_regions, pk)

    if pk ~= state.total_macro_num then
        error("Particle count mismatch: placed " .. pk
              .. ", expected " .. state.total_macro_num)
    end

    row(state.proc_idx, "total particles", pk)
end

return P
