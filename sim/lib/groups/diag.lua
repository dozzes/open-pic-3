-- groups/diag.lua -- Per-step diagnostics, generalized over state.groups[].
--
-- The normalization energy is state.W_ref -- the SUM of W0 over all
-- role="beam" groups (single-group case: numerically identical to that one
-- group's W0), or, in a case with no beam, the kinetic energy of one box volume
-- of the streaming background (see physics.build_domain). Which planes a save
-- step produced, and at which node they were cut, is settled once in
-- groups/sim_core.lua and read back here out of `state` -- the engine writes
-- those levels and this decides what to keep, and the two must not disagree.

local P = {}
local utils = require("utils")

function P.on_step(t, st, state)
    local h  = state.h
    local pi = state.pi
    local me = state.me

    local schema = require("state_schema")
    local beams = schema.groups_by_role(state, "beam")
    local primary_beam = beams[1]

    local W0_total = state.W_ref

    -- ------------------------------------------------------------------
    -- Compute field energies by summing over the grid cells the plasma
    -- occupies. In a case with an absorptive body that is every cell outside
    -- it: the body holds no particles, and the field inside it is a
    -- construction placed there to keep the body's own magnetization current
    -- away from the plasma (see em_field.planet_dipole_imf), not a field
    -- anything is in. Summed over as well, it outweighs the whole rest of the
    -- grid by orders of magnitude and leaves W_mf meaning nothing. A case
    -- without a body sums over everything, exactly as before.
    -- ------------------------------------------------------------------
    local wmf = 0.0   -- magnetic field energy (unnormalized)
    local wel = 0.0   -- electron kinetic energy (unnormalized)
    local wth = 0.0   -- electron thermal energy (unnormalized)

    local body  = schema.field_body(state)
    local body2 = body and body.R * body.R or 0.0

    for kx = 0, (pic_grid:size_x() - 1) do
    for ky = 0, (pic_grid:size_y() - 1) do
    for kz = 0, (pic_grid:size_z() - 1) do
        local inside = false
        if body then
            local dx, dy, dz = kx*h - body.x, ky*h - body.y, kz*h - body.z
            inside = (dx*dx + dy*dy + dz*dz < body2)
        end
        if not inside then
            local cell = pic_grid:at(kx, ky, kz)
            local b    = cell.B:abs()    -- |B| at this cell
            local ue   = cell.UE:abs()   -- |UE| (electron bulk speed)
            wmf = wmf + b  * b
            wel = wel + ue * ue * cell.NP   -- weight by ion density as proxy for n_e
            wth = wth + cell.Te * cell.NP   -- for (3/2) n k_B Te (quasi-neutral: n_e = NP)
        end
    end
    end
    end

    local cell_vol = h * h * h
    wmf = 0.125 * wmf * cell_vol / pi / W0_total
    wel = 0.5   * me  * wel * cell_vol / W0_total
    local k_B = 1.380649e-16   -- [erg/K]; Te on the grid is in Kelvin
    wth = 1.5 * k_B * wth * cell_vol / W0_total

    -- Energy the resistive term of Ohm's law has taken out of the magnetic
    -- field since the run began. The engine accumulates it in ergs over faces
    -- and steps; this only puts it in the same units as the columns beside it.
    -- Unlike them it is a running total rather than a state of the grid, so it
    -- never falls. With cold electrons it is the entire account of that energy:
    -- the closure has no electron temperature for it to appear in, and without
    -- this column it would leave the ledger unrecorded.
    --
    -- It is not the missing term of a conserved sum, and it is not even summed
    -- over the volume the columns beside it are. Those run over every cell
    -- outside the body; this one over the faces the engine gave a nonzero E,
    -- which leaves out every face touching a cell the floor filled. Such a face
    -- holds B fixed instead of dissipating it -- that is what keeps a body's own
    -- dipole in place -- and the filled set moves from step to step. What the
    -- column is good for is the size of the resistive sink, compared between
    -- cases at the same time on the same grid.
    local weta = pic_parameters.resistive_dissipation / W0_total

    print_mpi.print_root(proc_idx, "  W_mf = ", wmf, "  W_e = ", wel,
                         "  W_the = ", wth, "  W_eta = ", weta, "\n")

    -- Write one row to energy.txt (append mode).
    local f   = io.open("energy.txt", "a")
    local tnd = t * pic_parameters.tau / pic_parameters.T_scale  -- normalized time
    if t == 1 then f:write("t\tW_mf\tW_e\tW_the\tW_eta\n") end
    f:write(tnd, "\t", wmf, "\t", wel, "\t", wth, "\t", weta, "\n")
    f:flush()

    -- ------------------------------------------------------------------
    -- Collect this save step's .dat output into ./diag.
    --
    -- The slices go to ./diag, where every tool in tools/ looks for them. What
    -- happens to the rest depends on whether the case asked for the volume: a
    -- volume snapshot is hundreds of megabytes that only Tecplot reads, so it is
    -- packed into <step>.zip, which is the form tools/export_volume_tecplot.py
    -- reads. A case that asked for slices alone has no rest -- the engine wrote
    -- those levels and no others -- so this is a move, and no archive is made.
    -- ------------------------------------------------------------------
    -- Exactly the rule the engine wrote by -- the multiples of st, and the last
    -- step whatever it is (see groups/callbacks.lua). Step 1 gets this far for
    -- its energy row alone and stops here, unless the run is one step long.
    if (t % st == 0) or (t == pic_parameters.time_steps) then
        local written = schema.parse_grid_output(state.grid_output)
        -- Announced for the volume case only. That one runs 7z over hundreds of
        -- megabytes and is the single place in a run where the progress bar
        -- stands still long enough to want explaining. Moving a handful of
        -- slices into ./diag takes no time and needs no line of its own.
        --
        -- Indented like the engine's own in-run lines ("  particles [...]"), so
        -- that everything printed while the progress bar is up reads as one list.
        if written.volume then
            io.write("  step " .. t .. ": archiving diagnostic data...\n")
        end
        utils.ensure_dir("./diag")

        -- One pattern per direction the engine was actually told to write, at
        -- the level it was told to cut, and the leading * catches the total grid
        -- together with each group's own copy of it. A pattern for a direction
        -- that is off cannot match anything, so listing it regardless would turn
        -- a case with no slices at all into a silent no-op instead of an empty
        -- ./diag one can see.
        local kept = { "*markers*.dat", "at*.dat" }
        for _, tag in ipairs({ "x", "y", "z" }) do
            if written[tag] then
                kept[#kept + 1] = string.format("*_%s_%d_grd_*.dat", tag, written.node[tag])
            end
        end
        for _, pattern in ipairs(kept) do utils.copy_pattern(pattern, "./diag") end

        -- measure_square_mode.py measures the m=4 distortion of an expanding
        -- front against the center it expanded from. With no beam there is no
        -- expanding front and no such center, and without the z planes there
        -- is no equatorial slice to measure it on.
        local tools_dir = (primary_beam and written.z) and P.find_tools_dir() or nil
        if tools_dir then
            local width = #tostring(pic_parameters.time_steps)
            local slice = string.format("./diag/all_z_%d_grd_%0" .. width .. "d.dat",
                                        written.node.z, t)
            -- Which crossing defines the front matters once the cloud interior
            -- empties: "outermost" keeps the historical radius of every
            -- completed series, "central" is the rule the VPIC sections are
            -- measured with, and only that one makes the two codes comparable.
            local crossing = state.front_crossing or "outermost"
            -- The measurement itself goes into square_mode_live.csv; everything
            -- the tool says on the way goes into a log beside it. os.execute
            -- hands the child this run's own stdout, which console_write cannot
            -- reach around, so anything it prints lands on top of the progress
            -- bar. Truncated on the first collected step so that a log always
            -- belongs to one run, appended after it -- and the first collected
            -- step is st, except in a run shorter than st, where it is the last
            -- step and the only one.
            local log_mode = (t <= st) and ">" or ">>"
            os.execute(string.format(
                'python "%s/measure_square_mode.py" "%s" --center-x %.17g --center-y %.17g --crossing %s --append square_mode_live.csv %s square_mode_live.log 2>&1',
                tools_dir, slice, primary_beam.x / pic_parameters.L_scale,
                primary_beam.y / pic_parameters.L_scale, crossing, log_mode))
        end

        if not written.volume then
            -- A move, not a sweep: the step produced exactly the patterns above,
            -- and they are in ./diag now.
            for _, pattern in ipairs(kept) do utils.remove_pattern(pattern) end
        else
            local archive_name = string.format("%d.zip", t)
            -- -bso0 -bsp0 silence 7-Zip's banner, file list and progress meter.
            -- os.execute gives the child this run's own stdout, which is the one
            -- stream console_write owns, so without these the archiver writes
            -- over the progress bar. Its errors (-bse) are left alone: if the
            -- archive fails, the reason is worth more than a clean bar, and the
            -- WARNING below says only that it failed.
            local archive = string.format("7z a -tzip -mx1 -mmt16 -bso0 -bsp0 %s *.dat", archive_name)
            local ok, _, exit_code = os.execute(archive)
            local archive_command_succeeded =
                (ok == true and (exit_code == nil or exit_code == 0)) or ok == 0

            local probe = archive_command_succeeded and io.open(archive_name, "rb") or nil
            if probe ~= nil then
                probe:close()
                os.execute(utils.RM .. " *.dat")
            else
                print("WARNING: diagnostics archive was not created; keeping *.dat files")
            end
        end
    end
end

-- No state dependency: locates tools/ purely from package.path.
function P.find_tools_dir()
    for entry in package.path:gmatch("[^;]+") do
        local lib_dir = entry:match("^(.*lib)[/\\]%?%.lua$")
        if lib_dir then
            local candidate = lib_dir .. "/../../tools"
            local f = io.open(candidate .. "/measure_square_mode.py", "r")
            if f then
                f:close()
                return candidate
            end
        end
    end
    return nil
end

return P
