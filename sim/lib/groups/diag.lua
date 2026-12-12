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
local ef    = require("em_field")

function P.on_step(t, st, state)
    local h  = state.h
    local pi = state.pi
    local me = state.me

    local schema = require("state_schema")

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

    -- Which cells the body owns is decided by em_field.cell_is_in_body, the same
    -- function em_field.planet_dipole_imf marked them absorptive with. The two
    -- have to name the same set of cells: the sum below leaves out exactly what
    -- the field initializer put inside the body, and a shell of cells the two
    -- disagreed about would carry the strongest field in the box straight back
    -- into W_mf. This used to be a second copy of the test written out here, and
    -- it cut the sphere at the cell corner while the field cut it at the centre
    -- (docs/audits/Code_Audit_2026-09-05.md, 3).
    local body = schema.field_body(state)

    for kx = 0, (pic_grid:size_x() - 1) do
    for ky = 0, (pic_grid:size_y() - 1) do
    for kz = 0, (pic_grid:size_z() - 1) do
        local inside = body ~= nil
                       and ef.cell_is_in_body(h, kx, ky, kz, body.x, body.y, body.z, body.R)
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
    -- Actual signed B-energy change of the hyper corrector, not a heating
    -- estimate: negative is removal, positive is injection. It covers all
    -- raw grid nodes changed by that call, before any later B boundary copy;
    -- unlike wmf it does not apply the geometric body exclusion above.
    -- Do not add this signed delta as though it were a positive dissipated heat.
    local whyper = pic_parameters.hyper_magnetic_energy_change / W0_total

    -- The two energies the electron energy equation does not deliver, in the
    -- same units as the columns beside them and, like W_eta, running totals.
    --
    -- W_floor is energy the temperature floor had to invent when a transport
    -- substep landed a cell below it. It is a source out of nothing, so any
    -- value but zero is a defect report: it says the substep count did not hold
    -- the update's own factor positive, and the run above that point is not
    -- trustworthy in Te. W_drop is resistive heat the field gave up and the
    -- electrons never received, because it was owed to a cell held at the
    -- reference temperature or to the outermost layer. That one is expected to
    -- grow whenever a cavity is open -- it is the price of holding the shell --
    -- and it is written down so the gap between the field's ledger and the
    -- electrons' is a number rather than an inference.
    local wfloor = pic_parameters.electron_energy_floor_input / W0_total
    local wdrop  = pic_parameters.electron_heat_dropped / W0_total

    -- These energy columns are written to energy.txt a few lines below and the file
    -- is flushed on the same step, so a run in progress can be read from it at
    -- any moment: a console copy of the whole row said nothing the file did not,
    -- and repeated it on every save step for the length of the run.
    --
    -- One of them does have to be seen while the run is going, because it is
    -- not a measurement but a defect report: energy the temperature floor
    -- invented out of nothing. It says the substep count failed to hold the
    -- update's own factor positive, and Te from that step on is not
    -- trustworthy. Announced once, on the first step it stops being zero; its
    -- size, then and afterwards, is in the file.
    if wfloor > 0.0 and not P.floor_announced then
        P.floor_announced = true
        io.write(string.format(
            "  WARNING: step %d: the electron temperature floor supplied energy"
            .. " (W_floor = %.3g of W_ref); Te is not trustworthy from here on\n",
            t, wfloor))
    end

    -- Step 1 starts a fresh diagnostic; later rows belong to that run.  Without
    -- the truncation a rerun in the same case directory silently mixed histories
    -- (and even schemas when W_eta was introduced).
    local f   = io.open("energy.txt", (t == 1) and "w" or "a")
    -- The row's own time, and it really is the whole step: this function runs
    -- from on_iteration_end, past the corrector, so the field it just summed
    -- stands at t*tau. The .dat files collected below stand there too in runs
    -- made since the frame moved to the end of the step; older runs hold some
    -- or all of the frame at (t-1/2)*tau under a name that says t
    -- (sim/lib/README.md, Time integration). Nothing here has to correct for
    -- that; a tool that puts a frame on a time axis does, and asks
    -- dat_io.openpic_frame_time or dat_io.openpic_particle_time.
    local tnd = t * pic_parameters.tau / pic_parameters.T_scale  -- normalized time
    if t == 1 then f:write("t\tW_mf\tW_e\tW_the\tW_eta\tW_floor\tW_drop\tW_hyper_delta\n") end
    f:write(tnd, "\t", wmf, "\t", wel, "\t", wth, "\t", weta,
            "\t", wfloor, "\t", wdrop, "\t", whyper, "\n")
    f:flush()

    -- ------------------------------------------------------------------
    -- Collect this save step's .dat output into ./diag.
    --
    -- The slices go to ./diag, where every tool in tools/ looks for them. What
    -- happens to the rest depends on whether the case asked for the volume: a
    -- volume snapshot is hundreds of megabytes that only Tecplot reads, so it is
    -- packed into <step>.7z, which is the form tools/export_volume_tecplot.py
    -- reads -- that reader still opens the <step>.zip earlier runs left behind.
    -- A case that asked for slices alone has no rest -- the engine wrote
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
        -- slices into ./diag takes no time and needs no note of its own.
        --
        -- The announcement rides on the progress bar line itself and comes down
        -- when the packing is done, so the scrollback never keeps a dangling
        -- "archiving..." that reads as a stall; a run with no live bar gets an
        -- ordinary log line instead (opic_progress_note decides which). Guarded
        -- so the deck still runs under a binary that predates the binding.
        if written.volume then
            if opic_progress_note then
                opic_progress_note("step " .. t .. ": archiving diagnostic data")
            else
                io.write("  step " .. t .. ": archiving diagnostic data...\n")
            end
        end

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
        -- One shell for the directory and every pattern (utils.move_into says
        -- why that matters). A move, not a sweep: the step produced exactly the
        -- patterns above. The volume case copies instead, because its archive
        -- below packs the slices as well and then removes every .dat.
        if not written.volume then
            utils.move_into("./diag", kept)
        else
            utils.copy_into("./diag", kept)
            local archive_name = string.format("%d.7z", t)
            -- LZMA2 at -mx3, not the deflate-fastest a zip gets. What is being
            -- packed is %e text: a few hundred bytes a line, the same exponents
            -- and the same digit shapes line after line, which LZMA2 models far
            -- better than deflate. A real 407 MB step packs to 51 MB instead of
            -- 95 (8.0x against 4.3x) for 3.1 s instead of 2.3 -- eight tenths of
            -- a second the step that just wrote those 407 MB does not feel.
            -- -mx5 buys a further 7 % for eighteen times the CPU, which it would.
            --
            -- The three volume files of a step do repeat seventeen of their
            -- twenty-four columns verbatim -- coordinates, B, E, div(E), UE, Te
            -- all come from the grid, not from the group -- but they repeat 134
            -- MB apart, and no dictionary a running simulation can afford
            -- reaches that far. Measured, packing the step solid and packing it
            -- file by file come out the same size, so that redundancy is simply
            -- paid for three times here.
            -- -bso0 -bsp0 silence 7-Zip's banner, file list and progress meter.
            -- os.execute gives the child this run's own stdout, which is the one
            -- stream console_write owns, so without these the archiver writes
            -- over the progress bar. Its errors (-bse) are left alone: if the
            -- archive fails, the reason is worth more than a clean bar, and the
            -- WARNING below says only that it failed.
            local archive = string.format(
                "7z a -t7z -mx3 -mmt16 -bso0 -bsp0 %s *.dat", archive_name)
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
            -- The bar note goes away together with the work it announced.
            if opic_progress_note then opic_progress_note("") end
        end
    end
end

return P
