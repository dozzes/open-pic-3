-- verification_diag.lua -- Per-step diagnostics for verification_common.lua-based
-- cases (sim/tasks/04_VERIFICATION, 07_ZAKHAROV_COLLIMATED_FLOWS).
--
-- WHAT WE MEASURE
-- ---------------
-- At every save step we compute integrated energies and write them to
-- energy.txt.  This lets you monitor whether the simulation is physical
-- (energy should be conserved up to numerical errors) and track how the
-- cloud slows down and transfers energy to the background field.
--
-- We also archive the raw .dat grid files into a zip so the working
-- directory stays clean between saves.
--
-- ENERGY DEFINITIONS (normalized by cloud_W0 = initial cloud kinetic energy)
--   W_mf  = integral of B^2 / (8*pi) over the box  (magnetic field energy)
--   W_e   = integral of n_e * m_e * Ue^2 / 2        (electron kinetic energy)
-- The kinetic energy of the particles is not here. It is written by the C++
-- side to energy_kin.txt, in erg and one row per save step, accumulated
-- inside the particle push loop, serial runs only. Its velocities stand at
-- step*tau, as B here does, in runs with the time-centred ion push field and
-- at (step-1/2)*tau in earlier ones (opic_config.txt names the level). The total
-- energy of a run therefore lives in two files at two different measures,
-- and joining them is the job of merged_energy_table in
-- tools/plot_energy_balance.py, which divides the kinetic part by the same
-- reference energy and joins on the normalized time the two files share.
-- Columns named after the particle groups used to stand here filled with
-- zeros; they are gone, because a column that is always zero reads as a
-- measurement of zero. This time-label join does not synchronize the field
-- and particle states; the optional native energy budget does that separately.

local P = {}
local utils = require("utils")

function P.on_step(t, st)
    -- ------------------------------------------------------------------
    -- Compute field energies by summing over all grid cells.
    -- ------------------------------------------------------------------
    local wmf = 0.0   -- magnetic field energy (unnormalized)
    local wel = 0.0   -- electron kinetic energy (unnormalized)
    local wth = 0.0   -- electron thermal energy (unnormalized)

    for kx = 0, (pic_grid:size_x() - 1) do
    for ky = 0, (pic_grid:size_y() - 1) do
    for kz = 0, (pic_grid:size_z() - 1) do
        local cell = pic_grid:at(kx, ky, kz)
        local b    = cell.B:abs()    -- |B| at this cell
        local ue   = cell.UE:abs()   -- |UE| (electron bulk speed)
        wmf = wmf + b  * b
        wel = wel + ue * ue * cell.NP   -- weight by ion density as proxy for n_e
        wth = wth + cell.Te * cell.NP   -- for (3/2) n k_B Te (quasi-neutral: n_e = NP)
    end
    end
    end

    -- Normalize: W_mf = integral B^2/(8*pi) dV, scaled by cloud_W0.
    -- The integral needs the cell volume h^3: without it the sum is not an
    -- energy. NOTE: energy.txt files written before 2026-07-04 lack this
    -- factor (all values uniformly smaller by h^3) -- ratios between runs
    -- on the same grid were unaffected.
    local cell_vol = h * h * h
    wmf = 0.125 * wmf * cell_vol / pi / cloud_W0
    -- W_e = integral (1/2)*n*me*Ue^2 dV, scaled by cloud_W0.
    wel = 0.5   * me  * wel * cell_vol / cloud_W0
    -- W_the = integral (3/2)*n*k_B*Te dV, scaled by cloud_W0. At beta_e ~ 4
    -- this reservoir is ~30x cloud_W0, and grad(Pe) exchanges energy with the
    -- ions -- the kinetic energy of the particles rises early in finite-Te
    -- runs, and the balance closes only with this reservoir counted in.
    local k_B = 1.380649e-16   -- [erg/K]; Te on the grid is in Kelvin
    wth = 1.5 * k_B * wth * cell_vol / cloud_W0

    -- No console copy of the row: it goes into energy.txt immediately below and
    -- the file is flushed on the same step, so nothing was gained by printing it
    -- once per save step for the length of the run (same reasoning, and the same
    -- change, as groups/diag.lua).

    -- Step 1 starts a fresh diagnostic; later rows belong to that run.
    local f   = io.open("energy.txt", (t == 1) and "w" or "a")
    -- The whole step, for the reason given at the same line of groups/diag.lua:
    -- this runs from on_iteration_end, past the corrector. The .dat files
    -- archived below hold (t-1/2)*tau under a name that says t.
    local tnd = t * pic_parameters.tau / pic_parameters.T_scale  -- normalized time
    if t == 1 then f:write("t\tW_mf\tW_e\tW_the\n") end
    f:write(tnd, "\t", wmf, "\t", wel, "\t", wth, "\n")
    f:flush()

    -- ------------------------------------------------------------------
    -- Archive .dat output files every save interval.
    -- ------------------------------------------------------------------
    if (t % st == 0) or (t == pic_parameters.time_steps) then
        -- utils.clear_cmd()  -- commented out: let user control terminal clearing

        -- The announcement rides on the progress bar line and comes down when
        -- the packing is done (see groups/diag.lua for the full reasoning);
        -- guarded so the deck still runs under a binary predating the binding.
        if opic_progress_note then
            opic_progress_note("step " .. t .. ": archiving diagnostic data")
        else
            io.write("  step " .. t .. ": archiving diagnostic data...\n")
        end
        -- Copy the planes through the cloud center into the diag/ folder, in
        -- one shell (see utils.move_into).
        utils.copy_into("./diag", {
            "*markers*.dat",
            "at*.dat",
            "*_x_" .. cloud_x_node .. "_grd_*.dat",
            "*_y_" .. cloud_y_node .. "_grd_*.dat",
            "*_z_" .. cloud_z_node .. "_grd_*.dat",
        })

        -- Pack all .dat files into one archive and remove the originals
        -- to avoid filling the disk with thousands of files.
        utils.pack_dat_files(string.format("%d.7z", t))
        -- The bar note goes away together with the work it announced.
        if opic_progress_note then opic_progress_note("") end
    end
end

return P
