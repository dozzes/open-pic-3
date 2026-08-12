-- cgs.lua -- Physical constants in CGS-Gaussian units
--
-- WHY CGS-Gaussian?
-- Plasma physics traditionally uses CGS-Gaussian units because Maxwell's
-- equations take a symmetric form and the speed of light c appears explicitly,
-- making electromagnetic scaling transparent.
-- In CGS: [E] = statV/cm, [B] = Gauss, [charge] = statcoulomb (esu).
--
-- WHY THE NUMBERS ARE NOT WRITTEN HERE
-- The engine publishes its own constants as PIC.Constants (bind_to_lua.cpp) and
-- computes with those. A second copy in Lua can only differ from them, and it
-- did: c was 2.9979e10 here against 2.99792458e10 in the engine, so a case that
-- set up an exact motional field E = (v/c)xB from these values got a field that
-- disagreed with the solver's own in the sixth digit -- uniformly, everywhere,
-- with every dissipative coefficient set to zero. The proton mass differed by
-- 1.3e-5 and the electron mass by 1.0e-3 the same way. There is one set of
-- physical constants in this code and it lives in src/config/constants.h.

local C = PIC and PIC.Constants
if C == nil then
    error("cgs.lua: PIC.Constants is missing. The engine publishes it before it "
          .. "runs the case script, so this file only works inside a run.", 2)
end

return {
    c  = C.c,    -- speed of light           [cm/s]
    e  = C.e,    -- elementary charge (esu)  [statcoulomb]
    me = C.me,   -- electron mass            [g]
    mp = C.mp,   -- proton mass              [g]
}
