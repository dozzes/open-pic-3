-- groups/thermal.lua -- Warm ions: Maxwellian velocities and the flux of a
-- drifting Maxwellian through an open face, as in Hybrid-VPIC.
-- A cold group never calls here, so it draws no random numbers.

local P = {}

P.eV = 1.602176634e-12  -- erg

-- sqrt(kT/m), the width of each velocity component.
function P.thermal_speed(T_eV, mi)
    if T_eV == nil or T_eV <= 0.0 then return 0.0 end
    return math.sqrt(T_eV * P.eV / mi)
end

-- Standard normal deviate (Box-Muller, cosine branch).
function P.gaussian(rand)
    local u1 = rand()
    while u1 <= 0.0 do u1 = rand() end
    return math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * rand())
end

function P.maxwellian(sigma, rand, ux, uy, uz)
    return ux + sigma * P.gaussian(rand),
           uy + sigma * P.gaussian(rand),
           uz + sigma * P.gaussian(rand)
end

-- Abramowitz & Stegun 7.1.26, absolute error below 1.5e-7.
function P.erf(x)
    local sign = (x < 0.0) and -1.0 or 1.0
    x = math.abs(x)
    local t = 1.0 / (1.0 + 0.3275911 * x)
    local poly = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741
                 + t * (-1.453152027 + t * 1.061405429))))
    return sign * (1.0 - poly * math.exp(-x * x))
end

-- Particles per unit area and time entering through a face; u is the drift
-- along the inward normal. The formula of Hybrid-VPIC's injector.
function P.flux_density(n, u, sigma)
    local s = u / (math.sqrt(2.0) * sigma)
    return n * (sigma / math.sqrt(2.0 * math.pi) * math.exp(-s * s)
                + 0.5 * u * (1.0 + P.erf(s)))
end

-- Inward normal speed from v*exp(-(v-u)^2/(2 sigma^2)), v > 0: the distribution
-- Hybrid-VPIC's compute_injection inverts by Newton's method, drawn here by
-- rejection (Rayleigh proposal for u <= 0, cut normal with cap u + 8 sigma else).
function P.flux_normal_speed(u, sigma, rand)
    if u <= 0.0 then
        while true do
            local w = rand()
            if w > 0.0 then
                local v = sigma * math.sqrt(-2.0 * math.log(w))
                if rand() < math.exp((2.0 * u * v - u * u) / (2.0 * sigma * sigma)) then
                    return v
                end
            end
        end
    end
    local v_cap = u + 8.0 * sigma
    while true do
        local v = u + sigma * P.gaussian(rand)
        if v > 0.0 and rand() * v_cap < v then return v end
    end
end

return P
