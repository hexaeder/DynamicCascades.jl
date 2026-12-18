# Parameters and closed-form initial values of the units on a plant bus (glue between the case
# records of case.jl and the models of models.jl / units.jl). The closed-form values follow
# GridKit's initialization (sections "Initialization" of the model READMEs of GridKit commit
# 1e754cd): differential states are given as
# guesses, setpoints and latched references as fixed parameters.

pfx(prefix, d) = Dict{Symbol,Float64}(Symbol(prefix, "₊", k) => Float64(v) for (k, v) in pairs(d))

"""
    gk_genrou_init(g, vr, vi) -> NamedTuple

Machine-base steady state of a GENROU unit with system-base p0, q0 at terminal
voltage vr + j vi. Returns states, pmech0 (machine base), efd0 and SA, SB.
"""
function gk_genrou_init(g::Dict{String,Float64}, vr, vi; Sbase=GK_SBASE)
    mva = g["mva"]
    p = g["p0"] * Sbase / mva
    q = g["q0"] * Sbase / mva
    Ra = g["Ra"]; Xd = g["Xd"]; Xdp = g["Xdp"]; Xdpp = g["Xdpp"]
    Xq = g["Xq"]; Xqp = g["Xqp"]; Xqpp = g["Xqpp"]; Xl = g["Xl"]
    SA, SB = gk_saturation(g["S10"], g["S12"])
    Xd1 = Xd - Xdp; Xd2 = Xdp - Xl; Xd3 = (Xdp - Xdpp) / Xd2^2; Xd4 = (Xdp - Xdpp) / Xd2; Xd5 = (Xdpp - Xl) / Xd2
    Xq1 = Xq - Xqp; Xq2 = Xqp - Xl; Xq4 = (Xqp - Xqpp) / Xq2; Xq5 = (Xqpp - Xl) / Xq2
    Xqd = (Xq - Xl) / (Xd - Xl)

    vm2 = vr^2 + vi^2
    ir = (p * vr + q * vi) / vm2
    ii = (p * vi - q * vr) / vm2
    Vint_r = vr + Ra * ir - Xqpp * ii
    Vint_i = vi + Ra * ii + Xqpp * ir
    psipp = hypot(Vint_r, Vint_i)
    ksat = SB * gk_qramp(psipp - SA)
    ksat_p = 1 + Xqd * ksat
    xsat_delta = ksat_p * Xdpp + Xq - Xqpp
    δ = atan((vi + Ra * ii) * ksat_p + xsat_delta * ir, (vr + Ra * ir) * ksat_p - xsat_delta * ii)
    id = ir * sin(δ) - ii * cos(δ)
    iq = ir * cos(δ) + ii * sin(δ)
    vq = vr * cos(δ) + vi * sin(δ) + id * Xqpp + iq * Ra
    Edp = (Xq1 - Xqd * (Xqp - Xqpp) * ksat) * iq / ksat_p
    psiqp = Edp + Xq2 * iq
    psidp = vq - (Xdpp - Xl) * id
    Eqp = psidp + (Xdp - Xl) * id
    psiqpp = -psiqp * Xq4 - Edp * Xq5
    psidpp = psidp * Xd4 + Eqp * Xd5
    psipp = hypot(psiqpp, psidpp)
    ksat = SB * gk_qramp(psipp - SA)
    telec = (psidpp - id * Xdpp) * iq - (psiqpp - iq * Xdpp) * id
    efd0 = Eqp + Xd1 * (id + Xd3 * (Eqp - psidp - Xd2 * id)) + psidpp * ksat
    (; δ, ω=0.0, Eqp, psidp, psiqp, Edp, pmech0=telec, efd0, SA, SB, id, iq, ir, ii, ksat, psipp)
end


"""
    machine_defaults(m, a, vr, vi; H_scale=1.0) -> (params::Dict, guesses::Dict)

Machine `m` in slot `a` of a plant bus at terminal voltage vr + j vi: GENROU, SEXS-PTI (with
the stabilizer input), governor and IEEEST parameters, setpoints (exc vref, gov pref and the
values GridKit's governor initialization resolves) as `params`, states as `guesses`.
"""
function machine_defaults(m::Machine, a, vr, vi; H_scale=1.0)
    gp = m.gen
    P = Dict{Symbol,Float64}(); G = Dict{Symbol,Float64}()
    gr = "genrou$a"; ex = "exc$a"; gv = "gov$a"; ps = "pss$a"
    for pn in GENROU_PARAMS
        P[Symbol(gr, "₊", pn)] = pn == "H" ? H_scale * gp[pn] : gp[pn]
    end
    mi = gk_genrou_init(gp, vr, vi)
    P[Symbol(gr, "₊SA")] = mi.SA; P[Symbol(gr, "₊SB")] = mi.SB; P[Symbol(gr, "₊M_b")] = gp["mva"]
    P[Symbol(gr, "₊active")] = 1.0
    merge!(G, pfx(gr, (; mi.δ, ω=0.0, mi.Eqp, mi.psidp, mi.psiqp, mi.Edp)))
    pmech0_sys = mi.pmech0 * gp["mva"] / GK_SBASE        # GridKit publishes pmech on the system base
    vs0 = 0.0
    if !isnothing(m.pss)
        merge!(P, pfx(ps, ieeest_params(m.pss)))
        psi = ieeest_init(m.pss, 0.0)
        merge!(G, pfx(ps, psi.states)); vs0 = psi.algebraic.vss
    end
    merge!(P, pfx(ex, sexs_pti_vs_params(m.exc)))
    ei = sexs_pti_vs_init(m.exc, mi.efd0, hypot(vr, vi); vs0)
    merge!(G, pfx(ex, ei.states)); merge!(P, pfx(ex, ei.setpoints))
    if m.govclass == "GastPti"
        merge!(P, pfx(gv, gastpti_params(m.gov, gp["mva"])))
        gi = gastpti_init(m.gov, pmech0_sys)
    elseif m.govclass == "Hygov"
        merge!(P, pfx(gv, hygov_params(m.gov, gp["mva"])))
        gi = hygov_init(m.gov, pmech0_sys)
    else                                                  # TGOV1_GK (models.jl), machine base, Trate == mva
        @assert m.gov["Trate"] == gp["mva"] "TGOV1 of $(m.id): Trate != mva"
        for pn in ("R", "T1", "T2", "T3", "Pvmax", "Pvmin"); P[Symbol(gv, "₊", pn)] = m.gov[pn]; end
        P[Symbol(gv, "₊Dturb")] = m.gov["Dt"]
        gi = (; states=(; pv=mi.pmech0, pturb=mi.pmech0), setpoints=(; pref=m.gov["R"] * mi.pmech0), fixed=(;))
    end
    merge!(G, pfx(gv, gi.states)); merge!(P, pfx(gv, gi.setpoints)); merge!(P, pfx(gv, gi.fixed))
    P, G
end

"""
    renewable_defaults(r, a, vr, vi) -> (params::Dict, guesses::Dict)

Renewable unit `r` (REGC_A + REEC_B + REPC_A) in slot `a` at terminal voltage vr + j vi,
delivering its p0, q0: parameters and the values GridKit's initialization resolves as
`params`, states and algebraic variables as `guesses`. `active` = 1.
"""
function renewable_defaults(r::Renewable, a, vr, vi)
    pg = r.regc["params"]; pe = r.reec["params"]; pp = r.repc["params"]
    ri = renewable_init(pg, pe, pp, vr, vi, renewable_p0(r), renewable_q0(r))
    pre = "ibr$a"
    P = Dict{Symbol,Float64}(); G = Dict{Symbol,Float64}()
    for (k, v) in renewable_params(pg, pe, pp); P[Symbol(pre, "₊", k)] = v; end
    for (k, v) in ri.fixed; P[Symbol(pre, "₊", k)] = v; end
    for (k, v) in ri.states; G[Symbol(pre, "₊", k)] = v; end
    for (k, v) in ri.algebraic; G[Symbol(pre, "₊", k)] = v; end
    P[Symbol(pre, "₊active")] = 1.0
    P, G
end

"""Parameter name of renewable slot `a` (trip flag: `ibr<a>₊active`)."""
renewable_param_sym(a, s) = Symbol("ibr$(a)₊$(s)")

"""
Wind or not, for NERC PRC-029-1 Table 1 (wind) versus Table 2: the case does not say; the
unit id suffix does (`_W`, `_NW`, `_SW` read as wind, `_S` as solar): an inference from the
naming of the case, not a datum.
"""
renewable_is_wind(r::Renewable) = any(sfx -> occursin(sfx, r.id), ("_W_", "_NW_", "_SW_")) ||
                                  any(sfx -> endswith(replace(r.id, "_regca" => ""), sfx), ("_W", "_NW", "_SW"))
