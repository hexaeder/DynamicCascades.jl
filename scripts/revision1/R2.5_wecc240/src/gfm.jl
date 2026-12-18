# Grid-forming (GFM) inverter units: the smallest grid-following renewable units (REGC_A + REEC_B +
# REPC_A), whole units up to 20 % of the renewable generation at the summer peak, are replaced by
# grid-forming units (18 units, 19.7 % of the renewable output).
#
# Model: WECC REGFM_A1, droop-controlled grid-forming inverter, exactly as specified in
#   W. Du et al., "Model Specification of Droop-Controlled, Grid-Forming Inverters (REGFM_A1)",
#   PNNL-35110, Pacific Northwest National Laboratory, September 2023,
#   https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-35110.pdf
#   (approved by WECC on 2023-09-27).
#   Used: Sec. 3.1 + Fig. 2 (voltage source E∠δ_E behind the coupling reactance X_L), Table 1
#   (parameters, example values), Fig. 3a (P–f droop and overload mitigation), Fig. 3b (Q–V droop,
#   VFlag = 1: PI control of the terminal voltage, QVFlag = 1: Q_ref = 0 at initialization),
#   Eqs. (4)–(6) (measurement filters on the inverter base), Sec. 3.3 + Eq. (7) + Fig. 4 (fault
#   current limit: |I| capped at I_maxF with the phase of the unlimited current), pp. 1–5.
#
# Equations (inverter base, pu; ω0 = 2π·60 rad/s; δ in the system frame rotating at ω0):
#   P_inv' = (P S_base/M_base − P_inv)/T_Pf, Q_inv' likewise with T_Qf, V_inv' = (|V| − V_inv)/T_Vf
#   Δω = m_p (P_ref − P_inv) + min(0, k_ppmax (P_max − P_inv) + x_pmax) + max(0, k_ppmax (P_min − P_inv) + x_pmin)
#   x_pmax' = k_ipmax (P_max − P_inv), x_pmax ≤ 0;  x_pmin' = k_ipmax (P_min − P_inv), x_pmin ≥ 0
#   δ' = ω0 Δω
#   V_cmd = V_ref + m_q (Q_ref − Q_inv) + min(0, k_pqmax (Q_max − Q_inv) + x_qmax) + max(0, k_pqmax (Q_min − Q_inv) + x_qmin)
#   x_qmax' = k_iqmax (Q_max − Q_inv), x_qmax ≤ 0;  x_qmin' = k_iqmax (Q_min − Q_inv), x_qmin ≥ 0
#   E_droop = clamp(k_pv (V_cmd − V_inv) + x_v, E_min, E_max),  x_v' = k_iv (V_cmd − V_inv), x_v in [E_min, E_max]
#   I = (E_droop∠δ − V)/(j X_L) · min(1, I_maxF/|I|)     (Fig. 4: magnitude capped, phase kept)
# The integrator limits are non-windup limits. Limits, min and max are smoothed with a corner of
# width GFM_EPS = 1e-4 pu (numerical; the spec's block diagram is piecewise linear); the
# initialization compensates the resulting offsets exactly (`regfm_init`).
#
# Not part of REGFM_A1:
#   * `active` (cascade trip): 0 gives zero current and freezes the states;
#   * the parameter rules of `gfm_params` where the case's operating point lies outside an
#     example limit of Table 1 (that limit is moved to the end of Table 1's normal range);
#   * T_Pf × the inertia scaling of the run: a droop with power filter equals a virtual synchronous
#     machine, T_a = T_f/m_p, k_d = 1/m_p, so H = T_a/2 = T_Pf/(2 m_p) (D'Arco & Suul, IEEE Trans.
#     Smart Grid 5(1), 394–395, 2014, Eq. (6), p. 395, https://doi.org/10.1109/TSG.2013.2288000).

const GFM_EPS = 1e-4
const GFM_TPF = 0.01           # T_Pf, Table 1 example value [s]; scaled by H_scale in CascadeSim
_rp(x) = (x + sqrt(x^2 + GFM_EPS^2)) / 2                  # smooth max(x, 0)
_smin0(x) = x - _rp(x)                                    # smooth min(x, 0)
_smax0(x) = _rp(x)                                        # smooth max(x, 0)
_sclamp(x, lo, hi) = lo + _rp(x - lo) - _rp(x - hi)
_sg(z) = (1 + tanh(z / GFM_EPS)) / 2
# non-windup integrators: derivative f of a state x limited above by hi / below by lo / both
_aw_hi(x, f, hi) = f * (_sg(hi - x) + (1 - _sg(hi - x)) * _sg(-f))
_aw_lo(x, f, lo) = f * (_sg(x - lo) + (1 - _sg(x - lo)) * _sg(f))
_aw(x, f, lo, hi) = f * (_sg(x - lo) * _sg(hi - x) + (1 - _sg(hi - x)) * _sg(-f) + (1 - _sg(x - lo)) * _sg(f))
_kI(Iinv, ImaxF) = ImaxF / (ImaxF + _rp(Iinv - ImaxF))   # min(1, I_maxF/|I|), smooth

"""Frequency deviation Δω [pu] of a REGFM_A1 unit from its states (also used by the protection)."""
regfm_dω(Pf, xpmax, xpmin, Pref, Pmax, Pmin, mp, kppmax) =
    mp * (Pref - Pf) + _smin0(kppmax * (Pmax - Pf) + xpmax) + _smax0(kppmax * (Pmin - Pf) + xpmin)

@mtkmodel REGFM_A1 begin
    @components begin
        terminal = Terminal()
    end
    @parameters begin
        Sbase, [bound_to = :systembase₊Sbase, description="System power base [MVA]"]
        ωbase, [bound_to = :systembase₊ωbase, description="System frequency base [rad/s]"]
        ωframe, [bound_to = :systembase₊ωframe, description="Global dq frame speed [pu]"]
        Mbase, [description="inverter rating [MVA]"]
        XL=0.15, [description="coupling reactance [pu, inverter base]"]
        mq=0.05, [description="Q-V droop gain [pu]"]
        kpv=0.0, [description="proportional gain of the voltage controller [pu]"]
        kiv=5.86, [description="integral gain of the voltage controller [pu/s]"]
        Emax=1.15, [description="upper limit of the voltage loop output [pu]"]
        Emin=0.0, [description="lower limit of the voltage loop output [pu]"]
        mp=0.01, [description="P-f droop gain [pu]"]
        Pmax=0.9, [description="upper limit of the active power output [pu]"]
        Pmin=0.0, [description="lower limit of the active power output [pu]"]
        kppmax=0.01, [description="proportional gain of the overload mitigation controller [pu]"]
        kipmax=0.1, [description="integral gain of the overload mitigation controller [pu/s]"]
        TPf=0.01, [description="time constant of the P measurement filter [s]"]
        TQf=0.01, [description="time constant of the Q measurement filter [s]"]
        TVf=0.01, [description="time constant of the V measurement filter [s]"]
        Qmax=0.44, [description="upper limit of the reactive power output [pu]"]
        Qmin=-0.44, [description="lower limit of the reactive power output [pu]"]
        kpqmax=3.0, [description="proportional gain of the Qmax/Qmin controller [pu] (VFlag = 1)"]
        kiqmax=20.0, [description="integral gain of the Qmax/Qmin controller [pu/s] (VFlag = 1)"]
        ImaxF=2.0, [description="maximum transient output current [pu]"]
        Pref, [description="power set point [pu] (initialization)"]
        Qref=0.0, [description="reactive power set point [pu] (QVFlag = 1: 0)"]
        Vref, [description="voltage set point [pu] (initialization)"]
        active=1.0, [description="1 = connected, 0 = tripped (cascade trip, not part of REGFM_A1)"]
    end
    @variables begin
        δ(t), [guess=0, description="droop angle δ_droop [rad], system frame"]
        Pf(t), [guess=0, description="filtered active power P_inv [pu, inverter base]"]
        Qf(t), [guess=0, description="filtered reactive power Q_inv [pu, inverter base]"]
        Vf(t), [guess=1, description="filtered terminal voltage V_inv [pu]"]
        xpmax(t), [guess=0, description="integrator of the P_max controller"]
        xpmin(t), [guess=0, description="integrator of the P_min controller"]
        xqmax(t), [guess=0, description="integrator of the Q_max controller"]
        xqmin(t), [guess=0, description="integrator of the Q_min controller"]
        xv(t), [guess=1, description="integrator of the voltage controller"]
        dω(t), [description="frequency deviation Δω [pu]"]
        Edroop(t), [description="internal voltage magnitude from the droop control [pu]"]
        P(t), [description="active power injection [pu, system base]"]
        Q(t), [description="reactive power injection [pu, system base]"]
    end
    begin
        CoB = Mbase / Sbase
        Xs = XL / CoB
        vr = terminal.u_r
        vi = terminal.u_i
        Vm = sqrt(vr^2 + vi^2 + EPS_MAG^2)
        er = Edroop * cos(δ) - vr
        ei = Edroop * sin(δ) - vi
        iur = ei / Xs                       # (E - V)/(j Xs), system base
        iui = -er / Xs
        kI = _kI(sqrt(iur^2 + iui^2 + EPS_MAG^2) / CoB, ImaxF)
        Vcmd = Vref + mq * (Qref - Qf) + _smin0(kpqmax * (Qmax - Qf) + xqmax) + _smax0(kpqmax * (Qmin - Qf) + xqmin)
    end
    @equations begin
        terminal.i_r ~ active * kI * iur
        terminal.i_i ~ active * kI * iui
        P ~ vr * terminal.i_r + vi * terminal.i_i
        Q ~ vi * terminal.i_r - vr * terminal.i_i
        Dt(Pf) ~ active * (P / CoB - Pf) / TPf
        Dt(Qf) ~ active * (Q / CoB - Qf) / TQf
        Dt(Vf) ~ active * (Vm - Vf) / TVf
        Dt(xpmax) ~ active * _aw_hi(xpmax, kipmax * (Pmax - Pf), 0.0)
        Dt(xpmin) ~ active * _aw_lo(xpmin, kipmax * (Pmin - Pf), 0.0)
        dω ~ regfm_dω(Pf, xpmax, xpmin, Pref, Pmax, Pmin, mp, kppmax)
        Dt(δ) ~ active * ωbase * (dω - (ωframe - 1))
        Dt(xqmax) ~ active * _aw_hi(xqmax, kiqmax * (Qmax - Qf), 0.0)
        Dt(xqmin) ~ active * _aw_lo(xqmin, kiqmax * (Qmin - Qf), 0.0)
        Dt(xv) ~ active * _aw(xv, kiv * (Vcmd - Vf), Emin, Emax)
        Edroop ~ _sclamp(kpv * (Vcmd - Vf) + xv, Emin, Emax)
    end
end

# GFMUnit (case.jl): id, bus, P0, Q0, Mbase, Pmax, Qmax (Qmin = −Qmax), Emax, wind, origin.

# Table 1 of PNNL-35110: example values and the upper ends of the normal ranges used by `gfm_params`
const REGFM_EX = (; Pmax=0.9, Qmax=0.44, Emax=1.15)
const REGFM_RANGE_END = (; Pmax=1.0, Qmax=1.0, Emax=1.25)

"""
Internal voltage and current of a unit delivering S0 = P0 + jQ0 (system base) at terminal voltage V
(fixed point of the smooth current cap; I_unl = unlimited current).
"""
function _regfm_EI(V, S0, Mbase; XL=0.15, ImaxF=2.0)
    CoB = Mbase / GK_SBASE; Xs = XL / CoB
    I = conj(S0 / V)
    Iu = I
    for _ in 1:50
        k = _kI(sqrt(abs2(Iu) + EPS_MAG^2) / CoB, ImaxF)
        Iu = I / k
    end
    V + im * Xs * Iu, Iu
end

"""
    gfm_params(id, bus, P0, Q0, mva, V; wind, origin) -> GFMUnit

Rating M_base = the replaced unit's MVA, raised to |S0| where the unit runs above its rating.
Limits: Table 1 example values, except where the operating point lies outside one; that limit is
moved to the end of Table 1's normal range. P_max = P0/M_base: renewables run at their available
power, without headroom (UNIFI Consortium, Specifications for Grid-forming Inverter-based
Resources, Version 1, 2023, Sec. 2.1.2, p. 9,
https://www.energy.gov/sites/default/files/2023-09/Specs%20for%20GFM%20IBRs%20Version%201.pdf).
"""
function gfm_params(id, bus, P0, Q0, mva, V; wind::Bool, origin::Symbol)
    S0 = complex(P0, Q0)
    Mbase = max(mva, abs(S0) * GK_SBASE)
    p = P0 * GK_SBASE / Mbase; q = Q0 * GK_SBASE / Mbase
    E, _ = _regfm_EI(V, S0, Mbase)
    Pmax = p
    Qmax = abs(q) <= REGFM_EX.Qmax ? REGFM_EX.Qmax : REGFM_RANGE_END.Qmax
    Emax = abs(E) <= REGFM_EX.Emax ? REGFM_EX.Emax : REGFM_RANGE_END.Emax
    @assert p <= Pmax + 1e-12 && abs(q) <= Qmax && abs(E) <= Emax "GFM $id: operating point outside the normal ranges of Table 1"
    GFMUnit(id, bus, P0, Q0, Mbase, Pmax, Qmax, Emax, wind, origin)
end

"""Non-windup integrator state at its upper limit 0 with input f: the value where the smoothed
derivative has decayed to below 1e-12 (exactly 0 for f ≤ 0)."""
function _aw_rest(f)
    f <= 0 && return 0.0
    lo, hi = 0.0, 50 * GFM_EPS
    for _ in 1:200
        m = (lo + hi) / 2
        _aw_hi(m, f, 0.0) > 1e-12 ? (lo = m) : (hi = m)
    end
    hi
end

"""
    regfm_init(g::GFMUnit, vr, vi) -> (params::Dict, states::Dict)

Closed-form steady state of REGFM_A1 for unit `g` at terminal voltage vr + j vi (keys relative to
the unit, e.g. `:Pref`). Q_ref = 0 (QVFlag = 1); V_ref, P_ref and x_v make every derivative zero
with the smoothed limits.
"""
function regfm_init(g::GFMUnit; vr, vi, mp=0.01, mq=0.05, kppmax=0.01, kipmax=0.1, kpqmax=3.0, kiqmax=20.0, kiv=5.86, Pmin=0.0)
    V = complex(vr, vi); CoB = g.Mbase / GK_SBASE
    E, Iu = _regfm_EI(V, complex(g.P0, g.Q0), g.Mbase)
    Pf = g.P0 / CoB; Qf = g.Q0 / CoB; Vf = sqrt(vr^2 + vi^2 + EPS_MAG^2)
    # x_pmax ≤ 0 (upper limit 0): an input kipmax (Pmax − Pf) > 0 pushes against the limit; the
    # smoothed state rests a few GFM_EPS above 0 (`_aw_rest`). Likewise for the other three.
    xpmax = _aw_rest(kipmax * (g.Pmax - Pf))
    xpmin = -_aw_rest(-kipmax * (Pmin - Pf))           # x_pmin ≥ 0: input ≤ 0 pushes against 0
    xqmax = _aw_rest(kiqmax * (g.Qmax - Qf))
    xqmin = -_aw_rest(-kiqmax * (-g.Qmax - Qf))
    u = _smin0(kppmax * (g.Pmax - Pf) + xpmax) + _smax0(kppmax * (Pmin - Pf) + xpmin)
    Pref = Pf - u / mp                                  # Δω = 0
    uq = _smin0(kpqmax * (g.Qmax - Qf) + xqmax) + _smax0(kpqmax * (-g.Qmax - Qf) + xqmin)
    Vref = Vf - mq * (0.0 - Qf) - uq                    # V_cmd = V_inv
    # x_v such that E_droop = clamp(x_v) = |E| (Newton on the smooth clamp)
    Et = abs(E); xv = Et
    for _ in 1:50
        h = 1e-7
        r = _sclamp(xv, 0.0, g.Emax) - Et
        abs(r) < 1e-15 && break
        xv -= r / ((_sclamp(xv + h, 0.0, g.Emax) - _sclamp(xv - h, 0.0, g.Emax)) / (2h))
    end
    params = Dict(:Mbase => g.Mbase, :Pmax => g.Pmax, :Pmin => Pmin, :Qmax => g.Qmax, :Qmin => -g.Qmax,
                  :Emax => g.Emax, :Pref => Pref, :Qref => 0.0, :Vref => Vref, :active => 1.0)
    states = Dict(:δ => angle(E), :Pf => Pf, :Qf => Qf, :Vf => Vf, :xpmax => xpmax, :xpmin => xpmin,
                  :xqmax => xqmax, :xqmin => xqmin, :xv => xv)
    params, states
end

"""
    gfm_renewables(case; share=0.2, ref=case) -> Case

Renewable units replaced by REGFM_A1 units on their plant buses with their P0, Q0 and MVA rating;
P_min = 0. Whole units, smallest output at the summer peak (`ref`) first, up to `share` of the
renewable generation.
"""
function gfm_renewables(case::Case; share=0.2, ref::Case=case)
    order = sortperm([renewable_p0(r) for r in ref.renewables])
    Ptot = sum(renewable_p0(r) for r in ref.renewables)
    repl = Set{String}(); acc = 0.0
    for j in order
        p = renewable_p0(ref.renewables[j])
        acc + p > share * Ptot + 1e-9 && break
        acc += p; push!(repl, ref.renewables[j].id)
    end
    V = bus_voltage.(case.buses)
    g = [gfm_params(replace(r.id, "_regca" => "_gfm"), r.bus, renewable_p0(r), renewable_q0(r),
                    Float64(r.regc["params"]["mva"]), V[r.bus];
                    wind=renewable_is_wind(r), origin=:ibr) for r in case.renewables if r.id in repl]
    keep = [r for r in case.renewables if !(r.id in repl)]
    Case(case.name * "_gfm", case.buses, case.circuits, case.loads, case.machines, keep, g)
end

"""GFM units (indices) per bus."""
function gfms_by_bus(case::Case)
    gb = Dict{Int,Vector{Int}}()
    for (j, g) in enumerate(case.gfms); push!(get!(gb, g.bus, Int[]), j); end
    gb
end
