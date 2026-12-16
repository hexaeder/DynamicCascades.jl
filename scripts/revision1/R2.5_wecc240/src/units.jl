# GridKit-equivalent stabilizer, governor, exciter and renewable (WECC second-generation
# generic) models for PowerDynamics.jl 5 / NetworkDynamics 1.3.
#
# Literature (specification): the model READMEs of GridKit (ORNL) commit 1e754cd,
#   https://github.com/ORNL/GridKit/tree/1e754cd33be9be00b9e742bc26fe6af72e0be57e
#     Stabilizer_IEEEST.md, Governor_GASTPTI.md, Governor_HYGOV.md, Exciter_SEXS-PTI.md,
#     Converter_REGCA.md, Controller_REECB.md, Controller_REPCA.md, CommonMath.md
# Implementation reference (where README and code differ, the code is followed and the point
# is named in the docstring): GridKit/Model/PhasorDynamics/ of the same commit,
#     Stabilizer/IEEEST/IeeestImpl.hpp, Governor/GASTPTI/GastPtiImpl.hpp,
#     Governor/HYGOV/HygovImpl.hpp, Exciter/SEXS-PTI/SexsPtiImpl.hpp,
#     Converter/REGCA/RegcaImpl.hpp (+ Regca.hpp: rrpwr, awmax),
#     Controller/REECB/ReecbImpl.hpp, Controller/REPCA/RepcaImpl.hpp, GridKit/CommonMath.hpp.
#
# Include after models.jl (uses gk_sigmoid, gk_above, gk_below, gk_antiwindup, GK_MU, EPS_MAG
# from there). The system base enters the models through `systembase₊Sbase`; the init functions
# take it as keyword `Sbase` (default 100 MVA, the WECC240 va_base).
#
# Conventions (as in models.jl): `Terminal` currents are injections into the bus on the
# system base; signal ports are RealInput/RealOutput; `ω` is the per-unit speed deviation.
# Governor outputs (`PMECH_out`) are on the *machine* base, as GENROU_GK expects: GridKit
# publishes pmech on the system base (governor: Pm_sys = (...)/k_base, k_base = Sbase/Trate)
# and GENROU converts it with its own mva (GenrouImpl.hpp: pmech = toComponentBase(ws[0])),
# so PMECH_out = Pm_sys · Sbase / M_b with M_b the machine mva.
#
# Magnitudes sqrt(vr² + vi²) are regularized with EPS_MAG (models.jl), as in GENROU_GK; this
# is a project convention for collapsed islands (V = 0), not GridKit (difference 5e-13 at V = 1).

using NetworkDynamics: NetworkDynamics

####
#### GridKit CommonMath functions not yet in models.jl (CommonMath.hpp, MU = 240).
#### Kept in a submodule so that the names cannot clash with helpers added elsewhere.
####
module GKMath
import ..gk_sigmoid, ..gk_above, ..gk_below, ..GK_MU
const MU = GK_MU
"""Smooth ramp (softplus), overflow-safe form of CommonMath.hpp `ramp`."""
ramp(x) = (x + abs(x)) / 2 + log1p(exp(-MU * abs(x))) / MU
"""CommonMath `max(x, y) = y + ramp(x - y)`."""
smax(x, y) = y + ramp(x - y)
"""CommonMath `min(x, y) = x - ramp(x - y)`."""
smin(x, y) = x - ramp(x - y)
"""CommonMath `clamp(x; lo, hi) = lo + ramp(x - lo) - ramp(x - hi)`."""
sclamp(x, lo, hi) = lo + ramp(x - lo) - ramp(x - hi)
"""CommonMath type I deadband `x·[σ(lo - x) + σ(x - hi)]`."""
deadband1(x, lo, hi) = x * (gk_sigmoid(lo - x) + gk_sigmoid(x - hi))
"""CommonMath type II deadband `ramp(x - hi) - ramp(-(x - lo))`."""
deadband2(x, lo, hi) = ramp(x - hi) - ramp(-(x - lo))
"""CommonMath linear segment `h/(b-a)·[ramp(x - a) - ramp(x - b)]`."""
linseg(x, a, b, h) = h / (b - a) * (ramp(x - a) - ramp(x - b))
"""CommonMath `inside(x; lo, hi) = above(x; lo) + below(x; hi) - 1`."""
inside(x, lo, hi) = gk_above(x, lo) + gk_below(x, hi) - 1
"""Positive-range inverse of `ramp` (initialization only; GastPti/Regca `iramp`)."""
function iramp(v)
    @assert isfinite(v) && v > 0 "iramp needs a positive argument (got $v)"
    v + log(-expm1(-MU * v)) / MU
end
"""log(1 - exp(-x)) for x > 0 (Reecb/Repca `logOneMinusExp`, initialization only)."""
log1mexp(x) = x < log(2.0) ? log(2.0) - x / 2 + log(sinh(x / 2)) : log1p(-exp(-x))
end # module GKMath

const GK_EPS_INIT = 100 * eps(Float64)   # REECB/HYGOV INITIALIZATION_TOLERANCE
const GK_TMIN = 1e-3                     # TIME_CONSTANT_MINIMUM of GASTPTI, HYGOV, REGCA, REECB, REPCA

_gkget(p, k, default) = Float64(get(p, k, default))
_floorT(T) = max(Float64(T), GK_TMIN)

####
#### SEXS-PTI with the stabilizer input (SexsPtiImpl.hpp)
####
"""
    SEXS_PTI_VS

SEXS-PTI exciter with the stabilizer input `VS_in` added to the voltage-error summing junction.

Source: `Exciter_SEXS-PTI.md` (Model Equations, algebraic equation
0 = -V_tr - E_C + V_ref + V_S + V_oel + V_uel; Initialization), C++
`Exciter/SEXS-PTI/SexsPtiImpl.hpp` (`evaluateInternalResidual`: f[2] = -vtr - Ec + vref + vs + ...).
Identical to `SEXS_PTI` (models.jl) except for `VS_in`. The UEL/OEL inputs are not attached in
the WECC240 case (GridKit then sets uel_on = oel_on = 0) and are not modelled. `ECOMP_in` is the
terminal voltage magnitude (GENROU_GK `ETERM_out`); GridKit reads |V| of the bus directly.
Initialization: `sexs_pti_vs_init`.
"""
@mtkmodel SEXS_PTI_VS begin
    @components begin
        ECOMP_in = RealInput()   # terminal voltage magnitude
        VS_in = RealInput()      # stabilizer output V_S (IEEEST_GK VSS_out)
        EFD_out = RealOutput()   # field voltage
    end
    @parameters begin
        Ta, [description="lead time constant [s]"]
        Tb, [description="lag time constant [s]"]
        Te, [description="exciter time constant [s]"]
        K, [description="gain"]
        Efdmax, [description="upper field voltage limit"]
        Efdmin, [description="lower field voltage limit"]
        vref, [guess=1, description="voltage reference [pu] (fixed by initialization)"]
    end
    @variables begin
        vr(t), [guess=0, description="lead-lag state"]
        efd(t), [guess=1, description="field voltage [pu]"]
        vtr(t), [guess=0, description="voltage error"]
    end
    @equations begin
        vtr ~ vref - ECOMP_in.u + VS_in.u
        Dt(vr) ~ (-vr + Ta * vtr) / Tb - vtr
        Dt(efd) ~ gk_antiwindup(efd, (-efd + (K / Tb) * (-vr + Ta * vtr)) / Te, Efdmin, Efdmax)
        EFD_out.u ~ efd
    end
end

"""
    sexs_pti_vs_init(p, efd0, Ec; vs0=0.0) -> (; states, setpoints)

Closed-form steady state of `SEXS_PTI_VS` (`Exciter_SEXS-PTI.md`, Initialization; C++
`SexsPti::initialize`): V_tr = E_fd/K, V_R = (T_A - T_B)V_tr, V_ref = E_C + V_tr - V_S.
`p` is the JSON `params` dict, `efd0` the machine field voltage, `Ec` the terminal voltage
magnitude, `vs0` the stabilizer output at the operating point (0 for IEEEST at rest).
"""
function sexs_pti_vs_init(p, efd0, Ec; vs0=0.0)
    vtr = efd0 / _gkget(p, "K", 0.0)
    vr = (_gkget(p, "Ta", 0.0) - _gkget(p, "Tb", 0.0)) * vtr
    (; states=(; vr, efd=efd0), setpoints=(; vref=Ec + vtr - vs0), algebraic=(; vtr))
end

"""MTK parameters of `SEXS_PTI_VS` from the JSON `params` dict (vref comes from the init)."""
sexs_pti_vs_params(p) = Dict(Symbol(k) => _gkget(p, k, 0.0) for k in ("Ta", "Tb", "Te", "K", "Efdmax", "Efdmin"))

####
#### IEEEST stabilizer (IeeestImpl.hpp), structure of the WECC240 data
####
"""
    IEEEST_GK

IEEE power system stabilizer IEEEST, input `SPEED_in` (the machine speed deviation ω, as in
the WECC240 case: input signal = the GENROU `speed` signal), output `VSS_out` (the SEXS-PTI
`vs` input).

Source: `Stabilizer_IEEEST.md` (Model Derived Parameters, Model Equations, Initialization),
C++ `Stabilizer/IEEEST/IeeestImpl.hpp` (`initializeParameters`, `evaluateInternalResidual`).

Only the structure the WECC240 data need is implemented (checked by `ieeest_check`):
A3 = A4 = 0 with A2 ≠ 0 (second-order notch: a1 = A1, a2 = A2, n = 2), T2 ≠ 0 (lead-lag 1
dynamic), T4 = 0 (lead-lag 2 bypassed: v6 = v5; GridKit then makes x6 algebraic, x6 = v5,
an unused variable that is dropped here), T6 ≠ 0 (washout dynamic), Vcl = Vcu = 0 and
Tdelay = 0 (GridKit accepts but ignores the cutout and the delay in any case). The notch
states x3, x4 are held at zero by GridKit for n = 2 and are dropped. With these data the
equations are those of `evaluateInternalResidual` with use_2nd_order = 1:
    a2·ẋ2 = -x1 - a1·x2 + u,  ẋ1 = x2,  v4 = x1 + A5·x2 + A6·ẋ2,
    T2·ẋ5 = v4 - x5,  T2(v5 - x5) = T1(v4 - x5),  v6 = v5,
    T6·ẋ7 = v6 - x7,  T6·v7 = Ks·T5(v6 - x7),  Vss = clamp(v7; Lsmin, Lsmax).
Initialization: `ieeest_init`.
"""
@mtkmodel IEEEST_GK begin
    @components begin
        SPEED_in = RealInput()  # stabilizer input (speed deviation ω [pu])
        VSS_out = RealOutput()  # limited stabilizer output Vss
    end
    @parameters begin
        A1, [description="notch denominator coefficient [s] (a1 = A1 + A3, A3 = 0)"]
        A2, [description="notch denominator coefficient [s²] (a2 = A2 + A4 + A1·A3, A3 = A4 = 0)"]
        A5, [description="notch numerator coefficient [s]"]
        A6, [description="notch numerator coefficient [s²]"]
        T1, [description="lead-lag 1 numerator time constant [s]"]
        T2, [description="lead-lag 1 denominator time constant [s] (≠ 0)"]
        T5, [description="washout numerator time constant [s]"]
        T6, [description="washout denominator time constant [s] (≠ 0)"]
        Ks, [description="stabilizer gain"]
        Lsmin, [description="minimum stabilizer output"]
        Lsmax, [description="maximum stabilizer output"]
    end
    @variables begin
        x1(t), [guess=0, description="notch state x1"]
        x2(t), [guess=0, description="notch state x2 = ẋ1"]
        x5(t), [guess=0, description="lead-lag 1 state"]
        x7(t), [guess=0, description="washout state"]
        x2dot(t), [guess=0, description="ẋ2 (GridKit x2_rhs)"]
        v4(t), [guess=0, description="notch output"]
        v5(t), [guess=0, description="lead-lag 1 output"]
        v6(t), [guess=0, description="lead-lag 2 output (bypassed, = v5)"]
        v7(t), [guess=0, description="unlimited stabilizer signal"]
        vss(t), [guess=0, description="limited stabilizer signal"]
    end
    @equations begin
        x2dot ~ (-x1 - A1 * x2 + SPEED_in.u) / A2
        Dt(x1) ~ x2
        Dt(x2) ~ x2dot
        v4 ~ x1 + A5 * x2 + A6 * x2dot
        Dt(x5) ~ (v4 - x5) / T2
        v5 ~ x5 + (T1 / T2) * (v4 - x5)
        v6 ~ v5
        Dt(x7) ~ (v6 - x7) / T6
        v7 ~ Ks * T5 * (v6 - x7) / T6
        vss ~ GKMath.sclamp(v7, Lsmin, Lsmax)
        VSS_out.u ~ vss
    end
end

"""
    ieeest_check(p)

Assert that the IEEEST data have the structure `IEEEST_GK` implements (A3 = A4 = 0, A2 ≠ 0,
T2 ≠ 0, T4 = 0, T6 ≠ 0, Vcl = Vcu = Tdelay = 0) and GridKit's validity condition
(`Stabilizer_IEEEST.md`, Parameter Validation; `Ieeest::verify`). `p` is the JSON `params` dict;
missing keys take the defaults of `Ieeest.hpp` (T2 = T4 = T6 = 1, others 0).
"""
function ieeest_check(p)
    g(k, d) = _gkget(p, k, d)
    @assert g("A3", 0.0) == 0 && g("A4", 0.0) == 0 "IEEEST_GK implements A3 = A4 = 0 only"
    @assert g("A2", 0.0) != 0 "IEEEST_GK implements the second-order notch (A2 ≠ 0) only"
    @assert g("T2", 1.0) != 0 "IEEEST_GK implements T2 ≠ 0 only"
    @assert g("T4", 1.0) == 0 "IEEEST_GK implements T4 = 0 (lead-lag 2 bypassed) only"
    @assert g("T6", 1.0) != 0 "IEEEST_GK implements T6 ≠ 0 only"
    @assert g("Vcl", 0.0) == 0 && g("Vcu", 0.0) == 0 && g("Tdelay", 0.0) == 0 "cutout/delay not modelled (GridKit ignores them as well)"
    nothing
end

"""MTK parameters of `IEEEST_GK` from the JSON `params` dict (after `ieeest_check`)."""
function ieeest_params(p)
    ieeest_check(p)
    g(k, d) = _gkget(p, k, d)
    Dict(:A1 => g("A1", 0.0), :A2 => g("A2", 0.0), :A5 => g("A5", 0.0), :A6 => g("A6", 0.0),
         :T1 => g("T1", 0.0), :T2 => g("T2", 1.0), :T5 => g("T5", 0.0), :T6 => g("T6", 1.0),
         :Ks => g("Ks", 1.0), :Lsmin => g("Lsmin", -0.1), :Lsmax => g("Lsmax", 0.1))
end

"""
    ieeest_init(p, u0=0.0) -> (; states, algebraic)

Steady state of `IEEEST_GK` for input u0 (`Stabilizer_IEEEST.md`, Initialization; C++
`Ieeest::initialize`): x1 = u (n > 0), x2 = 0, x5 = x7 = v4 = v5 = v6 = u, v7 = 0 (T6 ≠ 0),
Vss = clamp(0; Lsmin, Lsmax).
"""
function ieeest_init(p, u0=0.0)
    ieeest_check(p)
    vss = GKMath.sclamp(0.0, _gkget(p, "Lsmin", -0.1), _gkget(p, "Lsmax", 0.1))
    (; states=(; x1=u0, x2=0.0, x5=u0, x7=u0),
       algebraic=(; x2dot=0.0, v4=u0, v5=u0, v6=u0, v7=0.0, vss))
end

####
#### GASTPTI gas turbine governor (GastPtiImpl.hpp)
####
"""
    GASTPTI_GK

GASTPTI gas turbine-governor: speed-droop fuel control with exhaust-temperature low-value
selector. Input `SPEED_in` (ω), output `PMECH_out` (machine base, drop-in for `TGOV1_GK`).

Source: `Governor_GASTPTI.md` (Model Derived Parameters, Model Equations, Initialization),
C++ `Governor/GASTPTI/GastPtiImpl.hpp` (`evaluateInternalResidual`, `initialize`):
    ẋ_V = s_valve/T1 · antiwindup(x_V, V - x_V; V_resp^min, V_resp^max)
    ẋ_F = (x_V - x_F)/T2,  ẋ_T = (x_F - x_T)/T3
    0 = -ω + R(k_base·P_ref - V_D),  V_T = A_T + K_T(A_T - x_T),  V = min(V_D, V_T)
    k_base·P_m = x_F - D_turb·ω,     k_base = Sbase/Trate
P_ref and P_m are on the system base (GridKit signals). `pref` is not attached in the case:
GridKit latches the initialized value (parameter `pref`). The response limits V_resp^min/max
and the valve mask s_valve are fixed by the initialization (`gastpti_init`); T1..T3 are floored
at 1 ms by `gastpti_params` (GridKit `setDerivedParameters`). `M_b` (machine mva) converts
the output to the machine base for GENROU_GK (GENROU's own conversion in GridKit).
"""
@mtkmodel GASTPTI_GK begin
    @components begin
        SPEED_in = RealInput()    # speed deviation [pu]
        PMECH_out = RealOutput()  # mechanical power [pu, machine base]
    end
    @parameters begin
        Sbase, [bound_to = :systembase₊Sbase, description="System power base [MVA]"]
        R, [description="permanent speed droop [pu]"]
        T1, [description="fuel-valve time constant [s] (floored at 1 ms)"]
        T2, [description="fuel-flow time constant [s] (floored at 1 ms)"]
        T3, [description="exhaust-temperature time constant [s] (floored at 1 ms)"]
        At, [description="ambient-temperature load limit [pu, component base]"]
        Kt, [description="exhaust-temperature feedback gain"]
        Dturb, [description="turbine damping [pu]"]
        Trate, [description="turbine rating [MW] = component base [MVA]"]
        M_b, [description="machine mva (GENROU base) for the output conversion"]
        Vmin_r, [description="lower valve response limit (initialization: min(Vmin, x_F0))"]
        Vmax_r, [description="upper valve response limit (initialization: max(Vmax, x_F0))"]
        s_valve=1, [description="valve mask (initialization: 1 if Vmin_r < Vmax_r)"]
        pref, [guess=0.5, description="load reference [pu, system base] (fixed by initialization)"]
    end
    @variables begin
        xV(t), [guess=0.5, description="fuel-valve state [pu, component base]"]
        xF(t), [guess=0.5, description="fuel-flow state [pu, component base]"]
        xT(t), [guess=0.5, description="exhaust-temperature state [pu, component base]"]
        VD(t), [guess=0.5, description="speed/load fuel demand [pu, component base]"]
        VT(t), [guess=1.0, description="temperature-limit fuel demand [pu, component base]"]
        V(t), [guess=0.5, description="low-value selector output [pu, component base]"]
        pmech(t), [guess=0.5, description="mechanical power [pu, system base]"]
    end
    begin
        kbase = Sbase / Trate
        ω = SPEED_in.u
    end
    @equations begin
        Dt(xV) ~ s_valve * gk_antiwindup(xV, V - xV, Vmin_r, Vmax_r) / T1
        Dt(xF) ~ (-xF + xV) / T2
        Dt(xT) ~ (-xT + xF) / T3
        VD ~ kbase * pref - ω / R
        VT ~ At + Kt * (At - xT)
        V ~ GKMath.smin(VD, VT)
        pmech ~ (xF - Dturb * ω) / kbase
        PMECH_out.u ~ pmech * Sbase / M_b
    end
end

"""MTK parameters of `GASTPTI_GK` from the JSON `params` dict; `M_b` = machine mva."""
function gastpti_params(p, M_b)
    @assert haskey(p, "Trate") "GASTPTI needs Trate"
    g(k, d) = _gkget(p, k, d)
    Dict(:R => g("R", 0.05), :T1 => _floorT(g("T1", 0.4)), :T2 => _floorT(g("T2", 0.1)),
         :T3 => _floorT(g("T3", 3.0)), :At => g("At", 1.0), :Kt => g("Kt", 2.0),
         :Dturb => g("Dturb", 0.0), :Trate => g("Trate", 0.0), :M_b => Float64(M_b))
end

"""
    gastpti_init(p, pmech0_sys; ω0=0.0, Sbase=100.0) -> (; states, setpoints, fixed, algebraic)

Closed-form steady state of `GASTPTI_GK` (`Governor_GASTPTI.md`, Initialization; C++
`GastPti::initialize`). `pmech0_sys` is the machine's mechanical power on the **system base**
(GridKit signal; = telec·M_b/Sbase for GENROU). Errors where GridKit rejects the operating point
(active valve with a non-positive temperature margin V_T - x_F).
"""
function gastpti_init(p, pmech0_sys; ω0=0.0, Sbase=100.0)
    g(k, d) = _gkget(p, k, d)
    kbase = Sbase / g("Trate", 0.0)
    R = g("R", 0.05); At = g("At", 1.0); Kt = g("Kt", 2.0); Dturb = g("Dturb", 0.0)
    Vmin = g("Vmin", 0.0); Vmax = g("Vmax", 1.0)
    pm0 = kbase * pmech0_sys
    xF = pm0 + Dturb * ω0
    VT = At + Kt * (At - xF)
    Vmin_r = min(Vmin, xF); Vmax_r = max(Vmax, xF)
    active = Vmin_r < Vmax_r
    if active
        margin = VT - xF
        margin > 0 || error("GASTPTI: active initial temperature-gate margin must be positive (V_T - x_F = $margin)")
        VD = xF + (margin - GKMath.iramp(margin))
        V = xF
    else
        VD = xF
        V = GKMath.smin(VD, VT)
    end
    pref = (VD + ω0 / R) / kbase
    (; states=(; xV=xF, xF, xT=xF), setpoints=(; pref),
       fixed=(; Vmin_r, Vmax_r, s_valve=active ? 1.0 : 0.0),
       algebraic=(; VD, VT, V, pmech=pmech0_sys))
end

####
#### HYGOV hydro governor (HygovImpl.hpp)
####
"""
    HYGOV_GK

HYGOV hydro turbine-governor with temporary droop, gate servo and nonlinear single-penstock
turbine. Input `SPEED_in` (ω), output `PMECH_out` (machine base, drop-in for `TGOV1_GK`).

Source: `Governor_HYGOV.md` (Model Derived Parameters, Model Equations, Initialization), C++
`Governor/HYGOV/HygovImpl.hpp` (`setDerivedParameters`, `gatePower`, `evaluateInternalResidual`,
`initialize`, `solveInitialGate`, `solveInitialDamHead`):
    ẋ_n = (ω_db - x_n)/T_np,  ẋ_f = (e_f - x_f)/T_f,  ċ = antiwindup(c, r_c; G_resp^min, G_resp^max)
    ġ = (c - g)/T_g,  q̇ = (H_dam^eff - H)/T_w
    ω_db = deadband1(ω; -db1, db1),  y_ω = x_n + k_n(ω_db - x_n)
    e_f = k_base(P_ref + P_aux) - y_ω - R_perm·c
    R_temp·f_c = x_f/T_r + (e_f - x_f)/T_f,  r_c = clamp(f_c; -V_elm, V_elm)
    P_GV = N_GV(g),  0 = -q² + H·P_GV²,  k_base·P_m = A_t·H(q - q_NL) - D_turb·ω·g
P_ref, P_aux, P_m on the system base, k_base = Sbase/Trate. `pref` and `paux` are not attached
in the case (latched: parameters; paux = 0). The time constants Tr, Tf, Tg, Tw, Tnp are floored
at 1 ms and k_n = Tn/Tnp (after flooring) by `hygov_params`; with the case data (Tn = Tnp = 0)
this gives a 1 ms speed lag x_n and k_n = 0, exactly as GridKit. An all-zero Gv/Pgv curve
selects the identity curve Gv = Pgv = (0, 0.2, ..., 1). db2 (backlash) is ignored by GridKit
(warning) and here. G_resp and H_dam^eff are fixed by the initialization (`hygov_init`).
"""
@mtkmodel HYGOV_GK begin
    @components begin
        SPEED_in = RealInput()    # speed deviation [pu]
        PMECH_out = RealOutput()  # mechanical power [pu, machine base]
    end
    @parameters begin
        Sbase, [bound_to = :systembase₊Sbase, description="System power base [MVA]"]
        Trate, [description="turbine rating [MW] = component base [MVA]"]
        M_b, [description="machine mva (GENROU base) for the output conversion"]
        Rperm, [description="permanent droop"]
        Rtemp, [description="temporary droop"]
        Tr, [description="temporary-droop reset time constant [s] (floored)"]
        Tf, [description="governor error filter time constant [s] (floored)"]
        Tg, [description="gate servo time constant [s] (floored)"]
        Velm, [description="maximum desired-gate velocity [pu/s]"]
        Tw, [description="water inertia time constant [s] (floored)"]
        At, [description="turbine gain"]
        Dturb, [description="turbine damping"]
        Qnl, [description="no-load flow"]
        Tnp, [description="speed lead-lag denominator time constant [s] (floored)"]
        kn, [description="speed lead-lag gain Tn/Tnp"]
        db1, [description="type 1 speed deadband"]
        Gv0
        Gv1
        Gv2
        Gv3
        Gv4
        Gv5
        Pgv0
        Pgv1
        Pgv2
        Pgv3
        Pgv4
        Pgv5
        Gmin_r, [description="lower desired-gate response limit (initialization)"]
        Gmax_r, [description="upper desired-gate response limit (initialization)"]
        Hdam_eff, [description="effective dam head (initialization)"]
        paux=0, [description="auxiliary power [pu, system base] (not attached: 0)"]
        pref, [guess=0.5, description="load reference [pu, system base] (fixed by initialization)"]
    end
    @variables begin
        xn(t), [guess=0, description="speed lead-lag state"]
        xf(t), [guess=0, description="governor error filter output"]
        c(t), [guess=0.5, description="desired gate"]
        g(t), [guess=0.5, description="gate"]
        q(t), [guess=0.5, description="turbine flow"]
        ωdb(t), [guess=0, description="deadbanded speed deviation"]
        ef(t), [guess=0, description="governor error"]
        fc(t), [guess=0, description="desired-gate derivative target"]
        rc(t), [guess=0, description="rate-limited desired-gate derivative"]
        PGV(t), [guess=0.5, description="gate-to-power curve output"]
        H(t), [guess=1, description="turbine head"]
        pmech(t), [guess=0.5, description="mechanical power [pu, system base]"]
    end
    begin
        kbase = Sbase / Trate
        ω = SPEED_in.u
        yω = xn + kn * (ωdb - xn)
        NGV = Pgv0 + GKMath.linseg(g, Gv0, Gv1, Pgv1 - Pgv0) + GKMath.linseg(g, Gv1, Gv2, Pgv2 - Pgv1) +
              GKMath.linseg(g, Gv2, Gv3, Pgv3 - Pgv2) + GKMath.linseg(g, Gv3, Gv4, Pgv4 - Pgv3) +
              GKMath.linseg(g, Gv4, Gv5, Pgv5 - Pgv4)
    end
    @equations begin
        Dt(xn) ~ (ωdb - xn) / Tnp
        Dt(xf) ~ (ef - xf) / Tf
        Dt(c) ~ gk_antiwindup(c, rc, Gmin_r, Gmax_r)
        Dt(g) ~ (c - g) / Tg
        Dt(q) ~ (Hdam_eff - H) / Tw
        ωdb ~ GKMath.deadband1(ω, -db1, db1)
        ef ~ kbase * (pref + paux) - yω - Rperm * c
        fc ~ (xf / Tr + (ef - xf) / Tf) / Rtemp
        rc ~ GKMath.sclamp(fc, -Velm, Velm)
        PGV ~ NGV
        0 ~ -q^2 + H * PGV^2
        pmech ~ (At * H * (q - Qnl) - Dturb * ω * g) / kbase
        PMECH_out.u ~ pmech * Sbase / M_b
    end
end

# HYGOV gate curve with the GridKit default (identity) when no point is given
function _hygov_curve(p)
    Gv = [_gkget(p, "Gv$k", 0.0) for k in 0:5]
    Pgv = [_gkget(p, "Pgv$k", 0.0) for k in 0:5]
    if all(iszero, Gv) && all(iszero, Pgv)
        Gv = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
        Pgv = copy(Gv)
    end
    return Gv, Pgv
end

"""MTK parameters of `HYGOV_GK` from the JSON `params` dict; `M_b` = machine mva."""
function hygov_params(p, M_b)
    @assert haskey(p, "Trate") "HYGOV needs Trate"
    g(k, d) = _gkget(p, k, d)
    Tnp = _floorT(g("Tnp", 0.0))
    Gv, Pgv = _hygov_curve(p)
    d = Dict(:Trate => g("Trate", 0.0), :M_b => Float64(M_b), :Rperm => g("Rperm", 0.04),
             :Rtemp => g("Rtemp", 0.3), :Tr => _floorT(g("Tr", 5.0)), :Tf => _floorT(g("Tf", 0.05)),
             :Tg => _floorT(g("Tg", 0.5)), :Velm => g("Velm", 0.2), :Tw => _floorT(g("Tw", 1.0)),
             :At => g("At", 1.2), :Dturb => g("Dturb", 0.5), :Qnl => g("Qnl", 0.05),
             :Tnp => Tnp, :kn => g("Tn", 0.0) / Tnp, :db1 => g("db1", 0.0))
    for k in 0:5
        d[Symbol("Gv$k")] = Gv[k+1]
        d[Symbol("Pgv$k")] = Pgv[k+1]
    end
    d
end

# HygovImpl.hpp gatePower / initialMechanicalPower / bisectInitialRoot (initialization only)
_hygov_gatepower(g, Gv, Pgv) = Pgv[1] + sum(GKMath.linseg(g, Gv[k], Gv[k+1], Pgv[k+1] - Pgv[k]) for k in 1:5)
_hygov_pm(g, Hdam, At, Qnl, Gv, Pgv) = At * Hdam * (sqrt(Hdam) * _hygov_gatepower(g, Gv, Pgv) - Qnl)
function _hygov_bisect(a, b, fa, fb, f)
    while true
        mid = a / 2 + b / 2   # std::midpoint for finite doubles of this size
        (mid <= a || b <= mid) && break
        fm = f(mid)
        isnan(fm) && return NaN
        if fm <= 0
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    abs(fa) <= abs(fb) ? a : b
end

"""
    hygov_init(p, pmech0_sys; ω0=0.0, paux0=0.0, Sbase=100.0) -> (; states, setpoints, fixed, algebraic)

Closed-form steady state of `HYGOV_GK` (`Governor_HYGOV.md`, Initialization; C++
`Hygov::initialize`, `solveInitialGate`, `solveInitialDamHead`). `pmech0_sys` on the system base.
Requires ω0 = 0 (GridKit). Gate by bisection on the steady power curve at H_dam; above the power
at Gv5 the gate is pinned at Gv5 and the effective dam head is raised (bisection) instead.
"""
function hygov_init(p, pmech0_sys; ω0=0.0, paux0=0.0, Sbase=100.0)
    ω0 == 0 || error("HYGOV: initialization requires zero speed deviation")
    gp(k, d) = _gkget(p, k, d)
    kbase = Sbase / gp("Trate", 0.0)
    At = gp("At", 1.2); Qnl = gp("Qnl", 0.05); Hdam = gp("Hdam", 1.0); Rperm = gp("Rperm", 0.04)
    Gmin = gp("Gmin", 0.0); Gmax = gp("Gmax", 1.0); db1 = gp("db1", 0.0)
    Tnp = _floorT(gp("Tnp", 0.0)); kn = gp("Tn", 0.0) / Tnp
    Gv, Pgv = _hygov_curve(p)
    pm0 = kbase * pmech0_sys
    paux_c = kbase * paux0
    pmax = _hygov_pm(Gv[6], Hdam, At, Qnl, Gv, Pgv)
    Hdam0 = Hdam; gate0 = Gv[6]
    if pm0 > pmax
        f = H -> _hygov_pm(Gv[6], H, At, Qnl, Gv, Pgv) - pm0
        a = b = Hdam; fa = fb = f(a)
        while fb < 0
            a, fa = b, fb
            b *= 2
            fb = f(b)
            isfinite(b) || error("HYGOV: no finite Hdam reproduces the initial mechanical power")
        end
        Hdam0 = _hygov_bisect(a, b, fa, fb, f)
    else
        f = gg -> _hygov_pm(gg, Hdam, At, Qnl, Gv, Pgv) - pm0
        a, b = Gv[1], Gv[6]; fa, fb = f(a), f(b)
        if fa > 0
            fa <= GK_EPS_INIT || error("HYGOV: initial mechanical power is below the first Gv endpoint")
            gate0 = a
        else
            gate0 = _hygov_bisect(a, b, fa, fb, f)
        end
    end
    Gmin_r = min(Gmin, gate0); Gmax_r = max(Gmax, gate0)
    pgv0 = _hygov_gatepower(gate0, Gv, Pgv)
    q0 = sqrt(Hdam0) * pgv0
    ωdb0 = GKMath.deadband1(ω0, -db1, db1)
    xn0 = ωdb0
    yω0 = xn0 + kn * (ωdb0 - xn0)
    pref = (yω0 + Rperm * gate0 - paux_c) / kbase
    (; states=(; xn=xn0, xf=0.0, c=gate0, g=gate0, q=q0), setpoints=(; pref),
       fixed=(; Gmin_r, Gmax_r, Hdam_eff=Hdam0, paux=paux0),
       algebraic=(; ωdb=ωdb0, ef=0.0, fc=0.0, rc=0.0, PGV=pgv0, H=Hdam0, pmech=pmech0_sys))
end

####
#### REGCA converter (RegcaImpl.hpp, Regca.hpp)
####
# Regca.hpp rrpwr: limits motion that increases |x|, smoothly releases restoring motion
function _gk_rrpwr(x, f, rate)
    tt = tanh(GK_MU * x / 2)
    wpos = tt * (tt + abs(tt)) / 2
    wneg = tt * (tt - abs(tt)) / 2
    f + (1 - wpos) * GKMath.ramp(-f - rate) - (1 - wneg) * GKMath.ramp(f - rate)
end
# Regca.hpp awmax: anti-windup under a moving upper bound xmax with rate fmax
function _gk_awmax(x, f, xmax, fmax)
    gap = f - fmax
    below = gk_sigmoid(xmax - x)
    fmax + (below + (1 - below) * gk_sigmoid(-gap)) * gap
end

"""
    REGCA_GK

WECC REGC_A generator/converter. Terminal injection (system base), command inputs `IPCMD_in`,
`IQCMD_in` (system base, from REECB), outputs `IR_out`, `II_out`, `PBR_out`, `QBR_out` (system
base; to REECB `pe`/`qgen` and REPCA `ir`/`ii`/`p`/`q`).

Source: `Converter_REGCA.md` (Model Derived Parameters, Model Equations, Appendices A rrpwr,
B awmax, C iramp; Initialization), C++ `Converter/REGCA/RegcaImpl.hpp`
(`setDerivedParameters`, `evaluateInternalResidual`, `initialize`) and `Regca.hpp` (`rrpwr`,
`awmax`, KL = 100):
    V̇_M = (V_T - V_M)/T_M
    İ_q = f_q + use_rqmax·(min(f_q, Rqmax) - f_q) + use_rqmin·(max(f_q, Rqmin) - f_q)
    İ_p = (1 - sL)·rrpwr(I_p, f_p; Rpmax) + sL·awmax(I_p, rrpwr(...); I_L, İ_L)
    f_q = (k_base·Iqcmd - I_q)/T_g,  f_p = (k_base·Ipcmd - I_p)/T_g,  k_base = Sbase/mva
    k_base·V_T·I_r = V_i(I_q - I_q^extra) + V_r·I_p·linseg(V_T; VA0, VA1, 1)
    k_base·V_T·I_i = -V_r(I_q - I_q^extra) + V_i·I_p·linseg(V_T; VA0, VA1, 1)
    0 = min(I_q^extra, Vhvmax - V_T) (closed form, see below),  I_L = linseg(V_M; VL0, VL1, IL1) + KL·ramp(V_M - VL1)
    İ_L = (IL1/(VL1 - VL0)·inside(V_M; VL0, VL1) + KL·σ(V_M - VL1))·V̇_M   (chain rule, C++)
    P_br = V_r I_r + V_i I_i,  Q_br = V_i I_r - V_r I_i
use_rqmax = 1 iff q0 > 0 and Rqmax > 0, use_rqmin = 1 iff q0 < 0 and Rqmin < 0 (chosen once
from the configured q0, `regca_params`); Tg, TM floored at 1 ms. The case fields Qmin, Khv, Xe
are accepted by GridKit but unused, here too.

The implicit high-voltage row 0 = min(I_q^extra, Vhvmax - V_T) (smooth min) is written in
closed form, I_q^extra = -ln(1 - exp(-μ(Vhvmax - V_T)))/μ: its unique solution for
V_T < Vhvmax, and the expression GridKit's own initialization uses (iqextra0 = margin -
iramp(margin), RegcaImpl.hpp). For V_T ≥ Vhvmax the GridKit row has no real solution
(min(x, y) < y ≤ 0 for every x); the expression is then NaN (generated code uses NaNMath), so a
solver step there is rejected, as no consistent state exists in GridKit either. The closed form
is needed because with the implicit row the MTK tearing solves the bus KCL for I_r (dividing by
`active`, NaN when tripped) and the I_r equation for I_q^extra (dividing by V_i).

Addition for the cascade trip (not part of GridKit): parameter `active` (default 1);
`active = 0` makes the current I_r + jI_i, and with it the terminal current and P_br, Q_br,
exactly zero, and freezes the three states (their derivatives are multiplied by `active`, as
GENROU_GK does for δ and ω). `active` multiplies the current inside its defining row (as in
GENROU_GK), not the terminal equation, so that no generated expression divides by `active`.
"""
@mtkmodel REGCA_GK begin
    @components begin
        terminal = Terminal()
        IPCMD_in = RealInput()   # active-current command [pu, system base]
        IQCMD_in = RealInput()   # reactive-current command [pu, system base]
        IR_out = RealOutput()    # branch current, real [pu, system base]
        II_out = RealOutput()    # branch current, imaginary [pu, system base]
        PBR_out = RealOutput()   # branch active power [pu, system base]
        QBR_out = RealOutput()   # branch reactive power [pu, system base]
    end
    @parameters begin
        Sbase, [bound_to = :systembase₊Sbase, description="System power base [MVA]"]
        mva, [description="REGCA component base [MVA]"]
        Tg, [description="current-control lag [s] (floored at 1 ms)"]
        TM, [description="voltage sensor time constant [s] (floored at 1 ms)"]
        Rqmax, [description="reactive-current positive rate limit [pu/s]"]
        Rqmin, [description="reactive-current negative rate limit [pu/s]"]
        use_rqmax, [description="1 if q0 > 0 and Rqmax > 0"]
        use_rqmin, [description="1 if q0 < 0 and Rqmin < 0"]
        Rpmax, [description="active-current recovery rate limit [pu/s]"]
        sL, [description="LVPL switch (0/1)"]
        IL1, [description="LVPL upper current [pu]"]
        VL0, [description="LVPL zero-crossing voltage [pu]"]
        VL1, [description="LVPL breakpoint voltage [pu]"]
        VA0, [description="LVACM lower breakpoint [pu]"]
        VA1, [description="LVACM upper breakpoint [pu]"]
        Vhvmax, [description="terminal-voltage ceiling [pu]"]
        KL=100, [description="LVPL slope above VL1 (GridKit constant)"]
        active=1, [description="1 = connected, 0 = tripped (our addition, not GridKit)"]
    end
    @variables begin
        VM(t), [guess=1, description="filtered terminal voltage"]
        IQ(t), [guess=0, description="reactive-current state [pu, component base]"]
        IP(t), [guess=0.5, description="active-current state [pu, component base]"]
        VT(t), [guess=1, description="terminal voltage magnitude"]
        Ir(t), [guess=0, description="branch current, real [pu, system base]"]
        Ii(t), [guess=0, description="branch current, imaginary [pu, system base]"]
        Iqextra(t), [guess=0, description="high-voltage extra inductive current [pu, component base]"]
        IL(t), [guess=1, description="LVPL ceiling [pu, component base]"]
        Pbr(t), [guess=0, description="branch active power [pu, system base]"]
        Qbr(t), [guess=0, description="branch reactive power [pu, system base]"]
    end
    begin
        kbase = Sbase / mva
        vr = terminal.u_r
        vi = terminal.u_i
        ipcmd = kbase * IPCMD_in.u
        iqcmd = kbase * IQCMD_in.u
        fq = (iqcmd - IQ) / Tg
        fp = (ipcmd - IP) / Tg
        iq_rate = fq + use_rqmax * (GKMath.smin(fq, Rqmax) - fq) + use_rqmin * (GKMath.smax(fq, Rqmin) - fq)
        fp_lim = _gk_rrpwr(IP, fp, Rpmax)
        vm_rate = (VT - VM) / TM
        il_rate = (IL1 / (VL1 - VL0) * GKMath.inside(VM, VL0, VL1) + KL * gk_sigmoid(VM - VL1)) * vm_rate
        lvacm = GKMath.linseg(VT, VA0, VA1, 1)
        qnet = IQ - Iqextra
    end
    @equations begin
        Dt(VM) ~ active * vm_rate
        Dt(IQ) ~ active * iq_rate
        Dt(IP) ~ active * ((1 - sL) * fp_lim + sL * _gk_awmax(IP, fp_lim, IL, il_rate))
        VT ~ sqrt(vr^2 + vi^2 + EPS_MAG^2)
        Ir ~ active * (vi * qnet + vr * IP * lvacm) / (kbase * VT)
        Ii ~ active * (-vr * qnet + vi * IP * lvacm) / (kbase * VT)
        Iqextra ~ -log(-expm1(-GK_MU * (Vhvmax - VT))) / GK_MU   # solves 0 = smin(Iqextra, Vhvmax - VT)
        IL ~ GKMath.linseg(VM, VL0, VL1, IL1) + KL * GKMath.ramp(VM - VL1)
        Pbr ~ vr * Ir + vi * Ii
        Qbr ~ vi * Ir - vr * Ii
        terminal.i_r ~ Ir
        terminal.i_i ~ Ii
        IR_out.u ~ Ir
        II_out.u ~ Ii
        PBR_out.u ~ Pbr
        QBR_out.u ~ Qbr
    end
end

"""MTK parameters of `REGCA_GK` from the JSON `params` dict (q0 selects the Iq rate limit)."""
function regca_params(p; q0=_gkget(p, "q0", 0.0))
    g(k, d) = _gkget(p, k, d)
    Rqmax = g("Rqmax", 0.0); Rqmin = g("Rqmin", 0.0)
    use_rqmax = (q0 > 0 && Rqmax > 0) ? 1.0 : 0.0
    use_rqmin = (use_rqmax == 0 && q0 < 0 && Rqmin < 0) ? 1.0 : 0.0
    Dict(:mva => g("mva", 0.0), :Tg => _floorT(g("Tg", 0.0)), :TM => _floorT(g("TM", 0.0)),
         :Rqmax => Rqmax, :Rqmin => Rqmin, :use_rqmax => use_rqmax, :use_rqmin => use_rqmin,
         :Rpmax => g("Rpmax", 0.0), :sL => Float64(get(p, "sL", false)), :IL1 => g("IL1", 0.0),
         :VL0 => g("VL0", 0.0), :VL1 => g("VL1", 0.0), :VA0 => g("VA0", 0.0), :VA1 => g("VA1", 0.0),
         :Vhvmax => g("Vhvmax", 0.0))
end

"""
    regca_init(p, vr, vi, p0, q0; Sbase=100.0) -> (; states, algebraic, signals)

Closed-form steady state of `REGCA_GK` at terminal voltage vr + j vi delivering p0 + j q0
(system base) (`Converter_REGCA.md`, Initialization; C++ `Regca::initialize`). `signals` are
the resolved commands (Ipcmd, Iqcmd, system base) and outputs. Errors where GridKit rejects the
operating point (V_T < VA1, V_T ≥ Vhvmax, LVPL with I_p > I_L).
"""
function regca_init(p, vr, vi, p0, q0; Sbase=100.0)
    g(k, d) = _gkget(p, k, d)
    kbase = Sbase / g("mva", 0.0)
    VA0, VA1, VL0, VL1, IL1, Vhvmax = g("VA0", 0.0), g("VA1", 0.0), g("VL0", 0.0), g("VL1", 0.0), g("IL1", 0.0), g("Vhvmax", 0.0)
    vt = sqrt(vr^2 + vi^2)
    vt >= VA1 || error("REGCA: terminal voltage magnitude must be at least VA1 at initialization")
    vt < Vhvmax || error("REGCA: terminal voltage magnitude must be below Vhvmax at initialization")
    lvacm = GKMath.linseg(vt, VA0, VA1, 1.0)
    ip0 = kbase * (p0 / vt) / lvacm
    il0 = GKMath.linseg(vt, VL0, VL1, IL1) + 100.0 * GKMath.ramp(vt - VL1)
    (Bool(get(p, "sL", false)) && ip0 > il0) && error("REGCA: initial active current exceeds the LVPL ceiling")
    margin = Vhvmax - vt
    iqextra0 = margin - GKMath.iramp(margin)
    qnet0 = kbase * (q0 / vt)
    iq0 = qnet0 + iqextra0
    ir0 = (vi * qnet0 + vr * ip0 * lvacm) / vt / kbase
    ii0 = (-vr * qnet0 + vi * ip0 * lvacm) / vt / kbase
    pbr = vr * ir0 + vi * ii0; qbr = vi * ir0 - vr * ii0
    (; states=(; VM=vt, IQ=iq0, IP=ip0),
       algebraic=(; VT=vt, Ir=ir0, Ii=ii0, Iqextra=iqextra0, IL=il0, Pbr=pbr, Qbr=qbr),
       signals=(; ipcmd=ip0 / kbase, iqcmd=iq0 / kbase, ir=ir0, ii=ii0, pbr, qbr))
end

####
#### REECB electrical control (ReecbImpl.hpp)
####
const REECB_KNEE = GK_EPS_INIT / GK_MU    # CURRENT_CIRCLE_KNEE
const REECB_VMEAS_MIN = 0.01              # VMEAS_MINIMUM

# ReecbImpl.hpp aslew, sqrtramp, circleSquare
_reecb_aslew(f, lo, hi) = f / (1 + GKMath.ramp(f / hi - 1) + GKMath.ramp(f / lo - 1))
function _reecb_sqrtramp(x)
    rw = 1 / GK_MU
    k = REECB_KNEE
    a = abs(x)
    nrm = a + k
    sx = a / nrm
    sk = k / nrm
    mag = nrm * sqrt(sx * sx + sk * sk)
    half_sum = mag / 2 + a / 2
    conj = k * (k / half_sum) / 4
    hinged = x / 2 + a / 2 + conj
    hinged / sqrt(hinged + rw * rw)
end
_reecb_circle(limit, high) = ((limit / 2 - high / 2) * (limit / 2 + high / 2)) * 4

"""
    REECB_GK

WECC REEC_B electrical control. Inputs `PE_in`, `QGEN_in` (REGCA P_br, Q_br, system base),
`QEXT_in`, `PREF_in` (REPCA qext, pext, system base); outputs `IQCMD_out`, `IPCMD_out` (system
base, to REGCA). The terminal (zero current) supplies the bus voltage (GridKit `bus` port).

Source: `Controller_REECB.md` (Model Derived Parameters, Model Equations, Appendices A aslew,
B sqrtramp; Initialization), C++ `Controller/REECB/ReecbImpl.hpp` (`setDerivedParameters`,
`evaluateInternalResidual`, `aslew`, `awband`, `sqrtramp`, `circleSquare`, `buildInitialPoint`).
All four selectors are implemented as 0/1 parameters with the masks of `setDerivedParameters`:
pf_on = PfFlag, q_on = QFlag, q_pi_on = QFlag·VFlag, v_ref_on = QFlag(1 - VFlag),
q_ref_on = 1 - v_ref_on, pq_on = Pqflag. The x_V^PI anti-windup band ±I_q^max is algebraic
(C++ `awband`, = CommonMath antiwindup with moving limits; `gk_antiwindup` is that formula).
`pfaref` is not attached in the case (latched parameter). Trv, Tp, Tiq, Tpord floored at 1 ms
(`reecb_params`). The limits Qmin/Qmax, Vmin/Vmax, Pmin/Pmax, Imax and Vref0 (when omitted)
are resolved by the initialization (`reecb_init`, GridKit "Modify Limits and Run").
WECC240 data: PfFlag = QFlag = Pqflag = false, VFlag = true (reactive-current lag on
Q_ref = k_base·Q_ext, Q priority), Vdip = -99, Vup = 99 (s_dip = 1), kqv = 0.

Addition for the cascade trip (not part of GridKit): parameter `active` (default 1)
multiplies the six state derivatives (states frozen while the unit is tripped).
"""
@mtkmodel REECB_GK begin
    @components begin
        terminal = Terminal()     # bus voltage (no current)
        PE_in = RealInput()       # active-power feedback [pu, system base]
        QGEN_in = RealInput()     # reactive-power feedback [pu, system base]
        QEXT_in = RealInput()     # Volt/VAr reference [pu, system base] (voltage in direct-voltage mode)
        PREF_in = RealInput()     # active-power reference [pu, system base]
        IQCMD_out = RealOutput()  # reactive-current command [pu, system base]
        IPCMD_out = RealOutput()  # active-current command [pu, system base]
    end
    @parameters begin
        Sbase, [bound_to = :systembase₊Sbase, description="System power base [MVA]"]
        mva, [description="REECB component base [MVA]"]
        PfFlag, [description="power-factor control (0/1)"]
        VFlag, [description="voltage-reference selector under QFlag (0/1)"]
        QFlag, [description="Volt/VAr PI control (0/1)"]
        Pqflag, [description="P priority (1) / Q priority (0)"]
        Trv, [description="voltage filter [s] (floored)"]
        Tp, [description="power filter [s] (floored)"]
        Vref0, [description="reactive-current-injection voltage reference [pu] (initialization if omitted)"]
        Vdip, [description="low-voltage threshold of the voltage-band gate"]
        Vup, [description="high-voltage threshold of the voltage-band gate"]
        dbd1, [description="voltage-error deadband"]
        dbd2, [description="voltage-error deadband"]
        kqv, [description="reactive-current injection gain"]
        Iql1, [description="reactive-current injection limits"]
        Iqh1, [description="reactive-current injection limits"]
        Qmax, [description="reactive-power limits [pu, component base] (initialization)"]
        Qmin, [description="reactive-power limits [pu, component base] (initialization)"]
        Kqp, [description="reactive-power PI gains"]
        Kqi, [description="reactive-power PI gains"]
        Vmax, [description="voltage-control limits (initialization)"]
        Vmin, [description="voltage-control limits (initialization)"]
        Kvp, [description="voltage PI gains"]
        Kvi, [description="voltage PI gains"]
        Tiq, [description="reactive-current lag [s] (floored)"]
        Tpord, [description="active-power order filter [s] (floored)"]
        dPmax, [description="active-power order ramp limits [pu/s]"]
        dPmin, [description="active-power order ramp limits [pu/s]"]
        Pmax, [description="active-power order limits (initialization)"]
        Pmin, [description="active-power order limits (initialization)"]
        Imax, [description="maximum converter current [pu, component base] (initialization)"]
        pfaref=0, [description="power-factor angle reference [rad] (latched)"]
        active=1, [description="1 = connected, 0 = tripped (our addition, not GridKit)"]
    end
    @variables begin
        Vmeas(t), [guess=1]
        Pmeas(t), [guess=0.5]
        xpiq(t), [guess=0]
        xpiv(t), [guess=0]
        Qv(t), [guess=0]
        Pord(t), [guess=0.5]
        VT(t), [guess=1]
        Vsafe(t), [guess=1]
        sdip(t), [guess=1]
        Iqv(t), [guess=0]
        Qref(t), [guess=0]
        eQ(t), [guess=0]
        VpiQ(t), [guess=1]
        epiV(t), [guess=0]
        rPord(t), [guess=0]
        ILcap(t), [guess=1]
        Iqmax(t), [guess=1]
        Ipmax(t), [guess=1]
        Iqbase(t), [guess=0]
        Iqraw(t), [guess=0]
        Iqcmd(t), [guess=0, description="reactive-current command [pu, system base]"]
        Ipcmd(t), [guess=0, description="active-current command [pu, system base]"]
    end
    begin
        kbase = Sbase / mva
        vr = terminal.u_r
        vi = terminal.u_i
        pf_on = PfFlag; pf_off = 1 - PfFlag
        q_on = QFlag; q_off = 1 - QFlag
        q_pi_on = QFlag * VFlag
        v_ref_on = QFlag * (1 - VFlag)
        q_ref_on = 1 - v_ref_on
        pq_on = Pqflag; pq_off = 1 - Pqflag
        pe = kbase * PE_in.u
        qgen = kbase * QGEN_in.u
        extref = QEXT_in.u
        pref = kbase * PREF_in.u
        iqcmd = kbase * Iqcmd
        ipcmd = kbase * Ipcmd
        verr = GKMath.deadband2(Vref0 - Vmeas, dbd1, dbd2)
        q_pi_state = Kqp * eQ + xpiq
        v_pi_state = Kvp * epiV + xpiv
        fpord = (pref - Pord) / Tpord
        high = pq_on * ipcmd + pq_off * iqcmd
    end
    @equations begin
        Dt(Vmeas) ~ active * (VT - Vmeas) / Trv
        Dt(Pmeas) ~ active * (pe - Pmeas) / Tp
        Dt(xpiq) ~ active * q_pi_on * sdip * gk_antiwindup(q_pi_state, Kqi * eQ, Vmin, Vmax)
        Dt(xpiv) ~ active * q_on * sdip * gk_antiwindup(v_pi_state, Kvi * epiV, -Iqmax, Iqmax)
        Dt(Qv) ~ active * q_off * sdip * (Qref / Vsafe - Qv) / Tiq
        Dt(Pord) ~ active * sdip * gk_antiwindup(Pord, rPord, Pmin, Pmax)
        VT ~ sqrt(vr^2 + vi^2 + EPS_MAG^2)
        Vsafe ~ GKMath.smax(Vmeas, REECB_VMEAS_MIN)
        sdip ~ GKMath.inside(VT, Vdip, Vup)
        Iqv ~ GKMath.sclamp(kqv * verr, Iql1, Iqh1)
        Qref ~ q_ref_on * (pf_on * Pmeas * tan(pfaref) + pf_off * kbase * extref)
        eQ ~ GKMath.sclamp(Qref, Qmin, Qmax) - qgen
        VpiQ ~ GKMath.sclamp(q_pi_state, Vmin, Vmax)
        epiV ~ q_pi_on * VpiQ + v_ref_on * GKMath.sclamp(extref, Vmin, Vmax) - q_on * Vmeas
        rPord ~ _reecb_aslew(fpord, dPmin, dPmax)
        ILcap ~ _reecb_sqrtramp(_reecb_circle(Imax, high))
        Iqmax ~ pq_on * ILcap + pq_off * Imax
        Ipmax ~ pq_on * Imax + pq_off * ILcap
        Iqbase ~ GKMath.sclamp(v_pi_state, -Iqmax, Iqmax)
        Iqraw ~ q_on * Iqbase + q_off * Qv + Iqv
        Iqcmd ~ GKMath.sclamp(Iqraw, -Iqmax, Iqmax) / kbase
        Ipcmd ~ GKMath.sclamp(Pord / Vsafe, 0, Ipmax) / kbase
        terminal.i_r ~ 0
        terminal.i_i ~ 0
        IQCMD_out.u ~ Iqcmd
        IPCMD_out.u ~ Ipcmd
    end
end

"""
MTK parameters of `REECB_GK` from the JSON `params` dict (defaults of `Reecb.hpp`). The limits
returned here are the configured ones; `reecb_init` returns the adjusted ones (`fixed`), which
must override them. `Vref0` is included only if given in the data.
"""
function reecb_params(p)
    @assert haskey(p, "mva") "REECB needs mva"
    g(k, d) = _gkget(p, k, d)
    b(k) = Float64(get(p, k, false))
    d = Dict(:mva => g("mva", 0.0), :PfFlag => b("PfFlag"), :VFlag => b("VFlag"), :QFlag => b("QFlag"),
             :Pqflag => b("Pqflag"), :Trv => _floorT(g("Trv", 0.02)), :Tp => _floorT(g("Tp", 0.0)),
             :Vdip => g("Vdip", 0.85), :Vup => g("Vup", 1.15), :dbd1 => g("dbd1", 0.0), :dbd2 => g("dbd2", 0.0),
             :kqv => g("kqv", 5.0), :Iql1 => g("Iql1", -1.1), :Iqh1 => g("Iqh1", 1.1),
             :Qmax => g("Qmax", 0.436), :Qmin => g("Qmin", -0.436), :Kqp => g("Kqp", 0.0), :Kqi => g("Kqi", 0.1),
             :Vmax => g("Vmax", 1.1), :Vmin => g("Vmin", 0.9), :Kvp => g("Kvp", 18.0), :Kvi => g("Kvi", 5.0),
             :Tiq => _floorT(g("Tiq", 0.02)), :Tpord => _floorT(g("Tpord", 0.02)), :dPmax => g("dPmax", 99.0),
             :dPmin => g("dPmin", -99.0), :Pmax => g("Pmax", 1.0), :Pmin => g("Pmin", 0.0), :Imax => g("Imax", 1.3))
    haskey(p, "Vref0") && (d[:Vref0] = g("Vref0", 0.0))
    d
end

# ReecbImpl.hpp iclamp: input whose smooth clamp gives `output` (nothing if impossible)
function _reecb_iclamp(output, lower, upper)
    tol = GK_EPS_INIT
    (isfinite(output) && isfinite(lower) && isfinite(upper) && lower <= upper &&
     output >= lower - tol && output <= upper + tol) || return nothing
    output = clamp(output, lower, upper)
    upper == lower && return lower
    offset = -log(expm1(GK_MU * tol / 2)) / GK_MU
    output == lower && return lower - offset
    output == upper && return upper + offset
    a = GK_MU * (output - lower)
    bb = GK_MU * (upper - output)
    x = lower + (a + GKMath.log1mexp(a) - GKMath.log1mexp(bb)) / GK_MU
    isfinite(x) ? x : nothing
end
# ReecbImpl.hpp isqrtramp and solveInitialLimit
function _reecb_isqrtramp(y)
    y <= _reecb_sqrtramp(0.0) && return 0.0
    sy = GK_MU * y / 2
    hinged = y / GK_MU * (sy + hypot(sy, 1.0))
    max(0.0, hinged - REECB_KNEE * (REECB_KNEE / hinged) / 4)
end
function _reecb_solve_limit(lower, high, low)
    imax = lower
    cap = _reecb_sqrtramp(_reecb_circle(imax, high))
    isfinite(cap) || return nothing
    cap >= low && return (imax, cap)
    sq = _reecb_isqrtramp(low)
    isfinite(sq) || return nothing
    imax = max(lower, hypot(high, sqrt(sq)))
    cap = _reecb_sqrtramp(_reecb_circle(imax, high))
    step = 0
    while step < 53 && cap < low
        nxt = nextfloat(imax)
        (isfinite(nxt) && nxt > imax) || return nothing
        imax = nxt
        cap = _reecb_sqrtramp(_reecb_circle(imax, high))
        isfinite(cap) || return nothing
        step += 1
    end
    (isfinite(imax) && isfinite(cap) && cap >= low) || return nothing
    (imax, cap)
end

"""
    reecb_init(p, vr, vi, ipcmd0_sys, iqcmd0_sys; pe0_sys=nothing, qgen0_sys=nothing, Sbase=100.0)
        -> (; states, algebraic, fixed, signals)

Closed-form steady state of `REECB_GK` (`Controller_REECB.md`, Initialization; C++
`Reecb::buildInitialPoint`, transcribed branch by branch, incl. `iclamp`, `solveInitialLimit`
and the limit adjustments). `ipcmd0_sys`, `iqcmd0_sys`: the REGCA commands (system base);
`pe0_sys`, `qgen0_sys`: the attached feedbacks (REGCA P_br, Q_br; if `nothing`, GridKit's
unattached fallback V·I_cmd). `fixed` holds the (possibly adjusted) limits and Vref0 and the
latched pfaref; `signals` the resolved references qext (system base, or voltage in
direct-voltage mode) and pref (system base) that REPCA must reproduce. Errors where GridKit
rejects the operating point.
"""
function reecb_init(p, vr, vi, ipcmd0_sys, iqcmd0_sys; pe0_sys=nothing, qgen0_sys=nothing, Sbase=100.0)
    P = reecb_params(p)
    tol = GK_EPS_INIT
    kb = Sbase / P[:mva]
    PfFlag, VFlag, QFlag, Pqflag = (P[:PfFlag] == 1), (P[:VFlag] == 1), (P[:QFlag] == 1), (P[:Pqflag] == 1)
    ipcmd0 = kb * ipcmd0_sys; iqcmd0 = kb * iqcmd0_sys
    vt0 = sqrt(vr^2 + vi^2); vmeas0 = vt0
    vsafe0 = GKMath.smax(vmeas0, REECB_VMEAS_MIN)
    pe0s = isnothing(pe0_sys) ? ipcmd0 * vsafe0 / kb : pe0_sys
    qg0s = isnothing(qgen0_sys) ? iqcmd0 * vsafe0 / kb : qgen0_sys
    pmeas0 = kb * pe0s; qgen0 = kb * qg0s
    vref0 = haskey(P, :Vref0) ? P[:Vref0] : vmeas0
    vt0 > 0 || error("REECB: initial terminal-voltage magnitude must be positive")
    ipcmd0 >= 0 || error("REECB: initial active-current command must be non-negative")
    verr0 = GKMath.deadband2(vref0 - vmeas0, P[:dbd1], P[:dbd2])
    iqv0 = GKMath.sclamp(P[:kqv] * verr0, P[:Iql1], P[:Iqh1])
    iqabs0 = abs(iqcmd0)
    iqneed0 = iqabs0 + ((QFlag && iqabs0 > 0) ? log(2.0) / GK_MU + tol : 0.0)
    high0, low0 = Pqflag ? (ipcmd0, iqneed0) : (iqabs0, ipcmd0)
    lim = _reecb_solve_limit(max(P[:Imax], high0, low0, iqneed0), high0, low0)
    isnothing(lim) && error("REECB: adjusted Imax cannot include the initial current commands")
    imax, ilcap0 = lim
    iqmax0, ipmax0 = Pqflag ? (ilcap0, imax) : (imax, ilcap0)
    ipraw0 = _reecb_iclamp(ipcmd0, 0.0, ipmax0)
    iqraw0 = _reecb_iclamp(iqcmd0, -iqmax0, iqmax0)
    (isnothing(ipraw0) || isnothing(iqraw0)) && error("REECB: initial current commands cannot be reproduced by their limiters")
    iqctl0 = iqraw0 - iqv0
    pord0 = vsafe0 * ipraw0
    qmin, qmax, vmin, vmax = P[:Qmin], P[:Qmax], P[:Vmin], P[:Vmax]
    if QFlag && VFlag
        qmin = min(P[:Qmin], qgen0); qmax = max(P[:Qmax], qgen0)
        (qmin == qgen0 && qmin < qmax) && (qmin = prevfloat(qmin))
        (qmax == qgen0 && qmin < qmax) && (qmax = nextfloat(qmax))
    end
    if QFlag
        vmin = min(P[:Vmin], vmeas0); vmax = max(P[:Vmax], vmeas0)
        (vmin == vmeas0 && vmin < vmax) && (vmin = prevfloat(vmin))
        (vmax == vmeas0 && vmin < vmax) && (vmax = nextfloat(vmax))
    end
    pmin = min(P[:Pmin], pord0); pmax = max(P[:Pmax], pord0)
    pref0_sys = pord0 / kb
    qtarget0 = 0.0
    if !QFlag
        qtarget0 = iqctl0 * vsafe0
    elseif VFlag
        x = _reecb_iclamp(qgen0, qmin, qmax)
        isnothing(x) && error("REECB: reactive-power limiter has no finite steady input")
        qtarget0 = x
    end
    qref0 = 0.0; qext0_port = 0.0; pfaref0 = 0.0
    if QFlag && !VFlag
        x = _reecb_iclamp(vmeas0, vmin, vmax)
        isnothing(x) && error("REECB: voltage limiter has no finite steady input")
        qext0_port = x
    elseif PfFlag
        (pmeas0 == 0 && qtarget0 != 0) && error("REECB: power-factor mode cannot reproduce the reactive target at zero active power")
        pmeas0 != 0 && (pfaref0 = atan(qtarget0 / pmeas0))
        qref0 = pmeas0 * tan(pfaref0)
        abs(qref0 - qtarget0) > abs(qtarget0) * tol && error("REECB: power-factor angle cannot reproduce the reactive target")
    else
        qext0_port = qtarget0 / kb
        qref0 = kb * qext0_port
    end
    eq0 = GKMath.sclamp(qref0, qmin, qmax) - qgen0
    xpiq0 = 0.0
    if QFlag && VFlag
        x = _reecb_iclamp(vmeas0, vmin, vmax)
        isnothing(x) && error("REECB: voltage limiter has no finite steady input")
        xpiq0 = x - P[:Kqp] * eq0
    end
    vpiq0 = GKMath.sclamp(P[:Kqp] * eq0 + xpiq0, vmin, vmax)
    epiv0 = 0.0; qv0 = 0.0; xpiv0 = 0.0
    if QFlag
        epiv0 = VFlag ? vpiq0 - vmeas0 : GKMath.sclamp(qext0_port, vmin, vmax) - vmeas0
        if iqmax0 <= tol
            xpiv0 = -P[:Kvp] * epiv0
        else
            x = _reecb_iclamp(iqctl0, -iqmax0, iqmax0)
            isnothing(x) && error("REECB: voltage-controller current cannot be reproduced by its limiter")
            xpiv0 = x - P[:Kvp] * epiv0
        end
    else
        qv0 = qref0 / vsafe0
    end
    sdip0 = GKMath.inside(vt0, P[:Vdip], P[:Vup])
    qrate0 = (QFlag && VFlag) ? sdip0 * gk_antiwindup(P[:Kqp] * eq0 + xpiq0, P[:Kqi] * eq0, vmin, vmax) : 0.0
    vrate0 = QFlag ? sdip0 * gk_antiwindup(P[:Kvp] * epiv0 + xpiv0, P[:Kvi] * epiv0, -iqmax0, iqmax0) : 0.0
    iqbase0 = GKMath.sclamp(P[:Kvp] * epiv0 + xpiv0, -iqmax0, iqmax0)
    iqraw_chk = QFlag ? iqbase0 + iqv0 : qv0 + iqv0
    iqcmd_chk = GKMath.sclamp(iqraw_chk, -iqmax0, iqmax0)
    ipcmd_chk = GKMath.sclamp(pord0 / vsafe0, 0.0, ipmax0)
    (abs(qrate0) > tol || abs(vrate0) > tol) && error("REECB: controller state rate is nonzero at initialization")
    (abs(iqcmd_chk - iqcmd0) > tol || abs(ipcmd_chk - ipcmd0) > tol) && error("REECB: current-command limiter reconstruction is inexact")
    (; states=(; Vmeas=vmeas0, Pmeas=pmeas0, xpiq=xpiq0, xpiv=xpiv0, Qv=qv0, Pord=pord0),
       algebraic=(; VT=vt0, Vsafe=vsafe0, sdip=sdip0, Iqv=iqv0, Qref=qref0, eQ=eq0, VpiQ=vpiq0, epiV=epiv0,
                    rPord=0.0, ILcap=ilcap0, Iqmax=iqmax0, Ipmax=ipmax0, Iqbase=iqbase0, Iqraw=iqraw_chk,
                    Iqcmd=iqcmd0_sys, Ipcmd=ipcmd0_sys),
       fixed=(; Qmin=qmin, Qmax=qmax, Vmin=vmin, Vmax=vmax, Pmin=pmin, Pmax=pmax, Imax=imax, Vref0=vref0, pfaref=pfaref0),
       signals=(; qext=qext0_port, pref=pref0_sys, pe=pe0s, qgen=qg0s))
end

####
#### REPCA plant control (RepcaImpl.hpp)
####
_repca_droop(e, dn, up) = e * (dn + (up - dn) * gk_sigmoid(e))

"""
    REPCA_GK

WECC REPC_A plant control. Inputs `IR_in`, `II_in`, `P_in`, `Q_in` (REGCA branch current and
power at the regulated bus, system base); outputs `QEXT_out`, `PEXT_out` (system base, to REECB
`qext` and `pref`). The terminal (zero current) supplies the regulated-bus voltage.

Source: `Controller_REPCA.md` (Model Derived Parameters, Model Equations, Appendix A droop;
Initialization), C++ `Controller/REPCA/RepcaImpl.hpp` (`setDerivedParameters`,
`evaluateInternalResidual`, `droop`, `initialize`, `invertClamp`, `invertDeadband`).
The PI rate is the C++ form q_fb·(Q^PI - clamp(x; Qmin, Qmax)) + antiwindup(x, q_int·e; Qmin,
Qmax) with (q_fb, q_int) = (Ki/Kp, 0) if Kp > 0 else (0, Ki) (same for the power PI), the
README's case distinction in branch-free form; the gains are set by `repca_params`. Tfltr, Tfv,
Tp, Tlag floored at 1 ms (Tft is not floored, as in GridKit). The references vref, qref, pref
(plant), freqref are not attached in the case (latched parameters, set by `repca_init`); the
frequency input `freq` is not attached either, so GridKit holds f = 1.0 (parameter `freq`).
Qmin/Qmax, Pmin/Pmax are widened by the initialization when the PI output lies outside.
WECC240 data: VcompFlag = RefFlag = false (reactive-power control with reactive droop
compensation), Freqflag = true, Ddn = Dup = 0, deadband ±1 on the reactive error.

Addition for the cascade trip (not part of GridKit): parameter `active` (default 1)
multiplies the seven state derivatives.
"""
@mtkmodel REPCA_GK begin
    @components begin
        terminal = Terminal()    # regulated-bus voltage (no current)
        IR_in = RealInput()      # branch current, real [pu, system base]
        II_in = RealInput()      # branch current, imaginary [pu, system base]
        P_in = RealInput()       # branch active power [pu, system base]
        Q_in = RealInput()       # branch reactive power [pu, system base]
        QEXT_out = RealOutput()  # reactive-power command [pu, system base]
        PEXT_out = RealOutput()  # active-power command [pu, system base]
    end
    @parameters begin
        Sbase, [bound_to = :systembase₊Sbase, description="System power base [MVA]"]
        mva, [description="REPCA component base [MVA]"]
        VcompFlag, [description="1 = line-drop compensation, 0 = reactive droop"]
        RefFlag, [description="1 = voltage control, 0 = reactive-power control"]
        Freqflag, [description="1 = active-power command enabled"]
        Tfltr, [description="voltage and reactive-power filter [s] (floored)"]
        Vfrz, [description="reactive PI freeze voltage"]
        Rc, [description="line-drop compensation impedance [pu, component base]"]
        Xc, [description="line-drop compensation impedance [pu, component base]"]
        Kc, [description="reactive droop gain"]
        dbdlow, [description="reactive-error deadband"]
        dbdupper, [description="reactive-error deadband"]
        emax, [description="reactive-error limits"]
        emin, [description="reactive-error limits"]
        Kp, [description="reactive PI proportional gain"]
        Qmax, [description="reactive PI limits [pu, component base] (initialization)"]
        Qmin, [description="reactive PI limits [pu, component base] (initialization)"]
        q_fb, [description="reactive PI rate gains (Ki/Kp, 0) or (0, Ki)"]
        q_int, [description="reactive PI rate gains (Ki/Kp, 0) or (0, Ki)"]
        Tft, [description="reactive lead time constant [s]"]
        Tfv, [description="reactive lag time constant [s] (floored)"]
        Tp, [description="active-power filter [s] (floored)"]
        fdbd1, [description="frequency-error deadband"]
        fdbd2, [description="frequency-error deadband"]
        Ddn, [description="frequency droop gains"]
        Dup, [description="frequency droop gains"]
        femax, [description="active-power error limits"]
        femin, [description="active-power error limits"]
        Kpg, [description="active-power PI proportional gain"]
        p_fb, [description="active-power PI rate gains (Kig/Kpg, 0) or (0, Kig)"]
        p_int, [description="active-power PI rate gains (Kig/Kpg, 0) or (0, Kig)"]
        Pmax, [description="active-power PI limits [pu, component base] (initialization)"]
        Pmin, [description="active-power PI limits [pu, component base] (initialization)"]
        Tlag, [description="active-power command lag [s] (floored)"]
        freq=1, [description="frequency input [pu, absolute] (not attached: 1.0)"]
        vref, [guess=1, description="voltage reference (latched, initialization)"]
        qref, [guess=0, description="reactive-power reference [pu, system base] (latched, initialization)"]
        pref_plant, [guess=0, description="plant active-power reference [pu, system base] (latched, initialization)"]
        freqref, [guess=1, description="frequency reference [pu] (latched, initialization)"]
        active=1, [description="1 = connected, 0 = tripped (our addition, not GridKit)"]
    end
    @variables begin
        Vmeas(t), [guess=1]
        Qmeas(t), [guess=0]
        xqpi(t), [guess=0]
        xqlag(t), [guess=0]
        Pmeas(t), [guess=0.5]
        xppi(t), [guess=0.5]
        Pref(t), [guess=0.5]
        V(t), [guess=1]
        Vldc(t), [guess=1]
        Vdroop(t), [guess=1]
        Vctrl(t), [guess=1]
        sfrz(t), [guess=1]
        eRQ(t), [guess=0]
        eRQdb(t), [guess=0]
        eRQlim(t), [guess=0]
        QPI(t), [guess=0]
        Qext(t), [guess=0, description="reactive-power command [pu, system base]"]
        ef(t), [guess=0]
        eP(t), [guess=0]
        ePlim(t), [guess=0]
        PPI(t), [guess=0.5]
        Pext(t), [guess=0, description="active-power command [pu, system base]"]
    end
    begin
        kbase = Sbase / mva
        vr = terminal.u_r
        vi = terminal.u_i
        ir = kbase * IR_in.u
        ii = kbase * II_in.u
        pp = kbase * P_in.u
        qq = kbase * Q_in.u
        qref_c = kbase * qref
        pref_in = kbase * pref_plant
        vldc_r = vr - Rc * ir + Xc * ii
        vldc_i = vi - Rc * ii - Xc * ir
        pfreq = _repca_droop(ef, Ddn, Dup)
        q_pi_rate = q_fb * (QPI - GKMath.sclamp(xqpi, Qmin, Qmax)) + gk_antiwindup(xqpi, q_int * eRQlim, Qmin, Qmax)
        p_pi_rate = p_fb * (PPI - GKMath.sclamp(xppi, Pmin, Pmax)) + gk_antiwindup(xppi, p_int * ePlim, Pmin, Pmax)
    end
    @equations begin
        Dt(Vmeas) ~ active * (Vctrl - Vmeas) / Tfltr
        Dt(Qmeas) ~ active * (qq - Qmeas) / Tfltr
        Dt(xqpi) ~ active * sfrz * q_pi_rate
        Dt(xqlag) ~ active * (QPI - xqlag) / Tfv
        Dt(Pmeas) ~ active * (pp - Pmeas) / Tp
        Dt(xppi) ~ active * p_pi_rate
        Dt(Pref) ~ active * (PPI - Pref) / Tlag
        V ~ sqrt(vr^2 + vi^2 + EPS_MAG^2)
        Vldc ~ sqrt(vldc_r^2 + vldc_i^2 + EPS_MAG^2)
        Vdroop ~ V + Kc * qq
        Vctrl ~ VcompFlag * Vldc + (1 - VcompFlag) * Vdroop
        sfrz ~ gk_above(V, Vfrz)
        eRQ ~ RefFlag * (vref - Vmeas) + (1 - RefFlag) * (qref_c - Qmeas)
        eRQdb ~ GKMath.deadband2(eRQ, dbdlow, dbdupper)
        eRQlim ~ GKMath.sclamp(eRQdb, emin, emax)
        QPI ~ GKMath.sclamp(Kp * eRQlim + xqpi, Qmin, Qmax)
        Qext ~ (xqlag + (Tft / Tfv) * (QPI - xqlag)) / kbase
        ef ~ GKMath.deadband2(freqref - freq, fdbd1, fdbd2)
        eP ~ pref_in - Pmeas + pfreq
        ePlim ~ GKMath.sclamp(eP, femin, femax)
        PPI ~ GKMath.sclamp(Kpg * ePlim + xppi, Pmin, Pmax)
        Pext ~ Freqflag * Pref / kbase
        terminal.i_r ~ 0
        terminal.i_i ~ 0
        QEXT_out.u ~ Qext
        PEXT_out.u ~ Pext
    end
end

"""
MTK parameters of `REPCA_GK` from the JSON `params` dict (defaults of `Repca.hpp`). The limits
are the configured ones; `repca_init` returns the adjusted ones (`fixed`) and the latched
references (`setpoints`).
"""
function repca_params(p)
    g(k, d) = _gkget(p, k, d)
    b(k, d) = Float64(get(p, k, d))
    Kp = g("Kp", 10.0); Ki = g("Ki", 10.0); Kpg = g("Kpg", 10.0); Kig = g("Kig", 10.0)
    Dict(:mva => g("mva", 100.0), :VcompFlag => b("VcompFlag", true), :RefFlag => b("RefFlag", true),
         :Freqflag => b("Freqflag", false), :Tfltr => _floorT(g("Tfltr", 0.05)), :Vfrz => g("Vfrz", 0.7),
         :Rc => g("Rc", 0.0), :Xc => g("Xc", 0.0), :Kc => g("Kc", 1.0), :dbdlow => g("dbdlow", 0.0),
         :dbdupper => g("dbdupper", 0.0), :emax => g("emax", 1.0), :emin => g("emin", -1.0), :Kp => Kp,
         :Qmax => g("Qmax", 1.0), :Qmin => g("Qmin", -1.0),
         :q_fb => Kp > 0 ? Ki / Kp : 0.0, :q_int => Kp > 0 ? 0.0 : Ki,
         :Tft => g("Tft", 0.0), :Tfv => _floorT(g("Tfv", 3.0)), :Tp => _floorT(g("Tp", 0.0)),
         :fdbd1 => g("fdbd1", 0.0), :fdbd2 => g("fdbd2", 0.0), :Ddn => g("Ddn", 20.0), :Dup => g("Dup", 0.0),
         :femax => g("femax", 1.0), :femin => g("femin", -1.0), :Kpg => Kpg,
         :p_fb => Kpg > 0 ? Kig / Kpg : 0.0, :p_int => Kpg > 0 ? 0.0 : Kig,
         :Pmax => g("Pmax", 2.0), :Pmin => g("Pmin", 0.0), :Tlag => _floorT(g("Tlag", 3.0)))
end

const REPCA_TOL = 1e-12          # Repca INITIALIZATION_TOLERANCE
const REPCA_LIMIT_OFFSET = 0.1   # Repca INITIALIZATION_LIMIT_OFFSET
# RepcaImpl.hpp invertClamp
function _repca_iclamp(output, lower, upper)
    (isfinite(output) && lower <= upper && lower <= output <= upper) || return nothing
    upper - lower <= REPCA_TOL && return lower
    dl = output - lower; du = upper - output
    dl <= REPCA_TOL && return lower - REPCA_LIMIT_OFFSET
    du <= REPCA_TOL && return upper + REPCA_LIMIT_OFFSET
    a = GK_MU * dl; bb = GK_MU * du
    x = lower + (a + GKMath.log1mexp(a) - GKMath.log1mexp(bb)) / GK_MU
    isfinite(x) ? x : nothing
end
# RepcaImpl.hpp invertDeadband
function _repca_ideadband(output, lower, upper)
    lower <= upper || return nothing
    mid = lower / 2 + upper / 2
    abs(output) <= REPCA_TOL && return mid
    lo_in = mid; hi_in = mid
    output < 0 ? (lo_in = lower + output) : (hi_in = upper + output)
    lo_out = GKMath.deadband2(lo_in, lower, upper); hi_out = GKMath.deadband2(hi_in, lower, upper)
    (lo_out - output > REPCA_TOL || output - hi_out > REPCA_TOL) && return nothing
    for _ in 1:128
        m = lo_in + (hi_in - lo_in) / 2
        GKMath.deadband2(m, lower, upper) < output ? (lo_in = m) : (hi_in = m)
    end
    r = lo_in + (hi_in - lo_in) / 2
    abs(GKMath.deadband2(r, lower, upper) - output) <= REPCA_TOL ? r : nothing
end

"""
    repca_init(p, vr, vi, ir_sys, ii_sys, p_sys, q_sys, qext0_sys, pext0_sys; freq=1.0, Sbase=100.0)
        -> (; states, algebraic, setpoints, fixed)

Closed-form steady state of `REPCA_GK` (`Controller_REPCA.md`, Initialization; C++
`Repca::initialize`). Inputs: regulated-bus voltage, REGCA branch current and power (system
base), and the commands REECB resolved (`reecb_init(...).signals.qext/.pref`). `setpoints` are
the latched references, `fixed` the (possibly widened) PI limits.
"""
function repca_init(p, vr, vi, ir_sys, ii_sys, p_sys, q_sys, qext0_sys, pext0_sys; freq=1.0, Sbase=100.0)
    P = repca_params(p)
    kb = Sbase / P[:mva]
    Freqflag = P[:Freqflag] == 1; RefFlag = P[:RefFlag] == 1
    qext0 = kb * qext0_sys; pext0 = kb * pext0_sys
    ir = kb * ir_sys; ii = kb * ii_sys; pc = kb * p_sys; qc = kb * q_sys
    vldc_r = vr - P[:Rc] * ir + P[:Xc] * ii
    vldc_i = vi - P[:Rc] * ii - P[:Xc] * ir
    v0 = sqrt(vr^2 + vi^2)
    vldc0 = sqrt(vldc_r^2 + vldc_i^2)
    vdroop0 = v0 + P[:Kc] * qc
    vctrl0 = P[:VcompFlag] * vldc0 + (1 - P[:VcompFlag]) * vdroop0
    vmeas0 = vctrl0; qmeas0 = qc; pmeas0 = pc
    sfrz0 = gk_above(v0, P[:Vfrz])
    erqdb0 = _repca_iclamp(0.0, P[:emin], P[:emax])
    isnothing(erqdb0) && error("REPCA: reactive error blocks have no finite steady input")
    erq0 = _repca_ideadband(erqdb0, P[:dbdlow], P[:dbdupper])
    isnothing(erq0) && error("REPCA: reactive error blocks have no finite steady input")
    qpi0 = qext0; xqlag0 = qpi0
    qmin = min(P[:Qmin], qpi0); qmax = max(P[:Qmax], qpi0)
    qin0 = _repca_iclamp(qpi0, qmin, qmax)
    isnothing(qin0) && error("REPCA: reactive-power PI limiter has no finite steady input")
    xqpi0 = qin0 - P[:Kp] * 0.0
    fe0 = _repca_ideadband(0.0, P[:fdbd1], P[:fdbd2])
    ep0 = _repca_iclamp(0.0, P[:femin], P[:femax])
    (isnothing(fe0) || isnothing(ep0)) && error("REPCA: active error blocks have no finite steady input")
    pfreq0 = _repca_droop(0.0, P[:Ddn], P[:Dup])
    pref0 = Freqflag ? pext0 : pmeas0
    ppi0 = pref0
    pmin = min(P[:Pmin], ppi0); pmax = max(P[:Pmax], ppi0)
    pin0 = _repca_iclamp(ppi0, pmin, pmax)
    isnothing(pin0) && error("REPCA: active-power PI limiter has no finite steady input")
    xppi0 = pin0 - P[:Kpg] * 0.0
    pext_out0 = Freqflag ? pext0_sys : 0.0
    freqref0 = freq + fe0
    vref0 = vmeas0 + (RefFlag ? erq0 : 0.0)
    qref0_sys = RefFlag ? q_sys : (qmeas0 + erq0) / kb
    pref_plant0 = p_sys + (ep0 - pfreq0) / kb
    (; states=(; Vmeas=vmeas0, Qmeas=qmeas0, xqpi=xqpi0, xqlag=xqlag0, Pmeas=pmeas0, xppi=xppi0, Pref=pref0),
       algebraic=(; V=v0, Vldc=vldc0, Vdroop=vdroop0, Vctrl=vctrl0, sfrz=sfrz0, eRQ=erq0, eRQdb=erqdb0,
                    eRQlim=0.0, QPI=qpi0, Qext=qext0_sys, ef=0.0, eP=ep0, ePlim=0.0, PPI=ppi0, Pext=pext_out0),
       setpoints=(; vref=vref0, qref=qref0_sys, pref_plant=pref_plant0, freqref=freqref0, freq),
       fixed=(; Qmin=qmin, Qmax=qmax, Pmin=pmin, Pmax=pmax))
end

####
#### Renewable unit: REGCA + REECB + REPCA wired as in the WECC240 case
####
"""
    renewable_unit(; name)

One renewable (inverter-based) unit of the WECC240 case as an injector with a `terminal`:
`regca` (REGCA_GK), `reecb` (REECB_GK), `repca` (REPCA_GK), connected exactly as the case's
signal ports connect them (every unit, e.g. `1032_S_*`):
    reecb.ipcmd, reecb.iqcmd        → regca.ipcmd, regca.iqcmd
    regca.pbranch                   → reecb.pe, repca.p
    regca.qbranch                   → reecb.qgen, repca.q
    regca.ir, regca.ii              → repca.ir, repca.ii
    repca.qext, repca.pext          → reecb.qext, reecb.pref
All three have the unit's bus as `bus` (REPCA regulates its own terminal bus; the "branch"
quantities are the converter's own current and power; REPCA's `freq` is not attached, so
GridKit holds f = 1.0). Only REGCA injects current.

Parameter `active` of the unit (default 1; our addition for the cascade trip, not GridKit)
is bound to `regca₊active`, `reecb₊active`, `repca₊active`: `active = 0` gives exactly zero
terminal current and freezes all controller states. Set the block parameters as
`regca₊<p>`, `reecb₊<p>`, `repca₊<p>` (`regca_params`, `reecb_params`, `repca_params`) and the
initial values from `renewable_init`.
"""
function renewable_unit(; name)
    @parameters active = 1.0 [description = "1 = connected, 0 = tripped (our addition, not GridKit)"]
    @named terminal = Terminal()
    # passing the unit parameter makes regca₊active etc. bindings (observables) of `active`
    @named regca = REGCA_GK(; active)
    @named reecb = REECB_GK(; active)
    @named repca = REPCA_GK(; active)
    eqs = [connect(terminal, regca.terminal, reecb.terminal, repca.terminal),
           connect(reecb.IPCMD_out, regca.IPCMD_in),
           connect(reecb.IQCMD_out, regca.IQCMD_in),
           connect(regca.PBR_out, reecb.PE_in, repca.P_in),
           connect(regca.QBR_out, reecb.QGEN_in, repca.Q_in),
           connect(regca.IR_out, repca.IR_in),
           connect(regca.II_out, repca.II_in),
           connect(repca.QEXT_out, reecb.QEXT_in),
           connect(repca.PEXT_out, reecb.PREF_in)]
    System(eqs, t, Num[], [active]; systems=[terminal, regca, reecb, repca], name)
end

"""
    renewable_params(p_regca, p_reecb, p_repca) -> Dict{Symbol,Float64}

MTK parameters of `renewable_unit` (names relative to the unit, e.g. `:regca₊mva`) from the
three JSON `params` dicts. Override with `renewable_init(...).fixed` (adjusted limits).
"""
function renewable_params(p_regca, p_reecb, p_repca)
    d = Dict{Symbol,Float64}()
    for (pre, pp) in (("regca", regca_params(p_regca)), ("reecb", reecb_params(p_reecb)), ("repca", repca_params(p_repca)))
        for (k, v) in pp
            d[Symbol(pre, "₊", k)] = v
        end
    end
    d
end

"""
    renewable_init(p_regca, p_reecb, p_repca, vr, vi, p0, q0; Sbase=100.0)
        -> (; states, algebraic, fixed, current)

Closed-form steady state of `renewable_unit` at terminal voltage vr + j vi delivering
p0 + j q0 (system base), in GridKit's order: REGCA (from p0, q0; publishes Ipcmd, Iqcmd),
REECB (reads its commands and the REGCA feedbacks P_br, Q_br; publishes qext, pref), REPCA
(reads the REGCA branch quantities and the commands REECB published). Returns Dicts keyed
by the unit-relative names (`:regca₊IP`, ...): `states` (differential states, use as
guesses or initial values), `algebraic`, `fixed` (parameters resolved by the initialization:
adjusted limits, Vref0, latched references; set as defaults), and the terminal current.
"""
function renewable_init(p_regca, p_reecb, p_repca, vr, vi, p0, q0; Sbase=100.0)
    g = regca_init(p_regca, vr, vi, p0, q0; Sbase)
    e = reecb_init(p_reecb, vr, vi, g.signals.ipcmd, g.signals.iqcmd; pe0_sys=g.signals.pbr, qgen0_sys=g.signals.qbr, Sbase)
    r = repca_init(p_repca, vr, vi, g.signals.ir, g.signals.ii, g.signals.pbr, g.signals.qbr,
                   e.signals.qext, e.signals.pref; Sbase)
    pre(prefix, nt) = Dict(Symbol(prefix, "₊", k) => Float64(v) for (k, v) in pairs(nt))
    states = merge(pre("regca", g.states), pre("reecb", e.states), pre("repca", r.states))
    algebraic = merge(pre("regca", g.algebraic), pre("reecb", e.algebraic), pre("repca", r.algebraic))
    fixed = merge(pre("reecb", e.fixed), pre("repca", r.fixed), pre("repca", r.setpoints))
    (; states, algebraic, fixed, current=complex(g.signals.ir, g.signals.ii), parts=(; regca=g, reecb=e, repca=r))
end
