# GridKit-equivalent dynamic component models for PowerDynamics.jl 5 / NetworkDynamics 1.3.
#
# The equations are transcribed one-to-one from the C++ sources of ORNL GridKit (PhasorDynamics),
# commit 1e754cd, https://github.com/ORNL/GridKit/tree/1e754cd33be9be00b9e742bc26fe6af72e0be57e,
# folder GridKit/Model/PhasorDynamics/:
#   GENROU   SynchronousMachine/GENROU/GenrouImpl.hpp
#   TGOV1    Governor/Tgov1/Tgov1Impl.hpp
#   Bus fault Bus/BusImpl.hpp (setFault)
#   smooth switching functions CommonMath.hpp
# The other units (SEXS-PTI exciter, GAST-PTI, HYGOV, IEEEST, REGC_A, REEC_B, REPC_A) are in units.jl.
# Conventions (PowerDynamics): `Terminal` currents are injections *into* the bus,
# machine internals in machine base, terminal quantities in system base.
# ω is the per-unit speed *deviation*, δ in rad.

using PowerDynamics
using PowerDynamics: Terminal
using PowerDynamics.Library
using ModelingToolkitBase: ModelingToolkitBase, @named, t_nounits as t, D_nounits as Dt,
                           @variables, @parameters, Num, System, Equation, connect
using ModelingToolkitStandardLibrary.Blocks: RealInput, RealOutput
using SciCompDSL: @mtkmodel

####
#### GridKit CommonMath (smooth switching, MU = 240)
####
const GK_MU = 240.0
gk_sigmoid(x) = 0.5 * (1 + tanh(0.5 * GK_MU * x))
gk_qramp(x) = x^2 * gk_sigmoid(x)                      # smooth max(x,0)^2
gk_above(x, lo) = gk_sigmoid(x - lo)
gk_below(x, hi) = gk_sigmoid(hi - x)
function gk_indicator(x, f, lo, hi)
    a = gk_above(x, lo)
    b = gk_below(x, hi)
    a * b + (1 - b) * gk_sigmoid(-f) + (1 - a) * gk_sigmoid(f)
end
# non-windup limited derivative: passes f inside [lo,hi] and when f points back inside
gk_antiwindup(x, f, lo, hi) = gk_indicator(x, f, lo, hi) * f

"""
    gk_saturation(S10, S12) -> (SA, SB)

GridKit `Genrou::setDerivedParams` saturation constants; ksat = SB*qramp(psipp - SA).
"""
function gk_saturation(S10, S12)
    S12 == 0 && return (0.0, 0.0)
    s = sqrt(S10 / S12)
    SA = (1.2 * s + 1) / (s + 1)
    SB = (1.2 * s - 1) / (s - 1)
    if SB < SA
        SA = SB
    end
    SB = S12 / (SA - 1.2)^2
    return (SA, SB)
end

# Regularization of magnitudes sqrt(x² + y² + EPS_MAG²): the derivative of sqrt(x²+y²) is
# NaN at the origin, which happens when an island collapses to V = 0 during a cascade.
# At |V| ≈ 1 the perturbation is EPS_MAG²/2 = 5e-13.
const EPS_MAG = 1e-6

####
#### GENROU (GridKit variant: (1+ω) factor on the subtransient EMF, qramp saturation)
####
@mtkmodel GENROU_GK begin
    @components begin
        terminal = Terminal()
        PMECH_in = RealInput()   # mechanical power, machine base
        EFD_in = RealInput()     # field voltage
        SPEED_out = RealOutput() # speed deviation [pu]
        ETERM_out = RealOutput() # terminal voltage magnitude [pu]
    end
    @parameters begin
        Sbase, [bound_to = :systembase₊Sbase, description="System power base [MVA]"]
        ωbase, [bound_to = :systembase₊ωbase, description="System frequency base [rad/s]"]
        ωframe, [bound_to = :systembase₊ωframe, description="Global dq frame speed [pu]"]
        M_b, [description="Machine base power [MVA]"]
        H, [description="Inertia constant [s]"]
        D=0, [description="Damping [pu]"]
        Ra=0, [description="Armature resistance [pu]"]
        Tdop, [description="d-axis transient open-circuit time constant [s]"]
        Tdopp, [description="d-axis subtransient open-circuit time constant [s]"]
        Tqop, [description="q-axis transient open-circuit time constant [s]"]
        Tqopp, [description="q-axis subtransient open-circuit time constant [s]"]
        Xd, [description="d-axis synchronous reactance [pu]"]
        Xdp, [description="d-axis transient reactance [pu]"]
        Xdpp, [description="d-axis subtransient reactance [pu]"]
        Xq, [description="q-axis synchronous reactance [pu]"]
        Xqp, [description="q-axis transient reactance [pu]"]
        Xqpp, [description="q-axis subtransient reactance [pu]"]
        Xl, [description="leakage reactance [pu]"]
        SA=0, [description="GridKit saturation threshold"]
        SB=0, [description="GridKit saturation gain"]
        active=1, [description="1 = connected, 0 = tripped (rotor frozen, no current)"]
        ωmax=1e3, [description="trip threshold on |ω| [pu] (used only in the failure callback)"]
        CoB = M_b/Sbase, [description="base conversion factor M_b/Sbase"]
    end
    @variables begin
        δ(t), [guess=0, description="rotor angle [rad]"]
        ω(t), [guess=0, description="speed deviation [pu]"]
        Eqp(t), [guess=1, description="q-axis transient EMF [pu]"]
        psidp(t), [guess=1, description="d-axis transient flux [pu]"]
        psiqp(t), [guess=0, description="q-axis transient flux [pu]"]
        Edp(t), [guess=0, description="d-axis transient EMF [pu]"]
        psiqpp(t), [guess=0, description="q-axis subtransient flux [pu]"]
        psidpp(t), [guess=1, description="d-axis subtransient flux [pu]"]
        psipp(t), [guess=1, description="subtransient flux magnitude [pu]"]
        ksat(t), [guess=0, description="saturation factor"]
        vd(t), [guess=0, description="d-axis subtransient voltage [pu]"]
        vq(t), [guess=1, description="q-axis subtransient voltage [pu]"]
        telec(t), [guess=0.5, description="electrical torque [pu, machine base]"]
        id(t), [guess=0, description="d-axis current [pu, machine base]"]
        iq(t), [guess=0.5, description="q-axis current [pu, machine base]"]
        ir(t), [guess=0, description="real terminal current [pu, machine base]"]
        ii(t), [guess=0, description="imag terminal current [pu, machine base]"]
        P(t), [guess=0.1, description="active power injection [pu, system base]"]
        Q(t), [guess=0, description="reactive power injection [pu, system base]"]
        pmech(t), [guess=0.5, description="mechanical power [pu, machine base]"]
        efd(t), [guess=1, description="field voltage [pu]"]
    end
    begin
        Xd1 = Xd - Xdp
        Xd2 = Xdp - Xl
        Xd3 = (Xdp - Xdpp) / Xd2^2
        Xd4 = (Xdp - Xdpp) / Xd2
        Xd5 = (Xdpp - Xl) / Xd2
        Xq1 = Xq - Xqp
        Xq2 = Xqp - Xl
        Xq3 = (Xqp - Xqpp) / Xq2^2
        Xq4 = (Xqp - Xqpp) / Xq2
        Xq5 = (Xqpp - Xl) / Xq2
        Xqd = (Xq - Xl) / (Xd - Xl)
        G = Ra / (Ra^2 + Xqpp^2)
        B = -Xqpp / (Ra^2 + Xqpp^2)
        vr = terminal.u_r
        vi = terminal.u_i
    end
    @equations begin
        pmech ~ PMECH_in.u
        efd ~ EFD_in.u
        # differential equations (GenrouImpl.hpp evaluateInternalResidual)
        Dt(δ) ~ active * ωbase * (ω - (ωframe - 1))
        Dt(ω) ~ active * ((pmech - D * ω) / (1 + ω) - telec) / (2 * H)
        Dt(Eqp) ~ (efd - (Eqp + Xd1 * (id + Xd3 * (Eqp - psidp - Xd2 * id)) + psidpp * ksat)) / Tdop
        Dt(psidp) ~ (Eqp - psidp - Xd2 * id) / Tdopp
        Dt(psiqp) ~ (Edp - psiqp + Xq2 * iq) / Tqopp
        Dt(Edp) ~ (-Edp + Xqd * psiqpp * ksat + Xq1 * (iq - Xq3 * (Edp + iq * Xq2 - psiqp))) / Tqop
        # algebraic
        psiqpp ~ -psiqp * Xq4 - Edp * Xq5
        psidpp ~ psidp * Xd4 + Eqp * Xd5
        psipp ~ sqrt(psidpp^2 + psiqpp^2 + EPS_MAG^2)   # regularized: finite derivative at 0
        ksat ~ SB * gk_qramp(psipp - SA)
        vd ~ -psiqpp * (1 + ω)
        vq ~ psidpp * (1 + ω)
        telec ~ (psidpp - id * Xdpp) * iq - (psiqpp - iq * Xdpp) * id
        id ~ ir * sin(δ) - ii * cos(δ)
        iq ~ ir * cos(δ) + ii * sin(δ)
        ir ~ active * (G * (sin(δ) * vd + cos(δ) * vq - vr) - B * (-cos(δ) * vd + sin(δ) * vq - vi))
        ii ~ active * (B * (sin(δ) * vd + cos(δ) * vq - vr) + G * (-cos(δ) * vd + sin(δ) * vq - vi))
        # terminal (system base)
        terminal.i_r ~ CoB * ir
        terminal.i_i ~ CoB * ii
        P ~ terminal.u_r * terminal.i_r + terminal.u_i * terminal.i_i
        Q ~ terminal.u_i * terminal.i_r - terminal.u_r * terminal.i_i
        SPEED_out.u ~ ω
        ETERM_out.u ~ sqrt(vr^2 + vi^2 + EPS_MAG^2)    # regularized: finite derivative at V = 0
    end
end

####
#### TGOV1 governor (Tgov1Impl.hpp). Output in machine base: GridKit converts the
#### pmech signal with Trate (governor) and mva (machine); the conversions cancel where
#### Trate == mva (see the governor glue in unit_glue.jl).
####
@mtkmodel TGOV1_GK begin
    @components begin
        SPEED_in = RealInput()    # speed deviation [pu]
        PMECH_out = RealOutput()  # mechanical power [pu, machine base]
    end
    @parameters begin
        R, [description="droop"]
        T1, [description="governor time constant [s]"]
        T2, [description="turbine lead time constant [s]"]
        T3, [description="turbine lag time constant [s]"]
        Pvmax, [description="max valve position"]
        Pvmin, [description="min valve position"]
        Dturb=0, [description="turbine damping (GridKit Dt)"]
        pref, [guess=1, description="governor reference (fixed by initialization)"]
    end
    @variables begin
        pv(t), [guess=0.5, description="valve position"]
        pturb(t), [guess=0.5, description="turbine power"]
        pv_dot(t), [guess=0, description="valve rate"]
        pmech(t), [guess=0.5, description="mechanical power [pu, machine base]"]
    end
    @equations begin
        pv_dot ~ gk_antiwindup(pv, -pv + (pref - SPEED_in.u) / R, Pvmin, Pvmax) / T1
        Dt(pv) ~ pv_dot
        Dt(pturb) ~ -(pturb - pv - T2 * pv_dot) / T3
        pmech ~ pturb - Dturb * SPEED_in.u
        PMECH_out.u ~ pmech
    end
end

####
#### Switchable shunt-to-ground fault (BusImpl.hpp setFault):
#### bus residual Σ injections − (g + jb)·V = 0, with g = R/(R²+X²), b = −X/(R²+X²)
####
@mtkmodel FaultShunt begin
    @components begin
        terminal = Terminal()
    end
    @parameters begin
        g=0, [description="fault conductance to ground [pu]"]
        b=0, [description="fault susceptance to ground [pu] (= -X/(R²+X²))"]
        enable=0, [description="1 while the fault is applied"]
    end
    @equations begin
        terminal.i_r ~ -enable * (g * terminal.u_r - b * terminal.u_i)
        terminal.i_i ~ -enable * (b * terminal.u_r + g * terminal.u_i)
    end
end

####
#### Constant-impedance load (GridKit LoadZIP with alphaI = alphaP = 0):
#### injection i = -(G - jB)·V with G = Pnom/Vnom², B = Qnom/Vnom².
#### Linear in V (no sqrt), so the Jacobian stays finite when an island collapses to V = 0
#### (PowerDynamics' ZIPLoad formulation produces NaN derivatives there).
####
@mtkmodel ZLoad begin
    @components begin
        terminal = Terminal()
    end
    @parameters begin
        G, [description="load conductance [pu] = Pnom/Vnom²"]
        B, [description="load susceptance [pu] = Qnom/Vnom² (inductive load: B > 0)"]
        active=1, [description="1 = connected, 0 = disconnected (load of a dead island; our addition)"]
    end
    @variables begin
        P(t), [description="active power injection [pu] (negative for a load)"]
        Q(t), [description="reactive power injection [pu] (negative for an inductive load)"]
    end
    @equations begin
        terminal.i_r ~ -active * (G * terminal.u_r + B * terminal.u_i)
        terminal.i_i ~ -active * (G * terminal.u_i - B * terminal.u_r)
        P ~ terminal.u_r * terminal.i_r + terminal.u_i * terminal.i_i
        Q ~ terminal.u_i * terminal.i_r - terminal.u_r * terminal.i_i
    end
end

####
#### One circuit of a branch: GridKit `Branch` (GridKit model documentation
#### Branch.md at commit 1e754cd, "Model Derived Parameters" and "External
#### Equations"): I = u·Y·V with the 2×2 admittance matrix Y of the π model with off-nominal
#### tap and phase on the bus-1 side, currents entering the buses. Y is computed in Julia by
#### `circuit_Y` (case.jl) and given here as parameters, already oriented to the edge
#### (src, dst). Several circuits of one bus pair form one edge: `MTKLine(c1, c2, ...)`
#### (PowerDynamics) adds their currents. `active` is GridKit's service status u.
####
@mtkmodel CircuitY begin
    @parameters begin
        Y11r=0, [description="Re Y_src,src [pu]"]
        Y11i=0, [description="Im Y_src,src [pu]"]
        Y12r=0, [description="Re Y_src,dst [pu]"]
        Y12i=0, [description="Im Y_src,dst [pu]"]
        Y21r=0, [description="Re Y_dst,src [pu]"]
        Y21i=0, [description="Im Y_dst,src [pu]"]
        Y22r=0, [description="Re Y_dst,dst [pu]"]
        Y22i=0, [description="Im Y_dst,dst [pu]"]
        active=1, [description="1 = in service, 0 = open (GridKit service status u)"]
    end
    @components begin
        src = Terminal()
        dst = Terminal()
    end
    @equations begin
        src.i_r ~ active * (Y11r * src.u_r - Y11i * src.u_i + Y12r * dst.u_r - Y12i * dst.u_i)
        src.i_i ~ active * (Y11i * src.u_r + Y11r * src.u_i + Y12i * dst.u_r + Y12r * dst.u_i)
        dst.i_r ~ active * (Y21r * src.u_r - Y21i * src.u_i + Y22r * dst.u_r - Y22i * dst.u_i)
        dst.i_i ~ active * (Y21i * src.u_r + Y21r * src.u_i + Y22i * dst.u_r + Y22r * dst.u_i)
    end
end

####
#### Regularizing shunt conductance (tiny, e.g. 1e-6 pu): makes the Kirchhoff equations of
#### a bus without any active injector or line non-singular (dead island → V = 0).
####
@mtkmodel RegShunt begin
    @components begin
        terminal = Terminal()
    end
    @parameters begin
        G=0, [description="shunt conductance to ground [pu]"]
    end
    @equations begin
        terminal.i_r ~ -G * terminal.u_r
        terminal.i_i ~ -G * terminal.u_i
    end
end

"""
    fault_admittance(R, X) -> (g, b)
"""
function fault_admittance(R, X)
    d = R^2 + X^2
    return (R / d, -X / d)
end
