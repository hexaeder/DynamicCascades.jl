# Protection and failure rules of the WECC 240 cascade model (network level).
#
# Sources (page numbers as printed):
#   C37.113  IEEE Std C37.113-2025, Guide for Protective Relay Applications to Transmission Lines,
#            https://standards.ieee.org/ieee/C37.113/10433/
#   C37.91   IEEE Std C37.91-2021, Guide for Protecting Power Transformers
#   C37.102  IEEE Std C37.102-2023, Guide for AC Generator Protection,
#            https://standards.ieee.org/ieee/C37.102/7035/
#   PRC-023  NERC PRC-023-6, https://www.nerc.com/globalassets/standards/reliability-standards/prc/prc-023-6.pdf,
#            with NERC's implementation guidance (2017), https://www.nerc.com/pa/comp/guidance/EROEndorsedImplementationGuidance/PRC-023-4%20R1%20Determination%20of%20Practical%20Transmission%20Relaying%20Loadability%20Settings.pdf
#   NERC2005 NERC SPCTF, Increase Line Loadability by Enabling Load Encroachment Functions of Digital
#            Relays (2005), https://web.archive.org/web/20130526122456/http://www.nerc.com/docs/pc/spctf/Load%20Encroachment%20Final%2012-7-05.pdf
#   PRC-024  NERC PRC-024-4, https://www.nerc.com/globalassets/standards/reliability-standards/prc/prc-024-4.pdf
#   PRC-029  NERC PRC-029-1, https://www.nerc.com/globalassets/standards/reliability-standards/prc/prc-029-1.pdf
#   Machowski et al., Power System Dynamics, 3rd ed., Wiley 2020, Tables 9.1 and 9.2, pp. 366-367,
#            https://www.wiley.com/en-us/Power+System+Dynamics%3A+Stability+and+Control%2C+3rd+Edition-p-9781119526346
#
#  1. Lines: three-zone mho distance relays at both ends of every circuit (C37.113 Sec. 6.2.4.2,
#     pp. 78-80, Fig. 42): zone 1 80 % of the circuit impedance, no delay; zone 2 120 %, 0.5 s;
#     zone 3 125 % of the line plus the longest line leaving the remote station, 1.0 s (margin as
#     in NERC2005, p. 3); breaker 0.05 s (C37.113 p. 55). Current supervision Imin = 0.1 pu
#     (numerical guard). Loadability (PRC-023 R1): zones 1 and 2 by criterion 12 (maximum torque
#     angle 90°); zone 3 by criterion 3 with a cone-type load blinder (C37.113 Sec. 6.7.2.2,
#     p. 113): blocked where |Z_app| > Z_L = 0.85 X / (1.15 sqrt 2) and within 45° of the resistive
#     axis (NERC2005, p. 2). Transformers carry no relay: their primary protection is differential
#     and acts on internal faults only (C37.91 Sec. 7.7.1, p. 65).
#  2. Machines, frequency: a machine trips when its rotor speed deviation leaves ± f_b
#     (frequency-threshold trip, Machowski Tables 9.1, 9.2).
#  3. Machines, voltage: no undervoltage trip (C37.102 Sec. 4.5.8.3, p. 102: undervoltage relays
#     alarm). Overvoltage: 1.35 pu instantly at the terminal bus (C37.102 Sec. 4.5.7.2, p. 102),
#     and the PRC-024 high-voltage boundary at the high side of the step-up transformer (PRC-024
#     Table 5, p. 16: >= 1.20 pu at once, >= 1.175 pu for 0.2 s, >= 1.15 pu for 0.5 s, >= 1.10 pu
#     for 1.0 s), with definite-time timers that reset below the threshold. Voltage base: each
#     plant's high-side voltage at the summer peak (PRC-024 Attachment 2 note 1, p. 17).
#  4. Renewable units, voltage (PRC-029 Attachment 1, Tables 1 and 2, notes 4 to 9): at the high
#     side of the main power transformer, trip when the time below a threshold, added up over the
#     last 10 s, exceeds the ride-through time, above 1.20 pu, or after more than four excursions
#     out of the continuous operation region within 10 s. Voltage base as in item 3.
#  5. Grid-following renewable units, frequency: trip when the frequency at the high side of the
#     main power transformer, measured over 6 cycles (PRC-029 Attachment 2 notes 1 to 3, p. 14:
#     typically 3 to 6 cycles), leaves 60 Hz ± f_b. Judged at every accepted step. A trip within
#     6 cycles after a line opening has the cause `fb_window_event`.
#  6. Islands: an island without a connected synchronous machine or grid-forming unit is
#     de-energized: its renewable units trip and its loads are disconnected (REGC_A is a
#     current-source model, WECC REMWG 2024, item 1a,
#     https://www.wecc.org/sites/default/files/documents/meeting/2024/Summary%20of%202nd%20Generation%20Generic%20RES%20Models%20%20Rev5.pdf).
#  7. Grid-forming units (REGFM_A1, gfm.jl): trip when the droop frequency deviation Δω (Fig. 3a
#     of PNNL-35110) leaves ± f_b, and at the voltage limits of item 4.
#  8. F counts every element a rule switches off, once: circuits opened by their relays, machines,
#     renewable and grid-forming units (cascade.jl, `_count`). Lines of a dead island and loads do
#     not count. CAUSE_LOG holds the cause of every failure, LINE_LOG the relay zone and the angle
#     across the circuit at every line trip.

using SymbolicIndexingInterface: SymbolicIndexingInterface as SII
using SciMLBase: SciMLBase, DiscreteCallback, VectorContinuousCallback, CallbackSet, terminate!
using Graphs: SimpleGraph, add_edge!, connected_components

const FAILURE_LOG = Tuple{Float64,Symbol,Int}[]    # (t, :circuit k | :machine j | :ibr j | :gfm g (f_b) | :gfm_prc g | :load bus, index)
const RELAY_LOG = Tuple{Float64,Int,Symbol}[]      # (t, circuit k, cause)
const VERBOSE_CB = Ref(false)

const LINE_RELAY = (; k1=0.8, k2=1.2, k3=1.25, T1=0.0, T2=0.5, T3=1.0, Tbrk=0.05, Imin=0.1)   # header item 1
const BLINDER_HALFANGLE = deg2rad(45.0)
const PRC029_LOW_OTHER = ((0.90, 6.00), (0.70, 3.00), (0.50, 1.20), (0.25, 0.32), (0.10, 0.32))
const PRC029_LOW_WIND = ((0.90, 3.00), (0.70, 2.50), (0.50, 1.20), (0.25, 0.16), (0.10, 0.16))
const PRC029_HIGH = ((1.10, 1.0), (1.05, 1800.0))
const PRC029_VINST = 1.20
const PRC029_WINDOW = 10.0
const ZONE_NAMES = (:z1_src, :z2_src, :z3_src, :z1_dst, :z2_dst, :z3_dst)
const MACHINE_OV_INST = 1.35                  # header item 3: C37.102 Sec. 4.5.7.2, p. 102, terminal voltage
const OV_PRC024 = ((1.20, 0.0), (1.175, 0.2), (1.15, 0.5), (1.10, 1.0))   # header item 3: PRC-024 Table 5, p. 16
const F_WINDOW_IBR = 6 / GK_FBASE             # header item 5: 6 cycles
const CAUSE_LOG = Tuple{Float64,Symbol,Int,Symbol}[]   # (t, kind as in FAILURE_LOG, index, cause)
const LINE_LOG = Tuple{Float64,Int,Symbol,Float64}[]    # (t, circuit k, relay zone, angle across the circuit [deg])
const LINE_EVENTS = Float64[]                            # times of line openings (trigger and relays)

"""Static description of one protected circuit (indices into the flat state/parameter vectors)."""
struct CircuitProt
    k::Int                      # circuit index in case.circuits
    vs::NTuple{2,Int}           # u indices of the src bus voltage (u_r, u_i)
    vd::NTuple{2,Int}
    act::Int                    # p index of `active`
    Y::NTuple{4,ComplexF64}     # edge-oriented admittances Y11 Y12 Y21 Y22
    relay::Bool                 # false for transformers (header item 1)
    zr::NTuple{6,ComplexF64}    # mho reaches z1s z2s z3s z1d z2d z3d
    T::NTuple{3,Float64}
    Tbrk::Float64
    Imin::Float64
    ZL::Float64                 # zone-3 load blinder radius [pu] (PRC-023 criterion 3)
end

"""Static description of the protection of one plant (machines and renewables of one bus)."""
struct PlantProt
    bus::Int
    vt::NTuple{2,Int}           # u indices of the plant (terminal) bus voltage
    vh::NTuple{2,Int}           # u indices of the high side of the step-up transformer
    mach::Vector{Int}           # machine indices (case.machines)
    mact::Vector{Int}           # p indices of genrou active
    mω::Vector{Int}             # u indices of the machines' speed deviations
    ren::Vector{Int}            # renewable indices
    ract::Vector{Int}           # p indices of the renewables' active flags
    rwind::Vector{Bool}
    vb029::Float64              # per-unit voltage base of the plant's high side [pu] (header items 3, 4)
    hv::Int                     # high-side bus number
    gfm::Vector{Int}            # GFM unit indices (case.gfms)
    gact::Vector{Int}           # p indices of the GFM units' active flags
    gdω::Vector{NTuple{8,Int}}  # u indices (Pf, xpmax, xpmin), p indices (Pref, Pmax, Pmin, mp, kppmax)
    gwind::Vector{Bool}
    nfm::Int                    # number of machines of the plant
end

"""Mutable relay and timer state of one run."""
mutable struct ProtState
    tp::Matrix{Float64}         # pickup times, circuits × 6 zones (−1: not picked up)
    tdec::Vector{Float64}       # latched trip decision time (−1: none)
    cause::Vector{Int}
    tov::Matrix{Float64}        # PRC-024 overvoltage start times, plants × 4 (−1: below)
    hist_t::Vector{Float64}     # history of the monitored bus voltages (accepted steps)
    hist_v::Vector{Vector{ComplexF64}}
    ibr_acc::Vector{Vector{Tuple{Float64,Float64,Int}}}   # per renewable: (t, dt, band bits) of the last 10 s
    ibr_exc::Vector{Vector{Float64}}                      # per renewable: start times of excursions
    ibr_out::Vector{Bool}                                 # outside the continuous region at the last step
    tlast::Float64
end

struct Protection
    f_b::Float64
    circ::Vector{CircuitProt}
    plants::Vector{PlantProt}
    mon::Vector{NTuple{2,Int}}  # monitored bus voltages (plant terminal and high-side buses)
    mon_of_bus::Dict{Int,Int}
    loads::Vector{Tuple{Int,Int}}           # (bus, p index of load active)
    edges::Vector{Tuple{Int,Int,Vector{Int}}}  # (src, dst, circuit indices)
    circ_of_k::Vector{Int}      # circuit k -> position in circ
    nbus::Int
    busv::Vector{NTuple{2,Int}}  # u indices of every bus voltage
    ncond::Int
    plant_off::Vector{Int}      # offset of each plant's block in the condition vector (0: no machines)
    plant_nf::Vector{Int}       # number of frequency conditions of each plant (machines and GFM units)
end

_vidx(nw, i) = (SII.variable_index(nw, VIndex(i, :busbar₊u_r)), SII.variable_index(nw, VIndex(i, :busbar₊u_i)))
_cplx(u, v) = complex(u[v[1]], u[v[2]])

"""Mho condition (< 0: inside) for relay voltage V and current I flowing into the circuit,
circle through 0 and the reach zr (C37.113 Fig. 42), with current supervision Imin."""
_mho_g(V, I, zr, Imin) = max(abs(V - I * zr / 2) - abs(I) * abs(zr) / 2, Imin - abs(I))

"""Zone 3 reaches (src relay, dst relay) of every circuit: k3·(Z + Z_long), Z_long the largest
impedance of the lines (not transformers) leaving the remote bus, except circuits back to the
local bus (C37.113-2025 Sec. 6.2.4.2, p. 80)."""
function zone3_reaches(case::Case)
    Z = [complex(c.R, c.X) for c in case.circuits]
    inc = Dict{Int,Vector{Int}}()
    for (k, c) in enumerate(case.circuits)
        c.xfmr && continue
        push!(get!(inc, c.bus1, Int[]), k); push!(get!(inc, c.bus2, Int[]), k)
    end
    function zlong(remote, here, k)
        o = [m for m in get(inc, remote, Int[]) if m != k && !(here in (case.circuits[m].bus1, case.circuits[m].bus2))]
        isempty(o) ? 0.0im : Z[o[argmax(abs.(Z[o]))]]
    end
    map(enumerate(case.circuits)) do (k, c)
        s = LINE_RELAY
        (s.k3 * (Z[k] + zlong(c.bus2, c.bus1, k)), s.k3 * (Z[k] + zlong(c.bus1, c.bus2, k)))
    end
end

"""
    Protection(nw, case, layout; f_b, vbase029)

Tables of the network-level protection. `layout` (from `build_network`) gives the edge of
every circuit (`circ_edge[k] = (e, slot, flipped)`), the bus slot of every machine and
renewable unit, and the parameter-name functions.
"""
function Protection(nw, case::Case, layout; f_b, vbase029::Dict{Int,Float64}=Dict{Int,Float64}())
    z3 = zone3_reaches(case)
    circ = CircuitProt[]
    circ_of_k = zeros(Int, length(case.circuits))
    for (k, c) in enumerate(case.circuits)
        e, slot, flipped = layout.circ_edge[k]
        s, d = layout.edges[e][1], layout.edges[e][2]
        Y11, Y12, Y21, Y22 = circuit_Y(c)
        Y = flipped ? (Y22, Y21, Y12, Y11) : (Y11, Y12, Y21, Y22)
        act = SII.parameter_index(nw, EPIndex(e, Symbol("c$(slot)₊active")))
        st = LINE_RELAY
        Z = complex(c.R, c.X)
        z3s, z3d = flipped ? (z3[k][2], z3[k][1]) : z3[k]
        # zones 1, 2: MTA 90°, diameter k |Z| / cos(90° - θ_line) on the +jX axis (PRC-023 criterion 12)
        dmta(k) = im * k * abs(Z) / cos(π / 2 - angle(Z))
        zr = (dmta(st.k1), dmta(st.k2), z3s, dmta(st.k1), dmta(st.k2), z3d)
        ZL = 0.85 * abs(c.X) / (1.15 * sqrt(2))
        push!(circ, CircuitProt(k, _vidx(nw, s), _vidx(nw, d), act, Y, !c.xfmr, zr, (st.T1, st.T2, st.T3),
                                st.Tbrk, st.Imin, ZL))
        circ_of_k[k] = length(circ)
    end
    mb, rb = units_by_bus(case); gb = gfms_by_bus(case)
    plants = PlantProt[]
    mon = NTuple{2,Int}[]; mon_of_bus = Dict{Int,Int}()
    addmon(b) = get!(mon_of_bus, b) do
        push!(mon, _vidx(nw, b)); length(mon)
    end
    for b in sort(unique(vcat(collect(keys(mb)), collect(keys(rb)), collect(keys(gb)))))
        js = get(mb, b, Int[]); rs = get(rb, b, Int[]); gs = get(gb, b, Int[])
        gsym(g, s) = VPIndex(b, layout.gfm_sym(g, s)); gvar(g, s) = VIndex(b, layout.gfm_sym(g, s))
        gd = [(SII.variable_index(nw, gvar(g, :Pf)), SII.variable_index(nw, gvar(g, :xpmax)), SII.variable_index(nw, gvar(g, :xpmin)),
               SII.parameter_index(nw, gsym(g, :Pref)), SII.parameter_index(nw, gsym(g, :Pmax)), SII.parameter_index(nw, gsym(g, :Pmin)),
               SII.parameter_index(nw, gsym(g, :mp)), SII.parameter_index(nw, gsym(g, :kppmax))) for g in gs]
        hv = gsu_bus(case, b)
        addmon(b); addmon(hv)
        push!(plants, PlantProt(b, _vidx(nw, b), _vidx(nw, hv), js,
                                [SII.parameter_index(nw, VPIndex(b, layout.machine_sym(j, :active))) for j in js],
                                [SII.variable_index(nw, VIndex(b, layout.machine_sym(j, :ω))) for j in js],
                                rs, [SII.parameter_index(nw, VPIndex(b, layout.renewable_sym(r, :active))) for r in rs],
                                [layout.is_wind(r) for r in rs], get(vbase029, b, 1.0), hv,
                                gs, [SII.parameter_index(nw, gsym(g, :active)) for g in gs], gd, [case.gfms[g].wind for g in gs],
                                length(js)))
    end
    loads = [(b, SII.parameter_index(nw, VPIndex(b, :load₊active))) for b in sort(collect(keys(case.loads)))]
    n = 13 * length(circ)
    plant_off = zeros(Int, length(plants)); plant_nf = zeros(Int, length(plants))
    for (q, pl) in enumerate(plants)
        isempty(pl.mach) && isempty(pl.gfm) && continue
        plant_off[q] = n; plant_nf[q] = pl.nfm + length(pl.gfm)
        n += plant_nf[q] + 8
    end
    Protection(Float64(f_b), circ, plants, mon, mon_of_bus, loads, layout.edges, circ_of_k,
               length(case.buses), [_vidx(nw, i) for i in 1:length(case.buses)], n, plant_off, plant_nf)
end

function ProtState(pr::Protection, u0)
    nr = sum(length(p.ren) + length(p.gfm) for p in pr.plants)
    ProtState(fill(-1.0, length(pr.circ), 6), fill(-1.0, length(pr.circ)), zeros(Int, length(pr.circ)),
              fill(-1.0, length(pr.plants), 4), [0.0], [[_cplx(u0, m) for m in pr.mon]],
              [Tuple{Float64,Float64,Int}[] for _ in 1:nr], [Float64[] for _ in 1:nr], fill(false, nr), 0.0)
end

"""Record a line opening at integ.t (trigger or relay; cause `fb_window_event`, header item 5)."""
mark_line_event!(integ) = (push!(LINE_EVENTS, integ.t); nothing)

"""Voltages of the monitored buses at time τ (history, or the current step's interpolant)."""
function _mon_voltages(pr::Protection, st::ProtState, integ, τ)
    if τ >= integ.tprev && τ <= integ.t
        uτ = integ(τ)
        return [_cplx(uτ, m) for m in pr.mon]
    end
    ht = st.hist_t
    τ <= ht[1] && return st.hist_v[1]
    i = searchsortedlast(ht, τ)
    i >= length(ht) && return st.hist_v[end]
    w = (τ - ht[i]) / (ht[i+1] - ht[i])
    [(1 - w) * a + w * b for (a, b) in zip(st.hist_v[i], st.hist_v[i+1])]
end

"""Windowed frequency deviation [Hz] at monitored bus m: arg(V(t) V*(t − Tw)) / (2π Tw)."""
_fdev(Vnow, Vold, Tw) = angle(Vnow * conj(Vold)) / (2π * Tw)

"""Circuit currents into the circuit at src and dst (relay currents), and the end voltages."""
function _circ_quant(c::CircuitProt, u)
    V1 = _cplx(u, c.vs); V2 = _cplx(u, c.vd)
    Y11, Y12, Y21, Y22 = c.Y
    I1 = Y11 * V1 + Y12 * V2; I2 = Y21 * V1 + Y22 * V2       # entering the buses
    V1, V2, -I1, -I2                                         # relay currents flow into the circuit
end

"""All condition values (layout in the file `ncond`): circuits, then plants with machines."""
function prot_conditions!(out, u, t, integ, pr::Protection, st::ProtState)
    p = integ.p
    n = 0
    for (q, c) in enumerate(pr.circ)
        if p[c.act] == 1 && c.relay
            V1, V2, Is, Id = _circ_quant(c, u)
            for j in 1:3
                out[n+j] = _mho_g(V1, Is, c.zr[j], c.Imin)
                out[n+3+j] = _mho_g(V2, Id, c.zr[3+j], c.Imin)
            end
            out[n+3] = _blind(out[n+3], V1, Is, c.ZL)        # zone 3 load blinder
            out[n+6] = _blind(out[n+6], V2, Id, c.ZL)
            for j in 1:6
                tp = st.tp[q, j]
                out[n+6+j] = tp >= 0 ? t - tp - c.T[(j-1)%3+1] : -1.0
            end
            out[n+13] = st.tdec[q] >= 0 ? t - st.tdec[q] - c.Tbrk : -1.0
        else
            for j in 1:6; out[n+j] = 1.0; end
            for j in 7:13; out[n+j] = -1.0; end
        end
        n += 13
    end
    for (q, pl) in enumerate(pr.plants)
        isempty(pl.mach) && isempty(pl.gfm) && continue
        nf = pr.plant_nf[q]
        for (b, (i, d)) in enumerate(zip(pl.gact, pl.gdω))
            out[n+pl.nfm+b] = p[i] == 1 ? abs(_gfm_dω(u, p, d)) * GK_FBASE - pr.f_b : -1.0
        end
        anyon = any(i -> p[i] == 1, pl.mact)
        if anyon
            for (a, (i, w)) in enumerate(zip(pl.mact, pl.mω))      # header item 2
                out[n+a] = p[i] == 1 ? abs(u[w]) * GK_FBASE - pr.f_b : -1.0
            end
            vhp = abs(_cplx(u, pl.vh)) / pl.vb029; vt = abs(_cplx(u, pl.vt))
            for (j, (v, T)) in enumerate(OV_PRC024)                # header item 3: < 0 above the threshold
                g = v - vhp
                j == 1 && (g = min(g, MACHINE_OV_INST - vt))       # both instantaneous: one condition
                out[n+nf+j] = g
                out[n+nf+4+j] = st.tov[q, j] >= 0 ? t - st.tov[q, j] - T : -1.0
            end
        else
            for a in 1:pl.nfm; out[n+a] = -1.0; end
            for j in 1:4; out[n+nf+j] = 1.0; out[n+nf+4+j] = -1.0; end
        end
        n += nf + 8
    end
    @assert n == pr.ncond
    nothing
end

"""Zone-3 condition with the cone-type load blinder: inside the blocked region (|Z| > Z_L and
within the half-angle of the resistive axis, forward or reverse) the zone cannot pick up; the
returned value there is the (positive) distance to the edge of the blocked region."""
function _blind(g, V, I, ZL)
    abs(I) < 1e-9 && return g
    Z = V / I
    m = abs(Z); a = abs(angle(Z)); a = min(a, π - a)          # angle to the resistive axis
    (m > ZL && a < BLINDER_HALFANGLE) || return g
    max(g, min(m - ZL, m * sin(BLINDER_HALFANGLE - a)))
end

function _log!(t, kind, i, cause=kind)
    push!(FAILURE_LOG, (t, kind, i))
    push!(CAUSE_LOG, (t, kind, i, cause))
    VERBOSE_CB[] && println("t = $(round(t; digits=4)): $kind $i ($cause)")
end

function _open_circuit!(integ, pr, st, q, cause)
    c = pr.circ[q]
    integ.p[c.act] == 1 || return false
    V1 = _cplx(integ.u, c.vs); V2 = _cplx(integ.u, c.vd)
    mark_line_event!(integ)
    integ.p[c.act] = 0.0
    st.tp[q, :] .= -1.0; st.tdec[q] = -1.0
    _log!(integ.t, :circuit, c.k, cause)
    push!(RELAY_LOG, (integ.t, c.k, cause))
    push!(LINE_LOG, (integ.t, c.k, cause, rad2deg(angle(V1 * conj(V2)))))
    true
end
function _trip_plant_machines!(integ, pr, q, cause=:fb)
    pl = pr.plants[q]; any_ = false
    for (j, i) in zip(pl.mach, pl.mact)
        integ.p[i] == 1 || continue
        integ.p[i] = 0.0; _log!(integ.t, :machine, j, cause); any_ = true
    end
    any_
end
"""Cause of a machine voltage trip of plant q by condition j (header item 3)."""
function _vcause(integ, pr, q, j)
    pl = pr.plants[q]
    (j == 1 && abs(_cplx(integ.u, pl.vt)) > MACHINE_OV_INST - 1e-9 &&
     abs(_cplx(integ.u, pl.vh)) / pl.vb029 < OV_PRC024[1][1]) ? :ov_inst : :ov_hs
end

"""Frequency deviation Δω [pu] of a GFM unit (REGFM_A1 Fig. 3a) from the flat state and parameters."""
_gfm_dω(u, p, d) = regfm_dω(u[d[1]], u[d[2]], u[d[3]], p[d[4]], p[d[5]], p[d[6]], p[d[7]], p[d[8]])

"""Trip GFM unit b of plant q; `kind` :gfm (f_b) or :gfm_prc (PRC-029-1 voltage)."""
function _trip_gfm!(integ, pr, q, b, kind)
    pl = pr.plants[q]; i = pl.gact[b]
    integ.p[i] == 1 || return false
    integ.p[i] = 0.0; _log!(integ.t, kind, pl.gfm[b], kind == :gfm ? :fb : :prc029); true
end

function _trip_machine!(integ, pr, q, a)
    pl = pr.plants[q]; i = pl.mact[a]
    integ.p[i] == 1 || return false
    integ.p[i] = 0.0; _log!(integ.t, :machine, pl.mach[a], :fb); true
end

"""Latch a trip decision of circuit q (zone j); the breaker opens Tbrk later."""
function _decide!(integ, pr, st, q, j)
    st.tdec[q] >= 0 && return false
    st.tdec[q] = integ.t; st.cause[q] = j
    false
end

"""
De-energize islands without any connected synchronous machine (header item 6): loads off,
renewables tripped, voltages set to 0. Returns true if anything changed.
"""
function deenergize_dead_islands!(integ, pr::Protection)
    p = integ.p
    g = SimpleGraph(pr.nbus)
    for (s, d, ks) in pr.edges
        any(k -> p[pr.circ[pr.circ_of_k[k]].act] == 1, ks) && add_edge!(g, s, d)
    end
    src = falses(pr.nbus)
    for pl in pr.plants
        (any(i -> p[i] == 1, pl.mact) || any(i -> p[i] == 1, pl.gact)) && (src[pl.bus] = true)
    end
    comp = zeros(Int, pr.nbus)
    for (ci, c) in enumerate(connected_components(g)); comp[c] .= ci; end
    live = Set(comp[i] for i in 1:pr.nbus if src[i])
    changed = false
    for (b, i) in pr.loads
        if p[i] == 1 && !(comp[b] in live)
            p[i] = 0.0; _log!(integ.t, :load, b, :dead_island); changed = true
        end
    end
    for pl in pr.plants
        comp[pl.bus] in live && continue
        for (a, i) in enumerate(pl.ract)
            p[i] == 1 || continue
            p[i] = 0.0; _log!(integ.t, :ibr, pl.ren[a], :dead_island); changed = true
        end
    end

    # A dead island has the exact solution V = 0 (no source, no load, only the regularizing
    # shunts): set it, so that the DAE re-initialization does not have to find it from ~1 pu
    # (numerical, no physics).
    for i in 1:pr.nbus
        comp[i] in live && continue
        integ.u[pr.busv[i][1]] = 0.0; integ.u[pr.busv[i][2]] = 0.0
    end
    changed
end

"""Level-based update of all relays and timers at the current state (synchronization after
jumps at events; also run after every accepted step). Returns true if a parameter changed."""
function prot_levels!(integ, pr::Protection, st::ProtState, out; skip=())
    # `skip`: index of the condition whose crossing is being handled (its value is ~0 at the
    # root, so its level must not be re-judged here)
    t = integ.t; p = integ.p
    prot_conditions!(out, integ.u, t, integ, pr, st)
    changed = false
    n = 0
    for (q, c) in enumerate(pr.circ)
        if p[c.act] == 1 && c.relay
            for j in 1:6
                g = out[n+j]
                if (n + j) in skip
                elseif g < 0 && st.tp[q, j] < 0
                    st.tp[q, j] = t
                    c.T[(j-1)%3+1] <= 0 && (changed |= _decide!(integ, pr, st, q, j))
                elseif g >= 0 && st.tp[q, j] >= 0
                    st.tp[q, j] = -1.0
                end
                if st.tp[q, j] >= 0 && t - st.tp[q, j] >= c.T[(j-1)%3+1]
                    changed |= _decide!(integ, pr, st, q, j)
                end
            end
            if st.tdec[q] >= 0 && t - st.tdec[q] >= c.Tbrk
                changed |= _open_circuit!(integ, pr, st, q, ZONE_NAMES[st.cause[q]])
            end
        end
        n += 13
    end
    for (q, pl) in enumerate(pr.plants)
        isempty(pl.mach) && isempty(pl.gfm) && continue
        nf = pr.plant_nf[q]
        for b in 1:length(pl.gfm)
            out[n+pl.nfm+b] > 0 && (changed |= _trip_gfm!(integ, pr, q, b, :gfm))
        end
        if any(i -> p[i] == 1, pl.mact)
            for a in 1:pl.nfm
                out[n+a] > 0 && (changed |= _trip_machine!(integ, pr, q, a))
            end
            for j in 1:4
                if (n + nf + j) in skip
                elseif out[n+nf+j] < 0 && st.tov[q, j] < 0
                    st.tov[q, j] = t
                elseif out[n+nf+j] >= 0
                    st.tov[q, j] = -1.0
                end
                st.tov[q, j] >= 0 && t - st.tov[q, j] >= OV_PRC024[j][2] && (changed |= _trip_plant_machines!(integ, pr, q, _vcause(integ, pr, q, j)))
            end
        end
        n += nf + 8
    end
    changed
end

"""PRC-029-1 voltage logic of the renewable and GFM units for the step that ended at integ.t
(header items 4, 7) and f_b on the grid-following renewables over 6 cycles (header item 5).
`Vold6`: monitored voltages 6 cycles ago."""
function prc029_step!(integ, pr::Protection, st::ProtState, Vold6)
    t = integ.t; p = integ.p; u = integ.u
    dt = t - st.tlast
    changed = false
    r = 0
    at_event = any(te -> 0 <= t - te <= F_WINDOW_IBR + 1e-9, LINE_EVENTS)
    function judge!(r, wind, vh)
        low = wind ? PRC029_LOW_WIND : PRC029_LOW_OTHER
        bits = 0
        for (j, (v, _)) in enumerate(low); vh < v && (bits |= 1 << (j - 1)); end
        for (j, (v, _)) in enumerate(PRC029_HIGH); vh > v && (bits |= 1 << (5 + j - 1)); end
        acc = st.ibr_acc[r]
        push!(acc, (t, dt, bits))
        filter!(x -> x[1] > t - PRC029_WINDOW, acc)
        out_ = vh < 0.90 || vh > 1.05
        out_ && !st.ibr_out[r] && push!(st.ibr_exc[r], t)
        st.ibr_out[r] = out_
        filter!(x -> x > t - PRC029_WINDOW, st.ibr_exc[r])
        trip = vh > PRC029_VINST || length(st.ibr_exc[r]) > 4
        for (j, (v, T)) in enumerate(low)
            trip |= sum((x[2] for x in acc if x[3] & (1 << (j - 1)) != 0); init=0.0) > T
        end
        for (j, (v, T)) in enumerate(PRC029_HIGH)
            trip |= sum((x[2] for x in acc if x[3] & (1 << (5 + j - 1)) != 0); init=0.0) > T
        end
        trip ? :prc029_v : :none
    end
    for pl in pr.plants
        vh = abs(_cplx(u, pl.vh)) / pl.vb029
        fd6 = isempty(pl.ract) ? 0.0 : _fdev(_cplx(u, pl.vh), Vold6[pr.mon_of_bus[pl.hv]], F_WINDOW_IBR)
        for (a, i) in enumerate(pl.ract)
            r += 1
            p[i] == 1 || continue
            cause = judge!(r, pl.rwind[a], vh)
            if cause == :none && abs(fd6) > pr.f_b                 # header item 5
                cause = at_event ? :fb_window_event : :fb_window
            end
            if cause != :none
                p[i] = 0.0; _log!(t, :ibr, pl.ren[a], cause); changed = true
            end
        end
        for (a, i) in enumerate(pl.gact)                # GFM units: same PRC-029-1 logic (header item 7)
            r += 1
            p[i] == 1 || continue
            cause = judge!(r, pl.gwind[a], vh)
            if cause != :none
                p[i] = 0.0; _log!(t, :gfm_prc, pl.gfm[a], cause); changed = true
            end
        end
    end
    changed
end

"""Index ranges of the condition vector: which element a crossing belongs to."""
function _cond_owner(pr::Protection, idx)
    nc = 13 * length(pr.circ)
    if idx <= nc
        return (:circ, (idx - 1) ÷ 13 + 1, (idx - 1) % 13 + 1)
    end
    for (q, off) in enumerate(pr.plant_off)
        pr.plant_nf[q] == 0 && continue
        if off < idx <= off + pr.plant_nf[q] + 8
            return (:plant, q, idx - off)
        end
    end
    error("condition index $idx out of range")
end

"""Network callbacks of the protection: (continuous crossings, per-step levels/history/PRC-029)."""
function protection_callbacks(pr::Protection, st::ProtState)
    buf = zeros(pr.ncond)
    function finish!(integ, changed)
        if changed
            deenergize_dead_islands!(integ, pr)
            NetworkDynamics.save_parameters!(integ)
            isempty(integ.opts.tstops) || SciMLBase.auto_dt_reset!(integ)
        end
        changed
    end
    # DiffEqBase 7 calls the handler once with a vector of crossing directions per condition
    # (0 none, +1 upward, -1 downward; several at once if simultaneous).
    function crossing!(integ, ev)
        guard_snapshot!(integ)                                  # guard.jl, third pass only
        changed = false
        t = integ.t
        hit = findall(!iszero, ev)
        for idx in hit
            d = ev[idx]
            kind, q, j = _cond_owner(pr, idx)
            if kind == :circ
                c = pr.circ[q]
                (integ.p[c.act] != 1 || !c.relay) && continue
                if j <= 6
                    if d < 0                                   # entered zone j
                        st.tp[q, j] < 0 && (st.tp[q, j] = t)
                        c.T[(j-1)%3+1] <= 0 && (changed |= _decide!(integ, pr, st, q, j))
                    else                                       # left zone j
                        st.tp[q, j] = -1.0
                    end
                elseif j <= 12
                    d > 0 && st.tp[q, j-6] >= 0 && (changed |= _decide!(integ, pr, st, q, j - 6))
                else
                    d > 0 && st.tdec[q] >= 0 && (changed |= _open_circuit!(integ, pr, st, q, ZONE_NAMES[st.cause[q]]))
                end
            else
                nf = pr.plant_nf[q]
                if j <= pr.plants[q].nfm                       # machine frequency out of 60 Hz ± f_b
                    d > 0 && (changed |= _trip_machine!(integ, pr, q, j))
                elseif j <= nf                                 # GFM droop frequency out of 60 Hz ± f_b
                    d > 0 && (changed |= _trip_gfm!(integ, pr, q, j - pr.plants[q].nfm, :gfm))
                elseif j <= nf + 4                             # overvoltage level
                    jj = j - nf
                    st.tov[q, jj] = d < 0 ? (st.tov[q, jj] < 0 ? t : st.tov[q, jj]) : -1.0
                else                                           # overvoltage timer expired
                    d > 0 && st.tov[q, j-nf-4] >= 0 && (changed |= _trip_plant_machines!(integ, pr, q, _vcause(integ, pr, q, j - nf - 4)))
                end
            end
        end
        changed |= prot_levels!(integ, pr, st, buf; skip=hit)
        finish!(integ, changed) || SciMLBase.u_modified!(integ, false)
    end
    cont = VectorContinuousCallback((out, u, t, integ) -> prot_conditions!(out, u, t, integ, pr, st),
                                    crossing!, pr.ncond; save_positions=(false, false))
    function step!(integ)
        guard_snapshot!(integ)
        Vold6 = _mon_voltages(pr, st, integ, integ.t - F_WINDOW_IBR)
        changed = prot_levels!(integ, pr, st, buf)
        changed |= prc029_step!(integ, pr, st, Vold6)
        st.tlast = integ.t
        if integ.t > st.hist_t[end]
            push!(st.hist_t, integ.t); push!(st.hist_v, [_cplx(integ.u, m) for m in pr.mon])
        end
        finish!(integ, changed) || SciMLBase.u_modified!(integ, false)
    end
    disc = DiscreteCallback((u, t, integ) -> true, step!; save_positions=(false, false))
    CallbackSet(cont, disc)
end
