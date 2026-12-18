# WECC 240 case, read directly from GridKit's case file (no unit buses, no stub buses).
#
# Source: ORNL GridKit, cases/PhasorDynamics/WECC240 at commit 1e754cd (validated by GridKit
# against PowerWorld), https://github.com/ORNL/GridKit/tree/1e754cd33be9be00b9e742bc26fe6af72e0be57e;
# model documentation in the model READMEs of the same commit. GridKit's licence is in
# data/GridKit_LICENSE. The case is the WECC 240-bus model of NREL (H. Yuan et al., IEEE PES T&D
# 2020, https://www.nrel.gov/docs/fy21osti/74481.pdf; case files in data/nrel_240bus_2018/).
#
# Changes against the file, all bookkeeping, none to the physics:
#   * buses renumbered 1..N in file order (the original number is kept in `orig`);
#   * parallel circuits between the same two buses are grouped into one network edge with
#     one circuit per branch (NetworkDynamics allows one edge per bus pair); every circuit
#     keeps its own parameters, service status and protection;
#   * units stay on their plant bus; several machines and renewable units share a bus.

using JSON

const GK_SBASE = 100.0   # MVA (va_base 1e8)
const GK_FBASE = 60.0    # Hz

struct Bus
    number::Int
    orig::Int
    name::String
    Vr::Float64
    Vi::Float64
    kv::Float64
end
bus_voltage(b::Bus) = complex(b.Vr, b.Vi)

"""One branch of the case (GridKit `Branch`: series R + jX, total shunt G + jB split half to
each end, off-nominal tap τ and phase θ on the bus-1 side)."""
struct Circuit
    id::String
    bus1::Int
    bus2::Int
    R::Float64
    X::Float64
    G::Float64
    B::Float64
    tap::Float64
    phase::Float64
    xfmr::Bool
    inservice::Bool     # false: open in the operating state (prior outage)
end

"""
    circuit_Y(c) -> (Y11, Y12, Y21, Y22)

2×2 branch admittance matrix of GridKit's Branch model (Branch.md, "Model Derived
Parameters"): Y = M† Y0 M + Y_mag + Y_sh with M = diag(1/τ, e^{jθ}), oriented so that the
currents I = Y·V *enter* the buses (bus 1, bus 2). No magnetizing shunt in this case.
"""
function circuit_Y(c::Circuit)
    y = 1 / complex(c.R, c.X)
    ysh = complex(c.G, c.B) / 2
    m1 = 1 / c.tap; m2 = cis(c.phase)
    Y11 = -y * m1 * m1 - ysh
    Y12 = y * m1 * m2              # conj(M11) * Y0_12 * M22
    Y21 = y * conj(m2) * m1
    Y22 = -y * abs2(m2) - ysh
    (Y11, Y12, Y21, Y22)
end
"""Currents entering bus 1 and bus 2 of circuit `c` for bus voltages V1, V2 (zero if out of service)."""
function circuit_currents(c::Circuit, V1, V2)
    c.inservice || return (0.0im, 0.0im)
    Y11, Y12, Y21, Y22 = circuit_Y(c)
    (Y11 * V1 + Y12 * V2, Y21 * V1 + Y22 * V2)
end

struct Load
    bus::Int
    Pnom::Float64
    Qnom::Float64
end

"""Synchronous unit: GENROU + SEXS-PTI + governor (TGOV1, GAST-PTI or HYGOV) + optional IEEEST."""
struct Machine
    id::String
    bus::Int
    gen::Dict{String,Float64}      # Genrou params (p0, q0 system base, mva)
    exc::Dict{String,Float64}      # SexsPti params
    govclass::String               # "Tgov1", "GastPti", "Hygov"
    gov::Dict{String,Float64}
    pss::Union{Nothing,Dict{String,Float64}}   # Ieeest params
end

"""Renewable unit: REGC_A + REEC_B + REPC_A (GridKit classes Regca, Reecb, Repca)."""
struct Renewable
    id::String
    bus::Int
    regc::Dict{String,Any}         # full device records (class, id, ports, params)
    reec::Dict{String,Any}
    repc::Dict{String,Any}
end
renewable_p0(r::Renewable) = Float64(r.regc["params"]["p0"])
renewable_q0(r::Renewable) = Float64(r.regc["params"]["q0"])

"""Grid-forming inverter unit (WECC REGFM_A1, gfm.jl): plant bus, operating point (system base),
rating and limits (`gfm_renewables`)."""
struct GFMUnit
    id::String
    bus::Int
    P0::Float64
    Q0::Float64
    Mbase::Float64
    Pmax::Float64
    Qmax::Float64               # Q_min = −Q_max
    Emax::Float64
    wind::Bool                  # PRC-029-1 Table 1 (wind) or Table 2
    origin::Symbol              # :ibr or :machine
end

struct Case
    name::String
    buses::Vector{Bus}
    circuits::Vector{Circuit}
    loads::Dict{Int,Load}
    machines::Vector{Machine}
    renewables::Vector{Renewable}
    gfms::Vector{GFMUnit}
end
Case(name, buses, circuits, loads, machines, renewables) = Case(name, buses, circuits, loads, machines, renewables, GFMUnit[])

_fdict(p) = Dict{String,Float64}(k => Float64(v) for (k, v) in p if v isa Number)

"""
    load_case(path) -> Case

Parse the GridKit WECC 240 JSON case. Asserts the properties the models rely on
(constant-impedance loads, one load per bus, no load at a plant bus).
"""
function load_case(path::AbstractString;
                   qlimits=joinpath(dirname(path), "nrel_240bus_2018", "generator_Q_limits.csv"))
    j = JSON.parsefile(path)
    @assert j["params"]["freq_base"] == GK_FBASE
    @assert j["params"]["va_base"] == GK_SBASE * 1e6
    num = Dict(b["number"] => k for (k, b) in enumerate(j["buses"]))
    buses = [Bus(k, b["number"], strip(b["name"]), b["init"]["Vr"], b["init"]["Vi"], b["params"]["kv"])
             for (k, b) in enumerate(j["buses"])]
    dev = j["devices"]
    byclass = Dict{String,Vector{Any}}()
    for d in dev
        push!(get!(byclass, d["class"], Any[]), d)
    end
    circuits = Circuit[]
    for d in byclass["Branch"]
        p = d["params"]
        xf = get(get(d, "extension", Dict()), "xfmr", false) === true
        push!(circuits, Circuit(d["id"], num[d["ports"]["bus1"]], num[d["ports"]["bus2"]], p["R"], p["X"],
                                get(p, "G", 0.0), get(p, "B", 0.0), get(p, "tap", 1.0), get(p, "phase", 0.0),
                                xf || buses[num[d["ports"]["bus1"]]].kv != buses[num[d["ports"]["bus2"]]].kv, true))
    end
    loads = Dict{Int,Load}()
    for d in byclass["LoadZIP"]
        p = d["params"]; b = num[d["ports"]["bus"]]
        @assert p["alphaI"] == 0 && p["alphaP"] == 0 "only constant-impedance loads in this case"
        @assert !haskey(loads, b) "two loads at bus $b"
        loads[b] = Load(b, p["Pnom"], p["Qnom"])
    end
    exc_by_efd = Dict(d["ports"]["efd"] => d for d in byclass["SexsPti"])
    gov_by_speed = Dict{Int,Any}()
    for c in ("Tgov1", "GastPti", "Hygov"), d in get(byclass, c, Any[])
        @assert !haskey(gov_by_speed, d["ports"]["speed"])
        gov_by_speed[d["ports"]["speed"]] = d
    end
    pss_by_input = Dict(d["ports"]["input"] => d for d in get(byclass, "Ieeest", Any[]))
    # reactive limits QT/QB of NREL's case file (data/nrel_240bus_2018/SOURCE.txt), keyed (bus, id)
    qlim = Dict{Tuple{Int,String},Tuple{Float64,Float64}}()
    if isfile(qlimits)
        lines = readlines(qlimits); hdr = split(lines[1], ",")
        ib, ii, it, iq = (findfirst(==(h), hdr) for h in ("bus", "id", "QT_Mvar", "QB_Mvar"))
        for l in lines[2:end]
            f = split(l, ",")
            qlim[(parse(Int, f[ib]), String(f[ii]))] = (parse(Float64, f[it]) / GK_SBASE, parse(Float64, f[iq]) / GK_SBASE)
        end
    end
    machines = Machine[]
    for d in byclass["Genrou"]
        b = num[d["ports"]["bus"]]
        @assert !haskey(loads, b) "machine and load at bus $b"
        exc = exc_by_efd[d["ports"]["efd"]]
        gov = gov_by_speed[d["ports"]["speed"]]
        @assert gov["ports"]["pmech"] == d["ports"]["pmech"]
        pss = get(pss_by_input, d["ports"]["speed"], nothing)
        isnothing(pss) || @assert exc["ports"]["vs"] == pss["ports"]["output"] "stabilizer of $(d["id"]) not wired to its exciter"
        gpar = _fdict(d["params"])
        key = (parse(Int, split(d["id"], "_")[1]), String(split(d["id"], "_")[2]))
        if haskey(qlim, key)
            gpar["Qmax"], gpar["Qmin"] = qlim[key]          # system-base pu
        end
        push!(machines, Machine(d["id"], b, gpar, _fdict(exc["params"]), gov["class"],
                                _fdict(gov["params"]), isnothing(pss) ? nothing : _fdict(pss["params"])))
    end
    renewables = Renewable[]
    regs = get(byclass, "Regca", Any[])
    for d in regs
        b = num[d["ports"]["bus"]]
        @assert !haskey(loads, b) "renewable unit and load at bus $b"
        reec, repc = _renewable_controls(d, byclass)
        push!(renewables, Renewable(d["id"], b, d, reec, repc))
    end
    Case(j["header"]["case_name"], buses, circuits, loads, machines, renewables)
end

"""REEC_B and REPC_A records of the renewable unit with REGC_A record `regc` (wired by
signal ports: the controller whose outputs are the converter's current commands)."""
function _renewable_controls(regc, byclass)
    sigs = Set(v for v in values(regc["ports"]) if v isa Integer && v != regc["ports"]["bus"])
    reec = [d for d in get(byclass, "Reecb", Any[]) if any(v -> v isa Integer && v in sigs, values(d["ports"]))]
    @assert length(reec) == 1 "REEC_B of $(regc["id"]) not found uniquely"
    rs = Set(v for (k, v) in reec[1]["ports"] if v isa Integer && k != "bus")
    repc = [d for d in get(byclass, "Repca", Any[]) if any(v -> v isa Integer && v in rs, values(d["ports"]))]
    @assert length(repc) == 1 "REPC_A of $(regc["id"]) not found uniquely"
    reec[1], repc[1]
end

"""Index of the circuit with branch id `id`."""
circuit_index(case::Case, id::AbstractString) = findfirst(c -> c.id == id, case.circuits)

"""Copy of `case` with the circuits `ids` open (prior outages); re-solve the power flow afterwards."""
function with_outages(case::Case, ids)
    cs = [c.id in ids ? Circuit(c.id, c.bus1, c.bus2, c.R, c.X, c.G, c.B, c.tap, c.phase, c.xfmr, false) : c
          for c in case.circuits]
    @assert count(c -> !c.inservice, cs) == length(ids) "outage id not found"
    Case(case.name * "_out_" * join(ids, "+"), case.buses, cs, case.loads, case.machines, case.renewables, case.gfms)
end

"""
    edges_of(case) -> Vector of (src, dst, [circuit indices])

Network edges: one per bus pair (src < dst), sorted by (src, dst) as NetworkDynamics orders
them; each holds the indices of its parallel circuits in file order.
"""
function edges_of(case::Case)
    groups = Dict{Tuple{Int,Int},Vector{Int}}()
    for (k, c) in enumerate(case.circuits)
        push!(get!(groups, minmax(c.bus1, c.bus2), Int[]), k)
    end
    [(s, d, groups[(s, d)]) for (s, d) in sort!(collect(keys(groups)))]
end

"""Machines (indices) and renewable units (indices) per bus."""
function units_by_bus(case::Case)
    mb = Dict{Int,Vector{Int}}(); rb = Dict{Int,Vector{Int}}()
    for (j, m) in enumerate(case.machines); push!(get!(mb, m.bus, Int[]), j); end
    for (j, r) in enumerate(case.renewables); push!(get!(rb, r.bus, Int[]), j); end
    mb, rb
end

"""
    gsu_bus(case, bus) -> Int

High-voltage bus of the step-up transformer of plant bus `bus` (the bus at which NERC
PRC-024-4 Attachment 2 and PRC-029-1 measure the voltage). Asserts a unique transformer.
"""
function gsu_bus(case::Case, bus::Int)
    xs = [c for c in case.circuits if c.xfmr && (c.bus1 == bus || c.bus2 == bus)]
    hv = unique([c.bus1 == bus ? c.bus2 : c.bus1 for c in xs])
    @assert length(hv) == 1 "plant bus $bus: step-up transformer not unique ($(length(hv)) high-side buses)"
    hv[1]
end

"""Σ currents entering every bus at the case's operating point (for checks)."""
function kcl_residuals(case::Case)
    V = bus_voltage.(case.buses)
    res = zeros(ComplexF64, length(V))
    for c in case.circuits
        I1, I2 = circuit_currents(c, V[c.bus1], V[c.bus2])
        res[c.bus1] += I1; res[c.bus2] += I2
    end
    for m in case.machines
        res[m.bus] += conj(complex(m.gen["p0"], m.gen["q0"]) / V[m.bus])
    end
    for r in case.renewables
        res[r.bus] += conj(complex(renewable_p0(r), renewable_q0(r)) / V[r.bus])
    end
    for g in case.gfms
        res[g.bus] += conj(complex(g.P0, g.Q0) / V[g.bus])
    end
    for (b, l) in case.loads
        res[b] -= conj(complex(l.Pnom, l.Qnom) / V[b])       # constant impedance, exact at the init voltage
    end
    res
end
