# NetworkDynamics network of the WECC 240 case (case.jl): one vertex per bus, one edge per
# bus pair with all its parallel circuits.
#
# Units on a plant bus (GridKit models, sources in models.jl / units.jl):
#   machine slot a: genrou<a> (GENROU_GK), exc<a> (SEXS_PTI_VS), gov<a> (TGOV1_GK, GASTPTI_GK
#                   or HYGOV_GK), pss<a> (IEEEST_GK, where the case has one);
#   renewable slot a: ibr<a> (REGC_A + REEC_B + REPC_A, `renewable_unit` in units.jl);
#   GFM slot a: gfm<a> (REGFM_A1, gfm.jl).
# Every bus has a regularizing shunt of 1e-6 pu (numerical: a bus left without injector and
# lines is otherwise singular; invisible in the results).

const G_REG = 1e-6
const GENROU_PARAMS = ["H", "D", "Ra", "Tdop", "Tdopp", "Tqop", "Tqopp", "Xd", "Xdp", "Xdpp", "Xq", "Xqp", "Xqpp", "Xl"]
const SEXS_PARAMS = ["Ta", "Tb", "Te", "K", "Efdmax", "Efdmin"]

msym(a, s) = Symbol("genrou$(a)₊$(s)")

"""Bus signature: (machine kinds (govclass, has_pss) per slot, number of renewable units, has load)."""
function bus_signature(case::Case, b, mb, rb; fault_bus=0, gb=Dict{Int,Vector{Int}}())
    ms = Tuple((case.machines[j].govclass, !isnothing(case.machines[j].pss)) for j in get(mb, b, Int[]))
    (ms, length(get(rb, b, Int[])), haskey(case.loads, b), b == fault_bus, length(get(gb, b, Int[])))
end

function governor_component(govclass, a)
    govclass == "Tgov1" ? TGOV1_GK(; name=Symbol("gov$a")) :
    govclass == "GastPti" ? GASTPTI_GK(; name=Symbol("gov$a")) :
    govclass == "Hygov" ? HYGOV_GK(; name=Symbol("gov$a")) : error("governor $govclass")
end

"""Compiled vertex template for a bus signature."""
function bus_template(sig)
    ms, nr, hasload, isfault, ng = sig
    comps = Any[]; con = Any[]
    for (a, (govclass, haspss)) in enumerate(ms)
        gen = GENROU_GK(; name=Symbol("genrou$a"))
        exc = SEXS_PTI_VS(; name=Symbol("exc$a"))
        gov = governor_component(govclass, a)
        push!(comps, gen, exc, gov)
        push!(con, connect(exc.EFD_out, gen.EFD_in), connect(gen.ETERM_out, exc.ECOMP_in),
                   connect(gen.SPEED_out, gov.SPEED_in), connect(gov.PMECH_out, gen.PMECH_in))
        if haspss
            pss = IEEEST_GK(; name=Symbol("pss$a"))
            push!(comps, pss)
            push!(con, connect(gen.SPEED_out, pss.SPEED_in), connect(pss.VSS_out, exc.VS_in))
        else
            push!(con, exc.VS_in.u ~ 0)
        end
    end
    for a in 1:nr
        push!(comps, renewable_unit(; name=Symbol("ibr$a")))
    end
    for a in 1:ng
        push!(comps, REGFM_A1(; name=Symbol("gfm$a")))
    end
    hasload && push!(comps, ZLoad(; name=:load))
    isfault && push!(comps, FaultShunt(; name=:fault))      # validation run only (GridKit BusImpl setFault)
    push!(comps, RegShunt(; name=:reg, G=G_REG))
    nm = Symbol("bus_", hash(sig))
    compile_bus(isempty(con) ? MTKBus(comps...; name=nm) : MTKBus(Any[comps...], Equation[con...]; name=nm))
end

line_template(n) = compile_line(MTKLine((CircuitY(; name=Symbol("c$j")) for j in 1:n)...; name=Symbol("line$(n)c")))

"""
    build_network(case; H_scale=1.0, fault_bus=0) -> (nw, layout)

`layout`: `edges` (src, dst, circuit indices), `circ_edge[k] = (edge, slot, flipped)`,
`mslot[j]` / `rslot[r]` (bus slot of machine j / renewable r), `machine_sym(j, s)`,
`renewable_sym(r, s)`, `is_wind(r)`.
"""
function build_network(case::Case; H_scale=1.0, fault_bus=0, fault_R=0.0, fault_X=0.01)
    set_Sbase!(GK_SBASE)
    set_fbase!(GK_FBASE)
    mb, rb = units_by_bus(case)
    gb = gfms_by_bus(case)
    mslot = zeros(Int, length(case.machines)); rslot = zeros(Int, length(case.renewables)); gslot = zeros(Int, length(case.gfms))
    for (b, js) in mb, (a, j) in enumerate(js); mslot[j] = a; end
    for (b, rs) in rb, (a, r) in enumerate(rs); rslot[r] = a; end
    for (b, gs) in gb, (a, g) in enumerate(gs); gslot[g] = a; end
    templates = Dict{Any,Any}()
    vertices = VertexModel[]
    for bus in case.buses
        i = bus.number
        sig = bus_signature(case, i, mb, rb; fault_bus, gb)
        t = get!(() -> bus_template(sig), templates, sig)
        v = compile_bus(t; vidx=i, name=Symbol("b", i))
        for j in get(mb, i, Int[])
            set_machine!(v, case.machines[j], mslot[j], bus, H_scale)
        end
        for r in get(rb, i, Int[])
            set_renewable!(v, case.renewables[r], rslot[r], bus)
        end
        for g in get(gb, i, Int[])
            set_gfm!(v, case.gfms[g], gslot[g], bus)
        end
        if haskey(case.loads, i)
            l = case.loads[i]; V2 = bus.Vr^2 + bus.Vi^2
            set_default!(v, :load₊G, l.Pnom / V2); set_default!(v, :load₊B, l.Qnom / V2)   # GridKit LoadZIP, V_nom = initial voltage
            set_default!(v, :load₊active, 1.0)
        end
        if i == fault_bus
            g, bb = fault_admittance(fault_R, fault_X)
            set_default!(v, :fault₊g, g); set_default!(v, :fault₊b, bb); set_default!(v, :fault₊enable, 0.0)
        end
        set_default!(v, :busbar₊Vbase, bus.kv)
        push!(vertices, v)
    end
    edges_ = edges_of(case)
    circ_edge = Vector{Tuple{Int,Int,Bool}}(undef, length(case.circuits))
    ltemp = Dict{Int,Any}()
    edges = EdgeModel[]
    for (e, (s, d, ks)) in enumerate(edges_)
        t = get!(() -> line_template(length(ks)), ltemp, length(ks))
        em = compile_line(t; src=s, dst=d, name=Symbol("e", e))
        for (slot, k) in enumerate(ks)
            c = case.circuits[k]
            flipped = c.bus1 != s
            circ_edge[k] = (e, slot, flipped)
            Y11, Y12, Y21, Y22 = circuit_Y(c)
            Y = flipped ? (Y22, Y21, Y12, Y11) : (Y11, Y12, Y21, Y22)
            for (nm, y) in zip(("Y11", "Y12", "Y21", "Y22"), Y)
                set_default!(em, Symbol("c$(slot)₊$(nm)r"), real(y))
                set_default!(em, Symbol("c$(slot)₊$(nm)i"), imag(y))
            end
            set_default!(em, Symbol("c$(slot)₊active"), c.inservice ? 1.0 : 0.0)
        end
        push!(edges, em)
    end
    nw = Network(vertices, edges)
    layout = (; edges=edges_, circ_edge, mslot, rslot, gslot,
              gfm_sym=(g, s) -> Symbol("gfm$(gslot[g])₊$(s)"),
              machine_sym=(j, s) -> msym(mslot[j], s),
              renewable_sym=(r, s) -> renewable_param_sym(rslot[r], s),
              is_wind=r -> renewable_is_wind(case.renewables[r]))
    nw, layout
end

"""Parameters and closed-form initial values of machine `m` in slot `a` of vertex `v` (unit_glue.jl)."""
function set_machine!(v, m::Machine, a, bus::Bus, H_scale)
    P, G = machine_defaults(m, a, bus.Vr, bus.Vi; H_scale)
    _apply!(v, P, G)
end
"""Same for GFM unit `g` in slot `a` (REGFM_A1, closed-form steady state `regfm_init`)."""
function set_gfm!(v, g::GFMUnit, a, bus::Bus)
    P, S = regfm_init(g; vr=bus.Vr, vi=bus.Vi)
    pre = "gfm$a"
    _apply!(v, Dict(Symbol(pre, "₊", k) => x for (k, x) in P), Dict(Symbol(pre, "₊", k) => x for (k, x) in S))
end
"""Same for renewable unit `r` in slot `a`."""
function set_renewable!(v, r::Renewable, a, bus::Bus)
    P, G = renewable_defaults(r, a, bus.Vr, bus.Vi)
    _apply!(v, P, G)
end
function _apply!(v, P, G)
    ps = Set(NetworkDynamics.psym(v)); us = Set(NetworkDynamics.sym(v))
    for (k, x) in P
        k in ps || k in us || error("unknown parameter $k of $(v.name)")
        set_default!(v, k, x)
    end
    for (k, x) in G
        k in us && set_guess!(v, k, x)          # algebraic variables eliminated by mtkcompile are skipped
    end
end

"""
    interface_overrides(case, nw, layout) -> Dict

Bus voltages, bus currents and edge-end quantities at the case operating point, as
`initialize_componentwise!` expects them in `default_overrides`.
"""
function interface_overrides(case::Case, nw, layout)
    V = bus_voltage.(case.buses)
    Ibus = zeros(ComplexF64, length(V))
    ov = Dict{Any,Float64}()
    for (e, (s, d, ks)) in enumerate(layout.edges)
        Is = 0.0im; Id = 0.0im
        for k in ks
            c = case.circuits[k]
            I1, I2 = circuit_currents(c, V[c.bus1], V[c.bus2])
            c.bus1 == s ? (Is += I1; Id += I2) : (Is += I2; Id += I1)
        end
        Ibus[s] += Is; Ibus[d] += Id
        ov[EIndex(e, :src₊u_r)] = real(V[s]); ov[EIndex(e, :src₊u_i)] = imag(V[s])
        ov[EIndex(e, :dst₊u_r)] = real(V[d]); ov[EIndex(e, :dst₊u_i)] = imag(V[d])
        ov[EIndex(e, :src₊i_r)] = real(Is); ov[EIndex(e, :src₊i_i)] = imag(Is)
        ov[EIndex(e, :dst₊i_r)] = real(Id); ov[EIndex(e, :dst₊i_i)] = imag(Id)
    end
    for b in case.buses
        i = b.number
        ov[VIndex(i, :busbar₊u_r)] = b.Vr; ov[VIndex(i, :busbar₊u_i)] = b.Vi
        ov[VIndex(i, :busbar₊i_r)] = real(Ibus[i]); ov[VIndex(i, :busbar₊i_i)] = imag(Ibus[i])
    end
    ov
end

"""Component-wise initialization at the case operating point; returns the NWState."""
function initialize_case!(nw, case::Case, layout; tol=1e-7, verbose=false, kwargs...)
    ov = interface_overrides(case, nw, layout)
    initialize_componentwise!(nw; default_overrides=ov, tol, verbose, kwargs...)
    NWState(nw)
end
