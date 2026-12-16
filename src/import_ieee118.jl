"""
    import_system(:ieee118; losses=false, scale_inertia=1.0, kwargs...)

Import the IEEE 118-bus test case as a MetaGraph, in the same way as `import_system(:rtsgmlc)`.
The data and its sources are described in `data/IEEE118/README.md`.

As for the RTS-GMLC:
- generator buses (`:gen`) and synchronous condensers (`:syncon`) are swing nodes, all other
  buses are loads (`:load`),
- the inertia constant of a bus is `scale_inertia` times the sum of the inertia constants
  (`Inertia MJ/MW`) of its machines, without weighting by the machine rating (each bus of the
  IEEE 118 case has at most one machine),
- the line capacity is the rating of the data (`STE Rating`, here the ratings of pglib-opf),
- `losses=false` removes the resistances and balances the power injections (`lossless!`).

Differences to the RTS-GMLC:
- Parallel circuits are merged into one line: admittances and ratings are added. (`add_edge!`
  keeps only the first circuit of a corridor; for the IEEE 118 case this would leave three
  lines overloaded in the steady state.) The case has 7 double circuits, so 186 branches
  give 179 lines.
- The data has no coordinates: the positions are a spring layout (only used for plots).
"""
function import_system(::Val{:ieee118}; losses=false, scale_inertia=1.0, kwargs...)
    @info "Import system IEEE 118"
    data = joinpath(DATA_DIR, "IEEE118")
    bus_data    = CSV.read(joinpath(data, "bus.csv"), DataFrame)
    gen_data    = CSV.read(joinpath(data, "gen.csv"), DataFrame)
    branch_data = CSV.read(joinpath(data, "branch.csv"), DataFrame)

    sort!(bus_data, "Bus ID")
    N = nrow(bus_data)
    g = MetaGraph(N)

    baseP = 100u"MW"
    set_prop!(g, :Pbase, baseP)
    set_prop!(g, :NodeProps, [:n, :id, :type, :H, :Vm, :Vbase,
                              :Va, :Pload, :Pmech, :Q_load, :Q_inj])
    set_prop!(g, :EdgeProps, [:src, :dst, :R, :X, :rating, :id])

    set_prop!(g, 1:N, :id, bus_data."Bus ID")
    set_prop!(g, 1:N, :Vm, bus_data."V Mag"u"pu")
    set_prop!(g, 1:N, :Va, bus_data."V Angle"u"°")
    set_prop!(g, 1:N, :Vbase, bus_data."BaseKV"u"kV")

    set_prop!(g, 1:N, :Pload, bus_data."MW Load"u"MW" / baseP * u"pu")
    set_prop!(g, 1:N, :Q_load, bus_data."MVAR Load"u"MW" / baseP * u"pu")

    for (n, busid) in enumerate(bus_data."Bus ID")
        controltype = bus_data."Bus Type"[n]
        generators = gen_data[gen_data."Bus ID".==busid, ["Category", "MW Inj", "MVAR Inj", "Inertia MJ/MW"]]
        if isempty(generators)
            Pmech = 0.0u"MW" / baseP * u"pu"
            Q_inj = 0.0u"MW" / baseP * u"pu"
        else
            Pmech = sum(generators."MW Inj")u"MW" / baseP * u"pu"
            Q_inj = sum(generators."MVAR Inj")u"MW" / baseP * u"pu"
        end
        set_prop!(g, n, :Pmech, Pmech)
        set_prop!(g, n, :Q_inj, Q_inj)

        if controltype ∈ ("PV", "Ref")
            @assert !isempty(generators) "Bus $busid of type $controltype has no machine"
            inertia = scale_inertia * sum(generators."Inertia MJ/MW")u"MJ/MW"
            @assert !iszero(inertia) "Machine at bus $busid does not have inertia?"
            if all(==("Sync_Cond"), generators."Category")
                @assert iszero(Pmech) "Synchronous condenser at bus $busid injects power?"
                type = :syncon
                set_prop!(g, n, :H, inertia)
            else
                @assert !iszero(Pmech) "Generator at bus $busid does not inject power?"
                type = :gen
                set_prop!(g, n, :H, inertia)
            end
        elseif controltype == "PQ"
            @assert isempty(generators) "Bus $busid of type PQ has a machine"
            type = :load
        else
            error("Found unknown control type $controltype")
        end
        set_prop!(g, n, :type, type)
    end

    # Lines: parallel circuits are merged (admittances and ratings are added).
    idx = Dict(id => n for (n, id) in enumerate(bus_data."Bus ID"))
    lines = Dict{Tuple{Int,Int},Any}()
    for row in eachrow(branch_data)
        src, dst = minmax(idx[row."From Bus"], idx[row."To Bus"])
        Y = 1 / (row."R" + im * row."X")
        rating = row."STE Rating" / ustrip(u"MW", baseP)
        if haskey(lines, (src, dst))
            l = lines[(src, dst)]
            lines[(src, dst)] = (; Y = l.Y + Y, rating = l.rating + rating, id = string(l.id, "+", row."UID"))
        else
            lines[(src, dst)] = (; Y, rating, id = string(row."UID"))
        end
    end
    for (src, dst) in sort(collect(keys(lines)))
        l = lines[(src, dst)]
        Z = 1 / l.Y
        add_edge!(g, src, dst, Dict(:R => real(Z)u"pu", :X => imag(Z)u"pu",
                                    :rating => l.rating * u"pu", :id => l.id))
    end

    # no coordinates in the data: spring layout with a fixed seed (positions are used for plots only)
    set_prop!(g, 1:nv(g), :pos, spring(g.graph; seed=1))

    losses || lossless!(g)
    set_missing_props!(g; kwargs...)

    return g
end
