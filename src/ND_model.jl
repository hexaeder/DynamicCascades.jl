"""
Definition of NetworkDynamics.jl models for dynamic line and node failures using callbacks.
"""

using NetworkDynamics
using Unitful: @u_str
using ModelingToolkit
using ModelingToolkit: D_nounits as Dt, t_nounits as t
using OrdinaryDiffEq
# using OrdinaryDiffEqTsit5
using SciMLNLSolve
using MetaGraphs
using SparseArrays: sparse


export simulate, nd_model_and_CB!, steadystate, jacobian_prototype
export SwingDynLoadModel, SwingDynLoadModel_change_Pmech_only, SwingDynLoadModel_change_to_BH_only
export SwingDynLoadModel_fail_GFL_generation


###
### Models
###

@mtkmodel DynLoad begin
    @variables begin
        θ(t) = 0.0, [description = "Voltage angle", output=true]
        Pel(t), [description = "Electical power flowing from network into node", input=true]
        Pinj(t), [description = "Electical power injected into network"]
    end
    @parameters begin
        τ = 1.0, [description = "dyn load time constant"]
        Pload = 1.0, [description = "Load Power"]
    end
    @equations begin
        Dt(θ) ~ 1/τ * (-Pload + Pel)
        Pinj ~ -Pel
    end
end

@mtkmodel SwingDynLoad begin
    @variables begin
        θ(t) = 0.0, [description = "Voltage angle", output=true]
        ω(t) = 0.0, [description = "Rotor angular frequency"]
        Pel(t), [description = "Electical power flowing from network into node", input=true]
        Pinj(t), [description = "Electical power injected into network"]
        f(t), [description = "Rotor frequency"]
        ΔP(t), [description = "Power to be compensated at node: Pmech - Pload + Pel"]
    end
    @parameters begin
        M = 1, [description = "Inertia"]
        D = 1, [description = "Damping"]
        Pmech = 1.0, [description = "Mechanical Power"]
        τ = 1.0, [description = "dyn load time constant"]
        Pload = 1.0, [description = "Load Power"]
        # parameters for callback
        node_swing_stat = 1, [description = """ indicates node type: 
                                                1: swing node
                                                0: full failure (inertia failure and power failure)
                                                2: inertia failure
                                                3: power failure """]
        ωmax = Inf, [description = "Maximum rotor frequency, used in callback"]
    end
    @equations begin
        #= #NOTE depending on `node_swing_stat`, `Pmech` is set to zero in CB. `Pmech` is
        kept in the follwing equations to allow changing `Pmech` to other values than zero 
        without changing these equations.=#
        Dt(θ) ~ ifelse((node_swing_stat == 1) | (node_swing_stat == 3),
            ω,                          # gen mode
            1/τ * (Pmech - Pload + Pel) # load mode, # NOTE Pmech is set to zero in CB
        )
        Dt(ω) ~ ifelse((node_swing_stat == 1) | (node_swing_stat == 3),
            1/M * (Pmech - Pload - D*ω + Pel), # gen mode
            0.0                                # load mode
        )
        Pinj ~ -Pel
        f ~ ω/(2π)
        ΔP ~ Pmech - Pload + Pel
    end
end

#= Same variables, parameters and equations as `SwingDynLoad`, plus the parameter `s`. `s`
does not appear in the equations: it is used by the callback of
`SwingDynLoadModel_fail_GFL_generation`. =#
@mtkmodel SwingDynLoadGFL begin
    @variables begin
        θ(t) = 0.0, [description = "Voltage angle", output=true]
        ω(t) = 0.0, [description = "Rotor angular frequency"]
        Pel(t), [description = "Electical power flowing from network into node", input=true]
        Pinj(t), [description = "Electical power injected into network"]
        f(t), [description = "Rotor frequency"]
        ΔP(t), [description = "Power to be compensated at node: Pmech - Pload + Pel"]
    end
    @parameters begin
        M = 1, [description = "Inertia"]
        D = 1, [description = "Damping"]
        Pmech = 1.0, [description = "Mechanical Power"]
        τ = 1.0, [description = "dyn load time constant"]
        Pload = 1.0, [description = "Load Power"]
        s = 0.0, [description = "Grid-following generation that is balanced by load at the same node (overlap), used in callback"]
        # parameters for callback
        node_swing_stat = 1, [description = """ indicates node type: 
                                                1: swing node
                                                0: full failure (inertia failure and power failure)"""]
        ωmax = Inf, [description = "Maximum rotor frequency, used in callback"]
    end
    @equations begin
        Dt(θ) ~ ifelse(node_swing_stat == 1,
            ω,                          # gen mode
            1/τ * (Pmech - Pload + Pel) # load mode, # NOTE Pmech is set to zero in CB
        )
        Dt(ω) ~ ifelse(node_swing_stat == 1,
            1/M * (Pmech - Pload - D*ω + Pel), # gen mode
            0.0                                # load mode
        )
        Pinj ~ -Pel
        f ~ ω/(2π)
        ΔP ~ Pmech - Pload + Pel
    end
end

@mtkmodel StaticPowerLine begin
    @variables begin
        srcθ(t), [description = "voltage angle at src end", input=true]
        dstθ(t), [description = "voltage angle at dst end", input=true]
        P(t), [description = "active power flow towards node at dst end", output=true]
        Δθ(t), [description = "voltage angle difference"]
        S(t), [description = "apparent power flow towards node at dst end"]
    end
    @parameters begin
        srcV = 1.0, [description = "voltage magnitude at src end"]
        dstV = 1.0, [description = "voltage magnitude at dst end"]
        # NOTE Its not possible to pass `Y` directly as ModelingToolkit’s @parameters must be real-valued
        K = 3.0, [description = "coupling `K = - srcV * dstV * imag(Y)`"]
        Yabs = 1.0, [description = "admittance magnitude `Yabs = abs(Y)`"]
        # parameters for callback
        line_stat = 1, [description = "If 1, the line is active, if 0, it is tripped"]
        rating = Inf, [description = "apparent power line rating"]
    end
    @equations begin
        Δθ ~ srcθ - dstθ
        P ~ line_stat * K * sin(Δθ) 
        # S ~ line_stat*K*√(2 - 2*cos(Δθ)) # this works only for srcV=dstV=1 (:wattsstrogatz)
        S ~ line_stat * max(srcV, dstV) * Yabs * √(srcV^2 + dstV^2 - 2*srcV*dstV*cos(Δθ))
    end
end

#= TODO Reduce code duplification in `SwingDynLoadModel`, `SwingDynLoadModel_change_Pmech_only` 
and `SwingDynLoadModel_change_to_BH_only` by defining different `affect`-functions.=#
function SwingDynLoadModel(; vidx=nothing, kwargs...)
    model = SwingDynLoad(name = :swing_dyn_load; kwargs...)
    vm = VertexModel(model, [:Pel], [:θ])
    !isnothing(vidx) && set_graphelement!(vm, vidx)

    # define callback, but only if :ωmax != Inf
    get_default(vm, :ωmax) == Inf && return vm

    cond = ComponentCondition([:ω], [:ωmax]) do u, p, t
        abs(u[:ω]) - p[:ωmax]
    end
    affect = ComponentAffect([:ω], [:node_swing_stat,:Pmech]) do u, p, ctx
        println("Vertex $(ctx.vidx) tripped at t=$(ctx.integrator.t)")
        u[:ω] = 0.0
        p[:node_swing_stat] = 0
        p[:Pmech] = 0
    end
    cb = ContinousComponentCallback(cond, affect)
    set_callback!(vm, cb)
    vm
end

# not setting Pmech=0 in CB 
function SwingDynLoadModel_change_to_BH_only(; vidx=nothing, kwargs...)
    model = SwingDynLoad(name = :swing_dyn_load_change_to_BH_only; kwargs...)
    vm = VertexModel(model, [:Pel], [:θ])
    !isnothing(vidx) && set_graphelement!(vm, vidx)

    # define callback, but only if :ωmax != Inf
    get_default(vm, :ωmax) == Inf && return vm

    cond = ComponentCondition([:ω], [:ωmax]) do u, p, t
        abs(u[:ω]) - p[:ωmax]
    end
    affect = ComponentAffect([:ω], [:node_swing_stat]) do u, p, ctx
        println("Vertex $(ctx.vidx): Node changed to BH (Pmech kept constant) at t=$(ctx.integrator.t)")
        u[:ω] = 0.0
        p[:node_swing_stat] = 2
    end
    cb = ContinousComponentCallback(cond, affect)
    set_callback!(vm, cb)
    vm
end

function SwingDynLoadModel_change_Pmech_only(; vidx=nothing, kwargs...)
    model = SwingDynLoad(name = :swing_dyn_load_change_Pmech_only; kwargs...)
    vm = VertexModel(model, [:Pel], [:θ])
    !isnothing(vidx) && set_graphelement!(vm, vidx)

    # define callback, but only if :ωmax != Inf
    get_default(vm, :ωmax) == Inf && return vm

    cond = ComponentCondition([:ω], [:ωmax]) do u, p, t
        abs(u[:ω]) - p[:ωmax]
    end
    affect = ComponentAffect([:ω], [:node_swing_stat,:Pmech]) do u, p, ctx
        if p[:node_swing_stat] != 3
            println("Vertex $(ctx.vidx): Pmech=$(p[:Pmech]) set to Pmech=0 at t=$(ctx.integrator.t)")
            p[:node_swing_stat] = 3
            p[:Pmech] = 0
        end
    end
    cb = ContinousComponentCallback(cond, affect)
    #= #TODO Stop triggering CB at downcrossing (at the moment not implemented in NetworkDynamics.jl)
    `cb = ContinousComponentCallback(cond, affect; affect_neg! = nothing)` results in
    `ERROR: ArgumentError: affect_neg! not supported yet. Please raise issue.` 
    =#
    set_callback!(vm, cb)
    vm
end

"""
    SwingDynLoadModel_fail_GFL_generation(; fail_GFL_generation=true, kwargs...)

Node model in which a node failure also disconnects the grid-following generation of the
node. As in `SwingDynLoadModel`, a node that reaches the frequency bound `ωmax` loses its
inertia and its grid-forming injection (`Pmech = 0`) and becomes a dynamic load.

`Pload` is the net grid-following consumption of the node, `Pload = -P_GFL`. It is split
into a generation part and a load part,

    P_GFL = P_GFL_generation + P_GFL_loads,
    P_GFL_generation = max(P_GFL, 0) + s,    P_GFL_loads = min(P_GFL, 0) - s,    s ≥ 0.

The parameter `s` is the grid-following generation that is balanced by the same amount of
load at the node. The sum is `P_GFL` for every `s`, so the intact network does not depend
on `s`. The node failure sets `P_GFL_generation = 0`, i.e. `P_GFL = min(P_GFL, 0) - s`.
In terms of the stored parameter:

    Pload -> max(Pload, 0) + s

`s` is taken from the node property `:s` of the network (see `nd_model_and_CB!`), default 0.

`fail_GFL_generation=false` leaves `Pload` unchanged in a node failure. The model then
does the same as `SwingDynLoadModel`; this is used to test the model.
"""
function SwingDynLoadModel_fail_GFL_generation(; vidx=nothing, fail_GFL_generation=true, kwargs...)
    model = SwingDynLoadGFL(name = :swing_dyn_load_fail_GFL_generation; kwargs...)
    vm = VertexModel(model, [:Pel], [:θ])
    !isnothing(vidx) && set_graphelement!(vm, vidx)

    # define callback, but only if :ωmax != Inf
    get_default(vm, :ωmax) == Inf && return vm

    cond = ComponentCondition([:ω], [:ωmax]) do u, p, t
        abs(u[:ω]) - p[:ωmax]
    end
    affect = ComponentAffect([:ω], [:node_swing_stat, :Pmech, :Pload, :s]) do u, p, ctx
        #= A node fails only once. `ContinousComponentCallback` also calls the affect at a
        downcrossing of the condition (see `SwingDynLoadModel_change_Pmech_only`). Without
        this check `s` could be added to `Pload` a second time. =#
        if p[:node_swing_stat] == 1
            Pload_before = p[:Pload]
            u[:ω] = 0.0
            p[:node_swing_stat] = 0
            p[:Pmech] = 0
            if fail_GFL_generation
                p[:Pload] = max(p[:Pload], 0.0) + p[:s]
            end
            println("Vertex $(ctx.vidx) tripped at t=$(ctx.integrator.t): Pload=$(Pload_before) set to Pload=$(p[:Pload])")
        end
    end
    cb = ContinousComponentCallback(cond, affect)
    set_callback!(vm, cb)
    vm
end

#= #NOTE Maybe redundant to have separate load model.
Instead use `SwingDynLoadModel` with `p[:node_swing_stat] = 0` 
On the other hand it is conceptually more straightforward
to use a different model for a node that can not fail.
=#
function DynLoadModel(; vidx=nothing, kwargs...)
    model = DynLoad(name = :load; kwargs...)
    vm = VertexModel(model, [:Pel], [:θ])
    !isnothing(vidx) && set_graphelement!(vm, vidx)
    vm
end

function Line(; src=nothing, dst=nothing, kwargs...)
    model = StaticPowerLine(name = :line; kwargs...)
    em = EdgeModel(model, [:srcθ], [:dstθ], AntiSymmetric([:P]))
    !isnothing(src) && set_graphelement!(em, src => dst)

    # define callback, but only if :rating != Inf
    get_default(em, :rating) == Inf && return em

    cond = ComponentCondition([:S], [:rating]) do u, p, t
        u[:S] - p[:rating]
    end
    affect = ComponentAffect([], [:line_stat]) do u, p, ctx
        println("Line $(ctx.eidx) tripped at t=$(ctx.integrator.t)")
        p[:line_stat] = 0
    end
    cb = ContinousComponentCallback(cond, affect)
    set_callback!(em, cb)
    em
end

###
### main entry point
###

"""
Choice of ODE solver 
  - `solver = Rodas4P()` see test_new_ND/tests_new_ND.jl for solver choice
  - `solverargs` see test_new_ND/tests_new_ND.jl
  - NOTE With AutoTsit5(Rodas4P()) the CB `TerminateSelectiveSteadyState` does not
    fire. This is probably as `dt` gets too large with higher order stiff solvers (see
    https://docs.sciml.ai/DiffEqDocs/stable/solvers/ode_solve/#Stiff-Problems)

Reusing the `Network` object
  - `nw = nothing`: by default the NetworkDynamics.jl `Network` is built in every call.
    Building it is expensive (about 1.4 s for WS with N=100, 0.65 s for RTS-GMLC) and
    it only depends on `network`, `graph`, `gen_model`, `trip_lines`, `trip_nodes` and
    `freq_bound`. When many cascades of the same parameter set are simulated (e.g.
    one per initially failing line), build it once with `nd_model_and_CB!` and pass it
    as `nw`. In that case the kwargs `graph`, `gen_model`, `trip_lines`, `trip_nodes`
    and `freq_bound` of `simulate` are NOT used: they have to be passed to
    `nd_model_and_CB!`. `nw` is left unchanged by `simulate`, also if `simulate` throws.

Sparse Jacobian
  - `jac_prototype = nothing`: by default the Jacobian is a dense matrix. Pass
    `jac_prototype = jacobian_prototype(nw)` to compute and factorize it as a sparse
    matrix. Combine this with a sparse linear solver, e.g.
    `solver = Rodas4P(linsolve=KLUFactorization())` (`using LinearSolve`).
    The sparse path solves the same equations, but the linear systems are solved in a
    different order of operations. The trajectories therefore agree with the dense
    path only up to the solver tolerance, not bit by bit (see `jacobian_prototype`).
"""
function simulate(network;
    verbose=true,
    graph=network.graph,
    gen_model=SwingDynLoadModel,
    x_static=steadystate(network; graph=graph, verbose, zeroidx=1),
    initial_fail=Int[], # multiple failures at once implented, e.g. initial_fail=[1,27]
    failtime=0.1,
    tspan=(0., 100000.),
    trip_lines = :dynamic,
    trip_nodes = :dynamic,
    freq_bound = 1.0,
    t_stop_CBs = Float64[], # allows to switch off line and node failure CBs at `t_stop_CBs`
    terminate_steady_state=true,
    solver = Rodas4P(),
    solverargs = (;reltol=1e-8, abstol=1e-6),
    warn=true,
    nw=nothing, # prebuilt `Network`, see docstring
    jac_prototype=nothing # sparsity pattern of the Jacobian, see docstring
    )

    if isnothing(nw)
        nw = nd_model_and_CB!(network; 
                graph=graph,
                gen_model=gen_model,
                trip_lines=trip_lines,
                trip_nodes=trip_nodes,
                freq_bound=freq_bound)
    end

    ###
    ### checks
    ### 

    #= Check if network is power balanced (this is also checked before creating `nw` when
    importing the MetaGraph network in import_rtsgmlc.jl), s. Schmierzettel 7b.=#
    p = NWParameter(nw)
    @assert isapprox(
        sum(p.v[map(idx -> idx.compidx, vpidxs(nw, :, "Pload")), :Pload]),
        sum(p.v[map(idx -> idx.compidx, vpidxs(nw, :, "Pmech")), :Pmech]), atol=1e-8)
        
    # check if initial loads exceed rating (this could also be done directly in the CB (s. MM HW [2025-03-24 Mo]))  
    s0 = NWState(nw, x_static, pflat(NWParameter(nw)))
    for i in 1:ne(nw)
        if s0[EIndex(i, :S)] > s0[EIndex(i, :rating)]
            error("At least line $i exceeds the apparent power rating.")
        end
    end

    ###
    ### set initial perturbation CB
    ###
    #= The initial perturbation CB below overwrites the overload CB of the initially failing
    lines. The overwritten CBs are stored here and restored after `solve`, so that a `nw`
    that is passed in can be reused for the next cascade. =#
    overwritten_cbs = [NetworkDynamics.has_callback(nw[EIndex(i)]) ? NetworkDynamics.get_metadata(nw[EIndex(i)], :callback) : nothing for i in initial_fail]
    #= `try`/`finally`: the CBs are restored also if anything between here and the end of
    `solve` throws, so that a `nw` that is passed in is never left with the initial
    perturbation CB on a line. =#
    sol = try
        if !isempty(initial_fail)
            # set initial perturbation CB
            init_perturb = PresetTimeComponentCallback(failtime,
                ComponentAffect([], [:line_stat]) do u, p, ctx
                    println("Shutdown line $(ctx.eidx) at t=$(ctx.integrator.t)")
                    p[:line_stat] = 0
                end
            )
            # set_callback!(nw[EIndex(initial_fail)], init_perturb)
            for i in initial_fail
                set_callback!(nw[EIndex(i)], init_perturb)
            end
        end

        ###
        ### solve ODE problem
        ###
        min_t = isempty(initial_fail) ? nothing : failtime+eps(failtime)
        cbs = CallbackSet(get_callbacks(nw), TerminateSelectiveSteadyState(nw;min_t))

        ## Allow switching off CBs at time `t_stop_CBs`
        if !isempty(t_stop_CBs)
            # `affect!` function 
            function set_rating_and_ωmax_to_Inf!(integrator)
                println("Switching off line and node failure CBs by setting `rating = ωmax = Inf` at t=$(integrator.t)")
                p = NWParameter(integrator) # get indexable parameter object
                p.v[:, :ωmax] .= Inf
                p.e[:, :rating] .= Inf
                auto_dt_reset!(integrator)
                save_parameters!(integrator)
                nothing
            end
            stop_cb = PresetTimeCallback(t_stop_CBs, integrator->set_rating_and_ωmax_to_Inf!(integrator));
            cbs = CallbackSet(stop_cb, cbs)
        end

        #= `ODEFunction(nw)` instead of `nw`: With `ODEProblem(nw, ...)` SciMLBase wraps the RHS
        (`AutoSpecialize`) and the Rosenbrock solvers then compute the Jacobian with ForwardDiff
        chunk size 1, i.e. with one RHS evaluation per state. With an explicit `ODEFunction` the
        default chunk size (12) is used. The trajectories are identical. =#
        prob = ODEProblem(ODEFunction(nw; jac_prototype=jac_prototype), uflat(s0), tspan, pflat(s0), callback=cbs);
        solve(prob, solver; solverargs...);
    finally
        # restore the CBs of the initially failing lines (see above)
        for (i, cb) in zip(initial_fail, overwritten_cbs)
            isnothing(cb) ? NetworkDynamics.delete_metadata!(nw[EIndex(i)], :callback) : set_callback!(nw[EIndex(i)], cb)
        end
    end

    if terminate_steady_state
        if sol.t[end] < tspan[2]
            verbose && println("Terminated on steady state at $(sol.t[end])")
        else
            warn && @warn "Did not reach steady state!"
        end
    end

    return sol
end

function simulate(exp_name_date, task_id, initial_fail; kwargs...)

    ###
    ### read in parameters, graphs and steady states
    ###
    df_config = DataFrame(CSV.File(joinpath(exp_dir(exp_name_date), "config.csv")))

    # load parameters, network (=MetaGraph object with associated parametes) and  graph (=mathematical graph)
    if exp_name_date[1:2] == "WS" 
        _,_,_,_,_,_,_,_,_,_,_,_,freq_bound,trip_lines,trip_nodes,_,_ = get_network_args_stripped(df_config, task_id)

        # load network
        network = import_system_wrapper(df_config, task_id)

        # adjust filepaths 
        df_config[!, :filepath_graph] = replace.(df_config[!, :filepath_graph],"/home/brandner/MA_data/results_NB" => abspath(@__DIR__, "..", "simulation_results"))
        # df_config[!, :filepath_steady_state] = replace.(df_config[!, :filepath_steady_state],"/home/brandner/MA_data/results_NB" => abspath(@__DIR__, "..", "simulation_results"))
        # df_config[!, :filepath_power_injections] = replace.(df_config[!, :filepath_power_injections],"/home/brandner/MA_data/results_NB" => abspath(@__DIR__, "..", "simulation_results"))

        #= #HACK `import_system_wrapper` generates `networks`, which is a MetaGraph using `watts_strogatz`.
        `watts_strogatz` generates different graphs for different versions of its package (for the same seeds).
        We need `network` as the power injections are saved in the MetaGraph object.
        Thus, in order to use the same mathematical graph across different package versions for the `watts_strogatz`
        function, we do not use `network.graph` for the graph but load the graph from the file.=#
        # load graph
        graph = loadgraph(df_config[task_id,:filepath_graph])

        simulations_executed_with_new_ND = false # when using `preprocess_WS` in experiment
        if simulations_executed_with_new_ND == true
            # load steady state # NOTE Be cautious: States are ordered differently in old/new ND. 
            steady_state_dict  = CSV.File(df_config[task_id,:filepath_steady_state])
            x_static = steady_state_dict[:SteadyState]

            # read in power injections 
            power_injections_dict = CSV.File(df_config[task_id,:filepath_power_injections])
            set_prop!(network, 1:nv(network), :Pmech, power_injections_dict[:Pmech])
            set_prop!(network, 1:nv(network), :Pload, power_injections_dict[:Pload])
        end

    elseif exp_name_date[1:3] == "RTS"
        _,_,_,freq_bound,trip_lines,trip_nodes,_,_ = RTS_get_network_args_stripped(df_config, task_id)
        network = RTS_import_system_wrapper(df_config, task_id)
        graph = network.graph
        simulations_executed_with_new_ND = false # HACK RTS is implemented in new ND.
    end

    sol = simulate(network;
        graph=graph,
        x_static= simulations_executed_with_new_ND ? x_static : steadystate(network; graph=graph, zeroidx=1),
        initial_fail=initial_fail,
        trip_lines=trip_lines,
        trip_nodes=trip_nodes,
        freq_bound=freq_bound,
        kwargs...
        )

    return sol
end

###
### functions called by `simulate`
###

function nd_model_and_CB!(network::MetaGraph;
        graph=network.graph,
        gen_model=SwingDynLoadModel,
        trip_lines = :none,
        trip_nodes = :none,
        freq_bound = 1.0
        )

    ###
    ### get parameters
    ### 
    set_inertia!(network) # for the WS network it does not add node parameters
    set_admittance!(network) # NOTE this is needed for WS network as well!

    ###
    ### build NetworkDynamics.jl Network
    ###

    # set node failure mode
    trip_nodes == :dynamic ? ωmax = freq_bound*2π : ωmax = Inf # This is a global node property

    # loop over vertices and assign vertex models & parameter
    vm_array = VertexModel[]
    for i in 1:nv(network)
        Pload = ustrip(u"pu", get_prop(network, i, :Pload))
        τ = ustrip(u"s", get_prop(network, i, :timeconst))
        type = get_prop(network, i, :type)
        if type == :gen || type == :syncon
            M = ustrip(u"s^2", get_prop(network, i, :_M))
            γ = ustrip(u"s", get_prop(network, i, :damping))
            Pmech = ustrip(u"pu", get_prop(network, i, :Pmech))
            #= Node property `:s` (only set for `SwingDynLoadModel_fail_GFL_generation`): the
            grid-following generation that is balanced by load at the same node. =#
            gfl = has_prop(network, i, :s) ? (; s=ustrip(u"pu", get_prop(network, i, :s))) : (;)
            vm = gen_model(; M=M, D=γ, τ=τ, ωmax=ωmax, Pmech=Pmech, Pload=Pload, gfl...)
        elseif type == :load
            vm = DynLoadModel(τ=τ,Pload=Pload) 
        else
            error("The node type :$type is not defined!")
        end
        # set positions for plotting
        set_position!(vm, get_prop(network, i, :pos))
        push!(vm_array, vm)
    end

    # loop over edges and assign edge parameters
    em_array = EdgeModel[]
    for e in edges(network)
        # set coupling: K = srcV * dstV / X = - srcV * dstV * imag(Y) , with 1/X = - Im(Y), X: reactance
        srcV = ustrip(u"pu", get_prop(network, e.src, :Vm))
        dstV = ustrip(u"pu", get_prop(network, e.dst, :Vm))
        Y = get_prop(network, e, :_Y)
        K = - srcV * dstV * imag(Y)
        set_prop!(network, e, :_K, K)
        Yabs = abs(Y)
        # set line failure mode and rating
        trip_lines == :dynamic ? rating = ustrip(u"pu", get_prop(network, e, :rating)) : rating = Inf 
        em = Line(srcV=srcV, dstV=dstV, K=K, Yabs=Yabs, rating=rating)
        push!(em_array, em)
    end

    # generate `Network` object
    return nw = Network(graph, vm_array, em_array)
end

"""
    jacobian_prototype(nw::Network)

Sparsity pattern of the Jacobian of the network ODE, to be passed to `simulate` as
`jac_prototype`. Returns a sparse matrix with a (structural) non-zero wherever the
derivative of state `a` can depend on state `b`:

  1. the states of a vertex depend on all states of the same vertex (`θ`, and `ω` for
     swing nodes),
  2. the states of a vertex depend on the voltage angle `θ` of every vertex it shares a
     line with. The lines are static: the flow on a line is a function of the two
     adjacent angles only.

This holds for every state of the cascade (failed lines, failed nodes, all node models
in this file), so the pattern contains the true Jacobian at all times. Entries of the
pattern that are zero in the true Jacobian (e.g. for a tripped line) do no harm.

With the pattern the solver can use a sparse LU factorization. The Jacobian then needs one
RHS evaluation per colour of the pattern instead of one per chunk of states (fewer for the
WS networks with N=100, the same number for RTS-GMLC).

NOTE The pattern has to contain the true Jacobian: nothing checks this at runtime, and a
missing entry makes the solver slow or wrong without an error. After changing a node or
line model, compare the pattern with the Jacobian computed by automatic differentiation.
"""
function jacobian_prototype(nw)
    # flat indices of all states of vertex `i` and of its voltage angle
    states(i) = Int[SII.variable_index(nw, VIndex(i, s)) for s in NetworkDynamics.sym(nw[VIndex(i)])]
    θ(i) = SII.variable_index(nw, VIndex(i, :θ))

    rows = Int[]; cols = Int[]
    for i in 1:nv(nw) # 1. own states
        for a in states(i), b in states(i)
            push!(rows, a); push!(cols, b)
        end
    end
    for e in nw.im.edgevec # 2. angles of the adjacent vertices (both directions)
        for (i, j) in ((e.src, e.dst), (e.dst, e.src)), a in states(i)
            push!(rows, a); push!(cols, θ(j))
        end
    end
    n = NetworkDynamics.dim(nw)
    return sparse(rows, cols, ones(length(rows)), n, n)
end

function set_inertia!(network::MetaGraph)
    for v in vertices(network)
        if has_prop(network, v, :_M)
            continue
        elseif has_prop(network, v, :H)
            ω0 = 2π * 50u"1/s" # angular frequency
            H = get_prop(network, v, :H)
            M = upreferred((2H)/ω0)
            # M = upreferred(H/(2ω0)) # old code
            set_prop!(network, v, :_M, M)
        end
    end
end

function set_admittance!(network::MetaGraph)
    R::Vector{Float64} = get_prop(network, edges(network), :R)
    X::Vector{Float64} = get_prop(network, edges(network), :X)
    Y = 1 ./ (R .+ im .* X)
    set_prop!(network, edges(network), :_Y, Y)
end


"""
# Arguments
- `zeroidx::Integer=nothing`: If this flag is set, this shifts the phase angle
at all nodes by the phase angle of the node with index `zeroidx`.
- `relax_init_guess` If set to `true` initial guess (array of zeros) is replaced
by relaxing the network into a steady state, which is then taken as initial guess for 
fixpoint solver.
"""
function steadystate(network;
    verbose=false,
    graph=network.graph,
    zeroidx=nothing,
    res_tol=1e-7,
    relax_init_guess = false,
    problem=SteadyStateProblem,
    solver=NLSolveJL(),
    solverargs=(;)
    )     
    verbose && println("Find steady state...")

    #= The CBs do not affect the steady state of the system.
    This is why the default kwargs of `nd_model_and_CB` are set to `trip_lines = :none` 
    and `trip_nodes = :none` which implies `ωmax = Inf` and `rating = Inf`.=#
    nw = nd_model_and_CB!(network; graph=graph)
    s = NWState(nw)
    x0_init_guess = uflat(s)
    if relax_init_guess == true
        prob = ODEProblem(nw, uflat(s), (0., 10000.), pflat(s), callback=TerminateSelectiveSteadyState(nw; tol=1e-12));
        sol = solve(prob, Rodas4P(); reltol=1e-12, abstol=1e-12);
        x0_init_guess = sol[end]
    end
    p = pflat(s)
    x0 = solve(problem(nw, x0_init_guess, p), solver; solverargs...) # `uflat(s)` creates vector of zeros
    #= `s0` is needed in order to access the symbolic vertex indices that have a θ-state.
    In this model all vertices have a θ-state, however `uflat(s0)` returns the states ordered by 
    the different vertex models/components. So here one cannot modify `x0.u` directly. =#
    s0 = NWState(s, x0.u, p) # `NWState` object with steady state
    x_static = uflat(s0)

    θidx = map(idx -> idx.compidx, vidxs(s, :, "θ"))
    if zeroidx !== nothing
        offset = s0.v[θidx[zeroidx],:θ]
        s0.v[θidx,:θ] .-= offset
        x_static = uflat(s0)
        @assert iszero(s0.v[θidx[zeroidx],:θ])
    end

    #= In order to avoid a n*2π phase shift that leads to the same physical system but allows
    different steady states, the steady state is restricted into [-π,π].=#
    ex = extrema(s0.v[θidx,:θ])
    if ex[1] < -π || ex[2] > π
        error("Steadystate: θ ∈ $ex, consider projecting into [-π,π]!")
    end

    residuum = issteadystate(nw, x_static)
    @assert residuum < res_tol "No steady state found: maximum(abs.(dx))=$residuum"

    return x_static 
end

# checks if LHS of ODE is close to zero.
function issteadystate(nw, x_static)
    dx = similar(x_static)
    nw(dx, x_static, pflat(NWState(nw)), 0.0) # Rate of change (derivative) of each state variable storing it in `dx`.
    return maximum(abs.(dx))
end


using SymbolicIndexingInterface: SymbolicIndexingInterface as SII
function TerminateSelectiveSteadyState(nw; min_t = nothing, tol=1e-6)
    #= `vidxs(nw, :, "ω")` returns symbolic index of vertex IF it has a state ω. This is needed for
    networks with node models that do not have a state \omega.
    For WS (with a single node model that has a ω stat) one can alternatively use 
    `ω_idxs = SII.variable_index.(nw, VIndex(1:nv(nw), :ω))`=#
    ω_idxs = SII.variable_index(nw, vidxs(nw, :, "ω"))

    condition = (u, t, integrator) -> begin
        if !isnothing(min_t) && t <= min_t
            return false
        end

        # getting internal cache vector containing elements of `integrator.u`
        du = first(get_tmp_cache(integrator))
        # writing the current derivative at t into `du`
        # see https://docs.sciml.ai/DiffEqDocs/dev/basics/integrator/#SciMLBase.get_du!
        DiffEqBase.get_du!(du, integrator)
        for i in eachindex(ω_idxs)
            if abs(du[ω_idxs[i]]) > tol
                return false
            end
        end
        return true
    end
    affect! = (integrator) -> terminate!(integrator)
    DiscreteCallback(condition, affect!; save_positions = (true, false))
end
# less performant:
# function TerminateSelectiveSteadyState(; min_t = nothing)
#     condition = (u, t, integrator) -> begin
#         if !isnothing(min_t) && t <= min_t
#             return false
#         end
# 
#         # getting internal cache vector containing elements of `integrator.u`
#         du = first(get_tmp_cache(integrator))
#         # writing the current derivative at t into `du`
#         # see https://docs.sciml.ai/DiffEqDocs/dev/basics/integrator/#SciMLBase.get_du!
#         DiffEqBase.get_du!(du, integrator)
#         nw = NetworkDynamics.extract_nw(integrator)
#         du_state = NWState(nw, du)
#         for i in 1:nv(nw)
#             if abs(du_state.v[i, :ω]) > 1e-6
#                 return false
#             end
#         end
#         return true
#     end
#     affect! = (integrator) -> terminate!(integrator)
#     DiscreteCallback(condition, affect!; save_positions = (true, false))
# end