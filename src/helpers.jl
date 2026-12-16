"""
helpers functions
"""

using Serialization

###
### helper functions used by WS- and RTS-job array framework
###

## Watts-Strogatz
export get_network_args, import_system_wrapper, get_network_args_stripped, string_network_args, string_metagraph_args

function get_network_args(df::DataFrame, task_id::Int)
    N=df[task_id,:N_nodes]
    k=df[task_id,:k]
    β=df[task_id,:β]
    graph_seed=df[task_id,:graph_seed]
    μ=df[task_id,:μ]
    σ=df[task_id,:σ]
    distr_seed=df[task_id,:distr_seed]
    K=df[task_id,:K]
    α=df[task_id,:α]
    M=df[task_id,:inertia_values]*1u"s^2"
    γ=df[task_id,:γ]*1u"s"
    τ=df[task_id,:τ]*1u"s"
    freq_bound=df[task_id,:freq_bounds]
    trip_lines=Symbol(eval(Meta.parse(string(df[task_id,:failure_modes])))[1])
    trip_nodes=Symbol(eval(Meta.parse(string(df[task_id,:failure_modes])))[2])
    init_pert=Symbol(df[task_id,:init_pert])
    ensemble_element=df[task_id,:ensemble_element]

    return N,k,β,graph_seed,μ,σ,distr_seed,K,α,M,γ,τ,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element
end

# `graph`: use this graph instead of generating one from `graph_seed` (see `import_system(:wattsstrogatz)`)
function import_system_wrapper(df::DataFrame, task_id::Int; graph=nothing)
    N,k,β,graph_seed,μ,σ,distr_seed,K,α,M,γ,τ,_,_,_,_,_ = get_network_args(df, task_id)
    return import_system(:wattsstrogatz; N=N, k=k, β=β, graph_seed=graph_seed,
        μ=μ, σ=σ, distr_seed=distr_seed, K=K, α=α, M=M, γ=γ, τ=τ, graph=graph)
end

#= #NOTE see `get_network_args`: Rather do `get_network_args` without units and use another function like get_network_args_with units
# This way units are added and removed again. =#
# Removing units.
function get_network_args_stripped(df::DataFrame, task_id::Int)
    N,k,β,graph_seed,μ,σ,distr_seed,K,α,M_,γ_,τ_,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element = get_network_args(df, task_id)
    M = ustrip(u"s^2", M_)
    τ = ustrip(u"s", τ_)
    γ = ustrip(u"s", γ_)
    return N,k,β,graph_seed,μ,σ,distr_seed,K,α,M,γ,τ,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element
end

function string_network_args(df::DataFrame, task_id::Int)
    N,k,β,graph_seed,μ,σ,distr_seed,K,α,M,γ,τ,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element = get_network_args_stripped(df, task_id)
    # experiments with the parameter `s_mean` (see `preprocess_WS`) have it at the end of the name
    s_mean = "s_mean" in names(df) ? ",s_mean=$(df[task_id,:s_mean])" : ""
    return "trip_lines=$trip_lines,trip_nodes=$trip_nodes,freq_bound=$freq_bound,N=$N,k=$k,β=$β,graph_seed=$graph_seed,μ=$μ,σ=$σ,distr_seed=$distr_seed,K=$K,α=$α,M=$M,γ=$γ,τ=$τ,init_pert=$init_pert,ensemble_element=$ensemble_element$s_mean"
end

function string_metagraph_args(df::DataFrame, task_id::Int)
    N,k,β,graph_seed,μ,σ,distr_seed,K,_,M,γ,τ,_,_,_,_ = get_network_args_stripped(df, task_id)
    return "N=$N,k=$k,β=$β,graph_seed=$graph_seed,μ=$μ,σ=$σ,distr_seed=$distr_seed,K=$K,M=$M,γ=$γ,τ=$τ"
end

## RTS-GMCL testcase
export RTS_get_network_args, RTS_import_system_wrapper, RTS_get_network_args_stripped, RTS_string_network_args, RTS_string_metagraph_args

function RTS_get_network_args(df::DataFrame, task_id::Int)
    M=df[task_id,:inertia_values]*1u"s^2"
    γ=df[task_id,:γ]*1u"s"
    τ=df[task_id,:τ]*1u"s"
    freq_bound=df[task_id,:freq_bounds]
    trip_lines=Symbol(eval(Meta.parse(string(df[task_id,:failure_modes])))[1])
    trip_nodes=Symbol(eval(Meta.parse(string(df[task_id,:failure_modes])))[2])
    init_pert=Symbol(df[task_id,:init_pert])
    ensemble_element=df[task_id,:ensemble_element]

    return M,γ,τ,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element
end

#= Experiments with one fixed test system: the RTS-GMLC (name starts with `RTS`) or the IEEE
118-bus case (name starts with `IEEE118`). They share the functions `RTS_...`. =#
single_system_experiment(exp_name_date) = startswith(exp_name_date, "RTS") || startswith(exp_name_date, "IEEE118")
export single_system_experiment

#= Test system of an experiment: column `system` of `config.csv` (`ieee118`, see
`preprocess_RTS`); experiments without this column use the RTS-GMLC. =#
function RTS_import_system_wrapper(df::DataFrame, task_id::Int)
    M,γ,τ,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element = RTS_get_network_args(df, task_id)
    M = ustrip(u"s^2", M)
    system = "system" in names(df) ? string(df[task_id, :system]) : "rtsgmlc"
    if system == "rtsgmlc"
        return import_system(:rtsgmlc; damping=γ, scale_inertia = M, tconst = τ)
    elseif system == "ieee118"
        return import_system(:ieee118; damping=γ, scale_inertia = M, tconst = τ)
    else
        error("Unknown test system `$system` in config.csv")
    end
end

# Removing units.
function RTS_get_network_args_stripped(df::DataFrame, task_id::Int)
    M_,γ_,τ_,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element = RTS_get_network_args(df, task_id)
    M = ustrip(u"s^2", M_)
    τ = ustrip(u"s", τ_)
    γ = ustrip(u"s", γ_)
    return M,γ,τ,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element
end

function RTS_string_network_args(df::DataFrame, task_id::Int)
    M,γ,τ,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element = RTS_get_network_args_stripped(df, task_id)
    return "trip_lines=$trip_lines,trip_nodes=$trip_nodes,freq_bound=$freq_bound,M=$M,γ=$γ,τ=$τ,init_pert=$init_pert,ensemble_element=$ensemble_element"
end

function RTS_string_metagraph_args(df::DataFrame, task_id::Int)
    M,γ,τ,_,_,_,_ = RTS_get_network_args_stripped(df, task_id)
    return "M=$M,γ=$γ,τ=$τ"
end


###
### pre- and postprocessing functions for WS- and RTS-job array framework
###
using Dates
export preprocess_WS, preprocess_RTS, postprocess_jarray_data

#= TODO 
 - This is slower with new ND. Not thoroughly tested why this is the case. Set `res_tol=1e-6` for small performance increase.
 - use kwargs!!!
=#
"""
Preprocesses the WS job array experiment.
Writes the parameters to a file and generates the hyperparameter ensemble.
It also generates the networks and steady states for each hyperparameter ensemble element.
Returns the name of the experiment folder (`exp_name_date`).

Keyword arguments (stored in `exp.params`, except `results_dir` and `task_filter`;
`solver`, `sparse_jac`, `solverargs`, `trigger_set`, `output` and `s_mean_vals` are used by
`scripts/revision1/job_task.jl`):
  - `results_dir = RESULTS_DIR`: folder in which the experiment is created.
  - `solver`, `sparse_jac`, `solverargs`: ODE solver, use of the sparse Jacobian (see
    `jacobian_prototype`) and keyword arguments of `solve`.
  - `seed_offset = 0`: the first `graph_seed` and `distr_seed` that is tried is
    `seed_offset + 1`. Use it to generate networks that are independent of an earlier
    ensemble.
  - `networks_from = nothing`: take the networks of an existing experiment instead of
    generating new ones, e.g. `networks_from = (; exp_name_date = "WS_k=4_exp04_...")`.
    Network `i` of the new experiment is ensemble element `i` of the existing one (same
    `N`, `k` and `β`). Graph, steady state and power injections are copied into the new
    experiment folder. If the existing experiment does not store the power injections,
    they are read from `networks_from.injections_dir`, one file `distr_seed=<seed>.csv`
    with the columns `Pmech` and `Pload` per network. For every network it is checked
    that the steady state fits the power injections (residual below `1e-7`, written to
    `network_check.csv`).
  - `trigger_set = :single_lines`, `n_pairs = 100`: triggers of the cascades, see
    `write_trigger_file`. The pairs of a network are drawn with its `graph_seed` as seed.
  - `output = :failures`: what is saved per trigger, `:failures` or `:peak_frequency`.
  - `s_mean_vals = nothing`: values of the mean overlap `s_mean` of grid-following
    generation and load, for the node model `SwingDynLoadModel_fail_GFL_generation`.
    `s_mean` is then a parameter of the tasks like the inertia (column `s_mean` in
    `config.csv`). For every network one number per node is drawn from an exponential
    distribution with mean 1 and stored (see `write_overlap_file`; the seed is the
    `distr_seed` of the network). A task uses `s = s_mean * (stored number)` at every node,
    so all tasks of a network use the same draw.
  - `task_filter = nothing`: a function of a row of `config.csv`. Only the tasks for which
    it returns `true` are kept, for experiments that are not a full grid of all parameter
    values, e.g. `task_filter = row -> row.inertia_values == 30.0 || row.freq_bounds in (0.03, 0.15)`.
    The same tasks are kept for every network.
"""
function preprocess_WS(complement_to_existing_exp, existing_exp_name, name, exp_name, long_name,
    save_network_data, solver_name, steadystate_choice, N_ensemble_size, k_vals, β_vals, N_nodes, 
    inertia_values, K_vals, γ_vals, relate_inertia_and_damping, γ_eq_sq_I, γ_eq_I, τ_vals, σ_vals, μ_vals,
    failure_modes, gen_model, init_pert, freq_bounds, α_vals, monitored_power_flow;
    max_trials = 1000,
    results_dir = RESULTS_DIR,
    solver = nothing, # ODE solver, stored in `exp.params` as `:solver` (as in `RTS_preprocessing.jl`)
    sparse_jac = false, # stored in `exp.params`: use the sparse Jacobian (see `jacobian_prototype`)
    solverargs = (; reltol=1e-8, abstol=1e-6),
    seed_offset = 0,
    networks_from = nothing,
    trigger_set = :single_lines,
    n_pairs = 100,
    output = :failures,
    s_mean_vals = nothing,
    task_filter = nothing)

    # Create result directory
    t=now()
    datetime = Dates.format(t, "_yyyymmdd_HHMMSS.s")
    # exp_name_date = string(exp_name, datetime)
    exp_name_date = complement_to_existing_exp ? existing_exp_name : string(exp_name, datetime)

    exp_data_dir = joinpath(results_dir, exp_name_date)
    ispath(exp_data_dir) || mkpath(exp_data_dir)

    # Create folder for output + error of cluster runs
    output_path = joinpath(exp_data_dir, "output")
    ispath(output_path) || mkdir(output_path)

    # Writing parameters to files
    exp_params_dict = Dict(
        :save_network_data => save_network_data,
        :exp_name => exp_name, :long_name => long_name,
        :solver_name => solver_name, :steadystate_choice => steadystate_choice,
        :N_ensemble_size => N_ensemble_size,
        :k => k_vals, :β => β_vals, :N_nodes => N_nodes, # TODO change to :β_vals => β_vals? and so on...
        :inertia_values => inertia_values, :K => K_vals,  :γ => γ_vals, :τ => τ_vals,
        :σ => σ_vals, :μ => μ_vals,
        :failure_modes => failure_modes,
        :gen_model => gen_model,
        :init_pert => init_pert, :freq_bounds => freq_bounds, :α => α_vals, :monitored_power_flow => monitored_power_flow,
        )
    isnothing(solver) || (exp_params_dict[:solver] = solver)
    exp_params_dict[:sparse_jac] = sparse_jac
    exp_params_dict[:solverargs] = solverargs
    exp_params_dict[:seed_offset] = seed_offset
    isnothing(networks_from) || (exp_params_dict[:networks_from] = networks_from)
    exp_params_dict[:trigger_set] = trigger_set
    exp_params_dict[:n_pairs] = n_pairs
    exp_params_dict[:output] = output
    isnothing(s_mean_vals) || (exp_params_dict[:s_mean_vals] = s_mean_vals)

    CSV.write(joinpath(exp_data_dir, "exp_params.csv"), exp_params_dict, writeheader=true, header=["parameter", "value"])
    Serialization.serialize(joinpath(exp_data_dir, "exp.params"), exp_params_dict)

    ################################################################################
    #= Create hyperparameter: the order is chosen such, that with an increasing number
    of finished jobs of the job array the size of the ensemble increases equally,
    e.g. when half of all jobs are finished, for each ensemble half of the grids
    shall be simulated. Parameters included are parameters that are potentially changed
    in an (future) experiment.=#
    # `s_mean` is a parameter only if `s_mean_vals` is given
    s_mean_axis = isnothing(s_mean_vals) ? () : (s_mean_vals,)
    s_mean_column = isnothing(s_mean_vals) ? Symbol[] : [:s_mean]
    hyperparam = collect(Iterators.product(inertia_values, γ_vals, τ_vals, K_vals, α_vals,
        freq_bounds, failure_modes, init_pert, s_mean_axis..., β_vals, k_vals, N_nodes, σ_vals, μ_vals))[:]

    # Repeat hyperparam N_ensemble_size times
    hyperparam_ensemble = repeat(hyperparam, N_ensemble_size)
    # println(hyperparameter[1])

    # create dataframe (hpe stands for hyperparam_ensemble)
    df_hpe = DataFrame(map(idx -> getindex.(hyperparam_ensemble, idx), eachindex(first(hyperparam_ensemble))),
        [:inertia_values, :γ, :τ, :K, :α, :freq_bounds, :failure_modes, :init_pert, s_mean_column..., :β, :k, :N_nodes,  :σ, :μ])

    # add "ArrayTaskID" as first column of df
    df_hpe = hcat(DataFrame(ArrayTaskID = 1:length(hyperparam_ensemble)), df_hpe)

    # add columns `graph_seed`, `distr_seed` and `filepath` to df
    df_hpe[!, :graph_seed] .= 0; df_hpe[!, :distr_seed] .= 0
    df_hpe[!, :filepath_steady_state] .= "<filepath>"; df_hpe[!, :filepath_graph] .= "<filepath>"; df_hpe[!, :filepath_power_injections] .= "<filepath>"

    # For each row/ArrayTaskID of df_hpe add element of ensemble.
    df_hpe[!, :ensemble_element] = vcat([fill(i, length(hyperparam)) for i in 1:N_ensemble_size]...)

    #= inertia_variation - relate damping and inertia
    parameters need to be changed after `df_hpe` is populated except of seeds.=#
    if relate_inertia_and_damping
        # γ = τ = √I
        if γ_eq_sq_I
            for task_id in df_hpe.ArrayTaskID
                df_hpe.γ[task_id] = round(sqrt(df_hpe.inertia_values[task_id]), digits=4)
                # df_hpe.τ[task_id] = round(sqrt(df_hpe.inertia_values[task_id]), digits=4)
            end
        end
        if γ_eq_I
            # γ = τ = I
            for task_id in df_hpe.ArrayTaskID
                df_hpe.γ[task_id] = round(df_hpe.inertia_values[task_id], digits=4)
                # df_hpe.τ[task_id] = round(df_hpe.inertia_values[task_id], digits=4)
            end
        end
    end

    N_jobs_total = nrow(df_hpe)
    N_inertia = length(inertia_values)
    # job_array_length = Int64(N_jobs_total/N_inertia)
    # NOTE: Needs to be adapted if `complement_to_existing_exp = true´
    job_array_length = complement_to_existing_exp ? Int64((N_jobs_total - N_jobs_total_existing)/(N_inertia * N_new_freq_bounds)) : Int64(N_jobs_total/N_inertia)

    # Needs to be done AFTER `df_hpe` is populated
    exp_name_date_dict = Dict(
        :name => name,
        :exp_name_date => exp_name_date,
        :job_array_length => job_array_length,
        :N_inertia => N_inertia,
        )

    CSV.write("sbatch_dict_$name.csv", exp_name_date_dict, writeheader=false)
    
    # GENERATION OF NETWORKS #######################################################
    number_of_task_ids_between_graphs = length(inertia_values)*length(γ_vals)*length(τ_vals)*length(α_vals)*length(freq_bounds)*length(failure_modes)*length(init_pert)
    isnothing(s_mean_vals) || (number_of_task_ids_between_graphs *= length(s_mean_vals))
    x_static = Float64[]
    graph_seed = seed_offset; distr_seed = seed_offset
    # networks that are taken from an existing experiment (`networks_from`)
    df_source = isnothing(networks_from) ? nothing : DataFrame(CSV.File(joinpath(exp_dir(networks_from.exp_name_date), "config.csv")))
    df_network_check = DataFrame(β=Float64[], k=Int[], N_nodes=Int[], ensemble_element=Int[], graph_seed=Int[], distr_seed=Int[], residual=Float64[])
    # Loop over each ArrayTaskID:
    for task_id in df_hpe.ArrayTaskID
        # Create directories for results (preventing that different jobs try to create a directory at the same time)
        N,k,β,graph_seed_,μ,σ,distr_seed_,K,α,M,γ,τ,freq_bound,trip_lines,trip_nodes,_,ensemble_element = get_network_args_stripped(df_hpe, task_id)
        graph_combinations_path = joinpath(exp_data_dir, "k=$k,β=$β")
        ispath(graph_combinations_path) || mkdir(graph_combinations_path)

        failure_mode_string = joinpath(graph_combinations_path, "trip_lines=$trip_lines,trip_nodes=$trip_nodes")
        ispath(failure_mode_string) || mkdir(failure_mode_string)
        failure_mode_frequ_bound = joinpath(failure_mode_string, "trip_lines=$trip_lines,trip_nodes=$trip_nodes,freq_bound=$freq_bound")
        ispath(failure_mode_frequ_bound) || mkdir(failure_mode_frequ_bound)

        #= For every new configuration of β and k and for each new element of an
        ensemble, generate a new network. The order of parameters in `hyperparam` is
        relevant for this.=#
        if ((task_id-1) % number_of_task_ids_between_graphs) == 0
            #= Networks from an existing experiment: copy graph, steady state and power
            injections into this experiment and check them. No network is generated. =#
            if !isnothing(networks_from)
                source = source_network(networks_from, df_source, N, k, β, ensemble_element)
                df_hpe[task_id:end, :graph_seed] .= source.graph_seed; df_hpe[task_id:end, :distr_seed] .= source.distr_seed
                graph_params = "graph_seed=$(source.graph_seed),distr_seed=$(source.distr_seed),k=$k,β=$β,ensemble_element=$ensemble_element"
                println("Take network from $(networks_from.exp_name_date): ArrayTaskID=$task_id, $graph_params")
                filepath_SS = joinpath(mkpath(joinpath(graph_combinations_path, "steady_states_graphs")), string(graph_params,".csv"))
                filepath_g = joinpath(mkpath(joinpath(graph_combinations_path, "graphs")), string(graph_params,"_graph"))
                filepath_PI = joinpath(mkpath(joinpath(graph_combinations_path, "power_injections")), string(graph_params,".csv"))
                cp(source.steady_state, filepath_SS; force=true)
                cp(source.graph, filepath_g; force=true)
                cp(source.injections, filepath_PI; force=true)
                df_hpe[task_id:end,:filepath_steady_state] .= filepath_SS
                df_hpe[task_id:end,:filepath_graph] .= filepath_g
                df_hpe[task_id:end,:filepath_power_injections] .= filepath_PI

                #= Check that the steady state fits the power injections, with the tolerance used
                for a generated network (see below; as there, the network is built with
                M = γ = τ = 1). Initially overloaded lines are not checked here: `simulate`
                stops with an error if there is one. =#
                N,k,β,_,μ,σ,_,K,_,_,_,_,_,_,_,_,_ = get_network_args(df_hpe, task_id)
                network = import_system(:wattsstrogatz; N=N, k=k, β=β, graph_seed=source.graph_seed, μ=μ, σ=σ, distr_seed=source.distr_seed,
                    K=K, α=minimum(α_vals), M=1u"s^2", γ=1u"s", τ=1u"s", graph=loadgraph(filepath_g))
                power_injections = CSV.File(filepath_PI)
                set_prop!(network, 1:nv(network), :Pmech, Vector{Float64}(power_injections[:Pmech]))
                set_prop!(network, 1:nv(network), :Pload, Vector{Float64}(power_injections[:Pload]))
                x_static = Vector{Float64}(CSV.File(filepath_SS)[:SteadyState])
                residual = issteadystate(nd_model_and_CB!(network), x_static)
                residual < 1e-7 || error("Network $graph_params: the steady state does not fit the power injections, maximum(abs.(dx))=$residual")
                push!(df_network_check, (β, k, N, ensemble_element, source.graph_seed, source.distr_seed, residual))

                trigger_set == :single_lines || write_trigger_file(trigger_file_WS(exp_data_dir, df_hpe, task_id), network.graph, trigger_set; n_pairs=n_pairs, seed=source.graph_seed)
                isnothing(s_mean_vals) || write_overlap_file(overlap_file_WS(exp_data_dir, df_hpe, task_id), nv(network); seed=source.distr_seed)
                continue
            end

            #= Find last idx with these parameters (N,k,β,graph_seed_,μ,σ,distr_seed_,K)
            with `idx < task_id`. This is in order to make sure that we use
            the same `graph_seed` and `distr_seed` for different experiments where other
            parameters (e.g. D,I) are used but the graphs and steady states need to be
            the same.=#
            #=The whole thing works only if this is true. Otherwise the condition
            `(task_id - idx) > 1` is never fulfilled.=#
            if length(N_nodes)*length(k_vals)*length(β_vals)*length(μ_vals)*length(σ_vals)*length(K_vals) > 1
                N,k,β,_,μ,σ,_,K,_,_,_,_,_,_,_,_,_ = get_network_args(df_hpe, task_id)
                idx = findlast(idx ->
                    (idx < task_id &&
                    N==df_hpe[idx,:N_nodes] &&
                    k==df_hpe[idx,:k] &&
                    β==df_hpe[idx,:β] &&
                    μ==df_hpe[idx,:μ] &&
                    σ==df_hpe[idx,:σ] &&
                    K==df_hpe[idx,:K]),
                    df_hpe.ArrayTaskID)
                #= If `typeof(idx) == Nothing` then the seeds are not changed. In this
                case this set of parameters is not in the previous `task_id`s  and the seeds
                start at 1. E.g. this is always the case for `task_id=1`.=#
                if typeof(idx) != Nothing && (task_id - idx) > 1
                    graph_seed = df_hpe[idx, :graph_seed]; distr_seed = df_hpe[idx, :distr_seed]
                else
                    graph_seed = seed_offset; distr_seed = seed_offset
                end
            end

            graph_seed += 1; distr_seed += 1
            df_hpe[task_id:end, :graph_seed] .= graph_seed; df_hpe[task_id:end, :distr_seed] .= distr_seed
            string_args = string_metagraph_args(df_hpe, task_id)
            println("Generate new MetaGraph:ArrayTaskID=$task_id with parameters $string_args")

            #= Check...
            - if steady state within tolerance exists (this automatically checks if θ ∈ [-π,π]).
            - if flows in steady state exceed rating by starting test simulation (depends on α).
            =#
            trial_counter = 1
            steady_state_check_approved = false
            while steady_state_check_approved == false
                try
                    N,k,β,graph_seed_,μ,σ,distr_seed_,K,_,_,_,_,_,_,_,_,_ = get_network_args(df_hpe, task_id)
                    # SteadyState mathematically does not depend on α, M, γ, τ
                    #= #NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE NOTE
                    Here `α` is fixed, i.e. SteadyStates are generated with all flows < α.
                    For simulations with smaller values of default α=0.7, we get different
                    steady states and the ensemble is biased.=#
                    α = minimum(α_vals)
                    network = import_system(:wattsstrogatz; N=N, k=k, β=β, graph_seed=graph_seed, μ=μ, σ=σ, distr_seed=distr_seed, K=K, α=α, M=1u"s^2",  γ=1u"s", τ=1u"s")
                    println("task_id = $task_id: Test steady state of network with K=$K,N=$N,k=$k,β=$β,μ=$μ,σ=$σ,graph_seed=$graph_seed_,distr_seed=$distr_seed_...")
                    if steadystate_choice == :rootfind
                        x_static = steadystate(network; zeroidx=1, res_tol=1e-7, relax_init_guess = false) 
                    elseif steadystate_choice == :relaxation
                        x_static = steadystate(network; zeroidx=1, res_tol=1e-7, relax_init_guess = true) 
                    end

                    #= #NOTE This is a very conservative test. Alternative (not significantly faster): call `nd_model_and_CB!`,
                    then check if initial loads exceed rating (see `simulate`) =#
                    simulate(network;
                        gen_model=gen_model,
                        x_static=x_static,
                        initial_fail = [1],
                        failtime = 0.1,
                        tspan = (0, 0.10001),
                        verbose = false,
                        warn = false);

                    # If check is approved
                    trial_counter = 1 # reset trial_counter
                    steady_state_check_approved = true

                    # Save steady state and graph, create directories for steady states.
                    if save_network_data == true

                        graph_params = "graph_seed=$graph_seed_,distr_seed=$distr_seed_,k=$k,β=$β,ensemble_element=$ensemble_element"

                        # steady sate
                        steady_state_folder_path = joinpath(graph_combinations_path, "steady_states_graphs")
                        ispath(steady_state_folder_path) || mkdir(steady_state_folder_path)
                        filepath_SS = joinpath(steady_state_folder_path, string(graph_params,".csv"))
                        # Assign filepath to df
                        df_hpe[task_id:end,:filepath_steady_state] .= filepath_SS
                        # save steady state
                        CSV.write(filepath_SS, Dict(:SteadyState => x_static))

                        # graph
                        graph_folder_path = joinpath(graph_combinations_path, "graphs")
                        ispath(graph_folder_path) || mkdir(graph_folder_path)
                        filepath_g = joinpath(graph_folder_path, string(graph_params,"_graph"))
                        # Assign filepath to df
                        df_hpe[task_id:end,:filepath_graph] .= filepath_g
                        # save graph
                        savegraph(filepath_g, network.graph)

                        # power injections
                        power_injections_folder_path = joinpath(graph_combinations_path, "power_injections")
                        ispath(power_injections_folder_path) || mkdir(power_injections_folder_path)
                        filepath_PI = joinpath(power_injections_folder_path, string(graph_params,".csv"))
                        # Assign filepath to df
                        df_hpe[task_id:end,:filepath_power_injections] .= filepath_PI
                        # save power injections
                        Pmech = get_prop(network, 1:nv(network), :Pmech)
                        Pload = get_prop(network, 1:nv(network), :Pload)
                        CSV.write(filepath_PI, Dict(:Pmech => Pmech, :Pload => Pload))
                    end

                    # triggers of the cascades (pairs of lines)
                    trigger_set == :single_lines || write_trigger_file(trigger_file_WS(exp_data_dir, df_hpe, task_id), network.graph, trigger_set; n_pairs=n_pairs, seed=graph_seed)

                    # overlap of grid-following generation and load
                    isnothing(s_mean_vals) || write_overlap_file(overlap_file_WS(exp_data_dir, df_hpe, task_id), nv(network); seed=distr_seed)

                # If a there is at least one parameter configuration for which no steady state exists:
                catch
                    trial_counter += 1
                    if trial_counter > max_trials
                        error("Tried $max_trials different values for `graph_seed` and `distr_seed`. Exiting...")
                        #= ENHANCEMENT: Instead of an error and an interuption of the
                        program leave out this grid and print which grid was left out.=#
                    end
                    @warn "No static solution found!"

                    # generate new grid by increasing seeds by one
                    graph_seed += 1; distr_seed += 1
                    # df_hpe[task_id,:graph_seed] = graph_seed; df_hpe[task_id,:distr_seed] = distr_seed
                    df_hpe[task_id:end, :graph_seed] .= graph_seed; df_hpe[task_id:end, :distr_seed] .= distr_seed
                    println("Generate new network with seeds +1.")
                end
            end
        end
    end

    isnothing(networks_from) || CSV.write(joinpath(exp_data_dir, "network_check.csv"), df_network_check)

    # keep only the tasks selected by `task_filter` and number them again
    if !isnothing(task_filter)
        df_hpe = df_hpe[[task_filter(row) for row in eachrow(df_hpe)], :]
        df_hpe.ArrayTaskID = collect(1:nrow(df_hpe))
        @assert nrow(df_hpe) % N_ensemble_size == 0 && df_hpe.ensemble_element == repeat(1:N_ensemble_size, inner=nrow(df_hpe) ÷ N_ensemble_size)
    end
    CSV.write(joinpath(exp_data_dir, "config.csv"), df_hpe)
    return exp_name_date
end

#= Network `ensemble_element` (with `N`, `k` and `β`) of the experiment
`networks_from.exp_name_date`, whose `config.csv` is `df_source`: the seeds and the files
of graph, steady state and power injections (see `networks_from` in `preprocess_WS`). =#
function source_network(networks_from, df_source, N, k, β, ensemble_element)
    row = findfirst(i -> df_source[i,:N_nodes] == N && df_source[i,:k] == k && df_source[i,:β] == β && df_source[i,:ensemble_element] == ensemble_element, 1:nrow(df_source))
    isnothing(row) && error("$(networks_from.exp_name_date) has no network with N=$N, k=$k, β=$β, ensemble_element=$ensemble_element.")
    graph_seed = df_source[row, :graph_seed]; distr_seed = df_source[row, :distr_seed]
    file(column) = network_file(networks_from.exp_name_date, df_source[row, column])
    injections = "filepath_power_injections" in names(df_source) ? file(:filepath_power_injections) :
        joinpath(networks_from.injections_dir, "distr_seed=$distr_seed.csv")
    return (; graph_seed, distr_seed, graph=file(:filepath_graph), steady_state=file(:filepath_steady_state), injections)
end

"""
    network_file(exp_name_date, path)

`config.csv` stores the absolute paths of the graph, steady state and power injection
files on the machine on which the experiment was created. Returns `path` if this file
exists, otherwise the same file in the folder of the experiment on this machine
(`exp_dir(exp_name_date)`).
"""
function network_file(exp_name_date, path)
    isfile(path) && return path
    parts = split(path, string(exp_name_date, "/"))
    length(parts) == 2 || return path # not a path inside the experiment folder, e.g. the placeholder `<filepath>`
    return joinpath(exp_dir(exp_name_date), parts[2])
end
export network_file

"""
    preprocess_RTS(; name, long_name, inertia_values, freq_bounds, solver, sparse_jac=false, kwargs...)

Creates an experiment with the RTS-GMLC test case: writes the parameters (`exp.params`,
`exp_params.csv`), the list of tasks (`config.csv`, one task per combination of
`inertia_values`, `freq_bounds` and `failure_modes`) and the result folders. Does the same
as the script `scripts/RTS/RTS_preprocessing.jl`, as a function. Returns the name of the
experiment folder (`exp_name_date`).

Further keyword arguments: `results_dir`, `solverargs`, `trigger_set`, `n_pairs` and
`output` as in `preprocess_WS` (the pairs are drawn with `pair_seed` as seed),
`failure_modes`, `gen_model`, `γ_vals`, `τ_vals`.

`system`: `:rtsgmlc` (default) or the IEEE 118-bus case `:ieee118` (see `import_system(:ieee118)`).
For the IEEE 118 case the name has to start with `IEEE118`, the test system is written to the
column `system` of `config.csv`, and the steady state (the same for all tasks) is computed
here and written to `steady_state.csv` in the experiment folder. RTS-GMLC experiments are
created as before (no column `system`; the steady state is read from `data/RTS-GMLC/`).
"""
function preprocess_RTS(; name, long_name, inertia_values, freq_bounds, solver, sparse_jac = false,
    solverargs = (; reltol=1e-8, abstol=1e-6),
    failure_modes = [[:dynamic, :dynamic]],
    gen_model = SwingDynLoadModel,
    γ_vals = 0.1, # damping swing equation nodes γ
    τ_vals = 0.01, # time constant τ
    N_ensemble_size = 1,
    init_pert = [:line], # initial perturbation
    monitored_power_flow = :apparent,
    results_dir = RESULTS_DIR,
    trigger_set = :single_lines,
    n_pairs = 100,
    pair_seed = 1,
    output = :failures,
    system = :rtsgmlc)

    if system == :rtsgmlc
        startswith(name, "RTS") || error("The name of an RTS-GMLC experiment has to start with `RTS`: $name")
    elseif system == :ieee118
        startswith(name, "IEEE118") || error("The name of an IEEE 118 experiment has to start with `IEEE118`: $name")
    else
        error("Unknown test system $system")
    end

    # Create result directory
    exp_name_date = string(name, Dates.format(now(), "_yyyymmdd_HHMMSS.s"))
    exp_data_dir = joinpath(results_dir, exp_name_date)
    ispath(exp_data_dir) || mkpath(exp_data_dir)

    # Writing parameters to files
    exp_params_dict = Dict(
        :exp_name => name, :long_name => long_name,
        :solver => solver, :sparse_jac => sparse_jac, :solverargs => solverargs,
        :N_ensemble_size => N_ensemble_size,
        :inertia_values => inertia_values, :γ => γ_vals, :τ => τ_vals,
        :failure_modes => failure_modes,
        :gen_model => gen_model,
        :init_pert => init_pert, :freq_bounds => freq_bounds, :monitored_power_flow => monitored_power_flow,
        :trigger_set => trigger_set, :n_pairs => n_pairs, :pair_seed => pair_seed, :output => output,
        )
    system == :rtsgmlc || (exp_params_dict[:system] = system)
    CSV.write(joinpath(exp_data_dir, "exp_params.csv"), exp_params_dict, writeheader=true, header=["parameter", "value"])
    Serialization.serialize(joinpath(exp_data_dir, "exp.params"), exp_params_dict)

    # hyperparameters, see `preprocess_WS`
    hyperparam = collect(Iterators.product(inertia_values, freq_bounds, failure_modes,
        γ_vals, τ_vals, init_pert))[:]
    hyperparam_ensemble = repeat(hyperparam, N_ensemble_size)
    df_hpe = DataFrame(map(idx -> getindex.(hyperparam_ensemble, idx), eachindex(first(hyperparam_ensemble))),
        [:inertia_values, :freq_bounds, :failure_modes, :γ, :τ, :init_pert])
    df_hpe = hcat(DataFrame(ArrayTaskID = 1:length(hyperparam_ensemble)), df_hpe)
    df_hpe[!, :ensemble_element] = vcat([fill(i, length(hyperparam)) for i in 1:N_ensemble_size]...)
    if system != :rtsgmlc
        df_hpe[!, :system] .= string(system)
        #= steady state, the same for all tasks (it does not depend on the inertia). The
        tolerance of the nonlinear solver is tighter than the default, so that the residual is
        well below `res_tol` (1e-7). =#
        x_static = steadystate(RTS_import_system_wrapper(df_hpe, 1); zeroidx=1, solverargs=(; abstol=1e-12))
        CSV.write(joinpath(exp_data_dir, "steady_state.csv"), DataFrame(SteadyState = x_static))
    end

    # Create directories for results
    for task_id in df_hpe.ArrayTaskID
        _,_,_,freq_bound,trip_lines,trip_nodes,_,_ = RTS_get_network_args_stripped(df_hpe, task_id)
        mkpath(joinpath(exp_data_dir, "trip_lines=$trip_lines,trip_nodes=$trip_nodes", "trip_lines=$trip_lines,trip_nodes=$trip_nodes,freq_bound=$freq_bound"))
    end

    # triggers of the cascades (pairs of lines). The graph is the same for all tasks.
    trigger_set == :single_lines || write_trigger_file(trigger_file_RTS(exp_data_dir), RTS_import_system_wrapper(df_hpe, 1).graph, trigger_set; n_pairs=n_pairs, seed=pair_seed)

    CSV.write(joinpath(exp_data_dir, "config.csv"), df_hpe)
    return exp_name_date
end

###
### triggers of the cascades
###
using Random: MersenneTwister, shuffle
export line_pairs, write_trigger_file, read_trigger_file, trigger_file_WS, trigger_file_RTS

"""
    line_pairs(graph)

All pairs `(i, j)`, `i < j`, of lines of `graph`, split into adjacent pairs (the two lines
share a node) and non-adjacent pairs. A line is identified by its position in
`edges(graph)`, as everywhere in this package. Returns `(adjacent, non_adjacent)`.
"""
function line_pairs(graph)
    es = collect(edges(graph))
    adjacent = Tuple{Int,Int}[]; non_adjacent = Tuple{Int,Int}[]
    for i in 1:length(es), j in i+1:length(es)
        share_node = src(es[i]) in (src(es[j]), dst(es[j])) || dst(es[i]) in (src(es[j]), dst(es[j]))
        push!(share_node ? adjacent : non_adjacent, (i, j))
    end
    return adjacent, non_adjacent
end

"""
    write_trigger_file(filepath, graph, trigger_set; n_pairs=100, seed)

Write the triggers of the cascades of a network to `filepath`. A trigger is a pair of
lines that fail initially at the same time. One row per trigger with the columns
`trigger` (the two line indices joined by `;`) and `adjacent` (the two lines share a node).

  - `trigger_set = :random_pairs`: `n_pairs` adjacent and `n_pairs` non-adjacent pairs.
    The list of all adjacent pairs and the list of all non-adjacent pairs (see
    `line_pairs`) are each shuffled with `MersenneTwister(seed)` and the first `n_pairs`
    of each list are taken (all of them if a list is shorter).
  - `trigger_set = :all_pairs`: all pairs of lines.

The triggers of an experiment are written once, when it is created, and read by every
task of the network. `trigger_set = :single_lines` (every line once) needs no file.
"""
function write_trigger_file(filepath, graph, trigger_set; n_pairs=100, seed)
    adjacent, non_adjacent = line_pairs(graph)
    if trigger_set == :random_pairs
        rng = MersenneTwister(seed)
        adjacent = shuffle(rng, adjacent)[1:min(n_pairs, end)]
        non_adjacent = shuffle(rng, non_adjacent)[1:min(n_pairs, end)]
    elseif trigger_set != :all_pairs
        error("`trigger_set` has to be :single_lines, :random_pairs or :all_pairs, got :$trigger_set")
    end
    pairs = vcat(adjacent, non_adjacent)
    mkpath(dirname(filepath))
    CSV.write(filepath, DataFrame(trigger = [join(p, ";") for p in pairs],
                                  adjacent = vcat(fill(true, length(adjacent)), fill(false, length(non_adjacent)))))
end

# Triggers of a file written by `write_trigger_file`, each as a vector of line indices.
read_trigger_file(filepath) = [parse.(Int, split(t, ";")) for t in CSV.File(filepath; types=Dict(:trigger => String)).trigger]

# File with the triggers of the network of task `task_id` (WS) and of an RTS experiment.
function trigger_file_WS(exp_data_dir, df_config, task_id)
    _,k,β,graph_seed,_,_,distr_seed,_,_,_,_,_,_,_,_,_,ensemble_element = get_network_args_stripped(df_config, task_id)
    return joinpath(exp_data_dir, "k=$k,β=$β", "triggers", "graph_seed=$graph_seed,distr_seed=$distr_seed,k=$k,β=$β,ensemble_element=$ensemble_element.csv")
end
trigger_file_RTS(exp_data_dir) = joinpath(exp_data_dir, "triggers.csv")

###
### overlap of grid-following generation and load (`SwingDynLoadModel_fail_GFL_generation`)
###
export write_overlap_file, overlap_file_WS

"""
    write_overlap_file(filepath, N; seed)

Draw one number per node (`N` nodes) from an exponential distribution with mean 1, with
`MersenneTwister(seed)`, and write them to `filepath` (columns `node` and `s_unit`).

A task with the parameter `s_mean` uses `s = s_mean * s_unit` at every node: the overlap
`s` of grid-following generation and load (see `SwingDynLoadModel_fail_GFL_generation`)
is then exponentially distributed with mean `s_mean`. The file is written once per
network, when the experiment is created, and read by every task of the network, so that
all frequency bounds, inertia values, triggers and values of `s_mean` use the same draw.
"""
function write_overlap_file(filepath, N; seed)
    rng = MersenneTwister(seed)
    s_unit = -log.(1 .- rand(rng, N)) # exponentially distributed with mean 1
    mkpath(dirname(filepath))
    CSV.write(filepath, DataFrame(node = 1:N, s_unit = s_unit))
end

# File with the overlap of the network of task `task_id`.
function overlap_file_WS(exp_data_dir, df_config, task_id)
    _,k,β,graph_seed,_,_,distr_seed,_,_,_,_,_,_,_,_,_,ensemble_element = get_network_args_stripped(df_config, task_id)
    return joinpath(exp_data_dir, "k=$k,β=$β", "gfl_overlap", "graph_seed=$graph_seed,distr_seed=$distr_seed,k=$k,β=$β,ensemble_element=$ensemble_element.csv")
end

"""
Calculates mean and standard error.

"""
# CHECK normalized sum of lines and nodes (not used in paper) again.
function postprocess_jarray_data(exp_name_date)
    exp_data_dir = exp_dir(exp_name_date)

    # load config file, and parameters
    df_config = DataFrame(CSV.File(joinpath(exp_data_dir, "config.csv")))
    exp_params_dict = Serialization.deserialize(joinpath(exp_data_dir, "exp.params"))

    N_ensemble_size = exp_params_dict[:N_ensemble_size]
    num_parameter_combinations = Int(length(df_config[!,:ArrayTaskID])/N_ensemble_size)

    df_avg_error = deepcopy(df_config)

    # Keep only the first N_rows rows
    df_avg_error = df_avg_error[1:num_parameter_combinations, :]

    # add columns to df
    # normalized
    df_avg_error[!, :ensemble_avg_norm_avg_line_failures] .= NaN; df_avg_error[!, :ensemble_avg_norm_avg_node_failures] .= NaN;
    df_avg_error[!, :ensemble_SE_norm_avg_line_failures] .= NaN; df_avg_error[!, :ensemble_SE_norm_avg_node_failures] .= NaN;
    df_avg_error[!, :ensemble_SE_norm_avg_node_plus_line_failures] .= NaN

    # not normalized
    df_avg_error[!, :ensemble_avg_line_failures] .= NaN; df_avg_error[!, :ensemble_avg_node_failures] .= NaN;
    df_avg_error[!, :ensemble_SE_line_failures] .= NaN; df_avg_error[!, :ensemble_SE_node_failures] .= NaN;
    df_avg_error[!, :ensemble_SE_avg_node_plus_line_failures] .= NaN

    # DataFrame with failures for ALL ArrayTaskIDs
    df_all_failures = deepcopy(df_config)
    df_all_failures[!, :avg_line_failures] .= NaN ; df_all_failures[!, :avg_node_failures] .= NaN;
    df_all_failures[!, :norm_avg_line_failures] .= NaN ; df_all_failures[!, :norm_avg_node_failures] .= NaN;

    # Delete columns of `df_avg_error` and generate `network`
    #= #NOTE / ENHANCEMENT: [2024-02-04 So]
    Here, `network` is only generated once. This is possible as all networks in one
    experiment have the same number of lines and nodes. If other networks are used, where
    in an ensemble of networks the number of lines and nodes varies (e.g. `:erdosrenyi`),
    `network` has to be generated for each element of the ensemble. One approach
    would the be to save `ne(network)` and `nv(network)` in df_config while preprocessing
    (Straighforward to implement but not necessarily needed).
    =#
    if exp_name_date[1:2] == "WS"
        try # NOTE This is for older simulations that do not have `:filepath_power_injections`
            select!(df_avg_error, Not([:graph_seed, :distr_seed, :filepath_steady_state, :filepath_graph, :filepath_power_injections, :ensemble_element]))
        catch
            select!(df_avg_error, Not([:graph_seed, :distr_seed, :filepath_steady_state, :filepath_graph, :ensemble_element]))
        end
        network = import_system_wrapper(df_config, 1)
    elseif single_system_experiment(exp_name_date)
        select!(df_avg_error, Not([:ensemble_element]))
        network = RTS_import_system_wrapper(df_config, 1)
    else
        error("Please choose existing `exp_name_date`.")
    end

    # Find numer of (potentially failing) generator nodes.
    nw = nd_model_and_CB!(network)
    idxs_init_swing = map(idx -> idx.compidx, vidxs(nw, :, "ω"))
    nr_gen_nodes = length(idxs_init_swing)

    for task_id in df_avg_error.ArrayTaskID
        # loop over all elements of an ensemble
        avg_line_failures_ensemble = Float64[]; avg_node_failures_ensemble = Float64[]
        norm_avg_line_failures_ensemble = Float64[]; norm_avg_node_failures_ensemble = Float64[]
        for i in 0:num_parameter_combinations:(length(df_config[!,:ArrayTaskID]) - 1)
            # try...catch is for execution of postprocessing while not all jobs have finished
            try
                exp_data = exp_dir(exp_name_date)
                if exp_name_date[1:2] == "WS"
                    N,k,β,graph_seed,μ,σ,distr_seed,K,α,M,γ,τ,freq_bound,trip_lines,trip_nodes,init_pert,ensemble_element = get_network_args_stripped(df_config, (task_id + i))
                    # _,_,_,_,_,_,_,_,_,_,_,_,freq_bound,trip_lines,trip_nodes,_,_ = get_network_args_stripped(df_config, (task_id + i))
                    graph_combinations_path = joinpath(exp_data, "k=$k,β=$β")
                elseif single_system_experiment(exp_name_date)
                    _,_,_,freq_bound,trip_lines,trip_nodes,_,_ = RTS_get_network_args_stripped(df_config, (task_id + i))
                    graph_combinations_path = exp_data
                end


                failure_mode_string = joinpath(graph_combinations_path, "trip_lines=$trip_lines,trip_nodes=$trip_nodes")
                failure_mode_frequ_bound = joinpath(failure_mode_string, "trip_lines=$trip_lines,trip_nodes=$trip_nodes,freq_bound=$freq_bound")

                # NOTE USE THIS ONLY FOR SINGLE EXPERIMENT (i.e. not when merging two experiments) ###############
                if exp_name_date[1:2] == "WS"
                    filename = string("/", string_network_args(df_config, task_id + i), ".csv")
                elseif single_system_experiment(exp_name_date)
                    filename = string("/", RTS_string_network_args(df_config, task_id + i), ".csv")
                end

                df_result = DataFrame(CSV.File(string(failure_mode_frequ_bound, filename)))
                ################################################################

                number_failures_lines = df_result[!, :number_failures_lines]
                number_failures_nodes = df_result[!, :number_failures_nodes]

                # average of a single run (one set of parameters, averaged over the number of lines of the network)
                # normalized
                norm_avg_line_failures = mean(number_failures_lines)/(ne(network)-1)
                norm_avg_node_failures = mean(number_failures_nodes)/nr_gen_nodes
                push!(norm_avg_line_failures_ensemble, norm_avg_line_failures)
                push!(norm_avg_node_failures_ensemble, norm_avg_node_failures)
                # not normalized
                avg_line_failures = mean(number_failures_lines)
                avg_node_failures = mean(number_failures_nodes)
                push!(avg_line_failures_ensemble, avg_line_failures)
                push!(avg_node_failures_ensemble, avg_node_failures)

                # normalized
                df_all_failures[(task_id + i), :norm_avg_line_failures] = norm_avg_line_failures
                df_all_failures[(task_id + i), :norm_avg_node_failures] = norm_avg_node_failures
                # not normalized
                df_all_failures[(task_id + i), :avg_line_failures] = avg_line_failures
                df_all_failures[(task_id + i), :avg_node_failures] = avg_node_failures

            catch
                continue
            end
        end
        # Calculate ensemble_avg and ensemble_standard_error and write to df
        # normalized
        df_avg_error[task_id,:ensemble_avg_norm_avg_line_failures] = mean(norm_avg_line_failures_ensemble)
        df_avg_error[task_id,:ensemble_avg_norm_avg_node_failures] = mean(norm_avg_node_failures_ensemble)
        df_avg_error[task_id,:ensemble_SE_norm_avg_line_failures] = 1 / sqrt(N_ensemble_size) * std(norm_avg_line_failures_ensemble; corrected=true)
        df_avg_error[task_id,:ensemble_SE_norm_avg_node_failures] = 1 / sqrt(N_ensemble_size) * std(norm_avg_node_failures_ensemble; corrected=true)
        df_avg_error[task_id,:ensemble_SE_norm_avg_node_plus_line_failures] = 1 / sqrt(N_ensemble_size) * std((norm_avg_line_failures_ensemble + norm_avg_node_failures_ensemble); corrected=true)

        # not normalized
        df_avg_error[task_id,:ensemble_avg_line_failures] = mean(avg_line_failures_ensemble)
        df_avg_error[task_id,:ensemble_avg_node_failures] = mean(avg_node_failures_ensemble)
        df_avg_error[task_id,:ensemble_SE_line_failures] = 1 / sqrt(N_ensemble_size) * std(avg_line_failures_ensemble; corrected=true)
        df_avg_error[task_id,:ensemble_SE_node_failures] = 1 / sqrt(N_ensemble_size) * std(avg_node_failures_ensemble; corrected=true)
        df_avg_error[task_id,:ensemble_SE_avg_node_plus_line_failures] = 1 / sqrt(N_ensemble_size) * std((avg_line_failures_ensemble + avg_node_failures_ensemble); corrected=true)
    end

    CSV.write(joinpath(exp_dir(exp_name_date), "avg_error.csv"), df_avg_error)
    CSV.write(joinpath(exp_dir(exp_name_date), "all_failures.csv"), df_all_failures)

    return df_avg_error, df_all_failures
end


###
### MetaGraph utils
###

"""
    describe_nodes(g::MetaGraph; firstcols=Vector{String}())

Returns DataFrame with all the node meta data.

NOTE NetworkDynamics.describe_vertices exists! 
DynamicCascades.describe_nodes(network) returns the properties
of the MetaGraph. NetworkDynamics.describe_vertices(nw) returns the 
properties of the NetworkDynamics.jl object.
"""
function describe_nodes(g::MetaGraph; firstcols=Vector{String}())
    df = DataFrame(; n=Int[])
    for n in 1:nv(g)
        row = push!(props(g, n), :n=>n)
        push!(df, row, cols=:union)
    end
    firstcols = String.(firstcols) # convert to string if given as Symbol
    has_prop(g, :NodeProps) &&
        append!(firstcols, String.(get_prop(g, :NodeProps)))
    append!(firstcols, names(df)) |> unique!
    select!(df, firstcols)
end

"""
    describe_edges(g::MetaGraph; firstcols=Vector{String}())

Returns DataFrame with all the edge meta data.

NOTE NetworkDynamics.describe_edges exists!
DynamicCascades.describe_edges(network) returns the properties
of the MetaGraph. NetworkDynamics.describe_edges(nw) returns the
properties of the NetworkDynamics.jl object.
"""
function describe_edges(g::MetaGraph; firstcols=Vector{String}())
    df = DataFrame(; src=Int[], dst=Int[])
    for e in edges(g)
        row = push!(props(g, e), :src=>e.src, :dst=>e.dst)
        push!(df, row, cols=:union)
    end
    firstcols = String.(firstcols) # convert to string if given as Symbol
    has_prop(g, :EdgeProps) &&
        append!(firstcols, String.(get_prop(g, :EdgeProps)))
    append!(firstcols, names(df)) |> unique!
    select!(df, firstcols)
end


using Makie
using Makie.GeometryBasics

import MetaGraphs: set_prop!, get_prop, has_prop

KEY_ITER = Union{AbstractUnitRange,Vector,AbstractEdgeIter}
"""
    set_prop!(g, keys::Iterable, prop::Symbol, vals::Iterable)

Set same property `prop` with different values `vals` for differet identifiers `keys`.
"""
function set_prop!(g, keys::KEY_ITER, prop::Symbol, vals::Vector)
    length(keys) == length(vals) || throw(ArgumentError("keys and vals needs to be of same length!"))
    for (k, val) in zip(keys, vals)
        if !ismissing(val)
            set_prop!(g, k, prop, val)
        end
    end
end

set_prop!(g, keys::KEY_ITER, p::Symbol, val) = set_prop!(g, keys, p, [val for v in keys])

"""
    get_prop(g, keys::Iterable, prop::Symbol)

Get same property `prop` with different values `vals` for differet keys.
"""
function get_prop(g, keys::KEY_ITER, prop::Symbol)
    [has_prop(g, k, prop) ? get_prop(g, k, prop) : missing for k in keys]
end

has_prop(g, keys::KEY_ITER, prop::Symbol) = all(k -> has_prop(g, k, prop), keys)


###
### analyze sol-object
###

using DataFrames

export describe_failures, collect_failure_times

"""
    describe_failures(sol)

Extracts failure times for both nodes and lines from `sol` and returns a DataFrame with columns
  - `:network_element`  : "name" of the failed vertex or edge,
  - `:idx`              : integer index of that vertex/edge,
  - `:failure_time`     : time of failure.
Rows are sorted by `failure_time`. 

Note that in legacy branch `mwe_old_ND_maybe_plots` the failure times were 
saved using `SavingCallback`.
"""
function describe_failures(sol)
    nw = NetworkDynamics.extract_nw(sol)

    # collect failure times for nodes and for lines
    failure_times_swing_nodes = collect_failure_times(sol,
                                    map(idx -> idx.compidx, vidxs(nw, :, "ω")), # indices that are initially swing nodes
                                    i -> vidxs(nw, i, :node_swing_stat))

    failure_times_lines = collect_failure_times(sol, 
                                    1:ne(nw),
                                    i -> eidxs(nw, i, :line_stat))

    # pair failure times with `network_element` in df
    rows_nodes = build_rows(failure_times_swing_nodes, NetworkDynamics.describe_vertices(nw))
    rows_lines = build_rows(failure_times_lines, NetworkDynamics.describe_edges(nw))

    df = DataFrame(vcat(rows_nodes, rows_lines))
    sort!(df, :failure_time)

    return df
end

#= helper: returns sorted Vector of with line/node index and failure time.
`indices`: line/node indices to be checked whether a failure occured
# `idxs_fun(i)`: e.g. `i -> vidxs(nw, i, :node_swing_stat)` =#
function collect_failure_times(sol, indices, idxs_fun)
    failure_times = Tuple{Int, Float64}[]
    for i in indices
        # check if element i has failed by the end
        if sol(sol.t[end], idxs = idxs_fun(i))[1] != 1 # see `SwingDynLoad`
            # loop through all (saved) time steps t to find the first j where line_stat/node_swing_stat != 1
            for j in eachindex(sol.t)
                if sol(sol.t[j], idxs = idxs_fun(i))[1] != 1
                    push!(failure_times, (i, sol.t[j]))
                    break
                end
            end
        end
    end
    sort!(failure_times, by = x -> x[2]) # sort by second column of tuple
    return failure_times
end

#= helper: connects the failure time with the name of the network element (swing_dyn_load, line, etc.)
that is failing and produces a Vector of NamedTuples (network_element, idx, failure_time)
desc_df = NetworkDynamics.describe_vertices(nw) or NetworkDynamics.describe_edges(nw)
with columns :idx and :name. =#
function build_rows(failure_times::Vector{Tuple{Int,Float64}}, desc_df::DataFrame)
    rows = NamedTuple[]
    for (idx, t) in failure_times
        name = desc_df.name[desc_df.idx .== idx][1]
        push!(rows, (network_element = name, idx = idx, failure_time = t))
    end
    return rows
end


export get_slurm_id
"""
Helper for reading out the output of a simulation on HPC.
Jobs are grouped in job arrays with same inertia constant allowing to adapt the slurm 
flag `--qos`. Thus `task_id` does not correspond to the slurm job_id. This function
returns the slurm job_id in order to manually read out the output of a simulation with 
given `task_id` in `/output`

Example: `WS_k=4_exp12_vary_I_only_lines_and_nodes_change_Pmech_complement_f_b,idx=2-3318425_44-csn14c171.out`
Here job_array_index=2, slurm_id=44

"""
function get_slurm_id(exp_name_date, task_id)
    exp_params_dict = Serialization.deserialize(joinpath(RESULTS_DIR, exp_name_date, "exp.params"))
    inertia_values = exp_params_dict[:inertia_values]
    N_inertia = length(inertia_values)

    df_config = DataFrame(CSV.File(joinpath(RESULTS_DIR, exp_name_date, "config.csv")))
    job_array_index = findfirst(x -> x == df_config[task_id, :inertia_values], inertia_values)

    slurm_id = (task_id - job_array_index) / N_inertia + 1

    println("job_array_index=$job_array_index, slurm_id=$slurm_id")
    return job_array_index, slurm_id
end