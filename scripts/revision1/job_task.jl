#=
Simulation of one task of an experiment, used by `run_local.jl` (all tasks of an experiment
on one machine).

A task is one row of `config.csv`, i.e. one network with one parameter set. Every trigger
of the network is simulated once and the results are written to one CSV file per task. By
default the triggers are the single lines of the network; an experiment can also use
pairs of lines (`:trigger_set` in `exp.params`).

`run_task_WS` and `run_task_RTS` do the same steps as the job scripts `scripts/WS/WS_job.jl`
and `scripts/RTS/RTS_job.jl` of the submitted manuscript (one Julia process per task). Here
they are functions, so that one Julia process can simulate many tasks one after the other:
starting Julia, loading the packages and compiling the model takes about two minutes per
process, much longer than the simulation of a single task.

Settings read from `exp.params` (the value in brackets is used if the experiment does
not store the parameter):

  :solver        ODE solver
  :solverargs    keyword arguments of `solve` [(; reltol=1e-8, abstol=1e-6)]
  :sparse_jac    pass the sparsity pattern of the Jacobian to the solver [false]
  :trigger_set   :single_lines, :random_pairs or :all_pairs [:single_lines], see
                 `write_trigger_file` in `src/helpers.jl`
  :output        :failures (cascades, see `simulate_cascades`) or :peak_frequency
                 (see `simulate_peak_frequencies`) [:failures]
=#
using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."); io=devnull) # the package folder
@assert VERSION == v"1.11.0" "The experiments were simulated with Julia 1.11.0"

# One BLAS thread: the number of threads can change the results in the last digits.
using LinearAlgebra
BLAS.set_num_threads(1)

using DynamicCascades, NetworkDynamics, Graphs, MetaGraphs, DataFrames, CSV, Serialization
using SymbolicIndexingInterface: SymbolicIndexingInterface as SII

"""
    run_task(exp_name_date, task_id; overwrite=true)

Simulate task `task_id` (= `ArrayTaskID` in `config.csv`) of the experiment
`exp_name_date` and write its result file. With `overwrite=false` nothing is done if
the result file already exists (used by `run_local.jl` to continue an interrupted run).
Returns the path of the result file.
"""
function run_task(exp_name_date, task_id; overwrite=true)
    if startswith(exp_name_date, "WS")
        run_task_WS(exp_name_date, task_id; overwrite)
    elseif single_system_experiment(exp_name_date) # RTS-GMLC or IEEE 118
        run_task_RTS(exp_name_date, task_id; overwrite)
    else
        error("Experiment name has to start with `WS`, `RTS` or `IEEE118`: $exp_name_date")
    end
end

function run_task_WS(exp_name_date, task_id; overwrite=true)
    # load config file, and parameters
    exp_data_dir = exp_dir(exp_name_date)
    df_config = DataFrame(CSV.File(joinpath(exp_data_dir, "config.csv")))
    exp_params_dict = Serialization.deserialize(joinpath(exp_data_dir, "exp.params"))

    _,k,β,_,_,_,_,_,_,_,_,_,freq_bound,trip_lines,trip_nodes,_,_ = get_network_args_stripped(df_config, task_id)

    # result file
    failure_mode_frequ_bound = joinpath(exp_data_dir, "k=$k,β=$β", "trip_lines=$trip_lines,trip_nodes=$trip_nodes", "trip_lines=$trip_lines,trip_nodes=$trip_nodes,freq_bound=$freq_bound")
    filename = string("/", string_network_args(df_config, task_id), ".csv")
    filepath = string(failure_mode_frequ_bound, filename)
    (!overwrite && isfile(filepath)) && return filepath

    # Marks the start of a task in the output (one process simulates several tasks)
    println("Task $task_id of $exp_name_date")

    #= Read in the graph that was saved with the experiment. `watts_strogatz` returns
    different graphs for different versions of Graphs.jl (for the same seed), so the saved
    graph is used and not a graph that is generated again. Experiments without saved
    graphs (`save_network_data = false`) generate the graph from `graph_seed`. =#
    filepath_graph = network_file(exp_name_date, df_config[task_id,:filepath_graph])
    graph = isfile(filepath_graph) ? loadgraph(filepath_graph) : nothing

    # read in network (includes parameters) from df_config
    network = import_system_wrapper(df_config, task_id; graph)

    # read in steady state
    steady_state_dict  = CSV.File(network_file(exp_name_date, df_config[task_id,:filepath_steady_state]))
    x_static = steady_state_dict[:SteadyState]

    # read in power injections
    power_injections_dict = CSV.File(network_file(exp_name_date, df_config[task_id,:filepath_power_injections]))
    set_prop!(network, 1:nv(network), :Pmech, power_injections_dict[:Pmech])
    set_prop!(network, 1:nv(network), :Pload, power_injections_dict[:Pload])

    #= Experiments with the parameter `s_mean` (node model `SwingDynLoadModel_fail_GFL_generation`):
    overlap `s` of grid-following generation and load at every node, see `write_overlap_file`. =#
    if "s_mean" in names(df_config)
        s_unit = CSV.File(overlap_file_WS(exp_data_dir, df_config, task_id))[:s_unit]
        set_prop!(network, 1:nv(network), :s, df_config[task_id, :s_mean] .* s_unit)
    end

    df_result = simulate_task(network, x_static, exp_params_dict, trip_lines, trip_nodes, freq_bound,
                    trigger_file_WS(exp_data_dir, df_config, task_id))

    # Write results to file
    write_result(filepath, df_result)
    flush(stdout)
    return filepath
end

function run_task_RTS(exp_name_date, task_id; overwrite=true)
    # load config file, and parameters
    exp_data_dir = exp_dir(exp_name_date)
    df_config = DataFrame(CSV.File(joinpath(exp_data_dir, "config.csv")))
    exp_params_dict = Serialization.deserialize(joinpath(exp_data_dir, "exp.params"))

    _,_,_,freq_bound,trip_lines,trip_nodes,_,_ = RTS_get_network_args_stripped(df_config, task_id)

    # result file
    failure_mode_frequ_bound = joinpath(exp_data_dir, "trip_lines=$trip_lines,trip_nodes=$trip_nodes", "trip_lines=$trip_lines,trip_nodes=$trip_nodes,freq_bound=$freq_bound")
    filename = string("/", RTS_string_network_args(df_config, task_id), ".csv")
    filepath = string(failure_mode_frequ_bound, filename)
    (!overwrite && isfile(filepath)) && return filepath

    # Marks the start of a task in the output (one process simulates several tasks)
    println("Task $task_id of $exp_name_date")

    # read in network (includes parameters) from df_config
    network = RTS_import_system_wrapper(df_config, task_id)

    #= read in steady state. The steady state is the same for all simulations. IEEE 118
    experiments store it in their folder (see `preprocess_RTS`). =#
    steady_state_file = joinpath(exp_data_dir, "steady_state.csv")
    isfile(steady_state_file) || (steady_state_file = joinpath(DATA_DIR, "RTS-GMLC", "steady_state_RTS-GMLC_20250604.csv"))
    x_static = DataFrame(CSV.File(steady_state_file)).SteadyState

    df_result = simulate_task(network, x_static, exp_params_dict, trip_lines, trip_nodes, freq_bound,
                    trigger_file_RTS(exp_data_dir))

    # Write results to file
    write_result(filepath, df_result)
    flush(stdout)
    return filepath
end

#= The result file is written under a temporary name and then renamed. A process that is
killed while writing therefore never leaves an incomplete result file, which
`run_task(...; overwrite=false)` would take for a finished task. =#
function write_result(filepath, df_result)
    tmp = string(filepath, ".tmp", getpid())
    CSV.write(tmp, df_result)
    mv(tmp, filepath; force=true)
end

# Simulates all triggers of one task with the settings of the experiment (see top of file).
function simulate_task(network, x_static, exp_params_dict, trip_lines, trip_nodes, freq_bound, trigger_file)
    trigger_set = get(exp_params_dict, :trigger_set, :single_lines)
    triggers = trigger_set == :single_lines ? [[i] for i in 1:ne(network)] : read_trigger_file(trigger_file)
    output = get(exp_params_dict, :output, :failures)
    simulate_triggers = output == :failures ? simulate_cascades :
                        output == :peak_frequency ? simulate_peak_frequencies :
                        error("`:output` in `exp.params` has to be :failures or :peak_frequency, got :$output")
    return simulate_triggers(network, x_static, triggers;
                gen_model = exp_params_dict[:gen_model],
                trip_lines, trip_nodes, freq_bound,
                solver = exp_params_dict[:solver],
                solverargs = get(exp_params_dict, :solverargs, (; reltol=1e-8, abstol=1e-6)),
                sparse_jac = get(exp_params_dict, :sparse_jac, false)) # experiments without this parameter use the dense Jacobian
end

#= Builds the `Network` object of a task and returns it together with a function that
simulates one trigger.

The `Network` object is the same for all triggers of a task. Building it once here instead
of in every `simulate` call saves most of the runtime. NOTE `gen_model`, `trip_lines`,
`trip_nodes` and `freq_bound` have to be passed to `nd_model_and_CB!`; `simulate` does not
use them when it gets `nw` (see docstring of `simulate`). =#
function task_simulator(network, x_static; gen_model, trip_lines, trip_nodes, freq_bound, solver, solverargs, sparse_jac)
    nw = nd_model_and_CB!(network;
                    gen_model=gen_model,
                    trip_lines=trip_lines,
                    trip_nodes=trip_nodes,
                    freq_bound=freq_bound)
    jac_prototype = sparse_jac ? jacobian_prototype(nw) : nothing
    simulate_trigger(trigger) = simulate(network;
                                    nw=nw,
                                    jac_prototype=jac_prototype,
                                    gen_model=gen_model,
                                    x_static=x_static,
                                    initial_fail = trigger,
                                    tspan = (0, 100000),
                                    trip_lines = trip_lines,
                                    trip_nodes = trip_nodes,
                                    freq_bound = freq_bound,
                                    solver = solver,
                                    solverargs = solverargs,
                                    verbose = true);
    return nw, simulate_trigger
end

"""
    simulate_cascades(network, x_static, triggers; gen_model, trip_lines, trip_nodes, freq_bound,
                      solver, solverargs=(; reltol=1e-8, abstol=1e-6), sparse_jac=false)

Simulate one cascade for every element of `triggers`. A trigger is a vector of line
indices that fail initially at the same time, e.g. `[7]` or `[7, 12]`. Returns a
DataFrame with one row per trigger and the columns

  - `number_failures_lines`, `number_failures_nodes`: number of failed lines and nodes
    (initial failure not counted),
  - `trigger`: the initially failing lines, joined by `;` (e.g. `7` or `7;12`),
  - `failed_lines`, `failed_nodes`: indices of the failed lines (without the trigger) and
    of the failed nodes, each in the order of failure and joined by `;`,
  - `t_last_failure`: time of the last failure. The initial failure counts, so a trigger
    without a further failure has `t_last_failure = 0.1` (the time of the initial failure),
  - `t_end`: time at which the simulation ended,
  - `retcode`: return code of the solver (`Terminated`: steady state reached).

With `sparse_jac=true` the sparsity pattern of the Jacobian is passed to the solver (see
`jacobian_prototype`). `solver` should then use a sparse linear solver, e.g.
`Rodas4P(linsolve=KLUFactorization())`.
"""
function simulate_cascades(network, x_static, triggers; gen_model, trip_lines, trip_nodes, freq_bound,
                           solver, solverargs=(; reltol=1e-8, abstol=1e-6), sparse_jac=false)
    nw, simulate_trigger = task_simulator(network, x_static; gen_model, trip_lines, trip_nodes, freq_bound, solver, solverargs, sparse_jac)
    idxs_init_swing = map(idx -> idx.compidx, vidxs(nw, :, "ω")) # indices that are initially swing nodes
    # positions of the status parameters in the flat parameter vector
    pidxs_node_stat = Int[SII.parameter_index(nw, VPIndex(i, :node_swing_stat)) for i in idxs_init_swing]
    pidxs_line_stat = Int[SII.parameter_index(nw, EPIndex(i, :line_stat)) for i in 1:ne(nw)]

    df_failures = DataFrame(number_failures_lines = Float64[], number_failures_nodes = Float64[],
                            trigger = String[], failed_lines = String[], failed_nodes = String[],
                            t_last_failure = Float64[], t_end = Float64[], retcode = String[])
    for trigger in triggers
        sol = simulate_trigger(trigger)

        all_failing_nodes_idxs = [i for i in idxs_init_swing if sol(sol.t[end], idxs=vidxs(i, :node_swing_stat))[1] != 1]
        all_failing_lines_idxs = [i for i in 1:ne(nw) if sol(sol.t[end], idxs=eidxs(i, :line_stat))[1] == 0]

        #= Failure times. The solution stores the parameter vector at every time at which a
        callback changed a parameter (`sol.discretes`). An element failed at the first of
        these times at which its status differs from 1. =#
        p_saved = sol.discretes.collection[1]
        failure_time(pidx) = p_saved.t[findfirst(p -> p[pidx] != 1, p_saved.u)]
        failed_nodes = sort!([(failure_time(pidxs_node_stat[j]), i) for (j, i) in enumerate(idxs_init_swing) if p_saved.u[end][pidxs_node_stat[j]] != 1])
        failed_lines = sort!([(failure_time(pidxs_line_stat[i]), i) for i in 1:ne(nw) if p_saved.u[end][pidxs_line_stat[i]] != 1])
        # the saved parameters have to give the same failed elements as the solution at its end
        @assert sort(last.(failed_nodes)) == all_failing_nodes_idxs && sort(last.(failed_lines)) == all_failing_lines_idxs
        t_last_failure = maximum(first, vcat(failed_nodes, failed_lines))
        filter!(((t, i),) -> i ∉ trigger, failed_lines)

        push!(df_failures, (
            number_failures_lines = length(all_failing_lines_idxs) - length(unique(trigger)), # the initial failure is not counted
            number_failures_nodes = length(all_failing_nodes_idxs),
            trigger = join(trigger, ";"),
            failed_lines = join(last.(failed_lines), ";"),
            failed_nodes = join(last.(failed_nodes), ";"),
            t_last_failure = t_last_failure,
            t_end = sol.t[end],
            retcode = string(sol.retcode)))
    end
    return df_failures
end

"""
    simulate_peak_frequencies(network, x_static, triggers; gen_model, trip_lines, trip_nodes, freq_bound,
                              solver, solverargs=(; reltol=1e-8, abstol=1e-6), sparse_jac=false, n_refine=20)

Simulate every element of `triggers` (see `simulate_cascades`) and return the peak
frequency deviation of every swing node. This is meant for runs in which nothing fails
after the trigger (`trip_lines = :none`, `trip_nodes = :none`): the network then
oscillates and relaxes to a new steady state.

Returns a DataFrame with one row per trigger and swing node and the columns

  - `trigger`: the initially failing lines, joined by `;`,
  - `node`: index of the swing node,
  - `f_peak`: maximum of |f(t)| = |ω(t)|/2π of this node over the simulation, in Hz,
  - `t_peak`: time of this maximum,
  - `adjacent`: `true` if the node is an end node of an initially failing line.

The maximum is first taken over the time steps of the solver and then refined with the
interpolation of the solution on the two time steps next to it (`n_refine` points each).
`f_peak` is rounded to 8 significant digits and `t_peak` to 5 decimals.
"""
function simulate_peak_frequencies(network, x_static, triggers; gen_model, trip_lines, trip_nodes, freq_bound,
                                   solver, solverargs=(; reltol=1e-8, abstol=1e-6), sparse_jac=false, n_refine=20)
    nw, simulate_trigger = task_simulator(network, x_static; gen_model, trip_lines, trip_nodes, freq_bound, solver, solverargs, sparse_jac)
    swing_nodes = map(idx -> idx.compidx, vidxs(nw, :, "ω"))
    ω_idxs = SII.variable_index(nw, vidxs(nw, :, "ω")) # positions of ω in the flat state vector
    es = collect(edges(nw.im.g))

    df_peaks = DataFrame(trigger = String[], node = Int[], f_peak = Float64[], t_peak = Float64[], adjacent = Bool[])
    for trigger in triggers
        sol = simulate_trigger(trigger)
        sol.t[end] < sol.prob.tspan[2] || @warn "Trigger $trigger: the simulation did not end in a steady state."
        end_nodes = unique!(vcat([[src(es[i]), dst(es[i])] for i in trigger]...))
        for (node, ω_idx) in zip(swing_nodes, ω_idxs)
            # maximum over the time steps of the solver
            ω_peak, step = findmax(u -> abs(u[ω_idx]), sol.u)
            t_peak = sol.t[step]
            # refinement on the neighbouring time steps
            t_left, t_right = sol.t[max(step-1, 1)], sol.t[min(step+1, end)]
            if t_right > t_left
                for t in range(t_left, t_right, length=2*n_refine+1)
                    ω = abs(sol(t, idxs=ω_idx))
                    ω > ω_peak && ((ω_peak, t_peak) = (ω, t))
                end
            end
            push!(df_peaks, (join(trigger, ";"), node, round(ω_peak/(2π), sigdigits=8), round(t_peak, digits=5), node in end_nodes))
        end
    end
    return df_peaks
end
