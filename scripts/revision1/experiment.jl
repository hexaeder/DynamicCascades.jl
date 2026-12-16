#=
Common part of the experiment scripts in this folder (`RTS_exp07.jl`, `WS_exp14.jl`, ...).

Every experiment script includes this file and calls `run_experiment`. One command, e.g.

    julia +1.11.0 scripts/revision1/RTS_exp07.jl --workers 4

creates the experiment in `revision1_results/` (if it does not exist yet), simulates all its
tasks and computes the averages. If the command is interrupted, start it again: the
existing experiment is found by its name and only the tasks without a result file are
simulated. The options `--workers N`, `--tasks first:last` and `--overwrite` are those of
`run_local.jl`.

All experiments use the line and node failure model, unless stated otherwise in the
experiment script, and the solver settings below.
=#
include(joinpath(@__DIR__, "run_local.jl")) # reads the options, starts the workers, defines `run_tasks`
using OrdinaryDiffEq
using LinearSolve: KLUFactorization

# Solver settings of all experiments of revision 1: sparse Jacobian and sparse LU factorization (KLU)
const SOLVER = Rodas4P(linsolve=KLUFactorization())
const SPARSE_JAC = true
const SOLVERARGS = (; reltol=1e-8, abstol=1e-6)

# Parameter grids of the published experiments (WS exp04 and RTS exp04)
const WS_INERTIA_VALUES = [0.2, 0.5, 1.0, 3.0, 5.0, 7.5, 10.0, 20.0, 30.0]
const WS_FREQ_BOUNDS = [0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.055, 0.06, 0.065,
    0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.22, 0.25, 0.3, 0.8]
const RTS_INERTIA_VALUES = [0.2, 0.5, 0.8, 1.0, 1.4, 1.7, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 15.0, 20.0]
const RTS_FREQ_BOUNDS = [0.01, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24, 0.26, 0.28, 0.30,
    0.32, 0.34, 0.36, 0.38, 0.40, 0.42, 0.44, 0.46, 0.48, 0.49, 0.50, 0.51, 0.52, 0.53, 0.54,
    0.55, 0.56, 0.57, 0.58, 0.59, 0.60, 0.61, 0.62, 0.63, 0.64, 0.66, 0.68, 0.70, 0.72, 0.74,
    0.8, 0.85, 0.90, 1.00, 1.2, 1.4, 1.6, 1.8, 2.0]

#= The published experiments (needed by WS exp14) are searched in the folder given by the
environment variable `DYNCASC_PUBLISHED_RESULTS`, otherwise in `simulation_results/` (see
`exp_dir`). =#

# Part of the name of a new experiment folder: where it was simulated
const MACHINE = ON_PIK_HPC ? "PIK_HPC" : "local"

"""
    existing_experiment(name)

Name of the folder (`exp_name_date`) of the experiment in `REVISION1_RESULTS_DIR` whose
name starts with `name`, or `nothing` if there is none.
"""
function existing_experiment(name)
    isdir(REVISION1_RESULTS_DIR) || return nothing
    dirs = filter(d -> startswith(d, name) && isdir(joinpath(REVISION1_RESULTS_DIR, d)), readdir(REVISION1_RESULTS_DIR))
    isempty(dirs) && return nothing
    length(dirs) == 1 || error("Several experiments start with `$name` in $REVISION1_RESULTS_DIR: $dirs. Keep one of them.")
    #= `config.csv` is the last file that is written when an experiment is created. =#
    isfile(joinpath(REVISION1_RESULTS_DIR, only(dirs), "config.csv")) ||
        error("The experiment folder $(joinpath(REVISION1_RESULTS_DIR, only(dirs))) is incomplete: its creation was interrupted. Delete the folder and start again.")
    return only(dirs)
end

"""
    run_experiment(create, name; postprocess=true)

Create the experiment whose name starts with `name` by calling `create(name)`, unless it
exists already, then simulate its tasks (see `run_tasks`) and, with `postprocess=true`,
compute the averages over the ensemble (`postprocess_jarray_data`). `create(name)` has to
return the name of the experiment folder, as `create_WS_experiment` and
`create_RTS_experiment` do. Returns the name of the experiment folder.
"""
function run_experiment(create, name; postprocess=true)
    t_start = time()
    exp_name_date = existing_experiment(name)
    if isnothing(exp_name_date)
        mkpath(REVISION1_RESULTS_DIR)
        #= `preprocess_WS` writes the file `sbatch_dict_<name>.csv` (used on SLURM) into the
        working directory. =#
        exp_name_date = cd(() -> create(name), REVISION1_RESULTS_DIR)
        println("Created experiment $exp_name_date after $(round((time() - t_start) / 60, digits=1)) min")
    else
        println("Continue experiment $exp_name_date")
    end
    all_done = run_tasks(exp_name_date; task_range, overwrite)
    #= With `--tasks` only part of the experiment is simulated (e.g. one element of a job
    array), so the averages are computed by a later call without `--tasks`. =#
    if all_done && postprocess && isnothing(task_range)
        postprocess_jarray_data(exp_name_date)
        println("Averages written to avg_error.csv and all_failures.csv")
    elseif all_done && postprocess
        println("No averages computed because of --tasks: run the same command again without --tasks")
    end
    println("Experiment folder: $(joinpath(REVISION1_RESULTS_DIR, exp_name_date))")
    println("Total time of this call: $(round((time() - t_start) / 60, digits=1)) min")
    return exp_name_date
end

"""
    create_RTS_experiment(; name, long_name, inertia_values, freq_bounds, kwargs...)

Create an experiment with the RTS-GMLC test case in `REVISION1_RESULTS_DIR` with the
solver settings of revision 1. `kwargs` are passed to `preprocess_RTS`.
"""
function create_RTS_experiment(; name, long_name, inertia_values, freq_bounds, kwargs...)
    preprocess_RTS(; name = string(name, MACHINE), long_name, inertia_values, freq_bounds,
        results_dir = REVISION1_RESULTS_DIR, solver = SOLVER, sparse_jac = SPARSE_JAC, solverargs = SOLVERARGS, kwargs...)
end

"""
    create_WS_experiment(; name, long_name, N_ensemble_size, inertia_values, freq_bounds,
                         β_vals=[0.5], N_nodes=100, failure_modes=[[:dynamic, :dynamic]], kwargs...)

Create an experiment with Watts-Strogatz networks in `REVISION1_RESULTS_DIR` with the
solver settings of revision 1. The parameters that are not arguments are those of the
published experiments: k = 4, K = 3, α = 0.7, γ = 1, τ = 1, power injections drawn from a
normal distribution with μ = 0 and σ = 1, node model `SwingDynLoadModel`. `kwargs` are
passed to `preprocess_WS` (e.g. `seed_offset`, `networks_from`, `trigger_set`, `output`,
`task_filter`).
"""
function create_WS_experiment(; name, long_name, N_ensemble_size, inertia_values, freq_bounds,
        β_vals=[0.5], N_nodes=100, failure_modes=[[:dynamic, :dynamic]], gen_model=SwingDynLoadModel, kwargs...)
    K_vals = 3 # coupling K
    exp_name = string(name, MACHINE, "K_=$K_vals,N_G=$N_ensemble_size")
    complement_to_existing_exp = false; existing_exp_name = ""
    save_network_data = true # save graphs, steady states and power injections and their file paths
    solver_name = "Rodas4P(linsolve=KLUFactorization())" # label only
    steadystate_choice = :rootfind
    k_vals = [4]
    relate_inertia_and_damping = false; γ_eq_sq_I = false; γ_eq_I = false
    γ_vals = 1 # damping swing equation nodes γ
    τ_vals = 1 # time constant τ
    σ_vals = 1 # standard deviation σ of the power injections
    μ_vals = 0 # mean μ of the power injections
    init_pert = [:line] # initial perturbation: line failure
    α_vals = 0.7 # tuning parameter α, :rating = α*K
    monitored_power_flow = :apparent
    preprocess_WS(complement_to_existing_exp, existing_exp_name, name, exp_name, long_name,
        save_network_data, solver_name, steadystate_choice, N_ensemble_size, k_vals, β_vals, N_nodes,
        inertia_values, K_vals, γ_vals, relate_inertia_and_damping, γ_eq_sq_I, γ_eq_I, τ_vals, σ_vals, μ_vals,
        failure_modes, gen_model, init_pert, freq_bounds, α_vals, monitored_power_flow;
        results_dir = REVISION1_RESULTS_DIR, solver = SOLVER, sparse_jac = SPARSE_JAC, solverargs = SOLVERARGS, kwargs...)
end

#= The published 32 Watts-Strogatz networks (N = 100, k = 4, β = 0.5). Experiment `exp14`
takes them from the published experiment exp04 and stores a copy; the other experiments
with these networks take them from `exp14`, which has to exist. =#
const WS_EXP14_NAME = "WS_k=4_exp14_published_networks_extended_output_"
function published_WS_networks()
    exp14 = existing_experiment(WS_EXP14_NAME)
    isnothing(exp14) && error("This experiment takes its networks from WS exp14. Run `scripts/revision1/WS_exp14.jl` first.")
    return (; exp_name_date = exp14)
end
