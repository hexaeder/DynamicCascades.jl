#=
WS exp14: the published 32 Watts-Strogatz networks with the extended output per cascade.

The networks of the published exp04 (N = 100, k = 4, β = 0.5), I = 7.5 and 30, frequency
bounds 0.03 and 0.15 Hz, every line as trigger: 128 tasks, 25600 cascades. The numbers of
failures have to equal those of the published exp04.

    julia +1.11.0 scripts/revision1/WS_exp14.jl --workers 4

Graphs and steady states are read from the published exp04. That experiment does not
store the power injections; they are read from one file per network
(`distr_seed=<seed>.csv`, columns `Pmech` and `Pload`) in the folder given by the
environment variable `DYNCASC_WS_INJECTIONS` (default:
`revision1_results/inputs/WS_power_injections`). All three are copied into the folder of
this experiment, from which the other experiments with the published networks take them.
=#
include(joinpath(@__DIR__, "experiment.jl"))

published_exp04 = "WS_k=4_exp04_vary_I_only_lines_and_nodes_PIK_HPC_K_=3,N_G=32_20250321_171511.976"
injections_dir = get(ENV, "DYNCASC_WS_INJECTIONS", joinpath(REVISION1_RESULTS_DIR, "inputs", "WS_power_injections"))

run_experiment(WS_EXP14_NAME) do name
    create_WS_experiment(; name,
        long_name = "The 32 networks of the published exp04, I = 7.5 and 30, f_b = 0.03 and 0.15 Hz, line and node failure model, extended output per cascade.",
        N_ensemble_size = 32,
        inertia_values = [7.5, 30.0],
        freq_bounds = [0.03, 0.15],
        networks_from = (; exp_name_date = published_exp04, injections_dir))
end
