#=
WS exp21: network size N = 200.

32 new Watts-Strogatz networks with N = 200 nodes (k = 4, β = 0.5, seeds from 1001), I = 7.5
with 16 frequency bounds, every line as trigger: 512 tasks, 6400 triggers per frequency
bound (as for the published N = 100 ensemble).

    julia +1.11.0 scripts/revision1/WS_exp21.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp21_network_size_N=200_") do name
    create_WS_experiment(; name,
        long_name = "Network size N = 200: 32 new networks (seeds from 1001), I = 7.5, 16 frequency bounds, line and node failure model.",
        N_ensemble_size = 32,
        N_nodes = 200,
        inertia_values = [7.5],
        freq_bounds = [0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05, 0.06, 0.08, 0.1, 0.12, 0.15, 0.22, 0.3],
        seed_offset = 1000)
end
