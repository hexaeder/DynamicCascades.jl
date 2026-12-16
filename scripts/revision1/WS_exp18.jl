#=
WS exp18: network size N = 10.

320 new Watts-Strogatz networks with N = 10 nodes (k = 4, β = 0.5, seeds from 1001), I = 7.5
with the 31 frequency bounds of the published exp04, every line as trigger: 9920
tasks, 6400 triggers per frequency bound (as for the published N = 100 ensemble).

    julia +1.11.0 scripts/revision1/WS_exp18.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp18_network_size_N=10_") do name
    create_WS_experiment(; name,
        long_name = "Network size N = 10: 320 new networks (seeds from 1001), I = 7.5, all frequency bounds of exp04, line and node failure model.",
        N_ensemble_size = 320,
        N_nodes = 10,
        inertia_values = [7.5],
        freq_bounds = WS_FREQ_BOUNDS,
        seed_offset = 1000)
end
