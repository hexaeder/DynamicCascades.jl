#=
WS exp22: the frequency bounds of the published exp04 extended downward.

The published 32 networks (taken from WS exp14), I = 10, 20, 30 with the frequency bounds
0.001, 0.002, 0.003 and 0.004 Hz, every line as trigger: 384 tasks.

    julia +1.11.0 scripts/revision1/WS_exp22.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp22_small_frequency_bounds_") do name
    create_WS_experiment(; name,
        long_name = "Frequency bounds below those of exp04 (0.001 to 0.004 Hz), I = 10, 20, 30, published 32 networks, line and node failure model.",
        N_ensemble_size = 32,
        inertia_values = [10.0, 20.0, 30.0],
        freq_bounds = [0.001, 0.002, 0.003, 0.004],
        networks_from = published_WS_networks())
end
