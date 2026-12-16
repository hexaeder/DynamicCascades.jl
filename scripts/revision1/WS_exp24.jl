#=
WS exp24: node failure only model with the frequency bounds of the heatmap of the
Supplementary (WS exp04 from 0.005 to 0.15 Hz).

The published 32 networks (taken from WS exp14), the 9 inertia values of the published
exp04 and its 25 frequency bounds from 0.005 to 0.15 Hz, lines cannot fail
(`failure_modes = [[:none, :dynamic]]`), every line as trigger: 7200 tasks. The bounds
0.005 and 0.03 Hz repeat the published exp03_2 (node failure only model, β = 0.5).

    julia +1.11.0 scripts/revision1/WS_exp24.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp24_node_failure_only_heatmap_bounds_") do name
    create_WS_experiment(; name,
        long_name = "Node failure only model, published 32 networks, 9 inertia values x the 25 frequency bounds of exp04 from 0.005 to 0.15 Hz (those of the heatmap of the Supplementary).",
        N_ensemble_size = 32,
        inertia_values = WS_INERTIA_VALUES,
        freq_bounds = filter(<=(0.15), WS_FREQ_BOUNDS),
        failure_modes = [[:none, :dynamic]],
        networks_from = published_WS_networks())
end
