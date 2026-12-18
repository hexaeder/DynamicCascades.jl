#=
WS exp23: pairs of lines as triggers, inertia scan of Fig. 1a.

The published 32 networks (taken from WS exp14), the 9 inertia values of the published
exp04 and the three frequency bounds of Fig. 1a (0.01, 0.03 and 0.15 Hz): 864 tasks,
172800 cascades. The triggers are those of WS exp17: per network 100 adjacent and 100
non-adjacent pairs of lines, drawn with the `graph_seed` of the network (see
`write_trigger_file` in `src/helpers.jl`), so both experiments simulate the same pairs.
The tasks at I = 30 and at I = 7.5 with 0.03 and 0.15 Hz repeat tasks of WS exp17.

    julia +1.11.0 scripts/revision1/WS_exp23.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp23_line_pairs_inertia_scan_") do name
    create_WS_experiment(; name,
        long_name = "Pairs of lines as triggers (100 adjacent, 100 non-adjacent pairs per network, as in WS exp17), published 32 networks, all 9 inertia values with f_b = 0.01, 0.03 and 0.15 Hz, line and node failure model.",
        N_ensemble_size = 32,
        inertia_values = WS_INERTIA_VALUES,
        freq_bounds = [0.01, 0.03, 0.15],
        trigger_set = :random_pairs,
        n_pairs = 100,
        networks_from = published_WS_networks())
end
