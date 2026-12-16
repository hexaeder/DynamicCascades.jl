#=
WS exp25: pairs of lines as triggers, frequency-bound scan at I = 7.5.

The published 32 networks (taken from WS exp14), I = 7.5 with the 31 frequency bounds of
the published exp04: 992 tasks, 198400 cascades. The triggers are those of WS exp17: per
network 100 adjacent and 100 non-adjacent pairs of lines, drawn with the `graph_seed` of
the network (see `write_trigger_file` in `src/helpers.jl`), so both experiments simulate
the same pairs. The tasks with 0.03 and 0.15 Hz repeat tasks of WS exp17.

    julia +1.11.0 scripts/revision1/WS_exp25.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp25_line_pairs_f_b_scan_I=7.5_") do name
    create_WS_experiment(; name,
        long_name = "Pairs of lines as triggers (100 adjacent, 100 non-adjacent pairs per network, as in WS exp17), published 32 networks, I = 7.5 with all frequency bounds, line and node failure model.",
        N_ensemble_size = 32,
        inertia_values = [7.5],
        freq_bounds = WS_FREQ_BOUNDS,
        trigger_set = :random_pairs,
        n_pairs = 100,
        networks_from = published_WS_networks())
end
