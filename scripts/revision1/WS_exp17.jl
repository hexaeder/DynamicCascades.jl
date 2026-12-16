#=
WS exp17: pairs of lines as triggers, on the published 32 Watts-Strogatz networks.

The published 32 networks (taken from WS exp14). I = 30 with the 31 frequency bounds of
the published exp04, and I = 7.5 with the bounds 0.03 and 0.15 Hz: 1056 tasks, 211200
cascades. The triggers of a network are 100 adjacent pairs of lines (the two lines share
a node) and 100 non-adjacent pairs, drawn once at random per network (see
`write_trigger_file` in `src/helpers.jl`; the seed is the `graph_seed` of the network) and
used for all parameters. The pairs are stored in `k=4,β=0.5/triggers/` in the experiment
folder.

    julia +1.11.0 scripts/revision1/WS_exp17.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp17_random_line_pairs_") do name
    create_WS_experiment(; name,
        long_name = "Pairs of lines as triggers (100 adjacent, 100 non-adjacent pairs per network), published 32 networks, I = 30 with all frequency bounds and I = 7.5 with f_b = 0.03 and 0.15 Hz, line and node failure model.",
        N_ensemble_size = 32,
        inertia_values = [7.5, 30.0],
        freq_bounds = WS_FREQ_BOUNDS,
        task_filter = row -> row.inertia_values == 30.0 || row.freq_bounds in (0.03, 0.15),
        trigger_set = :random_pairs,
        n_pairs = 100,
        networks_from = published_WS_networks())
end
