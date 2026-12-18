#=
RTS_exp09: pairs of lines as triggers, on the published RTS-GMLC grid.

17 inertia scalings x 52 frequency bounds (the grid of the published RTS exp04). The
triggers are 100 adjacent pairs of lines (the two lines share a bus) and 100 non-adjacent
pairs, drawn once at random (see `write_trigger_file` in `src/helpers.jl`; seed
`pair_seed = 1`) and used for all parameters: 884 tasks, 176800 cascades. The pairs are
stored in `triggers.csv` in the experiment folder.

    julia +1.11.0 scripts/revision1/RTS_exp09.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("RTS_exp09_random_line_pairs_") do name
    create_RTS_experiment(; name,
        long_name = "Pairs of lines as triggers (100 adjacent, 100 non-adjacent pairs), published grid of RTS exp04, line and node failure model.",
        inertia_values = RTS_INERTIA_VALUES,
        freq_bounds = RTS_FREQ_BOUNDS,
        trigger_set = :random_pairs,
        n_pairs = 100,
        pair_seed = 1)
end
