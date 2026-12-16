#=
WS exp16: node model in which a node failure also disconnects the grid-following
generation of the node (`SwingDynLoadModel_fail_GFL_generation` in `src/ND_model.jl`).

The published 32 networks (taken from WS exp14), every line as trigger. The overlap `s`
of grid-following generation and load at a node is exponentially distributed with mean
`s_mean`. Two scans:

  - `s_mean` = 0, 0.3, 0.5, 1.0 with I = 3 and 7.5 and the frequency bounds 0.03 and
    0.15 Hz,
  - `s_mean` = 0.3 and I = 7.5 with the 31 frequency bounds of the published exp04.

Together 1440 tasks (45 per network), 288000 cascades. The intact networks, their steady
states and all initial power flows are those of the published experiments: `s` only acts
when a node fails.

    julia +1.11.0 scripts/revision1/WS_exp16.jl --workers 4

For every network one number per node is drawn once from an exponential distribution with
mean 1 and stored in `k=4,β=0.5/gfl_overlap/` in the experiment folder (see
`write_overlap_file` in `src/helpers.jl`; the seed is the `distr_seed` of the network). A
task uses `s = s_mean * (stored number)`, so all frequency bounds, inertia values,
triggers and values of `s_mean` of a network use the same draw.
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp16_fail_GFL_generation_") do name
    create_WS_experiment(; name,
        long_name = "Node model with failing grid-following generation (SwingDynLoadModel_fail_GFL_generation), published 32 networks; s_mean = 0, 0.3, 0.5, 1.0 with I = 3, 7.5 and f_b = 0.03, 0.15 Hz; s_mean = 0.3 and I = 7.5 with all frequency bounds of exp04.",
        N_ensemble_size = 32,
        gen_model = SwingDynLoadModel_fail_GFL_generation,
        s_mean_vals = [0.0, 0.3, 0.5, 1.0],
        inertia_values = [3.0, 7.5],
        freq_bounds = WS_FREQ_BOUNDS,
        task_filter = row -> row.freq_bounds in (0.03, 0.15) || (row.s_mean == 0.3 && row.inertia_values == 7.5),
        networks_from = published_WS_networks())
end
