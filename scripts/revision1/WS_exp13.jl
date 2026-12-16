#=
WS exp13: four new ensembles of Watts-Strogatz networks with different rewiring
probability β.

β = 0.1, 0.25, 0.5, 1.0 with 64 networks each (N = 100), I = 7.5, frequency bounds 0.03
and 0.15 Hz, every line as trigger: 512 tasks, 102400 cascades. The networks are new:
the seeds start at 1001 for every β (`seed_offset = 1000`), so they are independent of
the published networks.

    julia +1.11.0 scripts/revision1/WS_exp13.jl --workers 4

Generating the networks takes most of the time before the simulation starts: seeds are
tried one after the other until 64 networks per β have a steady state without an
overloaded line.
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp13_new_ensembles_vary_beta_") do name
    create_WS_experiment(; name,
        long_name = "New ensembles for β = 0.1, 0.25, 0.5, 1.0 (64 networks each, seeds from 1001), I = 7.5, f_b = 0.03 and 0.15 Hz, line and node failure model.",
        N_ensemble_size = 64,
        β_vals = [0.1, 0.25, 0.5, 1.0],
        inertia_values = [7.5],
        freq_bounds = [0.03, 0.15],
        seed_offset = 1000)
end
