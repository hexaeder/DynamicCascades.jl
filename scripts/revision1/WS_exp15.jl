#=
WS exp15: peak frequency deviation of every node after the loss of a line, without
further failures.

The published 32 networks (taken from WS exp14), the 9 inertia values of the published
exp04, every line as trigger, lines and nodes cannot fail: 288 tasks. The result files
hold the peak frequency deviation of every node for every trigger (see
`simulate_peak_frequencies` in `job_task.jl`).

    julia +1.11.0 scripts/revision1/WS_exp15.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp15_peak_frequency_without_failures_"; postprocess=false) do name
    create_WS_experiment(; name,
        long_name = "Peak frequency deviation of every node after the loss of a line; lines and nodes cannot fail. Published 32 networks.",
        N_ensemble_size = 32,
        inertia_values = WS_INERTIA_VALUES,
        freq_bounds = [Inf], # no frequency bound: nodes cannot fail
        failure_modes = [[:none, :none]],
        output = :peak_frequency,
        networks_from = published_WS_networks())
end
