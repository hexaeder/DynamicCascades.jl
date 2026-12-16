#=
RTS_exp08: peak frequency deviation of every swing node after the loss of a line, without
further failures.

17 inertia scalings (those of the published RTS exp04), every line as trigger, lines and
nodes cannot fail: 17 tasks. The result files hold the peak frequency deviation of every
swing node for every trigger (see `simulate_peak_frequencies` in `job_task.jl`).

    julia +1.11.0 scripts/revision1/RTS_exp08.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("RTS_exp08_peak_frequency_without_failures_"; postprocess=false) do name
    create_RTS_experiment(; name,
        long_name = "Peak frequency deviation of every swing node after the loss of a line; lines and nodes cannot fail.",
        inertia_values = RTS_INERTIA_VALUES,
        freq_bounds = [Inf], # no frequency bound: nodes cannot fail
        failure_modes = [[:none, :none]],
        output = :peak_frequency)
end
