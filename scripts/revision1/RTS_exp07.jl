#=
RTS_exp07: the published RTS-GMLC grid with the extended output per cascade.

17 inertia scalings x 52 frequency bounds (the grid of the published RTS exp04), every
line as trigger: 884 tasks, 95472 cascades. The numbers of failures have to equal those of
the published RTS exp04.

    julia +1.11.0 scripts/revision1/RTS_exp07.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("RTS_exp07_published_grid_extended_output_") do name
    create_RTS_experiment(; name,
        long_name = "Published grid of RTS exp04 (inertia scaling x frequency bound), line and node failure model, extended output per cascade.",
        inertia_values = RTS_INERTIA_VALUES,
        freq_bounds = RTS_FREQ_BOUNDS)
end
