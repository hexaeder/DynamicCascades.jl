#=
IEEE118_exp01: the grid of RTS exp04 for the IEEE 118-bus test case.

Inertia scaling x frequency bound, every line as trigger, line and node failure model,
extended output per cascade. The 19 generators and the 35 synchronous condensers are swing
nodes (see `import_system(:ieee118)` and `data/IEEE118/README.md`). Damping (0.1 s) and time
constant of the loads (0.01 s) as for the RTS-GMLC.

Grid: the 17 inertia scalings and 52 frequency bounds of RTS exp04, plus the bounds 0.02 to
0.06 Hz (the RTS grid jumps from 0.01 to 0.08 Hz): 17 x 57 = 969 tasks, 179 cascades each.

    julia +1.11.0 scripts/revision1/IEEE118_exp01.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

const IEEE118_FREQ_BOUNDS = sort(vcat(RTS_FREQ_BOUNDS, [0.02, 0.03, 0.04, 0.05, 0.06]))

run_experiment("IEEE118_exp01_grid_of_RTS_exp04_") do name
    create_RTS_experiment(; name, system = :ieee118,
        long_name = "IEEE 118-bus test case, grid of RTS exp04 (inertia scaling x frequency bound) plus f_b = 0.02 to 0.06 Hz, line and node failure model, condensers as swing nodes, extended output per cascade.",
        inertia_values = RTS_INERTIA_VALUES,
        freq_bounds = IEEE118_FREQ_BOUNDS)
end
