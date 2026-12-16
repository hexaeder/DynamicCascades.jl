#=
WS exp20: network size N = 50.

64 new Watts-Strogatz networks with N = 50 nodes (k = 4, β = 0.5, seeds from 1001), every
line as trigger (6400 triggers per parameter set, as for the published N = 100 ensemble).
Two scans: I = 7.5 and 30 with the 31 frequency bounds of the published exp04, and the 9
inertia values of exp04 with the frequency bounds 0.01, 0.03 and 0.15 Hz: 5312 tasks.

    julia +1.11.0 scripts/revision1/WS_exp20.jl --workers 4
=#
include(joinpath(@__DIR__, "experiment.jl"))

run_experiment("WS_k=4_exp20_network_size_N=50_") do name
    create_WS_experiment(; name,
        long_name = "Network size N = 50: 64 new networks (seeds from 1001); I = 7.5 and 30 with all frequency bounds of exp04, and all inertia values of exp04 with f_b = 0.01, 0.03, 0.15 Hz; line and node failure model.",
        N_ensemble_size = 64,
        N_nodes = 50,
        inertia_values = WS_INERTIA_VALUES,
        freq_bounds = WS_FREQ_BOUNDS,
        task_filter = row -> row.inertia_values in (7.5, 30.0) || row.freq_bounds in (0.01, 0.03, 0.15),
        seed_offset = 1000)
end
