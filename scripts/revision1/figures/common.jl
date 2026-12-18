#=
Common part of the figure scripts in this folder: package, fonts of the paper, output
folder, names of the experiments, and the check of the numbers quoted in the paper.

Every figure script is run from the package folder,

    julia +1.11.0 --project=. scripts/revision1/figures/<script>.jl [output folder]

and writes its figures, tables and numbers to the output folder (default
`revision1_results/figures/`). The published experiments are searched in the folder given by
the environment variable `DYNCASC_PUBLISHED_RESULTS`, otherwise in `simulation_results/`
(see `exp_dir`).
=#
using Pkg
Pkg.activate(joinpath(@__DIR__, "..", "..", ".."); io=devnull) # the package folder
using DynamicCascades, CSV, DataFrames, Statistics, Printf
using CairoMakie, MathTeXEngine
CairoMakie.activate!()

# Fonts of the paper: TeX Gyre Heros for text and math
MathTeXEngine.set_texfont_family!(MathTeXEngine.FontFamily("TeXGyreHeros"))
set_theme!(fonts=(; regular="TeX Gyre Heros Makie"))

const OUT_DIR = mkpath(isempty(ARGS) ? joinpath(REVISION1_RESULTS_DIR, "figures") : abspath(ARGS[1]))

# Published experiments (data of the submitted manuscript)
const WS_EXP04 = "WS_k=4_exp04_vary_I_only_lines_and_nodes_PIK_HPC_K_=3,N_G=32_20250321_171511.976"
const WS_EXP03_2 = "WS_k=4_exp03_2_vary_I_only_nodes_PIK_HPC_K_=3,N_G=32_20250326_231746.273"
const WS_EXP11 = "WS_k=4_exp11_vary_I_only_lines_and_nodes_change_to_BH_complement_f_bPIK_HPC_K_=3,N_G=32_20250420_145304.04"
const WS_EXP12 = "WS_k=4_exp12_vary_I_only_lines_and_nodes_change_Pmech_complement_f_b_PIK_HPC_K_=3,N_G=32_20250718_160303.054"
const RTS_EXP04 = "RTS_exp04_variation_frequency+inertia_PIK_HPC_20250616_213442.721"

"""
    revision1_experiment(prefix)

Folder name of the experiment in `revision1_results/` whose name starts with `prefix`, e.g.
`revision1_experiment("WS_k=4_exp13_")`.
"""
function revision1_experiment(prefix)
    dirs = filter(d -> startswith(d, prefix) && isdir(joinpath(REVISION1_RESULTS_DIR, d)), readdir(REVISION1_RESULTS_DIR))
    length(dirs) == 1 || error("Expected one experiment starting with `$prefix` in $REVISION1_RESULTS_DIR, found $(length(dirs)): $dirs")
    return only(dirs)
end

"""
    check_numbers(numbers, quoted, file)

Write the computed `numbers` (pairs `description => value`) to `OUT_DIR/file` and stop with
an error if one of them differs from the value quoted in the paper (`quoted`, a `Dict` with
the same descriptions).
"""
function check_numbers(numbers, quoted, file)
    open(joinpath(OUT_DIR, file), "w") do io
        foreach(((k, v),) -> println(io, "$k: $v"), numbers)
    end
    print(read(joinpath(OUT_DIR, file), String))
    for (key, val) in numbers
        quoted[key] == val || error("Not reproduced: $key: computed $val, in the paper $(quoted[key])")
    end
end

################################################################################
# Cascade tables
################################################################################
using Serialization

# Result file of task `task_id` of the experiment in `exp_data_dir` (one row per trigger).
function cascade_file(exp_data_dir, df_config, task_id)
    if "graph_seed" in names(df_config) # Watts-Strogatz
        _,k,β,_,_,_,_,_,_,_,_,_,freq_bound,trip_lines,trip_nodes,_,_ = get_network_args_stripped(df_config, task_id)
        base, filename = joinpath(exp_data_dir, "k=$k,β=$β"), string_network_args(df_config, task_id)
    else # RTS-GMLC, IEEE 118
        _,_,_,freq_bound,trip_lines,trip_nodes,_,_ = RTS_get_network_args_stripped(df_config, task_id)
        base, filename = exp_data_dir, RTS_string_network_args(df_config, task_id)
    end
    mode = "trip_lines=$trip_lines,trip_nodes=$trip_nodes"
    return joinpath(base, mode, "$mode,freq_bound=$freq_bound", filename * ".csv")
end

"""
    load_cascades(exp_name_date; task_filter = row -> true)

One row per cascade of the experiment: `task_id`, `ensemble_element`, `I`, `f_b`,
`trigger_idx` (row of the result file), `trigger` (line index, or `i;j` for a pair of lines),
`option` (`:single`, `:adjacent` or `:non_adjacent`; adjacent lines share a node), `n_lines`,
`n_nodes` (failures after the trigger). Only the tasks (rows of `config.csv`) for which
`task_filter` returns `true` are read. For experiments with pairs of lines the triggers of every
result file are checked against the trigger file of its network (`write_trigger_file`).
"""
function load_cascades(exp_name_date; task_filter = row -> true)
    exp_data_dir = exp_dir(exp_name_date)
    df_config = DataFrame(CSV.File(joinpath(exp_data_dir, "config.csv")))
    pairs = get(Serialization.deserialize(joinpath(exp_data_dir, "exp.params")), :trigger_set, :single_lines) != :single_lines
    trigger_files = Dict{String, DataFrame}()
    parts = DataFrame[]
    for task_id in df_config.ArrayTaskID
        task_filter(df_config[task_id, :]) || continue
        df = DataFrame(CSV.File(cascade_file(exp_data_dir, df_config, task_id); types = Dict(:trigger => String), validate = false))
        n = nrow(df)
        if pairs
            tf = "graph_seed" in names(df_config) ? trigger_file_WS(exp_data_dir, df_config, task_id) : trigger_file_RTS(exp_data_dir)
            tr = get!(() -> DataFrame(CSV.File(tf; types = Dict(:trigger => String))), trigger_files, tf)
            nrow(tr) == n && tr.trigger == df.trigger || error("Result file of task $task_id does not match its trigger file $tf")
            trigger, option = tr.trigger, [a ? :adjacent : :non_adjacent for a in tr.adjacent]
        else
            trigger, option = ("trigger" in names(df) ? df.trigger : string.(1:n)), fill(:single, n)
        end
        push!(parts, DataFrame(task_id = task_id, ensemble_element = df_config[task_id, :ensemble_element],
                               I = Float64(df_config[task_id, :inertia_values]), f_b = Float64(df_config[task_id, :freq_bounds]),
                               trigger_idx = 1:n, trigger = trigger, option = option,
                               n_lines = Int.(df.number_failures_lines), n_nodes = Int.(df.number_failures_nodes)))
    end
    return reduce(vcat, parts)
end

# Cascades of one trigger option; `:pairs` selects adjacent and non-adjacent pairs together.
select_option(df, option) = option == :pairs ? df[df.option .!= :single, :] : df[df.option .== option, :]

"""
    braessness(df, I, f_b_narrow, f_b_wide; exclude_non_triggering=true)

Braessness of every cascade of the table `df` (see `load_cascades`) at inertia `I`: failures
with the wide bound minus failures with the narrow bound, for the same network and trigger
(columns `B_lines`, `B_nodes`, `B`, and `F_narrow`, `F_wide`). With
`exclude_non_triggering=true` (as in the Braessness histograms of the paper) a trigger is kept
only if it causes a further failure with at least one of the two bounds.
"""
function braessness(df, I, f_b_narrow, f_b_wide; exclude_non_triggering=true)
    key = [:ensemble_element, :trigger_idx]
    n = sort(df[(df.I .== I) .& (df.f_b .== f_b_narrow), :], key)
    w = sort(df[(df.I .== I) .& (df.f_b .== f_b_wide), :], key)
    nrow(n) > 0 && n[!, key] == w[!, key] && n.trigger == w.trigger ||
        error("No matching cascades for I = $I, f_b = $f_b_narrow and $f_b_wide")
    out = DataFrame(ensemble_element = n.ensemble_element, initially_failed_line = n.trigger_idx, trigger = n.trigger,
                    option = n.option, B_lines = w.n_lines .- n.n_lines, B_nodes = w.n_nodes .- n.n_nodes,
                    F_narrow = n.n_lines .+ n.n_nodes, F_wide = w.n_lines .+ w.n_nodes)
    out.B = out.B_lines .+ out.B_nodes
    exclude_non_triggering && (out = out[(out.F_narrow .+ out.F_wide) .> 0, :])
    return out
end
