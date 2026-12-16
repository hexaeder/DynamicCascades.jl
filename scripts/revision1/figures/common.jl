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
