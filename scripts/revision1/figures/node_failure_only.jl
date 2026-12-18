#=
Supplementary Fig. 12 (Supplementary Figures S6, "Mechanisms underlying Braess's paradox"): node
failures <n> against the inertia I in the node-failure-only model, for the frequency bounds of
the heatmap of the Supplementary. Not tied to a reviewer comment.

    julia +1.11.0 --project=. scripts/revision1/figures/node_failure_only.jl [output folder]

Data: WS exp24 (node-failure-only model, the 32 networks of the manuscript, 9 inertia values x 25
bounds from 0.005 to 0.15 Hz, every line as trigger). <n>: mean over the 200 triggers of a
network, then over the 32 networks; band: standard error over the networks. The bounds 0.005 and
0.03 Hz are compared with the published WS exp03_2, cascade by cascade. The script stops if a
check fails.

Output: own_supp_node_failure_only.pdf (Supplementary Fig. 12), node_failure_only_numbers.txt
(checks and plotted values).
=#
include(joinpath(@__DIR__, "common.jl"))
using ColorSchemes

const EXP24 = revision1_experiment("WS_k=4_exp24_node_failure_only_heatmap_bounds_")
const N_NETWORKS, N_TRIGGERS = 32, 200
const NUMBERS_FILE = joinpath(OUT_DIR, "node_failure_only_numbers.txt")

config(exp) = DataFrame(CSV.File(joinpath(exp_dir(exp), "config.csv")))
function result_file(exp, df_config, task_id)
    _,k,β,_,_,_,_,_,_,_,_,_,freq_bound,trip_lines,trip_nodes,_,_ = get_network_args_stripped(df_config, task_id)
    mode = "trip_lines=$trip_lines,trip_nodes=$trip_nodes"
    return joinpath(exp_dir(exp), "k=$k,β=$β", mode, "$mode,freq_bound=$freq_bound", string_network_args(df_config, task_id) * ".csv")
end
read_result(file) = DataFrame(CSV.File(file; types=Dict(:trigger => String, :failed_lines => String, :failed_nodes => String), validate=false))

################################################################################
# WS exp24: all result files, mean over triggers per network
################################################################################
df24 = config(EXP24)
@assert nrow(df24) == 9 * 25 * N_NETWORKS
results = Dict((row.inertia_values, row.freq_bounds, row.ensemble_element) => read_result(result_file(EXP24, df24, row.ArrayTaskID))
               for row in eachrow(df24)) # (I, f_b, network) => result
const INERTIA = sort(unique(df24.inertia_values))
const F_B = sort(unique(df24.freq_bounds))
all_results = values(results)

checks = Pair{String,Bool}[
    "7200 result files with 200 triggers each" => length(results) == 7200 && all(nrow(r) == N_TRIGGERS for r in all_results),
    "no line failure in any cascade (node-failure-only model)" => all(all(r.number_failures_lines .== 0) for r in all_results),
    "every run ends in a steady state (retcode Terminated)" => all(all(r.retcode .== "Terminated") for r in all_results),
    "triggers are the lines 1 to 200 in this order" => all(r.trigger == string.(1:N_TRIGGERS) for r in all_results),
    "bounds = the 25 of the heatmap (exp04 up to 0.15 Hz)" => F_B == [0.005:0.005:0.1; 0.11:0.01:0.15],
]

# ensemble mean and standard error over the networks of the per-network means
net_means(I, f) = [mean(results[(I, f, g)].number_failures_nodes) for g in 1:N_NETWORKS]
avg = Dict((I, f) => mean(net_means(I, f)) for I in INERTIA, f in F_B)
se = Dict((I, f) => std(net_means(I, f)) / sqrt(N_NETWORKS) for I in INERTIA, f in F_B)

################################################################################
# Comparison with the published WS exp03_2 (bounds 0.005 and 0.03 Hz, β = 0.5)
################################################################################
df32 = config(WS_EXP03_2) # all β: `get_network_args` takes the task id as row number
n_cmp = 0; n_diff = 0; diffs = String[]
for row in eachrow(df32)
    row.β == 0.5 || continue
    published = read_result(result_file(WS_EXP03_2, df32, row.ArrayTaskID))
    rerun = results[(row.inertia_values, row.freq_bounds, row.ensemble_element)]
    global n_cmp += nrow(published)
    d = findall(published.number_failures_nodes .!= rerun.number_failures_nodes)
    global n_diff += length(d)
    for t in d
        push!(diffs, @sprintf("I = %g, f_b = %g, network %d, trigger %d: published %d, exp24 %d nodes",
            row.inertia_values, row.freq_bounds, row.ensemble_element, t, published.number_failures_nodes[t], rerun.number_failures_nodes[t]))
    end
end
published_avg = filter(r -> r.β == 0.5, DataFrame(CSV.File(joinpath(exp_dir(WS_EXP03_2), "avg_error.csv"))))
max_mean_diff = maximum(abs(r.ensemble_avg_node_failures - avg[(r.inertia_values, r.freq_bounds)]) for r in eachrow(published_avg))
push!(checks, "exp03_2 has 2 x 9 x 32 tasks at β = 0.5" => count(==(0.5), df32.β) == 576)

# Statement of the caption: <n> decreases with increasing f_b
increases = [(I, F_B[j], F_B[j+1], avg[(I, F_B[j+1])] - avg[(I, F_B[j])]) for I in INERTIA for j in 1:length(F_B)-1 if avg[(I, F_B[j+1])] > avg[(I, F_B[j])]]
significant = filter(((I, f1, f2, d),) -> d > se[(I, f1)] + se[(I, f2)], increases) # larger than both standard errors
push!(checks, "every plotted <n> > 0 (the logarithmic axis drops no point)" => all(>(0), values(avg)))

open(NUMBERS_FILE, "w") do io
    println(io, "Data: ", EXP24)
    println(io, "Published reference: ", WS_EXP03_2, "\n")
    for (k, v) in checks
        println(io, v ? "OK   " : "FAIL ", k)
    end
    println(io, @sprintf("\nReproduction of exp03_2 (f_b = 0.005, 0.03 Hz): %d of %d cascades differ in the number of node failures", n_diff, n_cmp))
    println(io, @sprintf("largest difference of the ensemble mean <n> against the published avg_error.csv: %.4f", max_mean_diff))
    foreach(d -> println(io, "  ", d), diffs)
    println(io, "\nCaption: '<n> decreases with increasing f_b'")
    println(io, "  steps f_b -> next f_b at fixed I with <n> increasing: $(length(increases)) of $(length(INERTIA) * (length(F_B) - 1))")
    foreach(x -> println(io, @sprintf("    I = %g: %g -> %g Hz, +%.4f", x...)), increases)
    println(io, "  of them larger than the sum of the two standard errors: $(length(significant))")
    println(io, "\nPlotted values <n> (standard error), rows f_b [Hz], columns I [s^2] = ", join(INERTIA, ", "))
    for f in F_B
        println(io, @sprintf("%6.3f  ", f), join([@sprintf("%7.3f (%.3f)", avg[(I, f)], se[(I, f)]) for I in INERTIA], "  "))
    end
end
all(last, checks) || error("A check failed, see $NUMBERS_FILE")

################################################################################
# Figure: <n> against I, one line per drawn bound, light (narrow) to dark blue (wide)
################################################################################
#= Bounds drawn: the 6 narrowest, then a wider bound only if its <n> lies at least a factor 3
below the last drawn line at every inertia at which that line is above FLOOR, and if it is itself
above FLOOR somewhere. FLOOR is 5 times the floor <n> = 0.002 that every bound reaches (single
nodes that lose synchrony when one of their lines is the trigger fail at any f_b). =#
const N_TOP, SEP_FACTOR, FLOOR = 6, 3.0, 0.01
curve(f) = [avg[(I, f)] for I in INERTIA]
drawn = F_B[1:N_TOP]
for f in F_B[N_TOP+1:end]
    last_curve = curve(drawn[end])
    above = last_curve .> FLOOR
    if any(curve(f) .> FLOOR) && all(last_curve[above] ./ curve(f)[above] .>= SEP_FACTOR)
        push!(drawn, f)
    end
end
open(NUMBERS_FILE, "a") do io
    println(io, "\nBounds drawn in the figure (first $N_TOP, then separated by a factor $SEP_FACTOR above <n> = $FLOOR): ",
        join(drawn, ", "), " Hz")
end

# Style of the published figure with two bounds (scripts/paper_plots/WS_vary_I_only_nodes_only_different_f_b.jl)
let fontsize = 28, markersize = 15, linewidth = 4, opacity = 0.3
    n = length(drawn)
    #= ColorBrewer Blues from 0.35 (the lighter end is too pale on white) to 1, equally spaced over
    the drawn bounds, so that neighbouring lines differ in colour =#
    colors = [get(ColorSchemes.Blues, 0.35 + 0.65 * (j - 1) / (n - 1)) for j in 1:n]
    fig = Figure(size=(800, 600), fontsize=fontsize)
    ax = Axis(fig[1, 1], xlabel=L"Inertia $I$ [$s^2$]", ylabel=L"# Node failures $\left< n \right>$", yscale=log10)
    for j in n:-1:1 # narrow bounds (light) on top
        y = curve(drawn[j])
        e = [se[(I, drawn[j])] for I in INERTIA]
        band!(ax, INERTIA, max.(y .- e, 1e-3), y .+ e, color=(colors[j], opacity))
        scatterlines!(ax, INERTIA, y, color=colors[j], linewidth=linewidth, markersize=markersize)
    end
    ylims!(ax, 1e-3, 200)
    Colorbar(fig[1, 2]; colormap=cgrad(colors, n; categorical=true), limits=(0.5, n + 0.5),
        ticks=(1:n, [@sprintf("%g", f) for f in drawn]), label=L"Frequency bound $f_b$ [Hz]")
    save(joinpath(OUT_DIR, "own_supp_node_failure_only.pdf"), fig)
end
