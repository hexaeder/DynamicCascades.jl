#=
Reviewer comment R3.7 (load shed): Supplementary Note S13 "Load shed as alternative cascade
severity measure", Supplementary Figs. 27 and 28.

    julia +1.11.0 --project=. scripts/revision1/figures/R3.7_load_shed.jl [output folder]

Data: RTS_exp07 (RTS-GMLC grid of the paper, 17 inertia scalings x 52 frequency bounds x 108
trigger lines, with the failed lines and nodes of every cascade). The load shed depends only on
the failed elements and the power injections, so it is computed from the result files; no
simulation is run.

Output:
  R3.7_supp_load_shed_vs_I_and_f_b.pdf   Supplementary Fig. 27
  R3.7_supp_load_shed_vs_F.pdf           Supplementary Fig. 28
  R3.7_numbers.txt                       the numbers and statements of the Note (checked)
=#
include(joinpath(@__DIR__, "common.jl"))
using Graphs, MetaGraphs, Unitful
using NetworkDynamics: NWState, VIndex
using Random: MersenneTwister

const EXP07 = revision1_experiment("RTS_exp07_")
const CONFIG = DataFrame(CSV.File(joinpath(exp_dir(EXP07), "config.csv")))

################################################################################
# Network data. RTS-GMLC: https://github.com/GridMod/RTS-GMLC (data/RTS-GMLC/ of the package).
# The injections do not depend on the inertia scaling, so task 1 is used.
################################################################################
network = RTS_import_system_wrapper(CONFIG, 1)
x_static = DataFrame(CSV.File(joinpath(DATA_DIR, "RTS-GMLC", "steady_state_RTS-GMLC_20250604.csv"))).SteadyState
nw = nd_model_and_CB!(network; gen_model=SwingDynLoadModel, trip_lines=:dynamic, trip_nodes=:dynamic, freq_bound=1.0)

const N = nv(network)
const SWING = [i for i in 1:N if get_prop(network, i, :type) in (:gen, :syncon)] # grid-forming nodes
const P_GFM = [i in SWING ? ustrip(u"pu", get_prop(network, i, :Pmech)) : 0.0 for i in 1:N]
const P_LOAD = [ustrip(u"pu", get_prop(network, i, :Pload)) for i in 1:N] # P^GFL = -P_LOAD
const SRCDST = [(e.src, e.dst) for e in edges(network)]
# the line indices of the result files are those of the simulation: same order as edges(network)
@assert SRCDST == [(e.src, e.dst) for e in nw.im.edgevec]

# Residual of the power flow P_k = sum_j K_kj sin(θ_k - θ_j) at the steady state the cascades start from
function power_flow_residual()
    s = NWState(nw, x_static)
    θ = [s[VIndex(i, :θ)] for i in 1:N]
    flow = zeros(N)
    for e in edges(network)
        f = get_prop(network, e, :_K) * sin(θ[e.src] - θ[e.dst])
        flow[e.src] += f; flow[e.dst] -= f
    end
    return maximum(abs.(P_GFM .- P_LOAD .- flow))
end

################################################################################
# Load shed (Supplementary Note S13). A failed node keeps its load and has P^GFM = 0. Every island
# c of the grid without the trigger and the failed lines sheds its generation deficit:
#     L = sum_c max(0, -sum_{k in c} P_k),   P_k = P^GFM_k (final) + P^GFL_k.
# Relative to the total load L_total = -sum_k P^GFL_k before the cascade.
################################################################################
function load_shed(trigger, failed_lines, failed_nodes)
    P_final = copy(P_GFM); P_final[failed_nodes] .= 0.0
    P = P_final .- P_LOAD
    removed = falses(length(SRCDST)); removed[trigger] .= true; removed[failed_lines] .= true
    g = SimpleGraph(N)
    for (i, (s, d)) in enumerate(SRCDST)
        removed[i] || add_edge!(g, s, d)
    end
    L = 0.0
    for c in connected_components(g)
        Δ = sum(P[c])
        abs(Δ) < 1e-9 && (Δ = 0.0) # balanced up to rounding
        L += max(0.0, -Δ)
    end
    return L
end

# "1;7;12" -> [1, 7, 12]; missing -> Int[]
indices(x) = ismissing(x) ? Int[] : parse.(Int, split(string(x), ';'))

# One row per cascade of RTS_exp07
function load_shed_table()
    L_total = sum(P_LOAD)
    parts = map(CONFIG.ArrayTaskID) do task_id
        I, _, _, f_b, trip_lines, trip_nodes, _, _ = RTS_get_network_args_stripped(CONFIG, task_id)
        mode = "trip_lines=$trip_lines,trip_nodes=$trip_nodes"
        file = joinpath(exp_dir(EXP07), mode, "$mode,freq_bound=$f_b", RTS_string_network_args(CONFIG, task_id) * ".csv")
        df = DataFrame(CSV.File(file; types=Dict(:trigger => String, :failed_lines => String, :failed_nodes => String)))
        map(eachrow(df)) do r
            lines, nodes = indices(r.failed_lines), indices(r.failed_nodes)
            @assert length(lines) == r.number_failures_lines && length(nodes) == r.number_failures_nodes && all(in(SWING), nodes)
            (; inertia_values = I, freq_bounds = f_b, F_lines = length(lines), F_nodes = length(nodes),
               F = length(lines) + length(nodes), LD = load_shed(indices(r.trigger), lines, nodes) / L_total)
        end
    end
    return DataFrame(reduce(vcat, parts))
end
rts = load_shed_table()

# Means over the 108 trigger lines
avg = sort!(combine(groupby(rts, [:inertia_values, :freq_bounds]), :LD => mean => :LD, :F => mean => :F), [:inertia_values, :freq_bounds])

const FB_RANGE = (0.1, 1.6) # f_b range of Supplementary Fig. 27c,d (as main Fig. 2b)
# f_b of the minimum of a curve against f_b, and of its largest value above the minimum
function minimum_and_maximum(d, column)
    i_min = argmin(d[!, column])
    i_min == nrow(d) && return d.freq_bounds[i_min], NaN
    return d.freq_bounds[i_min], d.freq_bounds[i_min + argmax(d[i_min+1:end, column])]
end
features = Dict(map(unique(avg.inertia_values)) do I
    d = avg[(avg.inertia_values .== I) .& (FB_RANGE[1] .<= avg.freq_bounds .<= FB_RANGE[2]), :]
    I => (minimum_and_maximum(d, :F), minimum_and_maximum(d, :LD))
end)
wide = avg[(avg.freq_bounds .== 1.0) .& (avg.inertia_values .>= 0.5), :]
blackout = rts.LD .> 1 - 1e-9

################################################################################
# Numbers and statements of the Note, checked
################################################################################
numbers = [
    "L_total [MW]" => @sprintf("%.0f", 100 * sum(P_LOAD)),
    "P^GFM >= 0 and P^GFL <= 0 at every node" => string(all(P_GFM .>= 0) && all(P_LOAD .>= 0)),
    "grid-forming nodes" => string(length(SWING)),
    "steady state solves the power flow (residual < 1e-7)" => string(power_flow_residual() < 1e-7),
    "scaling 8: f_b of the minimum and of the Braess maximum of <F> and <L/D> [Hz]" => join(features[8.0][1], ", ") * " / " * join(features[8.0][2], ", "),
    "scalings at which minimum and maximum agree for <F> and <L/D>" =>
        join([@sprintf("%.1f", I) for I in sort(collect(keys(features))) if features[I][1] == features[I][2]], ", "),
    "wide bound: <L/D> and <F> larger at scaling 20 than at 0.5" => string(wide.LD[end] > wide.LD[1] && wide.F[end] > wide.F[1]),
    "cascades with F > 0" => string(count(rts.F .> 0)),
    "L/L_total = 1 exactly when all 33 grid-forming nodes fail" => string(blackout == (rts.F_nodes .== 33)),
    "total blackouts: F = 33 + failed lines, failed lines from ... to" =>
        "$(all(rts.F[blackout] .== 33 .+ rts.F_lines[blackout])), $(minimum(rts.F_lines[blackout])) to $(maximum(rts.F_lines[blackout]))",
]
const QUOTED = Dict(
    "L_total [MW]" => "8550",
    "P^GFM >= 0 and P^GFL <= 0 at every node" => "true",
    "grid-forming nodes" => "33",
    "steady state solves the power flow (residual < 1e-7)" => "true",
    "scaling 8: f_b of the minimum and of the Braess maximum of <F> and <L/D> [Hz]" => "0.16, 0.34 / 0.16, 0.34",
    "scalings at which minimum and maximum agree for <F> and <L/D>" => "0.2, 0.8, 1.0, 1.4, 2.0, 4.0, 6.0, 7.0, 8.0, 10.0, 15.0",
    "wide bound: <L/D> and <F> larger at scaling 20 than at 0.5" => "true",
    "cascades with F > 0" => "16002",
    "L/L_total = 1 exactly when all 33 grid-forming nodes fail" => "true",
    "total blackouts: F = 33 + failed lines, failed lines from ... to" => "true, 0 to 38",
)
check_numbers(numbers, QUOTED, "R3.7_numbers.txt")

################################################################################
# Figures: 1400 x 1050 and 800 x 600 px at font size 26, included at 0.92 and 0.52 \linewidth
# (printed font size as the other Supplementary figures). Colours and line styles of main
# Fig. 1b (bounds) and Fig. 1e,f (inertia scalings).
################################################################################
const FS = 26
const BOUNDS = [(0.2, "Narrow bounds", "#5C3D99FF"), (0.3, "Intermediate bounds", "#56B4E9FF"), (1.0, "Wide bounds", "#D55E00FF")]
const SCALINGS = [(1.0, "#000000FF", :solid), (5.0, "#4D4D4DFF", :dash), (8.0, "#8C8C8CFF", :dot), (20.0, "#ABABABFF", :dashdot)]

# Supplementary Fig. 27: a,b against the inertia scaling (as main Fig. 1b), c,d against f_b (as main Fig. 2b)
fig = Figure(size=(1400, 1050), fontsize=FS)
axa = Axis(fig[1, 1]; xlabel="Inertia scaling factor", ylabel="Load shed / total load", title="Power grid: load shed", titlefont=:regular)
axb = Axis(fig[1, 2]; xlabel="Inertia scaling factor", ylabel=L"# Failures $\left< F \right>$", title="Power grid: failures", titlefont=:regular)
for (f_b, label, color) in BOUNDS
    d = avg[(avg.freq_bounds .== f_b) .& (avg.inertia_values .>= 0.5), :]
    scatterlines!(axa, d.inertia_values, d.LD; linewidth=3, markersize=10, color, label)
    scatterlines!(axb, d.inertia_values, d.F; linewidth=3, markersize=10, color, label)
end
axislegend(axa; position=:rt, labelsize=FS - 4); axislegend(axb; position=:rt, labelsize=FS - 4)
axc = Axis(fig[2, 1]; xlabel=L"Frequency bound $f_b$ [Hz]", ylabel="Load shed / total load", title="Power grid: load shed", titlefont=:regular,
           yscale=log10, yticks=([0.01, 0.03, 0.1, 0.3, 1], ["0.01", "0.03", "0.1", "0.3", "1"]))
axd = Axis(fig[2, 2]; xlabel=L"Frequency bound $f_b$ [Hz]", ylabel=L"# Failures $\left< F \right>$", title="Power grid: failures", titlefont=:regular,
           yscale=log10, yticks=[1, 2, 5, 10, 20])
for (I, color, linestyle) in SCALINGS
    d = avg[(avg.inertia_values .== I) .& (FB_RANGE[1] .<= avg.freq_bounds .<= FB_RANGE[2]), :]
    label = "Inertia scaling $(Int(I))"
    scatterlines!(axc, d.freq_bounds, d.LD; linewidth=3, markersize=8, color, linestyle, label)
    scatterlines!(axd, d.freq_bounds, d.F; linewidth=3, markersize=8, color, linestyle, label)
end
axislegend(axc; position=:rt, labelsize=FS - 4); axislegend(axd; position=:rt, labelsize=FS - 4)
for (pos, letter) in zip([(1, 1), (1, 2), (2, 1), (2, 2)], ["a", "b", "c", "d"])
    Label(fig[pos..., TopLeft()], letter, fontsize=FS + 4, font=:bold, padding=(-50, 0, 5, 0))
end
save(joinpath(OUT_DIR, "R3.7_supp_load_shed_vs_I_and_f_b.pdf"), fig)

# Supplementary Fig. 28: L/L_total against F, every cascade with F > 0 (horizontal jitter, fixed seed)
fig = Figure(size=(800, 600), fontsize=FS)
ax = Axis(fig[1, 1]; xlabel=L"Cascade size $F$", ylabel="Load shed / total load", title="Power grid (all parameters)", titlefont=:regular)
d = rts[rts.F .> 0, :]
scatter!(ax, d.F .+ 0.3 .* randn(MersenneTwister(1), nrow(d)), d.LD; markersize=4, color=(:black, 0.25))
save(joinpath(OUT_DIR, "R3.7_supp_load_shed_vs_F.pdf"), fig)
