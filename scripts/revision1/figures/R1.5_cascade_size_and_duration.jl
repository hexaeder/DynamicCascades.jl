#=
Reviewer comment R1.5: size and duration of the cascades (Supplementary Note "Size and duration of
cascades", Supplementary Tables S3 and S4, Supplementary Figs. 20 and 21).

    julia +1.11.0 --project=. scripts/revision1/figures/R1.5_cascade_size_and_duration.jl [output folder]

Parameters of Figs. 1, 2 and 4: Watts-Strogatz (WS) networks at I = 7.5 and 30 s^2 with f_b = 0.03 and
0.15 Hz, RTS-GMLC at inertia scalings 3 and 8 with f_b = 0.3 and 1.0 Hz. The sizes F_i = l_i + n_i come
from the published experiments (WS exp04, RTS exp04), the times of the last failure from their reruns
with extended output (WS exp14, RTS_exp07); the script checks that both give the same sizes.

Output: R1.5_supp_cascade_size_distribution.pdf, R1.5_supp_cascade_duration.pdf,
R1.5_supp_tab_cascade_sizes.tex, R1.5_supp_tab_cascade_durations.tex, R1.5_numbers.txt.
=#
include(joinpath(@__DIR__, "common.jl"))

const WS_EXP14 = revision1_experiment("WS_k=4_exp14_published_networks_extended_output_")
const RTS_EXP07 = revision1_experiment("RTS_exp07_published_grid_extended_output_")

const WS_CASES = [(7.5, 0.03), (7.5, 0.15), (30.0, 0.03), (30.0, 0.15)]
const RTS_CASES = [(3.0, 0.3), (3.0, 1.0), (8.0, 0.3), (8.0, 1.0)]
const T_TRIGGER = 0.1 # time of the initial failure [s]
const N_ELEMENTS = Dict(:WS => 300, :RTS => 181) # nodes + lines: WS 100 + 200, RTS-GMLC 73 + 108
system_name(system) = system == :WS ? "Watts-Strogatz" : "power grid (RTS-GMLC)"

################################################################################
# Data
################################################################################
const CONFIGS = Dict{String,DataFrame}()
config(exp_name_date) = get!(() -> DataFrame(CSV.File(joinpath(exp_dir(exp_name_date), "config.csv"))), CONFIGS, exp_name_date)

# Result file of one task
function result_file(exp_name_date, task_id)
    dir = exp_dir(exp_name_date); df_config = config(exp_name_date)
    if "graph_seed" in names(df_config)
        _,k,β,_,_,_,_,_,_,_,_,_,f_b,tl,tn,_,_ = get_network_args_stripped(df_config, task_id)
        dir = joinpath(dir, "k=$k,β=$β"); name = string_network_args(df_config, task_id)
    else
        _,_,_,f_b,tl,tn,_,_ = RTS_get_network_args_stripped(df_config, task_id)
        name = RTS_string_network_args(df_config, task_id)
    end
    mode = "trip_lines=$tl,trip_nodes=$tn"
    return joinpath(dir, mode, "$mode,freq_bound=$f_b", name * ".csv")
end

#= One row per trigger of every task with inertia `I` and bound `f_b`: `network`, `trigger`, `l`, `n`,
`F = l + n` and `t_last` (time of the last failure after the trigger; `missing` in the published
experiments, which do not store it). =#
function cascades(exp_name_date, I, f_b)
    df_config = config(exp_name_date)
    tasks = df_config[(df_config.inertia_values .== I) .& (df_config.freq_bounds .== f_b), :]
    @assert nrow(tasks) > 0 "no task of $exp_name_date for I = $I, f_b = $f_b"
    parts = map(eachrow(tasks)) do task
        df = DataFrame(CSV.File(result_file(exp_name_date, task.ArrayTaskID)))
        l = Int.(df.number_failures_lines); n = Int.(df.number_failures_nodes)
        t_last = "t_last_failure" in names(df) ? df.t_last_failure .- T_TRIGGER : fill(missing, nrow(df))
        DataFrame(network=task.ensemble_element, trigger=1:nrow(df), l=l, n=n, F=l .+ n, t_last=t_last)
    end
    return reduce(vcat, parts)
end

txt = IOBuffer()
out(s) = (println(s); println(txt, s))

# Number of elements and of nodes that can fail (caption of the size table)
g_rts = import_system(:rtsgmlc)
nodes_rts = describe_nodes(g_rts)
n_inertia = count(nodes_rts.type .!= :load) # generators and synchronous condensers, the only swing nodes
@assert nrow(nodes_rts) + nrow(describe_edges(g_rts)) == N_ELEMENTS[:RTS]
out("RTS-GMLC: N = $(nrow(nodes_rts)) nodes, M = $(nrow(describe_edges(g_rts))) lines, $n_inertia nodes with inertia (can fail), so at most $(n_inertia + nrow(describe_edges(g_rts))) of $(N_ELEMENTS[:RTS]) elements can fail")

size_data = Dict{Tuple{Symbol,Float64,Float64},DataFrame}() # published sizes
time_data = Dict{Tuple{Symbol,Float64,Float64},DataFrame}() # reruns with failure times
for (system, cases, published, rerun) in ((:WS, WS_CASES, WS_EXP04, WS_EXP14), (:RTS, RTS_CASES, RTS_EXP04, RTS_EXP07))
    for (I, f_b) in cases
        old = cascades(published, I, f_b); new = cascades(rerun, I, f_b)
        @assert old.network == new.network && old.trigger == new.trigger
        differ = count((old.l .!= new.l) .| (old.n .!= new.n))
        out(@sprintf("check %-3s I = %4.1f, f_b = %4.2f Hz: %5d cascades, %d differ between published data and rerun", system, I, f_b, nrow(new), differ))
        size_data[(system, I, f_b)] = old
        time_data[(system, I, f_b)] = new
    end
end

for (system, cases) in ((:WS, WS_CASES), (:RTS, RTS_CASES))
    df = size_data[(system, cases[1]...)]
    out("$system: $(length(unique(df.network))) networks, $(maximum(df.trigger)) triggers (lines) per network, $(nrow(df)) triggers per parameter set")
end

# Second maximum of the WS size distribution (caption of the size figure): counts in bins of width 10
for (I, f_b) in WS_CASES
    F = size_data[(:WS, I, f_b)].F
    out("WS second maximum I = $I, f_b = $f_b Hz: counts for F in [10,20), [20,30), ..., [90,100): " * join([count(lo .<= F .< lo + 10) for lo in 10:10:90], ", "))
end

################################################################################
# Table of the sizes (Supplementary Table S3)
################################################################################
pct(x) = @sprintf("%.1f", 100x)
# inertia in a table cell: WS in s^2 (siunitx), RTS-GMLC the dimensionless scaling factor
I_cell(system, I) = system == :WS ? "\\SI{$(I)}{\\second\\squared}" : (I == round(I) ? string(Int(I)) : string(I))
open(joinpath(OUT_DIR, "R1.5_supp_tab_cascade_sizes.tex"), "w") do io
    println(io, "\\begin{tabular}{lrrrrrrrr}\n\\toprule")
    println(io, "network & \$I\$ & \$f_b\$ [Hz] & \$\\langle F\\rangle\$ & \$F=0\$ & \$\\langle F \\mid F>0\\rangle\$ & \$F\\geq 10\$ & \$F\\geq 50\$ & max \$F\$ (\$l + n\$, \\% of \$N+M\$) \\\\\n\\midrule")
    for (system, cases) in ((:WS, WS_CASES), (:RTS, RTS_CASES))
        for (I, f_b) in cases
            df = size_data[(system, I, f_b)]; F = df.F; i = argmax(F)
            println(io, "$(system_name(system)) & $(I_cell(system, I)) & $f_b & $(@sprintf("%.2f", mean(F))) & $(pct(mean(F .== 0)))\\,\\% & $(@sprintf("%.1f", mean(F[F .> 0]))) & $(pct(mean(F .>= 10)))\\,\\% & $(pct(mean(F .>= 50)))\\,\\% & $(F[i]) ($(df.l[i]) + $(df.n[i]), $(pct(F[i] / N_ELEMENTS[system]))\\,\\%) \\\\")
            out(@sprintf("size %-3s I = %4.1f, f_b = %4.2f Hz: triggers %d, <F> = %.2f, F=0 %s %%, <F|F>0> = %.1f, F>=10 %s %%, F>=50 %s %%, max F = %d (l = %d, n = %d, %s %%), share of failures in F>=10: %s %%",
                system, I, f_b, length(F), mean(F), pct(mean(F .== 0)), mean(F[F .> 0]), pct(mean(F .>= 10)), pct(mean(F .>= 50)), F[i], df.l[i], df.n[i], pct(F[i] / N_ELEMENTS[system]), pct(sum(F[F .>= 10]) / sum(F))))
        end
        system == :WS && println(io, "\\midrule")
    end
    println(io, "\\bottomrule\n\\end{tabular}")
end

# Cascades of the Braessness (Fig. 4): triggers with a failure under at least one of the two bounds
for (system, I, f_n, f_w) in ((:WS, 7.5, 0.03, 0.15), (:RTS, 3.0, 0.3, 1.0))
    a = size_data[(system, I, f_n)]; b = size_data[(system, I, f_w)]
    out(@sprintf("Braessness %-3s I = %.1f, f_b = %.2f/%.2f Hz: %d of %d triggers cause a failure under at least one bound", system, I, f_n, f_w, count((a.F .> 0) .| (b.F .> 0)), nrow(a)))
end

################################################################################
# Durations (Supplementary Table S4)
################################################################################
durations(system, I, f_b) = (df = time_data[(system, I, f_b)]; (df.t_last[df.F .> 0], df.t_last[df.F .>= 10]))
pooled_durations(system, cases) = reduce(vcat, [first(durations(system, c...)) for c in cases])

for (system, cases) in ((:WS, WS_CASES), (:RTS, RTS_CASES))
    for (I, f_b) in cases
        t, tb = durations(system, I, f_b)
        out(@sprintf("time %-3s I = %4.1f, f_b = %4.2f Hz: %d cascades, min %.3f s, median %.2f s, mean %.2f s, 90%% quantile %.1f s, max %.1f s, >10 s %s %%; F>=10: %d cascades, median %.1f s",
            system, I, f_b, length(t), minimum(t), median(t), mean(t), quantile(t, 0.9), maximum(t), pct(mean(t .> 10)), length(tb), isempty(tb) ? NaN : median(tb)))
    end
    t = pooled_durations(system, cases)
    out(@sprintf("time %-3s pooled: %d cascades, min %.3f s, median %.2f s, 90%% quantile %.1f s, max %.1f s", system, length(t), minimum(t), median(t), quantile(t, 0.9), maximum(t)))
end

open(joinpath(OUT_DIR, "R1.5_supp_tab_cascade_durations.tex"), "w") do io
    println(io, "\\begin{tabular}{lrrrrrrrrrr}\n\\toprule")
    println(io, "network & \$I\$ & \$f_b\$ [Hz] & cascades & median & mean & \$90\\,\\%\$ quantile & max & \$>\\SI{1}{\\second}\$ & \$>\\SI{10}{\\second}\$ & median, \$F \\geq 10\$ \\\\\n\\midrule")
    for (system, cases) in ((:WS, WS_CASES), (:RTS, RTS_CASES))
        for (I, f_b) in cases
            t, tb = durations(system, I, f_b)
            println(io, "$(system_name(system)) & $(I_cell(system, I)) & $f_b & $(length(t)) & $(@sprintf("%.2f", median(t))) & $(@sprintf("%.2f", mean(t))) & $(@sprintf("%.1f", quantile(t, 0.9))) & $(@sprintf("%.0f", maximum(t))) & $(pct(mean(t .> 1)))\\,\\% & $(pct(mean(t .> 10)))\\,\\% & $(isempty(tb) ? "--" : @sprintf("%.1f", median(tb))) \\\\")
        end
        system == :WS && println(io, "\\midrule")
    end
    println(io, "\\bottomrule\n\\end{tabular}")
end

################################################################################
# Figures
################################################################################
fontsize = 24
colors = ["#5C3D99FF", "#56B4E9FF", "#D55E00FF", "#009E73FF"]
fmt(x) = x == round(x) ? string(Int(x)) : string(x)

# Supplementary Fig. 20: distribution of the cascade sizes, a WS, b RTS-GMLC
fig = Figure(size=(1400, 500), fontsize=fontsize)
for (col, (system, cases, title, yticks)) in enumerate(((:WS, WS_CASES, "Watts-Strogatz networks", [0, 1, 10, 100, 1000]),
                                                        (:RTS, RTS_CASES, "Power grid (RTS-GMLC)", [0, 1, 10, 100])))
    ax = Axis(fig[1, col]; xlabel=L"Cascade size $F_i = l_i + n_i$", ylabel=(col == 1 ? "Count" : ""), yscale=Makie.pseudolog10,
              title=title, titlefont=:regular)
    for (ci, (I, f_b)) in enumerate(cases)
        F = size_data[(system, I, f_b)].F
        stephist!(ax, F[F .> 0]; bins=0:2:(maximum(F) + 2), color=colors[ci], linewidth=3,
                  label=(system == :WS ? L"I = %$(I)\,\mathrm{s}^2,\; f_b = %$(f_b)\,\mathrm{Hz}" : L"I = %$(fmt(I)),\; f_b = %$(f_b)\,\mathrm{Hz}"))
    end
    axislegend(ax; position=:rt, labelsize=fontsize - 4)
    ax.yticks = yticks
    Label(fig[1, col, TopLeft()], col == 1 ? "a" : "b"; fontsize=fontsize + 4, font=:bold, padding=(-40, 0, 5, 0))
end
CairoMakie.save(joinpath(OUT_DIR, "R1.5_supp_cascade_size_distribution.pdf"), fig)

# Supplementary Fig. 21: time of the last failure after the trigger, pooled over the parameter sets of each system
fig = Figure(size=(700, 500), fontsize=fontsize)
ax = Axis(fig[1, 1]; xlabel=L"$\log_{10}$(time of the last failure after the trigger [s])", ylabel="Count", yscale=Makie.pseudolog10)
for (ci, (system, cases, label)) in enumerate(((:RTS, RTS_CASES, "Power grid (RTS-GMLC)"), (:WS, WS_CASES, "Watts-Strogatz networks")))
    t = pooled_durations(system, cases)
    @assert minimum(t) >= 10^-2 && maximum(t) <= 10^3 "times outside the bins"
    hist!(ax, log10.(t); bins=-2:0.2:3, color=(colors[2ci - 1], 0.5), strokewidth=0.5, label=label)
end
axislegend(ax; position=:lt, labelsize=fontsize - 6)
ax.yticks = [0, 1, 10, 100, 1000]
CairoMakie.save(joinpath(OUT_DIR, "R1.5_supp_cascade_duration.pdf"), fig)

write(joinpath(OUT_DIR, "R1.5_numbers.txt"), String(take!(txt)))
println("\nOutput written to $OUT_DIR")
