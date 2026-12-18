#=
Reviewer comment R2.2: characteristic frequency scale of the frequency bounds (Supplementary Note S11,
Supplementary Fig. 25 and Table S6, and the numbers of the reply).

    julia +1.11.0 --project=. scripts/revision1/figures/R2.2_frequency_scale.jl [output folder]

Data: failure-free runs WS exp15 and RTS_exp08 (peak frequency of every swing node after the loss of
each line), the published f_b scans WS exp04 and RTS exp04, and WS exp22 (f_b = 0.001 to 0.004 Hz at
I = 10, 20, 30 s^2).
  - Measured scale f̂: median of the peaks at the two end nodes of the lost line, over all lost lines
    (and networks), per system and inertia value.
  - f^max: peak of θ' of the conceptual model M θ'' + D θ' + K θ = ΔP with the parameters of each system.
  - Figure: <F> = <l> + <n> of the f_b scans against f_b / f̂; band = minimum to maximum, line = median
    over the scans of one system.

Output: R2.2_supp_fb_scale.pdf, R2.2_supp_table.tex (rows of Table S6), R2.2_frequency_scale_numbers.txt.
=#
include(joinpath(@__DIR__, "common.jl"))
using Graphs, MetaGraphs, NetworkDynamics, Unitful

const WS_EXP15 = revision1_experiment("WS_k=4_exp15_peak_frequency_without_failures_")
const RTS_EXP08 = revision1_experiment("RTS_exp08_peak_frequency_without_failures_")
const WS_EXP22 = revision1_experiment("WS_k=4_exp22_small_frequency_bounds_")

const D_WS, K_WS, D_RTS = 1.0, 3.0, 0.1
const BOUNDS = Dict("WS" => [0.01, 0.03, 0.15], "RTS" => [0.2, 0.3, 1.0]) # narrow, intermediate, wide (Fig. 1)
const I_PAPER = Dict("WS" => 7.5, "RTS" => 3.0)                         # Figs. 2 to 5
const TABLE_ROWS = [("WS", 7.5), ("WS", 30.0), ("RTS", 3.0), ("RTS", 8.0), ("RTS", 20.0)]
const TABLE_RATIOS = [(3.0, 7.5), (8.0, 30.0), (20.0, 30.0)] # RTS scaling / WS inertia of the ratios quoted in the text

################################################################################
# Conceptual model
################################################################################
"Maximum of |θ'(t)|/2π for `M θ'' + D θ' + K θ = ΔP`, θ(0) = θ'(0) = 0, in Hz."
function f_max(ΔP, M, D, K)
    η = 4M * K / D^2
    if η > 1
        ωn = sqrt(K / M); ν = D / (2M); Ω = sqrt(ωn^2 - ν^2)
        return abs(ΔP) / sqrt(K * M) * exp(-(ν / Ω) * acos(ν / ωn)) / 2π
    elseif η == 1
        return abs(ΔP) / sqrt(K * M) * exp(-1) / 2π
    else
        s = sqrt(D^2 - 4M * K); λp = (-D + s) / 2M; λm = (-D - s) / 2M
        ts = log(λm / λp) / (λp - λm)
        return abs(ΔP) / (M * (λp - λm)) * (exp(λp * ts) - exp(λm * ts)) / 2π
    end
end
"Equation for f^max in the Methods of the manuscript, with I replaced by K I (underdamped case)."
f_max_manuscript(ΔP, I, D, K) = (η = 4K * I / D^2; abs(ΔP) / (2π * sqrt(K * I)) * exp(-acos(η^(-1/2)) / sqrt(η - 1)))

################################################################################
# Network parameters: initial active line flows, couplings, nodal inertia
################################################################################
function initial_flows(network, x_static)
    nw = nd_model_and_CB!(network)
    s = NWState(nw, x_static, pflat(NWParameter(nw)))
    P = [abs(s[EIndex(i, :P)]) for i in 1:ne(nw)]
    K = [get_prop(network, e, :_K) for e in edges(network)]
    return (; P, K)
end

# WS: the 32 published networks (copied into exp15)
ws_cfg = DataFrame(CSV.File(joinpath(exp_dir(WS_EXP15), "config.csv")))
ws_P = Float64[]
for row in eachrow(unique(ws_cfg, :ensemble_element))
    graph = loadgraph(network_file(WS_EXP15, row.filepath_graph))
    network = import_system_wrapper(ws_cfg, row.ArrayTaskID; graph)
    inj = CSV.File(network_file(WS_EXP15, row.filepath_power_injections))
    set_prop!(network, 1:nv(network), :Pmech, inj[:Pmech])
    set_prop!(network, 1:nv(network), :Pload, inj[:Pload])
    x = CSV.File(network_file(WS_EXP15, row.filepath_steady_state))[:SteadyState]
    fl = initial_flows(network, collect(x))
    @assert all(fl.K .≈ K_WS)
    append!(ws_P, fl.P)
end
const N_WS_NETWORKS = length(unique(ws_cfg.ensemble_element))

# RTS-GMLC at inertia scaling 1
rts_cfg = DataFrame(CSV.File(joinpath(exp_dir(RTS_EXP08), "config.csv")))
rts_network = RTS_import_system_wrapper(rts_cfg, findfirst(==(1.0), rts_cfg.inertia_values))
rts_x = DataFrame(CSV.File(joinpath(pkgdir(DynamicCascades), "data/RTS-GMLC/steady_state_RTS-GMLC_20250604.csv"))).SteadyState
rts_fl = initial_flows(rts_network, rts_x)
rts_swing = [v for v in vertices(rts_network) if get_prop(rts_network, v, :type) in (:gen, :syncon)]
@assert all(ustrip(u"s", get_prop(rts_network, v, :damping)) ≈ D_RTS for v in rts_swing)
const M_RTS = mean(ustrip(u"s^2", get_prop(rts_network, v, :_M)) for v in rts_swing) # mean inertia of the swing nodes
const K_RTS = median(rts_fl.K)
const P_WS, P_RTS = mean(ws_P), mean(rts_fl.P) # ΔP: mean initial active flow of the lines

# f^max with I the nodal inertia (WS) or the inertia scaling (RTS-GMLC)
fmax_b(system, I) = system == "WS" ? f_max(P_WS, I, D_WS, K_WS) : f_max(P_RTS, I * M_RTS, D_RTS, K_RTS)

################################################################################
# Measured scale f̂: median peak at the end nodes of the lost line
################################################################################
function result_file(exp, df_config, task_id)
    dir = exp_dir(exp)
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

end_node_peaks = Dict{Tuple{String,Float64},Vector{Float64}}()
n_peaks = Dict("WS" => 0, "RTS" => 0)
n_runs = Dict("WS" => 0, "RTS" => 0)
end_node_runs = DataFrame() # one row per (system, inertia value, network, lost line)
for (system, exp, cfg) in (("WS", WS_EXP15, ws_cfg), ("RTS", RTS_EXP08, rts_cfg))
    for task_id in cfg.ArrayTaskID
        df = DataFrame(CSV.File(result_file(exp, cfg, task_id)))
        I = Float64(cfg[task_id, :inertia_values])
        append!(get!(end_node_peaks, (system, I), Float64[]), df.f_peak[df.adjacent])
        n_peaks[system] += nrow(df)
        n_runs[system] += length(unique(df.trigger))
        # per lost line: how many end nodes have inertia (only swing nodes are recorded), where the largest peak is
        for g in groupby(df, :trigger)
            n_end = count(g.adjacent)
            push!(end_node_runs, (; system, I, n_end,
                max_at_end = g.adjacent[argmax(g.f_peak)],
                ends_above_rest = n_end > 0 && n_end < nrow(g) && minimum(g.f_peak[g.adjacent]) >= maximum(g.f_peak[.!g.adjacent])))
        end
    end
end
fhat(system, I) = median(end_node_peaks[(system, Float64(I))])
const WS_I = sort(unique(Float64.(ws_cfg.inertia_values)))
const RTS_I = sort(unique(Float64.(rts_cfg.inertia_values)))

same_formula = all(isapprox(fmax_b(s, I), s == "WS" ? f_max_manuscript(P_WS, I, D_WS, K_WS) : f_max_manuscript(P_RTS, I * M_RTS, D_RTS, K_RTS); rtol=1e-12)
                   for (s, Is) in (("WS", WS_I), ("RTS", RTS_I)) for I in Is)

################################################################################
# Published f_b scans in units of f̂
################################################################################
"<F> per inertia value and f_b from the `avg_error.csv` of the experiments `exps`."
function scans(exps)
    a = reduce(vcat, [select(DataFrame(CSV.File(joinpath(exp_dir(e), "avg_error.csv"))), :inertia_values, :freq_bounds,
                             [:ensemble_avg_line_failures, :ensemble_avg_node_failures] => (+) => :F) for e in exps])
    Dict(Float64(first(g.inertia_values)) => sort(DataFrame(g), :freq_bounds) for g in groupby(a, :inertia_values))
end
#= WS exp22 adds f_b = 0.001 to 0.004 Hz at I = 10, 20, 30 s^2: there f̂ is small, and the published
first bound 0.005 Hz lies already at about f̂, so the fall of <F> at small f_b / f̂ would be missing. =#
ws_scans = scans([WS_EXP04, WS_EXP22])
rts_scans = scans([RTS_EXP04])
ws_scans04 = scans([WS_EXP04])
n_zero_F = count(iszero, vcat([d.F for d in values(ws_scans)]..., [d.F for d in values(rts_scans)]...))

"""
Value of one scan (`x` = f_b / f̂, `y` = <F>) at the grid points `xg`: straight line between
neighbouring points in (log10 x, log10 y); NaN outside the first and last point (no extrapolation).
"""
function interp(x, y, xg)
    lx, ly = log10.(x), log10.(y)
    map(log10.(xg)) do g
        (g < first(lx) || g > last(lx)) && return NaN
        j = clamp(searchsortedlast(lx, g), 1, length(lx) - 1)
        t = (g - lx[j]) / (lx[j+1] - lx[j])
        10^(ly[j] + t * (ly[j+1] - ly[j]))
    end
end
"""
Band (minimum, maximum) and line (median) over the scans `sc` of one system at the grid points `xg`:
each scan divided by the f̂ of its inertia value. Kept only where at least `minc` scans have a value,
so that band and line do not jump where single scans end (NaN elsewhere, not drawn).
"""
function band(sc, system, xg; minc)
    M = reduce(hcat, [interp(d.freq_bounds ./ fhat(system, I), d.F, xg) for (I, d) in sc]) # grid point x scan
    lo, hi, md = fill(NaN, length(xg)), fill(NaN, length(xg)), fill(NaN, length(xg))
    for i in axes(M, 1)
        v = filter(!isnan, M[i, :])
        length(v) >= minc && ((lo[i], hi[i], md[i]) = (minimum(v), maximum(v), median(v)))
    end
    lo, hi, md
end
const XG = 10 .^ range(log10(0.25), log10(30); length=300) # common grid in f_b / f̂
const MINC = Dict("WS" => 7, "RTS" => 13)                  # of 9 and 17 scans (about three quarters)
bands = Dict("WS" => band(ws_scans, "WS", XG; minc=MINC["WS"]), "RTS" => band(rts_scans, "RTS", XG; minc=MINC["RTS"]))

# position of the minimum of <F> (published scans) in units of f̂, per inertia value
minpos(sc, system) = [d.freq_bounds[argmin(d.F)] / fhat(system, I) for (I, d) in sort(collect(sc); by=first)]
min_ws, min_rts = minpos(ws_scans04, "WS"), minpos(rts_scans, "RTS")
fb_range(sc) = (v = reduce(vcat, [d.freq_bounds for d in values(sc)]); "$(minimum(v)) to $(maximum(v))")
# minimum of the median line of each band (what the figure shows)
minpos_median(system) = (md = bands[system][3]; i = argmin(replace(md, NaN => Inf)); XG[i])
band_floor = Dict(s => minimum(filter(!isnan, bands[s][1])) for s in ("WS", "RTS"))

################################################################################
# Supplementary Fig. 25 (included at 0.72 \linewidth)
################################################################################
const COLOR = Dict("WS" => colorant"#5C3D99", "RTS" => colorant"#D55E00")
let
    fig = Figure(size=(800, 450), fontsize=19)
    ax = Axis(fig[1, 1]; xscale=log10, yscale=log10,
              xlabel=L"Frequency bound in units of the characteristic scale, $f_b/\hat{f}$",
              ylabel=L"# Failures $\left< F \right>$",
              xticks=([0.3, 1, 3, 10, 30], ["0.3", "1", "3", "10", "30"]),
              yticks=([0.1, 0.3, 1, 3, 10, 30, 100], ["0.1", "0.3", "1", "3", "10", "30", "100"]))
    ok(v) = .!isnan.(v)
    for (system, label, linestyle) in (("WS", "Watts-Strogatz networks", :solid), ("RTS", "RTS-GMLC", :dash))
        lo, hi, md = bands[system]
        band!(ax, XG[ok(lo)], lo[ok(lo)], hi[ok(lo)]; color=(COLOR[system], 0.25))
        lines!(ax, XG[ok(md)], md[ok(md)]; color=COLOR[system], linewidth=3.5, linestyle, label)
    end
    xlims!(ax, 0.25, 30); ylims!(ax, 0.1, 110) # 0.1: the lowest WS scan (I = 0.2 s^2) stays inside
    axislegend(ax; position=:lb, framevisible=false, patchsize=(38, 14))
    save(joinpath(OUT_DIR, "R2.2_supp_fb_scale.pdf"), fig)
end

################################################################################
# Table S6 and numbers quoted in the texts
################################################################################
sig3(x) = x >= 100 ? @sprintf("%.0f", x) : x >= 10 ? @sprintf("%.1f", x) : @sprintf("%.2f", x)
f1(x) = @sprintf("%.1f", x); f2(x) = @sprintf("%.2f", x)
mHz(x) = sig3(1e3x)
system_name(system) = system == "WS" ? "Watts-Strogatz" : "RTS-GMLC"
inertia_name(system, I) = system == "WS" ? "\$I = \\SI{$(I)}{\\second\\squared}\$" : "scaling $(Int(I))"
table = ["$(system_name(s)) & $(inertia_name(s, I)) & $(mHz(fhat(s, I))) & $(mHz(fmax_b(s, I))) \\\\" for (s, I) in TABLE_ROWS]
write(joinpath(OUT_DIR, "R2.2_supp_table.tex"), join(table, "\n") * "\n")

ratio_fhat = [fhat("RTS", Ir) / fhat("WS", Iw) for (Ir, Iw) in TABLE_RATIOS]
ratio_fmax = [fmax_b("RTS", Ir) / fmax_b("WS", Iw) for (Ir, Iw) in TABLE_RATIOS]
in_fhat(system) = BOUNDS[system] ./ fhat(system, I_PAPER[system])

# per lost line: is the largest peak at an end node of the line?
endstat(system) = (r = end_node_runs[end_node_runs.system .== system, :];
                   [(I = first(g.I), runs = nrow(g), with_end = count(>(0), g.n_end),
                     max_at_end = count(g.max_at_end), ends_above = count(g.ends_above_rest)) for g in groupby(r, :I)])
pct(a, b) = @sprintf("%.1f", 100a / b)
ws_end, rts_end = endstat("WS"), endstat("RTS")
rts_lines_by_n_end = let r = end_node_runs[(end_node_runs.system .== "RTS") .& (end_node_runs.I .== 1.0), :]
    join([string(count(==(k), r.n_end)) for k in 0:2], " / ")
end

# Reply: the inertia of Figs. 3 to 5 maximises <F>(wide) - <F>(intermediate) of Fig. 1, and the Braess
# rise of Fig. 2 is weaker there than at the inertia of the submitted Fig. 2 (WS 30 s^2, RTS-GMLC scaling 8)
Fat(sc, I, f) = (d = sc[I]; only(d.F[d.freq_bounds .== f]))
gap(sc, I, (fi, fw)) = Fat(sc, I, fw) - Fat(sc, I, fi)
argmax_gap(sc, pair) = (Is = sort(collect(keys(sc))); Is[argmax([gap(sc, I, pair) for I in Is])])
rise(sc, I) = (d = sc[I]; i = argmin(d.F); maximum(d.F[i:end]) - d.F[i]) # local maximum above the minimum minus minimum

numbers = Pair{String,String}[
    "CHECK f_max equals the equation for f^max of the manuscript with I -> K I" => "$(same_formula)",
    "CHECK failure-free runs: WS networks x inertia values, lost lines per run; RTS-GMLC inertia scalings" =>
        "$(N_WS_NETWORKS) x $(length(WS_I)), $(n_runs["WS"] ÷ (N_WS_NETWORKS * length(WS_I))); $(length(RTS_I))",
    "CHECK RTS-GMLC swing nodes" => "$(length(rts_swing))",
    "CHECK parameters: WS D, K, <|P|>; RTS-GMLC D, K (median), <|P|>, mean swing-node inertia at scaling 1 [s^2]" =>
        "$(f1(D_WS)), $(f1(K_WS)), $(f2(P_WS)); $(f1(D_RTS)), $(f1(K_RTS)), $(f2(P_RTS)), $(@sprintf("%.3f", M_RTS))",
    "CHECK f̂ at the inertia of Figs. 2 to 5: WS I = 7.5, RTS-GMLC scaling 3 [mHz]" => "$(f1(1e3fhat("WS", 7.5))), $(@sprintf("%.0f", 1e3fhat("RTS", 3.0)))",
    "CHECK ratio RTS-GMLC / WS of f̂ (table rows), range" => "$(f1(minimum(ratio_fhat))) to $(f1(maximum(ratio_fhat)))",
    "CHECK ratio RTS-GMLC / WS of f^max (b) (table rows), range" => "$(f1(minimum(ratio_fmax))) to $(f1(maximum(ratio_fmax)))",
    "CHECK bounds (narrow, intermediate, wide) in units of f̂ at the inertia of Figs. 2 to 5, ratio RTS-GMLC / WS" =>
        join(f1.(in_fhat("RTS") ./ in_fhat("WS")), ", "),
    "CHECK the same in Hz" => join(f1.(BOUNDS["RTS"] ./ BOUNDS["WS"]), ", "),
    "CHECK minimum of the median line of the band at f_b / f̂ = (WS, RTS-GMLC)" => "$(f1(minpos_median("WS"))), $(f1(minpos_median("RTS")))",
    "CHECK lowest point of the bands above the lower end of the y-axis (0.1)" => "$(f2(band_floor["WS"])), $(f2(band_floor["RTS"]))",
    "CHECK scans with <F> = 0 at some f_b (log axis)" => "$(n_zero_F)",
    "CHECK f_b range [Hz] of the scans: WS exp04; WS exp22 (and its inertia values); RTS-GMLC" =>
        "$(fb_range(ws_scans04)); $(fb_range(scans([WS_EXP22]))) at I = $(join(sort(collect(keys(scans([WS_EXP22])))), ", ")); $(fb_range(rts_scans))",
    "CHECK scans per system in the figure (WS, RTS-GMLC); minimum number of scans for the band" => "$(length(ws_scans)), $(length(rts_scans)); $(MINC["WS"]), $(MINC["RTS"])",
    "CHECK reply: inertia with the largest <F>(wide) - <F>(intermediate) of Fig. 1 (WS 0.15 - 0.03 Hz; RTS-GMLC 1.0 - 0.3 Hz)" =>
        "$(argmax_gap(ws_scans04, (0.03, 0.15))), $(argmax_gap(rts_scans, (0.3, 1.0)))",
    "CHECK reply: Braess rise (local maximum above the minimum minus minimum) weaker at the new Fig. 2 inertia: WS 7.5 vs 30, RTS-GMLC 3 vs 8" =>
        "$(f2(rise(ws_scans04, 7.5))) < $(f2(rise(ws_scans04, 30.0))): $(rise(ws_scans04, 7.5) < rise(ws_scans04, 30.0)), " *
        "$(f2(rise(rts_scans, 3.0))) < $(f2(rise(rts_scans, 8.0))): $(rise(rts_scans, 3.0) < rise(rts_scans, 8.0))",
]

# The values as they stand in the Supplementary and the reply
const QUOTED = Dict(
    "CHECK f_max equals the equation for f^max of the manuscript with I -> K I" => "true",
    "CHECK failure-free runs: WS networks x inertia values, lost lines per run; RTS-GMLC inertia scalings" => "32 x 9, 200; 17",
    "CHECK RTS-GMLC swing nodes" => "33",
    "CHECK parameters: WS D, K, <|P|>; RTS-GMLC D, K (median), <|P|>, mean swing-node inertia at scaling 1 [s^2]" => "1.0, 3.0, 0.49; 0.1, 13.7, 1.27, 0.061",
    "CHECK f̂ at the inertia of Figs. 2 to 5: WS I = 7.5, RTS-GMLC scaling 3 [mHz]" => "7.3, 91",
    "CHECK ratio RTS-GMLC / WS of f̂ (table rows), range" => "9.6 to 15.1",
    "CHECK ratio RTS-GMLC / WS of f^max (b) (table rows), range" => "6.4 to 10.0",
    "CHECK bounds (narrow, intermediate, wide) in units of f̂ at the inertia of Figs. 2 to 5, ratio RTS-GMLC / WS" => "1.6, 0.8, 0.5",
    "CHECK the same in Hz" => "20.0, 10.0, 6.7",
    "CHECK minimum of the median line of the band at f_b / f̂ = (WS, RTS-GMLC)" => "4.0, 3.1",
    "CHECK lowest point of the bands above the lower end of the y-axis (0.1)" => "0.11, 0.40",
    "CHECK scans with <F> = 0 at some f_b (log axis)" => "0",
    "CHECK f_b range [Hz] of the scans: WS exp04; WS exp22 (and its inertia values); RTS-GMLC" => "0.005 to 0.8; 0.001 to 0.004 at I = 10.0, 20.0, 30.0; 0.01 to 2.0",
    "CHECK scans per system in the figure (WS, RTS-GMLC); minimum number of scans for the band" => "9, 17; 7, 13",
    "CHECK reply: inertia with the largest <F>(wide) - <F>(intermediate) of Fig. 1 (WS 0.15 - 0.03 Hz; RTS-GMLC 1.0 - 0.3 Hz)" => "7.5, 3.0",
    "CHECK reply: Braess rise (local maximum above the minimum minus minimum) weaker at the new Fig. 2 inertia: WS 7.5 vs 30, RTS-GMLC 3 vs 8" => "0.61 < 1.00: true, 1.18 < 1.94: true",
)
check_numbers(numbers, QUOTED, "R2.2_frequency_scale_numbers.txt")

# Further numbers, not quoted in the texts, and the rows of Table S6
open(joinpath(OUT_DIR, "R2.2_frequency_scale_numbers.txt"), "a") do io
    println(io, "\n# information only")
    for (k, v) in [
        "peaks recorded (WS, RTS-GMLC)" => "$(n_peaks["WS"]), $(n_peaks["RTS"])",
        "bounds in units of f̂, WS / RTS-GMLC" => join(f1.(in_fhat("WS")), ", ") * " / " * join(f1.(in_fhat("RTS")), ", "),
        "minimum of <F> in units of f̂ over the inertia values (published scans): WS range, RTS-GMLC range" =>
            "$(f1(minimum(min_ws))) to $(f1(maximum(min_ws))), $(f1(minimum(min_rts))) to $(f1(maximum(min_rts)))",
        "minimum of <F> in units of f̂: median WS, median RTS-GMLC" => "$(f1(median(min_ws))), $(f1(median(min_rts)))",
        "WS: lost lines whose largest peak lies at an end node [%], minimum over the inertia values" =>
            pct(minimum(r.max_at_end / r.runs for r in ws_end), 1),
        "WS: both end nodes above all other nodes [%], range over the inertia values" =>
            "$(pct(minimum(r.ends_above / r.runs for r in ws_end), 1)) to $(pct(maximum(r.ends_above / r.runs for r in ws_end), 1))",
        "RTS-GMLC: lost lines with 0 / 1 / 2 end nodes with inertia" => rts_lines_by_n_end,
        "RTS-GMLC: of the lost lines with an end node with inertia, largest peak at an end node [%], range over the scalings" =>
            "$(pct(minimum(r.max_at_end / r.with_end for r in rts_end), 1)) to $(pct(maximum(r.max_at_end / r.with_end for r in rts_end), 1))",
        "'more pronounced for higher inertia': Braess rise grows with inertia, WS I = 5, 7.5, 20, 30; RTS-GMLC scaling 1, 3, 5, 8" =>
            "$(join(f2.(rise.(Ref(ws_scans04), [5.0, 7.5, 20.0, 30.0])), " < ")): $(issorted(rise.(Ref(ws_scans04), [5.0, 7.5, 20.0, 30.0]))); " *
            "$(join(f2.(rise.(Ref(rts_scans), [1.0, 3.0, 5.0, 8.0])), " < ")): $(issorted(rise.(Ref(rts_scans), [1.0, 3.0, 5.0, 8.0])))",
        ]
        println(io, "$k: $v")
    end
    println(io, "\n# Supplementary Table S6 (R2.2_supp_table.tex)")
    foreach(r -> println(io, r), table)
end
