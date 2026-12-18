#=
Reviewer comment R2.6: the three Supplementary Figures and the numbers of the Supplementary Note
"Multi-line and correlated triggers". A cascade is triggered by a single line or by a pair of
lines that fail at the same time: adjacent pairs (the lines share a node, the correlated
trigger) or non-adjacent pairs, 100 of each per network, drawn once and used for all parameters.

    julia +1.11.0 --project=. scripts/revision1/figures/R2.6_line_pairs.jl [output folder]

Data: Watts-Strogatz single lines: published WS exp04; pairs: WS exp23 (inertia scan), exp25
(f_b scan at I = 7.5) and exp17 (Braessness), all with the same pairs. RTS-GMLC single lines:
RTS_exp07; pairs: RTS_exp09.

Output: R2.6_supp_inertia.pdf (as main Fig. 1a,b), R2.6_supp_f_b.pdf (as main Fig. 2a,b),
R2.6_supp_braessness.pdf, the curves and Braessness statistics as CSV files, and
R2.6_numbers.txt (checked statements and quoted values).
=#
include(joinpath(@__DIR__, "common.jl"))
using Random: MersenneTwister

#= Sizes: 1100 px wide, included at \linewidth, so font size 19 prints as in the other
Supplementary figures; lines and markers as in the figures of the paper. =#
const FS, FS_LETTER = 19, 23 # font size, panel letters
const LW, MS, MS_POINT = 4, 10, 14 # line width, marker size of curves and of single estimates

const OPTIONS = [:single, :adjacent, :non_adjacent]
const LABEL = Dict(:single => "single lines", :adjacent => "adjacent pairs", :non_adjacent => "non-adjacent pairs")
const OPTION_COLOR = Dict(:single => :black, :adjacent => "#5C3D99FF", :non_adjacent => "#D55E00FF")
const BOUND_COLORS = ["#5C3D99FF", "#56B4E9FF", "#D55E00FF"] # narrow, intermediate, wide (as main Fig. 1)
const BOUND_NAMES = ["narrow", "intermediate", "wide"]

# Parameters of the figures of the paper
const WS_BOUNDS_FIG1, RTS_BOUNDS_FIG1 = [0.01, 0.03, 0.15], [0.2, 0.3, 1.0]
const RTS_LEFT_OUT_FIG1 = [0.2] # inertia scaling not shown in main Fig. 1b
const WS_I_FIG2, RTS_I_FIG2 = 7.5, 3.0
const WS_LEFT_OUT_FIG2 = [0.16, 0.17, 0.18, 0.19, 0.2, 0.21, 0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28, 0.29, 0.3, 0.8]
const RTS_LEFT_OUT_FIG2 = [0.01, 0.08, 1.8, 2.0]
# The <F> axes of the f_b figure are cut: the smallest bounds give <F> up to 31 (WS) and 25 (RTS-GMLC).
const WS_F_MAX_FIG2, RTS_F_MAX_FIG2 = 4.0, 8.0
const WS_BRAESS = (I = 7.5, narrow = 0.03, wide = 0.15)  # as main Fig. 4
const RTS_BRAESS = (I = 3.0, narrow = 0.3, wide = 1.0)

################################################################################
# Cascades (one row per trigger and parameter set)
################################################################################
WS_single = load_cascades(WS_EXP04; task_filter = row -> row.freq_bounds in WS_BOUNDS_FIG1 || row.inertia_values == WS_I_FIG2)
WS_pairs_17 = load_cascades(revision1_experiment("WS_k=4_exp17_"))
WS_pairs_23 = load_cascades(revision1_experiment("WS_k=4_exp23_"))
WS_pairs_25 = load_cascades(revision1_experiment("WS_k=4_exp25_"))
RTS_single = load_cascades(revision1_experiment("RTS_exp07_"))
RTS_pairs = load_cascades(revision1_experiment("RTS_exp09_"))

ws(option, pairs) = option == :single ? WS_single : select_option(pairs, option)
rts(option) = option == :single ? RTS_single : select_option(RTS_pairs, option)

#= <F> against `x` (:I or :f_b) with the other parameter fixed. WS (per_network): per network
the mean over its triggers, then mean and standard error over networks. RTS-GMLC (one network):
mean and standard error over triggers. =#
function F_curve(df, x, fixed_name, fixed_value; per_network)
    d = transform(df[df[!, fixed_name] .== fixed_value, :], [:n_lines, :n_nodes] => (+) => :F)
    per_network && (d = combine(groupby(d, [x, :ensemble_element]), :F => mean => :F))
    c = combine(groupby(d, x), :F => mean => :F, :F => (v -> std(v) / sqrt(length(v))) => :se, :F => length => :n)
    return sort!(c, x)
end

function band_line!(ax, x, y, se, color; linestyle=:solid, band=true, label=nothing)
    band && band!(ax, x, y .- se, y .+ se; color=(color, 0.2))
    scatterlines!(ax, x, y; color, linestyle, linewidth=LW, markersize=MS, label)
end

panel_letter!(pos, letter) = Label(pos, letter; font=:bold, fontsize=FS_LETTER, padding=(0, 5, 5, 0))

################################################################################
# Figure: <F>(I) for pairs, as main Fig. 1a,b (rows: adjacent, non-adjacent pairs)
################################################################################
fig1_curves = Dict()
let
    fig = Figure(size=(1100, 820), fontsize=FS)
    axes = Dict()
    for (row, option) in enumerate((:adjacent, :non_adjacent))
        ax_WS = Axis(fig[row, 1]; ylabel=L"# Failures $\left< F \right>$", title="Watts-Strogatz networks, $(LABEL[option])", titlefont=:regular,
                     xlabel = row == 2 ? L"Inertia $I$ [s$^2$]" : "")
        ax_RTS = Axis(fig[row, 2]; title="Power grid, $(LABEL[option])", titlefont=:regular,
                      xlabel = row == 2 ? "Inertia scaling factor" : "")
        for (j, f_b) in enumerate(WS_BOUNDS_FIG1)
            s = F_curve(WS_single, :I, :f_b, f_b; per_network=true)
            band_line!(ax_WS, s.I, s.F, s.se, BOUND_COLORS[j]; band=false)
            c = fig1_curves[(:WS, option, f_b)] = F_curve(select_option(WS_pairs_23, option), :I, :f_b, f_b; per_network=true)
            band_line!(ax_WS, c.I, c.F, c.se, BOUND_COLORS[j]; linestyle=:dash)
        end
        for (j, f_b) in enumerate(RTS_BOUNDS_FIG1)
            s = F_curve(RTS_single, :I, :f_b, f_b; per_network=false)
            s = s[[I ∉ RTS_LEFT_OUT_FIG1 for I in s.I], :]
            band_line!(ax_RTS, s.I, s.F, s.se, BOUND_COLORS[j]; band=false)
            c = F_curve(rts(option), :I, :f_b, f_b; per_network=false)
            c = fig1_curves[(:RTS, option, f_b)] = c[[I ∉ RTS_LEFT_OUT_FIG1 for I in c.I], :]
            band_line!(ax_RTS, c.I, c.F, c.se, BOUND_COLORS[j]; linestyle=:dash)
        end
        ylims!(ax_WS, 0, 6); ylims!(ax_RTS, 0, nothing) # WS as main Fig. 1a: the narrow bound at low inertia is cut off
        axes[(row, 1)] = ax_WS; axes[(row, 2)] = ax_RTS
        panel_letter!(fig[row, 1, TopLeft()], ("a", "c")[row])
        panel_letter!(fig[row, 2, TopLeft()], ("b", "d")[row])
    end
    linkyaxes!(axes[(1, 1)], axes[(2, 1)]); linkyaxes!(axes[(1, 2)], axes[(2, 2)])
    Legend(fig[3, 1:2], [[LineElement(color=c, linewidth=LW) for c in BOUND_COLORS]; LineElement(color=:gray30, linestyle=:dash, linewidth=LW); LineElement(color=:gray30, linestyle=:solid, linewidth=LW)],
           [["$(BOUND_NAMES[j]) bounds" for j in 1:3]; "pairs of lines (bands: standard error)"; "single lines (as Fig. 1a,b)"];
           orientation=:horizontal, framevisible=false, nbanks=2)
    save(joinpath(OUT_DIR, "R2.6_supp_inertia.pdf"), fig)
end

################################################################################
# Figure: <F>(f_b) for all trigger options, as main Fig. 2a,b
################################################################################
fig2_curves = Dict()
let
    fig = Figure(size=(1100, 470), fontsize=FS)
    ax_WS = Axis(fig[1, 1]; title="Watts-Strogatz networks, I = $(WS_I_FIG2) s²", titlefont=:regular, xlabel=L"Frequency bound $f_b$ [Hz]",
                 ylabel=L"# Failures $\left< F \right>$", xticklabelrotation=π/2, xticks=[0.005, 0.025, 0.045, 0.065, 0.085, 0.110, 0.130, 0.150])
    ax_RTS = Axis(fig[1, 2]; title="Power grid, inertia scaling $(Int(RTS_I_FIG2))", titlefont=:regular, xlabel=L"Frequency bound $f_b$ [Hz]",
                  xticklabelrotation=π/2, xticks=[0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6])
    for option in OPTIONS
        c = F_curve(ws(option, WS_pairs_25), :f_b, :I, WS_I_FIG2; per_network=true)
        c = fig2_curves[(:WS, option)] = c[[f ∉ WS_LEFT_OUT_FIG2 for f in c.f_b], :]
        band_line!(ax_WS, c.f_b, c.F, c.se, OPTION_COLOR[option]; label=LABEL[option])
        c = F_curve(rts(option), :f_b, :I, RTS_I_FIG2; per_network=false)
        c = fig2_curves[(:RTS, option)] = c[[f ∉ RTS_LEFT_OUT_FIG2 for f in c.f_b], :]
        band_line!(ax_RTS, c.f_b, c.F, c.se, OPTION_COLOR[option])
    end
    ylims!(ax_WS, 0, WS_F_MAX_FIG2); ylims!(ax_RTS, 0, RTS_F_MAX_FIG2)
    Legend(fig[2, 1:2], ax_WS; orientation=:horizontal, framevisible=false)
    panel_letter!(fig[1, 1, TopLeft()], "a"); panel_letter!(fig[1, 2, TopLeft()], "b")
    save(joinpath(OUT_DIR, "R2.6_supp_f_b.pdf"), fig)
end

################################################################################
# Figure: Braessness for all trigger options, at the parameters of main Fig. 4 (WS) and of the
# RTS-GMLC Braessness histogram. Only triggers with a further failure under at least one of the
# two bounds. WS: means over networks, 95 % bootstrap intervals over networks and the sign test
# over networks. RTS-GMLC (one network): every cascade is its own unit.
################################################################################
function braess(system, option)
    df, p = system == :WS ? (ws(option, WS_pairs_17), WS_BRAESS) : (rts(option), RTS_BRAESS)
    all_triggers = braessness(df, p.I, p.narrow, p.wide; exclude_non_triggering=false)
    kept = all_triggers[(all_triggers.F_narrow .+ all_triggers.F_wide) .> 0, :]
    d = system == :WS ? kept : transform(kept, :initially_failed_line => (x -> collect(1:length(x))) => :ensemble_element)
    st = braessness_statistics(d; n_boot=10_000, rng=MersenneTwister(1))
    stat(name) = only(eachrow(st[st.statistic .== name, :]))
    sign = system == :WS ? sign_test(braessness_per_network(kept).d) : nothing
    return (; system, option, n_triggers = nrow(all_triggers), n_kept = nrow(kept),
            n_networks = length(unique(kept.ensemble_element)),
            p_pos = stat("p_pos"), p_neg = stat("p_neg"), mean_B = stat("mean_B"), sign,
            F_narrow = mean(all_triggers.F_narrow), F_wide = mean(all_triggers.F_wide))
end
braess_rows = [braess(system, option) for system in (:WS, :RTS) for option in OPTIONS]
let
    fig = Figure(size=(1100, 470), fontsize=FS)
    xs = [1, 2, 3, 4.6, 5.6, 6.6]
    xticks = (xs, vcat(["WS\n$(LABEL[r.option])" for r in braess_rows[1:3]], ["power grid\n$(LABEL[r.option])" for r in braess_rows[4:6]]))
    ax = Axis(fig[1, 1]; ylabel="Fraction of cascades", xticks, xticklabelrotation=π/5, limits=(0.4, 7.2, 0, 1))
    ax2 = Axis(fig[1, 2]; ylabel=L"Average Braessness $\left< B \right>$", xticks, xticklabelrotation=π/5, limits=(0.4, 7.2, nothing, nothing))
    hlines!(ax2, [0]; color=:gray60, linestyle=:dash)
    for (name, color, label, dx) in ((:p_pos, Makie.wong_colors()[1], "B > 0", -0.12), (:p_neg, Makie.wong_colors()[2], "B < 0", 0.12))
        v = [getfield(r, name) for r in braess_rows]
        rangebars!(ax, xs .+ dx, [x.lower for x in v], [x.upper for x in v]; color, linewidth=3, whiskerwidth=10)
        scatter!(ax, xs .+ dx, [x.estimate for x in v]; color, markersize=MS_POINT, label)
    end
    axislegend(ax; position=:lt, framevisible=false)
    v = [r.mean_B for r in braess_rows]
    rangebars!(ax2, xs, [x.lower for x in v], [x.upper for x in v]; color=:black, linewidth=3, whiskerwidth=10)
    scatter!(ax2, xs, [x.estimate for x in v]; color=:black, markersize=MS_POINT)
    for a in (ax, ax2); vlines!(a, [3.8]; color=:gray80); end
    panel_letter!(fig[1, 1, TopLeft()], "a"); panel_letter!(fig[1, 2, TopLeft()], "b")
    save(joinpath(OUT_DIR, "R2.6_supp_braessness.pdf"), fig)
end

################################################################################
# Data of the figures as CSV files
################################################################################
CSV.write(joinpath(OUT_DIR, "R2.6_supp_f_b_curves.csv"),
    reduce(vcat, [insertcols(c, 1, :system => String(k[1]), :trigger => LABEL[k[2]]) for (k, c) in sort(collect(fig2_curves); by=string)]))
CSV.write(joinpath(OUT_DIR, "R2.6_supp_inertia_curves.csv"),
    reduce(vcat, [insertcols(c, 1, :system => String(k[1]), :trigger => LABEL[k[2]], :f_b => k[3]) for (k, c) in sort(collect(fig1_curves); by=string)]))
CSV.write(joinpath(OUT_DIR, "R2.6_supp_braessness.csv"), DataFrame([
    (system = String(r.system), trigger = LABEL[r.option], triggers = r.n_triggers, cascades_kept = r.n_kept, networks = r.n_networks,
     F_narrow = r.F_narrow, F_wide = r.F_wide,
     p_pos = r.p_pos.estimate, p_pos_lower = r.p_pos.lower, p_pos_upper = r.p_pos.upper,
     p_neg = r.p_neg.estimate, p_neg_lower = r.p_neg.lower, p_neg_upper = r.p_neg.upper,
     mean_B = r.mean_B.estimate, mean_B_lower = r.mean_B.lower, mean_B_upper = r.mean_B.upper,
     sign_test_n_pos = isnothing(r.sign) ? missing : r.sign.n_pos, sign_test_n = isnothing(r.sign) ? missing : r.sign.n,
     sign_test_p = isnothing(r.sign) ? missing : r.sign.p) for r in braess_rows]))

################################################################################
# Statements of the Supplementary Note and the reply, and the quoted values
################################################################################
numbers = Pair{String,String}[]
check(statement, ok) = push!(numbers, "CHECK " * statement => string(ok))
f2(x) = @sprintf("%.2f", x)

# "Per network, we draw 100 pairs of each kind at random"
for (name, df) in (("WS exp17", WS_pairs_17), ("WS exp23", WS_pairs_23), ("RTS_exp09", RTS_pairs))
    d = df[df.task_id .== first(df.task_id), :]
    check("$name: 100 adjacent and 100 non-adjacent pairs per network", count(==(:adjacent), d.option) == 100 && count(==(:non_adjacent), d.option) == 100)
end
# "for wide bounds <F> grows with inertia, and for intermediate bounds an optimal inertia exists"
for system in (:WS, :RTS), option in (:adjacent, :non_adjacent)
    bounds = system == :WS ? WS_BOUNDS_FIG1 : RTS_BOUNDS_FIG1
    w, m = fig1_curves[(system, option, bounds[3])], fig1_curves[(system, option, bounds[2])]
    check("inertia figure, $system $(LABEL[option]): wide bound, <F> at the largest inertia more than twice that at the smallest", w.F[end] > 2 * w.F[1])
    check("inertia figure, $system $(LABEL[option]): intermediate bound, minimum at an intermediate inertia", 1 < argmin(m.F) < nrow(m))
end
# WS exp25 repeats the tasks of WS exp17 at I = 7.5 with 0.03 and 0.15 Hz: same cascades
let key = [:ensemble_element, :f_b, :trigger_idx], cols = [:ensemble_element, :f_b, :trigger_idx, :trigger, :n_lines, :n_nodes]
    a = sort(WS_pairs_17[(WS_pairs_17.I .== 7.5), :], key)
    b = sort(WS_pairs_25[(WS_pairs_25.I .== 7.5) .& [f in (0.03, 0.15) for f in WS_pairs_25.f_b], :], key)
    check("WS exp25 gives the same cascades as WS exp17 at I = 7.5, 0.03 and 0.15 Hz", a[!, cols] == b[!, cols])
end
#= "<F> has its minimum at about the same bound as for single lines and rises again for wider
bounds": <F> of the pairs at the bound of the single-line minimum lies within one standard error
of their own minimum, and <F> of the pairs at the wide bound lies above their minimum. =#
for system in (:WS, :RTS)
    wide = system == :WS ? WS_BRAESS.wide : RTS_BRAESS.wide
    s1 = fig2_curves[(system, :single)]
    f_min_single = s1.f_b[argmin(s1.F)]
    for option in OPTIONS
        c = fig2_curves[(system, option)]
        i = argmin(c.F)
        check("f_b figure, $system $(LABEL[option]): <F> at the single-line minimum within one standard error of the minimum",
              only(c.F[c.f_b .== f_min_single]) - c.F[i] <= c.se[i])
        check("f_b figure, $system $(LABEL[option]): <F> rises from the minimum to the wide bound", only(c.F[c.f_b .== wide]) > c.F[i])
    end
end
# caption: the y-axes are cut at <F> = 4 (a) and 8 (b); only the values at these bounds lie above
for (system, F_max) in ((:WS, WS_F_MAX_FIG2), (:RTS, RTS_F_MAX_FIG2))
    cut = sort(unique(vcat([fig2_curves[(system, o)].f_b[fig2_curves[(system, o)].F .> F_max] for o in OPTIONS]...)))
    push!(numbers, "f_b figure, $system: bounds [Hz] with <F> above the cut at $F_max" => string(cut))
end
# "Pairs approximately double the number of failures in both systems"
for system in (:WS, :RTS), option in (:adjacent, :non_adjacent)
    r = mean(fig2_curves[(system, option)].F) / mean(fig2_curves[(system, :single)].F)
    check("f_b figure, $system $(LABEL[option]): <F> of pairs / single lines, mean over the shown bounds, between 1.5 and 3", 1.5 <= r <= 3.0)
end
# "per cascade, pairs and single lines give the same Braessness statistics within the confidence intervals"
overlap(a, b) = a.lower <= b.upper && b.lower <= a.upper
for system in (:WS, :RTS)
    s = only(filter(r -> r.system == system && r.option == :single, braess_rows))
    for r in filter(r -> r.system == system && r.option != :single, braess_rows)
        check("Braessness figure, $system $(LABEL[r.option]): intervals of p(B>0), p(B<0) and <B> overlap those of single lines",
              overlap(r.p_pos, s.p_pos) && overlap(r.p_neg, s.p_neg) && overlap(r.mean_B, s.mean_B))
    end
end
# <B> of the Watts-Strogatz networks, quoted in the Supplementary Note
for r in filter(r -> r.system == :WS, braess_rows)
    push!(numbers, "<B> WS $(LABEL[r.option]) [95 % interval]" => "$(f2(r.mean_B.estimate)) [$(f2(r.mean_B.lower)), $(f2(r.mean_B.upper))]")
end

const QUOTED = merge(Dict(k => "true" for (k, _) in numbers if startswith(k, "CHECK")), Dict(
    "f_b figure, WS: bounds [Hz] with <F> above the cut at 4.0" => "[0.005]",
    "f_b figure, RTS: bounds [Hz] with <F> above the cut at 8.0" => "[0.1, 0.12, 0.14, 0.16]",
    "<B> WS single lines [95 % interval]" => "2.79 [0.93, 5.26]",
    "<B> WS adjacent pairs [95 % interval]" => "2.63 [1.03, 4.90]",
    "<B> WS non-adjacent pairs [95 % interval]" => "2.85 [0.94, 5.36]",
))
check_numbers(numbers, QUOTED, "R2.6_numbers.txt")
