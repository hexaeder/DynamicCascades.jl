#=
R2.4 (statistics of the Braessness) and R2.8 (rewiring probability β): main Fig. 4, Supplementary
Fig. 13 a, c, e, Supplementary Figs. 17 to 19, Supplementary Table S2 and the numbers of main
text, Supplementary Note S7, Methods ("Choice of rewiring probability β") and the reply.

    julia +1.11.0 --project=. scripts/revision1/figures/R2.4_statistics.jl [output folder]

Data: the ensemble of the manuscript, WS exp04 (published, 32 networks, β = 0.5), and the
different ensembles, WS exp13 (64 networks each, β = 0.1, 0.25, 0.5, 1.0). I = 7.5 s^2, f_b =
0.03 Hz (narrow) and 0.15 Hz (wide), triggers with at least one further failure for at least
one of the two bounds (as main Fig. 4). The network is the statistical unit (`braessness_statistics`,
`sign_test` in src/statistics.jl).

Output: histograms_braessness_lines_and_nodes_full_failure,...pdf (main Fig. 4),
histograms_braessness_WS_lines,nodes_separately_full_failure,...pdf (Supplementary Fig. 13 a, c, e),
R2.4_supp_per_network.pdf, R2.4_supp_beta.pdf, R2.4_supp_histogram_new_ensemble_beta=0.5.pdf
(Supplementary Figs. 17 to 19), R2.4_supp_tab_intervals.tex (rows of Table S2), R2.4_numbers.txt.
=#
include(joinpath(@__DIR__, "common.jl"))
using Random: MersenneTwister

const EXP13 = revision1_experiment("WS_k=4_exp13_new_ensembles_vary_beta_")
const I_PAPER, F_NARROW, F_WIDE = 7.5, 0.03, 0.15
const βS = [0.1, 0.25, 0.5, 1.0]

# Braessness statistics of one ensemble (one value of β)
function ensemble(label, exp_name_date; β=nothing)
    df = braessness_table(exp_name_date, F_NARROW, F_WIDE, I_PAPER; β)
    n_triggers = nrow(braessness_table(exp_name_date, F_NARROW, F_WIDE, I_PAPER; β, exclude_non_triggering=false))
    per_network = braessness_per_network(df)
    statistics = braessness_statistics(df; n_boot=10_000)
    return (; label, β = isnothing(β) ? 0.5 : β, df, n_triggers, per_network, statistics, sign = sign_test(per_network.d))
end
row(e, name) = only(findall(==(name), e.statistics.statistic))
value(e, name) = e.statistics.estimate[row(e, name)]
lower(e, name) = e.statistics.lower[row(e, name)]
upper(e, name) = e.statistics.upper[row(e, name)]

manuscript = ensemble("manuscript", WS_EXP04)
different = [ensemble("different ensemble", EXP13; β) for β in βS]
different_05 = different[findfirst(e -> e.β == 0.5, different)]
# mean Braessness over networks of node, line and all failures (legends of Supplementary Fig. 13)
mean_B(column) = only(filter(r -> r.statistic == "mean_B", braessness_statistics(manuscript.df; column, n_boot=10_000))).estimate
mean_B_networks = Dict("nodes" => mean_B(:B_nodes), "lines" => mean_B(:B_lines), "both" => value(manuscript, "mean_B"))

#= Failures per trigger (R2.8): per network the mean number of failed lines and nodes over all
200 triggers (all_failures.csv), then mean over networks with its standard error. =#
function failures_per_trigger(exp_name_date, β, f_b)
    df = CSV.read(joinpath(exp_dir(exp_name_date), "all_failures.csv"), DataFrame)
    sel = df[(df.inertia_values .== I_PAPER) .& (df.freq_bounds .== f_b) .& (df[!, "β"] .== β), :]
    nrow(sel) == length(unique(sel.ensemble_element)) || error("one row per network expected")
    return sel.avg_line_failures .+ sel.avg_node_failures
end
fpt_manuscript = Dict(f_b => failures_per_trigger(WS_EXP04, 0.5, f_b) for f_b in (F_NARROW, F_WIDE))
fpt_different = Dict((β, f_b) => failures_per_trigger(EXP13, β, f_b) for β in βS, f_b in (F_NARROW, F_WIDE))
mean_se(v) = (estimate = mean(v), lower = mean(v) - std(v) / sqrt(length(v)), upper = mean(v) + std(v) / sqrt(length(v)))

################################################################################
# Numbers in the paper
################################################################################
pct(x) = @sprintf("%.1f", 100x)
pct0(x) = @sprintf("%.0f", 100x)
ci(e, s) = "$(pct(value(e, s))) [$(pct(lower(e, s))), $(pct(upper(e, s)))]"
sig(e) = (s = e.sign; @sprintf("%d of %d networks, p = %.2g", s.n_pos, s.n, s.p))

numbers = Pair{String,String}[
    # main text and caption of main Fig. 4
    "main: p(B>0), manuscript, mean over networks [%]" => pct0(value(manuscript, "p_pos")),
    "main: p(B<0), manuscript [%]" => pct0(value(manuscript, "p_neg")),
    "main: p(B=0), manuscript [%]" => pct0(value(manuscript, "p_zero")),
    "main: <B>, manuscript" => @sprintf("%.2f", value(manuscript, "mean_B")),
    "Supplementary Fig. 13 legends (a, c, e): <B> nodes / lines / both, mean over networks" => join([@sprintf("%.2f", mean_B_networks[k]) for k in ("nodes", "lines", "both")], " / "),
    # Supplementary Note S7
    "supp: networks with a cascade / cascades / triggers, manuscript" => "$(nrow(manuscript.per_network)) / $(nrow(manuscript.df)) / $(manuscript.n_triggers)",
    "supp: sign test, manuscript" => sig(manuscript),
    ["supp: sign test, different ensemble β = $(e.β)" => sig(e) for e in different]...,
    # reply to the reviewers
    "reply: p(B>0), manuscript [%]" => ci(manuscript, "p_pos"),
    "reply: p(B=0), manuscript [%]" => pct(value(manuscript, "p_zero")),
    "reply: range of p(B>0) over the different ensembles [%]" => "$(pct(minimum(value(e, "p_pos") for e in different))) to $(pct(maximum(value(e, "p_pos") for e in different)))",
    # R2.8: Methods "Choice of rewiring probability β" and Supplementary Fig. 18c
    "R2.8: <F> (Supplementary Fig. 18c), f_b = 0.03 Hz, β = 0.1 / 0.25 / 0.5 / 1" => join([@sprintf("%.2f", mean(fpt_different[(β, F_NARROW)])) for β in βS], " / "),
    "R2.8: <F> (Supplementary Fig. 18c), f_b = 0.15 Hz, β = 0.1 / 0.25 / 0.5 / 1" => join([@sprintf("%.2f", mean(fpt_different[(β, F_WIDE)])) for β in βS], " / "),
    "R2.8: <F>, permutation test β = 0.5 against 1 ('no significant further reduction'), f_b = 0.03 / 0.15 Hz, p" => join([@sprintf("%.2f", permutation_test(fpt_different[(0.5, f)], fpt_different[(1.0, f)]).p) for f in (F_NARROW, F_WIDE)], " / "),
    "R2.8: p(B>0), permutation test of equal network means over the four β ('no significant change'), p" => @sprintf("%.2f", permutation_test_groups([e.per_network.p_pos for e in different])),
    "R2.8: <B> > 0 at every β (lower ends of the 95 % intervals)" => join([@sprintf("%.2f", lower(e, "mean_B")) for e in different], " / "),
]

const QUOTED = Dict(
    "main: p(B>0), manuscript, mean over networks [%]" => "53",
    "main: p(B<0), manuscript [%]" => "31",
    "main: p(B=0), manuscript [%]" => "17",
    "main: <B>, manuscript" => "2.79",
    "Supplementary Fig. 13 legends (a, c, e): <B> nodes / lines / both, mean over networks" => "-0.06 / 2.85 / 2.79",
    "supp: networks with a cascade / cascades / triggers, manuscript" => "32 / 700 / 6400",
    "supp: sign test, manuscript" => "22 of 31 networks, p = 0.029",
    "supp: sign test, different ensemble β = 0.1" => "38 of 60 networks, p = 0.052",
    "supp: sign test, different ensemble β = 0.25" => "46 of 60 networks, p = 4.2e-05",
    "supp: sign test, different ensemble β = 0.5" => "41 of 59 networks, p = 0.0038",
    "supp: sign test, different ensemble β = 1.0" => "50 of 60 networks, p = 1.6e-07",
    "reply: p(B>0), manuscript [%]" => "52.5 [45.0, 60.3]",
    "reply: p(B=0), manuscript [%]" => "16.7",
    "reply: range of p(B>0) over the different ensembles [%]" => "54.7 to 60.7",
    "R2.8: <F> (Supplementary Fig. 18c), f_b = 0.03 Hz, β = 0.1 / 0.25 / 0.5 / 1" => "3.81 / 1.72 / 0.59 / 0.33",
    "R2.8: <F> (Supplementary Fig. 18c), f_b = 0.15 Hz, β = 0.1 / 0.25 / 0.5 / 1" => "5.13 / 2.86 / 1.46 / 0.60",
    "R2.8: <F>, permutation test β = 0.5 against 1 ('no significant further reduction'), f_b = 0.03 / 0.15 Hz, p" => "0.10 / 0.09",
    "R2.8: p(B>0), permutation test of equal network means over the four β ('no significant change'), p" => "0.50",
    "R2.8: <B> > 0 at every β (lower ends of the 95 % intervals)" => "4.17 / 4.77 / 1.65 / 0.96",
)
check_numbers(numbers, QUOTED, "R2.4_numbers.txt")

################################################################################
# Supplementary Table S2 (rows, in the order of the table)
################################################################################
let
    table_order = [manuscript, different_05, filter(e -> e.β != 0.5, different)...]
    table_row(e) = "  $(e.label) & $(e.β) & $(nrow(e.per_network)) & $(nrow(e.df)) & $(ci(e, "p_pos")) & $(ci(e, "p_neg")) & " *
                   @sprintf("%.2f [%.2f, %.2f]", value(e, "mean_B"), lower(e, "mean_B"), upper(e, "mean_B")) * " \\\\"
    open(joinpath(OUT_DIR, "R2.4_supp_tab_intervals.tex"), "w") do io
        println(io, "% written by scripts/revision1/figures/R2.4_statistics.jl")
        foreach(e -> println(io, table_row(e)), table_order)
    end
end

################################################################################
# Histograms: main Fig. 4 and Supplementary Fig. 19 (style of the published Fig. 4)
################################################################################
#= `fontsize` 24 for main Fig. 4 (as published); 20 for Supplementary Fig. 19, which is included
at 0.6 \linewidth and then prints at the size of the other Supplementary figures. =#
function braessness_histogram(e, title, file; fontsize=24)
    B_lines, B_nodes = e.df.B_lines, e.df.B_nodes
    B = B_lines .+ B_nodes
    fig = Figure(size=(700, 500), fontsize=fontsize)
    fig[1, 1] = ax = Axis(fig; yscale=Makie.pseudolog10, title=title, titlefont=:regular,
                          xlabel=L"Braessness $B_i$", ylabel=L"\textrm{Count}")
    all_B = vcat(B, B_lines, B_nodes)
    bins = (minimum(all_B) - 0.5):1:(maximum(all_B) + 0.5)
    mean_B = @sprintf("%.2f", value(e, "mean_B")) # mean over networks
    hist!(ax, B; label=Makie.LaTeXString("\$\\left< B \\right> = $mean_B\$"), color="#8C8C8CFF", bins=bins, strokewidth=0.2)
    axislegend(ax; position=:rt, labelsize=fontsize)
    ax.yticks = [0, 1, 10, 100, 1000, 5000]
    save(joinpath(OUT_DIR, file), fig)
end
braessness_histogram(manuscript, "Watts-Strogatz networks",
    "histograms_braessness_lines_and_nodes_full_failure,N=100,f_b_n=0.03,f_b_w=0.15,I=7.5,exclude_non_triggering=true.pdf")
braessness_histogram(different_05, "Watts-Strogatz networks, different ensemble", "R2.4_supp_histogram_new_ensemble_beta=0.5.pdf"; fontsize=20)

################################################################################
# Supplementary Fig. 13 a, c, e (node, line, node and line Braessness of the Watts-Strogatz
# networks): layout as published, legends with the mean Braessness over networks
################################################################################
let
    fontsize, labellettersize = 24, 4
    B_lines, B_nodes = manuscript.df.B_lines, manuscript.df.B_nodes
    fig = Figure(size=(700, 1300), fontsize=fontsize)
    yscale = Makie.pseudolog10
    all_B = vcat(B_lines .+ B_nodes, B_lines, B_nodes)
    bins = (minimum(all_B) - 0.5):1:(maximum(all_B) + 0.5)
    lab(text, key) = Makie.LaTeXString("$text, \$\\left< B \\right> = $(@sprintf("%.2f", mean_B_networks[key]))\$")
    fig[1, 1] = ax11 = Axis(fig; yscale, title="Watts-Strogatz networks")
    hist!(ax11, B_nodes; label=lab("Node failures", "nodes"), color=:red, bins, strokewidth=0.2)
    axislegend(ax11; position=:rt)
    fig[2, 1] = ax21 = Axis(fig; yscale, ylabel=L"\textrm{Count}")
    hist!(ax21, B_lines; label=lab("Line failures", "lines"), color=:orange, bins, strokewidth=0.2)
    axislegend(ax21; position=:rt)
    fig[3, 1] = ax31 = Axis(fig; yscale, xlabel=L"Braessness $B_i$")
    hist!(ax31, B_lines .+ B_nodes; label=lab("Node and line failures", "both"), color="#8C8C8CFF", bins, strokewidth=0.2)
    axislegend(ax31; position=:rt)
    ax11.yticks = ax21.yticks = ax31.yticks = [0, 1, 10, 100, 1000, 5000]
    ax11.xticks = ax21.xticks = ax31.xticks = [-10, 0, 10, 20, 30, 40, 50, 60]
    ax11.xticklabelsvisible = ax21.xticklabelsvisible = false
    linkxaxes!(ax11, ax21, ax31); linkyaxes!(ax11, ax21, ax31)
    for (i, letter) in enumerate(("a", "c", "e"))
        Label(fig[i, 1, TopLeft()], fontsize=fontsize + labellettersize, letter, font=:bold, padding=(-55, 0, 5, 0))
    end
    save(joinpath(OUT_DIR, "histograms_braessness_WS_lines,nodes_separately_full_failure,N=100,f_b_n=0.03,f_b_w=0.15,I=7.5,exclude_non_triggering=true.pdf"), fig)
end

const COLOR_MANUSCRIPT = :firebrick
const COLOR_POS, COLOR_NEG = Makie.wong_colors()[1], Makie.wong_colors()[2]

################################################################################
# Supplementary Fig. 17: fractions of cascades with B > 0 and B < 0 of every network
################################################################################
let
    fig = Figure(size=(1100, 470), fontsize=19) # 19 of 1100 px at \linewidth: printed size of the other Supplementary figures
    rng = MersenneTwister(1) # horizontal jitter of the points
    shown = [manuscript, different...]
    for (i, (column, statistic, title)) in enumerate(((:p_pos, "p_pos", "Fraction of cascades with B > 0"), (:p_neg, "p_neg", "Fraction of cascades with B < 0")))
        ax = Axis(fig[1, i]; ylabel="$title, per network",
                  xticks=(1:5, ["manuscript\nβ = 0.5"; ["different\nensemble\nβ = $β" for β in βS]]), limits=(0.4, 5.6, -0.03, 1.03))
        for (x, e) in enumerate(shown)
            color = e === manuscript ? COLOR_MANUSCRIPT : :gray30
            pn = e.per_network
            scatter!(ax, x .- 0.08 .+ 0.44 .* (rand(rng, nrow(pn)) .- 0.5), pn[!, column]; markersize=2.5 .* sqrt.(pn.n), color=(color, 0.35), strokewidth=0)
            rangebars!(ax, [x + 0.32], [lower(e, statistic)], [upper(e, statistic)]; color=:black, linewidth=3, whiskerwidth=10)
            scatter!(ax, [x + 0.32], [value(e, statistic)]; color=:black, markersize=11)
        end
        Label(fig[1, i, TopLeft()], ("a", "b")[i]; font=:bold, fontsize=23, padding=(0, 5, 5, 0))
    end
    elements = [MarkerElement(marker=:circle, color=(:gray30, 0.35), markersize=2.5 * sqrt(n)) for n in (5, 25, 100)]
    Legend(fig[2, 1:2], [elements..., MarkerElement(marker=:circle, color=:black, markersize=11)],
        ["network with 5", "25", "100 cascades", "mean over networks with 95 % confidence interval"]; orientation=:horizontal, framevisible=false)
    save(joinpath(OUT_DIR, "R2.4_supp_per_network.pdf"), fig)
end

################################################################################
# Supplementary Fig. 18: means over networks against β (c: failures per trigger, R2.8)
################################################################################
let
    fig = Figure(size=(1100, 820), fontsize=19)
    βticks = (βS, string.(βS)) # ticks at the simulated β
    ax = Axis(fig[1, 1]; xlabel="Rewiring probability β", ylabel="Fraction of cascades", limits=(0, 1.08, 0, 0.8), xticks=βticks)
    ax2 = Axis(fig[1, 2]; xlabel="Rewiring probability β", ylabel=L"Average Braessness $\left< B \right>$", limits=(0, 1.08, nothing, nothing), xticks=βticks)
    hlines!(ax2, [0]; color=:gray60, linestyle=:dash)
    for (s, color, label) in (("p_pos", COLOR_POS, "B > 0"), ("p_neg", COLOR_NEG, "B < 0"))
        rangebars!(ax, βS, [lower(e, s) for e in different], [upper(e, s) for e in different]; color, linewidth=3, whiskerwidth=10)
        scatterlines!(ax, βS, [value(e, s) for e in different]; color, markersize=12, label="$label, different ensembles (64 networks)")
        rangebars!(ax, [0.53], [lower(manuscript, s)], [upper(manuscript, s)]; color, linewidth=3, whiskerwidth=10)
        scatter!(ax, [0.53], [value(manuscript, s)]; color=:white, strokecolor=color, strokewidth=2, marker=:diamond, markersize=13, label="$label, manuscript (32 networks, β = 0.5)")
    end
    axislegend(ax; position=:lb, framevisible=false, labelsize=14, nbanks=1, rowgap=-3, padding=(6, 6, 0, 0)) # small, clear of the error bars
    rangebars!(ax2, βS, [lower(e, "mean_B") for e in different], [upper(e, "mean_B") for e in different]; color=:black, linewidth=3, whiskerwidth=10)
    scatterlines!(ax2, βS, [value(e, "mean_B") for e in different]; color=:black, markersize=12, label="different ensembles (64 networks)")
    rangebars!(ax2, [0.53], [lower(manuscript, "mean_B")], [upper(manuscript, "mean_B")]; color=COLOR_MANUSCRIPT, linewidth=3, whiskerwidth=10)
    scatter!(ax2, [0.53], [value(manuscript, "mean_B")]; color=:white, strokecolor=COLOR_MANUSCRIPT, strokewidth=2, marker=:diamond, markersize=13, label="manuscript (32 networks, β = 0.5)")
    axislegend(ax2; position=:rt, framevisible=false, labelsize=16)
    ax3 = Axis(fig[2, 1]; xlabel="Rewiring probability β", ylabel=L"# Failures $\left< F \right>$",
               limits=(0, 1.08, 0, 9.5), xticks=βticks) # headroom for the legend
    for (f_b, color, name) in ((F_NARROW, Makie.wong_colors()[3], "narrow"), (F_WIDE, Makie.wong_colors()[4], "wide")) # not the colours of panel a
        c = [mean_se(fpt_different[(β, f_b)]) for β in βS]
        rangebars!(ax3, βS, [x.lower for x in c], [x.upper for x in c]; color, linewidth=3, whiskerwidth=10)
        scatterlines!(ax3, βS, [x.estimate for x in c]; color, markersize=12, label=rich("f", subscript("b"), " = $f_b Hz ($name), different ensembles (64 networks)"))
        m = mean_se(fpt_manuscript[f_b])
        rangebars!(ax3, [0.53], [m.lower], [m.upper]; color, linewidth=3, whiskerwidth=10)
        scatter!(ax3, [0.53], [m.estimate]; color=:white, strokecolor=color, strokewidth=2, marker=:diamond, markersize=13, label=rich("f", subscript("b"), " = $f_b Hz, manuscript (32 networks, β = 0.5)"))
    end
    axislegend(ax3; position=:rt, framevisible=false, labelsize=16)
    for (i, j, letter) in ((1, 1, "a"), (1, 2, "b"), (2, 1, "c"))
        Label(fig[i, j, TopLeft()], letter; font=:bold, fontsize=23, padding=(0, 5, 5, 0))
    end
    save(joinpath(OUT_DIR, "R2.4_supp_beta.pdf"), fig)
end
print(read(joinpath(OUT_DIR, "R2.4_supp_tab_intervals.tex"), String))
