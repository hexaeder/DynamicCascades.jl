#=
Reviewer comment R2.2: the f_b scans at the inertia of the Braessness figures (Figs. 3 to 5):
main Fig. 2 (Watts-Strogatz (WS) networks at I = 7.5 s^2, power grid at inertia scaling 3) and
Supplementary Figs. 10 (WS at I = 5, 20, 30 s^2) and 11 (power grid at scalings 1, 5, 8).

    julia +1.11.0 --project=. scripts/revision1/figures/R2.2_f_b_scans.jl [output folder]

Data: the published WS exp04 and RTS exp04 (`avg_error.csv`). Style of the published Fig. 2
(scripts/paper_plots/WS+RTS_vary_I_only_lines+nodes_f_b_vs_failures_all_subplots_in_one_fig.jl).
The y-axes of Fig. 2 and Supplementary Fig. 10 are cut; every statement the captions make about the
cut is checked, together with the minimum and the following local maximum of <F> in every panel.

Output: WS+RTS_vary_I_only_lines+nodes_f_b_vs_failures_all_subplots_in_one_fig,I_WS=7.5,I_RTS=3.pdf (Fig. 2),
WS_vary_I_only_lines+nodes_f_b_vs_failures_all_subplots_in_one_fig,I=5,20,30.pdf (Supplementary Fig. 10),
RTS_vary_I_only_lines+nodes_f_b_vs_failures_all_subplots_in_one_fig,I=1,5,8.pdf (Supplementary Fig. 11),
R2.2_f_b_scan_numbers.txt.
=#
include(joinpath(@__DIR__, "common.jl"))

const WS_LEFT_OUT = [0.16, 0.17, 0.18, 0.19, 0.2, 0.21, 0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28, 0.29, 0.3, 0.8]
const RTS_LEFT_OUT = [0.01, 0.08, 1.8, 2.0]
const WS_XTICKS = [0.005, 0.025, 0.045, 0.065, 0.085, 0.110, 0.130, 0.150]
const RTS_XTICKS = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6]

const WS_I_FIG2, RTS_I_FIG2 = 7.5, 3.0
const WS_I_SUPP = [5.0, 20.0, 30.0]
const RTS_I_SUPP = [1.0, 5.0, 8.0]
# upper ends of the cut y-axes: <F> and fraction of failing elements
const FIG2_WS_F_MAX, FIG2_WS_FRAC_MAX = 2.0, 0.02
const FIG2_RTS_F_MAX, FIG2_RTS_FRAC_MAX = 3.0, 0.04
const SUPP_WS_F_MAX, SUPP_WS_FRAC_MAX = 3.0, 0.04
const WS_TITLE = Dict(5.0 => L"Inertia $I=5.0$ $s^2$ (WS)", 20.0 => L"Inertia $I=20.0$ $s^2$ (WS)", 30.0 => L"Inertia $I=30.0$ $s^2$ (WS)")

const OPACITY = 0.30
const PATCHSIZE = (60, 30)
const LETTER_OFFSET = (80, -20)
const FONTSIZE = 50
const LABELSIZE = 48 # legend
const LETTERSIZE = FONTSIZE + 4

numbers = String[]
failed = String[]
num(s) = push!(numbers, s)
check(ok, what) = (num("CHECK " * (ok ? "ok" : "FAILED") * ": " * what); ok || push!(failed, what))

# The plotted values of one panel, read from `avg_error.csv` as `WS_f_b_vs_failures!` and `RTS_f_b_vs_failures!` read them
function scan(exp_name_date, I, left_out)
    d = DataFrame(CSV.File(joinpath(exp_dir(exp_name_date), "avg_error.csv")))
    d = d[(d.inertia_values .== I) .& [f ∉ left_out for f in d.freq_bounds], :]
    sort!(d, :freq_bounds)
    return (f_b = d.freq_bounds,
            F = d.ensemble_avg_line_failures .+ d.ensemble_avg_node_failures,
            lines = d.ensemble_avg_norm_avg_line_failures,
            nodes = d.ensemble_avg_norm_avg_node_failures)
end

# Minimum of <F> and the largest <F> above it (the local maximum of the Braess effect)
function features(s)
    i = argmin(s.F)
    above = findall(>(s.f_b[i]), s.f_b)
    j = above[argmax(s.F[above])]
    return (f_min = s.f_b[i], F_min = s.F[i], f_max = s.f_b[j], F_max = s.F[j])
end

# Writes the features of one panel and, for a cut y-axis, the f_b of the values above the cut
function panel_numbers(name, s; F_max = nothing, frac_max = nothing)
    ft = features(s)
    num(@sprintf("%s: minimum of <F> %.3f at %g Hz, local maximum above it %.3f at %g Hz", name, ft.F_min, ft.f_min, ft.F_max, ft.f_max))
    check(ft.F_max > ft.F_min, "$name: <F> rises beyond its minimum (Braess effect)")
    isnothing(F_max) && return (; ft)
    cut = s.f_b[s.F .> F_max]
    num("$name: <F> above the cut at $F_max for f_b = $(cut) Hz")
    cut_frac = s.f_b[(s.nodes .> frac_max) .| (s.lines .> frac_max)]
    num("$name: a fraction above the cut at $frac_max for f_b = $(cut_frac) Hz " *
        "(nodes at the smallest f_b: $(round(s.nodes[1], sigdigits=3)), lines: $(round(s.lines[1], sigdigits=3)))")
    return (; cut, cut_frac, ft)
end

letter!(ax, t) = text!(ax, 0, 1; text = t, space = :relative, align = (:left, :top), offset = LETTER_OFFSET,
                       fontsize = LETTERSIZE, font = :bold, color = :black)

#= One column of a figure: <F> (top) and the fractions of failing lines and nodes (bottom) against f_b.
`plot!(ax, sum_lines_nodes, normalize)` draws the scan; `F_max`, `frac_max` cut the y-axes. =#
function column!(fig, col, plot!, xticks; title, letters, ylabels, markersize, linewidth,
                 F_max = nothing, frac_max = nothing, F_ticks = nothing, frac_ticks = nothing)
    ax_summed = Axis(fig[1, col], xticklabelrotation = π/2, title = title, titlefont = :regular,
        ylabel = ylabels ? L"# Failures $\left< F \right>$" : "")
    plot!(ax_summed, true, false; opacity = OPACITY, linewidth, markersize)
    ax_separate = Axis(fig[2, col], xticklabelrotation = π/2, xlabel = L"Frequency bound $f_b$ [Hz]",
        ylabel = ylabels ? "Fractions failing elements" : "")
    plot!(ax_separate, false, true; opacity = OPACITY, linewidth, markersize)
    if !isnothing(F_max) # the lower end keeps Makie's default margin of 5 %
        ylims!(ax_summed, -0.05 * F_max, F_max); ax_summed.yticks = F_ticks
        ylims!(ax_separate, -0.05 * frac_max, frac_max); ax_separate.yticks = frac_ticks
    end
    axislegend(ax_separate, position = :rt, labelsize = LABELSIZE, patchsize = PATCHSIZE)
    ax_summed.xticks = ax_separate.xticks = xticks
    ax_summed.xlabelpadding = 15
    linkxaxes!(ax_separate, ax_summed)
    ax_summed.xticklabelsvisible = false
    letter!(ax_summed, letters[1]); letter!(ax_separate, letters[2])
end
ws_column!(fig, col, I; kwargs...) =
    column!(fig, col, (ax, s, n; kw...) -> WS_f_b_vs_failures!(WS_EXP04, WS_LEFT_OUT, [], ax, I, s, n; kw...), WS_XTICKS; kwargs...)
rts_column!(fig, col, I; kwargs...) =
    column!(fig, col, (ax, s, n; kw...) -> RTS_f_b_vs_failures!(RTS_EXP04, RTS_LEFT_OUT, ax, I, s, n; kw...), RTS_XTICKS; kwargs...)

################################################################################
# Main Fig. 2: WS at I = 7.5 (a, c), power grid at scaling 3 (b, d)
################################################################################
let
    fig = Figure(size = (1600, 1200), fontsize = FONTSIZE)
    ws_column!(fig, 1, WS_I_FIG2; title = "Watts-Strogatz networks", letters = ("a", "c"), ylabels = true, markersize = 12, linewidth = 4,
        F_max = FIG2_WS_F_MAX, frac_max = FIG2_WS_FRAC_MAX, F_ticks = 0:0.5:2, frac_ticks = 0:0.005:0.02)
    rts_column!(fig, 2, RTS_I_FIG2; title = "Power grid", letters = ("b", "d"), ylabels = false, markersize = 12, linewidth = 4,
        F_max = FIG2_RTS_F_MAX, frac_max = FIG2_RTS_FRAC_MAX, F_ticks = 0:1:3, frac_ticks = 0:0.01:0.04)
    CairoMakie.save(joinpath(OUT_DIR, "WS+RTS_vary_I_only_lines+nodes_f_b_vs_failures_all_subplots_in_one_fig,I_WS=7.5,I_RTS=3.pdf"), fig)

    r = panel_numbers("Fig. 2a,c WS I = $WS_I_FIG2", scan(WS_EXP04, WS_I_FIG2, WS_LEFT_OUT); F_max = FIG2_WS_F_MAX, frac_max = FIG2_WS_FRAC_MAX)
    check(r.cut == [0.005] && r.cut_frac == [0.005], "Fig. 2a,c: only the values at f_b = 0.005 Hz lie above the cut y-axes")
    r = panel_numbers("Fig. 2b,d power grid scaling $RTS_I_FIG2", scan(RTS_EXP04, RTS_I_FIG2, RTS_LEFT_OUT); F_max = FIG2_RTS_F_MAX, frac_max = FIG2_RTS_FRAC_MAX)
    low = [0.1, 0.12, 0.14, 0.16, 0.18]
    check(r.cut == low && r.cut_frac == low, "Fig. 2b,d: exactly the values for f_b <= 0.18 Hz lie above the cut y-axes")
    check(r.ft.F_max < FIG2_RTS_F_MAX, "Fig. 2b: the local maximum lies below the cut")
end

################################################################################
# Supplementary Fig. 10: WS at I = 5, 20, 30
################################################################################
let
    fig = Figure(size = (2880, 1440), fontsize = FONTSIZE)
    for (col, I) in enumerate(WS_I_SUPP)
        ws_column!(fig, col, I; title = WS_TITLE[I], letters = (("a", "b", "c")[col], ("d", "e", "f")[col]), ylabels = col == 1,
            markersize = 15, linewidth = 5, F_max = SUPP_WS_F_MAX, frac_max = SUPP_WS_FRAC_MAX, F_ticks = 0:1:3, frac_ticks = 0:0.01:0.04)
    end
    CairoMakie.save(joinpath(OUT_DIR, "WS_vary_I_only_lines+nodes_f_b_vs_failures_all_subplots_in_one_fig,I=5,20,30.pdf"), fig)

    cut_nodes = Bool[]
    for I in WS_I_SUPP
        r = panel_numbers("Suppl. Fig. 10 WS I = $I", scan(WS_EXP04, I, WS_LEFT_OUT); F_max = SUPP_WS_F_MAX, frac_max = SUPP_WS_FRAC_MAX)
        check(r.cut == [0.005], "Suppl. Fig. 10 I = $I: only <F> at f_b = 0.005 Hz lies above the cut at $SUPP_WS_F_MAX")
        push!(cut_nodes, r.cut_frac == [0.005])
    end
    check(cut_nodes == [true, true, false], "Suppl. Fig. 10: the node fraction at f_b = 0.005 Hz lies above 0.04 in d and e, below it in f")
end

################################################################################
# Supplementary Fig. 11: power grid at scaling 1, 5, 8 (y-axes as Makie chooses them)
################################################################################
let
    fig = Figure(size = (2880, 1440), fontsize = FONTSIZE)
    for (col, I) in enumerate(RTS_I_SUPP)
        rts_column!(fig, col, I; title = "Inertia scaling $(Int(I)) (power grid)",
            letters = (("a", "b", "c")[col], ("d", "e", "f")[col]), ylabels = col == 1, markersize = 15, linewidth = 5)
    end
    CairoMakie.save(joinpath(OUT_DIR, "RTS_vary_I_only_lines+nodes_f_b_vs_failures_all_subplots_in_one_fig,I=1,5,8.pdf"), fig)
    for I in RTS_I_SUPP
        panel_numbers("Suppl. Fig. 11 power grid scaling $I", scan(RTS_EXP04, I, RTS_LEFT_OUT))
    end
end

write(joinpath(OUT_DIR, "R2.2_f_b_scan_numbers.txt"), join(numbers, "\n") * "\n")
foreach(println, numbers)
isempty(failed) || error("Statements not reproduced: $failed")
