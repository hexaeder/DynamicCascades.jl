#=
R2.11 (nonlinearity of the two mechanisms): main Fig. 5 (panels a, b as in the submitted version,
new panel c: the full-failure model against the larger of the two mechanisms), Supplementary
Fig. 14 (against their sum) and the numbers of the paragraph on reference models in the
Supplementary, the main text and the reply.

    julia +1.11.0 --project=. scripts/revision1/figures/R2.11_reference_models.jl [output folder]

No simulation. Data: the published Watts-Strogatz runs of main Fig. 5 (32 networks, I = 7.5 s^2,
f_b = 0.03 Hz narrow and 0.15 Hz wide): exp04 (full-failure model, B_i), exp11 (inertia-failure
model, B^Inertia_i) and exp12 (power-failure model, B^Power_i), over the 700 triggers with at
least one further failure for at least one of the two bounds.

Output: R2.11_main_fig5_braessness_mechanisms.pdf (main Fig. 5), R2.11_supp_reference_models.pdf
(Supplementary Fig. 14), R2.11_numbers.txt.
=#
include(joinpath(@__DIR__, "common.jl"))
using Random: MersenneTwister

const I_PAPER, F_NARROW, F_WIDE = 7.5, 0.03, 0.15

# One row per triggering cascade, the same triggers in the three models
tables = Dict(model => braessness_table(exp, F_NARROW, F_WIDE, I_PAPER; exclude_non_triggering=true)
              for (model, exp) in (:full => WS_EXP04, :inertia => WS_EXP11, :power => WS_EXP12))
same_triggers = tables[:full].ensemble_element == tables[:inertia].ensemble_element == tables[:power].ensemble_element &&
                tables[:full].initially_failed_line == tables[:inertia].initially_failed_line == tables[:power].initially_failed_line
@assert same_triggers
B, BI, BP = tables[:full].B, tables[:inertia].B, tables[:power].B
network = tables[:full].ensemble_element

#= Two reference models of "no interaction", without a fitted parameter: the two mechanisms add
(sum), or the full model follows the more Braess mechanism (max; the "highest single agent"
reference model of drug-combination research, Tang et al. 2015,
https://doi.org/10.3389/fphar.2015.00181). =#
B_sum = BI .+ BP
B_max = max.(BI, BP)

#= Share of cascades for which `cond` holds: per network, then the mean over networks, with a
95 % percentile bootstrap interval over networks (10 000 resamples), as in R2.4. =#
const NETWORKS = sort(unique(network))
const ROWS = [findall(==(g), network) for g in NETWORKS]
share(cond) = idxs -> mean(count(cond[ROWS[g]]) / length(ROWS[g]) for g in idxs)
boot(stat) = bootstrap_networks(stat, length(NETWORKS); n_boot=10_000, rng=MersenneTwister(1))
r2(prediction) = 1 - sum((B .- prediction) .^ 2) / sum((B .- mean(B)) .^ 2)

pct(x) = @sprintf("%.0f", 100x)
ci_pct(b) = "$(pct(b.estimate)) [$(pct(b.lower)), $(pct(b.upper))]"
f2(x) = @sprintf("%.2f", x)

numbers = [
    "CHECK same triggering cascades in the three models; number; <B>; B>0 / B<0 / B=0 (main Fig. 4)" =>
        "$same_triggers; $(length(B)); $(@sprintf("%.3f", mean(B))); $(count(>(0), B)) / $(count(<(0), B)) / $(count(==(0), B))",
    "share of cascades of a network with B = sum [%]" => ci_pct(boot(share(B .== B_sum))),
    "share of cascades of a network with B = max [%]" => ci_pct(boot(share(B .== B_max))),
    "share of cascades of a network with |B - max| <= 1 [%]" => ci_pct(boot(share(abs.(B .- B_max) .<= 1))),
    "share of cascades of a network with B >= max [%]" => ci_pct(boot(share(B .>= B_max))),
    "share of cascades of a network with B > max / B < max [%]" => "$(ci_pct(boot(share(B .> B_max)))) / $(ci_pct(boot(share(B .< B_max))))",
    "R^2 of sum / max (Supplementary Fig. 14 / main Fig. 5c)" => "$(f2(r2(B_sum))) / $(f2(r2(B_max)))",
    "minimum of B / B^Inertia / B^Power" => "$(minimum(B)) / $(minimum(BI)) / $(minimum(BP))",
    "CHECK cascades with B < -20 in the full / inertia-failure / power-failure model" => "$(count(<(-20), B)) / $(count(<(-20), BI)) / $(count(<(-20), BP))",
    "CHECK networks with at least one triggering cascade" => string(length(NETWORKS)),
]

# Values in the paper
const QUOTED = Dict(
    "CHECK same triggering cascades in the three models; number; <B>; B>0 / B<0 / B=0 (main Fig. 4)" => "true; 700; 4.790; 361 / 246 / 93",
    "share of cascades of a network with B = sum [%]" => "18 [14, 23]",
    "share of cascades of a network with B = max [%]" => "66 [58, 73]",
    "share of cascades of a network with |B - max| <= 1 [%]" => "83 [76, 89]",
    "share of cascades of a network with B >= max [%]" => "89 [85, 93]",
    "share of cascades of a network with B > max / B < max [%]" => "23 [17, 29] / 11 [7, 15]",
    "R^2 of sum / max (Supplementary Fig. 14 / main Fig. 5c)" => "0.27 / 0.84",
    "minimum of B / B^Inertia / B^Power" => "-12 / -39 / -54",
    "CHECK cascades with B < -20 in the full / inertia-failure / power-failure model" => "0 / 2 / 6",
    "CHECK networks with at least one triggering cascade" => "32",
)
check_numbers(numbers, QUOTED, "R2.11_numbers.txt")

#= B_i against a reference model, one scatter panel. Colour: number of cascades at a point, log10,
viridis, as main Fig. 5. Equal axis ranges, so that the diagonal B_i = prediction is at 45 degrees. =#
function reference_panel!(fig, pos, x, xlabel; markersize, colorrange, kw...)
    counts = combine(groupby(DataFrame(x=x, y=B), [:x, :y]), nrow => :n)
    ax = Axis(fig[pos...]; xlabel, ylabel=L"Braessness $B_i$", kw...)
    ablines!(ax, 0, 1; color=:black, linewidth=1.5)
    sc = scatter!(ax, counts.x, counts.y; color=log10.(counts.n), colormap=:viridis, colorrange, markersize)
    return ax, sc
end
logcount_max(x) = log10(maximum(combine(groupby(DataFrame(x=x, y=B), [:x, :y]), nrow => :n).n))

#= Main Fig. 5. Panels a and b as in the submitted version (scripts/paper_plots/Braess_vs_Braessness.jl:
every cascade a point, coloured by log10 of the number of cascades at that point, `get_log_count`),
new panel c below them: B_i against the larger of the two mechanisms, with the diagonal. One colour
scale for the three panels; the colour bar runs from the middle of a to the middle of c. Printed like the submitted
Fig. 5: 1000 px at the column width (246 pt), font size 34, panel letters 38, marker size 12,
colour bar 30 px wide without frame. =#
let
    fs, ms = 34, 12
    Bi, BIi, BPi, Bmaxi = Int.(B), Int.(BI), Int.(BP), Int.(B_max)
    logc = (get_log_count(BIi, Bi), get_log_count(BPi, Bi), get_log_count(Bmaxi, Bi))
    crange = (0, maximum(maximum.(logc)))
    fig = Figure(size=(1000, 1560), fontsize=fs)
    axa = Axis(fig[1, 1]; xlabel=L"$B^{\text{ Inertia}}_i$", ylabel=L"Braessness $B_i$",
               title="Watts-Strogatz networks", titlefont=:regular)
    axb = Axis(fig[2, 1]; xlabel=L"$B^{\text{ Power}}_i$", ylabel=L"Braessness $B_i$")
    lims = (-25, 68)
    axc = Axis(fig[3, 1]; xlabel=L"\max(B^{\text{ Inertia}}_i, B^{\text{ Power}}_i)", ylabel=L"Braessness $B_i$",
               limits=(lims, lims), width=470, height=470, tellwidth=false, xticks=[-20, 0, 20, 40, 60], yticks=[-20, 0, 20, 40, 60])
    scatter!(axa, BIi, Bi; markersize=ms, color=logc[1], colormap=:viridis, colorrange=crange)
    scatter!(axb, BPi, Bi; markersize=ms, color=logc[2], colormap=:viridis, colorrange=crange)
    ablines!(axc, 0, 1; color=:black, linewidth=1.5)
    sc = scatter!(axc, Bmaxi, Bi; markersize=ms, color=logc[3], colormap=:viridis, colorrange=crange)
    linkxaxes!(axa, axb); linkyaxes!(axa, axb)
    axb.xticks = [-50, -25, 0, 25, 50]
    axa.xticks = ([-50, -25, 0, 25, 50], fill("", 5)) # tick marks without numbers, as in the submitted version
    for (ax, letter) in zip((axa, axb, axc), ("a", "b", "c"))
        text!(ax, 0, 1; text=letter, space=:relative, align=(:left, :top), offset=(20, -10), fontsize=fs + 4, font=:bold, color=:black)
    end
    # One colour bar for a, b and c: it runs from the middle of a to the middle of c. Lay out once,
    # read the centres of the two axes and the cell of the colour bar, then size and place it.
    cb = Colorbar(fig[1:3, 2], sc; label=L"\log_{10}(\textrm{counts})", width=30, spinewidth=0, tellheight=false)
    Makie.update_state_before_display!(fig)
    centre(ax) = (vp = ax.scene.viewport[]; vp.origin[2] + vp.widths[2] / 2)
    cell = cb.layoutobservables.computedbbox[]
    y0, H = minimum(cell)[2], Makie.widths(cell)[2]
    h = centre(axa) - centre(axc)
    cb.height = h
    cb.valign = (centre(axc) - y0) / (H - h)
    save(joinpath(OUT_DIR, "R2.11_main_fig5_braessness_mechanisms.pdf"), fig)
end

#= Supplementary Fig. 14: B_i against the sum of the two mechanisms. Printed like the other
Supplementary figures, 1100 px at \linewidth, font size 19; the figure is 600 px wide and is
included at 600/1100 of \linewidth. =#
let
    lims = (-58, 110)
    fig = Figure(size=(600, 540), fontsize=19)
    ax, sc = reference_panel!(fig, (1, 1), B_sum, L"B^{\text{Inertia}}_i + B^{\text{Power}}_i";
                              markersize=9, colorrange=(0, logcount_max(B_sum)), limits=(lims, lims), aspect=DataAspect())
    Colorbar(fig[1, 2], sc; label=L"\log_{10}(\text{counts})")
    save(joinpath(OUT_DIR, "R2.11_supp_reference_models.pdf"), fig)
end
