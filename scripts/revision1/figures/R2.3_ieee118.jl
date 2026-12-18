#=
Reviewer comment R2.3: Supplementary Figure and numbers of the Supplementary Note "Inertia
destabilization and nodal Braess's paradox in the IEEE 118-bus test system".

    julia +1.11.0 --project=. scripts/revision1/figures/R2.3_ieee118.jl [output folder]

Data: IEEE118_exp01 (17 inertia scalings x 57 frequency bounds, every line as trigger) and, for
the choice of the bounds, the published RTS_exp04. The test system (`import_system(:ieee118)`)
is dynamized like the RTS-GMLC; data from MATPOWER (https://github.com/MATPOWER/matpower/blob/master/data/case118.m),
line ratings from pglib-opf (https://github.com/power-grid-lib/pglib-opf), inertia constants from
textbooks; all sources in `data/IEEE118/README.md`.

Output: R2.3_supp_ieee118.pdf (a: as main Fig. 1b, b,c: as main Fig. 2b,d) and R2.3_numbers.txt.
=#
include(joinpath(@__DIR__, "common.jl"))
using Unitful
using Graphs: nv, ne

const IEEE_EXP = revision1_experiment("IEEE118_exp01_")
const I_FIG2 = 3.0                   # inertia scaling of main Fig. 2b,d
const RTS_BOUNDS = [0.2, 0.3, 1.0]   # narrow, intermediate, wide bounds of the RTS-GMLC (main Fig. 1b)
const LEFT_OUT_I = [0.2]             # inertia scaling not shown in main Fig. 1b
const RANGE_F_B = (0.1, 1.6)         # f_b range of main Fig. 2b,d
#= Bounds of the IEEE 118 system: the RTS-GMLC bounds scaled by the ratio of the positions of
the minima of <F> at inertia scaling 3 (0.16 / 0.32 Hz, checked below), i.e. halved; the
intermediate bound is the minimum itself (0.15 Hz is not in the grid). =#
const BOUNDS = [0.1, 0.16, 0.5]

numbers = Pair{String,String}[]
num(k, v) = push!(numbers, k => string(v))

#= <F> and the fractions of failed elements of an RTS-type experiment (one network) from
`avg_error.csv`, at one inertia scaling `I` or one bound `f_b`. =#
function curve(exp_name_date; I = nothing, f_b = nothing)
    d = DataFrame(CSV.File(joinpath(exp_dir(exp_name_date), "avg_error.csv")))
    isnothing(I) || (d = d[d.inertia_values .== I, :])
    isnothing(f_b) || (d = d[d.freq_bounds .== f_b, :])
    sort!(d, isnothing(I) ? :inertia_values : :freq_bounds)
    return (I = d.inertia_values, f_b = d.freq_bounds, F = d.ensemble_avg_line_failures .+ d.ensemble_avg_node_failures,
            lines = d.ensemble_avg_norm_avg_line_failures, nodes = d.ensemble_avg_norm_avg_node_failures,
            n = d.ensemble_avg_node_failures, l = d.ensemble_avg_line_failures)
end
in_range(c) = findall(f -> RANGE_F_B[1] <= f <= RANGE_F_B[2], c.f_b)

#= Braess hump in the f_b range of main Fig. 2: the local maximum is the highest interior local
maximum of <F>, the minimum the smallest <F> below it. (In the IEEE 118 system <F> falls below
this minimum again at the widest bounds, so the global minimum of the range is not the Braess
minimum.) =#
function features(c)
    r = in_range(c)
    F, f = c.F[r], c.f_b[r]
    peaks = [k for k in 2:length(F)-1 if F[k] > F[k-1] && F[k] >= F[k+1]]
    j = peaks[argmax(F[peaks])]
    i = argmin(F[1:j])
    return (f_min = f[i], F_min = F[i], f_max = f[j], F_max = F[j])
end

################################################################################
# Network and experiment
################################################################################
let
    net = import_system(:ieee118; damping = 0.1u"s", scale_inertia = 1.0, tconst = 0.01u"s")
    types = bustype.(describe_nodes(net).type)
    gen = DataFrame(CSV.File(joinpath(DATA_DIR, "IEEE118", "gen.csv")))
    branch = DataFrame(CSV.File(joinpath(DATA_DIR, "IEEE118", "branch.csv")))
    pairs = [minmax(a, b) for (a, b) in zip(branch."From Bus", branch."To Bus")]
    num("buses N; branches in the data; lines M after merging parallel circuits; merged pairs",
        "$(nv(net)); $(nrow(branch)); $(ne(net)); $(nrow(branch) - length(unique(pairs)))")
    num("generator / synchronous condenser / load nodes",
        "$(count(==(:gen), types)) / $(count(==(:syncon), types)) / $(count(==(:load), types))")
    H = Dict(c => unique(gen[gen.Category .== c, "Inertia MJ/MW"]) for c in unique(gen.Category))
    num("inertia constant H of generators / synchronous condensers [s]", "$(only(H["Steam"])) / $(only(H["Sync_Cond"]))")
    num("CHECK synchronous condensers produce no active power", all(gen[gen.Category .== "Sync_Cond", "MW Inj"] .== 0))
    p = Serialization.deserialize(joinpath(exp_dir(IEEE_EXP), "exp.params"))
    num("inertia scalings: number, smallest, largest", "$(length(p[:inertia_values])), $(minimum(p[:inertia_values])), $(maximum(p[:inertia_values]))")
    num("frequency bounds: number, smallest, largest [Hz]", "$(length(p[:freq_bounds])), $(minimum(p[:freq_bounds])), $(maximum(p[:freq_bounds]))")
    cfg = DataFrame(CSV.File(joinpath(exp_dir(IEEE_EXP), "config.csv")))
    num("damping D [s], time constant tau [s] of the experiment", "$(only(unique(cfg.γ))), $(only(unique(cfg.τ)))")
    # "like the three synchronous condensers of the RTS-GMLC"
    rts = import_system(:rtsgmlc; damping = 0.1u"s", scale_inertia = 1.0, tconst = 0.01u"s")
    num("RTS-GMLC: N; M; synchronous condensers (swing nodes without generation)",
        "$(nv(rts)); $(ne(rts)); $(count(==(:syncon), bustype.(describe_nodes(rts).type)))")
end

################################################################################
# Choice of the bounds and the statements about panels b, c
################################################################################
let
    c, crts = curve(IEEE_EXP; I = I_FIG2), curve(RTS_EXP04; I = I_FIG2)
    ft, ft_rts = features(c), features(crts)
    num("IEEE 118, scaling 3: minimum of <F> at f_b [Hz]; local maximum above it at f_b [Hz]", "$(ft.f_min); $(ft.f_max)")
    num("RTS-GMLC, scaling 3: minimum of <F> at f_b [Hz]; local maximum above it at f_b [Hz]", "$(ft_rts.f_min); $(ft_rts.f_max)")
    ratio = ft.f_min / ft_rts.f_min
    num("ratio of the positions of the minima (IEEE 118 / RTS-GMLC)", ratio)
    num("bounds: power-grid bounds times the ratio [Hz]", join(round.(RTS_BOUNDS .* ratio, digits = 3), ", "))
    num("bounds used: narrow, intermediate, wide [Hz]", join(BOUNDS, ", "))
    num("CHECK narrow and wide bound = power-grid bound times the ratio, intermediate bound = minimum",
        isapprox(BOUNDS[1], RTS_BOUNDS[1] * ratio) && isapprox(BOUNDS[3], RTS_BOUNDS[3] * ratio) && BOUNDS[2] == ft.f_min)
    Fw = only(c.F[c.f_b .== BOUNDS[3]])
    num("CHECK wide bound within 10 % of the local maximum at scaling 3", abs(Fw - ft.F_max) <= 0.1 * ft.F_max)
    r, rr = in_range(c), in_range(crts)
    num("CHECK <F> falls again above the local maximum (at 1.6 Hz below the maximum)", c.F[r][end] < ft.F_max)
    # "widening the frequency bounds beyond the minimum of <F> increases the number of failures"
    imin, imax = findfirst(==(ft.f_min), c.f_b), findfirst(==(ft.f_max), c.f_b)
    num("CHECK node and line fractions both larger at the local maximum than at the minimum", c.nodes[imax] > c.nodes[imin] && c.lines[imax] > c.lines[imin])
    num("CHECK at 1.6 Hz <F> below its minimum (IEEE 118) and above it (RTS-GMLC)", c.F[r][end] < ft.F_min && crts.F[rr][end] > ft_rts.F_min)
    num("CHECK at 1.6 Hz fewer node failures than at the local maximum and at the minimum", c.n[r][end] < c.n[imax] && c.n[r][end] < c.n[imin])
end

################################################################################
# Statements about panel a: inertia destabilizes for intermediate and wide bounds
################################################################################
for (name, f) in zip(("narrow", "intermediate", "wide"), BOUNDS)
    c = curve(IEEE_EXP; f_b = f)
    F = c.F[findall(I -> I ∉ LEFT_OUT_I, c.I)]
    imin = argmin(F)
    name == "narrow" && num("CHECK panel a, narrow: optimal inertia inside the range", 1 < imin < length(F))
    name == "intermediate" && num("CHECK panel a, intermediate: optimal inertia inside the range, <F> rises above it to its largest value at the largest inertia",
                                  1 < imin < length(F) && argmax(F) == length(F))
    name == "wide" && num("CHECK panel a, wide: <F> at the largest inertia is the largest of the curve (inertia destabilizes)", argmax(F) == length(F))
end

################################################################################
# Figure: a = main Fig. 1b, b,c = main Fig. 2b,d (one network, so no error bands as there)
################################################################################
#= Style of the other Supplementary figures: 1100 px wide, included at \linewidth, font size 19,
panel letters 23. Panels b,c are one column of main Fig. 2 scaled to this width, hence the
thinner lines. Colours of the bounds as main Fig. 1. =#
const FS, FS_LETTER, LW, MS, LW_FB, MS_FB = 19, 23, 4, 10, 2, 6
const BOUND_COLORS = ["#5C3D99FF", "#56B4E9FF", "#D55E00FF"] # narrow, intermediate, wide
let
    fig = Figure(size = (1100, 620), fontsize = FS)
    ax_a = Axis(fig[1:2, 1], xlabel = "Inertia scaling factor", ylabel = L"# Failures $\left< F \right>$")
    for (k, (name, f)) in enumerate(zip(("Narrow", "Intermediate", "Wide"), BOUNDS))
        c = curve(IEEE_EXP; f_b = f)
        keep = findall(I -> I ∉ LEFT_OUT_I, c.I)
        scatterlines!(ax_a, c.I[keep], c.F[keep], marker = :circle, markersize = MS, color = BOUND_COLORS[k], linewidth = LW,
                      label = "$name bounds ($(f) Hz)")
    end
    xlims!(ax_a, 0, 20.5); ylims!(ax_a, 0, nothing)
    axislegend(ax_a, position = :rb)
    c = curve(IEEE_EXP; I = I_FIG2)
    left_out = c.f_b[setdiff(eachindex(c.f_b), in_range(c))]
    ax_b = Axis(fig[1, 2], ylabel = L"# Failures $\left< F \right>$")
    RTS_f_b_vs_failures!(IEEE_EXP, left_out, ax_b, I_FIG2, true, false; opacity = 0.30, linewidth = LW_FB, markersize = MS_FB)
    ax_c = Axis(fig[2, 2], xticklabelrotation = π/2, xlabel = L"Frequency bound $f_b$ [Hz]", ylabel = "Fractions failing elements")
    RTS_f_b_vs_failures!(IEEE_EXP, left_out, ax_c, I_FIG2, false, true; opacity = 0.30, linewidth = LW_FB, markersize = MS_FB)
    axislegend(ax_c, position = :rt)
    ax_b.xticks = ax_c.xticks = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6]
    linkxaxes!(ax_b, ax_c); ax_b.xticklabelsvisible = false
    Label(fig[1, 1, TopLeft()], "a"; font = :bold, fontsize = FS_LETTER, padding = (0, 5, 5, 0))
    Label(fig[1, 2, TopLeft()], "b"; font = :bold, fontsize = FS_LETTER, padding = (0, 5, 5, 0))
    Label(fig[2, 2, TopLeft()], "c"; font = :bold, fontsize = FS_LETTER, padding = (0, 5, 5, 0))
    save(joinpath(OUT_DIR, "R2.3_supp_ieee118.pdf"), fig)
    # caption: the fractions are <n>/N and <l>/M
    k = findfirst(==(BOUNDS[2]), c.f_b)
    num("normalization of the fractions in panel c: nodes, lines", "$(round(Int, c.n[k] / c.nodes[k])), $(round(Int, c.l[k] / c.lines[k]))")
end

# Values in the paper and checked statements
const QUOTED = Dict(
    "buses N; branches in the data; lines M after merging parallel circuits; merged pairs" => "118; 186; 179; 7",
    "generator / synchronous condenser / load nodes" => "19 / 35 / 64",
    "inertia constant H of generators / synchronous condensers [s]" => "4.25 / 1.25",
    "CHECK synchronous condensers produce no active power" => "true",
    "inertia scalings: number, smallest, largest" => "17, 0.2, 20.0",
    "frequency bounds: number, smallest, largest [Hz]" => "57, 0.01, 2.0",
    "damping D [s], time constant tau [s] of the experiment" => "0.1, 0.01",
    "RTS-GMLC: N; M; synchronous condensers (swing nodes without generation)" => "73; 108; 3",
    "IEEE 118, scaling 3: minimum of <F> at f_b [Hz]; local maximum above it at f_b [Hz]" => "0.16; 0.52",
    "RTS-GMLC, scaling 3: minimum of <F> at f_b [Hz]; local maximum above it at f_b [Hz]" => "0.32; 0.74",
    "ratio of the positions of the minima (IEEE 118 / RTS-GMLC)" => "0.5",
    "bounds: power-grid bounds times the ratio [Hz]" => "0.1, 0.15, 0.5",
    "bounds used: narrow, intermediate, wide [Hz]" => "0.1, 0.16, 0.5",
    "CHECK narrow and wide bound = power-grid bound times the ratio, intermediate bound = minimum" => "true",
    "CHECK wide bound within 10 % of the local maximum at scaling 3" => "true",
    "CHECK <F> falls again above the local maximum (at 1.6 Hz below the maximum)" => "true",
    "CHECK node and line fractions both larger at the local maximum than at the minimum" => "true",
    "CHECK at 1.6 Hz <F> below its minimum (IEEE 118) and above it (RTS-GMLC)" => "true",
    "CHECK at 1.6 Hz fewer node failures than at the local maximum and at the minimum" => "true",
    "CHECK panel a, narrow: optimal inertia inside the range" => "true",
    "CHECK panel a, intermediate: optimal inertia inside the range, <F> rises above it to its largest value at the largest inertia" => "true",
    "CHECK panel a, wide: <F> at the largest inertia is the largest of the curve (inertia destabilizes)" => "true",
    "normalization of the fractions in panel c: nodes, lines" => "54, 178",
)
check_numbers(numbers, QUOTED, "R2.3_numbers.txt")
