#=
Reviewer comment R2.9: dependence of the Braess effect on the network size (Supplementary Note S9,
Supplementary Table S5, and the numbers of the reply).

    julia +1.11.0 --project=. scripts/revision1/figures/R2.9_network_size.jl [output folder]

Data: Watts-Strogatz networks (k = 4, β = 0.5, M = 2N lines), line and node failure model,
N = 10 (WS exp18, 320 networks), 20 (exp19, 160), 50 (exp20, 64), 100 (published exp04, 32),
200 (exp21, 32). I = 7.5 s^2, f_b = 0.03 Hz (narrow) and 0.15 Hz (wide); only triggers with a
further failure for at least one of the two bounds (as for Fig. 4). Means over networks with 95 %
bootstrap intervals over networks (`braessness_statistics`), as for Supplementary Table S2.

Output: R2.9_supp_tab_size.tex (rows of Table S5), R2.9_numbers.txt.
=#
include(joinpath(@__DIR__, "common.jl"))
using Serialization

const ENSEMBLES = [
    (N = 10,  exp = revision1_experiment("WS_k=4_exp18_")),
    (N = 20,  exp = revision1_experiment("WS_k=4_exp19_")),
    (N = 50,  exp = revision1_experiment("WS_k=4_exp20_")),
    (N = 100, exp = WS_EXP04),
    (N = 200, exp = revision1_experiment("WS_k=4_exp21_")),
]
const I_PAPER, F_NARROW, F_WIDE = 7.5, 0.03, 0.15

################################################################################
# Braessness of one ensemble: one row per (network, trigger line)
################################################################################
function cascades(dir, f_b)
    df_config = DataFrame(CSV.File(joinpath(dir, "config.csv")))
    rows = findall((df_config.inertia_values .== I_PAPER) .& (df_config.freq_bounds .== f_b))
    parts = map(rows) do i
        lines, nodes = DynamicCascades.get_line_failures(dir, df_config, i)
        DataFrame(ensemble_element = df_config.ensemble_element[i], initially_failed_line = 1:length(lines),
                  lines = Int.(lines), nodes = Int.(nodes))
    end
    return sort!(vcat(parts...), [:ensemble_element, :initially_failed_line])
end

function ensemble(N, exp)
    dir = exp_dir(exp)
    n, w = cascades(dir, F_NARROW), cascades(dir, F_WIDE)
    @assert n.ensemble_element == w.ensemble_element && n.initially_failed_line == w.initially_failed_line
    all_triggers = DataFrame(ensemble_element = n.ensemble_element, B_lines = w.lines .- n.lines, B_nodes = w.nodes .- n.nodes)
    all_triggers.B = all_triggers.B_lines .+ all_triggers.B_nodes
    df = all_triggers[(n.lines .+ n.nodes .+ w.lines .+ w.nodes) .> 0, :] # triggers with a further failure (as Fig. 4)
    networks = Serialization.deserialize(joinpath(dir, "exp.params"))[:N_ensemble_size]
    nrow(all_triggers) == networks * 2N || error("N = $N: $(nrow(all_triggers)) triggers, expected $(networks * 2N)")
    return (; N, networks, triggers = nrow(all_triggers), df, pn = braessness_per_network(df),
            st = braessness_statistics(df; n_boot=10_000))
end
row(st, name) = st[only(findall(==(name), st.statistic)), :]
value(e, name) = row(e.st, name).estimate
lower(e, name) = row(e.st, name).lower
upper(e, name) = row(e.st, name).upper

ens = [ensemble(x.N, x.exp) for x in ENSEMBLES]
by_N = Dict(e.N => e for e in ens)

# check: the ensemble of the manuscript gives the numbers of Supplementary Table S2 (R2.4)
let e = by_N[100], ref = braessness_statistics(braessness_table(WS_EXP04, F_NARROW, F_WIDE, I_PAPER); n_boot=10_000)
    for s in ("p_pos", "p_neg", "mean_B")
        value(e, s) ≈ row(ref, s).estimate && lower(e, s) ≈ row(ref, s).lower || error("N = 100 differs from braessness_table in $s")
    end
end

################################################################################
# Numbers quoted in the texts
################################################################################
pct(x) = @sprintf("%.1f", 100x)
ci(e, s) = "$(pct(value(e, s))) [$(pct(lower(e, s))), $(pct(upper(e, s)))]"
const NS_LARGE = (50, 100, 200)
inside(x, e) = lower(e, "mean_B") <= x <= upper(e, "mean_B")

numbers = Pair{String,String}[
    "supp: triggers, N = 10 / 20 / 50 / 100 / 200 ('at least 6400')" => join([e.triggers for e in ens], " / "),
    "supp: N = 10, anti-Braess dominates: p(B<0) > p(B>0) and upper end of <B> interval < 0" =>
        string(value(by_N[10], "p_neg") > value(by_N[10], "p_pos") && upper(by_N[10], "mean_B") < 0),
    "supp: N = 20, <B> interval contains zero" => string(lower(by_N[20], "mean_B") <= 0 <= upper(by_N[20], "mean_B")),
    "supp: N >= 50, p(B>0) > p(B<0)" => string(all(value(by_N[N], "p_pos") > value(by_N[N], "p_neg") for N in NS_LARGE)),
    "supp and reply: <B>, N = 50 / 100 / 200 ('between 2 and 3')" => join([@sprintf("%.2f", value(by_N[N], "mean_B")) for N in NS_LARGE], " / "),
    "supp: each <B> of N = 50 / 100 / 200 within the intervals of the other two" =>
        string(all(inside(value(by_N[N], "mean_B"), by_N[N2]) for N in NS_LARGE, N2 in NS_LARGE)),
]

# The values as they stand in the Supplementary and the reply
const QUOTED = Dict(
    "supp: triggers, N = 10 / 20 / 50 / 100 / 200 ('at least 6400')" => "6400 / 6400 / 6400 / 6400 / 12800",
    "supp: N = 10, anti-Braess dominates: p(B<0) > p(B>0) and upper end of <B> interval < 0" => "true",
    "supp: N = 20, <B> interval contains zero" => "true",
    "supp: N >= 50, p(B>0) > p(B<0)" => "true",
    "supp and reply: <B>, N = 50 / 100 / 200 ('between 2 and 3')" => "2.19 / 2.79 / 2.06",
    "supp: each <B> of N = 50 / 100 / 200 within the intervals of the other two" => "true",
)

################################################################################
# Supplementary Table S5 (rows; negative numbers in math mode)
################################################################################
tex(x) = x < 0 ? @sprintf("\$%.2f\$", x) : @sprintf("%.2f", x)
ci_tex(e, s="mean_B") = "$(tex(value(e, s))) [$(tex(lower(e, s))), $(tex(upper(e, s)))]"
open(joinpath(OUT_DIR, "R2.9_supp_tab_size.tex"), "w") do io
    for e in ens
        println(io, "  $(e.N) & $(e.networks) & $(nrow(e.pn)) & $(nrow(e.df)) & $(ci(e, "p_pos")) & $(ci(e, "p_neg")) & $(ci_tex(e)) \\\\")
    end
end
print(read(joinpath(OUT_DIR, "R2.9_supp_tab_size.tex"), String))
check_numbers(numbers, QUOTED, "R2.9_numbers.txt")
