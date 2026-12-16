#=
Reviewer comment R4.4 (failing grid-following generation): Supplementary Note S12 "Failure of
grid-following generation at the frequency bounds", Supplementary Fig. 26.

    julia +1.11.0 --project=. scripts/revision1/figures/R4.4_gfl_generation.jl [output folder]

Model (`SwingDynLoadModel_fail_GFL_generation` in src/ND_model.jl): a node failure also removes
the grid-following generation max(P^GFL_k, 0) + s_k of the node, with s_k = s̄ x (one Exp(1) draw
per node and network, stored with the experiment).
Data: WS exp16 (the 32 networks of the paper, s̄ = 0.3, 0.5, 1.0) and the published WS exp04
(model of the paper). I = 7.5 s^2, f_b = 0.03 Hz (narrow) and 0.15 Hz (wide), as main Fig. 4.

Output:
  R4.4_supp_braessness_vs_s.pdf   Supplementary Fig. 26
  R4.4_numbers.txt                the statements of the Note and of the reply on the data (checked)
=#
include(joinpath(@__DIR__, "common.jl"))

const EXP16 = revision1_experiment("WS_k=4_exp16_fail_GFL_generation_")
const I_PAPER, F_NARROW, F_WIDE = 7.5, 0.03, 0.15
const S_MEANS = [0.3, 0.5, 1.0]
const N_NETWORKS, N_NODES = 32, 100

################################################################################
# Reading the results of single tasks
################################################################################
config(exp) = DataFrame(CSV.File(joinpath(exp_dir(exp), "config.csv")))

# Result file of a task (as in `run_task_WS` in scripts/revision1/job_task.jl). `validate=false`:
# the published result files have only the two count columns.
function read_result(exp, df_config, task_id)
    _, k, β, _, _, _, _, _, _, _, _, _, f_b, trip_lines, trip_nodes, _, _ = get_network_args_stripped(df_config, task_id)
    mode = "trip_lines=$trip_lines,trip_nodes=$trip_nodes"
    file = joinpath(exp_dir(exp), "k=$k,β=$β", mode, "$mode,freq_bound=$f_b", string_network_args(df_config, task_id) * ".csv")
    return DataFrame(CSV.File(file; types=Dict(:trigger => String, :failed_lines => String, :failed_nodes => String), validate=false))
end

# indices in a column `failed_nodes` (joined by `;`, missing if nothing failed)
indices(x) = ismissing(x) ? Int[] : parse.(Int, split(x, ";"))

# Task with these parameters; `s_mean` only for experiments with this parameter
function find_task(df_config; I, f_b, ensemble_element, s_mean=nothing)
    rows = findall(r -> r.inertia_values == I && r.freq_bounds == f_b && r.ensemble_element == ensemble_element &&
                        (isnothing(s_mean) || r.s_mean == s_mean), eachrow(df_config))
    return df_config.ArrayTaskID[only(rows)]
end

# Results of all triggers of all networks for one parameter set
function failures_table(exp, I, f_b; s_mean=nothing)
    df_config = config(exp)
    tables = map(sort(unique(df_config.ensemble_element))) do ensemble_element
        df = read_result(exp, df_config, find_task(df_config; I, f_b, ensemble_element, s_mean))
        insertcols!(df, 1, :ensemble_element => ensemble_element, :initially_failed_line => 1:nrow(df))
    end
    return reduce(vcat, tables; cols=:union)
end

#= Braessness of every trigger with at least one further failure for at least one of the two
bounds, in the format of `braessness_table` (src/statistics.jl). Read from the result files of
the tasks, so that it also works for experiments with the parameter `s_mean`. =#
function braessness_table_tasks(exp; s_mean=nothing)
    narrow = failures_table(exp, I_PAPER, F_NARROW; s_mean)
    wide = failures_table(exp, I_PAPER, F_WIDE; s_mean)
    @assert narrow.ensemble_element == wide.ensemble_element && narrow.initially_failed_line == wide.initially_failed_line
    B_lines = Int.(wide.number_failures_lines .- narrow.number_failures_lines)
    B_nodes = Int.(wide.number_failures_nodes .- narrow.number_failures_nodes)
    F_narrow = narrow.number_failures_lines .+ narrow.number_failures_nodes
    F_wide = wide.number_failures_lines .+ wide.number_failures_nodes
    df = DataFrame(ensemble_element = narrow.ensemble_element, initially_failed_line = narrow.initially_failed_line,
                   B_lines = B_lines, B_nodes = B_nodes, B = B_lines .+ B_nodes)
    return df[F_narrow .+ F_wide .> 0, :]
end

################################################################################
# Braessness statistics: means over networks with 95 % percentile bootstrap intervals over
# networks (`braessness_statistics`, as Supplementary Note S2)
################################################################################
function model(exp, s_mean)
    df = braessness_table_tasks(exp; s_mean)
    return (; s_mean, df, st = braessness_statistics(df; n_boot=10_000))
end
manuscript = model(WS_EXP04, nothing)
new_models = [model(EXP16, s) for s in S_MEANS]
by_s = Dict(m.s_mean => m for m in new_models)
value(m, name) = m.st.estimate[only(findall(==(name), m.st.statistic))]
lower(m, name) = m.st.lower[only(findall(==(name), m.st.statistic))]
upper(m, name) = m.st.upper[only(findall(==(name), m.st.statistic))]

################################################################################
# Inputs behind the statements of the texts
################################################################################
df_config = config(EXP16)

# Generation removed per node failure at the narrow bound, ΔP_k = P^GFM_k + max(P^GFL_k, 0) + s_k
# (P^GFM = Pmech, P^GFL = -Pload), and P^GFM_k alone, means over all failed nodes
function removed_per_failure(s_mean)
    ΔP = Float64[]; P_GFM = Float64[]
    for g in 1:N_NETWORKS
        task_id = find_task(df_config; I=I_PAPER, f_b=F_NARROW, ensemble_element=g, s_mean)
        injections = CSV.File(network_file(EXP16, df_config[task_id, :filepath_power_injections]))
        s = s_mean .* CSV.File(overlap_file_WS(exp_dir(EXP16), df_config, task_id))[:s_unit]
        for nodes in read_result(EXP16, df_config, task_id).failed_nodes, i in indices(nodes)
            push!(ΔP, injections[:Pmech][i] + max(-injections[:Pload][i], 0.0) + s[i])
            push!(P_GFM, injections[:Pmech][i])
        end
    end
    return (; ΔP = mean(ΔP), P_GFM = mean(P_GFM))
end
removed = Dict(s => removed_per_failure(s) for s in S_MEANS)
all_nodes_failed(s_mean, f_b) = count(==(N_NODES), failures_table(EXP16, I_PAPER, f_b; s_mean).number_failures_nodes)

#= Reply: in the RTS-GMLC (https://github.com/GridMod/RTS-GMLC, data/RTS-GMLC/ of the package)
P^GFL_k <= 0 at every node: no bus has a negative load (bus.csv), and the renewable and storage
units inject nothing at the operating point used by `import_system(:rtsgmlc)` (gen.csv). =#
bus = DataFrame(CSV.File(joinpath(DATA_DIR, "RTS-GMLC", "bus.csv")))
gen = DataFrame(CSV.File(joinpath(DATA_DIR, "RTS-GMLC", "gen.csv")))
renewables = gen[in.(gen[!, "Unit Type"], Ref(("PV", "RTPV", "WIND", "CSP", "STORAGE"))), :]

# The stored draws of s_k / s̄ (one per network and node) and P^GFL_k of all networks
draws = reduce(vcat, [collect(CSV.File(f)[:s_unit]) for f in
                      unique(overlap_file_WS(exp_dir(EXP16), df_config, t) for t in df_config.ArrayTaskID)])
P_GFL_all = reduce(vcat, [-collect(CSV.File(network_file(EXP16, f))[:Pload]) for f in unique(df_config.filepath_power_injections)])

################################################################################
# Statements of the Note and of the reply, checked
################################################################################
pct(x) = @sprintf("%.1f", 100x)
pct0(x) = @sprintf("%.0f", 100x)
f2(x) = @sprintf("%.2f", x)
ci_2(m) = "$(f2(value(m, "mean_B"))) [$(f2(lower(m, "mean_B"))), $(f2(upper(m, "mean_B")))]"
in_interval_zero(m) = lower(m, "mean_B") <= 0 <= upper(m, "mean_B")

numbers = [
    "CHECK exp16: μ = 0 and σ = 1 in every task ('normal distribution with mean 0 and variance 1')" => string(all(df_config.μ .== 0) && all(df_config.σ .== 1)),
    "CHECK exp16: values of s̄ include 0.3, 0.5, 1.0; I = 7.5 and f_b = 0.03, 0.15 Hz present" =>
        string(issubset(S_MEANS, df_config.s_mean) && I_PAPER in df_config.inertia_values && issubset((F_NARROW, F_WIDE), df_config.freq_bounds)),
    "CHECK stored draws: networks x nodes, all > 0, mean (Exp(1): 1)" => "$(length(draws) ÷ N_NODES) x $N_NODES, $(all(>(0), draws)), $(f2(mean(draws)))",
    "INFO P^GFL_k of the 32 networks: mean, variance" => "$(f2(mean(P_GFL_all))), $(f2(var(P_GFL_all)))",
    "CHECK same 700 cascades in every model (triggers with a further failure)" =>
        string(nrow(manuscript.df) == 700 && all(nrow(m.df) == 700 && m.df.ensemble_element == manuscript.df.ensemble_element &&
                                                 m.df.initially_failed_line == manuscript.df.initially_failed_line for m in new_models)),
    # "persists up to s̄ = 0.5 and vanishes at s̄ = 1.0"
    "CHECK 'persists up to s̄ = 0.5': <B> intervals above zero, lower ends at s̄ = 0.3 / 0.5" => join([f2(lower(by_s[s], "mean_B")) for s in (0.3, 0.5)], " / "),
    "CHECK 'persists': p(B>0) > p(B<0) at s̄ = 0.3 / 0.5 [%]" => join(["$(pct0(value(by_s[s], "p_pos"))) > $(pct0(value(by_s[s], "p_neg")))" for s in (0.3, 0.5)], ", "),
    "CHECK 'vanishes at s̄ = 1.0', 'B_i turns negative': <B> negative, interval contains zero; p(B>0) / p(B<0) [%]" =>
        "$(ci_2(by_s[1.0])), $(value(by_s[1.0], "mean_B") < 0 && in_interval_zero(by_s[1.0])); $(pct0(value(by_s[1.0], "p_pos"))) / $(pct0(value(by_s[1.0], "p_neg")))",
    "INFO manuscript (as main Fig. 4): p(B>0) [%], <B>" => "$(pct(value(manuscript, "p_pos"))), $(ci_2(manuscript))",
    # "every node failure now removes generation, whereas P^GFM alone averages close to zero"
    "CHECK 'removes generation, P^GFM alone close to zero': mean ΔP_k / mean P^GFM_k of the failed nodes, f_b = 0.03 Hz, s̄ = 0.3 / 0.5 / 1.0" =>
        join(["$(f2(removed[s].ΔP)) / $(f2(removed[s].P_GFM))" for s in S_MEANS], ", "),
    # "At the narrow bound, this drift makes the remaining nodes fail"
    "CHECK 'at the narrow bound the drift makes the remaining nodes fail': s̄ = 1.0, cascades with all nodes failed at 0.03 / 0.15 Hz" =>
        "$(all_nodes_failed(1.0, F_NARROW)) / $(all_nodes_failed(1.0, F_WIDE))",
    "CHECK RTS-GMLC: buses with negative load; renewable and storage units, of which with zero injection" =>
        "$(count(<(0), bus[!, "MW Load"])); $(nrow(renewables)), $(count(==(0), renewables[!, "MW Inj"]))",
]
const QUOTED = Dict(
    "CHECK exp16: μ = 0 and σ = 1 in every task ('normal distribution with mean 0 and variance 1')" => "true",
    "CHECK exp16: values of s̄ include 0.3, 0.5, 1.0; I = 7.5 and f_b = 0.03, 0.15 Hz present" => "true",
    "CHECK stored draws: networks x nodes, all > 0, mean (Exp(1): 1)" => "32 x 100, true, 1.00",
    "INFO P^GFL_k of the 32 networks: mean, variance" => "-0.00, 1.03",
    "CHECK same 700 cascades in every model (triggers with a further failure)" => "true",
    "CHECK 'persists up to s̄ = 0.5': <B> intervals above zero, lower ends at s̄ = 0.3 / 0.5" => "1.13 / 1.00",
    "CHECK 'persists': p(B>0) > p(B<0) at s̄ = 0.3 / 0.5 [%]" => "56 > 26, 53 > 28",
    "CHECK 'vanishes at s̄ = 1.0', 'B_i turns negative': <B> negative, interval contains zero; p(B>0) / p(B<0) [%]" => "-1.84 [-4.31, 0.65], true; 43 / 38",
    "INFO manuscript (as main Fig. 4): p(B>0) [%], <B>" => "52.5, 2.79 [0.93, 5.26]",
    "CHECK 'removes generation, P^GFM alone close to zero': mean ΔP_k / mean P^GFM_k of the failed nodes, f_b = 0.03 Hz, s̄ = 0.3 / 0.5 / 1.0" =>
        "1.11 / 0.15, 1.26 / 0.13, 1.50 / 0.03",
    "CHECK 'at the narrow bound the drift makes the remaining nodes fail': s̄ = 1.0, cascades with all nodes failed at 0.03 / 0.15 Hz" => "27 / 0",
    "CHECK RTS-GMLC: buses with negative load; renewable and storage units, of which with zero injection" => "0; 62, 62",
)
check_numbers(numbers, QUOTED, "R4.4_numbers.txt")

################################################################################
# Supplementary Fig. 26: means over networks against s̄ (style of R2.4_supp_beta.pdf).
# 1100 px wide at \linewidth: font size 19, panel letters 23.
################################################################################
const FS, FS_LETTER = 19, 23
const COLOR_MANUSCRIPT = :firebrick
const COLOR_POS, COLOR_NEG = Makie.wong_colors()[1], Makie.wong_colors()[2]
const X_MANUSCRIPT = 0.05 # position of the model of the paper, left of the values of s̄
let
    fig = Figure(size=(1100, 470), fontsize=FS)
    xticks = ([X_MANUSCRIPT; S_MEANS], ["manuscript", "0.3", "0.5", "1.0"])
    xlabel = L"Mean overlap $\bar{s}$"
    ax = Axis(fig[1, 1]; xlabel, ylabel="Fraction of cascades", limits=(-0.12, 1.1, 0, 1.0), xticks) # headroom for the legend
    ax2 = Axis(fig[1, 2]; xlabel, ylabel=L"Average Braessness $\left< B \right>$", limits=(-0.12, 1.1, nothing, nothing), xticks)
    hlines!(ax2, [0]; color=:gray60, linestyle=:dash)
    for a in (ax, ax2); vlines!(a, [0.175]; color=:gray80); end
    for (s, color, label) in (("p_pos", COLOR_POS, "B > 0"), ("p_neg", COLOR_NEG, "B < 0"))
        rangebars!(ax, S_MEANS, [lower(m, s) for m in new_models], [upper(m, s) for m in new_models]; color, linewidth=3, whiskerwidth=10)
        scatterlines!(ax, S_MEANS, [value(m, s) for m in new_models]; color, markersize=12, label="$label, failing grid-following generation")
        rangebars!(ax, [X_MANUSCRIPT], [lower(manuscript, s)], [upper(manuscript, s)]; color, linewidth=3, whiskerwidth=10)
        scatter!(ax, [X_MANUSCRIPT], [value(manuscript, s)]; color=:white, strokecolor=color, strokewidth=2, marker=:diamond, markersize=13, label="$label, manuscript")
    end
    axislegend(ax; position=:lt, framevisible=false, labelsize=14, nbanks=1, rowgap=-3, padding=(6, 6, 0, 0))
    rangebars!(ax2, S_MEANS, [lower(m, "mean_B") for m in new_models], [upper(m, "mean_B") for m in new_models]; color=:black, linewidth=3, whiskerwidth=10)
    scatterlines!(ax2, S_MEANS, [value(m, "mean_B") for m in new_models]; color=:black, markersize=12, label="failing grid-following generation")
    rangebars!(ax2, [X_MANUSCRIPT], [lower(manuscript, "mean_B")], [upper(manuscript, "mean_B")]; color=COLOR_MANUSCRIPT, linewidth=3, whiskerwidth=10)
    scatter!(ax2, [X_MANUSCRIPT], [value(manuscript, "mean_B")]; color=:white, strokecolor=COLOR_MANUSCRIPT, strokewidth=2, marker=:diamond, markersize=13, label="manuscript")
    axislegend(ax2; position=:lb, framevisible=false, labelsize=16)
    Label(fig[1, 1, TopLeft()], "a"; font=:bold, fontsize=FS_LETTER, padding=(0, 5, 5, 0))
    Label(fig[1, 2, TopLeft()], "b"; font=:bold, fontsize=FS_LETTER, padding=(0, 5, 5, 0))
    save(joinpath(OUT_DIR, "R4.4_supp_braessness_vs_s.pdf"), fig)
end
