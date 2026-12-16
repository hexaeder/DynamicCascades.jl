"""
Statistics of the Braessness on the level of networks.

The cascades of one network are not independent of each other (same graph, same power
injections). The unit of all statistics in this file is therefore the network: confidence
intervals are computed by resampling networks (bootstrap), and the tests compare one
number per network.
"""

using Random: AbstractRNG, MersenneTwister, shuffle!

export braessness_table, braessness_per_network
export bootstrap_networks, braessness_statistics
export sign_test, permutation_test, permutation_test_groups

"""
    braessness_table(exp_name_date, f_b_narrow, f_b_wide, I; β=nothing, N=nothing, exclude_non_triggering=true)

Braessness of every trigger of an experiment, as a DataFrame with one row per trigger and
the columns `ensemble_element` (the network), `initially_failed_line`, `B_lines`,
`B_nodes` and `B = B_lines + B_nodes`. The Braessness is the number of failures with the
wide frequency bound `f_b_wide` minus the number of failures with the narrow bound
`f_b_narrow`.

With `exclude_non_triggering=true` (the rule used for the Braessness histograms of the
paper) a trigger is only kept if it causes at least one further failure with at least one
of the two bounds.

Reads the files written by `write_failures_f_b_to_df(exp_name_date, [f_b_narrow, f_b_wide], I; β, N)`.
"""
function braessness_table(exp_name_date, f_b_narrow, f_b_wide, I; β=nothing, N=nothing, exclude_non_triggering=true)
    exp_data_dir = exp_dir(exp_name_date)
    df_narrow = DataFrame(CSV.File(braessness_data_file(exp_data_dir, I, f_b_narrow; β, N)))
    df_wide = DataFrame(CSV.File(braessness_data_file(exp_data_dir, I, f_b_wide; β, N)))
    @assert df_narrow.ensemble_element == df_wide.ensemble_element && df_narrow.initially_failed_line == df_wide.initially_failed_line

    B_lines = df_wide.number_failures_lines .- df_narrow.number_failures_lines
    B_nodes = df_wide.number_failures_nodes .- df_narrow.number_failures_nodes
    df = DataFrame(ensemble_element = df_narrow.ensemble_element, initially_failed_line = df_narrow.initially_failed_line,
                   B_lines = B_lines, B_nodes = B_nodes, B = B_lines .+ B_nodes)
    if exclude_non_triggering
        sum_narrow_plus_wide = df_wide.number_failures_lines .+ df_wide.number_failures_nodes .+ df_narrow.number_failures_lines .+ df_narrow.number_failures_nodes
        df = df[sum_narrow_plus_wide .> 0, :]
    end
    return df
end

"""
    braessness_per_network(df; column=:B)

One row per network of the table `df` returned by `braessness_table`: the number of
triggers `n`, the fractions `p_pos`, `p_neg` and `p_zero` of triggers with positive,
negative and zero Braessness, their difference `d = p_pos - p_neg`, and the mean
Braessness `mean_B`. `column` selects `:B`, `:B_lines` or `:B_nodes`. Networks without a
trigger in `df` do not appear.
"""
function braessness_per_network(df; column=:B)
    rows = map(sort(unique(df.ensemble_element))) do g
        B = df[df.ensemble_element .== g, column]
        p_pos = count(>(0), B) / length(B); p_neg = count(<(0), B) / length(B)
        (ensemble_element = g, n = length(B), p_pos = p_pos, p_neg = p_neg, p_zero = count(==(0), B) / length(B),
         d = p_pos - p_neg, mean_B = mean(B))
    end
    return DataFrame(rows)
end

"""
    bootstrap_networks(statistic, n_networks; n_boot=10_000, level=0.95, rng=MersenneTwister(1))

Bootstrap over networks. `statistic(idxs)` computes a number from the networks
`idxs` (a vector of network indices between 1 and `n_networks`, with repetitions). In
every one of the `n_boot` replicates, `n_networks` networks are drawn with replacement and
the statistic is computed for them. Returns `(estimate, lower, upper)`: the statistic of
the original networks `1:n_networks` and the percentile interval with coverage `level`
(for 0.95 the 2.5 % and the 97.5 % quantile of the replicates).
"""
function bootstrap_networks(statistic, n_networks; n_boot=10_000, level=0.95, rng::AbstractRNG=MersenneTwister(1))
    replicates = [statistic(rand(rng, 1:n_networks, n_networks)) for _ in 1:n_boot]
    lower, upper = quantile(replicates, [(1 - level) / 2, (1 + level) / 2])
    return (estimate = statistic(collect(1:n_networks)), lower = lower, upper = upper)
end

"""
    braessness_statistics(df; column=:B, n_boot=10_000, level=0.95, rng=MersenneTwister(1))

Estimates and bootstrap confidence intervals (networks are resampled, see
`bootstrap_networks`) for the table `df` returned by `braessness_table`. Returns a
DataFrame with the columns `statistic`, `estimate`, `lower`, `upper` and the rows

  - `p_pos`, `p_neg`, `p_zero`, `d`, `mean_B`: network means, i.e. the mean over the
    networks of the numbers in `braessness_per_network`. Every network has the same weight.
  - `pooled_p_pos`, `pooled_p_neg`, `pooled_p_zero`, `pooled_mean_B`: the same quantities
    over all triggers of all networks. A network with many triggers has a large weight.
"""
function braessness_statistics(df; column=:B, n_boot=10_000, level=0.95, rng::AbstractRNG=MersenneTwister(1))
    networks = sort(unique(df.ensemble_element))
    B = [Vector{Float64}(df[df.ensemble_element .== g, column]) for g in networks]
    n = length.(B); n_pos = [count(>(0), b) for b in B]; n_neg = [count(<(0), b) for b in B]; n_zero = [count(==(0), b) for b in B]; sum_B = sum.(B)
    statistics = [
        "p_pos"         => idxs -> mean(n_pos[idxs] ./ n[idxs]),
        "p_neg"         => idxs -> mean(n_neg[idxs] ./ n[idxs]),
        "p_zero"        => idxs -> mean(n_zero[idxs] ./ n[idxs]),
        "d"             => idxs -> mean((n_pos[idxs] .- n_neg[idxs]) ./ n[idxs]),
        "mean_B"        => idxs -> mean(sum_B[idxs] ./ n[idxs]),
        "pooled_p_pos"  => idxs -> sum(n_pos[idxs]) / sum(n[idxs]),
        "pooled_p_neg"  => idxs -> sum(n_neg[idxs]) / sum(n[idxs]),
        "pooled_p_zero" => idxs -> sum(n_zero[idxs]) / sum(n[idxs]),
        "pooled_mean_B" => idxs -> sum(sum_B[idxs]) / sum(n[idxs]),
    ]
    rows = map(statistics) do (name, statistic)
        (statistic = name, bootstrap_networks(statistic, length(networks); n_boot, level, rng)...)
    end
    return DataFrame(rows)
end

"""
    sign_test(x)

Exact two-sided sign test of the hypothesis that positive and negative values of `x` are
equally likely. Values that are exactly zero are dropped. Returns `(n_pos, n, p)`: the
number of positive values, the number of non-zero values and the p-value.
"""
function sign_test(x)
    n_pos = count(>(0), x); n = count(!=(0), x)
    k = max(n_pos, n - n_pos)
    tail = sum(binomial(big(n), j) for j in k:n) / big(2)^n # probability of k or more equal signs
    return (n_pos = n_pos, n = n, p = min(1.0, Float64(2 * tail)))
end

"""
    permutation_test(x, y; n_perm=200_000, rng=MersenneTwister(1))

Two-sided permutation test of the hypothesis that two groups of networks, with the values
`x` and `y` (one value per network), have the same mean. In every draw the values are
distributed at random over the two groups. Returns `(difference, p)` with
`difference = mean(x) - mean(y)`.
"""
function permutation_test(x, y; n_perm=200_000, rng::AbstractRNG=MersenneTwister(1))
    p = permutation_test_groups([x, y]; n_perm, rng, statistic = means -> abs(means[1] - means[2]))
    return (difference = mean(x) - mean(y), p = p)
end

"""
    permutation_test_groups(groups; n_perm=200_000, rng=MersenneTwister(1), statistic=var)

Permutation test of the hypothesis that several groups of networks have the same mean.
`groups` is a vector with one vector of values per group (one value per network).
`statistic` is computed from the vector of the group means, by default their variance. In
every draw the values are distributed at random over the groups (the group sizes stay
the same), and the p-value is the fraction of draws whose statistic is at least as large
as the observed one.
"""
function permutation_test_groups(groups; n_perm=200_000, rng::AbstractRNG=MersenneTwister(1), statistic=var)
    values = reduce(vcat, [Vector{Float64}(g) for g in groups])
    stops = cumsum(length.(groups)); starts = stops .- length.(groups) .+ 1
    group_means(v) = [mean(@view v[a:b]) for (a, b) in zip(starts, stops)]
    observed = statistic(group_means(values))
    n_extreme = count(_ -> statistic(group_means(shuffle!(rng, values))) >= observed - 1e-12, 1:n_perm)
    return n_extreme / n_perm
end
