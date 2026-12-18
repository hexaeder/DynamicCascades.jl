#=
WECC 240 model with voltage dynamics and line protection (reviewer comment R2.5): Supplementary
Figs. "Nodal Braess's paradox in the WECC 240 model" and "Inertia destabilization in the WECC 240
model", the numbers of Supplementary Note "WECC 240-bus dynamic model with voltage dynamics and
line protection" and its table, and the WECC 240 numbers of the main text and of the reply.

    julia +1.11.0 --project=. scripts/revision1/figures/R2.5_wecc240.jl [output folder]

Data (no simulation here; made by scripts/revision1/R2.5_wecc240/, see README.md): the scans in
revision1_results/R2.5_wecc240/scans/ (summer peak `l1.0`, and `out578` = summer peak with
COLSTRP-LARAMIE out of service), the trajectories of the two example cases in .../trajectories/
and the unit outputs at the summer peak (summer_peak_units.csv). Another folder: environment
variable WECC240_RESULTS.

Output: R2.5_supp_wecc240_braess_case.pdf, R2.5_supp_wecc240_inertia_case.pdf, R2.5_numbers.txt.
=#
include(joinpath(@__DIR__, "common.jl"))
using Colors: distinguishable_colors, RGB

const MODEL = joinpath(@__DIR__, "..", "R2.5_wecc240")       # model code and case data
const DATA = get(ENV, "WECC240_RESULTS", joinpath(REVISION1_RESULTS_DIR, "R2.5_wecc240"))
const TRAJ = joinpath(DATA, "trajectories")
const NUNITS = 121           # 103 machines + 18 grid-forming units: all failed = total blackout
const T_TRIG = 0.1           # the trigger opens at t = 0.1 s
const T_MAX = 9.0            # end of the time axis of the figures
const FB_CASE = [0.2, 0.3, 1.0]          # Braess example: narrow, intermediate, wide bound, inertia scaling 1
const H_ICASE = [1.0, 2.0, 4.0]          # inertia example at f_b = 0.2 Hz
const FB_ICASE = 0.2
const FS = 26                # font size of the 1500 px wide figures, included at \textwidth

okrun(retcode) = retcode in ("Terminated", "Success")
units_failed(r) = coalesce(r.number_failures_nodes, 0) + coalesce(r.number_failures_gfm, 0) + coalesce(r.number_failures_gfm_prc, 0)
blackout(r) = units_failed(r) >= NUNITS

################################ case ###########################################
casetxt = read(joinpath(MODEL, "data", "WECC240.case.json"), String)
nclass(c) = count(_ -> true, eachmatch(Regex("\"class\":\\s*\"$c\""), casetxt))
nbus = count(_ -> true, eachmatch(r"\"number\":", casetxt))
raw = readlines(joinpath(MODEL, "data", "nrel_240bus_2018", "240busWECC_2018_PSS.raw"))
rawhdr = raw[1] * raw[2]
@assert occursin("2018", rawhdr) && occursin("summer peak", rawhdr) # NREL case: generation mix of 2018, summer peak load

# grid-forming units: whole renewable units, smallest output first, up to 20 % of the renewable
# output (gfm_renewables in R2.5_wecc240/src/gfm.jl)
units = CSV.read(joinpath(DATA, "summer_peak_units.csv"), DataFrame)
ren = sort(units[units.kind .!= "machine", :P])
n_gfm = findlast(<=(0.2 * sum(ren) + 1e-9), cumsum(ren))
share_gfm = sum(ren[1:n_gfm]) / sum(ren)

################################ scans ##########################################
function scan(state)
    files = filter(f -> startswith(basename(f), state * "_chunk"), readdir(joinpath(DATA, "scans"); join=true))
    types = Dict(c => String for c in (:causes, :line_trips, :failed_lines, :failed_nodes, :failed_ibr, :loads_off, :failed_gfm, :failed_gfm_prc))
    reduce(vcat, [CSV.read(f, DataFrame; types) for f in files]; cols=:union)
end
peak = scan("l1.0")
runrow(d, trigger, H, f_b) = only(eachrow(d[(d.trigger_id .== trigger) .& (d.H_scale .== H) .& (d.f_b .== f_b), :]))

#= Shares over pairs of runs at the summer peak: of two runs that differ only in f_b (or only in
the inertia scaling), the one with the wider bound (higher inertia) has the larger F. Runs
without a consistent state are left out, as are pairs without any failure; with
`blackouts = false` also pairs of two total blackouts. =#
function shares(d; blackouts)
    R = Dict((r.trigger_id, r.H_scale, r.f_b) => r for r in eachrow(d) if okrun(r.retcode))
    Hs = sort(unique(d.H_scale)); fbs = sort(unique(d.f_b))
    pairs_fb = [((t, H, a), (t, H, b)) for t in unique(d.trigger_id) for H in Hs for (i, a) in enumerate(fbs) for b in fbs[i+1:end]]
    pairs_H = [((t, a, f), (t, b, f)) for t in unique(d.trigger_id) for f in fbs for (i, a) in enumerate(Hs) for b in Hs[i+1:end]]
    function share(pairs)
        larger = total = 0
        for (ka, kb) in pairs
            (haskey(R, ka) && haskey(R, kb)) || continue
            a, b = R[ka], R[kb]
            (a.F == 0 && b.F == 0) && continue
            (!blackouts && blackout(a) && blackout(b)) && continue
            total += 1; larger += b.F > a.F
        end
        larger / total
    end
    (; wider_fb=share(pairs_fb), higher_inertia=share(pairs_H))
end
sh = shares(peak; blackouts=false)  # as quoted in the paper: pairs of two total blackouts left out

################################ example (Braess) ################################
# summer peak with COLSTRP-LARAMIE out, trigger COLSTRP-GARRISON, inertia scaling 1
out578 = scan("out578")
ex = sort(out578[(out578.trigger_id .== "branch_6201_6202_1") .& (out578.H_scale .== 1.0), :], :f_b)
@assert all(okrun(r.retcode) && r.solver == "primary" for r in eachrow(ex))
table(r) = (F=r.F, lines=r.number_failures_lines, machines=r.number_failures_nodes,
            gfm=coalesce(r.number_failures_gfm, 0) + coalesce(r.number_failures_gfm_prc, 0), gfl=r.number_failures_gfl,
            blackout=blackout(r), load_not_served=round(100r.L / r.D; digits=1))
TAB = Dict(r.f_b => table(r) for r in eachrow(ex))

counted(e) = e[e.kind .!= "load", :]       # F counts every element a rule switches off, not loads
events(name) = counted(CSV.read(joinpath(TRAJ, name * "_events.csv"), DataFrame))
ev = Dict(fb => events("braess_case_H1.0_fb$fb") for fb in FB_CASE)
for fb in FB_CASE
    @assert nrow(ev[fb]) == TAB[fb].F               # the trajectory run reproduces the scan
end
lines_of(e) = e[e.kind .== "circuit", :]
e1, e3, e10 = ev[0.2], ev[0.3], ev[1.0]
l3, l10 = lines_of(e3), lines_of(e10)
colorado = l3[in.(l3.id, Ref(("branch_1004_7001_1", "branch_1004_7002_1", "branch_6504_7002_1"))), :]   # the lines into Colorado
@assert all(e1.kind .== "machine")
@assert count(e10.t .< minimum(l10.t)) == 0 && Set(l10.id) == Set(vcat("branch_6303_6304_1", colorado.id))  # same four lines at 1 Hz

################################ example (inertia) ################################
# summer peak, trigger SAN JUAN-COLOEAST, f_b = 0.2 Hz
F_inertia = Dict(H => runrow(peak, "branch_1004_7001_1", H, FB_ICASE).F for H in (0.5, 1.0, 2.0, 4.0))
evi = Dict(H => events("inertia_case_H$(H)_fb$FB_ICASE") for H in H_ICASE)
for H in H_ICASE
    @assert nrow(evi[H]) == F_inertia[H]
end
li4 = lines_of(evi[4.0])
@assert count(evi[4.0].t .< minimum(li4.t)) == 0       # no unit fails before the first line opens

################################ figures ########################################
#= Columns: the three runs; rows: frequency, voltage at the buses of the failing units, apparent
power of every unit and line that fails in any of the runs. Frequency of a machine: rotor speed;
of a grid-forming unit: droop frequency; of a grid-following renewable unit: frequency of its
high-side voltage over 6 cycles (column fw_), the quantity of its f_b rule. =#
palette(n) = distinguishable_colors(n, [RGB(1, 1, 1)]; dropseed=true, lchoices=range(15, 50; length=15))  # no light colours
function case_figure(file, runs, titles, fbs, evs)
    allev = reduce(vcat, evs)
    first_t = sort(combine(groupby(allev, :id), :t => minimum => :t), :t)
    units = [i for i in first_t.id if !startswith(i, "branch_")]
    lines = [i for i in first_t.id if startswith(i, "branch_")]
    buses = unique(first.(split.(units, "_")))
    fig = Figure(size=(1500, 1150), fontsize=FS)
    axs = Matrix{Axis}(undef, 3, 3)
    rows = [("f_", "Frequency [Hz]"), ("V_", "Voltage [p.u.]"), ("S_", "Apparent power [p.u.]")]
    for (c, (tag, fb, e)) in enumerate(zip(runs, fbs, evs))
        df = CSV.read(joinpath(TRAJ, "$(tag).csv"), DataFrame)
        df = df[df.t .<= T_MAX, :]
        for (r, (pre, ylab)) in enumerate(rows)
            ax = Axis(fig[r, c]; ylabel=c == 1 ? ylab : "", xlabel=r == 3 ? "Time [s]" : "", xticklabelsize=FS - 3, yticklabelsize=FS - 3,
                      title=r == 1 ? Makie.LaTeXString(titles[c]) : "", titlefont=:regular, titlesize=FS)
            axs[r, c] = ax
            sel = pre == "f_" ? units : pre == "V_" ? buses : lines
            for (i, id) in enumerate(sel)
                key = pre * id
                pre == "f_" && !hasproperty(df, Symbol(key)) && (key = "fw_" * id)     # grid-following renewable
                y = Float64.(coalesce.(df[!, key], NaN)); t = Float64.(df.t)
                y0 = copy(y)
                k = findfirst(==(id), e.id)
                if k !== nothing          # an opened circuit carries no flow; a tripped unit's trace ends at its trip
                    y[t .>= e.t[k]] .= pre == "S_" ? 0.0 : NaN
                end
                col = palette(length(sel))[i]
                lines!(ax, t, y; color=col, linewidth=2)
                if pre != "V_" && k !== nothing && e.t[k] <= T_MAX
                    j = max(searchsortedlast(t, e.t[k]) - 1, 1)
                    # a unit fails when its frequency leaves ±f_b: star on the bound (the stored samples are coarser),
                    # on the side of the first stored sample at or after the trip (a machine's trace stays at the bound
                    # it crossed; a sample before the trip can sit at the trigger, where f ≈ 0, or before a jump of the
                    # window frequency of a grid-following unit)
                    ka = findfirst(>=(e.t[k]), t)
                    v = ka === nothing ? NaN : y0[ka]
                    isnan(v) && (v = something(findlast(!isnan, y0[t .< e.t[k]]) |> i -> i === nothing ? nothing : y0[i], -1.0))
                    yy = pre == "S_" ? y0[j] : sign(v) * fb
                    scatter!(ax, [e.t[k]], [yy]; marker=:star5, markersize=18, color=col, strokecolor=:black, strokewidth=0.5)
                end
            end
            pre == "f_" && hlines!(ax, [fb, -fb]; color=:black, linestyle=:dash, linewidth=2)
            xlims!(ax, 0, T_MAX)
        end
    end
    for r in 1:3, c in 2:3
        (r > 1 || allequal(fbs)) && linkyaxes!(axs[r, 1], axs[r, c])
    end
    for (k, (r, c)) in enumerate([(r, c) for r in 1:3 for c in 1:3])
        Label(fig[r, c, TopLeft()], string('a' + k - 1), fontsize=FS + 4, font=:bold, padding=(-45, 0, 5, 0))
    end
    save(joinpath(OUT_DIR, file), fig)
    (length(units), length(lines))
end
n_case = case_figure("R2.5_supp_wecc240_braess_case.pdf", ["braess_case_H1.0_fb$fb" for fb in FB_CASE],
    [l * @sprintf(", \$f_b = %.1f\$ Hz, \$F = %d\$", fb, TAB[fb].F) for (l, fb) in zip(["Narrow", "Intermediate", "Wide"], FB_CASE)],
    FB_CASE, [ev[fb] for fb in FB_CASE])
n_icase = case_figure("R2.5_supp_wecc240_inertia_case.pdf", ["inertia_case_H$(H)_fb$FB_ICASE" for H in H_ICASE],
    [@sprintf("Inertia \$\\times %d\$, \$F = %d\$", Int(H), F_inertia[H]) for H in H_ICASE], fill(FB_ICASE, 3), [evi[H] for H in H_ICASE])

################################ numbers quoted in the paper ######################
row(f) = (r = TAB[f]; "$(r.F), $(r.lines) / $(r.machines) / $(r.gfm) / $(r.gfl), $(r.load_not_served)")
pct(x) = @sprintf("%.1f", 100x)
numbers = [
    "case: buses, circuits, machines, renewable units, loads, stabilizers (IEEEST)" =>
        join((nbus, nclass("Branch"), nclass("Genrou"), nclass("Regca"), nclass("LoadZIP"), nclass("Ieeest")), ", "),
    "grid-forming units of the renewable units, share of the renewable output [%]" => "$n_gfm of $(length(ren)), $(pct(share_gfm))",
    "trigger lines" => string(length(unique(peak.trigger_id))),
    "inertia scalings" => join(sort(unique(peak.H_scale)), ", "),
    "frequency bounds f_b [Hz]" => join(sort(unique(peak.f_b)), ", "),
    "LARAMIE-COLOEAST out, inertia x4: F at 0.05 and 0.1 Hz" =>
        join((runrow(peak, "branch_6302_7001_1", 4.0, f).F for f in (0.05, 0.1)), ", "),
    "COLOEAST-CRAIG out, inertia x4: F at 0.1 and 0.2 Hz" =>
        join((runrow(peak, "branch_7001_7002_1", 4.0, f).F for f in (0.1, 0.2)), ", "),
    "SAN JUAN-COLOEAST out, f_b = 0.2 Hz: F at inertia x0.5, 1, 2, 4" => join((F_inertia[H] for H in (0.5, 1.0, 2.0, 4.0)), ", "),
    "inertia x4: first line, its opening after the trigger [s]" => "$(li4.id[argmin(li4.t)]), $(round(Int, minimum(li4.t) - T_TRIG))",
    "example, 0.2 Hz: failures after the trigger [s]" => join((@sprintf("%.2f", t - T_TRIG) for t in sort(e1.t)), ", "),
    "example, 0.3 Hz: units failing before the first line, first line, its opening after the trigger [s]" =>
        "$(count(e3.t .< minimum(l3.t))), $(l3.id[argmin(l3.t)]), $(@sprintf("%.2f", minimum(l3.t) - T_TRIG))",
    "example, 0.3 Hz: lines into Colorado open after the trigger [s]" =>
        "$(nrow(colorado)), $(@sprintf("%.1f", minimum(colorado.t) - T_TRIG)) to $(@sprintf("%.1f", maximum(colorado.t) - T_TRIG))",
    "example table, 0.05 Hz: F, total blackout, load not served [%]" => "$(TAB[0.05].F), $(TAB[0.05].blackout), $(TAB[0.05].load_not_served)",
    "example table, 0.1 and 0.2 Hz: F, lines / machines / GFM / GFL, load not served [%]" => join((row(f) for f in (0.1, 0.2)), "; "),
    "example table, 0.3 Hz" => row(0.3),
    "example table, 0.5 and 1.0 Hz" => join((row(f) for f in (0.5, 1.0)), "; "),
    "example table, 1.7, 2.0 and 3.0 Hz" => join((row(f) for f in (1.7, 2.0, 3.0)), "; "),
    "Braess figure: units, lines shown" => join(n_case, ", "),
    "inertia figure: units, lines shown" => join(n_icase, ", "),
    "summer peak: wider f_b gives the larger cascade [% of pairs]" => pct(sh.wider_fb),
    "summer peak: higher inertia gives the larger cascade [% of pairs]" => pct(sh.higher_inertia),
]
const QUOTED = Dict(
    "case: buses, circuits, machines, renewable units, loads, stabilizers (IEEEST)" => "243, 447, 103, 37, 141, 10",
    "grid-forming units of the renewable units, share of the renewable output [%]" => "18 of 37, 19.7",
    "trigger lines" => "325",
    "inertia scalings" => "0.5, 1.0, 2.0, 4.0",
    "frequency bounds f_b [Hz]" => "0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 1.7, 2.0, 3.0",
    "LARAMIE-COLOEAST out, inertia x4: F at 0.05 and 0.1 Hz" => "12, 55",
    "COLOEAST-CRAIG out, inertia x4: F at 0.1 and 0.2 Hz" => "9, 13",
    "SAN JUAN-COLOEAST out, f_b = 0.2 Hz: F at inertia x0.5, 1, 2, 4" => "0, 0, 0, 12",
    "inertia x4: first line, its opening after the trigger [s]" => "branch_1004_7002_1, 3",     # SAN JUAN-CRAIG, "about 3 s"
    "example, 0.2 Hz: failures after the trigger [s]" => "0.06, 0.10",
    "example, 0.3 Hz: units failing before the first line, first line, its opening after the trigger [s]" => "1, branch_6303_6304_1, 0.92",  # BRIDGER2-LARAMIE
    "example, 0.3 Hz: lines into Colorado open after the trigger [s]" => "3, 1.5 to 1.5",
    "example table, 0.05 Hz: F, total blackout, load not served [%]" => "140, true, 100.0",
    "example table, 0.1 and 0.2 Hz: F, lines / machines / GFM / GFL, load not served [%]" => "2, 0 / 2 / 0 / 0, 0.0; 2, 0 / 2 / 0 / 0, 0.0",
    "example table, 0.3 Hz" => "49, 19 / 22 / 2 / 6, 25.4",
    "example table, 0.5 and 1.0 Hz" => "12, 4 / 6 / 1 / 1, 7.3; 12, 4 / 6 / 1 / 1, 7.3",
    "example table, 1.7, 2.0 and 3.0 Hz" => "5, 5 / 0 / 0 / 0, 2.0; 5, 5 / 0 / 0 / 0, 2.0; 5, 5 / 0 / 0 / 0, 2.0",
    "Braess figure: units, lines shown" => "31, 19",
    "inertia figure: units, lines shown" => "8, 4",
    # main text (0.2 %, 5 %) and reply (0.2 %, 5.4 %)
    "summer peak: wider f_b gives the larger cascade [% of pairs]" => "0.2",
    "summer peak: higher inertia gives the larger cascade [% of pairs]" => "5.4",
)
check_numbers(numbers, QUOTED, "R2.5_numbers.txt")
