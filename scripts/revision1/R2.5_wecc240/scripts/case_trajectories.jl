# Trajectories of all machines, buses and circuits for one trigger in one operating state and
# several (H, f_b) settings (the example cases of the Supplementary figures).
#   julia --project=. scripts/case_trajectories.jl <state> <trigger circuit id> "<H>:<fb>;<H>:<fb>;..." <tag>
# Output RESULTS_DIR/trajectories/<tag>_H<H>_fb<fb>.csv: t, f_<machine> [Hz] (rotor speed),
# f_<gfm id> (droop frequency), fw_<renewable id> [Hz] (frequency deviation of the high-side
# voltage over 6 cycles, the measurement of the f_b rule of grid-following renewables; NaN for
# t < 0.1 s), V_<bus> [pu], VH_<unit id> [pu of the summer-peak base] (high-side voltage of every
# unit), S_<circuit> [pu] (0 while open); _events.csv with t, kind, id, cause and the angle across
# the circuit at line trips; _summary.csv as a row of scan.jl.
# The two example cases of the paper:
#   julia --project=. scripts/case_trajectories.jl out578 branch_6201_6202_1 "1.0:0.2;1.0:0.3;1.0:1.0" braess_case
#   julia --project=. scripts/case_trajectories.jl l1.0 branch_1004_7001_1 "1.0:0.2;2.0:0.2;4.0:0.2" inertia_case
include(joinpath(@__DIR__, "common.jl"))
state, tid, specs, tag = ARGS[1], ARGS[2], split(ARGS[3], ";"), ARGS[4]
case = study_case(state); nw, layout, s0 = build_initialized(case); VB029 = prc029_vbase()
ks = [circuit_index(case, String(x)) for x in split(tid, "+")]
trig = length(ks) == 1 ? ks[1] : Tuple(ks)
outdir = mkpath(joinpath(RESULTS_DIR, "trajectories"))
r5(x) = round(x; sigdigits=6)
const DT = 0.02
for sp in specs
    H, fb = parse.(Float64, split(sp, ":"))
    sim = CascadeSim(nw, s0, case, layout; vbase029=VB029, f_b=fb, H_scale=H)
    sol, st = simulate_cascade(sim, trig; tmax=150.0, saveat=DT)
    s = cascade_summary(sim, sol, trig)
    ev = copy(CAUSE_LOG); lt = copy(LINE_LOG)
    println("H $H fb $fb: $(sol.retcode), t_end $(sol.t[end]), F $(s.F), events $(length(ev))"); flush(stdout)
    pr = sim.pr
    topen = fill(Inf, length(case.circuits))
    for (kk, c) in enumerate(case.circuits); c.inservice || (topen[kk] = -Inf); end
    for k in ks; topen[k] = min(topen[k], 0.1); end
    for (t, kind, i, c) in ev; kind == :circuit && (topen[i] = min(topen[i], t)); end
    df = DataFrame(t=sol.t)
    for (j, m) in enumerate(case.machines)
        df[!, "f_" * m.id] = [r5(u[sim.ω_uidx[j]] * GK_FBASE) for u in sol.u]
    end
    gd = Dict(g => d for pl in pr.plants for (g, d) in zip(pl.gfm, pl.gdω))
    pfin = sol.prob.p
    for (g, u_) in enumerate(case.gfms)
        df[!, "f_" * u_.id] = [r5(_gfm_dω(u, pfin, gd[g]) * GK_FBASE) for u in sol.u]
    end
    lag = round(Int, F_WINDOW_IBR / DT)
    for pl in pr.plants
        Vh = [_cplx(u, pl.vh) for u in sol.u]
        vhcol = [r5(abs(v) / pl.vb029) for v in Vh]
        fw = [i > lag && abs(sol.t[i] - sol.t[i-lag] - F_WINDOW_IBR) < 1e-6 ? r5(_fdev(Vh[i], Vh[i-lag], F_WINDOW_IBR)) : NaN for i in eachindex(Vh)]
        for r in pl.ren; df[!, "fw_" * case.renewables[r].id] = fw; df[!, "VH_" * case.renewables[r].id] = vhcol; end
        for j in pl.mach; df[!, "VH_" * case.machines[j].id] = vhcol; end
        for g in pl.gfm; df[!, "VH_" * case.gfms[g].id] = vhcol; end
    end
    for b in 1:length(case.buses)
        df[!, "V_$(case.buses[b].orig)"] = [r5(abs(complex(u[pr.busv[b][1]], u[pr.busv[b][2]]))) for u in sol.u]
    end
    for (kk, cc) in enumerate(case.circuits)
        q = pr.circ_of_k[kk]; c = pr.circ[q]
        df[!, "S_" * cc.id] = [t >= topen[kk] ? 0.0 : begin
                                   V1, V2, Is, Id = _circ_quant(c, u); r5(max(abs(V1) * abs(Is), abs(V2) * abs(Id))) end
                               for (t, u) in zip(sol.t, sol.u)]
    end
    f = joinpath(outdir, "$(tag)_H$(H)_fb$(fb)")
    CSV.write(f * ".csv", df)
    ang = Dict((t, k) => a for (t, k, z, a) in lt)
    CSV.write(f * "_events.csv", DataFrame(t=[e[1] for e in ev], kind=[String(e[2]) for e in ev],
        id=[e[2] == :machine ? case.machines[e[3]].id : e[2] == :circuit ? case.circuits[e[3]].id :
            e[2] == :ibr ? case.renewables[e[3]].id : e[2] in (:gfm, :gfm_prc) ? case.gfms[e[3]].id :
            string(case.buses[e[3]].orig) for e in ev],
        cause=[String(e[4]) for e in ev], angle=[e[2] == :circuit ? round(get(ang, (e[1], e[3]), NaN); digits=1) : NaN for e in ev]))
    CSV.write(f * "_summary.csv", DataFrame([merge((; state, trigger=tid, H, fb), s)]))
    println("written $f.csv: $(nrow(df)) rows, $(ncol(df)) columns"); flush(stdout)
end
