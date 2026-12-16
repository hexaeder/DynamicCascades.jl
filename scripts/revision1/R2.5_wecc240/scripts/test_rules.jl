# Tests of the protection rules (src/protection.jl) on the published summer peak.
#   julia --project=. scripts/test_rules.jl [real]   ("real": also two short cascade runs)
# The synthetic tests drive the protection functions with a fake integrator (state u, parameters
# p, time t), so each rule is checked in isolation: (1) machine overvoltage trip times, (2) f_b on
# the 6-cycle window of grid-following renewables, incl. the cause "window at event", (3) no
# frequency trip other than f_b (61.9 Hz at f_b = 3 Hz).
include(joinpath(@__DIR__, "common.jl"))
case = study_case("l1.0")
nw, layout, s0 = build_initialized(case)
const VB029 = prc029_vbase()
ok = Ref(true)
check(c, msg) = (println(c ? "PASS " : "FAIL ", msg); c || (ok[] = false))
sim = CascadeSim(nw, s0, case, layout; vbase029=VB029, f_b=0.3, H_scale=1.0)
pr = sim.pr
setv!(u, v, V) = (u[v[1]] = real(V); u[v[2]] = imag(V))
newinteg() = GFakeInteg(copy(sim.u0), copy(sim.p0), 0.0)

# (1) machine overvoltage: high side at 1.21/1.18/1.16/1.11/1.09 x base, or terminal at 1.36
q = findfirst(pl -> !isempty(pl.mach) && pl.hv != pl.bus, pr.plants); pl = pr.plants[q]
println("test plant bus $(pl.bus) (high side $(pl.hv), base $(round(pl.vb029; digits=4)))")
for (vhs, vt, expect, cause) in ((1.21, 1.0, 0.0, :ov_hs), (1.18, 1.0, 0.2, :ov_hs), (1.16, 1.0, 0.5, :ov_hs),
                                 (1.11, 1.0, 1.0, :ov_hs), (1.09, 1.0, Inf, :none), (1.0, 1.36, 0.0, :ov_inst))
    integ = newinteg(); st = ProtState(pr, integ.u); out = zeros(pr.ncond)
    empty!(FAILURE_LOG); empty!(CAUSE_LOG)
    setv!(integ.u, pl.vh, vhs * pl.vb029 + 0im); setv!(integ.u, pl.vt, vt + 0im)
    ttrip = Inf
    for k in 0:300
        integ.t = 0.01 * k
        prot_levels!(integ, pr, st, out)
        if any(e -> e[2] == :machine, CAUSE_LOG); ttrip = integ.t; break; end
    end
    c = isempty(CAUSE_LOG) ? :none : CAUSE_LOG[1][4]
    check(isapprox(ttrip, expect; atol=0.011) || (isinf(expect) && isinf(ttrip)),
          "machine overvoltage high side $vhs, terminal $vt: trip at $ttrip s (expected $expect), cause $c")
    isinf(expect) || check(c == cause, "  cause $c == $cause")
end

# (2) f_b on the 6-cycle window: phase advance of the high-side voltage over 0.1 s
function windowtest(df; event=false, fb=0.3)
    s2 = CascadeSim(nw, s0, case, layout; vbase029=VB029, f_b=fb, H_scale=1.0)
    p2 = s2.pr; integ = newinteg(); st = ProtState(p2, integ.u)
    empty!(FAILURE_LOG); empty!(CAUSE_LOG); empty!(LINE_EVENTS)
    integ.t = 1.0; st.tlast = 0.999
    event && push!(LINE_EVENTS, 0.95)
    Vnow = [_cplx(integ.u, m) for m in p2.mon]
    Vold6 = [v * cis(-2π * df * F_WINDOW_IBR) for v in Vnow]          # constant frequency df over the window
    prc029_step!(integ, p2, st, Vold6)
    [(e[3], e[4]) for e in CAUSE_LOG if e[2] == :ibr]
end
r = windowtest(0.35); check(!isempty(r) && all(x -> x[2] == :fb_window, r), "window 0.35 Hz > f_b 0.3: $(length(r)) GFL trips, cause fb_window")
r = windowtest(0.25); check(isempty(r), "window 0.25 Hz < f_b 0.3: no trip ($(length(r)))")
r = windowtest(0.35; event=true); check(!isempty(r) && all(x -> x[2] == :fb_window_event, r), "window trip 0.05 s after a line opening: cause fb_window_event")
# (3) no frequency trip other than f_b: 1.9 Hz (61.9 Hz) at f_b = 3 Hz
r = windowtest(1.9; fb=3.0); check(isempty(r), "61.9 Hz, f_b 3 Hz: no trip ($(length(r)))")

if "real" in ARGS
    # Real runs: a single line and a pair of lines; F equals the sum of the causes
    k1 = circuit_index(case, "branch_6203_6304_1"); k2 = circuit_index(case, "branch_6303_6304_1")
    for trig in (k1, (k1, k2))
        s3 = CascadeSim(nw, s0, case, layout; vbase029=VB029, f_b=0.3, H_scale=1.0)
        t = @elapsed df = simulate_all_lines(s3; lines=[trig], tmax=150.0, wall_limit=900, t_quiet=60.0, ss_tol=2e-4, t_hold=10.0)
        rw = df[1, :]
        println("trigger $(rw.trigger_id): F $(rw.F), lines $(rw.number_failures_lines), ",
                "machines $(rw.number_failures_nodes), gfl $(rw.number_failures_gfl), L $(round(rw.L; digits=3)) of D $(round(rw.D; digits=2)), ",
                "$(rw.retcode) $(rw.solver), $(round(t; digits=1)) s\n  causes: $(rw.causes)\n  line trips: $(rw.line_trips)")
        check(rw.F == rw.F_cause_sum, "  F = sum of causes ($(rw.F) = $(rw.F_cause_sum))")
    end
end
println(ok[] ? "ALL PASS" : "SOME FAILED")
