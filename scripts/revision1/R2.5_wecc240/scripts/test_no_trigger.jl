# Runs without a trigger (600 s) in one operating state at every (H, f_b) setting. Any failure
# means that the state is not stable without a disturbance at that setting.
#   julia --project=. scripts/test_no_trigger.jl <state, or array task index into SCAN_STATES>
include(joinpath(@__DIR__, "common.jl"))
state = all(isdigit, ARGS[1]) ? SCAN_STATES[parse(Int, ARGS[1])] : ARGS[1]
fbs = parse.(Float64, split(get(ENV, "FBS", FBS_DEFAULT), ","))
Hs = parse.(Float64, split(get(ENV, "HS", HS_DEFAULT), ","))
outdir = mkpath(joinpath(RESULTS_DIR, "test_no_trigger"))
case = study_case(state)
nw, layout, s0 = build_initialized(case)
const VB029 = prc029_vbase()
rows = NamedTuple[]
for H in Hs, fb in fbs
    sim = CascadeSim(nw, s0, case, layout; vbase029=VB029, f_b=fb, H_scale=H)
    t = @elapsed (sol, st) = simulate_cascade(sim, 0; tmax=600.0, t_quiet=600.0, wall_limit=1800)
    s = cascade_summary(sim, sol, 0)
    ω = maximum(abs, sol.u[end][sim.ω_uidx])
    push!(rows, (; state, H_scale=H, f_b=fb, s.F, s.number_failures_lines, s.number_failures_nodes, s.number_failures_ibr,
                 s.causes, s.failed_nodes, s.failed_lines, s.t_last_failure, s.t_end, s.retcode, ω_end=ω, walltime=t,
                 gfm_f=get(s, :number_failures_gfm, 0), gfm_prc=get(s, :number_failures_gfm_prc, 0),
                 gfm_dω_end=maximum(abs(_gfm_dω(sol.u[end], sol.prob.p, d)) for pl in sim.pr.plants for d in pl.gdω; init=0.0)))
    println(rows[end]); flush(stdout)
end
df = DataFrame(rows)
CSV.write(joinpath(outdir, "no_trigger_$(state).csv"), df)
println(all(df.F .== 0) && all(df.ω_end .< 1e-6) ? "PASS: no failure, at rest after 600 s" : "FAIL")
