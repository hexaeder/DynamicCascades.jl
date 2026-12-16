# Cascade scan: one operating state × a chunk of the trigger circuits, all (H, f_b) pairs. The
# network is built once per task (about 15 min), a run takes about 2.5 s.
#   julia --project=. scripts/scan.jl <state> <chunk> <nchunks>
#   julia --project=. scripts/scan.jl auto <task id> <nchunks>   (array: SCAN_STATES x nchunks tasks)
# Environment: SCAN_NAME (output folder in RESULTS_DIR, default "scans"), SCAN_STATES, FBS, HS
# (comma lists), TRIGGERS (comma list of circuit ids instead of all trigger circuits).
# Output: one file <state>_chunk<k>_H<H>_fb<fb>.csv per (H, f_b), one row per trigger.
# The scans of the paper (states l1.0 and out578, 32 chunks each, 64 tasks):
#   julia --project=. scripts/scan.jl auto <task> 32                      for task = 1 to 64
#   sbatch --array=1-64 --mem=24G --time=06:00:00 scripts/job.sh scripts/scan.jl auto TASKID 32   (SLURM)
include(joinpath(@__DIR__, "common.jl"))
if ARGS[1] == "auto"
    tid = parse(Int, ARGS[2]); nchunks = parse(Int, ARGS[3])
    state = SCAN_STATES[(tid - 1) ÷ nchunks + 1]; chunk = (tid - 1) % nchunks + 1
else
    state = ARGS[1]; chunk = parse(Int, ARGS[2]); nchunks = parse(Int, ARGS[3])
end
fbs = parse.(Float64, split(get(ENV, "FBS", FBS_DEFAULT), ","))
Hs = parse.(Float64, split(get(ENV, "HS", HS_DEFAULT), ","))
outdir = mkpath(joinpath(RESULTS_DIR, get(ENV, "SCAN_NAME", "scans")))
t0 = time()
case = study_case(state)
nw, layout, s0 = build_initialized(case)
const VB029 = prc029_vbase()
println("state $state: network built and initialized in $(round(time() - t0; digits=1)) s"); flush(stdout)
lines = haskey(ENV, "TRIGGERS") ? [circuit_index(case, String(x)) for x in split(ENV["TRIGGERS"], ",")] : trigger_circuits(case)
mine = lines[chunk:nchunks:end]
for H in Hs, fb in fbs
    part = joinpath(outdir, "$(state)_chunk$(lpad(chunk, 3, '0'))_H$(H)_fb$(fb).csv")
    isfile(part) && continue
    sim = CascadeSim(nw, s0, case, layout; vbase029=VB029, f_b=fb, H_scale=H)
    df = simulate_all_lines(sim; lines=mine, tmax=150.0, wall_limit=300.0, t_quiet=60.0, ss_tol=2e-4, t_hold=10.0)
    df.state .= state; df.H_scale .= H; df.f_b .= fb
    CSV.write(part * ".tmp", df); mv(part * ".tmp", part; force=true)
    println("$state H $H f_b $fb: $(nrow(df)) cascades, mean F $(round(mean(skipmissing(df.F)); digits=3)), ",
            "wall $(round(sum(df.walltime); digits=0)) s"); flush(stdout)
end
println("done, total $(round(time() - t0; digits=0)) s")
