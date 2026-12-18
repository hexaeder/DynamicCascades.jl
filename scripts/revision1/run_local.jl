#=
Simulate the tasks of a job array experiment on one machine, without SLURM.

    julia +1.11.0 scripts/revision1/run_local.jl <exp_name_date> [--workers N] [--tasks first:last] [--overwrite]

The experiment has to exist (created by an experiment script in this folder, or by
`scripts/WS/WS_preprocessing.jl` or `scripts/RTS/RTS_preprocessing.jl`).

  --workers N         number of Julia processes that simulate (default 1). Every process
                      needs about 2.5 GB of memory and about two minutes to start
                      (loading the packages and compiling the model), then it simulates
                      one task after the other. For N > 1 the N workers are started in
                      addition to this process, which then only distributes the tasks.
  --tasks first:last  only these task ids (= `ArrayTaskID` in `config.csv`), default all.
  --overwrite         simulate tasks again whose result file already exists. By default
                      such tasks are skipped, so an interrupted run can be continued by
                      starting the same command again.

The simulation of a task is implemented in `job_task.jl` (`run_task`).

The experiment scripts include this file (via `experiment.jl`): it then reads the same
options from the command line, starts the workers and defines `run_tasks`, but simulates
nothing by itself.
=#
using Distributed

n_workers = let i = findfirst(==("--workers"), ARGS); isnothing(i) ? 1 : parse(Int, ARGS[i+1]) end
task_range = let i = findfirst(==("--tasks"), ARGS)
    isnothing(i) ? nothing : (ids = parse.(Int, split(ARGS[i+1], ":")); @assert(length(ids) <= 2 && first(ids) <= last(ids), "--tasks has to be `id` or `first:last`"); first(ids):last(ids))
end
overwrite = "--overwrite" in ARGS

#= One thread per worker. `BLAS.set_num_threads(1)` in `job_task.jl` does not reach the
OpenMP threads that MKL (used by LinearSolve.jl for dense LU factorizations) starts; without
`OMP_NUM_THREADS=1` every worker would use several cores. =#
thread_env = ["OMP_NUM_THREADS" => "1", "MKL_NUM_THREADS" => "1", "OPENBLAS_NUM_THREADS" => "1"]
foreach(((k, v),) -> ENV[k] = v, thread_env) # this process (it simulates if N = 1), set before the packages are loaded
n_workers > 1 && addprocs(n_workers; exeflags=["--startup-file=no", "--threads=1"], env=thread_env)
@everywhere include($(joinpath(@__DIR__, "job_task.jl")))

"""
    run_tasks(exp_name_date; task_range=nothing, overwrite=false)

Simulate the tasks of the experiment `exp_name_date` on the workers of this Julia session
(all tasks, or the task ids in `task_range`). Tasks with an existing result file are
skipped unless `overwrite=true`. Returns `true` if all tasks were simulated without error.
"""
function run_tasks(exp_name_date; task_range=nothing, overwrite=false)
    task_ids = collect(DataFrame(CSV.File(joinpath(exp_dir(exp_name_date), "config.csv"))).ArrayTaskID)
    isnothing(task_range) || (task_ids = intersect(task_ids, task_range))
    println("Simulating $(length(task_ids)) tasks of $exp_name_date on $(nworkers()) worker(s)")
    flush(stdout)

    t_start = time()
    done = pmap(task_ids) do task_id
        try
            t = @elapsed run_task(exp_name_date, task_id; overwrite)
            println("task $task_id finished after $(round(t, digits=1)) s"); flush(stdout)
            true
        catch e
            println("ERROR in task $task_id: ", sprint(showerror, e)); flush(stdout)
            false
        end
    end
    println("Finished $(count(done)) of $(length(task_ids)) tasks in $(round((time() - t_start) / 60, digits=1)) min",
            all(done) ? "" : "; FAILED tasks: $(task_ids[.!done])")
    return all(done)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_tasks(ARGS[1]; task_range, overwrite)
end
