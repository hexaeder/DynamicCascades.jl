#!/bin/bash
# SLURM job: runs one Julia script of this folder with Julia 1.12.2, one core.
#   sbatch [options] scripts/job.sh <script.jl> [args...]    (TASKID in args -> SLURM_ARRAY_TASK_ID)
# Submit from this folder (scripts/revision1/R2.5_wecc240), e.g.
#   sbatch --array=1-64 --cpus-per-task=1 --mem=24G --time=06:00:00 scripts/job.sh scripts/scan.jl auto TASKID 32
# Results go to WECC_OUT (default revision1_results/R2.5_wecc240/ of the package).
source /etc/profile >/dev/null 2>&1 || true
module load julia/1.12.2 >/dev/null 2>&1 || true
set -eo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1
echo "host $(hostname), job ${SLURM_JOB_ID:-none} task ${SLURM_ARRAY_TASK_ID:-none}, start $(date -Is)"
echo "script md5: $(md5sum "$1" | cut -c1-8), src md5: $(cat src/*.jl scripts/common.jl | md5sum | cut -c1-8), args: $*"
args=()
for a in "$@"; do args+=("${a//TASKID/${SLURM_ARRAY_TASK_ID:-1}}"); done
julia --project=. --startup-file=no "${args[@]}"
echo "end $(date -Is)"
