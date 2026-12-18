#!/bin/bash
# Runs one experiment script of this folder as a SLURM job, with the same command as on a
# local machine (see README.md). One job = one node: one Julia process distributes the
# tasks to one worker per reserved core.
#
# Submit from the package folder; the environment (e.g. DYNCASC_PUBLISHED_RESULTS, needed
# by WS_exp14.jl) is passed to the job:
#
#   sbatch scripts/revision1/cluster_job.sh RTS_exp07.jl
#   sbatch --cpus-per-task=16 --time=02:00:00 scripts/revision1/cluster_job.sh WS_exp17.jl --tasks 1:200
#
# Options given to sbatch on the command line (e.g. --account, --qos) override the lines below.

#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=01:00:00
#SBATCH --job-name=revision1
#SBATCH --output=revision1_results/logs/%x-%j.out

# `module` exists only in shells that have read the system profile.
type module > /dev/null 2>&1 || source /etc/profile

set -euo pipefail

exp_script=$1
shift

module load julia/1.11.0

echo "experiment: $exp_script $*"
echo "commit:     $(git rev-parse --short HEAD), files changed against it:"
git status --short --untracked-files=no
echo "julia:      $(julia --version), node $(hostname), $SLURM_CPUS_PER_TASK cores, job $SLURM_JOB_ID"
echo

# The package fixes the folder of the published experiments (`RESULTS_DIR`) when it is
# compiled, depending on the machine. Compile it here, on the compute node, in one process.
julia --startup-file=no --project=. -e 'using DynamicCascades'

julia --startup-file=no "scripts/revision1/$exp_script" --workers "$SLURM_CPUS_PER_TASK" "$@"
