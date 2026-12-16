# Revision 1: reproduce the results

Code for the results added in the revision of "Nodal Braess's paradox and inertia
destabilization with dynamic node and line failures in power grids"
([arXiv:2606.20060](https://arxiv.org/abs/2606.20060)). The results of the submitted version
are reproduced as described in the branch
[`submission`](https://github.com/hexaeder/DynamicCascades.jl/tree/submission).

## Setup

- Julia 1.11.0 (with [juliaup](https://github.com/JuliaLang/juliaup): `juliaup add 1.11.0`). In
  the package folder: `julia +1.11.0 --project=. -e 'using Pkg; Pkg.instantiate()'`.
- **Published experiments** of the submitted manuscript (WS exp03_2, exp04, exp11, exp12 and
  RTS exp04, [doi:10.5281/zenodo.20341268](https://doi.org/10.5281/zenodo.20341268)): put them in
  `simulation_results/` or set the environment variable `DYNCASC_PUBLISHED_RESULTS` to their
  folder.
- **Experiments of the revision**: in `revision1_results/`. Download them
  from the Zenodo record of the revision, or simulate them (below).
- **Power injections of the published Watts-Strogatz networks**, needed by `WS_exp14.jl`: the
  published experiments do not store them. `WS_exp14.jl` reads one file `distr_seed=<seed>.csv`
  (columns `Pmech`, `Pload`) per network from `revision1_results/inputs/WS_power_injections/`
  (another folder: `DYNCASC_WS_INJECTIONS`); they were drawn with Julia 1.8.4, as in the published
  experiments.

All commands are run from the package folder.

## Figures, tables and numbers

    julia +1.11.0 --project=. scripts/revision1/figures/<script>.jl [output folder]

writes the figures, table rows and numbers to `revision1_results/figures/`. Every script stops
with an error if a number quoted in the paper or in the reply to the reviewers is not
reproduced. No script simulates; they read the experiments below.

| Comment | Paper | Script (`figures/`) | Experiments |
| --- | --- | --- | --- |
| R1.5 | Suppl. Note S8: Tables S3, S4, Figs. 20, 21 | `R1.5_cascade_size_and_duration.jl` | WS exp14, RTS_exp07, published WS exp04, RTS exp04 |
| R2.2 | main Fig. 2; Suppl. Figs. 10, 11 | `R2.2_f_b_scans.jl` | published WS exp04, RTS exp04 |
| R2.2 | Suppl. Note S11: Table S6, Fig. 25 | `R2.2_frequency_scale.jl` | WS exp15, exp22, RTS_exp08, published WS exp04, RTS exp04 |
| R2.3 | Suppl. Note S2: Fig. 3 | `R2.3_ieee118.jl` | IEEE118_exp01, published RTS exp04 |
| R2.4, R2.8 | main Fig. 4; Suppl. Fig. 13 a, c, e; Suppl. Note S7: Table S2, Figs. 17–19 | `R2.4_statistics.jl` | WS exp13, published WS exp04 |
| R2.6 | Suppl. Note S10: Figs. 22–24 | `R2.6_line_pairs.jl` | WS exp17, exp23, exp25, RTS_exp07, RTS_exp09, published WS exp04 |
| R2.9 | Suppl. Note S9: Table S5 | `R2.9_network_size.jl` | WS exp18–exp21, published WS exp04 |
| R2.11 | Main Fig. 5 (panel c new); Suppl. Fig. 14 | `R2.11_reference_models.jl` | published WS exp04, exp11, exp12 |
| R3.7 | Suppl. Note S13: Figs. 27, 28 | `R3.7_load_shed.jl` | RTS_exp07 |
| R4.4 | Suppl. Note S12: Fig. 26 | `R4.4_gfl_generation.jl` | WS exp16, published WS exp04 |
| – | Suppl. Fig. 12 (node failure only model) | `node_failure_only.jl` | WS exp24, published WS exp03_2 |

`figures/common.jl` holds the common part (fonts of the paper, names of the published
experiments, loading of the cascades, check of the quoted numbers).

## Experiments

One script per experiment creates it in `revision1_results/`, simulates all its tasks and
computes the averages:

    julia +1.11.0 scripts/revision1/WS_exp14.jl --workers 4

- `--workers N`: number of Julia processes (about 2.5 GB of memory each), `--tasks first:last`:
  only these tasks (start the command again without it to compute the averages),
  `--overwrite`: simulate tasks again that have a result file. An interrupted run continues
  when the same command is started again.
- Run `WS_exp14.jl` first: the other experiments with the published networks take them from it.
- On a SLURM cluster: `sbatch scripts/revision1/cluster_job.sh WS_exp14.jl` (one node, one worker
  per core; see the file). Create `revision1_results/logs/` first.

All experiments use the line and node failure model, `Rodas4P` with the sparse Jacobian and
KLU, `reltol = 1e-8`, `abstol = 1e-6`, unless stated otherwise. A task is one network with one
parameter set; every trigger is simulated once per task. Grids of the published experiments:
WS exp04, 9 inertia values (0.2 to 30 s²) × 31 bounds (0.005 to 0.8 Hz); RTS exp04, 17 inertia
scalings (0.2 to 20) × 52 bounds (0.01 to 2.0 Hz).

| Experiment | Content |
| --- | --- |
| `RTS_exp07` | grid of RTS exp04, every line as trigger, failed elements and times per cascade |
| `RTS_exp08` | no failures after the trigger: peak frequency of every swing node, 17 scalings |
| `RTS_exp09` | 100 adjacent and 100 non-adjacent pairs of lines as triggers, grid of RTS exp04 |
| `IEEE118_exp01` | IEEE 118-bus case, grid of RTS exp04 plus f_b = 0.02 to 0.06 Hz |
| WS `exp13` | new ensembles, β = 0.1, 0.25, 0.5, 1.0 (64 networks each), I = 7.5, f_b = 0.03, 0.15 Hz |
| WS `exp14` | the published 32 networks, I = 7.5, 30, f_b = 0.03, 0.15 Hz, failed elements and times per cascade |
| WS `exp15` | no failures after the trigger: peak frequency of every node, 9 inertia values |
| WS `exp16` | node failure also disconnects the grid-following generation (`SwingDynLoadModel_fail_GFL_generation`): s̄ = 0, 0.3, 0.5, 1.0 × I = 3, 7.5 × f_b = 0.03, 0.15 Hz, and s̄ = 0.3, I = 7.5 × 31 bounds |
| WS `exp17` | pairs of lines as triggers (100 adjacent, 100 non-adjacent per network), I = 30 × 31 bounds and I = 7.5 × f_b = 0.03, 0.15 Hz |
| WS `exp18`–`exp21` | network size N = 10, 20, 50, 200 (320, 160, 64, 32 new networks), I = 7.5 × the bounds |
| WS `exp22` | f_b = 0.001 to 0.004 Hz, I = 10, 20, 30 |
| WS `exp23` | the pairs of `exp17`, 9 inertia values × f_b = 0.01, 0.03, 0.15 Hz |
| WS `exp24` | node failure only model (lines cannot fail), 9 inertia values × the 25 bounds up to 0.15 Hz |
| WS `exp25` | the pairs of `exp17`, I = 7.5 × 31 bounds |

New networks (`exp13`, `exp18`–`exp21`) use seeds from 1001; a seed is skipped if no steady
state exists or a line is overloaded in it. The IEEE 118-bus data and their sources:
[`data/IEEE118/README.md`](../../data/IEEE118/README.md).

### Experiment folders and result files

As for the published experiments: `config.csv` (one row per task), `exp.params` and
`exp_params.csv`, one result file per task, `avg_error.csv` and `all_failures.csv` (averages).
WS experiments also store graph, steady state and power injections of every network. Pair
experiments store the pairs (`triggers.csv` for RTS, `k=4,β=0.5/triggers/` for WS), in the
order of the rows of the result files.

| Column | Content |
| --- | --- |
| `number_failures_lines`, `number_failures_nodes` | failed lines and nodes, without the trigger |
| `trigger` | the initially failing line, or the two lines of a pair joined by `;` |
| `failed_lines`, `failed_nodes` | failed lines (without the trigger) and nodes in the order of failure, joined by `;` |
| `t_last_failure` | time of the last failure (0.1 s, the time of the trigger, if nothing else failed) |
| `t_end`, `retcode` | end of the simulation and return code of the solver (`Terminated`: steady state) |

Experiments without failures (`RTS_exp08`, WS `exp15`) have one row per trigger and swing node:
`trigger`, `node`, `f_peak` (maximum of \|f(t)\| in Hz), `t_peak`, `adjacent` (the node is an end
node of the trigger).

## Code structure

- `experiment.jl`: common part of the experiment scripts.
- `run_local.jl`: simulation of the tasks of an experiment on one machine.
- `job_task.jl`: simulation of one task.
- `cluster_job.sh`: an experiment as a SLURM job.
- `src/ND_model.jl`: `simulate` reuses the network of a task and can use a sparse Jacobian (`jacobian_prototype`).
- `src/helpers.jl`: creation of experiments (`preprocess_WS`, `preprocess_RTS`, pairs of lines as triggers).
- `src/import_ieee118.jl`: the IEEE 118-bus case.
- `src/statistics.jl`: Braessness statistics with the network as unit.
- `src/ND_model.jl`: node model `SwingDynLoadModel_fail_GFL_generation`.
