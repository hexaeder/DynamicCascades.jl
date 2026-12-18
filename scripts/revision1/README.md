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
| R2.5 | Suppl. Note S1: Table S1, Figs. 1, 2 | `R2.5_wecc240.jl` | WECC 240 scans (see below) |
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

## WECC 240-bus model with voltage dynamics (R2.5)

The code in [`R2.5_wecc240/`](R2.5_wecc240) simulates cascades in the WECC 240-bus case of ORNL
GridKit ([commit 1e754cd](https://github.com/ORNL/GridKit/tree/1e754cd33be9be00b9e742bc26fe6af72e0be57e),
case file [`data/WECC240.case.json`](R2.5_wecc240/data/WECC240.case.json)), with
[PowerDynamics.jl](https://github.com/JuliaEnergy/PowerDynamics.jl) and
[NetworkDynamics.jl](https://github.com/JuliaDynamics/NetworkDynamics.jl), and the protection of
the IEEE and NERC standards. It has its own Julia environment (Julia 1.12.2,
[`Project.toml`](R2.5_wecc240/Project.toml), [`Manifest.toml`](R2.5_wecc240/Manifest.toml)).
Results go to `revision1_results/R2.5_wecc240/` (environment variable `WECC_OUT`).

Two operating states are simulated, named as in the scripts and result files: `l1.0` is the
published summer peak of the case (load level 1.0, no circuit out of service), and `out578` is
the summer peak with the line COLSTRP-LARAMIE (`branch_6203_6304_1`) out of service before the
trigger, with the power flow solved again.

Data licences: GridKit's case file is distributed under GridKit's licence
([`data/GridKit_LICENSE`](R2.5_wecc240/data/GridKit_LICENSE), Copyright UT-Battelle), which has to
accompany it. The reactive limits of the generators come from NREL's 240-bus case
([`data/nrel_240bus_2018/`](R2.5_wecc240/data/nrel_240bus_2018), source in `SOURCE.txt`); its
[notice](R2.5_wecc240/data/nrel_240bus_2018/NREL%20Disclaimer.txt) has to appear in all copies,
and "the user agrees to credit DOE/NREL/ALLIANCE in any publication that results from the use of
the Data". Case: H. Yuan, R. Sen Biswas, J. Tan, Y. Zhang, Developing a Reduced 240-Bus WECC
Dynamic Model for Frequency Response Study of High Renewable Integration, IEEE PES T&D 2020,
[NREL/CP-5D00-74481](https://www.nrel.gov/docs/fy21osti/74481.pdf).

### Model

| Property | Code | Source |
| --- | --- | --- |
| Grid and devices: 243 buses, 447 circuits (π model with tap), 141 constant-impedance loads, 103 machines (GENROU, SEXS-PTI, TGOV1 / GAST-PTI / HYGOV, 10 IEEEST), renewable units (REGC_A, REEC_B, REPC_A), every device as GridKit documents it | [`case.jl`](R2.5_wecc240/src/case.jl#L133), [`models.jl`](R2.5_wecc240/src/models.jl#L64), [`units.jl`](R2.5_wecc240/src/units.jl), [`network.jl`](R2.5_wecc240/src/network.jl) | [GridKit 1e754cd](https://github.com/ORNL/GridKit/tree/1e754cd33be9be00b9e742bc26fe6af72e0be57e) (validated by GridKit against PowerWorld); test against GridKit's reference run: [`test_gridkit_reference.jl`](R2.5_wecc240/scripts/test_gridkit_reference.jl) |
| Loads: constant impedance (the load model of the published case) | [`models.jl`](R2.5_wecc240/src/models.jl#L229) | GridKit LoadZIP |
| Grid-forming units: the smallest renewable units up to 20 % of the renewable output (18 of 37 units) as WECC REGFM_A1, no headroom (P_max = output) | [`gfm.jl`](R2.5_wecc240/src/gfm.jl#L232), [P_max](R2.5_wecc240/src/gfm.jl#L170) | [PNNL-35110](https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-35110.pdf), Table 1; [UNIFI 2023](https://www.energy.gov/sites/default/files/2023-09/Specs%20for%20GFM%20IBRs%20Version%201.pdf), Sec. 2.1.2, p. 9 |
| Inertia scaling: H of every machine and T_Pf of every grid-forming unit (H = T_Pf/(2 m_p)) times the scaling, controls unchanged | [`cascade.jl`](R2.5_wecc240/src/cascade.jl#L41) | [D'Arco and Suul 2014](https://doi.org/10.1109/TSG.2013.2288000), Eq. (6), p. 395 |
| Lines: three-zone mho distance relays, zone 1 80 % instant, zone 2 120 % 0.5 s, zone 3 125 % of line plus longest remote line 1.0 s, breaker 0.05 s | [`protection.jl`](R2.5_wecc240/src/protection.jl#L18), [settings](R2.5_wecc240/src/protection.jl#L62), [zone 3](R2.5_wecc240/src/protection.jl#L152) | [IEEE C37.113-2025](https://standards.ieee.org/ieee/C37.113/10433/), Sec. 6.2.4.2, pp. 78–80 |
| Relay loadability: zones 1, 2 by criterion 12; zone 3 with a 45° cone-type load blinder | [`protection.jl`](R2.5_wecc240/src/protection.jl#L321) | [NERC PRC-023-6](https://www.nerc.com/globalassets/standards/reliability-standards/prc/prc-023-6.pdf); C37.113 Sec. 6.7.2.2, p. 113 |
| Transformers: no relay (differential protection acts on internal faults only) | [`protection.jl`](R2.5_wecc240/src/protection.jl#L193) | IEEE Std C37.91-2021, Guide for Protecting Power Transformers, Sec. 7.7.1, p. 65 |
| Machines: trip when the rotor speed deviation leaves ±f_b | [`protection.jl`](R2.5_wecc240/src/protection.jl#L298) | the manuscript; [Machowski et al. 2020](https://www.wiley.com/en-us/Power+System+Dynamics%3A+Stability+and+Control%2C+3rd+Edition-p-9781119526346), Tables 9.1, 9.2, pp. 366–367 |
| Machines: overvoltage 1.35 pu at the terminal instantly; high-voltage boundary at the high side of the step-up transformer (1.20 pu 0 s, 1.175 pu 0.2 s, 1.15 pu 0.5 s, 1.10 pu 1 s), base = high-side voltage at the summer peak; no undervoltage trip | [`protection.jl`](R2.5_wecc240/src/protection.jl#L29), [settings](R2.5_wecc240/src/protection.jl#L70), [voltage base](R2.5_wecc240/scripts/common.jl#L37) | [IEEE C37.102-2023](https://standards.ieee.org/ieee/C37.102/7035/), Sec. 4.5.7, pp. 101–102, Sec. 4.5.8.3, p. 102; [NERC PRC-024-4](https://www.nerc.com/globalassets/standards/reliability-standards/prc/prc-024-4.pdf), Table 5, p. 16, Attachment 2, p. 17 |
| Grid-following renewables: trip when the frequency of the high-side voltage over 6 cycles leaves ±f_b | [`protection.jl`](R2.5_wecc240/src/protection.jl#L39), [rule](R2.5_wecc240/src/protection.jl#L518) | [NERC PRC-029-1](https://www.nerc.com/globalassets/standards/reliability-standards/prc/prc-029-1.pdf), Attachment 2, notes 1–3, p. 14 |
| Renewables (grid-following and grid-forming): voltage ride-through limits | [`protection.jl`](R2.5_wecc240/src/protection.jl#L35), [rule](R2.5_wecc240/src/protection.jl#L490) | NERC PRC-029-1, Tables 1, 2 and notes, pp. 12–13 |
| Grid-forming units: trip when the droop frequency leaves ±f_b | [`protection.jl`](R2.5_wecc240/src/protection.jl#L294) | the manuscript; PNNL-35110 Fig. 3a |
| Islands without a machine or grid-forming unit: renewables trip, loads unsupplied | [`protection.jl`](R2.5_wecc240/src/protection.jl#L389) | REGC_A is a current-source model ([WECC 2024](https://www.wecc.org/sites/default/files/documents/meeting/2024/Summary%20of%202nd%20Generation%20Generic%20RES%20Models%20%20Rev5.pdf), item 1a) |
| F: every element a rule switches off (lines, machines, renewable and grid-forming units); loads never fail; load not served per island | [`cascade.jl`](R2.5_wecc240/src/cascade.jl#L209) | the manuscript |
| No consistent state after an event: damped Newton, then continuation on the same equations; otherwise the run is left out | [`guard.jl`](R2.5_wecc240/src/guard.jl#L92) | numerical |
| Trigger: one line (not a transformer) opens at t = 0.1 s; end after 60 s without failure with \|dω/dt\| < 2·10⁻⁴ held for 10 s, at most 150 s | [`cascade.jl`](R2.5_wecc240/src/cascade.jl#L294), [end criterion](R2.5_wecc240/src/cascade.jl#L64) | the manuscript |
| Operating states: the published summer peak; the summer peak with COLSTRP-LARAMIE out, power flow re-solved within NREL's reactive limits | [`common.jl`](R2.5_wecc240/scripts/common.jl#L26), [`states.jl`](R2.5_wecc240/src/states.jl#L74) | J. J. Grainger, W. D. Stevenson, Power System Analysis, McGraw-Hill 1994 (book), Sec. 9.2, p. 341 |
| Not modelled: power-swing blocking, reclosing, underfrequency and undervoltage load shedding, governor deadbands, the volts-per-hertz trip of PRC-029-1 R1 | – | as the baseline model of the manuscript |

### Results

Run the scripts from `scripts/revision1/R2.5_wecc240/` with Julia 1.12.2
(`julia +1.12.2 --project=. -e 'using Pkg; Pkg.instantiate()'` once). The command of every
script, with its arguments, is in its header; on a SLURM cluster `scripts/job.sh` runs any of
them.

| Result | Script |
| --- | --- |
| Scans of the paper: states `l1.0` and `out578`, every line as trigger, inertia scalings 0.5, 1, 2, 4, nine bounds f_b from 0.05 to 3 Hz | [`scripts/scan.jl`](R2.5_wecc240/scripts/scan.jl) |
| Trajectories of the two example cases (Braess example in `out578`, inertia example in `l1.0`) | [`scripts/case_trajectories.jl`](R2.5_wecc240/scripts/case_trajectories.jl) |
| Unit outputs at the summer peak (share of the grid-forming units) | [`scripts/export_state_data.jl`](R2.5_wecc240/scripts/export_state_data.jl) |
| Figures, table and every WECC 240 number of the paper (Julia 1.11.0, package environment) | [`figures/R2.5_wecc240.jl`](figures/R2.5_wecc240.jl) |
| Tests: protection rules; runs without a trigger; the implementation against GridKit's reference run | [`scripts/test_rules.jl`](R2.5_wecc240/scripts/test_rules.jl), [`scripts/test_no_trigger.jl`](R2.5_wecc240/scripts/test_no_trigger.jl), [`scripts/test_gridkit_reference.jl`](R2.5_wecc240/scripts/test_gridkit_reference.jl) |
