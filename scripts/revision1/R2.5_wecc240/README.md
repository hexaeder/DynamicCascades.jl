# WECC 240-bus model with voltage dynamics and line protection

Cascade model of the WECC 240-bus case of ORNL GridKit with the protection of the IEEE and NERC
standards (reviewer comment R2.5). How to run it, which script makes which result, and every model
choice with its code location and source: section "WECC 240-bus model with voltage dynamics (R2.5)"
of [`../README.md`](../README.md).

- `src/`: the model (case, device models, network, protection rules, cascade simulation).
- `scripts/`: scans, trajectories of single cases, tests, SLURM job script.
- `data/`: GridKit's case file with GridKit's licence (`GridKit_LICENSE`), NREL's case files with
  NREL's notice (`nrel_240bus_2018/`), GridKit's reference run (`gridkit_validation_reference/`).

Julia 1.12.2 with the environment of this folder: `julia --project=. scripts/<script>.jl`.
Publications that use the NREL data must credit DOE/NREL/ALLIANCE (see `nrel_240bus_2018/NREL Disclaimer.txt`).
