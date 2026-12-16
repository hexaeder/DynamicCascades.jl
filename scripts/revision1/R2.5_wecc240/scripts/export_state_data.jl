# Unit outputs at the published summer peak (no simulation): machines and renewable units with
# their plant bus and active power. The figure script uses them for the share of the grid-forming
# units in the renewable output.
#   julia --project=. scripts/export_state_data.jl  -> RESULTS_DIR/summer_peak_units.csv
const ROOT = normpath(joinpath(@__DIR__, ".."))
using CSV, DataFrames, JSON
include(joinpath(ROOT, "src", "case.jl"))
const RESULTS_DIR = get(ENV, "WECC_OUT", normpath(joinpath(ROOT, "..", "..", "..", "revision1_results", "R2.5_wecc240")))
case = load_case(joinpath(ROOT, "data", "WECC240.case.json"))
o(b) = case.buses[b].orig
CSV.write(joinpath(mkpath(RESULTS_DIR), "summer_peak_units.csv"), vcat(
    DataFrame(kind="machine", id=[m.id for m in case.machines], bus=[o(m.bus) for m in case.machines], P=[m.gen["p0"] for m in case.machines]),
    DataFrame(kind="ibr", id=[r.id for r in case.renewables], bus=[o(r.bus) for r in case.renewables], P=[renewable_p0(r) for r in case.renewables])))
