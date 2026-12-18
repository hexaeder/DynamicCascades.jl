# Loads the model code; shared by all scripts of this folder.
const ROOT = normpath(joinpath(@__DIR__, ".."))
if !isdefined(Main, :build_network)
    using PowerDynamics, NetworkDynamics, ModelingToolkitBase, SciCompDSL, ModelingToolkitStandardLibrary
    using JSON, CSV, DataFrames, Statistics, Printf
    using Graphs: nv, ne
    include(joinpath(ROOT, "src", "models.jl"))
    include(joinpath(ROOT, "src", "units.jl"))
    include(joinpath(ROOT, "src", "case.jl"))
    include(joinpath(ROOT, "src", "states.jl"))
    include(joinpath(ROOT, "src", "unit_glue.jl"))
    include(joinpath(ROOT, "src", "gfm.jl"))
    include(joinpath(ROOT, "src", "network.jl"))
    include(joinpath(ROOT, "src", "simulate.jl"))
    include(joinpath(ROOT, "src", "protection.jl"))
    include(joinpath(ROOT, "src", "cascade.jl"))
    include(joinpath(ROOT, "src", "guard.jl"))
end
const CASEFILE = joinpath(ROOT, "data", "WECC240.case.json")
# Results are written to RESULTS_DIR/<name> (environment variable WECC_OUT, default
# revision1_results/R2.5_wecc240/ of the package).
const RESULTS_DIR = get(ENV, "WECC_OUT", normpath(joinpath(ROOT, "..", "..", "..", "revision1_results", "R2.5_wecc240")))

"""Operating states: name => (load level, circuits out of service before the trigger).
l1.0: the published summer peak; out578: the summer peak with COLSTRP-LARAMIE out of service."""
const STATES = Dict("l1.0" => (1.0, String[]), "out578" => (1.0, ["branch_6203_6304_1"]))

"""Case of operating state `name` (power flow re-solved unless it is the published summer peak)."""
function state_case(name; base=load_case(CASEFILE))
    λ, outs = STATES[name]
    (λ == 1.0 && isempty(outs)) && return base
    resolve_state(isempty(outs) ? base : with_outages(base, outs), λ)
end

"""Per-unit voltage base of NERC PRC-024-4 and PRC-029-1 per plant bus: the high-side voltage at
the summer-peak operating point (header items 3 and 4 of src/protection.jl)."""
function prc029_vbase(base=load_case(CASEFILE))
    buses = unique(vcat([r.bus for r in base.renewables], [m.bus for m in base.machines]))
    Dict(b => abs(bus_voltage(base.buses[gsu_bus(base, b)])) for b in buses)
end

"""Case of operating state `name` with the smallest renewable units up to 20 % of the renewable
output at the summer peak as grid-forming units (src/gfm.jl)."""
study_case(name) = gfm_renewables(state_case(name); share=0.2, ref=load_case(CASEFILE))

"""Network of `case`, initialized at its operating point, with sparse Jacobian prototype."""
function build_initialized(case)
    nw, layout = build_network(case)
    s0 = initialize_case!(nw, case, layout; tol=2e-5, nwtol=2e-5)
    NetworkDynamics.set_jac_prototype!(nw; verbose=false)
    nw, layout, s0
end

"""States of a scan (environment variable SCAN_STATES, comma list)."""
const SCAN_STATES = String.(split(get(ENV, "SCAN_STATES", "l1.0,out578"), ","))
"""Frequency bounds f_b [Hz] and inertia scalings of the scans."""
const FBS_DEFAULT = "0.05,0.1,0.2,0.3,0.5,1.0,1.7,2.0,3.0"
const HS_DEFAULT = "0.5,1.0,2.0,4.0"
