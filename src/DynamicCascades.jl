module DynamicCascades

using CSV
using DataFrames
using Graphs
using MetaGraphs
using Missings
using Unitful

export DATA_DIR, RESULTS_DIR, REVISION1_RESULTS_DIR, MA_DIR
export exp_dir
export ON_YOGA, ON_PIK_HPC, ON_POOL

const ON_YOGA = occursin("L7440", gethostname())
const ON_PIK_HPC = occursin("cs", gethostname())
const ON_POOL = occursin("pool", gethostname())

# Folder with the published experiments (generated data)
if ON_PIK_HPC
    const RESULTS_DIR = abspath(@__DIR__, "..", "..", "MA_data", "results_NB")
else
    const RESULTS_DIR = abspath(@__DIR__, "..", "simulation_results")
end

# experiments of revision 1 (new experiments are written here)
const REVISION1_RESULTS_DIR = abspath(@__DIR__, "..", "revision1_results")

"""
    exp_dir(exp_name_date)

Folder of the experiment `exp_name_date`. The experiment is searched in

  1. `REVISION1_RESULTS_DIR` (experiments of revision 1),
  2. the folder given by the environment variable `DYNCASC_PUBLISHED_RESULTS`, if it is
     set (published experiments on a machine where `RESULTS_DIR` does not hold them),
  3. `RESULTS_DIR`.
"""
function exp_dir(exp_name_date)
    dirs = [REVISION1_RESULTS_DIR]
    haskey(ENV, "DYNCASC_PUBLISHED_RESULTS") && push!(dirs, ENV["DYNCASC_PUBLISHED_RESULTS"])
    push!(dirs, RESULTS_DIR)
    for dir in dirs
        path = joinpath(dir, exp_name_date)
        isdir(path) && return path
    end
    error("Experiment `$exp_name_date` not found in $(join(dirs, ", ")).")
end

const DATA_DIR = abspath(@__DIR__, "..", "data") # data used for simulations
const MA_DIR = abspath(@__DIR__, "..", "generated_figs")
export import_system, describe_nodes, describe_edges, bustype, is_static_state

# define perunit as unit
@unit pu "p.u." PerUnit 1 false
Unitful.register(DynamicCascades)
function __init__()
    Unitful.register(DynamicCascades)
end

include("helpers.jl")

"""
    bustype(i::Int)
    bustype(s::String)
    bustype(s::Symbol)

Helper to convert the different representations of bus types into eachother.
syncon stands for synchronous condenser.
Base representation is Symbol:

    :load   == bustype(1) == bustype("PQ") == bustype(:PQ)
    :gen    == bustype(2) == bustype("PV") == bustype(:PV)
    :syncon == bustype(3) == bustype("Ref") == bustype(:Ref)
"""
bustype(i::Int) = bustype(Val(i))
bustype(s) = bustype(Val(Symbol(s)))
bustype(::Union{Val{:PQ},  Val{1}, Val{:load}})   = :load
bustype(::Union{Val{:PV},  Val{2}, Val{:gen}})    = :gen
bustype(::Union{Val{:Ref}, Val{3}, Val{:syncon}}) = :syncon

"""
    import_system(sym::Symbol; kwargs...)::MetaGraph

Main entry point to load the systems. New systems should overload (add a method to)
this function. Known implementations
- `import_system(:rtsgmlc)`: loads the GMLC update for the rts96
- `import_system(:rts96raw)`: loads the RTS96 system based on the raw files
- `import_system(:rts96prepared)`: loads the RTS96 system based on Antons prepared files

Those functions return a `MetaGraph` which has properties attached to the Nodes/Edges.

Graph properties:
- `Pbase` : Base power in PU
optional:
- `NodeProps` : tuple of node property names which should appear first in describe functions
- `EdgeProps` : tuple of edge property names which should appear first in describe functions

Node properties:
- `n` : node index
- `P` : active power in PU
- `Q` : reactive power in PU
- `Vbase` : base voltage in kV
- `Vm` : voltage magnitude in PU
optional:
- `inertia` : inertia in MJ/MW (see H in Wikipedia page)
- `damping` : damping factor γ for swing equations
- `timeconstant` : time cosntant `τ` for dynamic loads
- `x`, `y` : position of Bus for plotting purposes
- `Va` : voltage angle in rad

Edge properties:
- `rating` : short term emergency rating (= maximum capacity) in PU
- `R` : resistance in PU
- `X` : reactance in PU
"""
import_system(sym::Symbol; kwargs...) = import_system(Val(sym); kwargs...)

include("import_rtsgmlc.jl")
include("import_general_networks.jl")
include("import_ieee118.jl")

include("ND_model.jl")
include("visualization.jl")
include("statistics.jl")

end
