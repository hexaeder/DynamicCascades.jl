# Solver setup and simulation helpers.

using NetworkDynamics
using OrdinaryDiffEq
using OrdinaryDiffEqBDF: QNDF
using OrdinaryDiffEqRosenbrock: Rodas5P
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit
using LinearSolve
using NonlinearSolve
using ADTypes
using SciMLBase

# QNDF + sparse KLU is the fastest verified solver for PD/ND DAE networks of this
# size; a sparse jac_prototype must be set on the network (set_jac_prototype!).
const ALG_QNDF = QNDF(; linsolve=KLUFactorization())
# Sparse Newton DAE initialization (re-run after every parameter-changing callback).
const FASTINIT = BrownFullBasicInit(;
    nlsolve=NewtonRaphson(; autodiff=AutoFiniteDiff(), linsolve=KLUFactorization()))

"""
    preset_param_callback(t, sym, value)

`PresetTimeComponentCallback` that sets parameter `sym` of a component to `value` at time `t`.
"""
function preset_param_callback(t, sym::Symbol, value)
    # NetworkDynamics 1.3: ComponentAffect(f, usyms, psyms) with f(u, p, ctx)
    aff = ComponentAffect([], [sym]) do u, p, ctx
        p[sym] = value
    end
    PresetTimeComponentCallback(t, aff)
end

"""
    simulate(nw, s0, tspan; add_comp_cb=nothing, add_nw_cb=nothing, alg=ALG_QNDF,
             reltol=1e-6, abstol=1e-6, saveat=nothing, initializealg=FASTINIT, kwargs...)

Integrate `nw` from `s0` (state and parameter vectors are copied; the ODEProblem is
never reused). `add_comp_cb` are extra component callbacks (see `ODEProblem(nw, ...)`).
"""
function simulate(nw, s0, tspan; add_comp_cb=nothing, add_nw_cb=nothing, alg=ALG_QNDF,
                  reltol=1e-6, abstol=1e-6, saveat=nothing, initializealg=FASTINIT,
                  maxiters=10^6, kwargs...)
    cbkw = (;)
    isnothing(add_comp_cb) || (cbkw = (; cbkw..., add_comp_cb))
    isnothing(add_nw_cb) || (cbkw = (; cbkw..., add_nw_cb))
    prob = ODEProblem(nw, copy(uflat(s0)), tspan, copy(pflat(s0)); cbkw...)
    savekw = isnothing(saveat) ? (;) : (; saveat)
    solve(prob, alg; reltol, abstol, initializealg, maxiters, savekw..., kwargs...)
end
