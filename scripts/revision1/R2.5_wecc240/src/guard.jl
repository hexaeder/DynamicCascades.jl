# Re-initialization guard for runs that otherwise end without a consistent state.
#
# Active only in the third pass of `simulate_all_lines` (`guard = true`), i.e. only for runs in
# which both the primary solver and the Rodas5P fallback stop with InitialFailure or Unstable:
# every other run is computed without it. The protection callbacks keep a snapshot of the state
# and parameters before the first change of the latest event instant (`guard_snapshot!`). When
# the solver stops because its re-initialization after that instant fails (InitialFailure),
# `simulate_cascade` applies the steps below to all changes of the instant together and restarts
# the integration from the consistent state found (with the same protection state):
#   1. a damped Newton method (exact ForwardDiff Jacobian, step halving until the residual falls)
#      solves the algebraic equations with the differential states frozen, from the state after
#      the event;
#   2. otherwise a continuation from the pre-event state (lambda = 0) to the post-event
#      parameters (lambda = 1); if it reaches lambda = 1, its end state is used.
# Both are numerical: the model is not changed. If neither finds a consistent state, the run ends
# without one and is left out of the analysis.

using LinearAlgebra
const ForwardDiff = Base.require(Base.PkgId(Base.UUID("f6369f11-7733-5829-9624-2563aa707210"), "ForwardDiff"))

const GUARD = Ref{Any}(nothing)                       # (; nw, alg) while a guarded run is solved
const GUARD_SNAP = Ref{Any}(nothing)                  # (t, u, p) before the first change of the latest instant
mutable struct GFakeInteg; u::Vector{Float64}; p::Vector{Float64}; t::Float64; end

"""Snapshot of (t, u, p) at a callback entry, kept if it is the first of a new instant."""
function guard_snapshot!(integ)
    isnothing(GUARD[]) && return
    s = GUARD_SNAP[]
    (isnothing(s) || integ.t > s.t + 1e-12) && (GUARD_SNAP[] = (t=integ.t, u=copy(integ.u), p=copy(integ.p)))
    nothing
end
const GUARD_LOG = Tuple{Float64,Symbol,Int}[]         # (t, :newton | :continuation | :failed, attempt)

"""Algebraic residual at frozen differential states, parameters p_pre + λ (p_post − p_pre)."""
function _g_resid!(res, y, λ, nw, alg, ubase, p_pre, p_post, dif, t)
    T = eltype(y)
    u = T.(ubase); u[alg] .= y
    p = copy(p_post)
    for i in dif; p[i] = p_pre[i] + λ * (p_post[i] - p_pre[i]); end
    du = similar(u); nw(du, u, p, t)
    res .= @view du[alg]
    res
end

"""Damped Newton on the algebraic equations at fixed λ: (y, converged, J)."""
function _g_newton(y0, λ, nw, alg, ubase, p_pre, p_post, dif, t; tol=1e-8, maxit=30)
    y = copy(y0); r = similar(y); J = zeros(length(y), length(y))
    f!(r_, y_) = _g_resid!(r_, y_, λ, nw, alg, ubase, p_pre, p_post, dif, t)
    cfg = ForwardDiff.JacobianConfig(f!, r, y)
    for _ in 1:maxit
        ForwardDiff.jacobian!(J, f!, r, y, cfg)
        nr = norm(r, Inf)
        nr < tol && return (y, true, J)
        (all(isfinite, J) && all(isfinite, r)) || return (y, false, J)
        dy = try lu(J) \ r catch; return (y, false, J) end
        a = 1.0; ok = false
        for _ in 1:12
            yt = y .- a .* dy; rt = similar(r); f!(rt, yt)
            if all(isfinite, rt) && norm(rt, Inf) < nr; y = yt; ok = true; break; end
            a /= 2
        end
        ok || return (y, false, J)
    end
    f!(r, y)
    (y, norm(r, Inf) < tol, J)
end

"""Continuation λ: 0 → 1 from the pre-event algebraic state y0; (λmax, reached, y)."""
function _g_continuation(y0, nw, alg, ubase, p_pre, p_post, dif, t)
    y, ok, _ = _g_newton(y0, 0.0, nw, alg, ubase, p_pre, p_post, dif, t)
    ok || return (0.0, false, y)
    λ = 0.0; h = 0.05; n = 0
    while λ < 1 && h > 1e-4 && n < 200
        λn = min(1.0, λ + h)
        yn, okn, _ = _g_newton(y, λn, nw, alg, ubase, p_pre, p_post, dif, t); n += 1
        if okn
            λ = λn; y = yn; h = min(2h, 0.2)
        else
            h /= 2
        end
    end
    (λ, λ >= 1, y)
end

"""
    guard_reinit!(integ, pr, u_pre, p_pre, nw, alg) -> Bool

Steps 1 and 2 of the file header for the instant that changed the parameters from `p_pre` to
`integ.p` (`integ` holds u, p, t; u = state before the instant with dead islands at V = 0).
Sets the consistent algebraic state in `integ.u` and returns true, or returns false.
"""
function guard_reinit!(integ, pr, u_pre, p_pre, nw, alg)
    t = integ.t
    dif = findall(p_pre .!= integ.p)
    y, ok, _ = _g_newton(integ.u[alg], 1.0, nw, alg, integ.u, p_pre, integ.p, dif, t)            # step 1
    ok && (integ.u[alg] .= y; push!(GUARD_LOG, (t, :newton, 1)); return true)
    λ, reached, y = _g_continuation(u_pre[alg], nw, alg, integ.u, p_pre, integ.p, dif, t)        # step 2
    reached && (integ.u[alg] .= y; push!(GUARD_LOG, (t, :continuation, 1)); return true)
    push!(GUARD_LOG, (t, :failed, 1))
    false
end

