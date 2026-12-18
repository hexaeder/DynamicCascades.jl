# Cascade simulation of the WECC 240 network: the trigger (one circuit, or several circuits
# opened at the same instant) opens at `failtime` and is not counted; then the protection and
# failure rules of protection.jl act until the grid has settled or tmax.
#
# End criterion: no failure for t_quiet seconds and |dω/dt| < ss_tol for every connected machine,
# continuously for t_hold seconds. Solver: QNDF with sparse KLU; a run that fails is repeated with
# Rodas5P (no multistep history across trips), then with the re-initialization guard (guard.jl);
# a wall-time watchdog stops solver stalls.

using DataFrames
import DiffEqCallbacks

struct CascadeSim{NW}
    nw::NW
    case::Case
    layout::Any
    u0::Vector{Float64}
    p0::Vector{Float64}
    pr::Protection
    ω_uidx::Vector{Int}         # per machine
    mact::Vector{Int}           # per machine: p index of genrou active
    gPf::Vector{Int}            # per GFM unit: u index of the filtered power P_inv
    gact::Vector{Int}           # per GFM unit: p index of active
    gmp::Vector{Float64}        # per GFM unit: droop gain m_p
    f_b::Float64
    H_scale::Float64
end

"""
    CascadeSim(nw, s0, case, layout; f_b, H_scale=1.0, vbase029)

`s0` must be the initialized state at H_scale = 1; the inertia constants of all machines
are multiplied by `H_scale` here (the steady state does not depend on H).
"""
function CascadeSim(nw, s0, case::Case, layout; f_b, H_scale=1.0, vbase029=Dict{Int,Float64}())
    u0 = copy(uflat(s0)); p0 = copy(pflat(s0))
    ω_uidx = Int[]; mact = Int[]
    for (j, m) in enumerate(case.machines)
        push!(ω_uidx, SII.variable_index(nw, VIndex(m.bus, layout.machine_sym(j, :ω))))
        push!(mact, SII.parameter_index(nw, VPIndex(m.bus, layout.machine_sym(j, :active))))
        hi = SII.parameter_index(nw, VPIndex(m.bus, layout.machine_sym(j, :H)))
        p0[hi] = H_scale * m.gen["H"]
    end
    # GFM units: T_Pf × H_scale (equivalent inertia H = T_Pf/(2 m_p); gfm.jl header)
    gPf = Int[]; gact = Int[]; gmp = Float64[]
    for (g, u) in enumerate(case.gfms)
        push!(gPf, SII.variable_index(nw, VIndex(u.bus, layout.gfm_sym(g, :Pf))))
        push!(gact, SII.parameter_index(nw, VPIndex(u.bus, layout.gfm_sym(g, :active))))
        ti = SII.parameter_index(nw, VPIndex(u.bus, layout.gfm_sym(g, :TPf)))
        p0[ti] = H_scale * GFM_TPF
        push!(gmp, p0[SII.parameter_index(nw, VPIndex(u.bus, layout.gfm_sym(g, :mp)))])
    end
    pr = Protection(nw, case, layout; f_b, vbase029)
    CascadeSim(nw, case, layout, u0, p0, pr, ω_uidx, mact, gPf, gact, gmp, Float64(f_b), Float64(H_scale))
end

const WATCHDOG = Ref(false)
function watchdog_callback(limit)
    t0 = time()
    DiscreteCallback((u, t, integ) -> time() - t0 > limit, integ -> (WATCHDOG[] = true; terminate!(integ));
                     save_positions=(false, false))
end

function terminate_steady_state(sim::CascadeSim; tol=2e-4, t_quiet=60.0, failtime=0.1, t_hold=10.0)
    du = similar(sim.u0)
    t_bad = Ref(-Inf)
    condition = (u, t, integ) -> begin
        t_last = isempty(FAILURE_LOG) ? failtime : max(failtime, FAILURE_LOG[end][1])
        (t <= t_last + t_quiet) && (t_bad[] = t; return false)
        SciMLBase.get_du!(du, integ)
        for (i, a) in zip(sim.ω_uidx, sim.mact)
            integ.p[a] == 1 && abs(du[i]) > tol && (t_bad[] = t; return false)
        end
        for (i, a, mp) in zip(sim.gPf, sim.gact, sim.gmp)      # GFM: |dΔω/dt| ≈ m_p |dP_inv/dt|
            integ.p[a] == 1 && mp * abs(du[i]) > tol && (t_bad[] = t; return false)
        end
        t - t_bad[] >= t_hold
    end
    DiscreteCallback(condition, terminate!; save_positions=(true, false))
end

"""
    simulate_cascade(sim, trigger; failtime=0.1, tmax=150.0, ...) -> (sol, ProtState)

`trigger`: circuit index (case.circuits) opened at `failtime`; 0 = no trigger; or a vector or
tuple of circuit indices opened at the same instant.
"""
function simulate_cascade(sim::CascadeSim, trigger; failtime=0.1, tmax=150.0, ss_tol=2e-4,
                          t_quiet=60.0, t_hold=10.0, alg=ALG_QNDF, reltol=1e-6, abstol=1e-6,
                          save_everystep=false, initializealg=FASTINIT, maxiters=2 * 10^5,
                          wall_limit=Inf, saveat=nothing, guard=false, kwargs...)
    empty!(FAILURE_LOG); empty!(RELAY_LOG); empty!(GUARD_LOG); WATCHDOG[] = false
    empty!(CAUSE_LOG); empty!(LINE_LOG); empty!(LINE_EVENTS)
    trig_ks = _triggers(trigger)
    algidx = findall(i -> sim.nw.mass_matrix[i, i] == 0, 1:size(sim.nw.mass_matrix, 1))
    GUARD[] = guard ? (; nw=sim.nw, alg=algidx) : nothing
    GUARD_SNAP[] = nothing
    pr = sim.pr
    st = ProtState(pr, sim.u0)
    cbs = Any[protection_callbacks(pr, st), terminate_steady_state(sim; tol=ss_tol, t_quiet, failtime, t_hold)]
    if !isempty(trig_ks)
        acts = [pr.circ[pr.circ_of_k[k]].act for k in trig_ks]
        trig = DiffEqCallbacks.PresetTimeCallback(failtime, integ -> begin
            guard_snapshot!(integ)
            mark_line_event!(integ)
            for act in acts; integ.p[act] = 0.0; end
            deenergize_dead_islands!(integ, pr)
            NetworkDynamics.save_parameters!(integ)
        end; save_positions=(false, false))
        push!(cbs, trig)
    end
    isfinite(wall_limit) && push!(cbs, watchdog_callback(wall_limit))
    prob = ODEProblem(sim.nw, copy(sim.u0), (0.0, tmax), copy(sim.p0); add_nw_cb=CallbackSet(cbs...))
    savekw = isnothing(saveat) ? (;) : (; saveat)
    solvekw = (; reltol, abstol, initializealg, maxiters, save_everystep, dense=save_everystep, savekw..., kwargs...)
    sol = try
        s1 = solve(prob, alg; tstops=isempty(trig_ks) ? Float64[] : [failtime], solvekw...)
        # guard.jl: after a failed re-initialization, resolve the instant and restart (third pass only)
        for restart in 1:30
            (guard && s1.retcode == SciMLBase.ReturnCode.InitialFailure && !WATCHDOG[]) || break
            snap = GUARD_SNAP[]
            (isnothing(snap) || abs(snap.t - s1.t[end]) > 1e-6) && (push!(GUARD_LOG, (s1.t[end], :failed, 0)); break)
            fi = GFakeInteg(copy(snap.u), copy(s1.prob.p), snap.t)
            deenergize_dead_islands!(fi, pr)
            guard_reinit!(fi, pr, snap.u, snap.p, sim.nw, algidx) || break
            GUARD_SNAP[] = nothing
            cbs2 = Any[protection_callbacks(pr, st), terminate_steady_state(sim; tol=ss_tol, t_quiet, failtime, t_hold)]
            isfinite(wall_limit) && push!(cbs2, watchdog_callback(wall_limit))
            prob2 = ODEProblem(sim.nw, fi.u, (fi.t, tmax), fi.p; add_nw_cb=CallbackSet(cbs2...))
            s1 = solve(prob2, alg; solvekw...)
        end
        s1
    finally
        GUARD[] = nothing
    end
    sol, st
end

"""
    cascade_summary(sim, sol, trigger) -> NamedTuple

F (`_count`): every element a rule switches off. Also the failed elements by kind, the
de-energized loads, the load not served L and the demand D.
"""
function cascade_summary(sim::CascadeSim, sol, trigger)
    p = sol.prob.p
    case = sim.case; pr = sim.pr
    trig_ks = _triggers(trigger)
    failed_circuits = Int[c.k for c in pr.circ if p[c.act] == 0 && case.circuits[c.k].inservice && !(c.k in trig_ks)]
    failed_machines = Int[j for (j, a) in enumerate(sim.mact) if p[a] == 0]
    failed_gfm = Int[g for (t, kind, g) in FAILURE_LOG if kind == :gfm]          # f_b trips
    failed_gfm_prc = Int[g for (t, kind, g) in FAILURE_LOG if kind == :gfm_prc]  # PRC-029-1 voltage trips
    failed_ibr = Int[r for (t, kind, r) in FAILURE_LOG if kind == :ibr]
    loads_off = Int[b for (t, kind, b) in FAILURE_LOG if kind == :load]
    t_fail = [t for (t, kind, i) in FAILURE_LOG if kind in (:circuit, :machine, :gfm)]
    P_load_off = sum((case.loads[b].Pnom for b in loads_off); init=0.0)
    P_mach_lost = sum((case.machines[j].gen["p0"] for j in failed_machines); init=0.0)
    P_ibr_lost = sum((renewable_p0(case.renewables[r]) for r in failed_ibr); init=0.0)
    # islands of the final topology
    g = SimpleGraph(pr.nbus)
    for (s, d, ks) in pr.edges
        any(k -> p[pr.circ[pr.circ_of_k[k]].act] == 1, ks) && add_edge!(g, s, d)
    end
    comps = connected_components(g)
    cnt = _count(sim, comps, failed_circuits, failed_machines, failed_gfm, failed_gfm_prc, failed_ibr)
    gfmfields = isempty(case.gfms) ? (;) :
        (; number_failures_gfm=length(failed_gfm), number_failures_gfm_prc=length(failed_gfm_prc),
           failed_gfm=join((case.gfms[gg].id for gg in failed_gfm), ";"), failed_gfm_prc=join((case.gfms[gg].id for gg in failed_gfm_prc), ";"),
           P_gfm_lost=sum((case.gfms[gg].P0 for gg in vcat(failed_gfm, failed_gfm_prc)); init=0.0))
    merge((; F=cnt.F,
       number_failures_lines=length(failed_circuits), number_failures_nodes=length(failed_machines),
       number_failures_ibr=length(failed_ibr), number_loads_off=length(loads_off),
       failed_lines=join((case.circuits[k].id for k in failed_circuits), ";"),
       failed_nodes=join((case.machines[j].id for j in failed_machines), ";"),
       failed_ibr=join((case.renewables[r].id for r in failed_ibr), ";"),
       guard_newton=count(e -> e[2] == :newton, GUARD_LOG), guard_continuation=count(e -> e[2] == :continuation, GUARD_LOG),
       guard_failed=count(e -> e[2] == :failed, GUARD_LOG),
       loads_off=join(loads_off, ";"),
       t_last_failure=isempty(t_fail) ? NaN : maximum(t_fail), t_end=sol.t[end],
       P_load_off, P_mach_lost, P_ibr_lost, demand_total=sum(l.Pnom for l in values(case.loads)),
       n_islands=length(comps), retcode=string(sol.retcode), nsteps=sol.stats.naccept), gfmfields, cnt.cols)
end

"""Trigger circuits as a vector: an index (0 = none) or a collection of indices."""
_triggers(t::Integer) = t > 0 ? [Int(t)] : Int[]
_triggers(t) = collect(Int, t)

"""Columns of the failure causes (header of protection.jl)."""
const CAUSE_COLS = (:z1, :z2, :z3, :fb_machine, :ov_inst, :ov_hs, :fb_gfm, :fb_window, :fb_window_event,
                    :prc029_v, :dead_island)
function _cause_col(kind, cause)
    cause in (:z1_src, :z1_dst) && return :z1
    cause in (:z2_src, :z2_dst) && return :z2
    cause in (:z3_src, :z3_dst) && return :z3
    (kind == :machine && cause == :fb) && return :fb_machine
    (kind == :gfm && cause == :fb) && return :fb_gfm
    cause == :prc029 && return :prc029_v
    cause
end

"""
Count of F (header item 8 of protection.jl): every element a rule switches off, each once:
circuits opened by their relays, machines, grid-following renewables and GFM units tripped by any
rule. Lines of a dead island are not opened by any rule and do not count; loads never count.
Also: the cause of every failure, zone and angle of every line trip, and the load not served L
(Supplementary Note "Load shed" of the paper): in every island of the final topology the demand
exceeding the generation still connected, demand and generation at the operating point.
"""
function _count(sim, comps, failed_circuits, failed_machines, failed_gfm, failed_gfm_prc, failed_ibr)
    case = sim.case; pr = sim.pr
    fg = unique(vcat(failed_gfm, failed_gfm_prc)); fr = unique(failed_ibr)
    F = length(failed_circuits) + length(failed_machines) + length(fg) + length(fr)
    cnt = Dict{Symbol,Int}(c => 0 for c in CAUSE_COLS)
    parts = String[]
    tag = Dict(:circuit => "L", :machine => "M", :ibr => "R", :gfm => "G", :gfm_prc => "G")
    for (t, kind, i, cause) in CAUSE_LOG
        kind == :load && continue
        col = _cause_col(kind, cause)
        cnt[col] = get(cnt, col, 0) + 1
        push!(parts, "$(tag[kind])$i=$cause")
    end
    lt = join(("$(case.circuits[k].id):$z:$(round(a; digits=1))" for (t, k, z, a) in LINE_LOG), ";")
    ci = zeros(Int, pr.nbus)
    for (j, c) in enumerate(comps); ci[c] .= j; end
    dem = zeros(length(comps)); gen = zeros(length(comps))
    for (b, l) in case.loads; dem[ci[b]] += l.Pnom; end
    fm = Set(failed_machines); frs = Set(fr); fgs = Set(fg)
    for (j, m) in enumerate(case.machines); j in fm || (gen[ci[m.bus]] += m.gen["p0"]); end
    for (r, u) in enumerate(case.renewables); r in frs || (gen[ci[u.bus]] += renewable_p0(u)); end
    for (g, u) in enumerate(case.gfms); g in fgs || (gen[ci[u.bus]] += u.P0); end
    L = sum(max.(0.0, dem .- gen)); D = sum(dem)
    L_nogen = sum((dem[j] for j in eachindex(dem) if gen[j] == 0.0); init=0.0)
    cols = merge(NamedTuple{Tuple(Symbol("n_" * String(c)) for c in CAUSE_COLS)}(Tuple(cnt[c] for c in CAUSE_COLS)),
                 (; F_cause_sum=sum(values(cnt)), number_failures_gfl=length(fr), causes=join(parts, ";"), line_trips=lt,
                    L, D, L_nogen))
    (; F, cols)
end

const ALG_RODAS = Rodas5P(; linsolve=KLUFactorization())

"""
    simulate_all_lines(sim; lines, fallback_alg=ALG_RODAS, kwargs...) -> DataFrame

One row per trigger (a circuit index, or a tuple of indices opened together); a run that does not end Terminated/Success is repeated with
`fallback_alg`. Column `solver` says which solver produced the row. `fallback_kw` applies to the
second and third pass only (at reltol 1e-6, Rodas5P can step over a whole power swing).
"""
function simulate_all_lines(sim::CascadeSim; lines, progress=false, fallback_alg=ALG_RODAS, guard=true,
                            fallback_kw=(; reltol=1e-8, abstol=1e-8), kwargs...)
    rows = DataFrame[]
    for k in lines
        solver = "primary"
        bad(r) = isnothing(r) || WATCHDOG[] || !(r[1].retcode in (SciMLBase.ReturnCode.Terminated, SciMLBase.ReturnCode.Success))
        t = @elapsed res = try
            simulate_cascade(sim, k; kwargs...)
        catch e
            @warn "trigger $k failed: $(sprint(showerror, e))"
            nothing
        end
        if !isnothing(fallback_alg) && bad(res)
            solver = "fallback"
            t += @elapsed res = try
                simulate_cascade(sim, k; kwargs..., fallback_kw..., alg=fallback_alg)
            catch e
                @warn "trigger $k failed with the fallback solver: $(sprint(showerror, e))"
                nothing
            end
        end
        if guard && !isnothing(fallback_alg) && bad(res)       # third pass: re-initialization guard (guard.jl)
            solver = "guard"
            t += @elapsed res = try
                simulate_cascade(sim, k; kwargs..., fallback_kw..., alg=fallback_alg, guard=true)
            catch e
                @warn "trigger $k failed with the guard: $(sprint(showerror, e))"
                nothing
            end
        end
        ks = _triggers(k)
        tcols = (; trigger=ks[1], trigger2=length(ks) > 1 ? ks[2] : 0, trigger_id=join((sim.case.circuits[x].id for x in ks), "+"))
        if isnothing(res)
            push!(rows, DataFrame([merge(tcols, (; retcode="Error", walltime=t, solver))]))
            continue
        end
        s = cascade_summary(sim, res[1], k)
        row = merge(tcols, s, (; walltime=t, solver))
        WATCHDOG[] && (row = merge(row, (; retcode="Timeout")))
        progress && println("trigger $k: F=$(s.F) (lines $(s.number_failures_lines), machines $(s.number_failures_nodes)), ibr $(s.number_failures_ibr), loads off $(s.number_loads_off), t_end $(round(s.t_end; digits=1)), $(row.retcode), $(round(t; digits=1)) s"); progress && flush(stdout)
        push!(rows, DataFrame([row]))
    end
    reduce((a, b) -> vcat(a, b; cols=:union), rows)
end

"""Grid circuits that are triggers: every circuit in service that is not a transformer."""
trigger_circuits(case::Case) = [k for (k, c) in enumerate(case.circuits) if c.inservice && !c.xfmr]
