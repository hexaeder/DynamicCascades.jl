# Operating states of the WECC 240 case other than the published summer peak (constructed here,
# not part of the source data): load level λ × the summer peak and prior outages, each with a new
# AC power flow.
#
#   * loads: constant power λ·Pnom, λ·Qnom at the new voltage (build_network turns them into
#     constant impedances at the new operating point, as GridKit's LoadZIP does at its
#     initial voltage);
#   * renewable units keep their output (p0, q0);
#   * machines cover the change of demand in proportion to their dispatch, capped at
#     0.98 × their governor limit (TGOV1 Pvmax, GAST-PTI Vmax, HYGOV Gmax; turbine base
#     Trate);
#   * plant buses are PV buses at their original |V| within the reactive limits QT/QB of NREL's
#     case file (data/nrel_240bus_2018), P-Q at a limit (Grainger & Stevenson 1994, Sec. 9.2,
#     p. 341); the change of a plant's reactive output is split over its machines in proportion
#     to their MVA ratings within their limits (not prescribed by the source); the published summer peak
#     itself is not re-solved (every unit keeps its p0, q0 of GridKit's case);
#   * slack: the plant bus of the largest machine; it takes up the change of the losses,
#     split over its machines in proportion to their dispatch.

using LinearAlgebra
using SparseArrays

"""Bus admittance matrix (currents entering the buses: I = -Y·V, the usual sign is Ybus = -Y)."""
function ybus(case::Case)
    n = length(case.buses)
    Y = zeros(ComplexF64, n, n)
    for c in case.circuits
        c.inservice || continue
        Y11, Y12, Y21, Y22 = circuit_Y(c)
        Y[c.bus1, c.bus1] -= Y11; Y[c.bus1, c.bus2] -= Y12
        Y[c.bus2, c.bus1] -= Y21; Y[c.bus2, c.bus2] -= Y22
    end
    Y
end

"""Newton–Raphson power flow (polar form). Pspec/Qspec net injections, Vset = NaN for PQ buses."""
function ac_powerflow(case::Case, Pspec, Qspec, Vset, slack; V0, tol=1e-10, maxiter=30)
    Y = ybus(case); n = size(Y, 1)
    pv = [i for i in 1:n if !isnan(Vset[i]) && i != slack]
    pq = [i for i in 1:n if isnan(Vset[i]) && i != slack]
    th = angle.(V0); vm = abs.(V0)
    for i in pv; vm[i] = Vset[i]; end
    ang = vcat(pv, pq); mag = pq
    for it in 1:maxiter
        V = vm .* cis.(th)
        I = Y * V
        S = V .* conj(I)
        dP = Pspec .- real(S); dQ = Qspec .- imag(S)
        F = vcat(dP[ang], dQ[mag])
        maximum(abs, F) < tol && return V
        dS_dth = im .* Diagonal(V) * conj(Diagonal(I) - Y * Diagonal(V))
        dS_dvm = Diagonal(V) * conj(Y * Diagonal(V ./ vm)) + Diagonal(conj(I) .* V ./ vm)
        J = [real(dS_dth[ang, ang]) real(dS_dvm[ang, mag]);
             imag(dS_dth[mag, ang]) imag(dS_dvm[mag, mag])]
        dx = J \ F
        th[ang] .+= dx[1:length(ang)]
        vm[mag] .+= dx[length(ang)+1:end]
    end
    error("power flow did not converge in $maxiter iterations")
end

"""Governor power limit of machine `m` in system-base pu (turbine base Trate)."""
function gov_pmax(m::Machine)
    lim = m.govclass == "Tgov1" ? m.gov["Pvmax"] : m.govclass == "GastPti" ? m.gov["Vmax"] : m.gov["Gmax"]
    lim * m.gov["Trate"] / GK_SBASE
end

"""
    resolve_state(case, λ; pv_cap=0.98) -> Case

Operating point of `case` with all loads × λ (rules in the file header). Also used with
λ = 1 after `with_outages`, to re-solve the power flow with the open circuits.
"""
function resolve_state(case::Case, λ; pv_cap=0.98)
    n = length(case.buses)
    V0 = bus_voltage.(case.buses)
    P = zeros(n); Q = zeros(n); Vset = fill(NaN, n)
    loads = Dict(b => Load(b, λ * l.Pnom, λ * l.Qnom) for (b, l) in case.loads)
    for (b, l) in loads
        P[b] -= l.Pnom; Q[b] -= l.Qnom
    end
    for r in case.renewables
        P[r.bus] += renewable_p0(r); Q[r.bus] += renewable_q0(r)
    end
    dP = sum(l.Pnom for l in values(loads)) - sum(l.Pnom for l in values(case.loads))
    p0 = [m.gen["p0"] for m in case.machines]
    cap = [pv_cap * gov_pmax(m) for m in case.machines]
    pnew = p0 .* (1 + dP / sum(p0))
    for _ in 1:50
        over = findall(pnew .> cap .+ 1e-9)
        isempty(over) && break
        exc = sum(pnew[over] .- cap[over]); pnew[over] .= cap[over]
        free = findall(pnew .< cap .- 1e-9)
        isempty(free) && error("resolve_state: demand λ = $λ exceeds the machine capacity")
        pnew[free] .+= exc .* pnew[free] ./ sum(pnew[free])
    end
    for (j, m) in enumerate(case.machines)
        P[m.bus] += pnew[j]; Vset[m.bus] = abs(V0[m.bus])
    end
    slack = case.machines[argmax([m.gen["mva"] for m in case.machines])].bus
    mb, rb = units_by_bus(case)
    Qren(b) = sum((renewable_q0(case.renewables[r]) for r in get(rb, b, Int[])); init=0.0)
    qmax(b) = sum(case.machines[j].gen["Qmax"] for j in mb[b]); qmin(b) = sum(case.machines[j].gen["Qmin"] for j in mb[b])
    # Generator reactive limits (Grainger & Stevenson 1994, Sec. 9.2, p. 341): a plant whose machines
    # would exceed the sum of their limits QT/QB (NREL case file) is fixed at that limit and
    # becomes a P-Q bus; it returns to P-V if its voltage passes the setpoint (standard back-off).
    # The slack plant keeps its voltage (a warning is printed if it is outside its limits).
    fixed = Dict{Int,Float64}()
    local V, S
    for it in 1:30
        Vs = copy(Vset); Qs = copy(Q)
        for (b, qm) in fixed; Vs[b] = NaN; Qs[b] += qm; end
        V = ac_powerflow(case, P, Qs, Vs, slack; V0)
        S = V .* conj(ybus(case) * V)
        changed = false
        for b in keys(mb)
            b == slack && continue
            if haskey(fixed, b)
                if (fixed[b] >= qmax(b) && abs(V[b]) > Vset[b]) || (fixed[b] <= qmin(b) && abs(V[b]) < Vset[b])
                    delete!(fixed, b); changed = true
                end
            else
                qm = imag(S[b]) - Qren(b)
                qm > qmax(b) + 1e-5 && (fixed[b] = qmax(b); changed = true)
                qm < qmin(b) - 1e-5 && (fixed[b] = qmin(b); changed = true)
            end
        end
        changed || break
        it == 30 && error("resolve_state: reactive-limit switching did not settle")
    end
    qs = imag(S[slack]) - Qren(slack)
    (qs > qmax(slack) + 1e-5 || qs < qmin(slack) - 1e-5) && @warn "slack plant outside its reactive limits: Q = $qs, [$(qmin(slack)), $(qmax(slack))]"
    machines = copy(case.machines)
    for (b, js) in mb
        Sren = sum((complex(renewable_p0(case.renewables[r]), renewable_q0(case.renewables[r])) for r in get(rb, b, Int[])); init=0.0im)
        Sm = S[b] - Sren                        # what the machines of the plant deliver
        Pm = real(Sm); Qm = imag(Sm)
        wP = pnew[js] ./ sum(pnew[js])
        # split of the plant's reactive output: each machine keeps its q0 of the case plus a share of
        # the change in proportion to its MVA rating, clamped to its limits, the remainder
        # redistributed over the machines not at a limit
        q = [case.machines[j].gen["q0"] for j in js]
        lo = [case.machines[j].gen["Qmin"] for j in js]; hi = [case.machines[j].gen["Qmax"] for j in js]
        mva = [case.machines[j].gen["mva"] for j in js]
        free = trues(length(js))
        for _ in 1:length(js) + 1
            r = Qm - sum(q)
            abs(r) < 1e-10 && break
            any(free) || break
            q[free] .+= r .* mva[free] ./ sum(mva[free])
            for a in eachindex(q)
                free[a] || continue
                q[a] > hi[a] && (q[a] = hi[a]; free[a] = false)
                q[a] < lo[a] && (q[a] = lo[a]; free[a] = false)
            end
        end
        for (a, j) in enumerate(js)
            m = case.machines[j]; g = copy(m.gen)
            g["p0"] = Pm * wP[a]; g["q0"] = q[a]
            machines[j] = Machine(m.id, m.bus, g, m.exc, m.govclass, m.gov, m.pss)
        end
    end
    buses = [Bus(b.number, b.orig, b.name, real(V[b.number]), imag(V[b.number]), b.kv) for b in case.buses]
    Case(case.name * (λ == 1 ? "" : "_load$(λ)"), buses, case.circuits, loads, machines, case.renewables, case.gfms)
end
