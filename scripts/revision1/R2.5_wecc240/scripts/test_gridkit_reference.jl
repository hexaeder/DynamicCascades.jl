# Test of the implementation against GridKit's reference simulation of the WECC 240 case
# (validated by GridKit against PowerWorld; data/gridkit_validation_reference/, GridKit commit
# 1e754cd): three-phase fault at bus 4005 (R = 0, X = 0.01 pu) from 1.0 to 1.15 s, 10 s, no
# protection, every unit as in the case file (no grid-forming units). Prints the largest and the
# RMS deviation of rotor speed, active and reactive power of every machine and of every bus voltage.
#   julia --project=. scripts/test_gridkit_reference.jl
include(joinpath(@__DIR__, "common.jl"))
case = load_case(CASEFILE)
println("KCL residual at the case operating point: max ", maximum(abs, kcl_residuals(case)))
fb = findfirst(b -> b.orig == 4005, case.buses)
t0 = time()
nw, layout = build_network(case; fault_bus=fb)
println("network built in $(round(time() - t0; digits=1)) s")
t0 = time()
s0 = initialize_case!(nw, case, layout; tol=2e-5, nwtol=2e-5)
println("initialized in $(round(time() - t0; digits=1)) s")
NetworkDynamics.set_jac_prototype!(nw; verbose=false)
refdir = joinpath(ROOT, "data", "gridkit_validation_reference")
rd(n) = CSV.read(joinpath(refdir, "WECC240.$n.ref.csv"), DataFrame)
om = rd("omega"); pr_ = rd("p"); qr = rd("q"); vr = rd("vmag")
tref = om.time
gcols = names(om)[2:end]
gidx = [findfirst(m -> m.id == replace(c, " " => "_") * "_genrou", case.machines) for c in gcols]
@assert !any(isnothing, gidx)
gsym(j, s) = VIndex(case.machines[j].bus, layout.machine_sym(j, s))
vcols = names(vr)[2:end]
vbus = [findfirst(b -> b.orig == parse(Int, c), case.buses) for c in vcols]

solq = simulate(nw, s0, (0.0, 5.0); reltol=1e-6, abstol=1e-6)
ωq = maximum(maximum(abs, solq(t; idxs=[gsym(j, :ω) for j in gidx])) for t in 0:0.5:5)
println("quiet run 5 s: retcode $(solq.retcode), max |ω| = $ωq pu")

cbs = Dict(VIndex(fb) => (preset_param_callback(1.0, :fault₊enable, 1.0), preset_param_callback(1.15, :fault₊enable, 0.0)))
wall = @elapsed sol = simulate(nw, s0, (0.0, 10.0); add_comp_cb=cbs, saveat=tref, reltol=1e-6, abstol=1e-6)
println("fault run: retcode $(sol.retcode), steps $(sol.stats.naccept), wall $(round(wall; digits=1)) s")
S(idxs) = stack(sol(tref; idxs).u; dims=1)
sim = (; omega=S([gsym(j, :ω) for j in gidx]), p=S([gsym(j, :P) for j in gidx]),
        q=S([gsym(j, :Q) for j in gidx]), vmag=S([VIndex(b, :busbar₊u_mag) for b in vbus]))
ref = (; omega=Matrix(om[:, 2:end]), p=Matrix(pr_[:, 2:end]), q=Matrix(qr[:, 2:end]), vmag=Matrix(vr[:, 2:end]))
mask = trues(length(tref))
for tt in (1.0, 1.15)
    i = findfirst(≈(tt), tref); mask[i:i+1] .= false
end
rows = NamedTuple[]
for k in (:omega, :p, :q, :vmag)
    s = getproperty(sim, k)[mask, :]; r = getproperty(ref, k)[mask, :]
    d = abs.(s .- r)
    for (win, sel) in (("0-10 s", trues(size(d, 1))), ("0-3 s", tref[mask] .<= 3.0))
        push!(rows, (; quantity=String(k), window=win, max_abs=maximum(d[sel, :]), rms_abs=sqrt(mean(d[sel, :] .^ 2)),
                     ref_range=maximum(r) - minimum(r)))
    end
end
df = DataFrame(rows); println(df)
outdir = mkpath(joinpath(RESULTS_DIR, "test_gridkit_reference"))
CSV.write(joinpath(outdir, "fault4005_deviations.csv"), df)
