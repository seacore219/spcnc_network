# scripts/compare.jl — compare a tier-1 run with the shipped expected outputs (or two runs):
#   julia --project=. scripts/compare.jl [results/test/<arch>] [results/test/expected]
# Float32 device math is not bitwise identical across CPUs/libm builds, so each quantity has a
# tolerance: the toy validation must fire identical nodes with timing within 5 ps of the
# expected run; the reservoir smoke run's spike count within 2 % and its metrics within the
# listed absolute tolerances. Exits non-zero on any miss.
using CSV
got = length(ARGS) >= 1 ? ARGS[1] : joinpath("results", "test", string(Sys.ARCH))
exp = length(ARGS) >= 2 ? ARGS[2] : joinpath("results", "test", "expected")
fails = String[]

g = CSV.File(joinpath(got, "ntron_toy.csv")); e = CSV.File(joinpath(exp, "ntron_toy.csv"))
eidx = Dict((r.dt_ps, r.config) => r for r in e)
for r in g
    x = eidx[(r.dt_ps, r.config)]
    r.same_clicks == x.same_clicks || push!(fails, "toy $(r.config) dt=$(r.dt_ps): same_clicks $(r.same_clicks) ≠ $(x.same_clicks)")
    abs(r.max_dt_ps - x.max_dt_ps) <= 5 || push!(fails, "toy $(r.config) dt=$(r.dt_ps): max Δt $(r.max_dt_ps) vs $(x.max_dt_ps) ps")
end
length(g) == length(e) || push!(fails, "toy: $(length(g)) rows vs $(length(e))")

rd(f) = Dict(String(r.key) => r.value for r in CSV.File(f; types = Dict(:value => String)))
gs, es = rd(joinpath(got, "criticality_smoke.csv")), rd(joinpath(exp, "criticality_smoke.csv"))
tol = Dict("alpha" => 0.1, "beta" => 0.1, "eta_pred" => 0.1, "eta_fit" => 0.05, "dcc" => 0.1, "m" => 0.01,
           "m_pearson" => 0.05, "mi_count" => 0.1, "mi_word" => 0.1)
for (k, v) in es
    gv = parse(Float64, gs[k]); ev = parse(Float64, v)
    if k in ("n_spikes", "n_spikes_total", "n_aval")
        abs(gv - ev) <= 0.02 * ev + 2 || push!(fails, "smoke $k: $gv vs $ev")
    elseif haskey(tol, k)
        (isnan(gv) && isnan(ev)) || abs(gv - ev) <= tol[k] || push!(fails, "smoke $k: $gv vs $ev (tol $(tol[k]))")
    end
end
if isempty(fails)
    println("compare: $got matches $exp")
else
    foreach(f -> println("  ", f), fails); println("compare: $(length(fails)) differences"); exit(1)
end
