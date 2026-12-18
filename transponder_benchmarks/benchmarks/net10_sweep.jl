# net10_sweep.jl — NEW FILE. Long sweep of net10.jl over delay ranges × Ib1, in one Julia process
# (compiled once), resumable, with a running summary.
#
#     julia -t auto --project=benchmarks benchmarks/net10_sweep.jl
#
# Each grid point runs benchmarks/net10.jl unchanged (in a fresh module) with D_MIN_NS, D_MAX_NS, IB1
# set, into results/<SWEEP_NAME>/d<min>-<max>_ib1_<ib1>/ (so each point also has its own report:
# uv run --python 3.12 report/make_net10_report.py results/<SWEEP_NAME>/<point> public_<point>).
# A point whose per_sigma.csv already exists is skipped: stop with Ctrl-C and rerun the same command
# to continue. After every point, results/<SWEEP_NAME>/sweep.csv gathers all per_sigma rows with
# d_min_ns, d_max_ns, ib1_uA columns in front. Report of the whole sweep:
#     uv run --python 3.12 report/make_net10_sweep_report.py results/<SWEEP_NAME> public_<SWEEP_NAME>
#
# Environment (defaults in brackets):
#   SWEEP_NAME [net10_sweep]
#   SWEEP_D    ["4-10,8-20,12-30,16-40,8-40"]   delay ranges min-max, ns
#   SWEEP_IB1  [11.55,11.575,...,11.9]          Ib1 values, µA
#   MAX_HOURS  [5.5]  time budget: a point is started only if it should end within the budget (by the
#              slowest point so far, +10%), so the sweep stops cleanly, never mid-point; rerun to continue.
# Points run coarse to fine (every 4th Ib1 for all delay ranges first, then the ones between), so a sweep
# stopped by the budget still covers the whole grid evenly.
# and, passed to net10.jl, with these sweep defaults: OUT_DEGREE [9] RHO [1] SIGMA_UA [0.5,0.6,0.7,0.8,1.0]
# REALIZATIONS [10] T_NS [5000] TRACE_NS [100]; anything else net10.jl reads (IB2, BIN_NS, D2_ORDER, …).

using Printf, Dates

for (k, v) in ("OUT_DEGREE" => "9", "RHO" => "1", "SIGMA_UA" => "0.5,0.6,0.7,0.8,1.0",
               "REALIZATIONS" => "10", "T_NS" => "5000", "TRACE_NS" => "100")
    haskey(ENV, k) || (ENV[k] = v)
end
const SNAME = get(ENV, "SWEEP_NAME", "net10_sweep")
const DR = [Tuple(parse.(Float64, split(strip(p), "-"))) for p in split(get(ENV, "SWEEP_D", "4-10,8-20,12-30,16-40,8-40"), ",")]
const IBS = haskey(ENV, "SWEEP_IB1") ? parse.(Float64, split(ENV["SWEEP_IB1"], ",")) : collect(11.55:0.025:11.9)
const ROOT = abspath(get(ENV, "BENCH_RESULTS", joinpath(@__DIR__, "..", "results")))
const SDIR = joinpath(ROOT, SNAME); mkpath(SDIR)
fmt(x) = replace(@sprintf("%g", x), "." => "p")
pointname(dmin, dmax, ib) = "d$(fmt(dmin))-$(fmt(dmax))_ib1_$(fmt(ib))"
level(j) = j % 4 == 1 ? 0 : j % 2 == 1 ? 1 : 2            # coarse to fine over Ib1 (j counts from 1)
grid = [(dmin, dmax, IBS[j]) for l in 0:2 for (dmin, dmax) in DR for j in eachindex(IBS) if level(j) == l]
const BUDGET_S = 3600 * parse(Float64, get(ENV, "MAX_HOURS", "5.5"))
slowest = 0.0

function gather()
    header = nothing; lines = String[]
    for (dmin, dmax, ib) in grid
        f = joinpath(SDIR, pointname(dmin, dmax, ib), "per_sigma.csv")
        isfile(f) || continue
        ls = readlines(f)
        header === nothing && (header = "d_min_ns,d_max_ns,ib1_uA," * ls[1])
        append!(lines, ["$dmin,$dmax,$ib," * l for l in ls[2:end]])
    end
    header === nothing && return
    open(io -> (println(io, header); foreach(l -> println(io, l), lines)), joinpath(SDIR, "sweep.csv"), "w")
end

@info "net10 sweep" budget_h = BUDGET_S / 3600 points = length(grid) delay_ranges = DR ib1 = IBS sigmas = ENV["SIGMA_UA"] realizations = ENV["REALIZATIONS"] T_ns = ENV["T_NS"] threads = Threads.nthreads() out = SDIR
t0 = time(); ndone = 0
for (n, (dmin, dmax, ib)) in enumerate(grid)
    name = pointname(dmin, dmax, ib)
    if isfile(joinpath(SDIR, name, "per_sigma.csv"))
        @info "[$n/$(length(grid))] $name already done, skipped"; continue
    end
    if time() - t0 + 1.1 * slowest > BUDGET_S
        @warn @sprintf("time budget MAX_HOURS reached after %.2f h: stopping before %s. Rerun the same command to continue.", (time() - t0) / 3600, name)
        break
    end
    ENV["D_MIN_NS"] = string(dmin); ENV["D_MAX_NS"] = string(dmax); ENV["IB1"] = string(ib)
    ENV["OUT_NAME"] = joinpath(SNAME, name)
    ts = time()
    m = Module(Symbol("point_", n))
    Core.eval(m, :(include(p) = Base.include($m, p)))
    Base.include(m, joinpath(@__DIR__, "net10.jl"))
    global ndone += 1
    global slowest = max(slowest, time() - ts)
    gather()
    left = count(p -> !isfile(joinpath(SDIR, pointname(p...), "per_sigma.csv")), grid)
    eta = min((time() - t0) / ndone * left, max(0, BUDGET_S - (time() - t0)))
    @info @sprintf("[%d/%d] %s done in %.0f s; %d left, about %.1f h to go (finish ≈ %s)", n, length(grid), name,
                   time() - ts, left, eta / 3600, Dates.format(now() + Second(round(Int, eta)), "HH:MM"))
end
gather()
@info "sweep ended" summary = joinpath(SDIR, "sweep.csv")
