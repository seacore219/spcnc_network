# common.jl — shared machinery for the single-transponder benchmarks.
#
# Every benchmark trial is the same three-cell circuit, as in transponder_model's toy
# network (src/tests/toy_example.py):
#
#     sensor I0 ──line D──┐
#                         ├──▶ T0 (target transponder, input-nTron gate)
#     sensor I1 ──line D──┘
#
# Sensors are forced to fire (detector-driven) at t0 and t0 + Δ. Each sensor's output
# pulse (amplitude Ib2·split, shape σ·exp, half-rise t_lead after the click) reaches
# the target's gate D later, so pulse k's half-rise at the target is at
# t_fire + t_lead + D. Δ = Inf means sensor I1 never fires (single-pulse control).
#
# Node labels: inputs (sensors) I0, I1, …; transponders T0, T1, … in signal order (relays
# first, the target last); output transponders, when added, O0, O1, ….
#
# All trials of a run are packed into ONE DeviceReservoir of 3K cells with no links
# between trials, so a whole scan is a single vectorized rollout.
#
# Units are PhasorNetworks' device system: ps, µA, pH, Ω.

using PhasorNetworks, Printf, Random, Statistics, Dates, TOML, Pkg, LibGit2

const RESULTS_ROOT = abspath(get(ENV, "BENCH_RESULTS", joinpath(@__DIR__, "..", "results")))

"""Benchmark profile: `quick` (CI default, minutes) or `full` (fine scans)."""
profile() = lowercase(get(ENV, "BENCH_PROFILE", "quick"))

"""`envnum("X", default)` — numeric override from the environment."""
envnum(k, default) = haskey(ENV, k) ? parse(Float64, ENV[k]) : Float64(default)
envint(k, default) = haskey(ENV, k) ? parse(Int, ENV[k]) : Int(default)

# ---- circuit defaults -------------------------------------------------------
# Switching currents, split and loop parameters are toy_example.py's CI values
# (I1_sw = 13.5 µA, I2_sw = 24 µA, split = 0.3). The sensor only sets the input pulse:
# amplitude Ib2·split, which peaks at ≈ 0.56 of that at the target gate (measured in CI).
#
# SENSOR_SPLIT defaults to 0.6 (reservoir_scaleup's value), giving a ≈ 7.7 µA gate peak.
# With the toy's 0.3 (≈ 3.9 µA) a second pulse cannot re-click the input nTron within
# 15 ns: after a click i_nw collapses to ~0 and recovers with τ ≈ (Lnw + Ls1)/Rs1 ≈ 7.5 ns.

const I1_SW = 12.5
const I2_SW = 24.0
const SPLIT = 0.3
const SENSOR = NTronTransponder(Ib1 = 12, I1_sw = I1_SW, Ib2 = 23, I2_sw = I2_SW,
                                split = envnum("SENSOR_SPLIT", 0.6))

# Storage loop of the transponders under test (targets and relays; not the sensors, which only
# shape the input pulse): inductance LT (nH) and resistance RT (Ω), leak τ ≈ LT/RT.
# The defaults are NTronTransponder's; every benchmark takes `loop_LT_nH` / `loop_RT` arguments,
# overridable from the environment as LOOP_LT_NH / LOOP_RT_OHM.
const LOOP_LT_NH = 150.0
const LOOP_RT_OHM = 2.0

target_cell(Ib1, Ib2; LT_nH = LOOP_LT_NH, RT = LOOP_RT_OHM) =
    NTronTransponder(Ib1 = Ib1, I1_sw = I1_SW, Ib2 = Ib2, I2_sw = I2_SW, split = SPLIT, LT_nH = LT_nH, RT = RT)

cell_params(c::NTronTransponder) = Dict{String, Any}(k => (r6 = x -> round(Float64(x); sigdigits = 6); v isa AbstractArray ? r6.(v) : r6(v)) for (k, v) in (
    "Ib1_uA" => c.Ib1, "I1_sw_uA" => c.I1_sw, "Ib2_uA" => c.Ib2, "I2_sw_uA" => c.I2_sw,
    "split" => c.split, "Ls1_nH" => c.Ls1 / 1000, "Rs1_ohm" => c.Rs1, "LT_nH" => c.LT / 1000,
    "RT_ohm" => c.RT, "Lnw_nH" => c.Lnw / 1000, "Rnorm_ohm" => c.Rnorm, "t_ref_ns" => c.t_ref / 1000,
    "in_pulse_ns" => [c.rise_in, c.hold_in, c.fall_in] ./ 1000,
    "out_pulse_ns" => [c.rise_out, c.hold_out, c.fall_out] ./ 1000,
    "tau_out_ns" => c.tau_out / 1000, "mu_out_ns" => c.mu_out / 1000, "t_lead_ns" => c.t_lead / 1000,
    "loop_tau_ns" => loop_time_constant(c) / 1000))

# ---- running a batch of trials --------------------------------------------

"""
    run_trials(targets, Δ_ps; t0_ps, line_ps, dt, t_end_ps, probe_every, sensor = SENSOR, relay = nothing,
               crossfeed = false, adjacency_ns = nothing, probe_relays = Int[])

Simulate `length(targets)` independent trials. Trial `k` has target cell `targets[k]`
and sensor pulses at `t0_ps` and `t0_ps + Δ_ps[k]` (`Inf` → one pulse only).

With `relay` (one cell, a `(T0, T1)` relay pair, or one of either per trial) each
sensor instead drives its own relay transponder, and the two relays drive the target
(feed-forward 2 → 1 chain):

    sensor I0 → relay T0 ─┐
                          ├→ target T2
    sensor I1 → relay T1 ─┘

With `crossfeed = true` both sensors drive both relays (I0 → T0 and T1, I1 → T0 and T1),
so each relay sees both pulses.

Every line has the same `line_ps`: a pulse's half-rise reaches the next gate `line_ps`
after the emitting cell clicks.

With `adjacency_ns`, an explicit `m × m` delay matrix (m = 3 cells per trial without relays:
I0, I1, T0 (target); m = 5 with relays: I0, I1, T0, T1 (relays), T2 (target)) replaces `line_ps` and
`crossfeed`. `adjacency_ns[i, j]` > 0 is a line from cell i to cell j whose pulse half-rise
reaches j's gate `adjacency_ns[i, j]` ns after i clicks; 0 means no line. Every trial gets
the same matrix. `arrival_ps` then still assumes `line_ps`: read arrivals off the matrix.

Returns `(trials, probe_t, probes, arrival_ps)` where `trials[k]` holds the target's
input-nTron clicks `t_in`, output spikes `t_out` (ps), peak loop current and (with
relays) each relay's spike times `t_relay = (r1, r2)`; `probes` are state traces every
`probe_every` steps. Rows `1:K` of each `probes` matrix are the targets. For the trials
listed in `probe_relays`, the relays are probed too: `relay_rows[k] = (row_r1, row_r2)`.
`network` describes trial 1's circuit as simulated (see `write_network`).
"""
function run_trials(targets::AbstractVector{NTronTransponder}, Δ_ps::AbstractVector{<:Real};
                    t0_ps = 1000.0, line_ps = 2000.0, dt = 1.0, t_end_ps, probe_every::Integer,
                    sensor::NTronTransponder = SENSOR, relay = nothing, crossfeed::Bool = false,
                    adjacency_ns::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
                    probe_relays::AbstractVector{<:Integer} = Int[])
    K = length(targets)
    length(Δ_ps) == K || throw(DimensionMismatch("one Δ per target"))
    pair(r::NTronTransponder) = (r, r)
    pair(r::Tuple{NTronTransponder, NTronTransponder}) = r
    relays = relay === nothing ? nothing :                # one (relay 1, relay 2) pair per trial
             relay isa Union{NTronTransponder, Tuple} ? fill(pair(relay), K) : pair.(collect(relay))
    relays === nothing || length(relays) == K || throw(DimensionMismatch("one relay per target"))
    crossfeed && relays === nothing && throw(ArgumentError("crossfeed needs relays"))
    # input clicks are read off age_in resets between probe samples; the input nTron
    # cannot click twice within its refractory period, so samples must be closer than that
    probe_every * dt < minimum(c.t_ref for c in targets) ||
        throw(ArgumentError("probe interval $(probe_every * dt) ps must be < t_ref"))
    m = relays === nothing ? 3 : 5                       # cells per trial; the target is last
    if adjacency_ns !== nothing
        size(adjacency_ns) == (m, m) || throw(DimensionMismatch("adjacency_ns must be $m × $m (I0, I1, …, target)"))
        crossfeed && throw(ArgumentError("give the topology either by crossfeed or by adjacency_ns, not both"))
        all(>=(0), adjacency_ns) || throw(ArgumentError("adjacency_ns entries must be ≥ 0 (0 = no line)"))
    end
    N = m * K
    cells = Vector{NTronTransponder}(undef, N)
    src, dst = Int[], Int[]
    Dl = Float64[]                                       # per-link transport delay (adjacency_ns only)
    fc, ft = Int[], Float64[]
    for k in 1:K
        o = m * (k - 1)
        a, b, x = o + 1, o + 2, o + m
        cells[a] = sensor; cells[b] = sensor; cells[x] = targets[k]
        if adjacency_ns !== nothing
            relays === nothing || ((cells[o + 3], cells[o + 4]) = relays[k])
            for i in 1:m, j in 1:m
                adjacency_ns[i, j] > 0 || continue
                push!(src, o + i); push!(dst, o + j)
                # the matrix gives click → half-rise at the gate; the line itself adds the rest
                push!(Dl, 1000 * adjacency_ns[i, j] - cells[o + i].t_lead)
            end
        elseif relays === nothing
            append!(src, (a, b)); append!(dst, (x, x))
        else
            r1, r2 = o + 3, o + 4
            cells[r1], cells[r2] = relays[k]
            if crossfeed
                append!(src, (a, b, a, b, r1, r2)); append!(dst, (r1, r1, r2, r2, x, x))
            else
                append!(src, (a, b, r1, r2)); append!(dst, (r1, r2, x, x))
            end
        end
        push!(fc, a); push!(ft, t0_ps)
        isfinite(Δ_ps[k]) && (push!(fc, b); push!(ft, t0_ps + Δ_ps[k]))
    end
    if adjacency_ns === nothing
        # cells that drive a line
        emitters = relays === nothing ? [sensor] : vcat(sensor, first.(relays), last.(relays))
        leads = unique(c.t_lead for c in emitters)
        length(leads) == 1 || throw(ArgumentError("sensor and relay cells must share t_lead"))
        D = line_ps - leads[1]                  # so half-rise arrives at click + line_ps
        D >= dt || throw(ArgumentError("line_ps must exceed t_lead by ≥ dt"))
        Dv = fill(D, length(src))
    else
        Dv = Dl
        isempty(Dv) || minimum(Dv) >= dt ||
            throw(ArgumentError("every adjacency_ns entry must exceed its emitter's t_lead by ≥ dt"))
    end
    network = trial_network(cells, src, dst, Dv, m, t0_ps)
    res = DeviceReservoir(cells, N, src, dst; D = Dv, G = 1.0, dt = dt)
    nsteps = ceil(Int, t_end_ps / dt)
    tg = collect(m:m:N)
    isempty(probe_relays) || relays !== nothing || throw(ArgumentError("probe_relays needs relays"))
    nr = length(probe_relays)
    relay_rows = Dict(k => (K + i, K + nr + i) for (i, k) in enumerate(probe_relays))
    probe = vcat(tg, [tg[k] - 2 for k in probe_relays], [tg[k] - 1 for k in probe_relays])
    out = reservoir_simulate(res, nsteps; forced = (fc, ft), probe = probe, probe_every = probe_every)

    A = out.probes.age_in
    iloop = out.probes.iloop
    pt = out.probe_t
    spikes_of(i) = Float64.(out.spike_time[out.spike_index .== i])
    trials = map(1:K) do k
        t_in = Float64[]
        prev = 1f9
        for j in axes(A, 2)
            A[k, j] < prev && push!(t_in, pt[j] - A[k, j])
            prev = A[k, j]
        end
        t_relay = relays === nothing ? nothing : (spikes_of(tg[k] - 2), spikes_of(tg[k] - 1))
        (; t_in, t_out = spikes_of(tg[k]), iloop_peak = Float64(maximum(@view iloop[k, :])), t_relay)
    end
    arrival_ps = (t0_ps + line_ps, t0_ps + line_ps)      # sensor pulses at the first gate; + Δ for the second
    return (; trials, probe_t = pt, probes = out.probes, relay_rows, arrival_ps, network)
end

# trial 1's cells (indices 1:m) and the lines between them, as written to network.toml
function trial_network(cells, src, dst, Dv, m, t0_ps)
    ids = m == 3 ? ["I0", "I1", "T0"] : ["I0", "I1", "T0", "T1", "T2"]
    roles = m == 3 ? ["sensor", "sensor", "target"] : ["sensor", "sensor", "relay", "relay", "target"]
    stimulus = Dict(1 => "forced to fire at t0 = $(t0_ps / 1000) ns", 2 => "forced to fire at t0 + Δ")
    nodes = [Dict("id" => ids[i], "role" => roles[i], "stimulus" => get(stimulus, i, ""),
                  "cell" => cell_params(cells[i])) for i in 1:m]
    # a line's delay: the emitter clicks, its output pulse's half-rise reaches the receiving
    # gate (t_lead of the emitter's pulse shape) + D (the reservoir's transport delay) later
    edges = [Dict("from" => ids[a], "to" => ids[b], "delay_ns" => round(Float64(cells[a].t_lead + D) / 1000; sigdigits = 6),
                  "transport_delay_ns" => round(Float64(D) / 1000; sigdigits = 6))
             for (a, b, D) in zip(src, dst, Dv) if a <= m]
    Dict("nodes" => nodes, "edges" => edges,
         "delay_definition" => "emitter click to the pulse's half-rise at the receiving gate")
end

"""
    write_network(dir, network)

Write a trial's circuit (`run_trials(...).network`) to `dir/network.toml`: `[[nodes]]` with
id, role, stimulus and cell parameters, and `[[edges]]` with from, to and `delay_ns`. The
report draws it with `networkPlot`.
"""
write_network(dir, network::Dict) =
    open(io -> TOML.print(io, network; sorted = true), joinpath(dir, "network.toml"), "w")

# ---- output helpers ---------------------------------------------------------

function outdir(name)
    d = joinpath(RESULTS_ROOT, name)
    mkpath(d)
    return d
end

"""Write rows (vectors of values) as CSV; vectors inside a cell become `;`-joined."""
function write_csv(path, header::Vector{String}, rows)
    cellstr(x::AbstractVector) = join((cellstr(v) for v in x), ";")
    cellstr(x::AbstractFloat) = isfinite(x) ? @sprintf("%.6g", x) : (isnan(x) ? "" : (x > 0 ? "inf" : "-inf"))
    cellstr(x) = string(x)
    open(path, "w") do io
        println(io, join(header, ","))
        for r in rows
            println(io, join((cellstr(v) for v in r), ","))
        end
    end
    return path
end

"""Provenance of a run: PhasorNetworks revision, Julia, host, time, CI job."""
function provenance()
    p = Dict{String, Any}(
        "julia" => string(VERSION), "arch" => string(Sys.ARCH), "threads" => Threads.nthreads(),
        "utc" => Dates.format(now(UTC), "yyyy-mm-ddTHH:MM:SSZ"), "profile" => profile())
    for (k, v) in (("ci_pipeline", "CI_PIPELINE_ID"), ("ci_job", "CI_JOB_ID"),
                   ("commit", "CI_COMMIT_SHA"), ("runner", "CI_RUNNER_DESCRIPTION"))
        haskey(ENV, v) && (p[k] = ENV[v])
    end
    for (uuid, info) in Pkg.dependencies()
        info.name == "PhasorNetworks" || continue
        pn = Dict{String, Any}("version" => string(info.version))
        info.tree_hash === nothing || (pn["tree_hash"] = info.tree_hash)
        info.git_revision === nothing || (pn["git_revision"] = info.git_revision)
        info.git_source === nothing || (pn["git_source"] = info.git_source)
        if info.is_tracking_path
            pn["path"] = info.source
            try
                repo = LibGit2.GitRepo(info.source)
                pn["commit"] = string(LibGit2.head_oid(repo))
                pn["branch"] = LibGit2.headname(repo)
                pn["dirty"] = LibGit2.isdirty(repo)
            catch
            end
        end
        p["PhasorNetworks"] = pn
    end
    return p
end

function write_meta(dir, meta::Dict)
    open(io -> TOML.print(io, meta; sorted = true), joinpath(dir, "meta.toml"), "w")
end

ns(x) = x / 1000
