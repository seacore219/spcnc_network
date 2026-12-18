# ring_noise_sweep.jl — NEW FILE (not from transponder_benchmarks). Noise sweep of the
# three-transponder ring T0 → T1 → T2 → T0, run for as long as you ask (independent of any Δ scan).
#
# For every noise level p it simulates REALIZATIONS copies of the ring in two conditions,
# all packed into ONE DeviceReservoir (one vectorized simulation, CPU or GPU):
#   kicked — sensor I0 fires once at t0 = 1 ns and starts a pulse circulating: does noise kill it?
#   silent — no kick: does noise ignite activity from silence?
# NOISE=bias (default): the bias currents of every T node fluctuate, Ib1 → Ib1 + ξ1, Ib2 → Ib2 + ξ2
# (bias_noise.jl): band-limited Gaussian, std SIGMA_UA, correlation time BIAS_TAU_PS [1000];
# BIAS_ON [both|ib1|ib2] picks which bias. Independent per node and per bias.
# NOISE=gauss: x_{t+1} = φ(W x_t + I_t + ξ_t), ξ_t ~ N(0, σ² I). Every step every T node
# gets an independent Gaussian gate current ξ of std SIGMA_UA, added to the delayed network input.
# Per-step white noise: its effect depends on DT_PS, so compare σ only at the same dt.
# NOISE=forced: at every timestep, with probability p (per ps, times dt), ONE of T0, T1, T2 — redrawn
# uniformly at random each time — is FORCED to fire (output nTron clicks and emits its pulse,
# whatever its currents or refractory state; reservoir_simulate's `forced` input). Independent
# for every copy. Sensors get none.
#
#     P_PS="0,1e-5,1e-4" REALIZATIONS=20 T_NS=2000 julia -t 4 --project=benchmarks benchmarks/ring_noise_sweep.jl
#
# Environment (defaults in brackets):
#   NOISE [bias|gauss|forced]   SIGMA_UA [bias: 0,0.05,0.1,0.15,0.2,0.25,0.3,0.4; gauss: 0,0.04,…,0.2]
#   P_PS [0,1e-6,3e-6,1e-5,3e-5,1e-4,3e-4,1e-3] forced fires per ps per ring (forced)
#   REALIZATIONS [20]   T_NS [2000]   DT_PS [1]   NOISE_SEED [1]
#   ACTIVE_WINDOW_NS [50]: a gap longer than this between T spikes = silent
#   RING_DELAY_NS [5]   KICK_DELAY_NS [2]   RELAY_IB1 [12]  RELAY_IB2 [23.2]  RELAY_SPLIT [0.6]
#   TARGET_IB1 [12]  TARGET_IB2 [23.2]  (T2; split 0.3 as in the benchmarks)   DEVICE [cpu|gpu]
#   OUT_NAME [ring_noise_sweep]
#
# Writes results/<OUT_NAME>/: per_sigma.csv or per_p.csv (one row per level), activity.csv (fraction of copies
# active in each window, both conditions), survival.csv (kicked copies still alive / silent copies
# ignited, vs time), spikes.csv (every T spike, forced ones marked), meta.toml.

include("common.jl")
using Random: Xoshiro, randn!

envlist(k, default) = haskey(ENV, k) ? parse.(Float64, split(ENV[k], ",")) : default
const NOISE  = get(ENV, "NOISE", "bias")               # "bias" (default), "gauss" or "forced"
NOISE in ("bias", "gauss", "forced") || error("NOISE must be bias, gauss or forced")
const LEVEL  = NOISE == "forced" ? "p_per_ps" : "sigma_uA"
const SIGMAS = NOISE == "bias"  ? envlist("SIGMA_UA", [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4]) :
               NOISE == "gauss" ? envlist("SIGMA_UA", [0.0, 0.04, 0.06, 0.08, 0.09, 0.1, 0.11, 0.12, 0.14, 0.17, 0.2]) :
                                  envlist("P_PS", [0.0, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3])
const BIAS_TAU = envnum("BIAS_TAU_PS", 1000.0)
const BIAS_ON  = get(ENV, "BIAS_ON", "both")           # both | ib1 | ib2
include("bias_noise.jl")
const R      = envint("REALIZATIONS", 20)
const T_NS   = envnum("T_NS", 2000.0)
const DT     = envnum("DT_PS", 1.0)
const WIN    = envnum("ACTIVE_WINDOW_NS", 50.0)
const RING_NS, KICK_NS = envnum("RING_DELAY_NS", 5.0), envnum("KICK_DELAY_NS", 2.0)
const NAME   = get(ENV, "OUT_NAME", "ring_noise_sweep")
const T0_PS  = 1000.0

relay = NTronTransponder(Ib1 = envnum("RELAY_IB1", 12.0), I1_sw = I1_SW, Ib2 = envnum("RELAY_IB2", 23.2),
                         I2_sw = I2_SW, split = envnum("RELAY_SPLIT", 0.6), LT_nH = LOOP_LT_NH, RT = LOOP_RT_OHM)
target = target_cell(envnum("TARGET_IB1", 12.0), envnum("TARGET_IB2", 23.2))
const CELLS = (SENSOR, relay, relay, target)                        # I0, T0, T1, T2 of every copy
const LINES = ((1, 2, KICK_NS), (2, 3, RING_NS), (3, 4, RING_NS), (4, 2, RING_NS))

# copy k ↦ (σ index, condition, realization)
copies = [(si, cond, r) for si in eachindex(SIGMAS) for cond in (:kicked, :silent) for r in 1:R]
K = length(copies); m = 4; N = m * K
nsteps_all = ceil(Int, 1000T_NS / DT)
cells = Vector{NTronTransponder}(undef, N); src, dst, D = Int[], Int[], Float64[]
fc, ft = Int[], Float64[]
rng = Xoshiro(envint("NOISE_SEED", 1))
forced_noise = Set{Tuple{Int,Float64}}()
sig = zeros(Float32, 0)
for (k, (si, cond, _)) in enumerate(copies)
    o = m * (k - 1)
    for j in 1:m
        cells[o + j] = CELLS[j]
    end
    for (a, b, d) in LINES
        push!(src, o + a); push!(dst, o + b); push!(D, 1000d - CELLS[a].t_lead)
    end
    cond === :kicked && (push!(fc, o + 1); push!(ft, T0_PS))
    NOISE != "forced" && (length(sig) < o + m && resize!(sig, o + m); sig[o+1] = 0; sig[o+2:o+4] .= SIGMAS[si])
    pz = SIGMAS[si]                                     # noise events: one per step with prob. p·dt
    if NOISE == "forced" && pz > 0
        n = -1
        while true                                      # geometric gaps between event steps
            n += 1 + floor(Int, log(rand(rng)) / log1p(-min(pz * DT, 1 - 1e-12)))
            n >= nsteps_all && break
            c = o + rand(rng, 2:m); tt = n * DT + 1e-3 # start of that step
            push!(fc, c); push!(ft, tt); push!(forced_noise, (c, tt))
        end
    end
end
minimum(D) >= DT || error("every line delay must exceed 1 ns (t_lead) by ≥ dt")
res = DeviceReservoir(cells, N, src, dst; D = D, G = 1.0, dt = DT)
nsteps = ceil(Int, 1000T_NS / DT)

dev = get(ENV, "DEVICE", "cpu") == "gpu" ? PhasorNetworks.gpu_device() : PhasorNetworks.cpu_device()   # GPU: add LuxCUDA to the environment and `using LuxCUDA` first
@info "ring noise sweep" noise = NOISE levels = SIGMAS noise_events = length(forced_noise) realizations = R copies = K cells = N T_ns = T_NS dt_ps = DT steps = nsteps device = dev
# NOISE = gauss: x_{t+1} = φ(W x_t + I_t + ξ_t), ξ_t ~ N(0, σ² I) i.i.d. per T node and per step,
# added to the gate current that the delayed network inputs (W x_t) sum into.
function gauss_drive(sig, seed)
    rng = Xoshiro(seed + 1); ξ = zeros(Float32, length(sig))
    return t -> (randn!(rng, ξ); ξ .* sig)
end
drive = NOISE == "gauss" ? gauss_drive(sig, envint("NOISE_SEED", 1)) : nothing
t_wall = @elapsed out = NOISE == "bias" ?
    reservoir_simulate_bias_noise(res, nsteps; sigma1 = BIAS_ON == "ib2" ? 0 .* sig : sig,
                                  sigma2 = BIAS_ON == "ib1" ? 0 .* sig : sig, tau_ps = BIAS_TAU,
                                  seed = envint("NOISE_SEED", 1), forced = (fc, ft), device = dev) :
    reservoir_simulate(res, nsteps; drive = drive, forced = (fc, ft), device = dev)
@info @sprintf("simulated %d copies × %.0f ns in %.1f s", K, T_NS, t_wall)

# ---- analysis ----------------------------------------------------------------
# forced noise events by cell, to mark which spikes they caused
fbycell = Dict{Int, Vector{Float64}}()
for (c, tt) in forced_noise; push!(get!(fbycell, c, Float64[]), tt); end
Tspk = [Float64[] for _ in 1:K]                              # every T spike of each copy (ns)
rows_spk = Any[]
for (i, t) in zip(out.spike_index, out.spike_time)
    q, rr = divrem(Int(i) - 1, m); k, j = q + 1, rr + 1
    j == 1 && continue                                       # sensor
    push!(Tspk[k], t / 1000)
    isf = any(x -> abs(x - t) < 0.01, get(fbycell, Int(i), Float64[]))
    push!(rows_spk, (SIGMAS[copies[k][1]], String(copies[k][2]), copies[k][3], ("T0", "T1", "T2")[j-1], t / 1000, isf))
end
foreach(sort!, Tspk)
# activity segments: runs of spikes with no gap longer than WIN
function segments(ts)
    isempty(ts) && return Tuple{Float64,Float64}[]
    seg = [(ts[1], ts[1])]
    for t in ts[2:end]
        t - seg[end][2] > WIN ? push!(seg, (t, t)) : (seg[end] = (seg[end][1], t))
    end
    return seg
end
active_at(ts, t) = any(s -> t <= s < t + WIN, ts)          # a spike in [t, t + WIN)
alive_end(ts) = !isempty(ts) && ts[end] > T_NS - WIN
med(v) = isempty(v) ? NaN : (s = sort(v); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)
ring_rate = 1 / (3 * RING_NS)                                # rough: one spike per cell per lap

per = Any[]; act = Any[]; surv = Any[]
tgrid = collect(0.0:WIN:T_NS - WIN)
for (si, σ) in enumerate(SIGMAS)
    kk = [k for k in 1:K if copies[k][1] == si && copies[k][2] === :kicked]
    ks = [k for k in 1:K if copies[k][1] == si && copies[k][2] === :silent]
    # kicked: death = end of the first activity segment, if it ends before the run does
    death = Float64[]; alive_T = 0.0; ndie = 0
    for k in kk
        sg = segments(Tspk[k])
        if isempty(sg) ; push!(death, 0.0); ndie += 1; continue; end
        e = sg[1][2]
        if e > T_NS - WIN; push!(death, Inf); alive_T += T_NS
        else push!(death, e); alive_T += e; ndie += 1 end
    end
    # silent: ignition = first T spike; "took off" = that activity lasted ≥ 3 laps (≥ 9 spikes)
    ign = Float64[]; silent_T = 0.0; nign = 0; took = 0
    for k in ks
        ts = Tspk[k]
        if isempty(ts); push!(ign, Inf); silent_T += T_NS
        else
            push!(ign, ts[1]); silent_T += ts[1]; nign += 1
            sg = segments(ts); took += count(s -> count(t -> s[1] <= t <= s[2], ts) >= 9, sg) > 0
        end
    end
    # spikes per T cell per ns while active (kicked copies), vs the clean ring's one per lap
    nact = sum(k -> isempty(Tspk[k]) ? 0.0 : sum(s -> s[2] - s[1] + 3RING_NS, segments(Tspk[k])), kk)
    nspk = sum(k -> length(Tspk[k]), kk)
    rate_rel = nact > 0 ? (nspk / 3 / nact) / ring_rate : NaN
    # lap period: T0→T0 interval (T0 = cell 2) inside segments of kicked copies
    per0 = Float64[]
    for k in kk
        o = m * (k - 1); t0s = sort([t / 1000 for (i, t) in zip(out.spike_index, out.spike_time) if i == o + 2])
        append!(per0, filter(<(WIN), diff(t0s)))
    end
    pm = med(per0); pcv = isempty(per0) ? NaN : sqrt(sum(abs2, per0 .- sum(per0) / length(per0)) / length(per0)) / (sum(per0) / length(per0))
    push!(per, (σ, length(kk), count(isinf, death) / length(kk), med(filter(isfinite, death)),
                alive_T > 0 ? 1000ndie / alive_T : NaN,
                nign / length(ks), took / length(ks), count(k -> alive_end(Tspk[k]), ks) / length(ks), med(filter(isfinite, ign)),
                silent_T > 0 ? 1000nign / silent_T : NaN, rate_rel, pm, pcv))
    for t in tgrid
        push!(act, (σ, t, count(k -> active_at(Tspk[k], t), kk) / length(kk), count(k -> active_at(Tspk[k], t), ks) / length(ks)))
        push!(surv, (σ, t, count(>(t), death) / length(kk), count(<=(t), ign) / length(ks)))
    end
end

dir = outdir(NAME)
write_csv(joinpath(dir, NOISE == "forced" ? "per_p.csv" : "per_sigma.csv"),
          [LEVEL, "realizations", "kicked_alive_at_end", "kicked_median_death_ns", "death_rate_per_us",
           "silent_ignited", "silent_took_off", "silent_active_at_end", "silent_median_ignition_ns", "ignition_rate_per_us",
           "spike_rate_vs_clean_ring", "lap_period_median_ns", "lap_period_cv"], per)
write_csv(joinpath(dir, "activity.csv"), [LEVEL, "t_ns", "frac_active_kicked", "frac_active_silent"], act)
write_csv(joinpath(dir, "survival.csv"), [LEVEL, "t_ns", "kicked_still_alive", "silent_ignited_by_t"], surv)
write_csv(joinpath(dir, "spikes.csv"), [LEVEL, "condition", "realization", "cell", "t_ns", "forced_by_noise"], rows_spk)
write_meta(dir, Dict(
    "benchmark" => NAME,
    "description" => (NOISE == "gauss" ? "Gaussian input-noise" : "Forced-firing noise") * " sweep of the 3-transponder ring: kicked copies (does noise kill it?) and silent copies (does noise start it?).",
    LEVEL => SIGMAS, "noise_events" => length(forced_noise), "realizations" => R, "T_ns" => T_NS, "dt_ps" => DT, "wall_s" => t_wall,
    "noise" => Dict("kind" => NOISE == "bias" ?
        "bias-current noise (bias_noise.jl): Ib1 -> Ib1 + xi1, Ib2 -> Ib2 + xi2 on every T node, band-limited Gaussian (OU), std sigma, correlation time tau_ps; on = " * BIAS_ON :
        NOISE == "gauss" ?
        "x_{t+1} = phi(W x_t + I_t + xi_t), xi_t ~ N(0, sigma^2 I): i.i.d. Gaussian gate current on every T node, every step (white, per-step; depends on dt)" :
        "forced firing: each timestep, with probability p*dt, one of T0/T1/T2 (uniform) is forced to fire", "seed" => envint("NOISE_SEED", 1), "tau_ps" => BIAS_TAU),
    "active_window_ns" => WIN,
    "lines_ns" => Dict("I0->T0" => KICK_NS, "T0->T1" => RING_NS, "T1->T2" => RING_NS, "T2->T0" => RING_NS),
    "relay" => cell_params(relay), "target" => cell_params(target), "sensor" => cell_params(SENSOR),
    "definitions" => Dict(
        "death" => "kicked copy: end of its first run of T spikes with no gap > active_window_ns, if that is before T - window",
        "ignition" => "silent copy: its first T spike",
        "took_off" => "silent copy: some run of T spikes (gaps <= window) with >= 9 spikes, i.e. about 3 laps",
        "rates" => "events per microsecond of exposure (alive time for deaths, silent time for ignitions)",
        "spike_rate_vs_clean_ring" => "T spikes per cell per ns while active (forced ones included), over one per lap (1/(3*ring delay)); >1 = extra spikes"),
    "provenance" => provenance()))
@info "wrote $dir"
