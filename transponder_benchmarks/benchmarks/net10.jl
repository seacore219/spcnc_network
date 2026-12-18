# net10.jl — NEW FILE (not from transponder_benchmarks). A network of N_NODES (default 10)
# identical nTron transponders on an arbitrary weighted, delayed graph, with bias-current noise,
# no sensors and (by default) NO initial pulse: any activity is started by the noise.
#
#     SIGMA_UA="0,0.3,0.5" REALIZATIONS=10 T_NS=1000 julia -t 4 --project=benchmarks benchmarks/net10.jl
#
# THE NETWORK is two N×N matrices, row = from, column = to:
#   W  gain of each line (fraction of the sender's output current that reaches the receiver's
#      input gate; 0 = no line). This is DeviceReservoir's per-link G:
#          I_in[i](t) = Σ_j W[j, i] · out_j(t − D[j, i])     (device_reservoir.jl:9)
#   D  delay of each line, ns (sender's click → pulse half-rise at the receiver's gate; > 1 ns)
# Give them as CSV files (W_CSV, D_CSV: N rows of N comma-separated numbers), or let the script
# draw a random graph: every node sends OUT_DEGREE lines to distinct other nodes, delays uniform in
# [D_MIN_NS, D_MAX_NS], all gains W_GAIN. The matrices used are written to results/<name>/W.csv
# and D.csv, with the eigenvalues of the connectivity matrix (meta.toml: spectral_radius).
# Scale W (W_SCALE multiplies every gain), or set RHO to rescale W so its largest |eigenvalue| is RHO.
# All-to-all without self-connections: OUT_DEGREE = N_NODES − 1 (with W_GAIN = 1/(N−1), or RHO = 1).
#
# NOISE (bias_noise.jl): Ib1 → Ib1 + ξ1 (and/or Ib2 → Ib2 + ξ2, BIAS_ON = ib1 | ib2 | both),
# band-limited Gaussian with std σ (SIGMA_UA list, swept) and correlation time BIAS_TAU_PS.
# Independent per node, per bias and per realization.
#
# Environment (defaults in brackets):
#   N_NODES [10]  SIGMA_UA [0,0.2,0.3,0.5,0.8]  REALIZATIONS [10]  T_NS [1000]  DT_PS [5]
#   BIAS_ON [ib1]  BIAS_TAU_PS [1000]  NOISE_SEED [1]  GRAPH_SEED [1]
#   W_CSV, D_CSV [random graph]  OUT_DEGREE [3]  D_MIN_NS [2]  D_MAX_NS [8]  W_GAIN [1]  W_SCALE [1]  RHO [unset]
#   IB1 [12]  IB2 [23.2]  SPLIT [0.6]  (all nodes; I1_sw = 12.5, I2_sw = 24 µA as in the benchmarks)
#   KICK [0]: 1 forces node 1 to fire once at 1 ns in every copy (off: noise starts everything)
#   ACTIVE_WINDOW_NS [50]  TRACE_SIGMA [last level]  TRACE_NS [300]  OUT_NAME [net10]
#
# Branching ratio and avalanches: see "causal attribution" below (CAUSE_PRE_NS [1], CAUSE_POST_NS [3]).
# Susceptibility χ = N·Var(ρ), χ_norm = N·Var(ρ)/⟨ρ⟩ and d2 (AR order D2_ORDER [10]) of the population
# activity ρ in bins of BIN_NS [2]: see criticality.jl. Per realization, then mean (and sd) over realizations.
# Writes results/<OUT_NAME>/: per_sigma.csv, avalanches.csv, activity.csv, spikes.csv, W.csv, D.csv,
# network.toml, traces.csv (one realization, the TRACE_SIGMA level, first TRACE_NS), meta.toml.
# Report: uv run --python 3.12 report/make_net10_report.py results/net10 public_net10

include("common.jl")
include("bias_noise.jl")
include("criticality.jl")
using LinearAlgebra: eigvals
using Random: Xoshiro, randperm

envlist(k, default) = haskey(ENV, k) ? parse.(Float64, split(ENV[k], ",")) : default
readmat(path) = (rows = [parse.(Float64, split(strip(l), ",")) for l in eachline(path) if !isempty(strip(l))];
                 permutedims(reduce(hcat, rows)))
const NN     = envint("N_NODES", 10)
const SIGMAS = envlist("SIGMA_UA", [0.0, 0.2, 0.3, 0.5, 0.8])
const R      = envint("REALIZATIONS", 10)
const T_NS   = envnum("T_NS", 1000.0)
const DT     = envnum("DT_PS", 5.0)
const WIN    = envnum("ACTIVE_WINDOW_NS", 50.0)
const KICK   = envint("KICK", 0) == 1
const NAME   = get(ENV, "OUT_NAME", "net10")
const BIAS_ON = get(ENV, "BIAS_ON", "ib1")
BIAS_ON in ("ib1", "ib2", "both") || error("BIAS_ON must be ib1, ib2 or both")

# ---- network ----------------------------------------------------------------------------
grng = Xoshiro(envint("GRAPH_SEED", 1))
if haskey(ENV, "W_CSV")
    W = readmat(ENV["W_CSV"]); Dm = readmat(get(ENV, "D_CSV", "") == "" ? error("W_CSV needs D_CSV") : ENV["D_CSV"])
    size(W) == (NN, NN) == size(Dm) || error("W and D must be $(NN)×$(NN) (set N_NODES)")
else
    W = zeros(NN, NN); Dm = zeros(NN, NN)
    kout = envint("OUT_DEGREE", 3); kout < NN || error("OUT_DEGREE must be < N_NODES")
    for i in 1:NN
        tg = filter(!=(i), randperm(grng, NN))[1:kout]
        for j in tg
            W[i, j] = envnum("W_GAIN", 1.0)
            Dm[i, j] = envnum("D_MIN_NS", 2.0) + rand(grng) * (envnum("D_MAX_NS", 8.0) - envnum("D_MIN_NS", 2.0))
        end
    end
    Dm .= round.(Dm; digits = 3)
end
W .*= envnum("W_SCALE", 1.0)
if haskey(ENV, "RHO")                                  # rescale W so its largest |eigenvalue| is RHO
    r0 = maximum(abs, eigvals(permutedims(W)))
    r0 > 0 || error("W has spectral radius 0; cannot rescale")
    W .*= envnum("RHO", 1.0) / r0
end
all((W .> 0) .== (Dm .> 0)) || error("every line needs both a gain (W > 0) and a delay (D > 0), and vice versa")
ev = eigvals(permutedims(W))          # connectivity as receiver × sender
rho = maximum(abs, ev)

cell = NTronTransponder(Ib1 = envnum("IB1", 12.0), I1_sw = I1_SW, Ib2 = envnum("IB2", 23.2), I2_sw = I2_SW,
                        split = envnum("SPLIT", 0.6), LT_nH = LOOP_LT_NH, RT = LOOP_RT_OHM)
links = [(i, j) for i in 1:NN for j in 1:NN if W[i, j] > 0]
minimum(Dm[i, j] for (i, j) in links; init = Inf) * 1000 - cell.t_lead >= DT ||
    error("every delay must exceed $(cell.t_lead / 1000) ns (the pulse lead) by ≥ dt")

# ---- batch: one copy per (level, realization) ----------------------------------------------
copies = [(si, r) for si in eachindex(SIGMAS) for r in 1:R]
K = length(copies); N = NN * K
src, dst, Dl, Gl = Int[], Int[], Float64[], Float64[]
sig = zeros(Float32, N); fc, ft = Int[], Float64[]
for (k, (si, _)) in enumerate(copies)
    o = NN * (k - 1)
    for (i, j) in links
        push!(src, o + i); push!(dst, o + j); push!(Dl, 1000Dm[i, j] - cell.t_lead); push!(Gl, W[i, j])
    end
    sig[o+1:o+NN] .= SIGMAS[si]
    KICK && (push!(fc, o + 1); push!(ft, 1000.0))
end
res = DeviceReservoir(cell, N, src, dst; D = Dl, G = Gl, dt = DT)
nsteps = ceil(Int, 1000T_NS / DT)
tsi = haskey(ENV, "TRACE_SIGMA") ? argmin(abs.(SIGMAS .- envnum("TRACE_SIGMA", 0))) : length(SIGMAS)
ktr = findfirst(==((tsi, 1)), copies)                     # traced copy: that level, realization 1
probe = collect(NN * (ktr - 1) + 1 : NN * ktr)
probe_every = max(1, round(Int, 20 / DT))                  # 20 ps samples
ntr = min(nsteps ÷ probe_every, ceil(Int, 1000envnum("TRACE_NS", 300.0) / (probe_every * DT)))

@info "net10" nodes = NN links = length(links) spectral_radius = rho sigmas = SIGMAS realizations = R copies = K T_ns = T_NS dt_ps = DT bias_on = BIAS_ON kick = KICK
t_wall = @elapsed out = reservoir_simulate_bias_noise(res, nsteps;
    sigma1 = BIAS_ON == "ib2" ? 0 .* sig : sig, sigma2 = BIAS_ON == "ib1" ? 0 .* sig : sig,
    tau_ps = envnum("BIAS_TAU_PS", 1000.0), seed = envint("NOISE_SEED", 1),
    forced = KICK ? (fc, ft) : nothing, probe = probe, probe_every = probe_every)
@info @sprintf("simulated %d copies × %d nodes × %.0f ns in %.1f s", K, NN, T_NS, t_wall)

# ---- analysis -------------------------------------------------------------------------------
spk = [Float64[] for _ in 1:K]; rows_spk = Any[]
for (i, t) in zip(out.spike_index, out.spike_time)
    q, rr = divrem(Int(i) - 1, NN); k = q + 1
    push!(spk[k], t / 1000)
    push!(rows_spk, (SIGMAS[copies[k][1]], copies[k][2], rr + 1, t / 1000))
end
function segments(ts)
    isempty(ts) && return Tuple{Float64,Float64}[]
    seg = [(ts[1], ts[1])]
    for t in ts[2:end]
        t - seg[end][2] > WIN ? push!(seg, (t, t)) : (seg[end] = (seg[end][1], t))
    end
    seg
end
med(v) = isempty(v) ? NaN : (s = sort(v); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)
# causal attribution: a spike of node j at u is a CHILD of a spike of node i ≠ j at t when the pulse
# i → j arrived just before it, u − t − D[i, j] ∈ [−CAUSE_PRE, CAUSE_POST] ns (click on the pulse's rising
# edge, output ≈ 0–2 ns later); with several candidates, the one whose arrival is closest wins. Spikes
# with no parent are spontaneous (noise). An avalanche is a spontaneous spike and all its descendants.
const CPRE, CPOST = envnum("CAUSE_PRE_NS", 1.0), envnum("CAUSE_POST_NS", 3.0)
const DMAX = maximum(Dm)
function avalanches(L)                                    # L: sorted (t, node)
    n = length(L); parent = zeros(Int, n); kids = zeros(Int, n)
    for b in 1:n
        u, j = L[b]; best = 0; bd = Inf
        for a in b-1:-1:1
            t, i = L[a]; u - t > DMAX + CPOST && break
            (i == j || W[i, j] <= 0) && continue
            x = u - t - Dm[i, j]
            -CPRE <= x <= CPOST && abs(x - 0.5) < bd && (best = a; bd = abs(x - 0.5))
        end
        parent[b] = best; best > 0 && (kids[best] += 1)
    end
    root = collect(1:n)
    for b in 1:n; parent[b] > 0 && (root[b] = root[parent[b]]); end
    sizes = Dict{Int, Int}(); last = Dict{Int, Float64}()
    for b in 1:n; r = root[b]; sizes[r] = get(sizes, r, 0) + 1; last[r] = L[b][1]; end
    return parent, kids, [(L[r][1], sizes[r], last[r] - L[r][1]) for r in sort(collect(keys(sizes)))]
end
aval_rows = Any[]; bstats = Dict{Int, Tuple{Float64, Float64, Int}}()
for (si, σ) in enumerate(SIGMAS)
    nk = 0; nsp_ok = 0; nroot = 0; ntot = 0
    for k in 1:K
        copies[k][1] == si || continue
        L = sort([(t, rr + 1) for (q, rr, t) in ((divrem(Int(i) - 1, NN)..., tt / 1000) for (i, tt) in zip(out.spike_index, out.spike_time)) if q + 1 == k])
        parent, kids, av = avalanches(L)
        ok = [b for b in eachindex(L) if L[b][1] < T_NS - DMAX - CPOST]       # spikes whose children fit in the run
        nk += sum(kids[ok]; init = 0); nsp_ok += length(ok); nroot += count(==(0), parent); ntot += length(L)
        for (t0, sz, dur) in av
            push!(aval_rows, (σ, copies[k][2], t0, sz, dur))
        end
    end
    bstats[si] = (nsp_ok > 0 ? nk / nsp_ok : NaN, ntot > 0 ? nroot / ntot : NaN, nroot)
end

const BIN = envnum("BIN_NS", 2.0); const D2ORD = envint("D2_ORDER", 10)
mean_(v) = isempty(v) ? NaN : sum(v) / length(v)
sd_(v) = length(v) < 2 ? NaN : (m = mean_(v); sqrt(sum(x -> (x - m)^2, v) / (length(v) - 1)))
cstats = Dict{Int, NTuple{6, Float64}}()
for si in eachindex(SIGMAS)
    rh, ch, cn, d2s = Float64[], Float64[], Float64[], Float64[]
    for k in 1:K
        copies[k][1] == si || continue
        sel = [(t / 1000, rr + 1) for (q, rr, t) in ((divrem(Int(i) - 1, NN)..., tt) for (i, tt) in zip(out.spike_index, out.spike_time)) if q + 1 == k]
        ρ = pop_activity(first.(sel), last.(sel), NN, T_NS, BIN)
        push!(rh, mean_(ρ))
        c, c2 = susceptibility(ρ, NN); isnan(c) || (push!(ch, c); push!(cn, c2))
        d = d2v1(ρ, D2ORD); isnan(d) || push!(d2s, d)
    end
    cstats[si] = (mean_(rh), mean_(ch), mean_(cn), mean_(d2s), sd_(d2s), length(d2s))
end

per = Any[]; act = Any[]
tgrid = collect(0.0:WIN:T_NS - WIN)
for (si, σ) in enumerate(SIGMAS)
    ks = [k for k in 1:K if copies[k][1] == si]
    first_t = [isempty(spk[k]) ? Inf : minimum(spk[k]) for k in ks]
    segs = [segments(sort(spk[k])) for k in ks]
    ended = [s for sg in segs for s in sg if s[2] < T_NS - WIN]          # activity that died out
    lens = [s[2] - s[1] for sg in segs for s in sg]
    active_T = sum(s -> min(s[2] + WIN, T_NS) - s[1], (s for sg in segs for s in sg); init = 0.0)
    nsp = sum(length, spk[ks])
    push!(per, (σ, length(ks), count(isfinite, first_t) / length(ks), med(filter(isfinite, first_t)),
                count(sg -> !isempty(sg) && sg[end][2] > T_NS - WIN, segs) / length(ks),
                sum(length, segs) / length(ks), med(lens), active_T > 0 ? 1000length(ended) / active_T : NaN,
                active_T / (T_NS * length(ks)), nsp / (NN * T_NS * length(ks)),
                active_T > 0 ? nsp / NN / active_T : NaN, bstats[si][1], bstats[si][2], bstats[si][3],
                (sz = [a[4] for a in aval_rows if a[1] == σ]; isempty(sz) ? NaN : sum(sz) / length(sz)),
                (sz = [a[4] for a in aval_rows if a[1] == σ]; isempty(sz) ? 0 : maximum(sz)), cstats[si]...))
    for t in tgrid
        a = count(k -> any(x -> t <= x < t + WIN, spk[k]), ks) / length(ks)
        rate = sum(k -> count(x -> t <= x < t + WIN, spk[k]), ks) / (NN * WIN * length(ks))
        push!(act, (σ, t, a, rate))
    end
end

dir = outdir(NAME)
write_csv(joinpath(dir, "per_sigma.csv"),
          ["sigma_uA", "realizations", "frac_any_activity", "median_first_spike_ns", "frac_active_at_end",
           "activity_bursts_per_run", "median_burst_ns", "burst_deaths_per_us_active", "frac_time_active",
           "spikes_per_node_per_ns", "spikes_per_node_per_ns_while_active",
           "branching_ratio", "frac_spontaneous", "avalanches", "mean_avalanche_size", "max_avalanche_size",
           "mean_rho", "susceptibility", "susceptibility_norm", "d2", "d2_sd", "d2_realizations"], per)
write_csv(joinpath(dir, "avalanches.csv"), ["sigma_uA", "realization", "start_ns", "size", "duration_ns"], aval_rows)
write_csv(joinpath(dir, "activity.csv"), ["sigma_uA", "t_ns", "frac_runs_active", "spikes_per_node_per_ns"], act)
write_csv(joinpath(dir, "spikes.csv"), ["sigma_uA", "realization", "node", "t_ns"], rows_spk)
open(io -> foreach(i -> println(io, join(W[i, :], ",")), 1:NN), joinpath(dir, "W.csv"), "w")
open(io -> foreach(i -> println(io, join(Dm[i, :], ",")), 1:NN), joinpath(dir, "D.csv"), "w")
# one realization's state traces (first TRACE_NS)
P = out.probes
trows = Any[]
for j in 1:ntr, n in 1:NN
    push!(trows, (out.probe_t[j] / 1000, n, P.inw[n, j], P.gate[n, j], P.iloop[n, j], P.ib1[n, j], P.ib2[n, j]))
end
write_csv(joinpath(dir, "traces.csv"), ["t_ns", "node", "inw_uA", "gate_uA", "iloop_uA", "ib1_uA", "ib2_uA"], trows)
open(joinpath(dir, "network.toml"), "w") do io
    println(io, "delay_definition = \"emitter click to the pulse's half-rise at the receiving gate\"")
    for (i, j) in links
        println(io, "\n[[edges]]\nfrom = \"N$i\"\nto = \"N$j\"\ndelay_ns = $(Dm[i, j])\ngain = $(W[i, j])")
    end
end
write_meta(dir, Dict(
    "benchmark" => NAME,
    "description" => "$(NN)-transponder network on a weighted delay graph with bias-current noise" * (KICK ? "; node 1 kicked at 1 ns." : "; no initial pulse."),
    "nodes" => NN, "links" => length(links), "sigmas_uA" => SIGMAS, "realizations" => R, "T_ns" => T_NS, "dt_ps" => DT,
    "wall_s" => t_wall, "bin_ns" => BIN, "d2_order" => D2ORD, "kick" => KICK, "active_window_ns" => WIN,
    "spectral_radius" => rho, "eigenvalues_re" => real.(ev), "eigenvalues_im" => imag.(ev),
    "graph" => haskey(ENV, "W_CSV") ? Dict("W_csv" => ENV["W_CSV"], "D_csv" => ENV["D_CSV"]) :
        Dict("random_seed" => envint("GRAPH_SEED", 1), "out_degree" => envint("OUT_DEGREE", 3),
             "d_min_ns" => envnum("D_MIN_NS", 2.0), "d_max_ns" => envnum("D_MAX_NS", 8.0), "gain" => envnum("W_GAIN", 1.0)),
    "w_scale" => envnum("W_SCALE", 1.0), "rho_target" => haskey(ENV, "RHO") ? envnum("RHO", 1.0) : "unset",
    "noise" => Dict("on" => BIAS_ON, "tau_ps" => envnum("BIAS_TAU_PS", 1000.0), "seed" => envint("NOISE_SEED", 1),
                    "kind" => "band-limited Gaussian (OU) bias-current noise, std sigma, independent per node/bias/realization"),
    "trace" => Dict("sigma_uA" => SIGMAS[tsi], "realization" => 1, "t_ns" => ntr * probe_every * DT / 1000),
    "cell" => cell_params(cell),
    "provenance" => provenance()))
@info "wrote $dir"
