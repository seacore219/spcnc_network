# scripts/gpu_smoke.jl — tier 2: one random nTron reservoir on CPU and GPU; same spike set, times within dt/4.
using LuxCUDA, PhasorNetworks, Random
using MLDataDevices: gpu_device, cpu_device, AbstractGPUDevice
G = gpu_device()
G isa AbstractGPUDevice || (println("FAIL: no functional GPU (is --gpus all set?)"); exit(1))
rng = Xoshiro(21); N = 2000
cells = [NTronTransponder(Ib1 = 18 + 0.3rand(rng), Ib2 = 18.8 + 0.3rand(rng), split = 0.6) for _ in 1:N]
r = random_reservoir(cells, N; k_in = 4, delay = (1000, 6000), fanout = :split, rng = Xoshiro(22), dt = 5.0)
println(r, "; ", round(reservoir_bytes(r) / 2^20; digits = 1), " MiB")
kw = (; forced = (collect(1:40), fill(500.0, 40)))
c = reservoir_simulate(r, 6_000; kw...)
g = reservoir_simulate(r, 6_000; kw..., device = G)
per(o) = [sort(o.spike_time[o.spike_index .== i]) for i in 1:N]
same = c.n_spikes == g.n_spikes
dmax = same ? maximum(maximum(abs.(a .- b); init = 0f0) for (a, b) in zip(per(c), per(g))) : Inf32
println("CPU $(length(c.spike_time)) / GPU $(length(g.spike_time)) spikes; same set: $same; max |Δt| = $dmax ps")
(same && dmax < 0.25 * r.dt && length(c.spike_time) > 100) || (println("FAIL"); exit(1))
println("PASS")
