using LuxCUDA, PhasorNetworks, Random   # julia -t 16 --project=. benchmarks/scaling.jl
using MLDataDevices: gpu_device, cpu_device
G = gpu_device()
for N in (10_000, 100_000)
    rng = Xoshiro(1)
    cells = [NTronTransponder(Ib1 = 15 + rand(rng), Ib2 = 18.8 + 0.3rand(rng), split = 0.6) for _ in 1:N]
    r = random_reservoir(cells, N; k_in = 20, delay = (1000, 10_000), fanout = :split, rng = Xoshiro(2), dt = 5.0)
    println(r, "\n  device memory ≈ ", round(reservoir_bytes(r) / 2^20; digits = 1), " MiB")
    ns = 4_000                                   # 20 ns
    kw = (; forced = (collect(1:N÷100), 100 .+ 10 .* rand(Xoshiro(3), N÷100)), drive = nothing)
    for (name, dev) in (("CPU", cpu_device()), ("GPU", G))
        reservoir_simulate(r, 50; kw..., device = dev)         # warm-up/compile
        t = @elapsed o = reservoir_simulate(r, ns; kw..., device = dev)
        println("  $name: ", round(1e3 * t / ns; digits = 3), " ms/step  (", ns, " steps = 20 ns; ",
                length(o.spike_time), " spikes, ", count(isfinite, o.t_first), " cells fired)")
    end
end
