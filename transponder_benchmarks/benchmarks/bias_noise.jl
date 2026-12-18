# bias_noise.jl — NEW FILE (not from transponder_benchmarks or PhasorNetworks). Bias-current noise
# for NTronTransponder networks, without changing any original file.
#
# The bias currents Ib1 (input nTron) and Ib2 (output nTron) are per-cell constants inside the
# stepper (PhasorNetworks-jl/src/devices.jl:622, NTronStepper), and reservoir_simulate's `drive`
# hook only reaches the gate current. So this file has its own rollout,
# `reservoir_simulate_bias_noise`, a copy of reservoir_simulate's loop (device_reservoir.jl:230-313)
# with one change: before every step it builds the stepper with noisy biases
#     Ib1 → Ib1 + ξ1,   Ib2 → Ib2 + ξ2,   output pulse amplitude Ib2·split → (Ib2 + ξ2)·split
# and then calls the package's own cell_step / reservoir_input! unchanged.
# Where the bias enters the physics (devices.jl):
#   Ib1 drives the two loop currents (the c term of ẋ = A x + c, devices.jl:441), so i_nw and the
#       stored loop current relax toward the noisy bias with the loop's own time constants;
#   Ib2 sets the output threshold i_loop + Ib2 > I2_sw (devices.jl:703-704) and the pulse size.
#
# ξ1, ξ2: band-limited Gaussian (Ornstein–Uhlenbeck), independent per cell and per bias:
#     x ← a·x + σ·√(1 − a²)·η,  a = exp(−dt/τ),  η ~ N(0, 1);  stationary std σ, correlation time τ.
# τ = 0 gives white noise (a fresh N(0, σ²) every step; then the effect depends on dt).
# `sigma1`, `sigma2` are per-cell vectors (µA): put 0 on cells that should be quiet (sensors).

using Random: Xoshiro, randn!
import PhasorNetworks
using PhasorNetworks: DeviceReservoir, NTronStepper, cell_step, cell_state, cell_output, cell_stepper,
                      stepper_to, reservoir_input!, reservoir_bytes, cpu_device

function _noisy_stepper(stp::NTronStepper, Ib1, Ib2, amp)
    f = [getfield(stp, n) for n in fieldnames(NTronStepper)]
    f[2] = Ib1; f[4] = Ib2; f[6] = amp                    # fields: dt, Ib1, I1_sw, Ib2, I2_sw, amp, …
    return NTronStepper{typeof(Ib1)}(f...)
end

function reservoir_simulate_bias_noise(r::DeviceReservoir, nsteps::Integer; sigma1, sigma2, tau_ps = 1000.0,
                                       seed = 1, forced = nothing, probe = Int[], probe_every::Integer = 1,
                                       device = cpu_device(), max_bytes::Integer = 2^34)
    N, dt, NB = r.N, r.dt, r.NB
    C = PhasorNetworks._spike_chunk(N)
    need = reservoir_bytes(r; chunk = C)
    need <= max_bytes || throw(ArgumentError("reservoir needs $(round(need / 2^30; digits = 2)) GiB"))
    cell = r.cell
    cell isa AbstractVector || (cell = fill(cell, N))
    stp = stepper_to(cell_stepper(cell, dt), device)
    c1 = first(cell)
    s = device(cell_state(cell))
    links = device((; rowptr = r.rowptr, src = r.src, G = r.G, qi = r.qi, qf = r.qf))
    buf = device(zeros(Float32, N, NB))
    buf[:, 1] .= cell_output(c1, s)
    Iin = device(zeros(Float32, N))
    TF = device(fill(-1f0, N, C))

    # noise state (host RNG, moved to the device each step)
    rng = Xoshiro(seed)
    a = tau_ps > 0 ? Float32(exp(-dt / tau_ps)) : 0f0
    b = Float32(sqrt(1 - a^2))
    s1 = Float32.(sigma1); s2 = Float32.(sigma2)
    x1 = s1 .* randn(rng, Float32, N); x2 = s2 .* randn(rng, Float32, N)   # stationary start
    η = zeros(Float32, N)
    Ib1_0 = Array(stp.Ib1); Ib2_0 = Array(stp.Ib2); split = Array(stp.amp) ./ Ib2_0

    fev = Dict{Int, Vector{Tuple{Int, Float32}}}()
    if forced !== nothing
        for (c, t) in zip(forced...)
            n = floor(Int, t / dt)
            0 <= n < nsteps && push!(get!(fev, n, Tuple{Int, Float32}[]), (c, Float32(t - n * dt)))
        end
    end
    fmask_h = zeros(Bool, N); ftime_h = zeros(Float32, N)
    pidx = collect(Int, probe); nP = isempty(pidx) ? 0 : nsteps ÷ probe_every
    pidx_d = device(pidx); probes = nothing; probe_t = Vector{Float32}(undef, nP)
    sp_i, sp_t = Int32[], Float32[]
    flush!(ncols) = begin
        h = Array(TF)
        for k in 1:ncols, i in 1:N
            @inbounds h[i, k] >= 0 && (push!(sp_i, i); push!(sp_t, h[i, k]))
        end
        TF .= -1f0
    end

    col = 0
    for n in 0:nsteps-1
        tn = n * dt
        randn!(rng, η); x1 .= a .* x1 .+ b .* s1 .* η
        randn!(rng, η); x2 .= a .* x2 .+ b .* s2 .* η
        Ib2n = Ib2_0 .+ x2
        stpn = _noisy_stepper(stp, device(Ib1_0 .+ x1), device(Ib2n), device(Ib2n .* split))
        reservoir_input!(Iin, r, buf, n, links)
        if haskey(fev, n)
            fill!(fmask_h, false)
            for (c, τ) in fev[n]
                fmask_h[c] = true; ftime_h[c] = τ
            end
            s, fire, tf = cell_step(stpn, s, Iin; force = device(fmask_h), t_force = device(ftime_h))
        else
            s, fire, tf = cell_step(stpn, s, Iin)
        end
        buf[:, mod(n + 1, NB) + 1] .= cell_output(c1, s)
        col += 1
        view(TF, :, col) .= ifelse.(fire, Float32(tn) .+ tf, -1f0)
        col == C && (flush!(col); col = 0)
        if nP > 0 && (n + 1) % probe_every == 0
            k = (n + 1) ÷ probe_every
            rec = merge(map(x -> Array(x[pidx_d]), s), (; ib1 = (Ib1_0 .+ x1)[pidx], ib2 = Ib2n[pidx]))
            probes === nothing && (probes = map(v -> Matrix{Float32}(undef, length(pidx), nP), rec))
            foreach((P, v) -> (P[:, k] .= v), probes, rec)
            probe_t[k] = (n + 1) * dt
        end
    end
    col > 0 && flush!(col)
    p = sortperm(sp_t)
    return (; spike_index = sp_i[p], spike_time = sp_t[p], probe_t, probes, state = map(Array, s))
end
