# noise.jl — NEW FILE (not from transponder_benchmarks). Adds Gaussian current noise to every
# transponder (T0, T1, T2) of the chain/ring circuits without changing any original file.
#
# Where the noise enters: the INPUT-GATE CURRENT of each transponder, through the `drive(t)`
# hook that reservoir_simulate already has (PhasorNetworks-jl/src/device_reservoir.jl:212:
# "external input current (N,) in µA ... added to the coupled input (for an nTron cell this
# is input-gate current)"). In cell_step that current is added to i_nw and compared with
# I1_sw (devices.jl:696-697), so noise can make the input nTron click early, late, or by
# itself. Like every gate current in this model it only triggers the input nTron; it is not
# injected into the loop equations (devices.jl:451-453).
#
# The noise is an Ornstein–Uhlenbeck (band-limited Gaussian) current, independent for every
# transponder and every trial, with the same statistics on all of them:
#     NOISE_SIGMA_UA  stationary standard deviation, µA                    (default 0.1)
#     NOISE_TAU_PS    correlation time, ps; bandwidth ≈ 1/(2π τ)            (default 50)
#     NOISE_SEED      random seed                                           (default 1)
# Exact update each step: x ← a·x + σ·√(1 − a²)·ξ, a = exp(−dt/τ), ξ ~ N(0, 1), starting from
# the stationary distribution. Because τ is finite, the statistics do not depend on dt (plain
# white noise sampled every step would get stronger as dt shrinks). Sensors (I0, I1) get none.
#
# Use: include this file BEFORE chain.jl (it supplies the reservoir_simulate that common.jl
# calls, which forwards to PhasorNetworks' with drive = the noise):
#     include("noise.jl")
#     include("chain.jl")
# The noise settings are written to <results>/noise.toml.

import PhasorNetworks
using Random: Xoshiro, randn!

const NOISE_SIGMA_UA = parse(Float64, get(ENV, "NOISE_SIGMA_UA", "0.1"))
const NOISE_TAU_PS   = parse(Float64, get(ENV, "NOISE_TAU_PS", "50"))
const NOISE_SEED     = parse(Int, get(ENV, "NOISE_SEED", "1"))
const NOISE_CELLS_PER_TRIAL = 5            # run_trials with relays: I0, I1, T0, T1, T2 per trial

function noise_drive(N::Integer, dt::Real; sigma = NOISE_SIGMA_UA, tau = NOISE_TAU_PS, seed = NOISE_SEED)
    isT = [mod1(i, NOISE_CELLS_PER_TRIAL) >= 3 for i in 1:N]          # T0, T1, T2 of every trial
    rng = Xoshiro(seed)
    a = Float32(exp(-dt / tau)); b = Float32(sigma * sqrt(1 - exp(-2dt / tau)))
    x = Float32(sigma) .* randn(rng, Float32, N) .* isT                # stationary start
    ξ = zeros(Float32, N)
    return t -> (randn!(rng, ξ); x .= a .* x .+ b .* ξ .* isT; copy(x))
end

# common.jl calls `reservoir_simulate(res, nsteps; ...)`; this Main-level function takes that
# call and adds the noise drive. Defined before `using PhasorNetworks` runs, so it wins.
function reservoir_simulate(res::PhasorNetworks.DeviceReservoir, nsteps::Integer; kw...)
    res.N % NOISE_CELLS_PER_TRIAL == 0 ||
        error("noise.jl expects run_trials' 5-cell trials (I0, I1, T0, T1, T2)")
    @info "noise on T0, T1, T2" sigma_uA = NOISE_SIGMA_UA tau_ps = NOISE_TAU_PS seed = NOISE_SEED
    return PhasorNetworks.reservoir_simulate(res, nsteps; drive = noise_drive(res.N, res.dt), kw...)
end

# record the noise settings next to the results
write_noise_toml(dir) = open(joinpath(dir, "noise.toml"), "w") do io
    println(io, "# Gaussian (Ornstein–Uhlenbeck) input-gate current noise on every transponder; see benchmarks/noise.jl")
    println(io, "sigma_uA = ", NOISE_SIGMA_UA, "\ntau_ps = ", NOISE_TAU_PS, "\nseed = ", NOISE_SEED,
            "\ncells = [\"T0\", \"T1\", \"T2\"]\nenters = \"input-gate current\"")
end
