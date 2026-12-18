# 02_bias_sweep.jl — benchmark 2: output spiking probability over the bias plane (Ib1, Ib2).
#
# At each grid point (Ib1, Ib2) the target transponder is driven by the same two-pulse
# stimulus as benchmark 1, repeated over n trials. The model is deterministic, so each
# trial draws its own
#   - pulse separation Δ ~ Uniform(DELAY_MIN_NS, DELAY_MAX_NS)   (0.5–15 ns), and
#   - static bias noise Ib1 += N(0, σ), Ib2 += N(0, σ)           (σ = BIAS_NOISE_UA),
# and the spiking probability is the fraction of trials with ≥ 1 output spike
# (Wilson 95 % interval). A single-pulse control row (Δ = ∞) is run at every grid point.
#
#     BENCH_PROFILE=quick|full julia --project=benchmarks benchmarks/02_bias_sweep.jl
#
# Environment overrides: IB1_MIN/IB1_MAX/IB1_N, IB2_MIN/IB2_MAX/IB2_N (µA), N_TRIALS,
# BIAS_NOISE_UA, DELAY_MIN_NS, DELAY_MAX_NS, DT_PS, SEED, MAX_TRIALS_PER_RUN, LOOP_LT_NH
# (target loop inductance, nH), LOOP_RT_OHM (target loop resistance, Ω).

include("common.jl")

"""Wilson score interval for k successes in n trials."""
function wilson(k, n; z = 1.96)
    n == 0 && return (NaN, NaN)
    p = k / n
    d = 1 + z^2 / n
    c = (p + z^2 / (2n)) / d
    h = z * sqrt(p * (1 - p) / n + z^2 / (4n^2)) / d
    return (max(0.0, c - h), min(1.0, c + h))
end

function main(; loop_LT_nH = envnum("LOOP_LT_NH", LOOP_LT_NH), loop_RT = envnum("LOOP_RT_OHM", LOOP_RT_OHM))
    full = profile() == "full"
    # default grid: input margin I1_sw − Ib1 ∈ [0.5, 8] µA, output margin I2_sw − Ib2 ∈ [0.25, 4] µA
    ib1 = collect(range(envnum("IB1_MIN", I1_SW - 8.0), envnum("IB1_MAX", I1_SW - 0.5);
                        length = envint("IB1_N", full ? 61 : 8)))
    ib2 = collect(range(envnum("IB2_MIN", I2_SW - 4.0), envnum("IB2_MAX", I2_SW - 0.25);
                        length = envint("IB2_N", full ? 61 : 8)))
    ntr = envint("N_TRIALS", full ? 200 : 16)
    σ = envnum("BIAS_NOISE_UA", 0.1)
    dmin, dmax = envnum("DELAY_MIN_NS", 0.5), envnum("DELAY_MAX_NS", 15.0)
    dt = envnum("DT_PS", 2.0)
    seed = envint("SEED", 1)
    chunk = envint("MAX_TRIALS_PER_RUN", 20_000)
    t0, line = 1000.0, 2000.0
    t_end = t0 + line + 1000dmax + 25_000.0
    probe_every = max(1, round(Int, 100 / dt))           # 100 ps: well inside t_ref

    rng = Xoshiro(seed)
    # trial table: one row per (grid point, trial); trial 0 at each point is the control
    T = NamedTuple{(:i1, :i2, :trial, :Ib1, :Ib2, :Δ), Tuple{Int, Int, Int, Float64, Float64, Float64}}[]
    for (a, b1) in enumerate(ib1), (b, b2) in enumerate(ib2), k in 0:ntr
        Δ = k == 0 ? Inf : 1000 * (dmin + (dmax - dmin) * rand(rng))
        push!(T, (; i1 = a, i2 = b, trial = k, Ib1 = b1 + σ * randn(rng), Ib2 = b2 + σ * randn(rng), Δ))
    end
    @info "02_bias_sweep" profile() grid = (length(ib1), length(ib2)) ntr σ dt loop_LT_nH loop_RT n_sims = length(T)

    res = Vector{Any}(undef, length(T))
    t_wall = @elapsed for lo in 1:chunk:length(T)
        idx = lo:min(lo + chunk - 1, length(T))
        cells = [target_cell(T[j].Ib1, T[j].Ib2; LT_nH = loop_LT_nH, RT = loop_RT) for j in idx]
        r = run_trials(cells, [T[j].Δ for j in idx]; t0_ps = t0, line_ps = line, dt = dt,
                       t_end_ps = t_end, probe_every = probe_every)
        res[idx] = r.trials
        @info @sprintf("  trials %d–%d of %d", first(idx), last(idx), length(T))
    end
    @info @sprintf("simulated %d trials × %.0f ns in %.1f s", length(T), t_end / 1000, t_wall)

    dir = outdir("02_bias_sweep")
    write_csv(joinpath(dir, "trials.csv"),
              ["Ib1_nominal_uA", "Ib2_nominal_uA", "trial", "Ib1_uA", "Ib2_uA", "delta_ns",
               "n_input_clicks", "n_output_spikes", "first_output_ns", "iloop_peak_uA"],
              ((ib1[t.i1], ib2[t.i2], t.trial, t.Ib1, t.Ib2, isfinite(t.Δ) ? ns(t.Δ) : Inf,
                length(r.t_in), length(r.t_out), isempty(r.t_out) ? NaN : ns(first(r.t_out)), r.iloop_peak)
               for (t, r) in zip(T, res)))

    grid = Any[]
    for (g, (a, b)) in enumerate(Iterators.product(eachindex(ib2), eachindex(ib1)))
        a, b = b, a                                      # rows of T run Ib1-major, then Ib2
        ctl = (g - 1) * (ntr + 1) + 1                    # each point is a contiguous block
        sel = ctl+1:ctl+ntr
        @assert T[ctl].i1 == a && T[ctl].i2 == b && T[ctl].trial == 0
        n = length(sel)
        k = count(j -> !isempty(res[j].t_out), sel)
        kin = count(j -> !isempty(res[j].t_in), sel)
        lo, hi = wilson(k, n)
        push!(grid, (ib1[a], ib2[b], I1_SW - ib1[a], I2_SW - ib2[b], n, k, k / n, lo, hi,
                     kin / n, mean(length(res[j].t_out) for j in sel), mean(length(res[j].t_in) for j in sel),
                     !isempty(res[ctl].t_out) ? 1 : 0))
    end
    write_csv(joinpath(dir, "grid.csv"),
              ["Ib1_uA", "Ib2_uA", "input_margin_uA", "output_margin_uA", "n_trials", "n_spiked",
               "p_spike", "p_spike_lo95", "p_spike_hi95", "p_input_click", "mean_output_spikes",
               "mean_input_clicks", "single_pulse_spiked"], grid)

    write_meta(dir, Dict(
        "benchmark" => "02_bias_sweep",
        "description" => "Output spiking probability of one transponder over (Ib1, Ib2) under a randomized two-pulse stimulus.",
        "scan" => Dict("Ib1_uA" => ib1, "Ib2_uA" => ib2, "n_trials" => ntr,
                       "bias_noise_sigma_uA" => σ, "delay_min_ns" => dmin, "delay_max_ns" => dmax,
                       "seed" => seed, "single_pulse_control" => true),
        "sim" => Dict("dt_ps" => dt, "t_end_ns" => t_end / 1000, "t0_ns" => t0 / 1000,
                      "probe_dt_ps" => probe_every * dt, "n_sims" => length(T), "wall_s" => t_wall),
        "target_template" => cell_params(target_cell(ib1[1], ib2[1]; LT_nH = loop_LT_nH, RT = loop_RT)),
        "sensor" => cell_params(SENSOR),
        "input_pulse_peak_uA" => SENSOR.Ib2 * SENSOR.split,
        "provenance" => provenance()))
    @info "wrote $dir"
end

main()
