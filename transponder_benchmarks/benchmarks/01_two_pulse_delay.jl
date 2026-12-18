# 01_two_pulse_delay.jl — benchmark 1: single transponder, two input pulses, delay sweep.
#
# One target transponder receives two sensor pulses whose arrival times differ by Δ.
# Δ runs from 0.5 ns to 15 ns; a single-pulse control (Δ = ∞) is run alongside.
# For each Δ we record the target's input-nTron clicks, output spikes, output latency
# and peak loop current, plus full state traces for a handful of Δ values.
#
#     BENCH_PROFILE=quick|full julia --project=benchmarks benchmarks/01_two_pulse_delay.jl
#
# Environment overrides: DELAY_MIN_NS, DELAY_MAX_NS, DELAY_STEP_NS, TARGET_IB1,
# TARGET_IB2 (µA), DT_PS, LOOP_LT_NH (target loop inductance, nH), LOOP_RT_OHM (target
# loop resistance, Ω).

include("common.jl")

function main(; loop_LT_nH = envnum("LOOP_LT_NH", LOOP_LT_NH), loop_RT = envnum("LOOP_RT_OHM", LOOP_RT_OHM))
    full = profile() == "full"
    dmin = envnum("DELAY_MIN_NS", 0.5)
    dmax = envnum("DELAY_MAX_NS", 15.0)
    step = envnum("DELAY_STEP_NS", full ? 0.01 : 0.5)
    dt = envnum("DT_PS", 1.0)
    Ib1 = envnum("TARGET_IB1", 12.0)
    Ib2 = envnum("TARGET_IB2", 22.5)   # output margin 1.5 µA: between one click (≈1.1 µA) and two (≈1.7–1.8 µA)
    t0, line = 1000.0, 2000.0
    t_end = t0 + line + 1000dmax + 30_000.0             # 30 ns after the last arrival
    probe_every = max(1, round(Int, 10 / dt))           # 10 ps state traces

    delays_ns = collect(range(dmin, dmax; step = step))
    Δ = vcat(1000 .* delays_ns, Inf)                    # last trial: single-pulse control
    target = target_cell(Ib1, Ib2; LT_nH = loop_LT_nH, RT = loop_RT)
    @info "01_two_pulse_delay" profile() n_delays = length(delays_ns) step dt target

    t_wall = @elapsed r = run_trials(fill(target, length(Δ)), Δ; t0_ps = t0, line_ps = line,
                                     dt = dt, t_end_ps = t_end, probe_every = probe_every)
    @info @sprintf("simulated %d trials × %.0f ns in %.1f s", length(Δ), t_end / 1000, t_wall)

    dir = outdir("01_two_pulse_delay")
    arr1 = r.arrival_ps[1]
    rows = map(enumerate(r.trials)) do (k, tr)
        arr2 = arr1 + Δ[k]
        last_arr = isfinite(arr2) ? arr2 : arr1
        lat = isempty(tr.t_out) ? NaN : ns(first(tr.t_out) - last_arr)
        (isfinite(Δ[k]) ? ns(Δ[k]) : Inf, length(tr.t_in), ns.(tr.t_in), length(tr.t_out), ns.(tr.t_out),
         lat, tr.iloop_peak)
    end
    write_csv(joinpath(dir, "summary.csv"),
              ["delta_ns", "n_input_clicks", "input_click_times_ns", "n_output_spikes",
               "output_spike_times_ns", "latency_from_last_arrival_ns", "iloop_peak_uA"], rows)

    # state traces for a few delays (nearest scan points) + the control, every 20 ps
    want = [1.0, 2.0, 3.0, 4.0, 6.0, 10.0, 15.0]
    pick = unique([argmin(abs.(delays_ns .- w)) for w in want if dmin <= w <= dmax])
    push!(pick, length(Δ))
    every = max(1, round(Int, 20 / (probe_every * dt)))
    P = r.probes
    wrows = Any[]
    for k in pick, j in 1:every:length(r.probe_t)
        push!(wrows, (isfinite(Δ[k]) ? ns(Δ[k]) : Inf, ns(r.probe_t[j]), P.gate[k, j], P.inw[k, j],
                      P.iloop[k, j], P.out[k, j]))
    end
    write_csv(joinpath(dir, "waveforms.csv"),
              ["delta_ns", "t_ns", "gate_uA", "inw_uA", "iloop_uA", "out_uA"], wrows)

    write_meta(dir, Dict(
        "benchmark" => "01_two_pulse_delay",
        "description" => "Single transponder driven by two sensor pulses separated by delta; delta swept.",
        "scan" => Dict("delay_min_ns" => dmin, "delay_max_ns" => dmax, "delay_step_ns" => step,
                       "n_points" => length(delays_ns), "single_pulse_control" => true),
        "sim" => Dict("dt_ps" => dt, "t_end_ns" => t_end / 1000, "t0_ns" => t0 / 1000,
                      "arrival_first_pulse_ns" => arr1 / 1000, "probe_dt_ps" => probe_every * dt,
                      "wall_s" => t_wall),
        "target" => cell_params(target),
        "sensor" => cell_params(SENSOR),
        "input_pulse_peak_uA" => SENSOR.Ib2 * SENSOR.split,
        "input_margin_uA" => target.I1_sw - target.Ib1,
        "output_margin_uA" => target.I2_sw - target.Ib2,
        "provenance" => provenance()))
    @info "wrote $dir"
end

main()
