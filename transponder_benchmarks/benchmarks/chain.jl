# chain.jl — the three-transponder Δ scan shared by benchmarks 3 and 4.
#
# Two sensors fire Δ apart (Δ swept as in benchmark 1, plus a single-input control).
# They drive two relay transponders T0 and T1, and both relays drive the target T2:
#
#   crossfeed = false (03_feedforward_chain)       crossfeed = true (04_crossfed_chain)
#
#     sensor I0 ─▶ T0 ─┐                          sensor I0 ─┬─▶ T0 ─┐
#                      ├─▶ T2                                 ╳        ├─▶ T2
#     sensor I1 ─▶ T1 ─┘                          sensor I1 ─┴─▶ T1 ─┘
#
# or, with `adjacency_ns` (05_crossfed_matrix), any 5 × 5 delay matrix over I0, I1, T0, T1, T2.
#
# For each Δ: relay spike times, the target's input clicks, output spikes, latency from
# the last relayed pulse to arrive before the first target spike, and peak loop current;
# plus the state traces of all three transponders for a handful of Δ.
#
# Environment overrides: DELAY_MIN_NS, DELAY_MAX_NS, DELAY_STEP_NS, DT_PS,
# TARGET_IB1, TARGET_IB2, RELAY_IB1, RELAY_IB2 (µA), RELAY_SPLIT.
# `loop_LT_nH` (nH) and `loop_RT` (Ω) set the storage loop of all three transponders (T0, T1,
# T2); each benchmark passes them, overridable as LOOP_LT_NH / LOOP_RT_OHM.
# `relay_t0_ib1` (µA) gives relay T0 alone its own input bias (05_crossfed_matrix); otherwise
# T0 and T1 are the same cell.

include("common.jl")

function run_chain(name::AbstractString; crossfeed::Bool = false, adjacency_ns = nothing,
                   relay_t0_ib1 = nothing, loop_LT_nH::Real = LOOP_LT_NH, loop_RT::Real = LOOP_RT_OHM,
                   description::AbstractString)
    full = profile() == "full"
    dmin = envnum("DELAY_MIN_NS", 0.5)
    dmax = envnum("DELAY_MAX_NS", 15.0)
    step = envnum("DELAY_STEP_NS", full ? 0.01 : 0.5)
    dt = envnum("DT_PS", 1.0)
    target = target_cell(envnum("TARGET_IB1", 12.0), envnum("TARGET_IB2", 22.5); LT_nH = loop_LT_nH, RT = loop_RT)
    # relays: output margin 0.8 µA < the ≈1.1 µA one click deposits, so every input click
    # is relayed; split 0.6 matches the sensor, so the target sees a comparable pulse
    relay = NTronTransponder(Ib1 = envnum("RELAY_IB1", 12.0), I1_sw = I1_SW,
                             Ib2 = envnum("RELAY_IB2", 23.2), I2_sw = I2_SW,
                             split = envnum("RELAY_SPLIT", 0.6), LT_nH = loop_LT_nH, RT = loop_RT)
    relay_t0 = relay_t0_ib1 === nothing ? relay :        # T0; relay is T1 (and T0 by default)
        NTronTransponder(Ib1 = relay_t0_ib1, I1_sw = I1_SW, Ib2 = relay.Ib2, I2_sw = I2_SW, split = relay.split,
                         LT_nH = loop_LT_nH, RT = loop_RT)
    t0, line = 1000.0, 2000.0
    # line delay (ps) from cell i to cell j (I0 = 1, I1 = 2, T0 = 3, T1 = 4, T2 = 5): line for
    # every line of the fixed topologies, or the matrix entry
    dl(i, j) = adjacency_ns === nothing ? line : 1000 * adjacency_ns[i, j]
    two_hop = adjacency_ns === nothing ? 2line :         # longest sensor → relay → target path
        1000 * maximum((adjacency_ns[s, q] + adjacency_ns[q, 5] for s in 1:2, q in 3:4
                        if adjacency_ns[s, q] > 0 && adjacency_ns[q, 5] > 0); init = 0.0)
    t_end = t0 + two_hop + 1000dmax + 30_000.0          # 30 ns after the last relay pulse lands
    probe_every = max(1, round(Int, 10 / dt))           # 10 ps state traces

    delays_ns = collect(range(dmin, dmax; step = step))
    Δ = vcat(1000 .* delays_ns, Inf)                    # last trial: single-input control
    @info name profile() crossfeed adjacency_ns n_delays = length(delays_ns) step dt target relay_t0 relay

    # trials whose state traces are saved: a few delays (nearest scan points) + the control
    want = [1.0, 2.0, 3.0, 4.0, 6.0, 10.0, 15.0]
    pick = unique([argmin(abs.(delays_ns .- w)) for w in want if dmin <= w <= dmax])
    push!(pick, length(Δ))

    t_wall = @elapsed r = run_trials(fill(target, length(Δ)), Δ; t0_ps = t0, line_ps = line, dt = dt,
                                     t_end_ps = t_end, probe_every = probe_every, relay = (relay_t0, relay),
                                     crossfeed = crossfeed, adjacency_ns = adjacency_ns, probe_relays = pick)
    @info @sprintf("simulated %d trials × %.0f ns in %.1f s", length(Δ), t_end / 1000, t_wall)

    dir = outdir(name)
    write_network(dir, r.network)
    sensor_arr = t0 + dl(1, 3)                           # sensor I0's pulse at relay T0's gate
    rows = map(enumerate(r.trials)) do (k, tr)
        r1, r2 = tr.t_relay
        arrivals = vcat(r1 .+ dl(3, 5), r2 .+ dl(4, 5))  # relay pulses at the target's gate
        lat = NaN
        if !isempty(tr.t_out)
            before = filter(<=(first(tr.t_out)), arrivals)
            isempty(before) || (lat = ns(first(tr.t_out) - maximum(before)))
        end
        (isfinite(Δ[k]) ? ns(Δ[k]) : Inf, length(r1), ns.(r1), length(r2), ns.(r2),
         isempty(r1) ? NaN : ns(first(r1) - sensor_arr),
         length(tr.t_in), ns.(tr.t_in), length(tr.t_out), ns.(tr.t_out), lat, tr.iloop_peak)
    end
    write_csv(joinpath(dir, "summary.csv"),
              ["delta_ns", "n_t0_spikes", "t0_spike_times_ns", "n_t1_spikes",
               "t1_spike_times_ns", "relay_latency_ns", "n_input_clicks", "input_click_times_ns",
               "n_output_spikes", "output_spike_times_ns", "latency_from_last_arrival_ns",
               "iloop_peak_uA"], rows)

    # state traces of the target (T2) and both relays (T0, T1) for the picked trials, every 20 ps
    every = max(1, round(Int, 20 / (probe_every * dt)))
    P = r.probes
    state(i, j) = (P.gate[i, j], P.inw[i, j], P.iloop[i, j], P.out[i, j])
    wrows = Any[]
    for k in pick, j in 1:every:length(r.probe_t)
        i1, i2 = r.relay_rows[k]
        push!(wrows, (isfinite(Δ[k]) ? ns(Δ[k]) : Inf, ns(r.probe_t[j]),
                      state(k, j)..., state(i1, j)..., state(i2, j)...))
    end
    fields = ["gate_uA", "inw_uA", "iloop_uA", "out_uA"]
    write_csv(joinpath(dir, "waveforms.csv"),
              vcat(["delta_ns", "t_ns"], fields, "t0_" .* fields, "t1_" .* fields), wrows)

    # the relay latency is the same in every trial, so relay T0's first pulse reaches the
    # target at one fixed time
    ctl = r.trials[end]
    first_relay = isempty(ctl.t_relay[1]) ? NaN : first(ctl.t_relay[1])
    meta = Dict(
        "benchmark" => name,
        "description" => description,
        "topology" => adjacency_ns !== nothing ? "matrix" : crossfeed ? "crossfed" : "parallel",
        "scan" => Dict("delay_min_ns" => dmin, "delay_max_ns" => dmax, "delay_step_ns" => step,
                       "n_points" => length(delays_ns), "single_pulse_control" => true),
        "sim" => Dict("dt_ps" => dt, "t_end_ns" => t_end / 1000, "t0_ns" => t0 / 1000,
                      "arrival_at_relay_ns" => sensor_arr / 1000,
                      "arrival_first_pulse_ns" => isfinite(first_relay) ? (first_relay + dl(3, 5)) / 1000 : -1.0,
                      "probe_dt_ps" => probe_every * dt, "wall_s" => t_wall),
        "target" => cell_params(target),
        "relay" => cell_params(relay),
        "sensor" => cell_params(SENSOR),
        "input_pulse_peak_uA" => relay.Ib2 * relay.split,
        "input_margin_uA" => target.I1_sw - target.Ib1,
        "output_margin_uA" => target.I2_sw - target.Ib2,
        "relay_output_margin_uA" => relay.I2_sw - relay.Ib2,
        "provenance" => provenance())
    if relay_t0 !== relay                                # T0 differs from T1
        meta["relay_t0"] = cell_params(relay_t0)
        meta["relay_t0_input_margin_uA"] = relay_t0.I1_sw - relay_t0.Ib1
    end
    if adjacency_ns === nothing
        meta["sim"]["line_ns"] = line / 1000
    else                                                 # the matrix as given, one row per source cell
        meta["adjacency"] = Dict("ids" => ["I0", "I1", "T0", "T1", "T2"],
                                 "delays_ns" => [Float64.(adjacency_ns[i, :]) for i in axes(adjacency_ns, 1)],
                                 "convention" => "row = from, column = to; entry = ns from the emitter's click to the pulse's half-rise at the receiving gate; 0 = no line")
    end
    write_meta(dir, meta)
    @info "wrote $dir"
end
