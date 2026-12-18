# 03_feedforward_chain.jl — benchmark 3: three transponders, a feed-forward 2 → 1 chain.
#
#     sensor I0 ─line─▶ T0 (relay) ─line─▶┐
#                                         ├─▶ T2 (target)
#     sensor I1 ─line─▶ T1 (relay) ─line─▶┘
#
# Same stimulus as benchmark 1 (sensors fire Δ apart, Δ swept from 0.5 to 15 ns, plus a
# single-input control), but the target now sees real transponder output pulses that
# have passed through one relay stage. See chain.jl for the outputs and overrides.
#
#     BENCH_PROFILE=quick|full julia --project=benchmarks benchmarks/03_feedforward_chain.jl

include("chain.jl")

run_chain("03_feedforward_chain"; crossfeed = false,
          loop_LT_nH = envnum("LOOP_LT_NH", 150.0), loop_RT = envnum("LOOP_RT_OHM", 2.0),   # transponder loop: nH, Ω
          description = "Three transponders: two relays, driven by sensor pulses delta apart, feed one target; delta swept.")
