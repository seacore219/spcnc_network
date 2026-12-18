# 04_crossfed_chain.jl — benchmark 4: three transponders, both sensors feed both relays.
#
#     sensor I0 ─line─┬──▶ T0 (relay) ─line─▶┐
#                     ╳                      ├─▶ T2 (target)
#     sensor I1 ─line─┴──▶ T1 (relay) ─line─▶┘
#
# As benchmark 3, but every relay sees both sensor pulses (Δ apart), so each relay is a
# two-pulse transponder in its own right, and the target sees the two relays' pulses
# superposed. See chain.jl for the outputs and overrides.
#
#     BENCH_PROFILE=quick|full julia --project=benchmarks benchmarks/04_crossfed_chain.jl

include("chain.jl")

run_chain("04_crossfed_chain"; crossfeed = true,
          loop_LT_nH = envnum("LOOP_LT_NH", 150.0), loop_RT = envnum("LOOP_RT_OHM", 2.0),   # transponder loop: nH, Ω
          description = "Three transponders: both sensor pulses (delta apart) drive both relays, which feed one target; delta swept.")
