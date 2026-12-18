# 05_crossfed_matrix.jl — benchmark 5: benchmark 4's cross-fed chain, built from an explicit
# adjacency matrix of line delays.
#
#     sensor I0 ─┬─▶ T0 (relay) ─┐
#                ╳               ├─▶ T2 (target)
#     sensor I1 ─┴─▶ T1 (relay) ─┘
#
# The circuit is the matrix ADJACENCY_NS below: row = from, column = to, entry = the line
# delay in ns (the emitter's click to its pulse's half-rise at the receiving gate), 0 = no
# line. As written every line is 2 ns, as in benchmark 4; edit the entries to change the
# network's delays or connections. Unlike benchmark 4, relay T0 alone runs at a lower
# input bias, Ib1 = 4.9 µA (RELAY_T0_IB1); T1 keeps RELAY_IB1.
# Everything else (stimulus, cells, outputs, overrides) is as in chain.jl.
#
#     BENCH_PROFILE=quick|full julia --project=benchmarks benchmarks/05_crossfed_matrix.jl

include("chain.jl")

#                 to:  I0   I1   T0   T1   T2
const ADJACENCY_NS = [0.0  0.0  2.0  6.0  0.0    # from I0 (sensor, fires at t0)
                      0.0  0.0  6.0  2.0  0.0    # from I1 (sensor, fires at t0 + Δ)
                      0.0  0.0  0.0  0.0  2.0    # from T0 (relay)
                      0.0  0.0  0.0  0.0  2.0    # from T1 (relay)
                      0.0  0.0  0.0  0.0  0.0]   # from T2 (target)

run_chain("05_crossfed_matrix"; adjacency_ns = ADJACENCY_NS, relay_t0_ib1 = envnum("RELAY_T0_IB1", 4.9),
          loop_LT_nH = envnum("LOOP_LT_NH", 150.0), loop_RT = envnum("LOOP_RT_OHM", 2.0),   # transponder loop: nH, Ω
          description = "Benchmark 4's cross-fed chain, built from an explicit adjacency matrix of line delays (ns), with relay T0 at a lower input bias; delta swept.")
