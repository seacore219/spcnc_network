# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Status

Layout:

- `benchmarks/` is a Julia environment (`Project.toml`; the Manifest is gitignored).
  - `setup.jl` develops `../PhasorNetworks-jl` locally, or adds it from GitHub `spcnc` in CI / when `CI` is set.
  - `common.jl` holds the shared three-cell trial circuit (`run_trials`), with an optional relay stage, the CSV/meta/network writers and provenance.
  - `01_two_pulse_delay.jl`, `02_bias_sweep.jl`, `03_feedforward_chain.jl` (three transponders, 2 → 1),
    `04_crossfed_chain.jl` (the same, with both sensors feeding both relays) and `05_crossfed_matrix.jl` (04 built from
    an explicit delay matrix, `run_trials(...; adjacency_ns)`) are the benchmarks. The chain benchmarks share `chain.jl`.
- Node labels: inputs (sensors) `I0, I1, …`; transponders `T0, T1, …` in signal order (relays first, the target
  last; benchmark 1/2's lone target is `T0`); future output transponders `O0, O1, …`. Per-node CSV columns and meta
  keys use the same labels (`t0_spike_times_ns`, waveform prefix `t0_`, meta `relay_t0`).
- `report/make_report.py` + `template.html` build the static page `public/index.html` from `results/`. They use only
  the Python stdlib.
- `.gitlab-ci.yml` runs setup → simulate → report → pages, every job tagged `mep-silicon`. CI uses
  `BENCH_PROFILE=quick`; fine scans use `BENCH_PROFILE=full`.

Commands:

- `julia --project=benchmarks benchmarks/setup.jl`
- `julia --project=benchmarks benchmarks/<bench>.jl`
- `python3 report/make_report.py results public`

There is no local Julia. Use the `julia:1.12` Docker image.

The transponder model is PhasorNetworks' `NTronTransponder` + `DeviceReservoir`. Do not use SpikingNetworks'
transponder models: they are retired as broken, as explained in the header of `PhasorNetworks-jl/src/devices.jl`.

## Purpose

These are production simulation benchmarks for the SPCNC superconducting (nTron) spiking transponder. The planned benchmarks go in `benchmarks/`:

1. **Single transponder characterization**: the response of one transponder to two input pulses, with the delay between them swept from 0.5 ns to 15 ns.
2. **Bias sweep**: vary the bias currents `I_b1` and `I_b2` and plot the probability that the transponder spikes.

All benchmarks are meant to run in GitLab CI (`.gitlab-ci.yml`).

## Source dependencies (sibling Julia repos)

The simulation code lives in sibling directories under `../`, not here:

- `../PhasorNetworks-jl`: use the **`spcnc` branch**. Package `PhasorNetworks`. Transponder device models are in `src/devices.jl` (`NTronTransponder(; Ib1, I1_sw, Ib2, I2_sw, ...)`), `src/device_sheet.jl` and `src/device_reservoir.jl`. That repo has its own `CLAUDE.md`.
- `../spikingnetworks.jl`: package `SpikingNetworks`, a generic ODE spiking-neuron framework built on DifferentialEquations.jl. The transponder model is in `src/transponder_models.jl` (fields `Ib1`, `Ib2`, ...). It is simulated with `simulate_network` and must follow the `AbstractNeuronModel` protocol (`update_equation!` / `detect_spike`). See its `AGENTS.md`: `update_equation!` must never mutate `z`, and resets and spikes belong in callbacks.
- `../criticalitymetrics.jl`: package `CriticalityMetrics`, for later use.

All three are Julia packages (Julia ≥ 1.10/1.11). A benchmark environment here would normally `Pkg.develop(path=...)` these sibling paths, not depend on registered versions.
