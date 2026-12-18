# SPCNC Transponder Benchmarks

[![main pipeline](https://gitlab.com/spcnc/transponder_benchmarks/badges/main/pipeline.svg)](https://gitlab.com/spcnc/transponder_benchmarks/-/pipelines?ref=main)

**[Benchmark report](https://spcnc.gitlab.io/transponder_benchmarks/)**: the summary page from the latest `main`
pipeline, published with GitLab Pages.

Production simulation benchmarks for the SPCNC superconducting (nTron) spiking transponder.

## Source repos

 - `../PhasorNetworks-jl` (`spcnc` branch): the transponder model, `NTronTransponder` + `DeviceReservoir`
 - `../spikingnetworks.jl`: not used. Its transponder models are retired; see the header of
   `PhasorNetworks-jl/src/devices.jl`.
 - `../criticalitymetrics.jl` (will be used later)

## Benchmarks (`benchmarks/`)

Each trial is the toy-network circuit from transponder_model: two detector-driven sensor cells, each feeding one
target transponder's input gate through a delay line. The sensors fire at t0 and t0 + Δ. All trials of a scan
are packed into one `DeviceReservoir`, so a scan is a single vectorized simulation.

1. **`01_two_pulse_delay.jl`**: characterizes a single transponder's response to two input pulses as their
   separation Δ is swept from 0.5 to 15 ns. A single-pulse control trial runs alongside. For each Δ it records the
   input-nTron clicks, output spikes, output latency, peak loop current, and state traces for selected Δ.
2. **`02_bias_sweep.jl`**: maps the output spiking probability over a grid of `I_b1` × `I_b2`. At each grid point it
   runs n trials. Each trial draws Δ ~ U(0.5, 15) ns and adds static Gaussian noise (σ = 0.1 µA) to both biases.
   The model itself is deterministic, so these draws are the source of the probability. It also records
   P(input click) and a single-pulse control.
3. **`03_feedforward_chain.jl`**: three transponders in a feed-forward 2 → 1 chain. Each sensor drives its own relay
   transponder (T1, T2), and the two relays drive the target (T3). The scan uses the same Δ sweep and single-input
   control as benchmark 1, but the target now sees real transponder output pulses. It records the relay spike times
   and latency, plus everything benchmark 1 records for the target. The relays have a 0.8 µA output margin, so
   every input click is relayed (`RELAY_IB1`, `RELAY_IB2`, `RELAY_SPLIT`).
4. **`04_crossfed_chain.jl`**: the same three transponders, but each sensor pulse splits to both relays. T1 and T2
   therefore both receive the same two input pulses, Δ apart, and their outputs feed T3, where the two relays'
   pulses add. Its outputs are the same as benchmark 3's. Benchmarks 3 and 4 share `chain.jl`, which calls
   `run_trials(...; relay, crossfeed)`.
5. **`05_crossfed_matrix.jl`**: benchmark 4 again, but the circuit is the explicit adjacency matrix `ADJACENCY_NS`
   in the script. Rows are "from" and columns "to", over (A, B, T1, T2, T3). Each entry is a line's delay in ns,
   from the emitter's click to its pulse's half-rise at the receiving gate; 0 means no line. `run_trials(...;
   adjacency_ns)` builds the lines and their individual delays from it. As written, every line is 2 ns, as in
   benchmark 4, but relay T1 alone runs at a lower input bias, Ib1 = 10 µA (`RELAY1_IB1`), while T2 keeps 12 µA.
   Edit the entries to try other delays or connections. The report shows the matrix and the network layout.

| Profile | `01_two_pulse_delay`, `03_feedforward_chain`, `04_crossfed_chain`, `05_crossfed_matrix` | `02_bias_sweep` |
|---|---|---|
| `quick` (CI default) | Δ step 0.5 ns (30 points) | 8 × 8 grid, 16 trials/point |
| `full` | Δ step 0.01 ns (1451 points) | 61 × 61 grid, 200 trials/point |

The sensor's output split defaults to 0.6 (`SENSOR_SPLIT`), which gives a gate peak of ≈ 7.7 µA. With the toy
network's 0.3 (≈ 3.9 µA), the input nTron cannot click a second time within 15 ns: after a click, `i_nw` collapses
and recovers with τ ≈ (Lnw + Ls1)/Rs1 ≈ 7.5 ns. Pipeline 3184067654 showed this: one click and no spike at every Δ.

Every scan parameter can be overridden from the environment. The variables are listed at the top of each script,
e.g. `DELAY_STEP_NS`, `IB1_MIN`/`IB1_MAX`/`IB1_N`, `N_TRIALS`, `BIAS_NOISE_UA`, `TARGET_IB1`/`TARGET_IB2`.

Outputs go to `results/<benchmark>/`: CSV tables plus `meta.toml`, which holds the parameters, wall time and
provenance (the PhasorNetworks revision, Julia version and CI job). The chain benchmarks (03–05) also write
`network.toml`, trial 1's circuit as simulated: `[[nodes]]` (id, role, stimulus, cell parameters) and `[[edges]]`
(from, to, `delay_ns` = emitter click to the pulse's half-rise at the receiving gate). `run_trials` returns it as
`network`; any benchmark can save it with `write_network(dir, r.network)`.

## Report (`report/`)

`report/make_report.py` turns `results/` into a single self-contained page, `public/index.html`, with interactive
SVG charts and data tables. It opens with the transponder circuit, a schematic plus a component table, filled from the
run's recorded cell parameters. It uses only the Python standard library (≥ 3.11).

`networkPlot(parent, network)` in `template.html` draws a `network.toml` as a layered, left-to-right diagram: cells
coloured by role, and arrows labelled with each line's delay. Hovering a cell shows its biases; hovering a line shows its
delay. Benchmark 04's section shows it; another section enables it with `net: true`, once its benchmark writes
`network.toml`.

## Running locally

```bash
julia --project=benchmarks benchmarks/setup.jl          # develops ../PhasorNetworks-jl, precompiles
julia --project=benchmarks benchmarks/01_two_pulse_delay.jl
julia --project=benchmarks benchmarks/02_bias_sweep.jl
julia --project=benchmarks benchmarks/03_feedforward_chain.jl
julia --project=benchmarks benchmarks/04_crossfed_chain.jl
julia --project=benchmarks benchmarks/05_crossfed_matrix.jl
python3 report/make_report.py results public            # → public/index.html
```

With Docker instead of a local Julia, mount the parent `spcnc/` directory so the sibling checkout is visible:

```bash
docker run --rm -v $PWD/..:/w -w /w/transponder_benchmarks -e JULIA_DEPOT_PATH=/w/transponder_benchmarks/.julia \
    julia:1.12 julia --project=benchmarks benchmarks/setup.jl
```

## CI (`.gitlab-ci.yml`)

All jobs run on the `mep-silicon` runner:

1. `setup` adds PhasorNetworks from GitHub (`PHASORNETWORKS_REF`, default `spcnc`) and precompiles it into a cached
   Julia depot. This is slow only on the first pipeline.
2. `01_two_pulse_delay`, `02_bias_sweep`, `03_feedforward_chain`, `04_crossfed_chain` and `05_crossfed_matrix` run in parallel with `BENCH_PROFILE=quick`. Their results are job artifacts.
3. `report` builds `public/index.html` as an artifact (exposed in the MR widget as "benchmark report").
4. `pages` publishes the report with GitLab Pages, on the default branch only.

For fine scans, run the pipeline manually with `BENCH_PROFILE=full`. The 20-minute job timeouts may need raising.



