# spcnc_network: the nTron transponder network code in one place

Everything needed to build and run the transponder network benchmarks, gathered from three sources.
**Every file copied from a source is byte-identical to it** (sha256 listed in `SOURCES.sha256`).
Only eighteen files are new, and they are listed at the bottom.

| Folder | Source | What is in it |
|---|---|---|
| `transponder_benchmarks/` | transponder_benchmarks (main, uploaded zip), **whole repo, unchanged layout** | the 5 benchmark scripts, `chain.jl`, `common.jl` (`run_trials`), `setup.jl`, report, CI |
| `PhasorNetworks-jl/` | wilkieolin/phasornetworks.jl, branch `spcnc`, commit f815cb1 | `src/devices.jl` (NTronTransponder, `cell_step`), `src/device_reservoir.jl` (DeviceReservoir, `reservoir_simulate`, GPU kernel), `LICENSE` |
| `reservoir_scaleup/` | reservoir_scaleup (main, uploaded zip), **only the non-criticality files**, same paths | nTron toy validation against the Python reference, `gpu_smoke.jl`, `scaling.jl`, `compare.jl`, Makefile, CI |

`PhasorNetworks-jl/` sits next to `transponder_benchmarks/` because `benchmarks/setup.jl` looks for
`../PhasorNetworks-jl` and develops it. So the benchmarks run with no edits:

```
cd transponder_benchmarks
julia --project=benchmarks benchmarks/setup.jl
BENCH_PROFILE=quick julia -t 4 --project=benchmarks benchmarks/05_crossfed_matrix.jl
```

For a GPU run, add LuxCUDA to the environment, as `reservoir_scaleup/scripts/gpu_smoke.jl` does.

## New files (not from any source)

- `README.md` and `.gitignore` (this folder).
- `PhasorNetworks-jl/Project.toml`: same package name and UUID as PhasorNetworks, but only the 4 dependencies the two
  transponder files use (KernelAbstractions, MLDataDevices, Random, Statistics) instead of ~30.
- `PhasorNetworks-jl/src/PhasorNetworks.jl`: replaces the original module file, which loads 25 source files.
  It loads only `devices.jl` and `device_reservoir.jl` and exports the same names the original exports for them.
- `transponder_benchmarks/report/make_ring_report.py` and `ring_template.html`: a report for recurrent runs
  (e.g. a ring built from a copy of 05). Adapted from `make_report.py` / `template.html`, which stay unchanged.
  `uv run --python 3.12 report/make_ring_report.py [results/ring] [public_ring]`.
- `transponder_benchmarks/benchmarks/noise.jl` and `ring_noisy.jl`: Gaussian (band-limited) input-gate current noise on
  every transponder, injected through reservoir_simulate's existing `drive` hook; `ring_noisy.jl` is the ring with noise.
- `transponder_benchmarks/benchmarks/ring_noise_sweep.jl`: long-run noise sweep of the ring: bias-current noise (NOISE=bias, default),
  Gaussian input noise x_{t+1} = φ(W x_t + I_t + ξ_t) (NOISE=gauss) or forced firing of one random T node (NOISE=forced), kicked vs silent copies in one batched simulation.
- `transponder_benchmarks/benchmarks/bias_noise.jl`: noisy Ib1/Ib2 (band-limited Gaussian) via its own copy of
  reservoir_simulate's loop, calling the package's cell_step unchanged.
- `transponder_benchmarks/benchmarks/net10.jl` + `report/make_net10_report.py` + `report/net10_template.html`: N-node
  (default 10) transponder network on any weighted delay graph (W, D matrices), bias noise, no initial pulse, RHO= rescaling to a target spectral radius, causal branching ratio and
  avalanche sizes, with its report. Example: `OUT_DEGREE=9 RHO=1 D_MIN_NS=8 D_MAX_NS=20 IB1=11.6 julia -t 4 --project=benchmarks benchmarks/net10.jl`.
- `transponder_benchmarks/benchmarks/criticality.jl`: susceptibility (χ = N·Var(ρ), χ/⟨ρ⟩) and d2 (port of
  calc_d2v1_loc from the Hengen lab's test_d2_crt.py, checked against it to 1e-15) of the population activity.
- `transponder_benchmarks/benchmarks/net10_sweep.jl` + `report/make_net10_sweep_report.py`: long, resumable sweep of
  net10.jl over delay ranges × Ib1 with heatmaps of m, χ and d2:
  `julia -t auto --project=benchmarks benchmarks/net10_sweep.jl`, then
  `uv run --python 3.12 report/make_net10_sweep_report.py results/net10_sweep public_net10_sweep`.
- `transponder_benchmarks/report/make_d2_surface.py` + `figures/d2_surface_sigma0.6.html`: rotatable 3D surface of
  d2 over Ib1 × delay range at one noise level (Plotly; the figure is from the fine sweep, σ = 0.6 µA, and loads
  plotly.js from a CDN; `--inline plotly.min.js` makes an offline copy).
- `SOURCES.sha256`: checksums of the source files the copies were checked against.

## Known limits (source files left as they are)

- `transponder_benchmarks/.gitlab-ci.yml` still installs the full PhasorNetworks from its GitLab URL, as before.
- `reservoir_scaleup/Makefile`, `CI.yml` and `scripts/compare.jl` also refer to the criticality files, which are not
  included, and `reservoir_scaleup/` has no Project.toml here because the original one requires CriticalityMetrics.
