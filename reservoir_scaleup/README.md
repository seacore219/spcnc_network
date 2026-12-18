# reservoir_scaleup

Experiments with reservoirs of superconducting transponders: random graphs of nTron transponder cells
coupled by kinetic-inductance delay lines, and how close their dynamics sit to criticality.

Reusable code lives in two pinned submodules; everything experiment-specific (studies, sweeps, benchmarks,
reference data) stays here:

| Submodule | What |
|---|---|
| `deps/PhasorNetworks.jl` (branch `spcnc`) | `NTronTransponder`, `RFTransponder`, `DeviceReservoir`, `random_reservoir`, `reservoir_simulate` |
| `deps/CriticalityMetrics.jl` | the Hengen lab's criticality measures (avalanches, exponents, DCC, MR branching ratio) and input→response mutual information, tested against the lab's own code |

## Quick start

```bash
git clone --recursive https://github.com/wilkieolin/reservoir_scaleup.git && cd reservoir_scaleup
make image          # Docker image: Julia 1.12.7 + the pinned environment (amd64 or arm64, ~6–20 min)
make docker-test    # tier 1 (CPU, ~2 min)
make docker-smoke   # tier 2 (needs an NVIDIA GPU and the container toolkit)
```

Without Docker: Julia 1.12.7, `git submodule update --init`, `julia --project=. -e 'using Pkg; Pkg.instantiate()'`,
then the same `make` targets without the `docker-` prefix. The Manifest pins every package and points at the
submodules by relative path.

## Tiers

| Tier | Target | What | Hardware | Time |
|---|---|---|---|---|
| 1 | `make test` | nTron cell vs the transponder_model reference toy networks; a small reservoir run and its criticality metrics; CriticalityMetrics' tests; `scripts/compare.jl` against `results/test/expected` | CPU | ~2 min |
| 2 | `make smoke` | a 2,000-cell random reservoir on CPU and GPU: same spike set, times within dt/4 | 1 NVIDIA GPU | ~1 min |
| — | `make bench` | CPU vs GPU step time at N = 10⁴, 10⁵ | GPU | ~5 min |
| 3 | `make sweep` | `jobs/criticality.txt` (51 runs) then `criticality/summarize.jl` | CPU | ~1 h at `-P 4` |

`results/test/expected` was produced on an NVIDIA GB10 (aarch64). Float32 device maths is not bitwise identical
across CPUs and libm builds, so `scripts/compare.jl` checks each quantity to a tolerance: the toy validation must
fire the same nodes with timing within 5 ps, the smoke run's spike count within 2 % and its metrics within fixed
absolute tolerances. `.github/workflows/CI.yml` runs tier 1 natively on x86-64 and aarch64 GitHub runners.

Every experiment run writes a `provenance.toml` (`common/provenance.jl`, from LIEP): the commits and dirty-diff
hashes of all three trees, Julia version, architecture, seeds, configuration and a content-addressed `run_id`.
`scripts/run_jobs.sh [-P n] [-g pattern] jobs/<file>` runs a job file's lines in parallel, logging to `logs/`.

**Memory (GB10, unified, ~110 GB usable):** a reservoir's history buffer is `4·N·max(D)/dt` bytes. Check
`reservoir_bytes(res)` before a large run; `reservoir_simulate` refuses more than `max_bytes` (16 GiB by default).

## Contents

- `ntron_toy_validation/` replays the seven toy networks of transponder_model's CI job (gitlab.com/spcnc/transponder_model,
  `src/tests/toy_example.py`) with `NTronTransponder` + `DeviceReservoir` against the Python reference
  (`ntron_toy_reference.py` regenerates the `.csv`/`.json` given the toy's path). Result: the same clicks in all
  seven at dt = 1 and 5 ps, timing ≤ 58 ps. The residual is a 0.1 % loop-current difference, amplified where
  the loop current grazes threshold.
- `criticality/` measures criticality and information transmission of random nTron reservoirs.
  - `common.jl`: time-of-flight trials (two sensor groups firing Δt apart, one Δt per input class), `run_point`, and
    `reservoir_metrics`, which computes:
    - avalanches and DCC of the non-sensor activity, binned at the mean inter-event interval;
    - the MR branching ratio (`exp_offset`);
    - shuffle-corrected MI between the class and the readout's spike count / spike word.
  - `sweep.jl`: one point of the input-margin sweep; `summarize.jl` collects the table;
    `results/sweep/*/`: per-run `metrics.csv` + `provenance.toml`.
  - `smoke.jl`: the tier-1 run.
  - `control.jl`: Poisson branching processes with known m, fed through the same `reservoir_metrics` (→ `results/control.csv`).
- `notebooks/reservoir_criticality_demo.ipynb`: a basic walk-through covering one nTron cell, a random reservoir
  under time-of-flight trials, its avalanches/DCC, the MR branching ratio, and input MI, plus a three-point
  input-margin comparison. It is saved with its outputs and takes about 5 min to run on CPU. It has its own
  environment, `notebooks/Project.toml` (the two submodules + Plots), so the main environment stays plot-free:
  `julia --project=notebooks -e 'using Pkg; Pkg.instantiate()'`, then open it with an IJulia kernel.
- `benchmarks/scaling.jl`: random nTron reservoir, k_in = 20, D ∈ 1–10 ns, dt = 5 ps. Measured 2026-11-17 (CPU 16
  threads / GPU): N = 10⁴ 1.9 / 0.39 ms/step, N = 10⁵ 13.3 / 3.4 ms/step.

## What controls propagation

An nTron transponder is a leaky integrator with two thresholds:
- **Input margin** `I1_sw − Ib1`: the gate current one input click needs.
- **Output margin** `I2_sw − Ib2`: the loop current that fires the output. One click deposits ≈1.45 µA, so with a
  1.2 µA output margin every input click becomes an output spike.

With the output split over its fan-out, the input margin then sets the effective branching ratio. Measured
2026-11-17 on random graphs with k_in = 4 and split = 0.6:
- **N = 1000:** activity sustains itself at an input margin of 2.0 µA, rests between trials at 2.2 µA, and dies by
  2.5 µA.
- **N = 400:** the same transition sits near 1.5–2.0 µA.

The sweep resolves that transition.

## Results: input-margin sweep (2026-11-18)

Setup: N = 1000, k_in = 4, delays 1–6 ns, split 0.6, output margin 1.2 µA, 4 time-of-flight classes (Δt 2–14 ns),
300 trials of 80 ns. The input margin ran from 1.900 to 2.300 µA in 0.025 steps, 3 seeds each.
Full table: `criticality/results/sweep_summary.csv`.

Measured quantities:
- **m:** the MR fit's value per analysis bin, where the bin is the mean inter-event interval (0.5–3.5 ns).
- **τ:** −bin/ln m, the timescale in ns, which is comparable across bins.
- **MI:** in bits, shuffle-corrected; the ceiling is 2 bits.

| in margin (µA) | quiet | α | β | DCC | m | τ (ns) | MI count / word |
|---|---|---|---|---|---|---|---|
| 1.90 | 0.12 | 2.61 | 3.08 | 0.21 | 0.951 | 10.5 | 0.08 / 0.08 |
| 2.00 | 0.07 | 2.54 | 3.27 | 0.33 | 0.954 | 12.9 | 0.00 / 0.00 |
| 2.10 | 0.32 | 2.69 | 3.19 | 0.23 | 0.924 | 11.0 | 0.00 / 0.00 |
| 2.175 | 0.66 | 1.83 | 1.96 | 0.18 | 0.878 | 11.6 | 0.00 / 0.00 |
| 2.20 | 0.67 | 1.86 | 1.88 | 0.16 | 0.808 | 9.8 | 0.00 / 0.00 |
| 2.30 | 0.88 | 2.57 | 6.61 | 3.08 | 0.784 | 7.7 | 0.00 / 0.00 |

**The three measures do not line up.**
- **DCC:** lowest at 2.175–2.20 µA (0.16–0.18, ±0.17 across seeds). There, α ≈ 1.85 and β ≈ 1.9, close to the
  mean-field 1.5 / 2.
- **τ:** roughly flat at 10–13 ns across 1.90–2.15 µA, then falls to about 8 ns. This is about 3 mean line delays,
  i.e. a per-generation ratio of roughly 0.7–0.8. By MR, every point is subcritical.
- **MI:** small everywhere (≤ 0.08 bits of 2) and largest at the lowest margin. The readout is 8 random cells counted
  over 30 ns, and it carries almost nothing about Δt. The readout design is the bottleneck, not the reservoir's
  criticality.

DCC is also noisy at most points (seed sd 0.2–1.2), so a single DCC dip is weak evidence.

**Branching-process control** (`criticality/control.jl`, the same metric code; true τ = −0.5 ns / ln m_true):

| drive | m_true | τ fit / true (ns) | DCC |
|---|---|---|---|
| trials (as the sweep) | 0.80 / 0.90 / 0.95 / 0.98 | 1.9/2.2 · 3.6/4.8 · 10.3/9.8 · 23.3/24.8 | 3.2 · 3.0 · 0.44 · 0.44 |
| constant | 0.80 / 0.90 / 0.95 / 0.98 | 2.7/2.2 · 4.7/4.8 · 12.7/9.8 · fit fails | 0.04 · 0.07 · 0.01 · 0.13 |

What the control shows:
- **τ:** recovered within about 25 % when the fitted range (kmax · bin) spans several τ. That holds for the reservoir
  runs (100–700 ns against τ ≈ 10 ns). It fails for the constant-drive m = 0.98 run, where the bin shrinks to 19 ps.
- **DCC:** near 0 for *subcritical* constant-drive processes (m = 0.8 gives DCC 0.04) and large for trial-driven
  ones, whatever m is. DCC is therefore not a stand-alone criticality test here.

Next steps:
- fix the analysis bin rather than using the mean IEI;
- set kmax from τ;
- read out a trained linear decoder rather than raw counts;
- extend the sweep to lower input margins, where τ should grow.
