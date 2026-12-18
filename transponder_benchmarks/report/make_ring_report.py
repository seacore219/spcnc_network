#!/usr/bin/env python3
"""Report for a recurrent run of the three-transponder circuit (e.g. benchmarks/ring.jl).

    uv run --python 3.12 report/make_ring_report.py [run_dir] [out_dir]   (defaults: results/ring public_ring)

NEW FILE, adapted from make_report.py for recurrent networks: reads one run folder written by
run_chain (meta.toml, network.toml, summary.csv, waveforms.csv) and writes out_dir/index.html
from ring_template.html. Unlike the benchmark report it plots the whole simulated time, lays
the transponders out on a circle, and measures laps, the period and every hop's latency.
Standard library only (Python >= 3.11 for tomllib).
"""
import csv
import json
import shutil
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SPIKE_COLS = {"T0": "t0_spike_times_ns", "T1": "t1_spike_times_ns", "T2": "output_spike_times_ns"}
WAVE_PREFIX = {"T0": "t0_", "T1": "t1_", "T2": ""}          # waveforms.csv column prefixes


def times(s):
    return [float(x) for x in s.split(";")] if s else []


def main():
    run = Path(sys.argv[1] if len(sys.argv) > 1 else "results/ring")
    out = Path(sys.argv[2] if len(sys.argv) > 2 else "public_ring")
    for f in ("meta.toml", "network.toml", "summary.csv", "waveforms.csv"):
        if not (run / f).exists():
            sys.exit(f"{run / f} not found: run the ring script first")
    meta = tomllib.loads((run / "meta.toml").read_text())
    net = tomllib.loads((run / "network.toml").read_text())
    with open(run / "summary.csv", newline="") as f:
        summary = list(csv.DictReader(f))
    with open(run / "waveforms.csv", newline="") as f:
        waves = list(csv.DictReader(f))

    # one trial: the first one with state traces (every trial is the same when I1 drives nothing)
    deltas = list(dict.fromkeys(r["delta_ns"] for r in waves))
    pick = deltas[0]
    row = next(r for r in summary if r["delta_ns"] == pick)
    t0 = meta["sim"]["t0_ns"]
    out_edges = {e["from"] for e in net["edges"]}
    spikes = {"I0": [t0] if "I0" in out_edges else []}
    spikes["I1"] = [t0 + float(pick)] if pick != "inf" and "I1" in out_edges else []
    for n, c in SPIKE_COLS.items():
        spikes[n] = times(row[c])
    same = len({tuple(r[c] for c in SPIKE_COLS.values()) for r in summary}) == 1

    w = [r for r in waves if r["delta_ns"] == pick]
    trace = {"t": [round(float(r["t_ns"]), 3) for r in w]}
    for n, p in WAVE_PREFIX.items():
        for q in ("gate", "inw", "iloop", "out"):
            trace[f"{n}_{q}"] = [round(float(r[f"{p}{q}_uA"]), 4) for r in w]

    data = {"meta": meta, "network": net, "spikes": spikes, "trace": trace,
            "trial_delta": pick, "n_trials": len(summary), "trials_identical": same,
            "run": run.name,
            "noise": tomllib.loads((run / "noise.toml").read_text()) if (run / "noise.toml").exists() else None}
    page = (ROOT / "ring_template.html").read_text().replace(
        "/*__DATA__*/null", json.dumps(data, separators=(",", ":")).replace("</", "<\\/"))
    out.mkdir(parents=True, exist_ok=True)
    (out / "index.html").write_text(page)
    shutil.copytree(run, out / "data" / run.name, dirs_exist_ok=True)
    print(f"wrote {out / 'index.html'} ({run.name}, Δ = {pick} ns trial)")


if __name__ == "__main__":
    main()
