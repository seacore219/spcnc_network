#!/usr/bin/env python3
"""Report for a net10.jl run (N transponders on a weighted delay graph with bias noise).

    uv run --python 3.12 report/make_net10_report.py [run_dir] [out_dir]   (defaults: results/net10 public_net10)

NEW FILE, adapted from make_ring_report.py. Reads meta.toml, W.csv, D.csv, per_sigma.csv,
activity.csv, spikes.csv and traces.csv and writes out_dir/index.html from net10_template.html.
Standard library only (Python >= 3.11 for tomllib).
"""
import csv
import json
import shutil
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def num(v):
    try:
        x = float(v)
        return x if x == x and abs(x) != float("inf") else None
    except ValueError:
        return None


def mat(path):
    return [[float(x) for x in line.split(",")] for line in path.read_text().splitlines() if line.strip()]


def main():
    run = Path(sys.argv[1] if len(sys.argv) > 1 else "results/net10")
    out = Path(sys.argv[2] if len(sys.argv) > 2 else "public_net10")
    for f in ("meta.toml", "W.csv", "D.csv", "per_sigma.csv", "activity.csv", "spikes.csv", "traces.csv"):
        if not (run / f).exists():
            sys.exit(f"{run / f} not found: run benchmarks/net10.jl first")
    meta = tomllib.loads((run / "meta.toml").read_text())
    per = [{k: num(v) for k, v in r.items()} for r in rows(run / "per_sigma.csv")]
    act = [{k: num(v) for k, v in r.items()} for r in rows(run / "activity.csv")]
    # spikes: {sigma: {realization: [[node, t], ...]}} — realizations 1..3 only, to keep the page small
    spikes = {}
    for r in rows(run / "spikes.csv"):
        if int(r["realization"]) <= 3:
            spikes.setdefault(r["sigma_uA"], {}).setdefault(r["realization"], []).append(
                [int(r["node"]), round(float(r["t_ns"]), 4)])
    aval = {}
    if (run / "avalanches.csv").exists():
        for r in rows(run / "avalanches.csv"):
            aval.setdefault(r["sigma_uA"], []).append(int(r["size"]))
    tr = rows(run / "traces.csv")
    n = meta["nodes"]
    traces = {"t": [], "inw": [[] for _ in range(n)], "gate": [[] for _ in range(n)],
              "iloop": [[] for _ in range(n)], "ib1": [[] for _ in range(n)], "ib2": [[] for _ in range(n)]}
    for r in tr:
        i = int(r["node"]) - 1
        if i == 0:
            traces["t"].append(round(float(r["t_ns"]), 3))
        for q in ("inw", "gate", "iloop", "ib1", "ib2"):
            traces[q][i].append(round(float(r[q + "_uA"]), 4))
    data = {"meta": meta, "W": mat(run / "W.csv"), "D": mat(run / "D.csv"), "per": per, "act": act,
            "spikes": spikes, "traces": traces, "aval": aval, "run": run.name}
    page = (ROOT / "net10_template.html").read_text().replace(
        "/*__DATA__*/null", json.dumps(data, separators=(",", ":")).replace("</", "<\\/"))
    out.mkdir(parents=True, exist_ok=True)
    (out / "index.html").write_text(page)
    shutil.copytree(run, out / "data" / run.name, dirs_exist_ok=True)
    print(f"wrote {out / 'index.html'} ({run.name})")


if __name__ == "__main__":
    main()
