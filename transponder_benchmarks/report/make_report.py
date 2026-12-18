#!/usr/bin/env python3
"""Summarize benchmark results into one self-contained static HTML page.

    python3 report/make_report.py [results_dir] [out_dir]      (defaults: results public)

Reads results/<benchmark>/{meta.toml,*.csv} for every benchmark that ran and writes
out_dir/index.html (data embedded as JSON, charts drawn as SVG in the browser, no
external assets) plus a copy of the raw results under out_dir/data/. Standard
library only (Python >= 3.11 for tomllib).
"""
import csv
import html
import json
import math
import shutil
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def num(s):
    if s is None or s == "":
        return None
    if s in ("inf", "-inf"):
        return s  # kept as a marker; JSON has no infinity
    try:
        v = float(s)
    except ValueError:
        return s
    return v if math.isfinite(v) else None


def read_csv(path, keep_str=()):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        o = {}
        for k, v in r.items():
            if k in keep_str:
                o[k] = [float(x) for x in v.split(";")] if v else []
            else:
                o[k] = num(v)
        out.append(o)
    return out


def load(results):
    data = {}
    lists = ("input_click_times_ns", "output_spike_times_ns", "t0_spike_times_ns", "t1_spike_times_ns")
    for name in ("01_two_pulse_delay", "03_feedforward_chain", "04_crossfed_chain", "05_crossfed_matrix"):            # Δ scans of one target
        d = results / name
        if (d / "meta.toml").exists():
            data[name] = {
                "meta": tomllib.loads((d / "meta.toml").read_text()),
                "summary": read_csv(d / "summary.csv", keep_str=lists),
                "waveforms": read_csv(d / "waveforms.csv"),
            }
            if (d / "network.toml").exists():                         # circuit layout (networkPlot)
                data[name]["network"] = tomllib.loads((d / "network.toml").read_text())
    d = results / "02_bias_sweep"
    if (d / "meta.toml").exists():
        data["02_bias_sweep"] = {
            "meta": tomllib.loads((d / "meta.toml").read_text()),
            "grid": read_csv(d / "grid.csv"),
        }
    return data


def main():
    results = Path(sys.argv[1] if len(sys.argv) > 1 else "results")
    out = Path(sys.argv[2] if len(sys.argv) > 2 else "public")
    out.mkdir(parents=True, exist_ok=True)
    data = load(results)
    if not data:
        sys.exit(f"no benchmark results under {results}")

    # compact waveforms: one record per delta with column arrays
    for tp in (data.get("01_two_pulse_delay"), data.get("03_feedforward_chain"), data.get("04_crossfed_chain"), data.get("05_crossfed_matrix")):
        if not tp:
            continue
        waves = {}
        for r in tp.pop("waveforms"):
            key = "single" if r["delta_ns"] == "inf" else f'{r["delta_ns"]:g}'
            w = waves.setdefault(key, {})
            # every column but delta_ns: t_ns -> t, gate_uA -> gate, t0_gate_uA -> t0_gate, ...
            for c, v in r.items():
                if c != "delta_ns":
                    w.setdefault(c.rsplit("_", 1)[0], []).append(round(v, 4))
        tp["waves"] = waves

    template = (ROOT / "template.html").read_text()
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    page = template.replace("/*__DATA__*/null", payload)
    pipeline = next((b["meta"]["provenance"].get("ci_pipeline") for b in data.values()
                     if "ci_pipeline" in b["meta"]["provenance"]), None)
    page = page.replace("__SUBTITLE__", html.escape(
        f"CI pipeline {pipeline}" if pipeline else "local run"))
    (out / "index.html").write_text(page)

    if results.resolve() != (out / "data").resolve():
        shutil.copytree(results, out / "data", dirs_exist_ok=True)
    print(f"wrote {out / 'index.html'} ({', '.join(data)})")


if __name__ == "__main__":
    main()
