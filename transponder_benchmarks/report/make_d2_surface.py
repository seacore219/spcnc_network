#!/usr/bin/env python3
"""Rotatable 3D surface of d2 over Ib1 × delay range, at one noise level, from a net10_sweep.jl run.

    uv run --python 3.12 report/make_d2_surface.py results/net10_sweep_fine public_d2_surface [--sigma 0.6] [--inline plotly.min.js]

NEW FILE. Reads <sweep_dir>/sweep.csv and writes <out_dir>/index.html: a Plotly surface you can
drag to rotate, scroll to zoom and hover for values (d2 ± sd, runs used, χ/⟨ρ⟩, ⟨ρ⟩, m). Delay
ranges go on one axis, ordered by mean delay. The page loads plotly.js 4.3.1 from cdn.jsdelivr.net, so it needs
an internet connection; with --inline PATH (a local plotly.min.js, e.g. from the npm package
plotly.js-dist-min) the library is embedded and the page works offline. Standard library only.
"""
import argparse
import csv
import json
from pathlib import Path

CDN = "https://cdn.jsdelivr.net/npm/plotly.js-dist-min@4.3.1/plotly.min.js"


def num(v):
    try:
        x = float(v)
        return x if x == x else None
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sweep_dir", nargs="?", default="results/net10_sweep_fine")
    ap.add_argument("out_dir", nargs="?", default="public_d2_surface")
    ap.add_argument("--sigma", type=float, default=0.6, help="noise level to plot, µA (default 0.6)")
    ap.add_argument("--inline", metavar="PLOTLY_JS", help="embed this plotly.min.js instead of loading the CDN")
    a = ap.parse_args()

    with open(Path(a.sweep_dir) / "sweep.csv", newline="") as f:
        rows = [r for r in csv.DictReader(f) if abs(num(r["sigma_uA"]) - a.sigma) < 1e-9]
    if not rows:
        raise SystemExit(f"no rows with sigma_uA = {a.sigma} in {a.sweep_dir}/sweep.csv")
    ds = sorted({(num(r["d_min_ns"]), num(r["d_max_ns"])) for r in rows}, key=lambda d: (d[0] + d[1]) / 2)
    ibs = sorted({num(r["ib1_uA"]) for r in rows})
    idx = {(num(r["d_min_ns"]), num(r["d_max_ns"]), num(r["ib1_uA"])): r for r in rows}
    cell = lambda d, ib, k: num(idx[(d[0], d[1], ib)][k]) if (d[0], d[1], ib) in idx else None
    z = [[cell(d, ib, "d2") for ib in ibs] for d in ds]
    hover = [[(f"Ib1 {ib:g} µA, delays {d[0]:g}–{d[1]:g} ns<br>d2 = {fmt(cell(d, ib, 'd2'))} ± {fmt(cell(d, ib, 'd2_sd'))}"
               f" ({fmt(cell(d, ib, 'd2_realizations'), 0)} runs)<br>χ/⟨ρ⟩ = {fmt(cell(d, ib, 'susceptibility_norm'))}"
               f", ⟨ρ⟩ = {fmt(cell(d, ib, 'mean_rho'))}<br>m = {fmt(cell(d, ib, 'branching_ratio'))}"
               f", runs active at end = {fmt(cell(d, ib, 'frac_active_at_end'))}") for ib in ibs] for d in ds]
    nreal = num(rows[0]["realizations"])
    data = {"x": ibs, "y": list(range(len(ds))), "ylab": [f"{p:g}–{q:g} ns" for p, q in ds], "z": z, "hover": hover,
            "title": f"d2 over Ib1 × delay range, Ib1 noise σ = {a.sigma:g} µA",
            "sub": f"10 transponders, all-to-all, ρ(W) = 1; {nreal:g} runs per point; 0 = critical, white noise = 1/√10 ≈ 0.32"}
    lib = f"<script>{Path(a.inline).read_text()}</script>" if a.inline else f'<script src="{CDN}"></script>'
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    (out / "index.html").write_text(PAGE.replace("/*LIB*/", lib).replace("/*DATA*/null", json.dumps(data)))
    print(f"wrote {out / 'index.html'}")


def fmt(v, nd=3):
    return "–" if v is None else (f"{v:.{nd}f}" if nd else f"{v:.0f}")


PAGE = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>d2 surface</title>
<style>body{font:14px system-ui,-apple-system,sans-serif;margin:16px;color:#1d1d1f}h1{font-size:19px;margin:0}
.note{color:#555;font-size:13px;margin:4px 0 0}#plot{width:100%;height:82vh}</style>/*LIB*/</head><body>
<h1 id="t"></h1><p class="note" id="s"></p><p class="note">Drag to rotate, scroll to zoom, hover for values. Double-click to reset the view.</p>
<div id="plot"></div>
<script>
const D=/*DATA*/null;
document.getElementById("t").textContent=D.title;document.getElementById("s").textContent=D.sub;
Plotly.newPlot("plot",[{type:"surface",x:D.x,y:D.y,z:D.z,text:D.hover,hoverinfo:"text",colorscale:"Viridis",reversescale:true,
  colorbar:{title:{text:"d2"}}}],
 {margin:{l:0,r:0,t:10,b:0},scene:{xaxis:{title:{text:"Ib1 (µA)"}},
  yaxis:{title:{text:"delay range"},tickvals:D.y,ticktext:D.ylab},zaxis:{title:{text:"d2"}},
  camera:{eye:{x:-1.6,y:-1.5,z:0.9}},aspectmode:"manual",aspectratio:{x:1.6,y:1.1,z:0.8}}},{responsive:true});
</script></body></html>"""

if __name__ == "__main__":
    main()
