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
<h1 id="t"></h1><p class="note" id="s"></p><p class="note" id="m"></p><p class="note">Drag to rotate, scroll to zoom, hover for values. Double-click to reset the view.</p>
<div id="plot"></div>
<script>
const D=/*DATA*/null;
document.getElementById("t").textContent=D.title;document.getElementById("s").textContent=D.sub;
// colour: a viridis-reversed scale whose first 80% covers d2 in [0, 0.2], so the low (near-critical) end shows detail
const V=["#fde725","#b5de2b","#6ece58","#35b779","#1f9e89","#26828e","#31688e","#3e4a89","#482878","#440154"];
const zs=D.z.flat().filter(v=>v!=null), zmax=Math.max(...zs), cmax=Math.max(zmax,0.25), cmin=Math.floor(Math.min(...zs)*100)/100, knee=(0.2-cmin)/(cmax-cmin);
const cs=V.map((c,i)=>{const t=i/(V.length-1);const u=i==0?0:i==V.length-1?1:(t<=0.8?knee*t/0.8:knee+(1-knee)*(t-0.8)/0.2);return[+Math.min(1,Math.max(0,u)).toFixed(6),c]});
const tv=[cmin,0.025,0.05,0.075,0.1,0.125,0.15,0.175,0.2,0.3,0.4,0.5,0.6].filter((v,i)=>v<=cmax&&(i==0||v>cmin+0.01));
// minimum
let mi=0,mj=0,mv=Infinity;D.z.forEach((r,i)=>r.forEach((v,j)=>{if(v!=null&&v<mv){mv=v;mi=i;mj=j}}));
const dx=D.x.length>1?D.x[1]-D.x[0]:1;
const line=(a,b,sz)=>({show:true,start:a,end:b,size:sz,color:"#111",width:2,highlight:false});
Plotly.newPlot("plot",[
 {type:"surface",x:D.x,y:D.y,z:D.z,text:D.hover,hoverinfo:"text",colorscale:cs,cmin:cmin,cmax:cmax,
  colorbar:{title:{text:"d2"},tickvals:tv,len:0.85},
  contours:{x:line(D.x[0],D.x[D.x.length-1]+dx/2,dx),y:line(0,D.y.length-1,1),z:{show:true,start:0.025,end:0.2,size:0.025,color:"#fff",width:2,highlight:false}},
  lighting:{ambient:0.85,diffuse:0.45,specular:0.05,roughness:0.9,fresnel:0.05},lightposition:{x:-1e5,y:-1e5,z:2e5}},
 {type:"scatter3d",mode:"markers+text",x:[D.x[mj]],y:[D.y[mi]],z:[mv+0.008],marker:{size:8,color:"#e00",line:{color:"#fff",width:1.5}},
  text:[`min d2 = ${mv.toFixed(3)}`],textposition:"top center",textfont:{color:"#c00",size:13},
  hovertext:[`MINIMUM<br>${D.hover[mi][mj]}`],hoverinfo:"text",showlegend:false}],
 {margin:{l:0,r:0,t:10,b:0},scene:{xaxis:{title:{text:"Ib1 (µA)"}},
  yaxis:{title:{text:"delay range"},tickvals:D.y,ticktext:D.ylab},zaxis:{title:{text:"d2"}},
  camera:{eye:{x:-1.6,y:-1.5,z:0.9}},aspectmode:"manual",aspectratio:{x:1.6,y:1.1,z:0.8}}},{responsive:true});
document.getElementById("m").textContent=`Red dot: minimum d2 = ${mv.toFixed(3)} at Ib1 = ${D.x[mj]} µA, delays ${D.ylab[mi]}. Black lines: the sweep grid (one line per Ib1 value and per delay range). White lines: d2 contours every 0.025 up to 0.2. The colour scale starts at the lowest d2 (${cmin.toFixed(2)}) and spends 80% of its range between there and 0.2.`;
</script></body></html>"""

if __name__ == "__main__":
    main()
