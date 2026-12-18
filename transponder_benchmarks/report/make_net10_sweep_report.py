#!/usr/bin/env python3
"""Report for a net10_sweep.jl run: criticality metrics over delay range × Ib1, per noise level.

    uv run --python 3.12 report/make_net10_sweep_report.py [sweep_dir] [out_dir]
    (defaults: results/net10_sweep public_net10_sweep)

NEW FILE. Reads sweep_dir/sweep.csv (and the first point's meta.toml for the settings) and writes
out_dir/index.html: heatmaps (rows = delay range, columns = Ib1) and line plots (metric vs Ib1, one
line per delay range) of the branching ratio, susceptibility, d2 and the activity measures, for a
chosen σ. Each point's own report: make_net10_report.py results/<sweep>/<point>. Standard library only.
"""
import csv
import json
import sys
import tomllib
from pathlib import Path


def num(v):
    try:
        x = float(v)
        return x if x == x and abs(x) != float("inf") else None
    except (ValueError, TypeError):
        return None


def main():
    sdir = Path(sys.argv[1] if len(sys.argv) > 1 else "results/net10_sweep")
    odir = Path(sys.argv[2] if len(sys.argv) > 2 else "public_net10_sweep")
    with open(sdir / "sweep.csv", newline="") as f:
        rows = [{k: (num(v) if k != "" else v) for k, v in r.items()} for r in csv.DictReader(f)]
    if not rows:
        sys.exit(f"{sdir}/sweep.csv has no rows yet")
    meta = {}
    for p in sorted(sdir.iterdir()):
        if (p / "meta.toml").is_file():
            with open(p / "meta.toml", "rb") as f:
                meta = tomllib.load(f)
            break
    settings = {
        "points": len({(r["d_min_ns"], r["d_max_ns"], r["ib1_uA"]) for r in rows}),
        "realizations": meta.get("realizations"), "T_ns": meta.get("T_ns"), "dt_ps": meta.get("dt_ps"),
        "bin_ns": meta.get("bin_ns"), "d2_order": meta.get("d2_order"),
        "spectral_radius": meta.get("spectral_radius"), "rho_target": meta.get("rho_target"),
        "out_degree": meta.get("graph", {}).get("out_degree"), "ib2": meta.get("cell", {}).get("Ib2_uA"),
        "noise": meta.get("noise", {}).get("on"), "tau_ps": meta.get("noise", {}).get("tau_ps"),
    }
    odir.mkdir(parents=True, exist_ok=True)
    html = TEMPLATE.replace("/*DATA*/null", json.dumps({"rows": rows, "settings": settings}))
    (odir / "index.html").write_text(html)
    print(f"wrote {odir / 'index.html'} ({len(rows)} rows)")


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>10T network sweep: criticality metrics</title>
<style>
body{font:14px/1.45 system-ui,-apple-system,sans-serif;margin:24px auto;max-width:1150px;padding:0 16px;color:#1d1d1f}
h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;margin:28px 0 6px}
.note{color:#555;font-size:13px;max-width:900px}
.ctl{display:flex;gap:18px;flex-wrap:wrap;margin:14px 0;align-items:center}
select{font:inherit;padding:3px 6px}
table.set{border-collapse:collapse;font-size:13px}table.set td{padding:2px 10px 2px 0}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(540px,1fr));gap:18px}
.card{border:1px solid #ddd;border-radius:8px;padding:10px 12px}
.card h3{font-size:14px;margin:0 0 2px}.card .sub{font-size:12px;color:#666;margin-bottom:4px}
svg text{font:11px system-ui,sans-serif;fill:#333}
#tip{position:fixed;pointer-events:none;background:#fff;border:1px solid #999;border-radius:4px;padding:4px 7px;font-size:12px;display:none;box-shadow:0 1px 4px #0002}
</style></head><body>
<h1>10-transponder network sweep: is it near criticality?</h1>
<p class="note">Each point is one network (all-to-all, W rescaled to spectral radius 1, delays drawn uniformly in the
range shown; the same random draw, rescaled, for every range) run with independent band-limited Ib1 noise of std σ
and no initial pulse. Pick σ and a metric; every point's own report is in its folder of the sweep.</p>
<table class="set" id="settings"></table>
<div class="ctl"><label>Noise σ (µA) <select id="sig"></select></label>
<label>Heatmap colour <select id="metric"></select></label></div>
<h2>Heatmap: delay range × Ib1</h2>
<div class="card"><h3 id="hmTitle"></h3><div class="sub" id="hmSub"></div><svg id="hm"></svg></div>
<h2>Each metric against Ib1, one line per delay range</h2>
<div class="grid" id="lines"></div>
<h2>How the metrics are computed</h2>
<p class="note"><b>Branching ratio m</b>: causal. A spike of node j is a child of node i's spike when i's pulse reached j
within −1…+3 ns before it (link delay D[i,j]); m = children per spike. Spikes with no parent are spontaneous
(noise); an avalanche is a spontaneous spike and all its descendants. Critical: m = 1.<br>
<b>Population activity</b> ρ(t): fraction of the nodes that spiked in each bin (bin and order below).<br>
<b>Susceptibility</b> χ = N·(⟨ρ²⟩ − ⟨ρ⟩²), and χ<sub>norm</sub> = χ/⟨ρ⟩ (Williams-García et al. 2014), per realization,
averaged. Both peak at the critical point.<br>
<b>d2</b>: port of calc_d2v1_loc from test_d2_crt.py: z-score ρ, Yule–Walker AR(order) kernel φ,
d2 = (1 − Σφ)/√order. 0 = critical (unit root); white noise = 1/√order. Realizations with no spikes are left out.</p>
<div id="tip"></div>
<script>
const DATA=/*DATA*/null;
const M=[["branching_ratio","Branching ratio m (causal)",1],["susceptibility","Susceptibility χ = N·Var(ρ)",0],
["susceptibility_norm","Susceptibility χ/⟨ρ⟩",0],["d2","d2 (0 = critical)",0],["mean_rho","Mean activity ⟨ρ⟩",0],
["frac_spontaneous","Fraction of spikes spontaneous",0],["mean_avalanche_size","Mean avalanche size",0],
["max_avalanche_size","Largest avalanche",0],["spikes_per_node_per_ns","Spikes per node per ns",0],
["frac_time_active","Fraction of time active",0],
["frac_active_at_end","Runs still active at the end (self-sustained)",0],["median_burst_ns","Median burst length (ns)",0]];
const rows=DATA.rows,S=DATA.settings;
const uniq=a=>[...new Set(a)].sort((x,y)=>x-y);
const sigs=uniq(rows.map(r=>r.sigma_uA)),ibs=uniq(rows.map(r=>r.ib1_uA));
const drs=[...new Map(rows.map(r=>[r.d_min_ns+"-"+r.d_max_ns,[r.d_min_ns,r.d_max_ns]])).values()].sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
const dlab=d=>`${d[0]}–${d[1]} ns`;
const get=(d,ib,s,k)=>{const r=rows.find(r=>r.d_min_ns==d[0]&&r.d_max_ns==d[1]&&r.ib1_uA==ib&&r.sigma_uA==s);return r?r[k]:undefined};
document.getElementById("settings").innerHTML=[["Grid points",S.points],["Realizations × length",`${S.realizations} × ${S.T_ns} ns`],
["dt",S.dt_ps+" ps"],["Spectral radius",S.spectral_radius!=null?(+S.spectral_radius).toFixed(3)+" (target "+S.rho_target+")":""],
["Out-degree",S.out_degree],["Ib2",S.ib2+" µA"],["Noise on",`${S.noise}, τ = ${S.tau_ps} ps`],
["Activity bin, d2 order",`${S.bin_ns} ns, ${S.d2_order}`]].map(([a,b])=>`<tr><td>${a}</td><td><b>${b??""}</b></td></tr>`).join("");
const sel=(id,opts,def)=>{const e=document.getElementById(id);e.innerHTML=opts.map(([v,t])=>`<option value="${v}">${t}</option>`).join("");if(def!=null)e.value=def;e.onchange=draw;return e};
const sigSel=sel("sig",sigs.map(s=>[s,s]),sigs[Math.floor(sigs.length/2)]);
const metSel=sel("metric",M.map(m=>[m[0],m[1]]),"branching_ratio");
const tip=document.getElementById("tip");
function showTip(ev,html){tip.innerHTML=html;tip.style.display="block";tip.style.left=(ev.clientX+12)+"px";tip.style.top=(ev.clientY+12)+"px"}
function hideTip(){tip.style.display="none"}
const VIR=["#440154","#482878","#3e4a89","#31688e","#26828e","#1f9e89","#35b779","#6ece58","#b5de2b","#fde725"];
function col(t){t=Math.max(0,Math.min(1,t));const i=t*(VIR.length-1),a=Math.floor(i),b=Math.min(a+1,VIR.length-1),f=i-a;
const h=c=>[1,3,5].map(k=>parseInt(c.substr(k,2),16));const A=h(VIR[a]),B=h(VIR[b]);return`rgb(${A.map((x,j)=>Math.round(x+(B[j]-x)*f)).join(",")})`}
const fmt=v=>v==null?"–":Math.abs(v)>=100?v.toFixed(0):Math.abs(v)>=1?v.toFixed(2):v.toPrecision(3);
const NS="http://www.w3.org/2000/svg";
function el(p,tag,at,txt){const e=document.createElementNS(NS,tag);for(const k in at)e.setAttribute(k,at[k]);if(txt!=null)e.textContent=txt;p.appendChild(e);return e}
function heat(){
  const s=+sigSel.value,k=metSel.value,lab=M.find(m=>m[0]==k)[1],svg=document.getElementById("hm");svg.innerHTML="";
  const cw=Math.max(46,Math.min(64,900/ibs.length)),ch=34,L=90,T=10,W=L+cw*ibs.length+90,H=T+ch*drs.length+40;
  svg.setAttribute("width",W);svg.setAttribute("height",H);
  const vals=[];drs.forEach(d=>ibs.forEach(ib=>{const v=get(d,ib,s,k);if(v!=null)vals.push(v)}));
  let lo=Math.min(...vals),hi=Math.max(...vals);if(k=="branching_ratio"){lo=Math.min(lo,0.8);hi=Math.max(hi,1)}if(!(hi>lo)){hi=lo+1}
  const rev=k=="d2"||k=="frac_spontaneous";
  document.getElementById("hmTitle").textContent=`${lab}, σ = ${s} µA`;
  document.getElementById("hmSub").textContent=(rev?"Lighter = lower (closer to critical). ":"Lighter = higher. ")+"Blank = no spikes in any realization.";
  drs.forEach((d,i)=>{el(svg,"text",{x:L-8,y:T+ch*i+ch/2+4,"text-anchor":"end"},dlab(d));
    ibs.forEach((ib,j)=>{const v=get(d,ib,s,k),x=L+cw*j,y=T+ch*i;
      const r=el(svg,"rect",{x:x+1,y:y+1,width:cw-2,height:ch-2,rx:3,fill:v==null?"#f2f2f2":col(rev?(hi-v)/(hi-lo):(v-lo)/(hi-lo))});
      if(v!=null){const t=rev?(hi-v)/(hi-lo):(v-lo)/(hi-lo);el(svg,"text",{x:x+cw/2,y:y+ch/2+4,"text-anchor":"middle",style:`fill:${t>0.6?"#222":"#fff"};font-size:10px`},fmt(v))}
      const g=k2=>fmt(get(d,ib,s,k2));
      r.addEventListener("mousemove",ev=>showTip(ev,`<b>${dlab(d)}, Ib1 ${ib}, σ ${s}</b><br>m ${g("branching_ratio")} · χ ${g("susceptibility")} · χ/⟨ρ⟩ ${g("susceptibility_norm")}<br>d2 ${g("d2")} ± ${g("d2_sd")} (${g("d2_realizations")} runs) · ⟨ρ⟩ ${g("mean_rho")}<br>spontaneous ${g("frac_spontaneous")} · max avalanche ${g("max_avalanche_size")}`));
      r.addEventListener("mouseleave",hideTip)})});
  ibs.forEach((ib,j)=>el(svg,"text",{x:L+cw*j+cw/2,y:T+ch*drs.length+15,"text-anchor":"middle"},ib));
  el(svg,"text",{x:L+cw*ibs.length/2,y:T+ch*drs.length+32,"text-anchor":"middle"},"Ib1 (µA)");
}
const LC=["#2a6fdb","#e0663a","#2b9e5a","#9b51c9","#c9a227","#d1477a","#5a6b7d"];
function lines(){
  const s=+sigSel.value,box=document.getElementById("lines");box.innerHTML="";
  M.forEach(([k,lab])=>{
    const c=document.createElement("div");c.className="card";c.innerHTML=`<h3>${lab}</h3>`;box.appendChild(c);
    const svg=el(c,"svg",{width:520,height:230}),L=52,R=12,T=8,B=36,W=520-L-R,H=230-T-B;
    const pts=drs.map(d=>ibs.map(ib=>[ib,get(d,ib,s,k)]).filter(p=>p[1]!=null));
    const ys=pts.flat().map(p=>p[1]);if(!ys.length){el(svg,"text",{x:L,y:40},"no data at this σ");return}
    let y0=Math.min(...ys),y1=Math.max(...ys);if(k=="branching_ratio"){y1=Math.max(y1,1.02)}if(k=="d2")y0=Math.min(0,y0);if(y1==y0)y1=y0+1;
    const pad=(y1-y0)*0.06;y0-=pad;y1+=pad;
    const X=v=>L+(v-ibs[0])/((ibs[ibs.length-1]-ibs[0])||1)*W,Y=v=>T+H-(v-y0)/(y1-y0)*H;
    for(let i=0;i<=4;i++){const v=y0+(y1-y0)*i/4;el(svg,"line",{x1:L,x2:L+W,y1:Y(v),y2:Y(v),stroke:"#eee"});el(svg,"text",{x:L-5,y:Y(v)+4,"text-anchor":"end"},fmt(v))}
    ibs.forEach((ib,j)=>{if(ibs.length<9||j%2==0)el(svg,"text",{x:X(ib),y:T+H+14,"text-anchor":"middle"},ib)});
    el(svg,"text",{x:L+W/2,y:T+H+30,"text-anchor":"middle"},"Ib1 (µA)");
    if(k=="branching_ratio")el(svg,"line",{x1:L,x2:L+W,y1:Y(1),y2:Y(1),stroke:"#888","stroke-dasharray":"4 3"});
    if(k=="d2"&&S.d2_order){const wn=1/Math.sqrt(S.d2_order);if(wn<y1){el(svg,"line",{x1:L,x2:L+W,y1:Y(wn),y2:Y(wn),stroke:"#bbb","stroke-dasharray":"2 3"});el(svg,"text",{x:L+W-2,y:Y(wn)-3,"text-anchor":"end",style:"fill:#999"},"white noise")}}
    pts.forEach((p,i)=>{if(!p.length)return;el(svg,"polyline",{points:p.map(q=>X(q[0])+","+Y(q[1])).join(" "),fill:"none",stroke:LC[i%LC.length],"stroke-width":2});
      p.forEach(q=>{const cc=el(svg,"circle",{cx:X(q[0]),cy:Y(q[1]),r:3.5,fill:LC[i%LC.length]});
        cc.addEventListener("mousemove",ev=>showTip(ev,`${dlab(drs[i])}, Ib1 ${q[0]}: <b>${fmt(q[1])}</b>`));cc.addEventListener("mouseleave",hideTip)})});
    const lg=document.createElement("div");lg.style.fontSize="12px";
    lg.innerHTML=drs.map((d,i)=>`<span style="margin-right:12px"><span style="display:inline-block;width:14px;height:3px;background:${LC[i%LC.length]};vertical-align:middle;margin-right:4px"></span>${dlab(d)}</span>`).join("");c.appendChild(lg);
  });
}
function draw(){heat();lines()}
draw();
</script></body></html>
"""

if __name__ == "__main__":
    main()
