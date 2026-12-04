"""Ratios from probe_out/{val,blind}/<track>.json (oc_probe.py). cpl = 1 + read_length/25."""
import json, glob, numpy as np
cpl = lambda rl: 1 + rl / 25
for f in sorted(glob.glob("probe_out/val/*.json")) + sorted(glob.glob("probe_out/blind/*.json")):
    if f.endswith("pearson_stats.json"): continue
    j = json.load(open(f)); a = j["arms"]; o = a["own"]; t = f.split("/")[-1][:-5]
    print(f"\n{t} {j['assay']} own: {o['depth_reads']/1e6:.0f}M pe {o['run_type_pe']} rl {o['read_length']:.0f}; pred/obs {o['pred_over_obs_total']:.3f}")
    for k, v in a.items():
        dr = v["depth_reads"] / o["depth_reads"]; tr = v["total"] / o["total"]
        phys = dr * cpl(v["read_length"]) / cpl(o["read_length"])
        print(f"  {k:14s} depth x{dr:6.2f} total x{tr:6.2f} total/depth {tr/dr:5.2f} total/(depth*cpl) {tr/phys:5.2f}"
              f" max x{v['max']/o['max']:6.2f} q999 x{v['q999']/o['q999']:6.2f} eta999 {v['eta_q999']:5.2f}"
              f" r_obs {v['pearson_obs']:.3f} top0.1% {v['rescaled_top01pct_ratio']:.2f} top1% {v['rescaled_top1pct_ratio']:.2f} nmse {v['rescaled_nmse']:.3f}")
