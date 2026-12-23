"""Height-shift diagnosis: summary of swap.py. usage: analyze_swap.py <dir of swap/*.json> <out tsv>"""
import glob, json, math, statistics as st, sys
rows = [json.load(open(f)) for f in sorted(glob.glob(sys.argv[1] + "/*.json"))]
SHARP = {"H3K4me3", "H3K4me2", "H3K27ac", "H3K9ac"}
ARMS = ["base_s1", "base_s2", "xs_ms", "xs_mi", "embed", "dna", "coarsefx", "big"]
out = ["set\trun\tn\tvariant\tr_core_minus_seed0\tr_rendered_minus_seed0\tse_r_rendered\tbest_slope_median\tseed0_best_slope_median\tlog_mse_ratio_to_seed0\tse_log_mse"]
for sname, sel in (("all", lambda r: True), ("sharp active", lambda r: r["assay"] in SHARP)):
    for a in ARMS:
        rr = [r for r in rows if sel(r) and a in r["variants"]]
        if not rr:
            continue
        for label, key in (("as trained", a), ("seed 0 order, heights of this run", f"base_s0_as_{a}"),
                           ("order of this run, heights of seed 0", f"{a}_as_base_s0")):
            d = lambda f: [r["variants"][key][f] - r["variants"]["base_s0"][f] for r in rr]
            lm = [math.log(r["variants"][key]["mse_over_var"] / r["variants"]["base_s0"]["mse_over_var"]) for r in rr]
            se = lambda v: st.stdev(v) / math.sqrt(len(v)) if len(v) > 1 else float("nan")
            out.append("\t".join([sname, a, str(len(rr)), label, f"{st.mean(d('r_core')):+.4f}", f"{st.mean(d('r')):+.4f}",
                f"{se(d('r')):.4f}", f"{st.median(r['variants'][key]['best_slope'] for r in rr):.3f}",
                f"{st.median(r['variants']['base_s0']['best_slope'] for r in rr):.3f}", f"{st.mean(lm):+.3f}", f"{se(lm):.3f}"]))
el = [r["elasticity_top1"] for r in rows]
dd = [e["median"] for e in el if e["dedup_render"]]
out.append(f"# elasticity of expected counts to the core at the top 1% of core bins, baseline seed 0: experiments with the deduplication render {len(dd)} of {len(el)}; median of medians {st.median(dd):.3f}; range {min(dd):.3f} to {max(dd):.3f}; without the render: {sorted(set(round(e['median'],3) for e in el if not e['dedup_render']))}")
open(sys.argv[2], "w").write("\n".join(out) + "\n")
print(len(rows))
