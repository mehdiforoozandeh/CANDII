"""Summarize generator round 1 (t412 plan v6, C22): writes QC2.md and qc2.json in this folder
from <set>/qc2.json of the arms (pulled by runall.sh) and the v4_small / v5_small scores of
cruxvault/results/t412_qc2_sets. Standard library only. Run: python3 summarize.py"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "t412_qc2_sets"
DEFAULT = "v6_r1"
ARMS = {"v6_r1": "library variation on (fitted), seed 1",
        "v6_r1_avg": "Average alone (library variation off), seed 1",
        "v6_r1_avg_s6": "Average alone (library variation off), seed 6 (seed-noise replicate)"}
STATS = ["acf_25bp", "acf_100bp", "acf_1kb", "acf_10kb", "acf_100kb", "top1_share", "gc_slope",
         "map_slope", "w1_log1p_cpm_25bp", "w1_log1p_cpm_1kb", "pearson_log1p_cpm_1kb"]
TERM = {  # the generator term that most likely moves each statistic (SYNTHGEN.md, Version 6)
    "acf_25bp": "NB noise trend and fragment extension (bin-to-bin smoothness)",
    "acf_100bp": "fragment extension and peak width of the Average",
    "acf_1kb": "peak width of the Average and library peak-height field",
    "acf_10kb": "library variation domain field (field_logsd, field_scale_bp)",
    "acf_100kb": "library variation domain field (field_logsd, field_scale_bp)",
    "top1_share": "enrichment / signal-to-noise (library.enrich_logsd, lab.snr)",
    "gc_slope": "GC bias terms (lab.gc_lin, platform.gc_lin, gc_quad)",
    "map_slope": "mappability terms (map.* MAPQ and read-length strata)",
    "w1_log1p_cpm_25bp": "NB noise at 25 bp and signal-to-noise (value distribution)",
    "w1_log1p_cpm_1kb": "signal-to-noise and library variation (1 kb value distribution)",
    "pearson_log1p_cpm_1kb": "library variation around the Average (between-cell similarity)",
}


def load(s):
    p = HERE / s / "qc2.json"
    return json.loads(p.read_text()) if p.exists() else None


def stats_of(a):
    L = a["layers"]
    st = dict(L["marginals"].get("stats", {}))
    if "p_adj" in L["correlation"]:
        st["pearson_log1p_cpm_1kb"] = L["correlation"]
    return st


def fails(a):
    return [(k, v) for k, v in stats_of(a).items() if v.get("status") == "fail"]


def f(x, d=3):
    return "n/a" if x is None else (f"{x:.{d}f}" if isinstance(x, float) else str(x))


def passing(q, hw_only):
    return [a for a, e in q["assays"].items() if e["pass"] and (e["high_weight"] or not hw_only)]


def main():
    Q = {s: load(s) for s in ARMS}
    Q = {s: q for s, q in Q.items() if q}
    q0 = Q[DEFAULT]
    hw = q0["high_weight"]
    old = {s: json.loads((OLD / s / "qc2.json").read_text()) for s in ("v4_small", "v5_small")}
    L = ["# Generator version 6, round 1: QC v2 (set-level check)", ""]
    L += ["Sets (Solar `/project/compbio-lab/mfa76/t412/synth/<set>`), chr21 only, 18 cells, 2 "
          "views, 3 extra assays per cell, arms depth0.50, depth0.25, depth0.125, mapq0, nodedup, "
          "allocation `tools/t412/fits/allocation.json`, priors `tools/t412/priors_v6_r1.json` "
          "(no component unwired). The QC v2 check: `tools/t412/realism2.py` with the calibrated "
          "set-level rule (held-out real pass rate 0.892, alpha 0.10; "
          "`cruxvault/results/t412_qc2_sets/CALIBRATION_S.md`).", ""]
    L += ["## Arms", "", "| set | arm | gate | high-weight passing (of 8) | all passing | "
          "failing high-weight assays | failed components |", "|---|---|---|---|---|---|---|"]
    for s, q in Q.items():
        g = q["gate"]
        L.append(f"| {s} | {ARMS[s]} | {g['status']} | {len(passing(q, True))} | "
                 f"{len(passing(q, False))} of {len(q['assays'])} | "
                 f"{', '.join(g['failing_assays']) or 'none'} | "
                 f"{', '.join(g['failed_components']) or 'none'} |")
    L += ["", "Failing (high-weight assay, statistic) pairs, of 88; covariate-effect statistics "
          "failing, of those testable; count model, share of the mean grid inside the real band "
          "(mean over the 8 high-weight assays):", "",
          "| set | failing pairs | depth0.50 | depth0.25 | depth0.125 | nodedup | mapq0 | readlen | "
          "count model in-band |", "|---|---|---|---|---|---|---|---|---|"]
    for s, q in Q.items():
        nf = sum(len(fails(q["assays"][a])) for a in hw)
        ef = json.loads((HERE / s / "effects.json").read_text())["covariates"]
        cm = json.loads((HERE / s / "countmodel.json").read_text())["assays"]
        cells = []
        for k in ("depth0.50", "depth0.25", "depth0.125", "nodedup", "mapq0", "readlen"):
            xs = [x for c in ef[k].get("classes", {}).values() for x in c.get("stats", {}).values()
                  if x.get("status") in ("pass", "fail")]
            cells.append(f"{sum(x['status'] == 'fail' for x in xs)}/{len(xs)}")
        fin = sum(cm[a]["frac_grid_in"] for a in hw) / len(hw)
        L.append(f"| {s} | {nf} | " + " | ".join(cells) + f" | {fin:.2f} |")
    L += ["", "Smallest adjusted p per high-weight assay (min over the 11 statistics; the assay "
          "fails a statistic when its adjusted p <= 0.10):", "",
          "| assay | " + " | ".join(Q) + " |", "|---|" + "---|" * len(Q)]
    for a in hw:
        L.append(f"| {a} | " + " | ".join(f(min((v['p_adj'] for v in stats_of(q['assays'][a]).values()
                                                 if v.get('p_adj') is not None), default=None))
                                          for q in Q.values()) + " |")
    L += ["", "## Failing statistics per arm (assay: statistic adjusted p, synthetic median vs "
          "real median)", ""]
    for s, q in Q.items():
        L.append(f"**{s}**")
        L.append("")
        for a in sorted(q["assays"]):
            fl = fails(q["assays"][a])
            if fl:
                L.append(f"- {a}{' (high-weight)' if a in hw else ''}: " + "; ".join(
                    f"{k} {f(v['p_adj'])} ({f(v['syn_median'], 4)} vs {f(v['real_median'], 4)})"
                    for k, v in fl))
        L.append("")
    L += ["## Default arm (v6_r1): gate table per assay and layer", "",
          "| assay | high-weight | syn | gated | real | set log2 depth | validity | marginals | "
          "correlation | count model | pass |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for a, e in sorted(q0["assays"].items()):
        y = e["layers"]
        L.append(f"| {a} | {'yes' if e['high_weight'] else 'no'} | {e['n_syn']} | "
                 f"{e['n_syn_gated']} | {e['n_real']} | {f(e.get('set_log2_depth'), 2)} | "
                 f"{y['validity']['status']} | {y['marginals']['status']} | "
                 f"{y['correlation']['status']} | {y['count_model']['status']} | "
                 f"{'pass' if e['pass'] else 'fail'} |")
    L += ["", "## Covariate effects (qc2_effects.py score)", "",
          "| effect | " + " | ".join(Q) + " |", "|---|" + "---|" * len(Q)]
    for k in q0["effects"]:
        L.append(f"| {k} | " + " | ".join(q["effects"].get(k, "n/a") for q in Q.values()) + " |")
    L += ["", "## Allocation cells of the default arm", "",
          "| assay | run type | read length | lab | platform | in real support | syn | gated "
          "share |", "|---|---|---|---|---|---|---|---|"]
    for c in q0["cells"]:
        if c.get("weight") is not None and c["n_syn"]:
            L.append(f"| {c['assay']} | {c['run_type']} | {c['read_length']} | {c['lab']} | "
                     f"{c['platform']} | {'yes' if c['in_real_support'] else 'no'} | "
                     f"{c['n_syn']} | {f(c['gated_share'])} |")
    L += ["", "Only the 35 allocation cells are listed (the other setup cells are in the last "
          "table of v6_r1/QC2.md); the extrapolation count is in the line 'Ungated share' "
          "below. Tracks outside the real support are checked against real tracks at the "
          f"nearest settings (D27); share of tracks so checked: {f(q0.get('nearest_share'))}.", ""]
    L += ["## Comparison with the old sets under QC v2", "",
          "| set | high-weight passing (of 8) | all passing | gate |", "|---|---|---|---|"]
    for s, q in list(old.items()) + list(Q.items()):
        L.append(f"| {s} | {len(passing(q, True))} | {len(passing(q, False))} of "
                 f"{len(q['assays'])} | {q['gate']['status']} |")
    L += ["", "## Diagnosis (default arm)", "",
          "| assay | statistic | adjusted p | direction | size (syn median - real median, in "
          "real 5-95 % widths) | likely generator term |", "|---|---|---|---|---|---|"]
    for a in hw:
        for k, v in fails(q0["assays"][a]):
            w = (v["real_q95"] - v["real_q05"]) or None
            d = v["syn_median"] - v["real_median"]
            L.append(f"| {a} | {k} | {f(v['p_adj'])} | {'too high' if d > 0 else 'too low'} | "
                     f"{f(d / w if w else None, 2)} | {TERM.get(k, '')} |")
    if q0["gate"]["failed_components"]:
        L.append("")
        L.append("Failed covariate components: " + ", ".join(q0["gate"]["failed_components"]) +
                 ". The next round unwires each (plan: Outcome of each gate status).")
    L += ["", "## Known limits of the check", "",
          "- The check cannot tell H3K27me3, H3K36me3 or H3K27ac sets from H3K4me1 sets (power "
          "check, CALIBRATION_S.md). A pass in those assays says the set looks like one of these "
          "marks, not that it looks like the right one.",
          "- The value-distribution statistics compare tracks after thinning to one depth; they "
          "do not see sparsity at matched depth.",
          "- A real set fails at about 0.11 by construction (alpha 0.10 per assay), so one failing "
          "assay alone is weak evidence.", ""]
    L += ["## Analysis", "", "(written by hand below this line by the builder)", ""]
    out_md = HERE / "QC2.md"
    hand = ""
    if out_md.exists():
        t = out_md.read_text()
        if "<!-- hand -->" in t:
            hand = t.split("<!-- hand -->", 1)[1].split("<!-- /hand -->", 1)[0]
    L += ["<!-- hand -->" + hand + "<!-- /hand -->", ""]
    tail = (HERE / DEFAULT / "QC2.md").read_text().rstrip("\n").splitlines()[-4:]
    L += tail
    out_md.write_text("\n".join(L) + "\n")
    q = dict(q0)
    q["arms"] = {s: {"arm": ARMS[s], "gate": x["gate"]["status"],
                     "high_weight_passing": passing(x, True),
                     "all_passing": passing(x, False), "n_assays": len(x["assays"]),
                     "failing": {a: {k: v["p_adj"] for k, v in fails(e)}
                                 for a, e in x["assays"].items() if fails(e)},
                     "effects": x["effects"]} for s, x in Q.items()}
    (HERE / "qc2.json").write_text(json.dumps(q, indent=1) + "\n")
    print("\n".join(tail))


if __name__ == "__main__":
    main()
