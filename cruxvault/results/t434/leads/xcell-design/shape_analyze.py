"""Paired analysis of shape_long.tsv -> shape_paired.tsv, shape_by_group.tsv, shape_pe.tsv (stdout: summary)."""
import csv, math, sys
from collections import defaultdict
import numpy as np
HERE = __file__.rsplit("/", 1)[0]
rows = list(csv.DictReader(open(f"{HERE}/shape_long.tsv"), delimiter="\t"))
GROUP = {"H3K4me3": "sharp active", "H3K27ac": "sharp active", "H3K4me2": "sharp active", "H3K9ac": "sharp active",
         "H3K4me1": "broad active", "H3K36me3": "broad active", "H3K79me1": "broad active",
         "H3K79me2": "broad active", "H4K20me1": "broad active", "H3K27me3": "repressive",
         "H3K9me3": "repressive", "DNase-seq": "accessibility", "ATAC-seq": "accessibility"}
by = defaultdict(dict)
meta = {}
for r in rows:
    by[r["track"]][r["variant"]] = {k: float(r[k]) for k in ("r", "height_ratio", "best_slope", "r2_raw")}
    meta[r["track"]] = r
tracks = sorted(by)
VAR = ["model", "blend_0.625", "qm_0.625", "blend_0.25", "qm_0.25", "blend_0.0", "qm_0.0"]


def stat(d):
    d = np.asarray(d, float)
    return d.mean(), d.std(ddof=1) / math.sqrt(d.size) if d.size > 1 else float("nan"), int((d > 0).sum()), d.size


def val(t, v, m):
    x = by[t][v]
    if m == "r":
        return x["r"]
    if m == "r2_raw":
        return max(x["r2_raw"], -1.0)          # floored at -1, as the recipe's floored mean
    if m == "abs_log_slope":
        return abs(math.log(max(x["best_slope"], 1e-3)))
    raise KeyError(m)


sets = {"all 43": tracks}
for t in tracks:
    sets.setdefault(GROUP.get(meta[t]["assay"], "other acetylation and H2A.Z"), []).append(t)
sets["single-end 41"] = [t for t in tracks if meta[t]["run_type"].startswith("single")]
out = [["set", "n", "measure", "variant", "mean", "mean_minus_model", "se_paired", "n_better_than_model"]]
for s, ts in sets.items():
    for m in ("r", "r2_raw", "abs_log_slope"):
        for v in VAR:
            a = [val(t, v, m) for t in ts]
            d = [val(t, v, m) - val(t, "model", m) for t in ts]
            mu, se, npos, n = stat(d)
            better = npos if m != "abs_log_slope" else int((np.asarray(d) < 0).sum())
            out.append([s, n, m, v, f"{np.mean(a):.4f}", f"{mu:+.4f}", f"{se:.4f}", better])
open(f"{HERE}/shape_by_group.tsv", "w").write("\n".join("\t".join(map(str, r)) for r in out) + "\n")
# qm against its own blend: what the model's heights do to each blend
out2 = [["set", "n", "measure", "pair", "mean_diff", "se_paired", "n_qm_better"]]
for s, ts in sets.items():
    for m in ("r", "r2_raw", "abs_log_slope"):
        for w in ("0.625", "0.25", "0.0"):
            d = [val(t, f"qm_{w}", m) - val(t, f"blend_{w}", m) for t in ts]
            mu, se, npos, n = stat(d)
            better = npos if m != "abs_log_slope" else int((np.asarray(d) < 0).sum())
            out2.append([s, n, m, f"qm_{w} minus blend_{w}", f"{mu:+.4f}", f"{se:.4f}", better])
open(f"{HERE}/shape_paired.tsv", "w").write("\n".join("\t".join(map(str, r)) for r in out2) + "\n")
pe = [["track", "assay", "cell", "run_type", "variant", "r", "height_ratio", "best_slope", "r2_raw"]]
for t in tracks:
    if not meta[t]["run_type"].startswith("single"):
        for v in VAR:
            x = by[t][v]
            pe.append([t, meta[t]["assay"], meta[t]["cell"], meta[t]["run_type"], v, x["r"], x["height_ratio"],
                       x["best_slope"], x["r2_raw"]])
open(f"{HERE}/shape_pe.tsv", "w").write("\n".join("\t".join(map(str, r)) for r in pe) + "\n")
for r in out:
    if r[0] in ("set", "all 43", "single-end 41"):
        print("\t".join(map(str, r)))
print()
for r in out2:
    if r[0] in ("set", "all 43"):
        print("\t".join(map(str, r)))
print()
for r in pe:
    print("\t".join(map(str, r)))
