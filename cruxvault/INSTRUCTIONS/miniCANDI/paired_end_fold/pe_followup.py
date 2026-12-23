"""Paired-end fold lead, follow-up (laptop, stdlib): does the model's core mean predict a wrong
height, and can a rule on it choose the form per target? Stored scores only.

    python3 pe_followup.py     (run in this folder; writes tables/followup_*.tsv)

Sets:
  val    43 validation experiments, three-seed recipe model, pilot chromosomes
         (../xcell-blendfix/tables/core_means.tsv, val_stage2_per_library.tsv)
  old    45 left-out training libraries of the existing library fold, seed 0 (same files, train)
  new    11 left-out libraries of this lead's fold model (scores/pe_cap, pe_rec)
Depth "cap": the run-type tag cap. The blend-fix tables cap every ChIP-seq library at 30 million
tags, so for the 3 paired-end libraries of val and old the cap rows are replaced: the validation
H3K9ac library takes its recorded-depth row (48.8 million tags, below 60), and the two training
libraries take this lead's rescoring (scores/oldfold_cap).
"""
import csv, json, math
from pathlib import Path
H = Path(__file__).resolve().parent
B = H.parent / "xcell-blendfix" / "tables"
FM = {"model": "model", "blend_0.25": "plain", "meanfix_blend_0.25": "mm", "ridge": "ridge"}
FJ = {"model": "model", "blend_0.25": "plain", "mm_0.25": "mm", "blend_0.0": "ridge"}
RT = {"single-ended": "single-end", "paired-ended": "paired-end", "mixed": "mixed"}
CLS = lambda a: "ATAC-seq" if a == "ATAC-seq" else "DNase-seq" if a == "DNase-seq" else "histone"

def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))

L = {}   # (set, track) -> dict
cm = {(r["set"], r["track"]): r for r in rd(B / "core_means.tsv")}
for setname, f, key in (("val", "val_stage2_per_library.tsv", "val"), ("old", "train_stage2_per_library.tsv", "train")):
    for r in rd(B / f):
        if r["form"] not in FM or (key, r["track"]) not in cm:
            continue
        d = L.setdefault((setname, r["track"]), {"set": setname, "track": r["track"], "assay": r["assay"], "class": CLS(r["assay"]),
                                                  "run_type": RT[r["run_type"]], "sc": {}})
        c = cm[(key, r["track"])]
        d["model_mean"], d["ridge_mean"] = float(c["model_mean"]), float(c["ridge_mean"])
        dep = "cap" if r["depth"] == "capped" else "rec"
        d["sc"][(dep, FM[r["form"]])] = (float(r["r"]), float(r["slope"]))
for (s, t), d in L.items():
    if d["run_type"] == "paired-end":
        if s == "val":
            for f in FM.values():
                if ("rec", f) in d["sc"]:
                    d["sc"][("cap", f)] = d["sc"][("rec", f)]
        else:
            j = json.loads((H / "scores" / "oldfold_cap" / f"{t}.json").read_text())
            for k, f in FJ.items():
                d["sc"][("cap", f)] = (j["variants"][k]["r"], j["variants"][k]["best_slope"])
for dep, folder in (("cap", "pe_cap"), ("rec", "pe_rec")):
    for p in sorted((H / "scores" / folder).glob("*.json")):
        j = json.loads(p.read_text())
        d = L.setdefault(("new", j["track"]), {"set": "new", "track": j["track"], "assay": j["assay"], "class": CLS(j["assay"]),
                                               "run_type": RT[j["run_type"]], "sc": {}})
        d["model_mean"], d["ridge_mean"] = j["variants"]["model"]["core_mean"], j["variants"]["blend_0.0"]["core_mean"]
        for k, f in FJ.items():
            d["sc"][(dep, f)] = (j["variants"][k]["r"], j["variants"][k]["best_slope"])
rows = []
for d in L.values():
    d["scale"] = d["model_mean"] / d["ridge_mean"]
    r = {k: d[k] for k in ("set", "track", "assay", "class", "run_type")}
    r.update(model_core_mean=f"{d['model_mean']:.4f}", ridge_core_mean=f"{d['ridge_mean']:.4f}", scale=f"{d['scale']:.4f}")
    for dep in ("cap", "rec"):
        for f in ("model", "plain", "mm"):
            if (dep, f) in d["sc"]:
                r[f"r_{f}_{dep}"] = f"{d['sc'][(dep, f)][0]:.4f}"; r[f"slope_{f}_{dep}"] = f"{d['sc'][(dep, f)][1]:.4f}"
    rows.append(r)
cols = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("set", "track", "assay", "class", "run_type", "model_core_mean", "ridge_core_mean", "scale"), k))
(H / "tables").mkdir(exist_ok=True)
with open(H / "tables" / "followup_per_target.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", restval=""); w.writeheader(); w.writerows(rows)

def stat(x):
    n = len(x); m = sum(x) / n
    return m, (math.sqrt(sum((v - m) ** 2 for v in x) / (n - 1) / n) if n > 1 else float("nan")), n
def med(x):
    x = sorted(x); n = len(x); return x[n // 2] if n % 2 else 0.5 * (x[n // 2 - 1] + x[n // 2])
def rank(x):
    o = sorted(range(len(x)), key=lambda i: x[i]); r = [0.0] * len(x)
    for k, i in enumerate(o): r[i] = k
    return r
def pear(x, y):
    mx, my = sum(x) / len(x), sum(y) / len(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y)); sxx = sum((a - mx) ** 2 for a in x); syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float("nan")
spear = lambda x, y: pear(rank(x), rank(y))
he = lambda d, dep, f: abs(math.log(d["sc"][(dep, f)][1]))

out = []
print("== (a) distribution of the model core mean")
for s in ("val", "old", "new"):
    for rt in ("single-end", "paired-end", "mixed"):
        g = [d for d in L.values() if d["set"] == s and d["run_type"] == rt]
        if not g: continue
        mm_ = [d["model_mean"] for d in g]; sc = [d["scale"] for d in g]
        row = {"set": s, "run_type": rt, "n": len(g), "model_mean_median": f"{med(mm_):.3f}", "model_mean_min": f"{min(mm_):.3f}", "model_mean_max": f"{max(mm_):.3f}",
               "mean_abs_ln_model_mean": f"{stat([abs(math.log(v)) for v in mm_])[0]:.3f}", "n_model_mean_above_1.2": sum(v > 1.2 for v in mm_),
               "ridge_mean_median": f"{med([d['ridge_mean'] for d in g]):.3f}", "scale_median": f"{med(sc):.3f}", "scale_min": f"{min(sc):.3f}", "scale_max": f"{max(sc):.3f}"}
        out.append(row); print(row)
with open(H / "tables" / "followup_core_means.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(out[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
print("== (a) does the core mean predict the model's height? correlation of ln(model core mean) with ln(best slope of model alone)")
pr = []
for s in ("val", "old", "new", "all"):
    for dep in ("cap", "rec"):
        for sel, nm in ((lambda d: True, "all run types"), (lambda d: d["run_type"] == "single-end", "single-end"), (lambda d: d["run_type"] != "single-end", "not single-end")):
            g = [d for d in L.values() if (s == "all" or d["set"] == s) and sel(d) and (dep, "model") in d["sc"] and d["sc"][(dep, "model")][1] > 0]
            if len(g) < 5: continue
            x = [math.log(d["model_mean"]) for d in g]; y = [math.log(d["sc"][(dep, "model")][1]) for d in g]
            ya = [abs(v) for v in y]; xa = [abs(v) for v in x]
            row = {"set": s, "depth": dep, "run_types": nm, "n": len(g), "pearson_ln_mean_ln_slope": f"{pear(x, y):.3f}", "spearman_ln_mean_ln_slope": f"{spear(x, y):.3f}",
                   "spearman_abs_ln_mean_height_error": f"{spear(xa, ya):.3f}"}
            pr.append(row); print(row)
with open(H / "tables" / "followup_mean_vs_height.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(pr[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(pr)
print("== (c) per-target: which blend has the smaller height error, against the model core mean")
for d in sorted(L.values(), key=lambda d: d["model_mean"]):
    if d["run_type"] != "single-end" and ("cap", "mm") in d["sc"]:
        print(d["set"], d["track"], d["assay"], d["run_type"], f"mean {d['model_mean']:.2f} scale {d['scale']:.2f} slope model {d['sc'][('cap','model')][1]:.2f} plain {d['sc'][('cap','plain')][1]:.2f} mm {d['sc'][('cap','mm')][1]:.2f}  dHE(mm-plain) {he(d,'cap','mm')-he(d,'cap','plain'):+.2f} dr {d['sc'][('cap','mm')][0]-d['sc'][('cap','plain')][0]:+.4f}")
print("== (c) rules: mean-matched blend when lo <= model core mean <= hi, else plain blend")
rr = []
RULES = [("always plain", None), ("always mean-matched", (0, 99)), ("band 0.8 to 1.2", (0.8, 1.2)), ("band 0.8 to 1.3", (0.8, 1.3)), ("band 0.7 to 1.1", (0.7, 1.1)), ("upper limit 1.2 only", (0, 1.2))]
for dep in ("cap", "rec"):
    for s, sel in (("val", lambda d: d["set"] == "val"), ("old", lambda d: d["set"] == "old"), ("new", lambda d: d["set"] == "new"),
                   ("not single-end, all sets", lambda d: d["run_type"] != "single-end"), ("paired-end, all sets", lambda d: d["run_type"] == "paired-end"),
                   ("single-end, all sets", lambda d: d["run_type"] == "single-end"), ("all", lambda d: True)):
        g = [d for d in L.values() if sel(d) and all((dep, f) in d["sc"] for f in ("model", "plain", "mm"))]
        for name, band in RULES:
            pick = lambda d: "plain" if band is None or not (band[0] <= d["model_mean"] <= band[1]) else "mm"
            dh = [he(d, dep, pick(d)) - he(d, dep, "plain") for d in g]
            dr = [d["sc"][(dep, pick(d))][0] - d["sc"][(dep, "plain")][0] for d in g]
            hm = [he(d, dep, pick(d)) - he(d, dep, "model") for d in g]
            mh, sh, n = stat(dh); mr, sr, _ = stat(dr); mm2, sm2, _ = stat(hm)
            row = {"depth": dep, "targets": s, "n": n, "rule": name, "n_mean_matched": sum(pick(d) == "mm" for d in g),
                   "height_error_minus_plain": f"{mh:+.4f}", "se": f"{sh:.4f}", "r_minus_plain": f"{mr:+.4f}", "se_r": f"{sr:.4f}",
                   "height_error_minus_model": f"{mm2:+.4f}", "se_m": f"{sm2:.4f}", "mean_height_error": f"{stat([he(d, dep, pick(d)) for d in g])[0]:.4f}"}
            rr.append(row)
            if dep == "cap": print(row)
with open(H / "tables" / "followup_rules.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rr[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rr)
