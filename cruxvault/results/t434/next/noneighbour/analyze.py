"""Tables of the no-neighbor lead, from score/*.json (fetched by collect.sh).

    python analyze.py [score dir]

Applies the rule written in RESULT.md before any score was read.
  proxy.tsv          every (model, form): mean over experiments of the proxy measures
  noise.tsv          seed noise of the baseline: SD (n - 1) of the three per-seed means, per form
  verdict.tsv        every candidate against the blended baseline of the same seed
  by_group.tsv       the same means by mark group and by availability set
  by_experiment.tsv  per-experiment values of the main forms
  proxy_check.tsv    the proxy against the genome-wide boards of ../../capsweep/boards_w (7 model shares)
"""
import csv
import json
import math
import sys
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
SCORE = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "score"
AV = {r["experiment"]: r for r in csv.DictReader(
    open(HERE / "../../room_diag/availability_noceil_w0.625.tsv"), delimiter="\t")}
SEEDS = ("base_s0", "base_s1", "base_s2")
BLEND = "mm_stored"                 # the recipe's blend: the board's own ridge, mean-matched, share 0.25
SHARES = ("0.0", "0.1", "0.25", "0.45", "0.625", "0.8", "1.0")
# measure: (value of one experiment, +1 when higher is better)
MEAS = {"r_25bp": (lambda m: m["r"], +1), "r_1kb": (lambda m: m["r_1kb"], +1),
        "log_mse_over_var_25bp": (lambda m: math.log(m["mse_over_var"]), -1),
        "log_mse_over_var_1kb": (lambda m: math.log(m["mse_over_var_1kb"]), -1)}
PRIMARY = ("r_25bp", "log_mse_over_var_25bp")


def se(d):
    return stdev(d) / len(d) ** 0.5 if len(d) > 1 else float("nan")


def dump(name, rows):
    if not rows:
        return
    cols = list(rows[0])
    with open(HERE / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for o in rows:
            w.writerow({c: (f"{x:.5f}" if isinstance(x, float) else x) for c, x in o.items()})


def spearman(a, b):
    def rk(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            for k in range(i, j + 1):
                r[o[k]] = (i + j) / 2
            i = j + 1
        return r
    x, y = rk(a), rk(b)
    mx, my = mean(x), mean(y)
    den = math.sqrt(sum((p - mx) ** 2 for p in x) * sum((q - my) ** 2 for q in y))
    return sum((p - mx) * (q - my) for p, q in zip(x, y)) / den if den else float("nan")


D = {f.stem: json.loads(f.read_text()) for f in sorted(SCORE.glob("*.json"))}
D = {k: d for k, d in D.items() if all(s in d["models"] for s in SEEDS)}
EXPS = sorted(D)
print(f"{len(EXPS)} experiments with the three baseline seeds")
models = sorted({m for d in D.values() for m in d["models"]})
arms = [m for m in models if not m.startswith("base_")]


def vals(model, form, meas, exps=EXPS):
    """Per-experiment values, or None when any experiment lacks the (model, form)."""
    out = []
    for e in exps:
        f = D[e]["models"].get(model, {}).get(form)
        if not isinstance(f, dict):
            return None
        out.append(MEAS[meas][0](f))
    return out


SETS = {"all": EXPS}
for g in sorted({AV[e]["group"] for e in EXPS}):
    SETS[g] = [e for e in EXPS if AV[e]["group"] == g]
SETS["assay in 5 or fewer training cell types"] = [e for e in EXPS if int(AV[e]["n_train_cells_with_assay"]) <= 5]
SETS["assay in more than 5 training cell types"] = [e for e in EXPS if int(AV[e]["n_train_cells_with_assay"]) > 5]
SETS["cell type with more than 12 training assays"] = [e for e in EXPS if int(AV[e]["n_train_assays_in_cell"]) > 12]
SETS["outlier cell types C25 and C31"] = [e for e in EXPS if AV[e]["cell"] in ("C25", "C31")]
SETS["without C25 and C31"] = [e for e in EXPS if AV[e]["cell"] not in ("C25", "C31")]
SETS["cell type with 12 or fewer training assays"] = [e for e in EXPS if int(AV[e]["n_train_assays_in_cell"]) <= 12]

# ---- means of every (model, form), all experiments and by set
forms = sorted({f for d in D.values() for m in d["models"].values() for f, v in m.items() if isinstance(v, dict)})
proxy, bygroup = [], []
for sname, exps in SETS.items():
    for m in models:
        for f in forms:
            row = {"set": sname, "n": len(exps), "model": m, "form": f}
            ok = True
            for k in MEAS:
                v = vals(m, f, k, exps)
                if v is None:
                    ok = False
                    break
                row[k] = mean(v)
            if ok:
                (proxy if sname == "all" else bygroup).append(row)
dump("proxy.tsv", proxy)
dump("by_group.tsv", [r for r in bygroup if not r["form"].startswith("plain_w")])
P = {(r["model"], r["form"]): r for r in proxy}

# ---- seed noise of the baseline
noise = []
N = {}
for f in ("model", BLEND, "mm_shipped", "mm_all", "mm_top5", "mm_sca5", "mm_lr3", "mm_lr6"):
    if not all((s, f) in P for s in SEEDS):
        continue
    for k in MEAS:
        per = [P[(s, f)][k] for s in SEEDS]
        N[(f, k)] = stdev(per)
        noise.append({"form": f, "measure": k, "seed0": per[0], "seed1": per[1], "seed2": per[2],
                      "mean": mean(per), "seed_sd": stdev(per), "floor_2sd": 2 * stdev(per)})
dump("noise.tsv", noise)

# ---- verdicts
verdict = []


def judge(cand_model, cand_form, ref_model, ref_form, label, kind):
    row = {"candidate": label, "kind": kind, "candidate_model": cand_model, "candidate_form": cand_form,
           "reference_model": ref_model, "reference_form": ref_form}
    ties, beats = True, True
    for k in MEAS:
        a, b = vals(cand_model, cand_form, k), vals(ref_model, ref_form, k)
        if a is None or b is None:
            return
        d = [x - y for x, y in zip(a, b)]
        sign = MEAS[k][1]
        floor = 2 * N.get((ref_form, k), N.get((BLEND, k), float("nan")))   # a ridge alone has no seed: the blend's floor
        row[k + "_candidate"], row[k + "_reference"] = mean(a), mean(b)
        row[k + "_diff"], row[k + "_se"], row[k + "_floor"] = mean(d), se(d), floor
        row[k + "_n_better"] = sum(1 for x in d if sign * x > 0)
        if k in PRIMARY:
            ties &= sign * mean(d) >= -floor
            beats &= sign * mean(d) > floor
    row["verdict"] = "beats" if beats else ("ties" if ties else "below")
    verdict.append(row)


for a in arms:
    seed = a.rsplit("_s", 1)[1]
    b = f"base_s{seed}"
    if b not in models:
        b = "base_s0"
    judge(a, "model", b, BLEND, f"{a} alone vs baseline seed {seed} with the recipe's blend", "model alone")
    judge(a, "model", b, "model", f"{a} alone vs baseline seed {seed} alone", "model alone, against no blend")
    for rn in ("stored", "all"):
        judge(a, f"mm_{rn}", b, BLEND, f"{a} blended with the {rn} ridge vs baseline seed {seed} with the recipe's blend", "arm with a blend")
for m in (*SEEDS, "base_ens"):
    for rn in ("shipped", "sca5", "top5", "all", "lr3", "lr6"):
        judge(m, f"mm_{rn}", m, BLEND, f"{m}: blend with ridge {rn} vs the recipe's blend", "ridge rule")
        if rn != "shipped":
            judge(m, f"mm_{rn}", m, "mm_shipped", f"{m}: blend with ridge {rn} vs ridge shipped (same chromosomes)", "ridge rule, same fit")
        if rn in ("lr3", "lr6"):
            judge(m, f"mm_{rn}", m, "mm_all", f"{m}: blend with ridge {rn} vs ridge all (low-rank code against the plain mean)", "low-rank code")
    for rn in ("lr3", "lr6"):
        judge(m, f"ridge_{rn}only", m, "ridge_meanonly", f"{m}: low-rank predictor {rn} alone vs the cross-cell mean alone", "low-rank code, no model")
        judge(m, f"ridge_{rn}", m, "ridge_all", f"{m}: ridge {rn} alone vs ridge all alone", "low-rank code, no model")
    judge(m, "model", m, BLEND, f"{m} alone vs its own blend (the gap to close)", "gap")
dump("verdict.tsv", verdict)

# ---- per experiment
bye = []
for e in EXPS:
    a = AV[e]
    row = {"experiment": e, "assay": a["assay"], "cell": a["cell"], "group": a["group"],
           "n_train_cells_with_assay": a["n_train_cells_with_assay"],
           "n_train_assays_in_cell": a["n_train_assays_in_cell"], "run_type": D[e]["run_type"]}
    for m in models:
        for f in ("model", BLEND, "mm_shipped", "mm_all", "mm_top5", "mm_lr3", "ridge_meanonly", "ridge_lr3only"):
            x = D[e]["models"].get(m, {}).get(f)
            if isinstance(x, dict):
                row[f"{m}|{f}|r"] = x["r"]
                row[f"{m}|{f}|mse_over_var"] = x["mse_over_var"]
                row[f"{m}|{f}|best_slope"] = x["best_slope"]
    bye.append(row)
cols = sorted({c for r in bye for c in r}, key=lambda c: (c.count("|") > 0, c))
dump("by_experiment.tsv", [{c: r.get(c, "") for c in cols} for r in bye])

# ---- proxy check against the genome-wide boards of the model-share sweep
BW = HERE / "../../capsweep/boards_w"
check = []
gw = {}
for s in SHARES:
    p = BW / f"w_{s}.tsv"
    if not p.is_file():
        continue
    for r in csv.DictReader(open(p), delimiter="\t"):
        if r["measure"] in ("gwcorr", "nmse", "combined_rank") and r["experiment"] in D:
            gw[(s, r["experiment"], r["measure"])] = float(r["value"])
have = [s for s in SHARES if all((s, e, "gwcorr") in gw for e in EXPS)
        and vals("base_ens", f"plain_w{float(s)}", "r_25bp") is not None]
for s in have:
    pr = vals("base_ens", f"plain_w{float(s)}", "r_25bp")
    pm = vals("base_ens", f"plain_w{float(s)}", "log_mse_over_var_25bp")
    g = [gw[(s, e, "gwcorr")] for e in EXPS]
    c = [gw[(s, e, "combined_rank")] for e in EXPS]
    nm = [math.log(gw[(s, e, "nmse")]) for e in EXPS]
    check.append({"model_share": s, "n": len(EXPS), "proxy_r_25bp": mean(pr),
                  "genome_wide_gwcorr": mean(g), "proxy_minus_genome_wide": mean(pr) - mean(g),
                  "per_experiment_spearman_r_vs_gwcorr": spearman(pr, g),
                  "proxy_log_mse_over_var": mean(pm), "genome_wide_log_nmse": mean(nm),
                  "genome_wide_combined_rank": mean(c)})
if "1.0" in have:
    for s in have:
        if s == "1.0":
            continue
        dp = [a - b for a, b in zip(vals("base_ens", f"plain_w{float(s)}", "r_25bp"),
                                    vals("base_ens", "plain_w1.0", "r_25bp"))]
        dg = [gw[(s, e, "gwcorr")] - gw[("1.0", e, "gwcorr")] for e in EXPS]
        dc = [gw[(s, e, "combined_rank")] - gw[("1.0", e, "combined_rank")] for e in EXPS]
        dm = [a - b for a, b in zip(vals("base_ens", f"plain_w{float(s)}", "log_mse_over_var_25bp"),
                                    vals("base_ens", "plain_w1.0", "log_mse_over_var_25bp"))]
        for row in check:
            if row["model_share"] == s:
                row["change_vs_model_alone_proxy_r"] = mean(dp)
                row["change_vs_model_alone_genome_wide_gwcorr"] = mean(dg)
                row["spearman_of_changes_r_vs_gwcorr"] = spearman(dp, dg)
                row["spearman_of_changes_r_vs_combined_rank"] = spearman(dp, [-x for x in dc])
                row["spearman_of_changes_mse_vs_combined_rank"] = spearman([-x for x in dm], [-x for x in dc])
    if len(check) > 2:
        a = [r["proxy_r_25bp"] for r in check]
        m2 = [-r["proxy_log_mse_over_var"] for r in check]
        b = [-r["genome_wide_combined_rank"] for r in check]
        print(f"proxy check over {len(check)} model shares: Spearman of the means, proxy r vs board "
              f"{spearman(a, b):.3f}; proxy -log mse vs board {spearman(m2, b):.3f}")
dump("proxy_check.tsv", check)
for r in verdict:
    if r["kind"] in ("model alone", "model alone, against no blend", "arm with a blend") or "base_ens" in r["candidate"]:
        print(f"{r['verdict']:6s} {r['candidate']}: r {r['r_25bp_diff']:+.4f} (SE {r['r_25bp_se']:.4f}, floor "
              f"{r['r_25bp_floor']:.4f}); log mse {r['log_mse_over_var_25bp_diff']:+.4f} (SE "
              f"{r['log_mse_over_var_25bp_se']:.4f}, floor {r['log_mse_over_var_25bp_floor']:.4f})")
