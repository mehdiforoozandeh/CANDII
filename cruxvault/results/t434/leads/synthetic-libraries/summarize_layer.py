#!/usr/bin/env python
"""Synthetic-libraries lead (t434): tables from layer_step1.py outputs.

    python summarize_layer.py <layer dir> <tables dir>

<layer dir> holds one folder per run (frozen_seed0, ..., fold_seed0, anon_seed0), each with
lib_<i>.json. Writes:
  layer_by_setting.tsv   run, role, setting: mean accuracy and distribution measures, and the
                         paired change against the unchanged prediction (SE across libraries)
  layer_choice.tsv       the choice on the left-out training libraries of the fold baseline model
                         (lowest pooled negative log likelihood per family)
  gap.tsv                per run: left-out libraries against fitted libraries (unchanged
                         prediction), the fitted ones weighted to the mark-group mix of the left-out
  layer_per_library.tsv  run, library, setting: the per-library numbers
"""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

GRID = np.linspace(0, 1, 21)
HERE = Path(__file__).resolve()
DEFECTIVE = HERE.parents[5] / "tools" / "onion_eval" / "defective_rows.tsv"


def sem(x):
    x = np.asarray(x, float)
    return float(x.std(ddof=1) / math.sqrt(len(x))) if len(x) > 1 else float("nan")


def write(path, rows):
    cols = list(rows[0])
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(f"{r.get(c):.5g}" if isinstance(r.get(c), float) else str(r.get(c, ""))
                              for c in cols) + "\n")


def lib_row(m, s):
    S, d = m["settings"][s], m["settings"][s]["dist"]
    return {"mse_over_var": S["mse_over_var"], "pearson": S["pearson"],
            "pearson_log1p": S["pearson_log1p"], "nll": d["nll_sum"] / d["n"],
            "cov90": d["cov_sum"] / d["n"], "cov90_cal": d["cal_sum"] / d["n"],
            "pit_dev": float(np.mean(np.abs(np.array(d["pit_sum"]) / d["n"] - GRID)))}


def pooled(M, s):
    D = [m["settings"][s]["dist"] for m in M]
    S = [m["settings"][s] for m in M]
    n = sum(d["n"] for d in D)
    nh, nl = sum(d["n_hi"] for d in D), sum(d["n_lo"] for d in D)
    pit = np.sum([d["pit_sum"] for d in D], axis=0) / n
    L = [lib_row(m, s) for m in M]
    r = {"libraries": len(M),
         "mse_over_var": float(np.mean([x["mse_over_var"] for x in L])),
         "pearson": float(np.mean([x["pearson"] for x in L])),
         "pearson_log1p": float(np.mean([x["pearson_log1p"] for x in L])),
         "nll": sum(d["nll_sum"] for d in D) / n,
         "nll_lib_mean": float(np.mean([x["nll"] for x in L])),
         "cov90": sum(d["cov_sum"] for d in D) / n, "cov90_cal": sum(d["cal_sum"] for d in D) / n,
         "cov90_high": sum(d["cov_hi_sum"] for d in D) / max(nh, 1),
         "cov90_cal_high": sum(d["cal_hi_sum"] for d in D) / max(nh, 1),
         "cov90_low": sum(d["cov_lo_sum"] for d in D) / max(nl, 1),
         "cov90_cal_low": sum(d["cal_lo_sum"] for d in D) / max(nl, 1),
         "pit_dev_pooled": float(np.mean(np.abs(pit - GRID))),
         "pit_dev_lib_mean": float(np.mean([x["pit_dev"] for x in L])),
         "obs_over_pred_below_0.05": sum(x["y_sum_low"] for x in S) / max(sum(x["mu_sum_low"] for x in S), 1e-12),
         "obs_over_pred_12.8_25.6": sum(x["y_sum_high"] for x in S) / max(sum(x["mu_sum_high"] for x in S), 1e-12)}
    if s != "own":
        O = [lib_row(m, "own") for m in M]
        for k in ("mse_over_var", "pearson", "nll", "pit_dev"):
            x = [a[k] - b[k] for a, b in zip(L, O)]
            r[f"d_{k}"], r[f"d_{k}_se"] = float(np.mean(x)), sem(x)
    return r


def load(d, bad):
    M = [json.loads(p.read_text()) for p in sorted(d.glob("lib_*.json"))]
    for m in M:
        # "up to K identities": a library with fewer than K other training libraries of its assay
        # uses the largest computed setting below K; with fewer than 2 it keeps its own prediction
        S = m["settings"]
        if any(k.startswith("id") for mm in M for k in mm["settings"]):
            m["identities_used"] = {}
            for K, lower in ((2, ()), (4, (2,)), (8, (4, 2))):
                src = next((f"id{j}" for j in (K,) + lower if f"id{j}" in S), "own")
                m["identities_used"][f"id{K}"] = src
            for K in (8, 4, 2):
                S[f"id{K}"] = S[m["identities_used"][f"id{K}"]]
        if m["target"] in bad:
            m["role"] = "val_defective"
        elif m["role"] == "val" and set(m["inputs"]) & bad:
            m["role"] = "val_defective_input"
    return M


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    bad = {r["measurement_id"] for r in csv.DictReader(open(DEFECTIVE), delimiter="\t")}
    rows, per, gap, choice = [], [], [], []
    for d in sorted(p for p in src.iterdir() if p.is_dir()):
        M = load(d, bad)
        if not M:
            continue
        settings = list(M[0]["settings"])
        for role in sorted({m["role"] for m in M}):
            R = [m for m in M if m["role"] == role]
            for g in ["all"] + sorted({m["group"] for m in R}):
                Rg = [m for m in R if g == "all" or m["group"] == g]
                for s in settings:
                    Rs = [m for m in Rg if s in m["settings"]]
                    if Rs:
                        rows.append({"run": d.name, "role": role, "mark_group": g, "setting": s,
                                     **pooled(Rs, s)})
        for m in M:
            for s in m["settings"]:
                per.append({"run": d.name, "target": m["target"], "assay": m["assay"],
                            "cell": m["cell"], "role": m["role"], "mark_group": m["group"],
                            "setting": s, "oracle_log_k": m["oracle_log_k"],
                            "mse_over_var_best_k": m["mse_over_var_best_k"], **lib_row(m, s)})
        F = [m for m in M if m["role"] == "fold"]
        T = [m for m in M if m["role"] == "train"]
        if F and T:
            share = {g: sum(1 for m in F if m["group"] == g) / len(F) for g in {m["group"] for m in F}}
            for k in ("mse_over_var", "pearson", "pearson_log1p", "nll", "pit_dev", "cov90", "cov90_cal"):
                f = [lib_row(m, "own")[k] for m in F]
                tg = {g: [lib_row(m, "own")[k] for m in T if m["group"] == g] for g in share}
                ok = [g for g in share if tg[g]]
                w = sum(share[g] for g in ok)
                tm = sum(share[g] * np.mean(tg[g]) for g in ok) / w
                tse = math.sqrt(sum((share[g] / w) ** 2 * (sem(tg[g]) ** 2 if len(tg[g]) > 1 else 0.0)
                                    for g in ok))
                gap.append({"run": d.name, "measure": k, "left_out_libraries": len(f),
                            "left_out": float(np.mean(f)), "left_out_se": sem(f),
                            "fitted_libraries": len(T), "fitted_group_weighted": float(tm),
                            "fitted_se": float(tse), "gap_left_out_minus_fitted": float(np.mean(f) - tm),
                            "gap_se": float(math.hypot(sem(f), tse)),
                            "fitted_unweighted": float(np.mean([lib_row(m, "own")[k] for m in T]))})
            lk = lambda R: np.array([m["oracle_log_k"] for m in R])  # noqa
            gap.append({"run": d.name, "measure": "oracle_log_strength_sd", "left_out_libraries": len(F),
                        "left_out": float(lk(F).std(ddof=1)), "fitted_libraries": len(T),
                        "fitted_unweighted": float(lk(T).std(ddof=1))})
            for fam, pre in (("identity-integrated", "id"), ("strength-integrated", "s")):
                cand = ["own"] + [s for s in settings if s.startswith(pre) and s != "own"]
                Fc = [m for m in F if all(s in m["settings"] for s in cand)]
                if len(cand) < 2 or not Fc:
                    continue
                nl = {s: pooled(Fc, s)["nll"] for s in cand}
                best = min(nl, key=nl.get)
                for s in cand:
                    p = pooled(Fc, s)
                    choice.append({"run": d.name, "family": fam, "setting": s, "libraries": len(Fc),
                                   "nll_pooled": nl[s], "chosen": int(s == best),
                                   "pit_dev_pooled": p["pit_dev_pooled"], "cov90": p["cov90"],
                                   "cov90_cal": p["cov90_cal"], "cov90_high": p["cov90_high"],
                                   "cov90_cal_high": p["cov90_cal_high"],
                                   "mse_over_var": p["mse_over_var"]})
    write(out / "layer_by_setting.tsv", rows)
    write(out / "layer_per_library.tsv", per)
    if gap:
        write(out / "gap.tsv", gap)
    if choice:
        write(out / "layer_choice.tsv", choice)


if __name__ == "__main__":
    main()
