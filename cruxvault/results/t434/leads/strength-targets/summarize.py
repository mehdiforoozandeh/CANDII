#!/usr/bin/env python
"""Strength-targets lead (t434): tables from the forward-pass outputs of gap.py and guard.py.

    python summarize.py gap   <raw dir with baseline/ and arm/> <out tables dir> [--scorable a,b,..]
    python summarize.py guard <guard dir> <draw_sd.tsv> <out tables dir>

`gap` writes per_library.tsv, gap.tsv (fitted against left-out training libraries per run, with
the gap unweighted and weighted by the fold's mark-group composition, and the ratio of the arm's
gap to the baseline's with a bootstrap interval over libraries), paired.tsv (arm minus baseline
on the same library, per role and mark group), validation.tsv (the calibration measures on
validation libraries, macro over assays as the frozen scorer aggregates) and by_group.tsv.
`guard` writes guard_ranges.tsv and guard_shift.tsv.
Validation rows drop the defective library and the target with a defective input, as the board.
"""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

GRID = np.linspace(0, 1, 21)
LOW, HIGH = 0, 9            # strata of the predicted mean: below 0.05; 12.8 to 25.6
HERE = Path(__file__).resolve()
DEFECTIVE = HERE.parents[5] / "tools" / "onion_eval" / "defective_rows.tsv"
GROUPS = ("accessibility", "broad_active", "repressive", "sharp_active")
MEASURES = ("mse_over_var", "pit_dev", "pearson", "pearson_log1p", "nll", "crps",
            "crps_oracle_scaled", "scale_error", "cov90_err", "abs_log_k", "low_ratio",
            "peak_ratio")


def write(path, rows):
    cols = list(rows[0])
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(f"{r[c]:.5g}" if isinstance(r.get(c), float) else str(r.get(c, ""))
                              for c in cols) + "\n")


def sem(x):
    x = np.asarray(x, float)
    return float(x.std(ddof=1) / math.sqrt(len(x))) if len(x) > 1 else float("nan")


def load(d, bad):
    out = {}
    for p in sorted(d.glob("extra_*.json")):
        e = json.loads(p.read_text())
        j = p.stem.split("_")[1]
        m = json.loads((d / f"step1_{j}.json").read_text())
        z = dict(np.load(d / f"step1_{j}.npz"))
        N = float(z["N"].sum())
        s = lambda k: float(z[k].sum())  # noqa
        st = lambda k, i: float(z[k][:, i].sum())  # noqa
        cov = s("l_ymu_imp") / N - s("l_y") * s("l_mu_imp") / N ** 2
        vy = s("l_y2") / N - (s("l_y") / N) ** 2
        vm = s("l_mu2_imp") / N - (s("l_mu_imp") / N) ** 2
        role = e["role"]
        if role == "val" and e["target"] in bad:
            role = "val_defective"
        elif role == "val" and set(m["inputs"]) & bad:
            role = "val_defective_input"
        out[e["target"]] = {
            "target": e["target"], "assay": e["assay"], "cell": e["cell"], "role": role,
            "group": e["group"], "bins": int(N), "mse_over_var": e["mse_over_var"],
            "pearson": e["pearson"], "pearson_log1p": cov / math.sqrt(max(vy * vm, 1e-300)),
            "pit_dev": float(np.mean(np.abs(z["pit_imp"].sum((0, 1)) / N - GRID))),
            "nll": e["nll"], "crps": e["crps"], "crps_oracle_scaled": e["crps_oracle_scaled"],
            "scale_error": e["scale_error"], "cov50": e["cov50"], "cov50_cal": e["cov50_cal"],
            "cov90": e["cov90"], "cov90_cal": e["cov90_cal"], "cov98": e["cov98"],
            "cov98_cal": e["cov98_cal"], "cov90_err": e["cov90"] - e["cov90_cal"],
            "above_p99": e["above_p99"], "above_p99_cal": e["above_p99_cal"],
            "low_ratio": st("y", LOW) / max(st("mu_imp", LOW), 1e-12),
            "peak_ratio": (st("y", HIGH) / st("mu_imp", HIGH)) if st("N", HIGH) > 200 else float("nan"),
            "cov90_peak": (st("cov90_imp", HIGH) / st("N", HIGH)) if st("N", HIGH) > 200 else float("nan"),
            "cov90_cal_peak": (st("cov90_cal_imp", HIGH) / st("N", HIGH)) if st("N", HIGH) > 200 else float("nan"),
            "oracle_log_k": e["oracle_log_k"], "abs_log_k": abs(e["oracle_log_k"]),
            "mse_over_var_oracle_k": e["mse_over_var_oracle_k"],
            "total_ratio": e["sum_y"] / max(e["sum_mu"], 1e-12),
            "_z": z, "_pit": e["pit"]}
    return out


def pooled(libs):
    """Calibration with the bins pooled over the libraries."""
    z = {}
    for l in libs:
        for k, v in l["_z"].items():
            z[k] = z.get(k, 0) + v
    N = float(z["N"].sum())
    st = lambda k, i: float(z[k][:, i].sum())  # noqa
    return {"pit_dev_pooled": float(np.mean(np.abs(z["pit_imp"].sum((0, 1)) / N - GRID))),
            "cov90_pooled": float(z["cov90_imp"].sum()) / N,
            "cov90_cal_pooled": float(z["cov90_cal_imp"].sum()) / N,
            "low_ratio_pooled": st("y", LOW) / max(st("mu_imp", LOW), 1e-12),
            "peak_ratio_pooled": st("y", HIGH) / max(st("mu_imp", HIGH), 1e-12),
            "cov90_peak_pooled": st("cov90_imp", HIGH) / max(st("N", HIGH), 1),
            "cov90_cal_peak_pooled": st("cov90_cal_imp", HIGH) / max(st("N", HIGH), 1)}


def gap_of(libs, key, weights):
    """(fitted mean, left-out mean, gap, SE, weighted gap, SE) of one measure."""
    f = [l[key] for l in libs if l["role"] == "train" and np.isfinite(l[key])]
    o = [l[key] for l in libs if l["role"] == "fold" and np.isfinite(l[key])]
    g = float(np.mean(o) - np.mean(f))
    se = math.sqrt(sem(o) ** 2 + sem(f) ** 2)
    wg, wv = 0.0, 0.0
    for grp, w in weights.items():
        fg = [l[key] for l in libs if l["role"] == "train" and l["group"] == grp and np.isfinite(l[key])]
        og = [l[key] for l in libs if l["role"] == "fold" and l["group"] == grp and np.isfinite(l[key])]
        if not fg or not og:
            return float(np.mean(f)), float(np.mean(o)), g, se, float("nan"), float("nan")
        wg += w * (np.mean(og) - np.mean(fg))
        wv += w * w * (np.nan_to_num(sem(og)) ** 2 + np.nan_to_num(sem(fg)) ** 2)
    return float(np.mean(f)), float(np.mean(o)), g, se, float(wg), math.sqrt(wv)


def weighted_gap(vals, roles, groups, weights):
    wg = 0.0
    for grp, w in weights.items():
        f = vals[(roles == "train") & (groups == grp)]
        o = vals[(roles == "fold") & (groups == grp)]
        if not len(f) or not len(o):
            return float("nan")
        wg += w * (np.nanmean(o) - np.nanmean(f))
    return wg


def cmd_gap(argv):
    raw, out = Path(argv[0]), Path(argv[1])
    scorable = argv[argv.index("--scorable") + 1].split(",") if "--scorable" in argv else None
    out.mkdir(parents=True, exist_ok=True)
    bad = {r["measurement_id"] for r in csv.DictReader(open(DEFECTIVE), delimiter="\t")}
    runs = {d.name: load(d, bad) for d in sorted(raw.iterdir()) if d.is_dir()}
    names = [n for n in ("baseline", "arm", "arm_anon") if n in runs] + sorted(set(runs) - {"baseline", "arm", "arm_anon"})
    per = [{"run": n, **{k: v for k, v in l.items() if not k.startswith("_")}}
           for n in names for l in runs[n].values()]
    write(out / "per_library.tsv", per)
    ref = runs[names[0]]
    nf = {g: sum(l["role"] == "fold" and l["group"] == g for l in ref.values()) for g in GROUPS}
    weights = {g: nf[g] / sum(nf.values()) for g in GROUPS if nf[g]}
    rows = []
    for n in names:
        libs = list(runs[n].values())
        for key in MEASURES:
            f, o, g, se, wg, wse = gap_of(libs, key, weights)
            rows.append({"run": n, "measure": key,
                         "fitted_libraries": sum(l["role"] == "train" for l in libs),
                         "left_out_libraries": sum(l["role"] == "fold" for l in libs),
                         "fitted_mean": f, "left_out_mean": o, "gap": g, "gap_se": se,
                         "gap_group_weighted": wg, "gap_group_weighted_se": wse})
        for role in ("train", "fold", "val"):
            p = pooled([l for l in libs if l["role"] == role])
            rows.append({"run": n, "measure": f"pooled bins, {role}", **{k: v for k, v in p.items()}})
    write(out / "gap.tsv", [{k: r.get(k, "") for k in
                             dict.fromkeys(k for r in rows for k in r)} for r in rows])
    # ---- ratio of the arm's gap to the baseline's gap, bootstrap over libraries
    ratio, prow = [], []
    for arm in [n for n in names if n != "baseline" and "baseline" in runs]:
        common = [t for t in runs["baseline"] if t in runs[arm]
                  and runs["baseline"][t]["role"] in ("train", "fold")]
        roles = np.array([runs["baseline"][t]["role"] for t in common])
        groups = np.array([runs["baseline"][t]["group"] for t in common])
        rng = np.random.default_rng(434)
        strata = [np.flatnonzero((roles == r) & (groups == g)) for r in ("train", "fold")
                  for g in GROUPS if ((roles == r) & (groups == g)).any()]
        for key in ("mse_over_var", "pit_dev", "nll", "crps", "abs_log_k"):
            vb = np.array([runs["baseline"][t][key] for t in common])
            va = np.array([runs[arm][t][key] for t in common])
            for label, w in (("group weighted", weights), ("unweighted", None)):
                def gp(v, idx):
                    if w is None:
                        r_, v_ = roles[idx], v[idx]
                        return np.nanmean(v_[r_ == "fold"]) - np.nanmean(v_[r_ == "train"])
                    return weighted_gap(v[idx], roles[idx], groups[idx], w)
                idx0 = np.arange(len(common))
                gb, ga = gp(vb, idx0), gp(va, idx0)
                bs = []
                for _ in range(4000):
                    idx = np.concatenate([rng.choice(s, len(s)) for s in strata])
                    b_, a_ = gp(vb, idx), gp(va, idx)
                    bs.append((b_, a_, a_ / b_ if b_ != 0 else np.nan))
                bs = np.array(bs)
                ratio.append({"run": arm, "measure": key, "gap": label, "libraries": len(common),
                              "baseline_gap": float(gb), "baseline_gap_boot_se": float(np.nanstd(bs[:, 0])),
                              "arm_gap": float(ga), "arm_gap_boot_se": float(np.nanstd(bs[:, 1])),
                              "ratio": float(ga / gb),
                              "ratio_p05": float(np.nanquantile(bs[:, 2], 0.05)),
                              "ratio_p50": float(np.nanquantile(bs[:, 2], 0.5)),
                              "ratio_p95": float(np.nanquantile(bs[:, 2], 0.95)),
                              "share_boot_ratio_le_0.5": float(np.nanmean(bs[:, 2] <= 0.5)),
                              "share_boot_ratio_ge_0.8": float(np.nanmean(bs[:, 2] >= 0.8))})
        # ---- paired change on the same library
        for role in ("train", "fold", "val"):
            for grp in ("all",) + GROUPS:
                ts = [t for t in runs["baseline"] if t in runs[arm]
                      and runs["baseline"][t]["role"] == role
                      and (grp == "all" or runs["baseline"][t]["group"] == grp)]
                if not ts:
                    continue
                for key in MEASURES + ("oracle_log_k", "cov90", "cov90_cal", "total_ratio"):
                    b = np.array([runs["baseline"][t][key] for t in ts])
                    a = np.array([runs[arm][t][key] for t in ts])
                    ok = np.isfinite(a) & np.isfinite(b)
                    if ok.sum() == 0:
                        continue
                    d = (a - b)[ok]
                    prow.append({"run": arm, "role": role, "group": grp, "measure": key,
                                 "libraries": int(ok.sum()), "baseline_mean": float(b[ok].mean()),
                                 "arm_mean": float(a[ok].mean()), "difference": float(d.mean()),
                                 "difference_se": sem(d),
                                 "baseline_sd": float(b[ok].std(ddof=1)) if ok.sum() > 1 else float("nan"),
                                 "arm_sd": float(a[ok].std(ddof=1)) if ok.sum() > 1 else float("nan")})
    if ratio:
        write(out / "gap_ratio.tsv", ratio)
        write(out / "paired.tsv", prow)
    # ---- validation libraries: macro over assays, as the scorer
    vrows = []
    for n in names:
        libs = [l for l in runs[n].values() if l["role"] == "val"]
        by = {}
        for l in libs:
            by.setdefault(l["assay"], []).append(l)
        use = sorted(a for a in by if scorable is None or a in scorable)
        strata = sorted({k for l in libs for k in l["_pit"]} - {"__pooled__"})

        def pdev(rs, key):
            cs = [(np.array(r["_pit"][key][0]), r["_pit"][key][1]) for r in rs if key in r["_pit"]]
            tot = sum(c for _, c in cs)
            return float(np.mean(np.abs(sum(f for f, _ in cs) / tot - GRID))) if tot else None
        pa = {}
        for x in use:
            rs = by[x]
            pa[x] = {"pit_deviation_pooled": pdev(rs, "__pooled__"),
                     "pit_deviation_worst_stratum": max(v for v in (pdev(rs, s) for s in strata)
                                                        if v is not None),
                     **{k: float(np.nanmean([r[k] for r in rs])) for k in
                        ("cov50", "cov50_cal", "cov90", "cov90_cal", "cov98", "cov98_cal",
                         "above_p99", "above_p99_cal", "crps", "crps_oracle_scaled", "scale_error",
                         "nll", "mse_over_var", "pearson", "pearson_log1p", "low_ratio",
                         "peak_ratio", "cov90_peak", "cov90_cal_peak", "pit_dev", "abs_log_k")}}
        for k in pa[use[0]]:
            vals = [pa[x][k] for x in use]
            vrows.append({"run": n, "measure": k, "assays": len(use), "targets": sum(len(by[x]) for x in use),
                          "macro_over_assays": float(np.nanmean(vals)),
                          "mean_over_libraries": float(np.nanmean([l[k] for l in libs]))
                          if k in libs[0] else float("nan")})
        p = pooled(libs)
        for k, v in p.items():
            vrows.append({"run": n, "measure": k, "assays": len(by), "targets": len(libs),
                          "macro_over_assays": float("nan"), "mean_over_libraries": v})
    write(out / "validation.tsv", vrows)
    # ---- by mark group
    grows = []
    for n in names:
        for role in ("train", "fold", "val"):
            for grp in GROUPS:
                ls = [l for l in runs[n].values() if l["role"] == role and l["group"] == grp]
                if not ls:
                    continue
                r = {"run": n, "role": role, "group": grp, "libraries": len(ls)}
                for k in ("mse_over_var", "pearson", "pit_dev", "nll", "crps", "cov90", "cov90_cal",
                          "low_ratio", "peak_ratio", "oracle_log_k", "abs_log_k"):
                    v = np.array([l[k] for l in ls], float)
                    r[k] = float(np.nanmean(v))
                    r[k + "_se"] = sem(v[np.isfinite(v)])
                r["oracle_log_k_sd"] = float(np.std([l["oracle_log_k"] for l in ls], ddof=1)) if len(ls) > 1 else float("nan")
                r.update(pooled(ls))
                grows.append(r)
    write(out / "by_group.tsv", grows)
    print(len(per), "library rows;", {n: len(runs[n]) for n in names})


def cmd_guard(argv):
    gd, sdp, out = Path(argv[0]), Path(argv[1]), Path(argv[2])
    out.mkdir(parents=True, exist_ok=True)
    real = list(csv.DictReader(open(gd / "guard_real.tsv"), delimiter="\t"))
    draws = list(csv.DictReader(open(gd / "guard_draws.tsv"), delimiter="\t"))
    sd = {r["group"]: float(r["sd_used"]) for r in csv.DictReader(open(sdp), delimiter="\t")
          if r["group"] != "all"} if sdp.is_file() else {}
    stats_ = ("contrast_log2", "q99_over_mean1k", "q999_over_mean1k", "top1_share1k",
              "median_over_mean1k", "ks1k")
    us = sorted({float(d["u"]) for d in draws})

    def mass(u, s):
        """Probability that a draw Normal(0, s) clipped to +-1 is nearest to grid point u."""
        from math import erf, sqrt
        if s <= 0:
            return 0.0
        cdf = lambda x: 0.5 * (1 + erf(x / (s * sqrt(2))))  # noqa
        i = us.index(u)
        lo = -np.inf if i == 0 else (us[i - 1] + u) / 2
        hi = np.inf if i == len(us) - 1 else (us[i + 1] + u) / 2
        if lo < 0 < hi:                      # the two inner points share the mass around 0
            lo, hi = (0.0, hi) if u > 0 else (lo, 0.0)
        return cdf(hi) - cdf(lo)
    rng_rows, shift = [], []
    assays = sorted({d["assay"] for d in draws})
    for a in assays:
        rl = [r for r in real if r["assay"] == a]
        dl = [d for d in draws if d["assay"] == a]
        grp = dl[0]["group"]
        for k in stats_:
            v = np.array([float(r[k]) for r in rl])
            p10, p90 = np.quantile(v, 0.1), np.quantile(v, 0.9)
            row = {"assay": a, "group": grp, "statistic": k, "real_libraries": len(rl),
                   "real_p10": float(p10), "real_p90": float(p90), "real_min": float(v.min()),
                   "real_max": float(v.max()), "draw_libraries": len({d["measurement_id"] for d in dl})}
            tot_w = in80 = inall = 0.0
            for u in us:
                x = np.array([float(d[k]) for d in dl if float(d["u"]) == u])
                row[f"in_p10_p90_u{u:+g}"] = float(((x >= p10) & (x <= p90)).mean())
                row[f"in_min_max_u{u:+g}"] = float(((x >= v.min()) & (x <= v.max())).mean())
                w = mass(u, sd.get(grp, 0.0))
                tot_w += w
                in80 += w * row[f"in_p10_p90_u{u:+g}"]
                inall += w * row[f"in_min_max_u{u:+g}"]
            # the real libraries the draws start from, as the reference share
            x0 = np.array([float(r[k]) for r in rl if r["measurement_id"] in {d["measurement_id"] for d in dl}])
            row["in_p10_p90_untransformed"] = float(((x0 >= p10) & (x0 <= p90)).mean())
            row["sd_of_draw"] = sd.get(grp, float("nan"))
            row["in_p10_p90_under_draw"] = in80 / tot_w if tot_w else float("nan")
            row["in_min_max_under_draw"] = inall / tot_w if tot_w else float("nan")
            rng_rows.append(row)
        for u in us:
            x = [d for d in dl if float(d["u"]) == u]
            s = np.array([float(d["contrast_shift"]) for d in x])
            shift.append({"assay": a, "group": grp, "u": u, "libraries": len(x),
                          "contrast_shift_mean": float(s.mean()), "contrast_shift_sd": float(s.std(ddof=1)),
                          "total_over_source": float(np.mean([float(d["total_over_source"]) for d in x])),
                          "kept_share_table": float(np.mean([float(d["kept_share_table"]) for d in x]))})
    write(out / "guard_ranges.tsv", rng_rows)
    write(out / "guard_shift.tsv", shift)
    print(len(rng_rows), "range rows;", len(shift), "shift rows")


if __name__ == "__main__":
    {"gap": cmd_gap, "guard": cmd_guard}[sys.argv[1]](sys.argv[2:])
