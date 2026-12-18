#!/usr/bin/env python
"""Synthetic-libraries lead (t434): small tables from the two Fir jobs.

    python summarize.py <raw dir pulled from Fir> <tables dir>

<raw dir> holds libstats/{per_library,mix,covariate_id,val_covariates}.tsv and
shortcut/{<variant>_seed0/step1_*.{npz,json}, strength/strength_*.json}. The statistics of a
variant are those of the calibration lead's `summarize_seen.py` (same formulas).
"""
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

GRID = np.linspace(0, 1, 21)
LOW, HIGH = 0, 9
HERE = Path(__file__).resolve()
DEFECTIVE = HERE.parents[5] / "tools" / "onion_eval" / "defective_rows.tsv"
GROUPS = {"repressive": ("H3K27me3", "H3K9me3"),
          "broad_active": ("H3K36me3", "H3K79me2", "H3K79me1", "H4K20me1", "H3K4me1"),
          "accessibility": ("DNase-seq", "ATAC-seq"), "control": ("chipseq-control",)}


def group(a):
    for g, v in GROUPS.items():
        if a in v:
            return g
    return "sharp_active"


def acc_stats(z):
    s = lambda k: float(z[k].sum())  # noqa
    N = s("N")

    def cm(sy, sy2, sm, sm2, sym):
        cov = sym / N - sy * sm / N ** 2
        vy, vm = sy2 / N - (sy / N) ** 2, sm2 / N - (sm / N) ** 2
        return cov / np.sqrt(max(vy * vm, 1e-300)), (sy2 - 2 * sym + sm2) / N
    r, mse = cm(s("y"), s("y2"), s("mu_imp"), s("mu2_imp"), s("ymu_imp"))
    rl, msel = cm(s("l_y"), s("l_y2"), s("l_mu_imp"), s("l_mu2_imp"), s("l_ymu_imp"))
    return {"pearson": r, "pearson_log1p": rl, "mse_log1p": msel,
            "mse_over_var": mse / max(s("y2") / N - (s("y") / N) ** 2, 1e-300),
            "nll": s("nll_imp") / N, "total_obs_over_pred": s("y") / max(s("mu_imp"), 1e-12)}


def cal_stats(z):
    N = float(z["N"].sum())
    st = lambda k, i: float(z[k][:, i].sum())  # noqa
    return {"bins": int(N), "cov90": float(z["cov90_imp"].sum()) / N,
            "cov90_cal": float(z["cov90_cal_imp"].sum()) / N,
            "pit_dev": float(np.mean(np.abs(z["pit_imp"].sum((0, 1)) / N - GRID))),
            "obs_over_pred_below_0.05": st("y", LOW) / max(st("mu_imp", LOW), 1e-12),
            "obs_over_pred_12.8_25.6": st("y", HIGH) / max(st("mu_imp", HIGH), 1e-12),
            "share_bins_below_0.05": st("N", LOW) / N}


def write(path, rows):
    cols = list(rows[0])
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(f"{r.get(c):.5g}" if isinstance(r.get(c), float) else str(r.get(c, ""))
                              for c in cols) + "\n")


def sem(x):
    x = np.asarray(x, float)
    return float(x.std(ddof=1) / math.sqrt(len(x))) if len(x) > 1 else float("nan")


def shortcut(src, out, bad):
    per, rows = [], []
    drop = None
    for d in sorted(src.glob("v*_seed0")):
        v = d.name[:-6]
        pools = {}
        for p in sorted(d.glob("step1_*.json")):
            m = json.loads(p.read_text())
            if drop is None:
                drop = set()
            role = m["role"]
            if m["target"] in bad:
                role = "val_defective"
            elif role == "val" and set(m["inputs"]) & bad:
                role = "val_defective_input"
            z = dict(np.load(p.with_suffix(".npz")))
            per.append({"variant": v, "target": m["target"], "assay": m["assay"], "cell": m["cell"],
                        "role": role, "mark_group": m["group"], **cal_stats(z), **acc_stats(z)})
            pl = pools.setdefault(role, {})
            for k in z:
                pl[k] = pl.get(k, 0) + z[k]
        for role, z in sorted(pools.items()):
            mine = [r for r in per if r["variant"] == v and r["role"] == role]
            r = {"variant": v, "role": role, "libraries": len(mine), **cal_stats(z)}
            for k in ("pearson", "pearson_log1p", "mse_over_var", "mse_log1p", "nll", "pit_dev"):
                r[k + "_lib_mean"] = float(np.mean([x[k] for x in mine]))
            rows.append(r)
    write(out / "shortcut_by_variant.tsv", rows)
    write(out / "shortcut_per_library.tsv", per)
    base = {r["target"]: r for r in per if r["variant"] == "v0_unchanged"}
    drows = []
    for v in sorted({r["variant"] for r in per} - {"v0_unchanged"}):
        d = {}
        for role in ("train", "val"):
            mine = [r for r in per if r["variant"] == v and r["role"] == role]
            for k in ("mse_over_var", "pearson", "nll", "pit_dev"):
                x = [r[k] - base[r["target"]][k] for r in mine]
                d[role, k] = x
        for k in ("mse_over_var", "pearson", "nll", "pit_dev"):
            a, b = d["train", k], d["val", k]
            drows.append({"variant": v, "measure": k, "train_libraries": len(a),
                          "train_change": float(np.mean(a)), "train_se": sem(a),
                          "val_libraries": len(b), "val_change": float(np.mean(b)),
                          "val_se": sem(b),
                          "train_minus_val": float(np.mean(a) - np.mean(b)),
                          "se_of_difference": float(math.hypot(sem(a), sem(b)))})
    write(out / "shortcut_paired_change.tsv", drows)
    return per


def strength(src, out, bad):
    R = []
    for p in sorted((src / "strength").glob("strength_*.json")):
        m = json.loads(p.read_text())
        if m["target"] in bad:
            continue
        R.append(m)
    per = [{k: v for k, v in m.items() if k != "marginal"} for m in R]
    write(out / "strength_per_library.tsv", per)
    rows = []
    for role in ("train", "val"):
        mine = [m for m in R if m["role"] == role]
        for g in ["all"] + sorted({m["group"] for m in mine}):
            mm = [m for m in mine if g == "all" or m["group"] == g]
            if not mm:
                continue
            lk = np.array([m["oracle_log_k"] for m in mm])
            rows.append({"role": role, "mark_group": g, "libraries": len(mm),
                         "oracle_log_k_mean": float(lk.mean()), "oracle_log_k_se": sem(lk),
                         "oracle_log_k_sd": float(lk.std(ddof=1)) if len(lk) > 1 else float("nan"),
                         "oracle_log_k_rms": float(np.sqrt((lk ** 2).mean())),
                         **{k: float(np.mean([m[k] for m in mm])) for k in
                            ("mse_over_var", "mse_over_var_oracle_scale", "mse_over_var_oracle_k",
                             "mse_over_var_best_k", "mse_over_var_oracle_affine", "dev_k1",
                             "dev_oracle_k")}})
    write(out / "strength_oracle.tsv", rows)
    rows = []
    for role in ("train", "val"):
        mine = [m for m in R if m["role"] == role]
        for s in mine[0]["marginal"]:
            ms = [m["marginal"][s] for m in mine]
            n = sum(x["n"] for x in ms)
            pit = np.sum([x["pit_sum"] for x in ms], axis=0) / n
            nh, nl = sum(x["n_hi"] for x in ms), sum(x["n_lo"] for x in ms)
            rows.append({"role": role, "strength_log_sd": float(s), "libraries": len(ms),
                         "cov90": sum(x["cov_sum"] for x in ms) / n,
                         "cov90_cal": sum(x["cal_sum"] for x in ms) / n,
                         "pit_dev_pooled": float(np.mean(np.abs(pit - GRID))),
                         "pit_dev_lib_mean": float(np.mean(
                             [np.mean(np.abs(np.array(x["pit_sum"]) / x["n"] - GRID)) for x in ms])),
                         "nll": sum(x["nll_sum"] for x in ms) / n,
                         "cov90_high": sum(x["cov_hi_sum"] for x in ms) / max(nh, 1),
                         "cov90_cal_high": sum(x["cal_hi_sum"] for x in ms) / max(nh, 1),
                         "cov90_low": sum(x["cov_lo_sum"] for x in ms) / max(nl, 1),
                         "cov90_cal_low": sum(x["cal_lo_sum"] for x in ms) / max(nl, 1)})
    write(out / "strength_marginal.tsv", rows)
    return per


def libstats(src, out, sper):
    L = list(csv.DictReader(open(src / "libstats" / "per_library.tsv"), delimiter="\t"))
    L = [r for r in L if r["defective"] == "0" and r["contrast_log2"] not in ("", "nan")]
    for r in L:
        r["c"] = float(r["contrast_log2"])
        r["g"] = group(r["assay"])
    tr = [r for r in L if r["in_eic"] == "train"]
    va = [r for r in L if r["in_eic"] == "val"]
    by = defaultdict(list)
    for r in tr:
        by[r["assay"]].append(r)
    rows, zs = [], {}
    for a, v in sorted(by.items()):
        c = np.array([r["c"] for r in v])
        if len(c) >= 4:
            m, s = c.mean(), c.std(ddof=1)
            for r in v:                       # leave-one-out z of a training library
                o = np.array([x["c"] for x in v if x is not r])
                zs[r["measurement_id"]] = (r["c"] - o.mean()) / o.std(ddof=1)
            vv = [r for r in va if r["assay"] == a]
            for r in vv:
                zs[r["measurement_id"]] = (r["c"] - m) / s
            zv = [zs[r["measurement_id"]] for r in vv]
            rows.append({"assay": a, "mark_group": group(a), "train_libraries": len(c),
                         "contrast_log2_mean": float(m), "contrast_log2_sd": float(s),
                         "fold_one_sd": float(2 ** s), "min": float(c.min()), "max": float(c.max()),
                         "val_libraries": len(vv),
                         "val_outside_train_range": sum(1 for r in vv if not c.min() <= r["c"] <= c.max()),
                         "val_abs_z_over_2": sum(1 for z in zv if abs(z) > 2),
                         "val_z_mean": float(np.mean(zv)) if zv else float("nan"),
                         "val_z_rms": float(np.sqrt(np.mean(np.square(zv)))) if zv else float("nan")})
    write(out / "enrichment_by_assay.tsv", rows)
    # pooled within-assay SD by mark group, and the train z spread (leave-one-out) for reference
    prow = []
    for g in ["all"] + sorted(set(r["mark_group"] for r in rows)):
        rr = [r for r in rows if g == "all" and r["mark_group"] != "control" or r["mark_group"] == g]
        if not rr:
            continue
        dfree = sum(r["train_libraries"] - 1 for r in rr)
        sd = math.sqrt(sum((r["train_libraries"] - 1) * r["contrast_log2_sd"] ** 2 for r in rr) / dfree)
        ids_t = [r["measurement_id"] for r in tr if r["measurement_id"] in zs and
                 (g == "all" and r["g"] != "control" or r["g"] == g)]
        ids_v = [r["measurement_id"] for r in va if r["measurement_id"] in zs and
                 (g == "all" and r["g"] != "control" or r["g"] == g)]
        zt, zv = np.array([zs[i] for i in ids_t]), np.array([zs[i] for i in ids_v])
        prow.append({"mark_group": g, "assays": len(rr), "train_libraries": len(zt),
                     "pooled_within_assay_sd_log2": sd, "fold_one_sd": 2 ** sd,
                     "pooled_sd_natural_log": sd * math.log(2),
                     "train_z_rms_leave_one_out": float(np.sqrt((zt ** 2).mean())),
                     "train_abs_z_over_2_share": float((np.abs(zt) > 2).mean()),
                     "val_libraries": len(zv),
                     "val_z_mean": float(zv.mean()) if len(zv) else float("nan"),
                     "val_z_rms": float(np.sqrt((zv ** 2).mean())) if len(zv) else float("nan"),
                     "val_abs_z_over_2_share": float((np.abs(zv) > 2).mean()) if len(zv) else float("nan")})
    write(out / "enrichment_pooled.tsv", prow)
    # what predicts a training library's contrast z? (leave-one-out predictors, no model)
    T = [r for r in tr if r["measurement_id"] in zs and r["g"] != "control"]
    z = np.array([zs[r["measurement_id"]] for r in T])

    def loo_mean(key):
        p = []
        for r in T:
            o = [zs[x["measurement_id"]] for x in T if x is not r and key(x) == key(r)]
            p.append(np.mean(o) if o else np.nan)
        return np.array(p)
    preds = {"mean z of the same cell type's other assays": loo_mean(lambda r: r["cell"]),
             "mean z of the same lab's other libraries": loo_mean(lambda r: r["lab"]),
             "mean z of the same lab and cell type": loo_mean(lambda r: (r["lab"], r["cell"])),
             "mean z of the same donor's other libraries": loo_mean(lambda r: r["donor"]),
             "log2 depth": np.array([math.log2(float(r["depth_reads"])) for r in T]),
             "read length": np.array([float(r["read_length"] or "nan") for r in T]),
             "fragment length": np.array([float(r["frag_len"] or "nan") for r in T]),
             "log strand cross-correlation (from the library's own reads)":
                 np.array([math.log(float(r["nsc"])) if r["nsc"] else np.nan for r in T]),
             "share of reads in the library's own top 1% of 1 kb blocks (own reads)":
                 np.array([float(r["top1_share1k"]) for r in T])}
    prow = []
    for name, p in preds.items():
        ok = np.isfinite(p) & np.isfinite(z)
        if ok.sum() < 10:
            continue
        r_ = float(np.corrcoef(p[ok], z[ok])[0, 1])
        prow.append({"predictor": name, "libraries": int(ok.sum()), "pearson_r": r_,
                     "r_squared": r_ * r_,
                     "available_without_the_target_reads": int("own reads" not in name)})
    write(out / "enrichment_predictors.tsv", prow)
    # join: contrast z of each library with the model's oracle strength (frozen model, imputation)
    sk = {r["target"]: r for r in sper}
    j = [(zs[m], sk[m]["oracle_log_k"], sk[m]["role"]) for m in zs if m in sk]
    jr = []
    for role in ("train", "val"):
        a = np.array([(x, y) for x, y, r in j if r == role])
        if len(a) > 3:
            jr.append({"role": role, "libraries": len(a),
                       "pearson_contrast_z_vs_oracle_log_k": float(np.corrcoef(a[:, 0], a[:, 1])[0, 1])})
    if jr:
        write(out / "enrichment_vs_oracle.tsv", jr)
    # data set size in cell types, assay types, measurements
    srow = []
    for nm, S in (("training base libraries", [r for r in L if r["in_eic"] == "train"]),
                  ("validation base libraries", [r for r in L if r["in_eic"] == "val"])):
        nc = [r for r in S if r["assay"] != "chipseq-control"]
        srow.append({"set": nm, "cell_types": len({r["cell"] for r in nc}),
                     "assay_types_without_control": len({r["assay"] for r in nc}),
                     "measurements_without_control": len(nc),
                     "control_measurements": len(S) - len(nc)})
    write(out / "set_sizes.tsv", srow)
    return L


def mixes(src, out, L):
    M = list(csv.DictReader(open(src / "libstats" / "mix.tsv"), delimiter="\t"))
    stats = ("contrast_log2", "top1_share1k", "q999_over_mean1k", "acf10k", "r_log_avg",
             "zero_frac25", "ks1k_vs_real_median")
    rows = []
    real = defaultdict(list)
    for r in L:
        if r["in_eic"] == "train":
            real[r["assay"]].append(r)
    for a in sorted({r["assay"] for r in M}):
        A = [r for r in M if r["assay"] == a]
        par = [r for r in A if r["kind"].startswith("parent")]
        for kind in sorted({r["kind"] for r in A if not r["kind"].startswith("parent")}):
            K = [r for r in A if r["kind"] == kind]
            d = {"assay": a, "kind": kind, "n": len(K)}
            for s in stats:
                x = np.array([float(r[s]) for r in K])
                p = np.array([float(r[s]) for r in par])
                d[s + "_mean"] = float(x.mean())
                d[s + "_parents_mean"] = float(p.mean())
                if s in ("contrast_log2", "top1_share1k", "q999_over_mean1k", "acf10k", "r_log_avg"):
                    rv = np.array([float(r[s]) for r in real[a]])
                    lo, hi = np.quantile(rv, [0.1, 0.9])
                    d[s + "_share_in_real_10_90"] = float(((x >= lo) & (x <= hi)).mean())
                    d[s + "_parents_share_in_real_10_90"] = float(((p >= lo) & (p <= hi)).mean())
            # per pair: mixture contrast against the mean of its two parents; spread across pairs
            pa = {(r["pair"], r["kind"]): float(r["contrast_log2"]) for r in A}
            if kind.startswith("mix"):
                dd = [pa[r["pair"], kind] - 0.5 * (pa[r["pair"], "parent_a"] + pa[r["pair"], "parent_b"])
                      for r in K]
            else:
                dd = [pa[r["pair"], kind] - pa[r["pair"], "parent_a"] for r in K]
            d["contrast_change_vs_parents_mean"] = float(np.mean(dd))
            d["contrast_change_vs_parents_sd"] = float(np.std(dd, ddof=1)) if len(dd) > 1 else float("nan")
            d["contrast_sd_across_pairs"] = float(np.std([float(r["contrast_log2"]) for r in K], ddof=1))
            d["contrast_sd_parents"] = float(np.std([float(r["contrast_log2"]) for r in par], ddof=1))
            rows.append(d)
    write(out / "mix_summary.tsv", rows)


def idmix(src, out, bad):
    """Mixture over training identities of the same assay against the unchanged prediction."""
    R = [json.loads(p.read_text()) for p in sorted((src / "idmix").glob("idmix_*.json"))]
    R = [m for m in R if "dist_own" in m and m["target"] not in bad]
    rows = []
    for role in ("train", "val"):
        for g in ["all"] + sorted({m["group"] for m in R}):
            mm = [m for m in R if m["role"] == role and (g == "all" or m["group"] == g)]
            if not mm:
                continue
            for nm in ("own", "mix"):
                D = [m[f"dist_{nm}"] for m in mm]
                n = sum(d["n"] for d in D)
                nh = sum(d["n_hi"] for d in D)
                pit = np.sum([d["pit_sum"] for d in D], axis=0) / n
                x = [m[f"mse_over_var_{nm}"] for m in mm]
                rows.append({
                    "role": role, "mark_group": g, "prediction": nm, "libraries": len(mm),
                    "mse_over_var": float(np.mean(x)), "mse_over_var_se": sem(x),
                    "paired_change_mix_minus_own": float(np.mean(
                        [m["mse_over_var_mix"] - m["mse_over_var_own"] for m in mm])),
                    "paired_change_se": sem([m["mse_over_var_mix"] - m["mse_over_var_own"] for m in mm]),
                    "pearson": float(np.mean([m[f"pearson_{nm}"] for m in mm])),
                    "obs_over_pred_below_0.05": sum(m[f"y_sum_low_{nm}"] for m in mm)
                    / max(sum(m[f"mu_sum_low_{nm}"] for m in mm), 1e-12),
                    "obs_over_pred_12.8_25.6": sum(m[f"y_sum_high_{nm}"] for m in mm)
                    / max(sum(m[f"mu_sum_high_{nm}"] for m in mm), 1e-12),
                    "cov90": sum(d["cov_sum"] for d in D) / n,
                    "cov90_cal": sum(d["cal_sum"] for d in D) / n,
                    "cov90_high": sum(d["cov_hi_sum"] for d in D) / max(nh, 1),
                    "cov90_cal_high": sum(d["cal_hi_sum"] for d in D) / max(nh, 1),
                    "pit_dev_pooled": float(np.mean(np.abs(pit - GRID))),
                    "pit_dev_lib_mean": float(np.mean(
                        [np.mean(np.abs(np.array(d["pit_sum"]) / d["n"] - GRID)) for d in D])),
                    "nll": sum(d["nll_sum"] for d in D) / n,
                    "between_identity_log_sd": float(np.mean([m["between_identity_log_sd"] for m in mm]))})
    if rows:
        write(out / "identity_mixture.tsv", rows)
        write(out / "identity_mixture_per_library.tsv",
              [{k: v for k, v in m.items() if not k.startswith("dist_") and k != "inputs"} for m in R])


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    bad = {r["measurement_id"] for r in csv.DictReader(open(DEFECTIVE), delimiter="\t")}
    sper = []
    if (src / "shortcut").exists():
        shortcut(src / "shortcut", out, bad)
        sper = strength(src / "shortcut", out, bad)
    if (src / "idmix").exists():
        idmix(src, out, bad)
    if (src / "libstats" / "per_library.tsv").exists():
        L = libstats(src, out, sper)
        for n in ("covariate_id.tsv", "val_covariates.tsv"):
            (out / n).write_text((src / "libstats" / n).read_text())
        cols = [c for c in next(csv.DictReader(open(src / "libstats" / "per_library.tsv"),
                                               delimiter="\t"))]
        keep = [c for c in cols if c not in ("lab", "platform", "antibody", "donor", "pipeline_version")]
        with open(out / "per_library.tsv", "w") as f:
            f.write("\t".join(keep) + "\n")
            for r in csv.DictReader(open(src / "libstats" / "per_library.tsv"), delimiter="\t"):
                f.write("\t".join(r[c] for c in keep) + "\n")
        if (src / "libstats" / "mix.tsv").exists():
            mixes(src, out, L)
            (out / "mix.tsv").write_text((src / "libstats" / "mix.tsv").read_text())


if __name__ == "__main__":
    main()
