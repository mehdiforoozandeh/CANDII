"""Zero-shot baseline: tables from the score files (laptop, stdlib only).

    python3 zs_analyze.py <scores dir> <lists dir> <out dir>

<scores dir> holds one folder per set, each with <track>.json of zs_score.py:
  zs                 the zero-shot model on the 44 left-out libraries (official truth; all variants)
  zs_foldin          the zero-shot model on the 9 libraries, with the library fold's inputs
  foldmodel_foldin   the library-fold model on the same 9 (cell type seen, library left out)
  fullmodel_foldin   the full model, seed 0, on the same 9 (library fitted)
  pe_view, se_view   the paired-end or mixed libraries: each view against its own counts
Writes z_per_library.tsv, z_arms.tsv, z_by_group.tsv, cost_per_library.tsv, cost.tsv,
p_per_library.tsv, p.tsv. Every difference is paired by library; SE is over libraries.
"""
import csv
import json
import math
import sys
from pathlib import Path

ARMS = ("blend_0.625", "blend_0.25", "blend_0.0", "qm_0.625", "qm_0.25", "qm_0.0")
NAMES = {"model": "model alone", "blend_0.625": "blend, model share 0.625",
         "blend_0.25": "blend, model share 0.25", "blend_0.0": "ridge alone",
         "qm_0.625": "shape-only blend, share 0.625", "qm_0.25": "shape-only blend, share 0.25",
         "qm_0.0": "ridge rank order, model heights"}


def load(d):
    return {p.stem: json.loads(p.read_text()) for p in sorted(Path(d).glob("*.json"))}


def mse(v):
    return math.log(max(v["mse_over_var"], 1e-12))


def stat(xs):
    n = len(xs)
    if n == 0:
        return float("nan"), float("nan"), 0
    m = sum(xs) / n
    se = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1) / n) if n > 1 else float("nan")
    return m, se, n


def wr(path, cols, rows):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")


def main(argv):
    sc, lists, out = Path(argv[0]), Path(argv[1]), Path(argv[2])
    out.mkdir(parents=True, exist_ok=True)
    libs = {r["track"]: r for r in csv.DictReader(open(lists / "libs_zs.tsv"), delimiter="\t")}
    zs = load(sc / "zs")
    # ---- yardstick Z: arms against the zero-shot model alone, same libraries
    per, arms = [], []
    for t, j in zs.items():
        v = j["variants"]
        for name, x in v.items():
            per.append({"track": t, "cell": j["cell"], "assay": j["assay"],
                        "mark_group": libs[t]["mark_group"], "run_type": j["run_type"],
                        "variant": name, "r": x["r"], "best_slope": x["best_slope"],
                        "mse_over_var": x["mse_over_var"], "core_top1pct_mean": x["core_top1pct_mean"]})
    wr(out / "z_per_library.tsv", list(per[0]), per)

    def arm_rows(sel, label):
        rows = []
        base = [zs[t]["variants"]["model"] for t in sel]
        m, se, n = stat([b["r"] for b in base])
        rows.append({"set": label, "variant": NAMES["model"], "n": n, "mean_r": m, "d_r": 0.0, "se_d_r": 0.0,
                     "n_better_r": 0, "d_log_mse_over_var": 0.0, "se_d_log_mse": 0.0,
                     "median_best_slope": sorted(b["best_slope"] for b in base)[n // 2] if n else float("nan")})
        for a in ARMS:
            ts = [t for t in sel if a in zs[t]["variants"]]
            if not ts:
                continue
            dr = [zs[t]["variants"][a]["r"] - zs[t]["variants"]["model"]["r"] for t in ts]
            dm = [mse(zs[t]["variants"][a]) - mse(zs[t]["variants"]["model"]) for t in ts]
            m, se, n = stat(dr)
            m2, se2, _ = stat(dm)
            rows.append({"set": label, "variant": NAMES[a], "n": n,
                         "mean_r": stat([zs[t]["variants"][a]["r"] for t in ts])[0], "d_r": m, "se_d_r": se,
                         "n_better_r": sum(x > 0 for x in dr), "d_log_mse_over_var": m2, "se_d_log_mse": se2,
                         "median_best_slope": sorted(zs[t]["variants"][a]["best_slope"] for t in ts)[n // 2]})
        return rows
    allt = sorted(zs)
    wr(out / "z_arms.tsv", list(arm_rows(allt, "all")[0]), arm_rows(allt, "all"))
    g = []
    for key in ("mark_group", "cell"):
        for val in sorted({libs[t][key] for t in allt}):
            g += arm_rows([t for t in allt if libs[t][key] == val], f"{key}={val}")
    g += arm_rows([t for t in allt if zs[t]["run_type"] != "single-ended"], "run_type=paired-end or mixed")
    wr(out / "z_by_group.tsv", list(g[0]), g)
    # ---- zero-shot cost on the libraries with stored cores of the other two models
    sets = {k: load(sc / k) for k in ("zs_foldin", "foldmodel_foldin", "fullmodel_foldin") if (sc / k).is_dir()}
    if len(sets) == 3:
        ts = sorted(set.intersection(*(set(s) for s in sets.values())))
        rows = []
        for t in ts:
            r = {"track": t, "cell": sets["zs_foldin"][t]["cell"], "assay": sets["zs_foldin"][t]["assay"]}
            for k, s in sets.items():
                x = s[t]["variants"]["model"]
                r[f"r_{k}"] = x["r"]; r[f"slope_{k}"] = x["best_slope"]; r[f"mse_over_var_{k}"] = x["mse_over_var"]
            r["r_zs_all_inputs"] = zs[t]["variants"]["model"]["r"] if t in zs else float("nan")
            rows.append(r)
        wr(out / "cost_per_library.tsv", list(rows[0]), rows)
        c = []
        for other in ("foldmodel_foldin", "fullmodel_foldin"):
            dr = [r["r_zs_foldin"] - r[f"r_{other}"] for r in rows]
            dm = [math.log(r["mse_over_var_zs_foldin"]) - math.log(r[f"mse_over_var_{other}"]) for r in rows]
            m, se, n = stat(dr); m2, se2, _ = stat(dm)
            c.append({"comparison": f"zero-shot model minus {other}", "n": n, "d_r": m, "se_d_r": se,
                      "n_zero_shot_worse_r": sum(x < 0 for x in dr), "d_log_mse_over_var": m2, "se_d_log_mse": se2})
        dr = [r["r_foldmodel_foldin"] - r["r_fullmodel_foldin"] for r in rows]
        m, se, n = stat(dr)
        c.append({"comparison": "foldmodel_foldin minus fullmodel_foldin", "n": n, "d_r": m, "se_d_r": se,
                  "n_zero_shot_worse_r": sum(x < 0 for x in dr), "d_log_mse_over_var": float("nan"),
                  "se_d_log_mse": float("nan")})
        wr(out / "cost.tsv", list(c[0]), c)
    # ---- yardstick P: paired-end view minus single-end view of the same reads
    if (sc / "pe_view").is_dir() and (sc / "se_view").is_dir():
        pe, se_ = load(sc / "pe_view"), load(sc / "se_view")
        ts = sorted(set(pe) & set(se_))
        rows, summ = [], []
        for name in ("model",) + ARMS:
            tt = [t for t in ts if name in pe[t]["variants"] and name in se_[t]["variants"]]
            dr, ds, dcr, dcs = [], [], [], []
            for t in tt:
                a, b = pe[t]["variants"][name], se_[t]["variants"][name]
                rows.append({"track": t, "assay": pe[t]["assay"], "run_type": pe[t]["run_type"], "variant": name,
                             "r_pe": a["r"], "r_se": b["r"], "slope_pe": a["best_slope"], "slope_se": b["best_slope"],
                             "counts_r_pe": a["counts"]["r"], "counts_r_se": b["counts"]["r"],
                             "counts_slope_pe": a["counts"]["best_slope"], "counts_slope_se": b["counts"]["best_slope"]})
                dr.append(a["r"] - b["r"]); ds.append(math.log(a["best_slope"] / b["best_slope"]))
                dcr.append(a["counts"]["r"] - b["counts"]["r"])
                dcs.append(math.log(a["counts"]["best_slope"] / b["counts"]["best_slope"]))
            if not tt:
                continue
            (m, s, n), (m2, s2, _), (m3, s3, _), (m4, s4, _) = stat(dr), stat(ds), stat(dcr), stat(dcs)
            summ.append({"variant": NAMES[name], "n": n, "d_r": m, "se_d_r": s, "d_log_slope": m2, "se_d_log_slope": s2,
                         "limit_log_1.25": math.log(1.25), "counts_d_r": m3, "counts_se_d_r": s3,
                         "counts_d_log_slope": m4, "counts_se_d_log_slope": s4})
        wr(out / "p_per_library.tsv", list(rows[0]), rows)
        wr(out / "p.tsv", list(summ[0]), summ)
    print("wrote", sorted(p.name for p in out.glob("*.tsv")))


if __name__ == "__main__":
    main(sys.argv[1:])
