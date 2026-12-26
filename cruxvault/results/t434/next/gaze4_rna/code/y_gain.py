"""gaze4 lens Y (opened by the identity lens): the per-experiment gain at promoters, and who predicts it.

    python y_gain.py                 chr8 + chr21      |     python y_gain.py chr12,chr17   (attack step only)
gain of a track = slope over protein-coding promoters (TSS +-1 kb) of its region mean on the cross-cell average (training cells).
For each validation target on predicted tiles: gain of the truth, of the pilot model's prediction, of the linear baseline's prediction,
and the mean log gain of the training-role tracks of the same cell ('cell-mates', all valid bins) and of the same lab and assay in other cells.
Y1  how well each source tracks the truth's log gain across targets (Pearson, and mean absolute error in log units).
Y2  the share of each predictor's promoter squared error (region means) that a per-target rescaling to the true gain would remove.
Writes out/y_gain[_conf].json.
"""
import json, sys
import numpy as np
import g4
from g4 import g3

TEST = tuple(sys.argv[1].split(",")) if len(sys.argv) > 1 else ("chr8", "chr21")
IDX = g4.IDX
T = json.loads((g4.CACHE4 / "ps_targets.json").read_text())
GI = [g4.expr_for(c)[0] for c in TEST]
cat = lambda name: np.concatenate([np.asarray(np.load(g4.CACHE4 / c / f"ps_{name}.npy", mmap_mode="r"))[:, gi][..., 16:24].mean(-1) for c, gi in zip(TEST, GI)], 1)
A = {n: cat(n) for n in ("y", "pilot", "lad", "xmean", "cov")}
XB = np.concatenate([np.nanmean(np.asarray(g4.gs("base", c))[:, gi][..., 16:24], -1) for c, gi in zip(TEST, GI)], 1)          # all tracks, promoters
XS = {a: np.concatenate([np.nanmean(np.asarray(g4.gs("xsum", c)[k][gi])[..., 16:24], -1) for c, gi in zip(TEST, GI)]) for k, a in enumerate(g4.META["assays"])}


def slope(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    return float(np.polyfit(x[ok], y[ok], 1)[0]) if ok.sum() > 50 else np.nan


def track_gain(j):
    r = IDX[j]; a = r["assay"]; n = g4.NTRAIN.get(a, 0) - (r["in_eic"] == "train")
    if n < 2:
        return np.nan
    xm = (XS[a] - (XB[j] if r["in_eic"] == "train" else 0)) / n
    return np.log(max(slope(xm, XB[j]), 0.05))


LG = np.array([track_gain(j) if IDX[j]["assay_class"] != "control" else np.nan for j in range(len(IDX))])
res = []
for t in T:
    i = t["row"]; k = t["ti"]; r = IDX[i]
    ok = A["cov"][k] >= 0.8
    xm = np.where(ok, A["xmean"][k], np.nan); y = A["y"][k]
    o = {"row": i, "cell": r["cell"], "assay": r["assay"], "class": r["assay_class"], "lab": r["lab"],
         "lg_y": np.log(max(slope(xm, y), 0.05)), "lg_pilot": np.log(max(slope(xm, A["pilot"][k]), 0.05)), "lg_lad": np.log(max(slope(xm, A["lad"][k]), 0.05))}
    mates = [j for j in g4.rows_of(cell=r["cell"], role="train") if np.isfinite(LG[j])]
    lab = [j for j in g4.rows_of(assay=r["assay"], role="train") if IDX[j]["lab"] == r["lab"] and IDX[j]["cell"] != r["cell"] and np.isfinite(LG[j])]
    o["lg_mates"] = float(np.mean(LG[mates])) if mates else np.nan; o["n_mates"] = len(mates)
    o["lg_lab_assay"] = float(np.mean(LG[lab])) if lab else np.nan
    for nm in ("pilot", "lad"):
        p = A[nm][k]; m = ok & np.isfinite(p) & np.isfinite(y)
        e0 = ((p[m] - y[m]) ** 2).mean()
        # rescale the cell-specific-plus-shared part around the cross-cell average's mean to the true gain: p' = a + b * p, least squares (oracle affine)
        b, a_ = np.polyfit(p[m], y[m], 1); e1 = ((a_ + b * p[m] - y[m]) ** 2).mean()
        e_off = ((p[m] - y[m] - (p[m] - y[m]).mean()) ** 2).mean(); o[f"share_removed_offset_only_{nm}"] = float(1 - e_off / e0)
        bs = float(np.sum((p[m] - p[m].mean()) * (y[m] - y[m].mean())) / np.sum((p[m] - p[m].mean()) ** 2))
        o[f"share_removed_slope_given_offset_{nm}"] = float((e_off - e1) / e0)
        o[f"mse_prom_{nm}"] = float(e0); o[f"mse_prom_{nm}_oracle_affine"] = float(e1); o[f"share_removed_{nm}"] = float(1 - e1 / e0); o[f"oracle_slope_{nm}"] = float(b)
    res.append(o)
S = {"n_targets": len(res), "n_cells": len({o["cell"] for o in res})}
ly = np.array([o["lg_y"] for o in res])
for nm in ("lg_pilot", "lg_lad", "lg_mates", "lg_lab_assay"):
    v = np.array([o[nm] for o in res]); ok = np.isfinite(v) & np.isfinite(ly)
    S[nm] = {"pearson_with_truth": float(np.corrcoef(v[ok], ly[ok])[0, 1]), "mae_log": float(np.abs(v[ok] - ly[ok]).mean()), "bias_log": float((v[ok] - ly[ok]).mean()), "n": int(ok.sum())}
S["sd_log_gain_truth"] = float(np.nanstd(ly)); S["mae_log_if_gain_is_one"] = float(np.nanmean(np.abs(ly)))
lp_ = np.array([o["lg_pilot"] for o in res]); lm_ = np.array([o["lg_mates"] for o in res]); okk = np.isfinite(lp_) & np.isfinite(lm_) & np.isfinite(ly)
S["mean_of_pilot_and_mates"] = {"pearson_with_truth": float(np.corrcoef((lp_ + lm_)[okk] / 2, ly[okk])[0, 1]), "mae_log": float(np.abs((lp_ + lm_)[okk] / 2 - ly[okk]).mean()), "n": int(okk.sum())}
for cls_ in ("narrow_histone", "broad_histone"):
    mm = okk & np.array([o["class"] == cls_ for o in res])
    if mm.sum() >= 6:
        S["by_class_" + cls_] = {"n": int(mm.sum()), "pearson_pilot": float(np.corrcoef(lp_[mm], ly[mm])[0, 1]), "pearson_mates": float(np.corrcoef(lm_[mm], ly[mm])[0, 1]),
                                 "mae_pilot": float(np.abs(lp_[mm] - ly[mm]).mean()), "mae_mates": float(np.abs(lm_[mm] - ly[mm]).mean()), "sd_truth": float(ly[mm].std())}
# does the cell-mates' gain predict the part of the truth's gain that the pilot model misses?
e = ly - np.array([o["lg_pilot"] for o in res]); m_ = np.array([o["lg_mates"] for o in res]) - np.array([o["lg_pilot"] for o in res]); ok = np.isfinite(e) & np.isfinite(m_)
S["pilot_gain_error_vs_mates_minus_pilot"] = {"pearson": float(np.corrcoef(e[ok], m_[ok])[0, 1]), "n": int(ok.sum())}
el = ly - np.array([o["lg_lad"] for o in res]); ml = np.array([o["lg_mates"] for o in res]) - np.array([o["lg_lad"] for o in res]); ok = np.isfinite(el) & np.isfinite(ml)
S["linear_gain_error_vs_mates_minus_linear"] = {"pearson": float(np.corrcoef(el[ok], ml[ok])[0, 1]), "n": int(ok.sum())}
cl = [o["cell"] for o in res]
for nm in ("pilot", "lad"):
    S[f"share_removed_offset_only_{nm}"] = g4.by_cell([o[f"share_removed_offset_only_{nm}"] for o in res], cl)
    S[f"share_removed_slope_given_offset_{nm}"] = g4.by_cell([o[f"share_removed_slope_given_offset_{nm}"] for o in res], cl)
    S[f"share_removed_{nm}"] = g4.by_cell([o[f"share_removed_{nm}"] for o in res], cl); S[f"oracle_slope_{nm}"] = g4.by_cell([o[f"oracle_slope_{nm}"] for o in res], cl)
    S[f"abs_log_gain_error_{nm}"] = g4.by_cell([abs(o[f"lg_{nm}"] - o["lg_y"]) for o in res], cl)
S["abs_log_gain_error_mates"] = g4.by_cell([abs(o["lg_mates"] - o["lg_y"]) for o in res], cl)
S["abs_err_pilot_minus_mates"] = g4.by_cell([abs(o["lg_pilot"] - o["lg_y"]) - abs(o["lg_mates"] - o["lg_y"]) for o in res], cl)
g4.dump("y_gain%s.json" % ("_conf" if len(sys.argv) > 1 else ""), {"test": TEST, "summary": S, "targets": res})
print({k: (round(S[k]["median"], 3), [round(x, 3) for x in S[k]["ci95"]]) for k in S if k.startswith("share_removed")}); print("DONE")
