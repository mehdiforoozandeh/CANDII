"""gaze4 lens X (opened by the cell-identity lens): does a track match the expression of its own cell type better than any other?

    python x_extra.py                 chr1 + chr8 + chr21      |     python x_extra.py chr12,chr17   (attack step only)
For each non-control track of an activity-linked assay: d = gene-region signal minus the cross-cell average (training cells, track left out).
Region: promoter for accessibility and narrow marks; gene body for H3K36me3, H3K79me1, H3K79me2, H4K20me1. For each of the 40 cell types
with RNA-seq: r_k = Pearson over protein-coding genes of d with (expression of k - mean expression of the 40).
own_rank = rank of the track's own cell type among the 40 (1 = best). Tracks of cell types without RNA-seq get only the best match.
Writes out/x_extra[_conf].json.
"""
import sys
import numpy as np
import g4
from g4 import g3

CH = tuple(sys.argv[1].split(",")) if len(sys.argv) > 1 else g4.DISC
IDX = g4.IDX
BODY = ("H3K36me3", "H3K79me1", "H3K79me2", "H4K20me1")
SKIP = ("H3K27me3", "H3K9me3", "H3K9me2", "H3K9me1")
E, X, XS = [], [], {}
for c in CH:
    gi, e, CELLS, EM = g4.expr_for(c); E.append(e)
    X.append(g4.regions(np.asarray(g4.gs("base", c))[:, gi])[..., :2])
    for k, a in enumerate(g4.META["assays"]):
        XS.setdefault(a, []).append(g4.regions(np.asarray(g4.gs("xsum", c)[k][gi]))[..., :2])
E = np.concatenate(E); X = np.concatenate(X, 1); XS = {a: np.concatenate(v) for a, v in XS.items()}
dE = E - E.mean(1, keepdims=True)
Z = (dE - dE.mean(0)) / dE.std(0)
GT = []
for c in CH:
    gi, _, _, _ = g4.expr_for(c); GT.append(g4.genes(c).iloc[gi].cgi.values)
CGI = np.concatenate(GT).astype(float)


def ranks(d):
    ok = np.isfinite(d); dz = (d[ok] - d[ok].mean()) / (d[ok].std() + 1e-9)
    rk = (Z[ok] * dz[:, None]).mean(0) / Z[ok].std(0)
    return rk, np.argsort(-rk)


def variants(i):
    """three ways to take the cell-specific part of a track at genes: minus the cross-cell average (plain); the residual of a per-track
    fit on the cross-cell average and the CpG-island flag (fit); minus the average of the other training tracks of the same assay and lab (lab)"""
    r = IDX[i]; ri = 1 if r["assay"] in BODY else 0; a = r["assay"]; x = X[i][:, ri]
    n = g4.NTRAIN.get(a, 0) - (r["in_eic"] == "train")
    out = {}
    if n >= 2:
        xm = (XS[a][:, ri] - (x if r["in_eic"] == "train" else 0)) / n
        out["plain"] = x - xm
        ok = np.isfinite(x) & np.isfinite(xm); A = np.stack([np.ones(ok.sum()), xm[ok], CGI[ok], xm[ok] * CGI[ok]], 1)
        w = np.linalg.lstsq(A, x[ok], rcond=None)[0]; d = np.full(len(x), np.nan); d[ok] = x[ok] - A @ w; out["fit"] = d
        dp = x[ok] - xm[ok]
        out["_gain"] = {"slope": float(np.polyfit(xm[ok], x[ok], 1)[0]), "cgi_coef": float(w[2] + w[3] * xm[ok][CGI[ok] == 1].mean()),
                        "r2_nuisance_of_plain": float(1 - np.var(x[ok] - A @ w) / np.var(dp)), "sd_plain": float(dp.std()), "sd_fit": float((x[ok] - A @ w).std()),
                        "mean_shift": float(dp.mean())}
    same = [j for j, q in enumerate(IDX) if j != i and q["assay"] == a and q["lab"] == r["lab"] and q["in_eic"] == "train" and q["cell"] != r["cell"]]
    if len(same) >= 2:
        out["lab"] = x - np.mean([X[j][:, ri] for j in same], 0)
    return out


out = []
for i, r in enumerate(IDX):
    if r["assay_class"] == "control" or r["assay"] in SKIP:
        continue
    V = variants(i)
    if "plain" not in V:
        continue
    o = {"row": i, "track": r["eic_track"], "cell": r["cell"], "assay": r["assay"], "role": r["in_eic"], "lab": r["lab"], "has_rna": r["cell"] in CELLS}
    o.update(V.pop("_gain", {}))
    for vn, d in V.items():
        rk, order = ranks(d); best = CELLS[order[0]]
        sfx = "" if vn == "plain" else "_" + vn
        o["best_cell" + sfx] = best; o["best_r" + sfx] = float(rk[order[0]]); o["best_term" + sfx] = EM[best]["term"]
        if r["cell"] in CELLS:
            k = CELLS.index(r["cell"]); o["own_r" + sfx] = float(rk[k]); o["own_rank" + sfx] = int(np.flatnonzero(order == k)[0]) + 1
            oth = np.delete(rk, k); o["own_z" + sfx] = float((rk[k] - oth.mean()) / oth.std())
    if r["cell"] in CELLS:
        o["quality"] = EM[r["cell"]]["quality"]; o["own_term"] = EM[r["cell"]]["term"]
    out.append(o)
T = [o for o in out if o["has_rna"]]


def frac(tt, f):
    return float(np.mean([f(t) for t in tt])) if tt else None


S = {"n_tracks": len(T), "n_cells": len({t["cell"] for t in T}), "chance_rank1": 1 / len(CELLS),
     "frac_rank1": frac(T, lambda t: t["own_rank"] == 1), "frac_top3": frac(T, lambda t: t["own_rank"] <= 3), "median_rank": float(np.median([t["own_rank"] for t in T])),
     "median_own_z": float(np.median([t["own_z"] for t in T]))}
for q in ("same donor", "same term only"):
    tt = [t for t in T if t["quality"] == q]
    S[q] = {"n_tracks": len(tt), "n_cells": len({t["cell"] for t in tt}), "frac_rank1": frac(tt, lambda t: t["own_rank"] == 1), "frac_top3": frac(tt, lambda t: t["own_rank"] <= 3),
            "median_own_z": float(np.median([t["own_z"] for t in tt]))}
# per cell: is the cell's own expression the best match for the majority of its tracks?
pc = {}
for t in T:
    pc.setdefault(t["cell"], []).append(t["own_rank"])
S["cells_median_rank1"] = int(sum(1 for v in pc.values() if np.median(v) == 1)); S["cells_median_rank_le3"] = int(sum(1 for v in pc.values() if np.median(v) <= 3))
S["per_cell_median_rank"] = {c: float(np.median(v)) for c, v in sorted(pc.items())}
by_assay = {}
for a in sorted({t["assay"] for t in T}):
    tt = [t for t in T if t["assay"] == a]
    if len(tt) >= 4:
        by_assay[a] = {"n": len(tt), "frac_rank1": frac(tt, lambda t: t["own_rank"] == 1), "frac_top3": frac(tt, lambda t: t["own_rank"] <= 3), "median_own_z": float(np.median([t["own_z"] for t in tt]))}
T3 = [t for t in T if "own_rank_lab" in t and "own_rank_fit" in t]
S["variants_on_tracks_with_a_lab_matched_average"] = {"n_tracks": len(T3), "n_cells": len({t["cell"] for t in T3})}
for vn in ("", "_fit", "_lab"):
    pcv = {}
    for t in T3:
        pcv.setdefault(t["cell"], []).append(t["own_rank" + vn])
    S["variants_on_tracks_with_a_lab_matched_average"][vn or "_plain"] = {
        "frac_rank1": frac(T3, lambda t: t["own_rank" + vn] == 1), "frac_top3": frac(T3, lambda t: t["own_rank" + vn] <= 3),
        "median_rank": float(np.median([t["own_rank" + vn] for t in T3])), "median_own_z": float(np.median([t["own_z" + vn] for t in T3])),
        "cells_median_rank1": int(sum(1 for v in pcv.values() if np.median(v) == 1)), "per_cell_frac_rank1": {c: float(np.mean(np.array(v) == 1)) for c, v in sorted(pcv.items())}}
for lab in sorted({t["lab"] for t in T3}):
    tt = [t for t in T3 if t["lab"] == lab]
    S["variants_on_tracks_with_a_lab_matched_average"]["lab:" + lab] = {"n": len(tt), "n_cells": len({t["cell"] for t in tt}), **{(vn or "_plain"): frac(tt, lambda t: t["own_rank" + vn] == 1) for vn in ("", "_fit", "_lab")}}
# per-experiment gain: how large is it, and which recorded covariates explain it (all tracks, with or without RNA-seq)
import csv
MT = {r["measurement_id"]: r for r in csv.DictReader(open(g3.TABLES / "measurements.tsv"), delimiter="\t")}
G = [o for o in out if "slope" in o]
def num(x):
    try:
        return float(x)
    except Exception:
        return np.nan
cov = {k: np.array([num(MT[IDX[o["row"]]["measurement_id"]].get(k, "")) for o in G]) for k in ("depth_reads", "nsc", "rsc", "frip", "read_length", "nrf", "pbc1")}
cov["log_depth"] = np.log10(cov.pop("depth_reads"))
sl = np.log(np.clip(np.array([o["slope"] for o in G]), 0.05, None)); labs = np.array([o["lab"] for o in G]); assays = np.array([o["assay"] for o in G])
def r2_groups(y, *keys):
    """R2 of y by the group means of the crossed keys, leave-one-out so that small groups do not inflate it"""
    key = np.array(["|".join(k) for k in zip(*keys)]); pred = np.full(len(y), np.nan)
    for u in set(key):
        m = key == u
        if m.sum() >= 2:
            pred[m] = (y[m].sum() - y[m]) / (m.sum() - 1)
    ok = np.isfinite(pred)
    return float(1 - ((y[ok] - pred[ok]) ** 2).sum() / ((y[ok] - y[ok].mean()) ** 2).sum()), int(ok.sum())
S["gain"] = {"n_tracks": len(G), "median_r2_nuisance_of_plain": float(np.median([o["r2_nuisance_of_plain"] for o in G])),
             "iqr_r2_nuisance": [float(np.quantile([o["r2_nuisance_of_plain"] for o in G], q)) for q in (0.25, 0.75)],
             "slope_quantiles_5_25_50_75_95": [float(np.quantile([o["slope"] for o in G], q)) for q in (0.05, 0.25, 0.5, 0.75, 0.95)],
             "sd_log_slope": float(sl.std()),
             "r2_log_slope_by_assay_loo": r2_groups(sl, assays), "r2_log_slope_by_lab_loo": r2_groups(sl, labs), "r2_log_slope_by_assay_and_lab_loo": r2_groups(sl, assays, labs),
             "r2_log_slope_by_cell_loo": r2_groups(sl, np.array([o["cell"] for o in G]))}
res_al = sl.copy(); key = np.array([a + "|" + l for a, l in zip(assays, labs)])
for u in set(key):
    m = key == u; res_al[m] -= sl[m].mean()
from scipy.stats import spearmanr
S["gain"]["spearman_of_slope_residual_after_assay_and_lab"] = {}
for k, v in cov.items():
    ok = np.isfinite(v)
    if ok.sum() >= 30:
        sp = spearmanr(res_al[ok], v[ok]); S["gain"]["spearman_of_slope_residual_after_assay_and_lab"][k] = {"rho": float(sp.correlation), "p": float(sp.pvalue), "n": int(ok.sum())}
S["gain"]["by_lab_median_slope"] = {l: [float(np.median(np.exp(sl[labs == l]))), int((labs == l).sum())] for l in sorted(set(labs))}
tt = [t for t in T if "own_rank_fit" in t]
S["identity_gain_by_nuisance_tertile"] = {}
q = np.quantile([t["r2_nuisance_of_plain"] for t in tt], [1 / 3, 2 / 3])
for nm, f in (("low", lambda t: t["r2_nuisance_of_plain"] < q[0]), ("mid", lambda t: q[0] <= t["r2_nuisance_of_plain"] < q[1]), ("high", lambda t: t["r2_nuisance_of_plain"] >= q[1])):
    t3 = [t for t in tt if f(t)]
    S["identity_gain_by_nuisance_tertile"][nm] = {"n": len(t3), "rank1_plain": frac(t3, lambda t: t["own_rank"] == 1), "rank1_fit": frac(t3, lambda t: t["own_rank_fit"] == 1)}
flag = sorted([t for t in T if t["own_rank"] > 5], key=lambda t: -t["own_rank"])
g4.dump("x_extra%s.json" % ("_conf" if len(sys.argv) > 1 else ""), {"chroms": CH, "n_genes": int(len(E)), "summary": S, "by_assay": by_assay, "flagged_rank_gt5": flag,
                                                                      "no_rna_tracks": [o for o in out if not o["has_rna"]], "tracks": T})
import json
print(json.dumps({k: v for k, v in S.items() if k in ("gain", "identity_gain_by_nuisance_tertile")}))
print("DONE")
