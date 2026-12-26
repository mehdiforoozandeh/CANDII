"""gaze4 lens D (question 4): cell identity from expression against cell identity from the tracks.

    python d_cells.py                 discovery chromosomes (chr1, chr8, chr21)
    python d_cells.py chr12,chr17     attack step only
S_E[c, c']  Pearson over protein-coding genes (max expression > 1) of expression centered on the mean of the 40 cells.
S_a[c, c']  for assay a: Pearson over 1 kb blocks of arcsinh(fold) centered on the mean of all cells that have a.
D1  agreement: Spearman of S_E against S_a over cell pairs, per assay, with a label-permutation (Mantel) p-value.
D2  neighbor choice for a target (cell c, assay a): candidates are the other cells that have a and RNA-seq. Truth = S_a[c, .].
    Predictors: 'expr' = S_E[c, .]; 'epi' = mean over the training-role assays b of c (b != a) of S_b[c, .];
    'lab' = the candidate's track of a comes from the same lab as the target's; 'both' = mean of the z-scores of expr and epi.
    Scores: Spearman with the truth, hit at rank 1, regret = best truth minus truth of the chosen neighbor.
    'epi_k' restricts the cell to its first k training-role assays (few-input regime).
The unit of every summary is the cell type. Writes out/d_cells[_conf].json.
"""
import json, sys
from multiprocessing import Pool
import numpy as np
from scipy.stats import spearmanr
import g4
from g4 import g3

CH = tuple(sys.argv[1].split(",")) if len(sys.argv) > 1 else g4.DISC
IDX = g4.IDX
V = {c: np.load(g4.cdir(c) / "valid.npy") for c in CH}
NV = {c: g3.pool_sum(V[c].astype(np.float32), 40) for c in CH}


def t1k(i):
    out = []
    for c in CH:
        s = g3.pool_sum(np.asarray(g4.mat("base", c)[i]).astype(np.float32) * V[c], 40)
        ok = NV[c] >= 20
        out.append(np.arcsinh(s[ok] / (NV[c][ok] * g4.MEANS[i])).astype(np.float32))
    return np.concatenate(out)


def corrmat(T):
    T = T - T.mean(0, keepdims=True); T = T / np.sqrt((T ** 2).sum(1, keepdims=True))
    return T @ T.T


def zs(x):
    return (x - np.nanmean(x)) / (np.nanstd(x) + 1e-9)


if __name__ == "__main__":
    E = []; 
    for c in CH:
        gi, e, CELLS, EM = g4.expr_for(c); E.append(e)
    E = np.concatenate(E); E = E[E.max(1) > 1]
    SE = corrmat(E.T.astype(np.float64)); ci = {c: k for k, c in enumerate(CELLS)}
    rows = [i for i, r in enumerate(IDX) if r["assay_class"] != "control"]
    with Pool(g4.NCPU) as p:
        T = dict(zip(rows, p.map(t1k, rows, chunksize=4)))
    assays = sorted({IDX[i]["assay"] for i in rows})
    SA = {}; cells_a = {}
    for a in assays:
        ii = [i for i in rows if IDX[i]["assay"] == a]
        if len(ii) < 4:
            continue
        SA[a] = corrmat(np.stack([T[i] for i in ii]).astype(np.float64)); cells_a[a] = [IDX[i]["cell"] for i in ii]
    SG = {}
    for a in SA:
        ii = [i for i in rows if IDX[i]["assay"] == a]; Tm = np.stack([T[i] for i in ii]).astype(np.float64)
        R_ = np.empty_like(Tm)
        for k in range(len(ii)):
            M = (Tm.sum(0) - Tm[k]) / (len(ii) - 1); b, c0 = np.polyfit(M, Tm[k], 1); R_[k] = Tm[k] - (c0 + b * M)
        R_ = R_ - R_.mean(1, keepdims=True); R_ = R_ / np.sqrt((R_ ** 2).sum(1, keepdims=True)); SG[a] = R_ @ R_.T
    rng = np.random.default_rng(0); d1 = {}
    for a in SA:
        cs = [c for c in cells_a[a] if c in ci]
        if len(cs) < 6:
            continue
        ka = [cells_a[a].index(c) for c in cs]; ke = [ci[c] for c in cs]
        A = SA[a][np.ix_(ka, ka)]; B = SE[np.ix_(ke, ke)]; iu = np.triu_indices(len(cs), 1)
        rho = spearmanr(A[iu], B[iu]).correlation
        null = []
        for _ in range(2000):
            pm = rng.permutation(len(cs)); null.append(spearmanr(A[iu], B[np.ix_(pm, pm)][iu]).correlation)
        d1[a] = {"n_cells": len(cs), "spearman": float(rho), "p_mantel": float((np.sum(np.array(null) >= rho) + 1) / 2001), "class": IDX[g4.rows_of(assay=a)[0]]["assay_class"]}
    # D3: what explains track similarity between two cells: the same ChIP lab, expression similarity, the same RNA-seq lab?
    d3 = {}
    for a in SA:
        cs = [c for c in cells_a[a] if c in ci]
        if len(cs) < 8:
            continue
        ka = [cells_a[a].index(c) for c in cs]; ke = [ci[c] for c in cs]; iu = np.triu_indices(len(cs), 1)
        A = SA[a][np.ix_(ka, ka)]; B = SE[np.ix_(ke, ke)]
        la = np.array([IDX[[i for i in rows if IDX[i]["assay"] == a and IDX[i]["cell"] == c][0]]["lab"] for c in cs])
        lr = np.array([EM[c]["lab"] for c in cs]); st = np.array([EM[c]["assay_title"] for c in cs])

        def stats(pm):
            Bp = B[np.ix_(pm, pm)]; lrp = lr[pm]; stp = st[pm]
            y = A[iu]; same = (la[:, None] == la[None])[iu].astype(float)
            X = np.stack([np.ones(len(y)), same, Bp[iu], (lrp[:, None] == lrp[None])[iu].astype(float), (stp[:, None] == stp[None])[iu].astype(float)], 1)
            w = np.linalg.lstsq(X, y, rcond=None)[0]
            r_same = spearmanr(y[same == 1], Bp[iu][same == 1]).correlation if (same == 1).sum() >= 6 else np.nan
            r_diff = spearmanr(y[same == 0], Bp[iu][same == 0]).correlation if (same == 0).sum() >= 6 else np.nan
            return w[2], r_same, r_diff
        obs = stats(np.arange(len(cs))); null = np.array([stats(rng.permutation(len(cs))) for _ in range(1000)])
        y = A[iu]; same = (la[:, None] == la[None])[iu]
        # lab-matched centering: each track minus the mean of the tracks of the same assay and lab (labs with >= 3 tracks)
        ii = [i for i in rows if IDX[i]["assay"] == a]; labs_all = np.array([IDX[i]["lab"] for i in ii]); Tm = np.stack([T[i] for i in ii]).astype(np.float64)
        keep = np.array([np.sum(labs_all == l) >= 3 for l in labs_all]); lm = {}
        if keep.sum() >= 6:
            Tc = Tm.copy()
            for l in set(labs_all[keep]):
                Tc[labs_all == l] -= Tm[labs_all == l].mean(0, keepdims=True)
            Tc = Tc[keep]; Tc = Tc / np.sqrt((Tc ** 2).sum(1, keepdims=True)); SL = Tc @ Tc.T
            ck = [IDX[i]["cell"] for i, k_ in zip(ii, keep) if k_]; cs2 = [c for c in cs if c in ck]
            if len(cs2) >= 6:
                k2 = [ck.index(c) for c in cs2]; e2 = [ci[c] for c in cs2]; iu2 = np.triu_indices(len(cs2), 1)
                A2 = SL[np.ix_(k2, k2)]; B2 = SE[np.ix_(e2, e2)]; la2 = np.array([la[cs.index(c)] for c in cs2]); A0 = SA[a][np.ix_([cells_a[a].index(c) for c in cs2], [cells_a[a].index(c) for c in cs2])]
                sm2 = (la2[:, None] == la2[None])[iu2]

                def st2(pm):
                    Bp = B2[np.ix_(pm, pm)][iu2]
                    return [spearmanr(M[iu2][m], Bp[m]).correlation if m.sum() >= 6 else np.nan for M in (A0, A2) for m in (sm2, ~sm2)]
                o2 = st2(np.arange(len(cs2))); n2 = np.array([st2(rng.permutation(len(cs2))) for _ in range(1000)])
                lm = {"n_cells_labmatched": len(cs2), "n_diff_lab_pairs_labmatched": int((~sm2).sum()), "n_same_lab_pairs_labmatched": int(sm2.sum()),
                      "plain_same": o2[0], "plain_diff": o2[1], "labmatched_same": o2[2], "labmatched_diff": o2[3],
                      "p_labmatched_diff": float((np.nansum(n2[:, 3] >= o2[3]) + 1) / 1001) if np.isfinite(o2[3]) else None,
                      "p_labmatched_same": float((np.nansum(n2[:, 2] >= o2[2]) + 1) / 1001) if np.isfinite(o2[2]) else None}
        G0 = SG[a][np.ix_(ka, ka)]; same_ = (la[:, None] == la[None])[iu]

        def stg(pm):
            Bp = B[np.ix_(pm, pm)][iu]
            return [spearmanr(G0[iu][m], Bp[m]).correlation if m.sum() >= 6 else np.nan for m in (same_, ~same_, np.ones(len(Bp), bool))]
        og = stg(np.arange(len(cs))); ng = np.array([stg(rng.permutation(len(cs))) for _ in range(1000)])
        lm.update({"gainfit_same": og[0], "gainfit_diff": og[1], "gainfit_all": og[2], "plain_all": float(spearmanr(A[iu], B[iu]).correlation),
                   "p_gainfit_diff": float((np.nansum(ng[:, 1] >= og[1]) + 1) / 1001) if np.isfinite(og[1]) else None,
                   "p_gainfit_all": float((np.nansum(ng[:, 2] >= og[2]) + 1) / 1001),
                   "sd_expr_sim_same_lab_pairs": float(B[iu][same_].std()) if same_.sum() > 2 else None, "sd_expr_sim_diff_lab_pairs": float(B[iu][~same_].std()) if (~same_).sum() > 2 else None,
                   "gainfit_r2_same_lab": float(np.corrcoef(G0[iu], same_)[0, 1] ** 2) if 0 < same_.sum() < len(same_) else None})
        d3[a] = {**lm, "n_cells": len(cs), "n_labs": int(len(set(la))), "n_same_lab_pairs": int(same.sum()), "n_pairs": int(len(y)),
                 "r2_same_lab": float(np.corrcoef(y, same)[0, 1] ** 2) if 0 < same.sum() < len(y) else None,
                 "r2_expr": float(np.corrcoef(y, B[iu])[0, 1] ** 2),
                 "mean_sim_same_lab": float(y[same].mean()) if same.any() else None, "mean_sim_diff_lab": float(y[~same].mean()) if (~same).any() else None,
                 "coef_expr_partial": float(obs[0]), "p_coef_expr": float((np.sum(null[:, 0] >= obs[0]) + 1) / 1001),
                 "spearman_same_lab_pairs": float(obs[1]), "p_same": float((np.nansum(null[:, 1] >= obs[1]) + 1) / 1001) if np.isfinite(obs[1]) else None,
                 "spearman_diff_lab_pairs": float(obs[2]), "p_diff": float((np.nansum(null[:, 2] >= obs[2]) + 1) / 1001) if np.isfinite(obs[2]) else None}
    # D2
    lab = {(IDX[i]["cell"], IDX[i]["assay"]): IDX[i]["lab"] for i in rows}
    role = {(IDX[i]["cell"], IDX[i]["assay"]): IDX[i]["in_eic"] for i in rows}
    res = []; SA_plain = SA
    for a, simdef in [(a, sd_) for a in SA_plain for sd_ in ("plain", "gainfit")]:
        SA = SA_plain if simdef == "plain" else SG
        cs = [c for c in cells_a[a] if c in ci]
        if len(cs) < 5:
            continue
        for c, restrict in [(c, rs) for c in cs for rs in (False, True)]:
            N = [n for n in cs if n != c and (not restrict or lab[(n, a)] == lab[(c, a)])]
            if len(N) < 4:
                continue
            truth = np.array([SA[a][cells_a[a].index(c), cells_a[a].index(n)] for n in N])
            pe = np.array([SE[ci[c], ci[n]] for n in N])
            inp = [b for b in SA if b != a and role.get((c, b)) == "train"]

            def epi(bs):
                out = []
                for n in N:
                    v = [SB[cb.index(c), cb.index(n)] for b in bs for SB, cb in [(SA[b], cells_a[b])] if n in cb]
                    out.append(np.mean(v) if v else np.nan)
                out = np.array(out)
                return np.where(np.isfinite(out), out, np.nanmin(out) if np.isfinite(out).any() else 0.0)
            pl = np.array([float(lab[(n, a)] == lab[(c, a)]) for n in N])
            preds = {"expr": pe, "lab": pl}
            if inp:
                preds["epi"] = epi(inp); preds["both"] = zs(pe) + zs(preds["epi"])
                for k in (1, 2, 4):
                    if len(inp) >= k:
                        preds[f"epi_{k}"] = epi(inp[:k]); preds[f"both_{k}"] = zs(pe) + zs(preds[f"epi_{k}"])
            o = {"cell": c, "assay": a, "class": IDX[g4.rows_of(assay=a)[0]]["assay_class"], "n_cand": len(N), "n_inputs": len(inp), "role": role[(c, a)], "restrict_same_lab": restrict, "simdef": simdef,
                 "n_same_lab": int(pl.sum()), "truth_best": float(truth.max()), "truth_mean": float(truth.mean())}
            for nm, p_ in preds.items():
                j = int(np.argmax(p_ + 1e-9 * rng.random(len(p_))))
                o[nm] = {"spearman": float(spearmanr(p_, truth).correlation) if np.std(p_) > 0 else float("nan"),
                         "hit1": float(j == int(np.argmax(truth))), "regret": float(truth.max() - truth[j]), "chosen": float(truth[j])}
            res.append(o)
    summ = {}
    SA = SA_plain
    res_all = res; rs_ = [r for r in res if r["restrict_same_lab"] and r["simdef"] == "plain"]; res = [r for r in res if not r["restrict_same_lab"] and r["simdef"] == "plain"]
    groups = {"all": lambda r: True, "val": lambda r: r["role"] == "val", "has_inputs": lambda r: r["n_inputs"] >= 1,
              "narrow_histone": lambda r: r["class"] == "narrow_histone", "long_histone": lambda r: r["class"] == "long_histone",
              "accessibility": lambda r: r["class"] not in ("narrow_histone", "long_histone"),
              "mixed_lab_candidates": lambda r: 0 < r["n_same_lab"] < r["n_cand"], "no_same_lab": lambda r: r["n_same_lab"] == 0}
    for gn, f in list(groups.items()) + [("same_lab_candidates_only", None), ("same_lab_candidates_only_val", None)]:
        rr = [r for r in res if f(r)] if f else [r for r in rs_ if gn.endswith("only") or r["role"] == "val"]
        if not rr:
            continue
        s = {"n_targets": len(rr)}
        for nm in ("expr", "epi", "both", "lab", "epi_1", "epi_2", "epi_4", "both_1", "both_2", "both_4"):
            r2 = [r for r in rr if nm in r]
            if not r2:
                continue
            s[nm] = {m: g4.by_cell([r[nm][m] for r in r2], [r["cell"] for r in r2]) for m in ("spearman", "hit1", "regret", "chosen")}
        for x, y in (("expr", "epi"), ("both", "epi"), ("expr", "epi_1"), ("both_1", "epi_1"), ("expr", "epi_2"), ("both_2", "epi_2"), ("both_4", "epi_4"), ("expr", "lab")):
            r2 = [r for r in rr if x in r and y in r]
            if r2:
                s[f"{x}_minus_{y}"] = {m: g4.by_cell([r[x][m] - r[y][m] for r in r2], [r["cell"] for r in r2]) for m in ("spearman", "regret", "chosen")}
        summ[gn] = s
    g4.dump("d_cells%s.json" % ("_conf" if len(sys.argv) > 1 else ""), {"chroms": CH, "n_genes": int(len(E)), "d1": d1, "d3": d3, "targets": res_all, "summary": summ,
                                                                           "cells": CELLS, "SE": SE.tolist()})
    print("D1", {a: (v["n_cells"], round(v["spearman"], 2), v["p_mantel"]) for a, v in d1.items()})
    for a_, v in d3.items():
        print(a_, {k: (round(x, 3) if isinstance(x, float) else x) for k, x in v.items() if k in ("n_labs", "plain_same", "plain_diff", "plain_all", "gainfit_same", "gainfit_diff", "gainfit_all", "p_gainfit_diff", "p_gainfit_all", "r2_same_lab", "gainfit_r2_same_lab", "sd_expr_sim_same_lab_pairs", "sd_expr_sim_diff_lab_pairs")})
    print("DONE")
