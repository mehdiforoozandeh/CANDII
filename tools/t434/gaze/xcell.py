"""Stage 3: structure across cell types for a fixed assay.

Per assay (one base view per EIC track, uniform layer preferred): the cell x position matrix in
the study transform, at 25 bp and at 1 kb. From its Gram matrices (cells x cells; chr1 = fit,
chr8 + chr21 = test):
  - share of variance the cross-cell mean explains, the spectrum of the rest, effective rank
  - every target predicted from the OTHER cells' training tracks only: their mean, the mean of
    the 5 most similar cells, a least-squares mix of all, and rank-k models (mean + k principal
    directions), all fitted on chr1 and scored on chr8 + chr21
  - where the mean's squared error sits (strata of the target's own signal)
Validation tracks are targets only, never sources. Writes out/xcell.json.
"""
from __future__ import annotations

import sys

import numpy as np

from . import common as C

KS = [1, 2, 3, 5, 8, 12]
STRATA = [0.0, 0.8, 0.95, 0.99, 1.0]


def gram(X):
    X1 = np.vstack([X, np.ones((1, X.shape[1]), np.float32)])
    return (X1 @ X1.T).astype(np.float64)   # last row/col: sums and N


def lin_eval(G, w, b, t):
    """corr and mse of pred = w.X + b against row t, from an augmented Gram G."""
    n = G[-1, -1]
    W = np.append(w, b)
    Gy = G[:, t]
    pp = W @ G @ W
    py = W @ Gy
    yy = G[t, t]
    sp, sy = W @ G[:, -1], G[t, -1]
    cov = py / n - sp * sy / n ** 2
    vp = pp / n - (sp / n) ** 2
    vy = yy / n - (sy / n) ** 2
    return float(cov / np.sqrt(max(vp * vy, 1e-30))), float((pp - 2 * py + yy) / n)


def fit(G, F, t):
    """least squares of row t on the features F (rows = weights over the augmented rows)."""
    A = F @ G @ F.T
    A[np.diag_indices_from(A)] += 1e-8 * np.trace(A) / len(A)
    return np.linalg.solve(A, F @ G[:, t]) @ F


def assay_block(assay, rows, B, means, fitm, testm, res):
    n = len(rows)
    cols_f, cols_t = np.flatnonzero(fitm), np.flatnonzero(testm)
    v = fitm | testm
    X = np.empty((n, (v.size // res) if res > 1 else v.size), np.float32)
    for j, r in enumerate(rows):
        c = np.asarray(B[int(r["row"])])
        if res == 1:
            X[j] = C.tr(c, means[int(r["row"])])
        else:
            s, ok = C.pool(c, v, res)
            X[j] = np.arcsinh(s / s[ok].mean())
    if res == 1:
        Xf, Xt = X[:, cols_f], X[:, cols_t]
    else:
        _, ok = C.pool(np.zeros(v.size, np.uint16), v, res)
        nfit = C.segs()[0][2] // res
        isfit = np.arange(ok.size) < nfit
        Xf, Xt = X[:, ok & isfit], X[:, ok & ~isfit]
    del X
    Gf, Gt = gram(Xf), gram(Xt)
    train = [j for j, r in enumerate(rows) if r["in_eic"] == "train"]
    out = {"assay": assay, "res": res, "n": n, "n_train": len(train), "targets": []}
    # spectrum over the training cells (all study bins)
    if len(train) >= 3:
        G = (Gf + Gt)[np.ix_(train, train)]
        N = (Gf + Gt)[-1, -1]
        s = (Gf + Gt)[train, -1]
        Gc = G / N - np.outer(s, s) / N ** 2            # covariance between cells over positions
        tot = np.trace(Gc)
        k = len(train)
        H = np.eye(k) - 1.0 / k
        Gr = H @ Gc @ H                                   # after removing the cross-cell mean
        ev, U = np.linalg.eigh(Gr)
        ev, U = ev[::-1].clip(0), U[:, ::-1]
        out.update(total_var=float(tot / k), mean_share=float(1 - np.trace(Gr) / tot),
                   spectrum=(ev / max(ev.sum(), 1e-30)).tolist(),
                   eff_rank=float(ev.sum() ** 2 / max((ev ** 2).sum(), 1e-30)),
                   pc_scores=U[:, :3].T.tolist(), pc_rows=[int(rows[j]["row"]) for j in train],
                   cell_corr=(Gc / np.sqrt(np.outer(np.diag(Gc), np.diag(Gc)))).tolist())
    for t, r in enumerate(rows):
        src = [j for j in train if j != t and rows[j]["cell"] != r["cell"]]
        rec = {"row": int(r["row"]), "measurement_id": r["measurement_id"], "cell": r["cell"],
               "in_eic": r["in_eic"], "n_src": len(src)}
        if not src:
            out["targets"].append(rec)
            continue
        e = np.zeros((1, n + 1))
        w = np.zeros(n)
        w[src] = 1.0 / len(src)
        rec["corr_mean"], rec["mse_mean"] = lin_eval(Gt, w, 0.0, t)
        # the mean after a scale and offset fitted on chr1 (a calibrated mean)
        e[0, -1] = 1.0
        Wm = np.append(w, 0)[None]
        cf = fit(Gf, np.vstack([Wm, e]), t)
        rec["corr_mean_cal"], rec["mse_mean_cal"] = lin_eval(Gt, cf[:-1], cf[-1], t)
        if len(src) >= 2:
            nf = Gf[-1, -1]
            cc = [(lin_eval(Gf, np.eye(n)[j], 0.0, t)[0], j) for j in src]
            cc.sort(reverse=True)
            rec["corr_best_cell_fit"] = cc[0][0]
            for kk in (1, 3, 5):
                if len(src) < kk:
                    continue
                wk = np.zeros(n)
                wk[[j for _, j in cc[:kk]]] = 1.0 / kk
                cf = fit(Gf, np.vstack([np.append(wk, 0)[None], e]), t)
                rec[f"corr_knn{kk}"], rec[f"mse_knn{kk}"] = lin_eval(Gt, cf[:-1], cf[-1], t)
            F = np.zeros((len(src) + 1, n + 1))
            for a, j in enumerate(src):
                F[a, j] = 1
            F[-1, -1] = 1
            cf = fit(Gf, F, t)
            rec["corr_ols"], rec["mse_ols"] = lin_eval(Gt, cf[:-1], cf[-1], t)
            # rank-k: mean + top-k principal directions of the source cells (from chr1)
            S = Gf[np.ix_(src, src)] / nf - np.outer(Gf[src, -1], Gf[src, -1]) / nf ** 2
            k = len(src)
            H = np.eye(k) - 1.0 / k
            ev, U = np.linalg.eigh(H @ S @ H)
            U = U[:, ::-1]
            for kk in KS:
                if kk >= k:
                    continue
                F = np.zeros((kk + 2, n + 1))
                F[0, src] = 1.0 / k
                for a in range(kk):
                    F[a + 1, src] = U[:, a]
                F[-1, -1] = 1
                cf = fit(Gf, F, t)
                rec[f"corr_rank{kk}"], rec[f"mse_rank{kk}"] = lin_eval(Gt, cf[:-1], cf[-1], t)
        if res == 1:
            pred = Xt[src].mean(0)
            y = Xt[t]
            se = (pred - y) ** 2
            qs = np.quantile(y, STRATA[1:-1])
            lab = np.digitize(y, qs)
            rec["sse_share"] = [float(se[lab == a].sum() / se.sum()) for a in range(len(STRATA) - 1)]
            rec["mse_stratum"] = [float(se[lab == a].mean()) if (lab == a).any() else None
                                  for a in range(len(STRATA) - 1)]
            rec["bias_stratum"] = [float((pred - y)[lab == a].mean()) if (lab == a).any() else None
                                   for a in range(len(STRATA) - 1)]
            rec["var_y"] = float(y.var())
        out["targets"].append(rec)
    return out


def main():
    idx = C.index("base")
    means = C.meta()["mean_valid"]["base"]
    B = C.mat("base")
    fitm, testm = C.fit_test_masks()
    by = {}
    for r in idx:
        if r["assay_class"] == "control" or not r["cell"] or r["error"]:
            continue
        by.setdefault(r["assay"], {})
        k = r["eic_track"]
        if k not in by[r["assay"]] or r["layer"] == "uniform":
            by[r["assay"]][k] = r
    res = []
    for assay in sorted(by, key=lambda a: -len(by[a])):
        rows = sorted(by[assay].values(), key=lambda r: r["eic_track"])
        if len(rows) < 2:
            continue
        for rs in (1, 40):
            res.append(assay_block(assay, rows, B, means, fitm, testm, rs))
            print(assay, rs, len(rows), res[-1].get("mean_share"), res[-1].get("eff_rank"), flush=True)
        C.dump("xcell.json", {"ks": KS, "strata": STRATA, "blocks": res})
    return 0


if __name__ == "__main__":
    sys.exit(main())
