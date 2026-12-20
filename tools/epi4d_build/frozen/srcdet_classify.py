"""Source-detection test, step 2: leave-one-pair-out classifiers on the features of srcdet_features.py.

usage: srcdet_classify.py PAIRS.tsv FEATDIR OUTDIR [--extra-tracks t3x,...]

PAIRS.tsv: srx, assay, layout, cls, group (main | refdefect | mint). Only `main` pairs train a classifier. Every
other pair is scored by the classifier trained on all main pairs (it never saw them).

Comparisons (label 1 track vs label 0 track): main = t3 vs refthin3 (the reference thinned at read level to the
mappable mass of t3); main_unmatched = t3 vs ref; ctrl_a_halves = h2 vs h1; ctrl_b_countspace = t2 vs refthin2; ctrl_c_pipeline = t3 vs t2. Feature sets: raw (depth features kept), norm (window-normalized: no logmean, no
fano, cv2 instead), spec (periodogram + quantiles of x / mean). Classifiers: L2 logistic regression by Newton steps
(numpy; scikit-learn is not in the environment), and shrinkage LDA as the second method.
Outputs (tsv): srcdet_auc_lopo.tsv (per held-out pair, comparison, set, W, stratum), srcdet_auc_summary.tsv,
srcdet_importance.tsv, srcdet_effect.tsv, srcdet_within.tsv (within-pair and between-experiment separability),
srcdet_chrom_auc.tsv (track level), srcdet_perm.tsv (label permutation), srcdet_layout.tsv.
"""
from __future__ import annotations

import argparse
import itertools
import os

import numpy as np
import pandas as pd

COMPS = {"main": ("t3", "refthin3"), "main_unmatched": ("t3", "ref"), "ctrl_a_halves": ("h2", "h1"), "ctrl_b_countspace": ("t2", "refthin2"),
         "ctrl_c_pipeline": ("t3", "t2")}
STRATA = {0: "background", 1: "flank", 2: "peak"}
WS = (100, 1000)


def fast_auc(score, y):
    from scipy.stats import rankdata
    r = rankdata(score); n1 = y.sum(); n0 = y.size - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


class Std:
    def fit(self, X):
        self.m = X.mean(0); self.s = X.std(0); self.s[self.s == 0] = 1; return self

    def __call__(self, X):
        return (X - self.m) / self.s


def logreg(X, y, lam=1e-3, it=30):
    """L2 logistic regression, Newton steps. X standardized. Returns w (with intercept last)."""
    n, p = X.shape
    Xb = np.column_stack([X, np.ones(n)])
    w = np.zeros(p + 1)
    R = lam * n * np.eye(p + 1); R[-1, -1] = 0
    for _ in range(it):
        z = np.clip(Xb @ w, -30, 30); mu = 1 / (1 + np.exp(-z))
        g = Xb.T @ (mu - y) + R @ w
        H = (Xb * (mu * (1 - mu))[:, None]).T @ Xb + R + 1e-9 * np.eye(p + 1)
        step = np.linalg.solve(H, g); w -= step
        if np.abs(step).max() < 1e-7:
            break
    return w


def lr_score(w, X):
    return X @ w[:-1] + w[-1]


def lda(X, y, shrink=0.1):
    m1 = X[y == 1].mean(0); m0 = X[y == 0].mean(0)
    S = np.cov(np.vstack([X[y == 1] - m1, X[y == 0] - m0]).T)
    S = (1 - shrink) * S + shrink * np.trace(S) / S.shape[0] * np.eye(S.shape[0])
    return np.linalg.solve(S, m1 - m0)


def feat_cols(names, fset):
    names = list(names)
    if fset == "raw":
        return [i for i, n in enumerate(names) if n != "cv2"]
    drop = {"logmean", "fano"}
    if fset == "norm_noparity":           # ablation: no integer-lattice features
        drop |= {"odd", "flat"}
    if fset == "norm_noacf":              # ablation: no autocorrelation features
        drop |= {f"acf{k}" for k in range(1, 11)}
    if fset == "norm_shape":              # ablation: only parity and autocorrelation
        return [i for i, n in enumerate(names) if n in {"odd", "flat"} | {f"acf{k}" for k in range(1, 11)}]
    return [i for i, n in enumerate(names) if n not in drop]


def load(featdir, pairs):
    D = {}
    for srx in pairs.srx:
        f = f"{featdir}/{srx}.feat.npz"
        if os.path.exists(f):
            D[srx] = dict(np.load(f))
    return D


def block(D, srx, W, track, fset):
    d = D[srx]
    if fset == "spec":
        X = d[f"w{W}_spec_{track}"]
    else:
        X = d[f"w{W}_feat_{track}"][:, feat_cols(d["win_feats"], fset)]
    return np.nan_to_num(X.astype(np.float64))


def comp_data(D, srx, W, comp, fset):
    t1, t0 = COMPS[comp] if isinstance(comp, str) else comp
    X1 = block(D, srx, W, t1, fset); X0 = block(D, srx, W, t0, fset)
    s = D[srx][f"w{W}_stratum"]; nr = D[srx][f"w{W}_nr"]
    return (np.vstack([X1, X0]), np.r_[np.ones(len(X1)), np.zeros(len(X0))], np.r_[s, s], np.r_[nr, nr])


def lopo(D, train_srx, test_srx, W, comp, fset, method="lr", perm_rng=None):
    """Returns {test srx: (score, y, stratum, nr)}; held-out pairs in train_srx get a fold without themselves."""
    cache = {s: comp_data(D, s, W, comp, fset) for s in set(train_srx) | set(test_srx)}
    out = {}
    for t in test_srx:
        tr = [s for s in train_srx if s != t]
        X = np.vstack([cache[s][0] for s in tr]); y = np.concatenate([cache[s][1] for s in tr])
        if perm_rng is not None:      # flip the two labels of each window at random (a paired permutation)
            parts = []
            for s in tr:
                n = cache[s][1].size // 2; f = perm_rng.random(n) < 0.5
                yy = cache[s][1].copy(); yy[:n][f] = 0; yy[n:][f] = 1; parts.append(yy)
            y = np.concatenate(parts)
        sd = Std().fit(X)
        Xt, yt, st, nr = cache[t]
        if method == "lr":
            w = logreg(sd(X), y); sc = lr_score(w, sd(Xt))
        else:
            v = lda(sd(X), y); sc = sd(Xt) @ v
        out[t] = (sc, yt, st, nr, (w if method == "lr" else v), sd)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pairs"); ap.add_argument("featdir"); ap.add_argument("outdir")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    pairs = pd.read_csv(a.pairs, sep="\t")
    D = load(a.featdir, pairs)
    pairs = pairs[pairs.srx.isin(D)].reset_index(drop=True)
    main_srx = list(pairs.srx[pairs.group == "main"])
    other = list(pairs.srx[pairs.group != "main"])
    info = pairs.set_index("srx")
    print("pairs with features:", len(D), "main:", len(main_srx), "other:", other, flush=True)
    rows, imp_rows = [], []
    combos = list(itertools.product(WS, COMPS, ("raw", "norm", "spec"))) +         [(W, "main", f) for W in WS for f in ("norm_noparity", "norm_noacf", "norm_shape")]
    for W, comp, fset in combos:
        for method in (("lr", "lda") if comp == "main" and fset in ("raw", "norm", "spec") else ("lr",)):
            res = lopo(D, main_srx, main_srx + other, W, comp, fset, method)
            for t, (sc, y, st, nr, w, sd) in res.items():
                r = dict(W=W, comparison=comp, fset=fset, method=method, srx=t, group=info.group[t],
                         assay=info.assay[t], layout=info.layout[t], cls=info.cls[t], stratum="all", auc=fast_auc(sc, y))
                rows.append(r)
                for k, nm in STRATA.items():
                    m = st == k
                    rows.append(dict(r, stratum=nm, auc=fast_auc(sc[m], y[m])))
                q = np.quantile(nr, [1 / 3, 2 / 3])
                for lab, m in (("nr_low", nr <= q[0]), ("nr_high", nr > q[1])):
                    rows.append(dict(r, stratum=lab, auc=fast_auc(sc[m], y[m])))
            print(f"W={W} {comp} {fset} {method}: median AUC main pairs "
                  f"{np.median([fast_auc(res[t][0], res[t][1]) for t in main_srx]):.3f}", flush=True)
            # permutation importance, main comparison, logistic regression
            if comp == "main" and method == "lr" and fset in ("raw", "norm"):
                names = np.array(D[main_srx[0]]["win_feats"])[feat_cols(D[main_srx[0]]["win_feats"], fset)]
                rng = np.random.default_rng(1)
                for t in main_srx:
                    sc, y, st, nr, w, sd = res[t]
                    Xt = sd(comp_data(D, t, W, comp, fset)[0]); base = fast_auc(sc, y)
                    for j, n in enumerate(names):
                        Xp = Xt.copy(); Xp[:, j] = rng.permutation(Xp[:, j])
                        imp_rows.append(dict(W=W, fset=fset, srx=t, feature=n, coef=w[j],
                                             auc_drop=base - fast_auc(lr_score(w, Xp), y)))
    L = pd.DataFrame(rows); L.to_csv(f"{a.outdir}/srcdet_auc_lopo.tsv", sep="\t", index=False, float_format="%.4f")
    S = (L[L.group == "main"].groupby(["W", "comparison", "fset", "method", "stratum"]).auc
         .agg(["median", "min", "max", "count"]).reset_index())
    S.to_csv(f"{a.outdir}/srcdet_auc_summary.tsv", sep="\t", index=False, float_format="%.4f")
    I = pd.DataFrame(imp_rows)
    I.groupby(["W", "fset", "feature"]).agg(auc_drop_median=("auc_drop", "median"), auc_drop_mean=("auc_drop", "mean"),
                                           coef_median=("coef", "median")).reset_index() \
        .sort_values(["W", "fset", "auc_drop_median"], ascending=[True, True, False]) \
        .to_csv(f"{a.outdir}/srcdet_importance.tsv", sep="\t", index=False, float_format="%.4f")

    # single-feature effect sizes: per pair and stratum, paired difference of each feature, label 1 minus label 0
    eff = []
    for W, comp in itertools.product(WS, COMPS):
        t1, t0 = COMPS[comp]
        for srx in main_srx + other:
            d = D[srx]; names = list(d["win_feats"])
            F1 = d[f"w{W}_feat_{t1}"].astype(np.float64); F0 = d[f"w{W}_feat_{t0}"].astype(np.float64)
            for k, nm in list(STRATA.items()) + [(None, "all")]:
                m = np.ones(len(F1), bool) if k is None else d[f"w{W}_stratum"] == k
                if m.sum() < 10:
                    continue
                for j, n in enumerate(names):
                    a1, a0 = F1[m, j], F0[m, j]; df = a1 - a0
                    psd = np.sqrt((a1.var() + a0.var()) / 2)
                    eff.append(dict(W=W, comparison=comp, srx=srx, group=info.group[srx], stratum=nm, feature=n,
                                    mean_label1=a1.mean(), mean_label0=a0.mean(), mean_diff=df.mean(),
                                    cohen_d=df.mean() / psd if psd > 0 else 0.0,
                                    paired_dz=df.mean() / df.std() if df.std() > 0 else 0.0,
                                    single_auc=fast_auc(np.r_[a1, a0], np.r_[np.ones(m.sum()), np.zeros(m.sum())])))
    E = pd.DataFrame(eff); E.to_csv(f"{a.outdir}/srcdet_effect_pairs.tsv", sep="\t", index=False, float_format="%.4g")
    Em = E[E.group == "main"].groupby(["W", "comparison", "stratum", "feature"]).agg(
        cohen_d_median=("cohen_d", "median"), paired_dz_median=("paired_dz", "median"),
        single_auc_median=("single_auc", "median"), n_pairs=("srx", "count"),
        n_positive=("mean_diff", lambda v: int((v > 0).sum())),
        rel_diff_median=("mean_diff", "median")).reset_index()
    Em.to_csv(f"{a.outdir}/srcdet_effect.tsv", sep="\t", index=False, float_format="%.4g")

    # within-pair separability (train on odd chromosomes, test on even), and between experiments of one assay
    wrows = []

    def within(X1, X0, c1, c0):
        X = np.vstack([X1, X0]); y = np.r_[np.ones(len(X1)), np.zeros(len(X0))]; c = np.r_[c1, c0]
        tr = c % 2 == 0
        sd = Std().fit(X[tr]); w = logreg(sd(X[tr]), y[tr])
        return fast_auc(lr_score(w, sd(X[~tr])), y[~tr])
    for W, fset in itertools.product(WS, ("raw", "norm")):
        for srx in main_srx:
            d = D[srx]; c = d[f"w{W}_chrom"]
            for comp, (t1, t0) in COMPS.items():
                wrows.append(dict(W=W, fset=fset, comparison=comp, a=srx, b=srx, assay=info.assay[srx],
                                  auc=within(block(D, srx, W, t1, fset), block(D, srx, W, t0, fset), c, c)))
        for assay, g in pairs[pairs.group == "main"].groupby("assay"):
            for s1, s2 in itertools.combinations(sorted(g.srx), 2):
                wrows.append(dict(W=W, fset=fset, comparison="ctrl_d_between_experiments", a=s1, b=s2, assay=assay,
                                  auc=within(block(D, s1, W, "ref", fset), block(D, s2, W, "ref", fset),
                                             D[s1][f"w{W}_chrom"], D[s2][f"w{W}_chrom"])))
    Wt = pd.DataFrame(wrows); Wt.to_csv(f"{a.outdir}/srcdet_within.tsv", sep="\t", index=False, float_format="%.4f")

    # label permutation (paired flips in training), headline settings
    prow = []
    for W, fset in itertools.product(WS, ("raw", "norm")):
        for rep in range(3):
            res = lopo(D, main_srx, main_srx, W, "main", fset, "lr", perm_rng=np.random.default_rng(100 + rep))
            prow.append(dict(W=W, fset=fset, rep=rep, median_auc=np.median([fast_auc(v[0], v[1]) for v in res.values()])))
    pd.DataFrame(prow).to_csv(f"{a.outdir}/srcdet_perm.tsv", sep="\t", index=False, float_format="%.4f")

    # layout control: SE versus PE reference tracks (out-of-fold scores pooled over pairs)
    lrow = []
    for W, fset in itertools.product(WS, ("raw", "norm")):
        sc_all, y_all = [], []
        for t in main_srx:
            tr = [s for s in main_srx if s != t]
            X = np.vstack([block(D, s, W, "ref", fset) for s in tr])
            y = np.concatenate([np.full(len(D[s][f"w{W}_stratum"]), float(info.layout[s] == "PE")) for s in tr])
            sd = Std().fit(X); w = logreg(sd(X), y)
            sc_all.append(lr_score(w, sd(block(D, t, W, "ref", fset))))
            y_all.append(np.full(len(sc_all[-1]), float(info.layout[t] == "PE")))
        lrow.append(dict(W=W, fset=fset, auc_pooled=fast_auc(np.concatenate(sc_all), np.concatenate(y_all)),
                         auc_pair_median_score=fast_auc(np.array([np.median(s) for s in sc_all]),
                                                        np.array([v[0] for v in y_all]))))
    pd.DataFrame(lrow).to_csv(f"{a.outdir}/srcdet_layout.tsv", sep="\t", index=False, float_format="%.4f")

    # track level: one feature vector per chromosome
    crow = []
    for comp, (t1, t0) in COMPS.items():
        for fset in ("raw", "norm"):
            names = list(D[main_srx[0]]["chr_feats"])
            cols = [i for i, n in enumerate(names) if fset == "raw" and n != "cv2" or fset == "norm" and n not in ("logmean", "fano")]
            get = lambda s, t: np.nan_to_num(D[s][f"chr_feat_{t}"][:, cols])  # noqa: E731
            sc_all, y_all = [], []
            for t in main_srx + other:
                tr = [s for s in main_srx if s != t]
                X = np.vstack([np.vstack([get(s, t1), get(s, t0)]) for s in tr])
                y = np.concatenate([np.r_[np.ones(len(get(s, t1))), np.zeros(len(get(s, t0)))] for s in tr])
                sd = Std().fit(X); w = logreg(sd(X), y, lam=1e-2)
                Xt = np.vstack([get(t, t1), get(t, t0)]); yt = np.r_[np.ones(len(get(t, t1))), np.zeros(len(get(t, t0)))]
                sc = lr_score(w, sd(Xt))
                crow.append(dict(comparison=comp, fset=fset, srx=t, group=info.group[t], auc=fast_auc(sc, yt)))
    C = pd.DataFrame(crow); C.to_csv(f"{a.outdir}/srcdet_chrom_auc.tsv", sep="\t", index=False, float_format="%.4f")
    print(C[C.group == "main"].groupby(["comparison", "fset"]).auc.median())
    print(S[S.stratum == "all"].to_string())


if __name__ == "__main__":
    main()
