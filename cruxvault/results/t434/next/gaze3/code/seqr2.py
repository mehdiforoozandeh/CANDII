"""gaze3 question 1: how much of the cell-invariant and the cell-specific part of each assay
do sequence and annotation features explain, on held-out chromosomes?

    python seqr2.py 40      (1 kb blocks)      python seqr2.py 400   (10 kb blocks)

Fit on chr1, score on chr8 and chr21. Per assay with >= 4 training cells: the target matrix is
[cross-cell mean of the training cells, and for each training cell its track minus the mean of
the OTHER cells]. Predictors: ridge and a 2-layer MLP, on "seq" features and on "seq + ann".
Noise correction for a cell-specific part S: r_nf^2 = r(f, S_half1) r(f, S_half2) / r(S_half1, S_half2).
Output out/seqr2_<k>.json.
"""
import sys, time
import numpy as np
import g3, feat

K = int(sys.argv[1])
IDX = g3.index(); MEANS = np.array(g3.meta()["means"], np.float32)
t0 = time.time()


def tracks(name, chrom, rows):
    v = np.load(g3.CACHE / chrom / "valid.npy")
    nv = g3.pool_sum(v.astype(np.float32), 40)
    k1 = np.asarray(g3.mat("k1_" + name, chrom)[rows], np.float32)
    f = 0.5 if name in ("pr1", "pr2") else 1.0
    if K != 40:
        m = K // 40; n = (nv.size // m) * m
        nv = nv[:n].reshape(-1, m).sum(1); k1 = k1[:, :n].reshape(len(rows), -1, m).sum(2)
    ok = nv >= 0.5 * K
    return np.arcsinh(k1 / (np.maximum(nv, 1) * MEANS[rows, None] * f)), ok


F = {}
for c in g3.DISC:
    names, grp, X = feat.coarse(c, K)
    F[c] = X
print("features", X.shape, time.time() - t0, flush=True)
seqcols = np.flatnonzero(grp == "seq"); allcols = np.arange(len(grp))
assays = {}
for i, r in enumerate(IDX):
    if r["in_eic"] == "train":
        assays.setdefault(r["assay"], []).append(i)
out = {"k_bins": K, "n_features": {"seq": int(len(seqcols)), "seq+ann": int(len(allcols))}, "assays": {}}
for a, rows in sorted(assays.items(), key=lambda kv: -len(kv[1])):
    if len(rows) < 4:
        continue
    T, OK = {}, {}
    H1, H2 = {}, {}
    for c in g3.DISC:
        T[c], OK[c] = tracks("base", c, rows); H1[c], _ = tracks("pr1", c, rows); H2[c], _ = tracks("pr2", c, rows)
    def targets(Tc):
        s = Tc.sum(0); n = Tc.shape[0]
        return np.concatenate([(s / n)[None], Tc - (s[None] - Tc) / (n - 1)], 0).T      # [blocks x (1+n)]
    def spec_half(Hc, Tc):                                        # half track minus mean of the other cells (full depth)
        s = Tc.sum(0); n = Tc.shape[0]
        return (Hc - (s[None] - Tc) / (n - 1)).T
    Ytr = targets(T["chr1"])[OK["chr1"]]
    res = {"n_cells": len(rows), "rows": rows}
    var_tot = np.mean([T[c][:, OK[c]].var(1).mean() for c in ("chr8", "chr21")])
    for fs, cols in (("seq", seqcols), ("seq+ann", allcols)):
        Xtr = F["chr1"][OK["chr1"]][:, cols]
        for mname, fit in (("ridge", feat.ridge_fit), ("mlp", feat.mlp_fit)):
            f = fit(Xtr, Ytr)
            r2s, rnf, r12 = [], [], []
            for c in ("chr8", "chr21"):
                Yte = targets(T[c])[OK[c]]; P = f(F[c][OK[c]][:, cols])
                r2s.append(feat.r2(Yte, P))
                s1 = spec_half(H1[c], T[c])[OK[c]]; s2 = spec_half(H2[c], T[c])[OK[c]]
                c1 = feat.corr_cols(P[:, 1:], s1); c2 = feat.corr_cols(P[:, 1:], s2); c12 = feat.corr_cols(s1, s2)
                rnf.append(np.sign(c1) * c1 * c2 / np.maximum(c12, 1e-3)); r12.append(c12)
            r2s = np.mean(r2s, 0); rnf = np.mean(rnf, 0); r12 = np.mean(r12, 0)
            res[f"{fs}/{mname}"] = {"r2_mean": float(r2s[0]), "r2_specific": r2s[1:].tolist(),
                                    "r2nf_specific": rnf.tolist(), "half_corr_specific": r12.tolist()}
            print(a, len(rows), fs, mname, "mean %.3f" % r2s[0], "spec med %.4f" % np.median(r2s[1:]),
                  "spec nf med %.4f" % np.median(rnf), "halfcorr %.3f" % np.median(r12), int(time.time() - t0), flush=True)
    # share of the track variance held by the leave-one-out mean
    sh = []
    for c in ("chr8", "chr21"):
        Y = targets(T[c])[OK[c]]; sh.append(1 - Y[:, 1:].var(0) / T[c][:, OK[c]].var(1))
    res["share_var_loo_mean"] = np.mean(sh, 0).tolist()
    out["assays"][a] = res
    g3.dump(f"seqr2_{K}.json", out)
print("DONE", time.time() - t0)
