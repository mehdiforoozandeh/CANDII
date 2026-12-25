"""gaze3 question 1, second pass: what part of a track that the cross-cell inputs do NOT carry
can sequence features explain, at 1 kb or 10 kb blocks?

    python seqr2b.py 40 [fit=chr1] [test=chr8,chr21] [tag=disc]

Three definitions of "what is left", per track, in arcsinh(count / mean) on block sums:
  minus_mean     t - mean of the other training cells (same assay)
  minus_affine   t - (a M + b C + c): least squares on the fit chromosome, M the mean of the other
                 cells and C the mean of the training controls (removes scale and background)
  minus_ladder   block mean of the 25 bp residual of the linear baseline (ladder targets only)
Feature groups: "gcmap" (GC, CpG, Umap mappability, segmental duplication: 12 columns),
"seq" (all sequence-derived), "seq+ann". Ridge and a 2-layer MLP, fit on the fit chromosome,
R^2 on the test chromosomes. Output out/seqr2b_<k>_<tag>.json.
"""
import sys, time
import numpy as np
import g3, feat, ladder

K = int(sys.argv[1]); FIT = sys.argv[2] if len(sys.argv) > 2 else "chr1"
TEST = (sys.argv[3] if len(sys.argv) > 3 else "chr8,chr21").split(","); TAG = sys.argv[4] if len(sys.argv) > 4 else "disc"
RIDGE_ONLY = len(sys.argv) > 5      # also writes the cross-track transfer matrix
IDX = g3.index(); MEANS = np.array(g3.meta()["means"], np.float32)
t0 = time.time(); CH = [FIT] + TEST


def tracks(chrom, rows):
    v = np.load(g3.CACHE / chrom / "valid.npy"); nv = g3.pool_sum(v.astype(np.float32), 40)
    k1 = np.asarray(g3.mat("k1_base", chrom)[rows], np.float32)
    if K != 40:
        m = K // 40; n = (nv.size // m) * m
        nv = nv[:n].reshape(-1, m).sum(1); k1 = k1[:, :n].reshape(len(rows), -1, m).sum(2)
    return np.arcsinh(k1 / (np.maximum(nv, 1) * MEANS[rows, None])), nv >= 0.5 * K


def ladres(chrom, i):
    v = np.load(g3.CACHE / chrom / "valid.npy")
    r = (g3.tr(g3.mat("base", chrom)[i], MEANS[i]) - np.load(g3.CACHE / chrom / "lad" / f"{i}.npy").astype(np.float32)) * v
    n = (r.size // K) * K
    return r[:n].reshape(-1, K).sum(1) / np.maximum(v[:n].reshape(-1, K).sum(1), 1)


F = {}
for c in CH:
    names, grp, X = feat.coarse(c, K); F[c] = X
rep = np.array([n.startswith("rep_") for n in names]); k4 = np.array([n.startswith("k4_") for n in names]); mot = np.array([n.startswith("mhit_") or n.startswith("mmax_") for n in names])
gm = np.array([n in ("gc", "cpg", "cpg_oe", "gc_s10", "cpg_s10", "gc_s100", "cpg_s100", "segdup", "umap", "cgi", "cgi_any", "cgi_logdist") for n in names])
SETS = {"gcmap": np.flatnonzero(gm), "seq": np.flatnonzero(grp == "seq"), "seq+ann": np.arange(len(grp))}
if RIDGE_ONLY:
    SETS.update({"gcmap+repeats": np.flatnonzero(gm | rep), "gcmap+kmers": np.flatnonzero(gm | k4), "gcmap+motifs": np.flatnonzero(gm | mot),
                 "ann_only": np.flatnonzero(grp == "ann")})
ALL = list(range(len(IDX)))
T, OK = {}, {}
for c in CH:
    T[c], OK[c] = tracks(c, ALL)
ctl_rows = [i for i, r in enumerate(IDX) if r["assay_class"] == "control" and r["in_eic"] == "train"]
CM = {c: T[c][ctl_rows].mean(0) for c in CH}
trainrows = {}
for i, r in enumerate(IDX):
    if r["in_eic"] == "train":
        trainrows.setdefault(r["assay"], []).append(i)
LT = ladder.targets()
MID = {r["measurement_id"]: i for i, r in enumerate(IDX)}
cols_meta, Y = [], {c: [] for c in CH}
for i, r in enumerate(IDX):
    rows = [j for j in trainrows.get(r["assay"], []) if j != i]
    if len(rows) < 3:
        continue
    if r["assay_class"] == "control":                   # a control minus the mean of the other training controls
        Mc = {c: T[c][rows].mean(0) for c in CH}
        for c in CH:
            Y[c].append(T[c][i] - Mc[c])
        cols_meta.append((i, "control_minus_mean"))
        continue
    M = {c: T[c][rows].mean(0) for c in CH}
    A = np.stack([M[FIT], CM[FIT], np.ones_like(M[FIT])], 1)[OK[FIT]]
    w = np.linalg.lstsq(A, T[FIT][i][OK[FIT]], rcond=None)[0]
    for c in CH:
        Y[c].append(T[c][i] - M[c]); Y[c].append(T[c][i] - (w[0] * M[c] + w[1] * CM[c] + w[2]))
    cols_meta += [(i, "minus_mean"), (i, "minus_affine")]
    j = MID.get(r["control_measurement_id"])
    if j is not None:                                   # the experiment's own control in place of the mean control
        A2 = np.stack([M[FIT], T[FIT][j], CM[FIT], np.ones_like(M[FIT])], 1)[OK[FIT]]
        w2 = np.linalg.lstsq(A2, T[FIT][i][OK[FIT]], rcond=None)[0]
        for c in CH:
            Y[c].append(T[c][i] - (w2[0] * M[c] + w2[1] * T[c][j] + w2[2] * CM[c] + w2[3]))
        cols_meta.append((i, "minus_affine_ownctl"))
    if i in LT:
        for c in CH:
            Y[c].append(ladres(c, i))
        cols_meta.append((i, "minus_ladder"))
    for c in CH:
        Y[c].append(T[c][i])
    cols_meta.append((i, "track"))
Y = {c: np.stack(Y[c], 1) for c in CH}
print("targets", Y[FIT].shape, time.time() - t0, flush=True)
out = {"k_bins": K, "fit": FIT, "test": TEST, "cols": [{"row": i, "kind": k, "assay": IDX[i]["assay"], "role": IDX[i]["in_eic"],
                                                           "assay_class": IDX[i]["assay_class"]} for i, k in cols_meta],
       "n_features": {k: int(len(v)) for k, v in SETS.items()}, "r2": {}}
Xte = np.concatenate([F[c][OK[c]] for c in TEST]); Yte = np.concatenate([Y[c][OK[c]] for c in TEST])
out["var_test"] = Yte.var(0).tolist()
kinds = np.array([k for _, k in cols_meta])
out["single_feature_corr"] = {n: feat.corr_cols(np.repeat(Xte[:, [names.index(n)]], Yte.shape[1], 1), Yte).tolist()
                              for n in ("gc", "gc_s10", "cpg", "umap", "rep_1", "rep_4", "cgi", "segdup")}
for fs, cols in SETS.items():
    for mname, fit in (("ridge", feat.ridge_fit), ("mlp", lambda X, Y: feat.mlp_fit(X, Y, epochs=30 if K == 40 else 150)))[:1 if RIDGE_ONLY else 2]:
        f = fit(F[FIT][OK[FIT]][:, cols], Y[FIT][OK[FIT]])
        P = f(Xte[:, cols]); r2 = feat.r2(Yte, P)
        if RIDGE_ONLY and fs == "seq":
            Pz = (P - P.mean(0)) / (P.std(0) + 1e-9); Yz = (Yte - Yte.mean(0)) / (Yte.std(0) + 1e-9)
            np.savez_compressed(g3.OUT / f"transfer_{K}_{TAG}.npz", corr=(Pz.T @ Yz / len(Pz)).astype(np.float32),
                                pp=(Pz.T @ Pz / len(Pz)).astype(np.float32), yy=(Yz.T @ Yz / len(Yz)).astype(np.float32)); out["r2"][f"{fs}|{mname}"] = r2.tolist()
        print(fs, mname, {k: round(float(np.median(r2[kinds == k])), 4) for k in ("track", "minus_mean", "minus_affine", "minus_affine_ownctl", "minus_ladder")}, int(time.time() - t0), flush=True)
        g3.dump(f"seqr2b_{K}_{TAG}{'_ridge' if RIDGE_ONLY else ''}.json", out)
print("DONE")
