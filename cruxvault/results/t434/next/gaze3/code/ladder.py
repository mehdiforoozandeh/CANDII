"""gaze3: the linear baseline (the ladder of the first gaze, without the principal directions).

    python ladder.py fit            fit on chr1, write predictions for chr1, chr8, chr21
    python ladder.py apply chr10,chr19   (attack step only) apply the stored weights

Targets: the 45 validation tracks and every third training non-control track. Features, all in
the transform arcsinh(count / track mean), each also smoothed over 5 bins (125 bp) and 40 bins
(1 kb): the mean of the other training cells for the target assay; every other training track
of the target's cell (controls included); the cross-cell mean of each of those assays.
Fit: ridge on every 4th valid bin of chr1.  Output: cache/<chrom>/lad/<row>.npy float16 = the
prediction in transform units; out/ladder.json = Pearson per target on chr8 + chr21.
"""
import json, sys, time
from multiprocessing import Pool
import numpy as np
from scipy.ndimage import uniform_filter1d
import g3

IDX = g3.index(); META = g3.meta(); MEANS = META["means"]
TRAIN = [i for i, r in enumerate(IDX) if r["in_eic"] == "train"]
NA = {}
for i in TRAIN:
    NA[IDX[i]["assay"]] = NA.get(IDX[i]["assay"], 0) + 1


def targets():
    val = [i for i, r in enumerate(IDX) if r["in_eic"] == "val" and r["assay_class"] != "control"]
    tr = [i for i in TRAIN if IDX[i]["assay_class"] != "control"][::3]
    return [i for i in val + tr if NA.get(IDX[i]["assay"], 0) - (IDX[i]["in_eic"] == "train") >= 1]


def feats(i, chrom):
    """generator of (name, 25 bp feature vector) for target row i on one chromosome"""
    B = g3.mat("base", chrom); r = IDX[i]
    a = r["assay"]; own = g3.tr(B[i], MEANS[i]) if r["in_eic"] == "train" else 0.0
    n = NA[a] - (r["in_eic"] == "train")
    m = (np.load(g3.CACHE / chrom / f"xsum_{a}.npy") - own) / n
    base = [("xmean", m)]
    seen = set()
    for j in TRAIN:
        if IDX[j]["cell"] == r["cell"] and j != i and IDX[j]["assay"] != a and IDX[j]["assay"] not in seen:
            seen.add(IDX[j]["assay"])
            base.append(("in_" + IDX[j]["assay"], g3.tr(B[j], MEANS[j])))
            base.append(("xm_" + IDX[j]["assay"], np.load(g3.CACHE / chrom / f"xsum_{IDX[j]['assay']}.npy") / NA[IDX[j]["assay"]]))
    for name, x in base:
        yield name, x
        yield name + "_s5", uniform_filter1d(x, 5, mode="nearest")
        yield name + "_s40", uniform_filter1d(x, 40, mode="nearest")


def fit(i):
    t0 = time.time()
    v = np.load(g3.CACHE / "chr1" / "valid.npy")
    sel = np.flatnonzero(v)[::4]
    X = np.stack([x[sel] for _, x in feats(i, "chr1")], 1)
    names = [n for n, _ in feats_names(i)]
    y = g3.tr(g3.mat("base", "chr1")[i], MEANS[i])[sel].astype(np.float64)
    mu = X.mean(0, dtype=np.float64); ym = y.mean()
    A = np.zeros((X.shape[1],) * 2); g = np.zeros(X.shape[1])
    for s0 in range(0, len(X), 200_000):
        Xc = X[s0:s0 + 200_000].astype(np.float64) - mu
        A += Xc.T @ Xc; g += Xc.T @ (y[s0:s0 + 200_000] - ym)
    del X
    lam = 1e-4 * np.trace(A) / A.shape[0]
    w = np.linalg.solve(A + lam * np.eye(A.shape[0]), g)
    b = ym - mu @ w
    np.savez(g3.CACHE / "ladw" / f"{i}.npz", w=w, b=b, names=np.array(names))
    res = apply_one(i, ("chr1", "chr8", "chr21"), w, b)
    res["seconds"] = time.time() - t0
    return res


def feats_names(i):
    r = IDX[i]; a = r["assay"]; out = ["xmean"]; seen = set()
    for j in TRAIN:
        if IDX[j]["cell"] == r["cell"] and j != i and IDX[j]["assay"] != a and IDX[j]["assay"] not in seen:
            seen.add(IDX[j]["assay"]); out += ["in_" + IDX[j]["assay"], "xm_" + IDX[j]["assay"]]
    return [(n + s, None) for n in out for s in ("", "_s5", "_s40")]


def apply_one(i, chroms, w=None, b=None):
    if w is None:
        z = np.load(g3.CACHE / "ladw" / f"{i}.npz"); w, b = z["w"], float(z["b"])
    r = IDX[i]; res = {"row": i, "track": r["eic_track"], "assay": r["assay"], "cell": r["cell"], "role": r["in_eic"],
                       "n_feat": int(len(w)), "pearson": {}, "pearson_xmean": {}}
    for c in chroms:
        (g3.CACHE / c / "lad").mkdir(exist_ok=True)
        p = None; xm = None
        for k, (name, x) in enumerate(feats(i, c)):
            if p is None:
                p = np.full(x.size, b, np.float32); xm = x
            p += np.float32(w[k]) * x
        np.save(g3.CACHE / c / "lad" / f"{i}.npy", p.astype(np.float16))
        v = np.load(g3.CACHE / c / "valid.npy")
        y = g3.tr(g3.mat("base", c)[i], MEANS[i])
        res["pearson"][c] = g3.pearson(p[v].astype(np.float64), y[v].astype(np.float64))
        res["pearson_xmean"][c] = g3.pearson(xm[v].astype(np.float64), y[v].astype(np.float64))
    return res


def _apply(job):
    return apply_one(*job)


if __name__ == "__main__":
    mode = sys.argv[1]
    T = targets()
    (g3.CACHE / "ladw").mkdir(exist_ok=True)
    with Pool(g3.NCPU) as p:
        if mode == "fit":
            res = []
            for r in p.imap_unordered(fit, T):
                res.append(r); print(r["track"], r["assay"], r["pearson"], int(r["seconds"]), flush=True)
            g3.dump("ladder.json", {"targets": res})
        else:
            chroms = tuple(sys.argv[2].split(","))
            res = p.map(_apply, [(i, chroms) for i in T])
            g3.dump("ladder_conf.json", {"targets": res})
    val = [r for r in res if r["role"] == "val"]
    for nm, rr in (("val", val), ("train", [r for r in res if r["role"] == "train"])):
        for c in rr[0]["pearson"]:
            print(nm, c, "ladder", np.median([r["pearson"][c] for r in rr]), "xmean", np.median([r["pearson_xmean"][c] for r in rr]), len(rr))
    print("DONE")
