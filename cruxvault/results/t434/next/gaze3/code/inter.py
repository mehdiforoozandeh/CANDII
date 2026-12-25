"""gaze3 question 3: does an annotation mark bins where the track is predictable from the same
inputs in a different way (an interaction that one set of weights for all bins misses)?

    python inter.py

Per ladder target: the ladder features (cross-cell mean, the cell's other assays, smoothed
copies) on every 6th valid bin of chr1 (fit) and of chr8 + chr21 (test). For each partition of
the bins into annotation classes, compare on the test bins
  global:   one weight vector + one intercept per class
  by class: one ridge weight vector per class
A partition into random classes of the same sizes is the null for the extra parameters.
Output out/inter.json: per target and partition, test MSE of both, in total and per class.
"""
import sys, time
from multiprocessing import Pool
import numpy as np
import g3, ladder, lens

IDX = g3.index(); MEANS = g3.meta()["means"]
TEST = tuple((sys.argv[1] if len(sys.argv) > 1 else "chr8,chr21").split(",")); TAG = sys.argv[2] if len(sys.argv) > 2 else "disc"
VAL_ONLY = len(sys.argv) > 3
PARTS = {}
SEL = {}


def setup():
    for c in ("chr1",) + TEST:
        v = np.load(g3.CACHE / c / "valid.npy"); SEL[c] = np.flatnonzero(v)[::6]
        L = lens.lenses(c); s = SEL[c]
        cgi = L["cpg_island"][0][s]; tss = np.abs(np.asarray(g3.ann("tss_dist", c))[s]); gb = L["gene_strand"][0][s] > 0
        rc = L["repeat_class"][0][s]
        P = {}
        P["cpg_island"] = np.where(cgi <= 1, 0, 1)                                   # island or shore | rest
        P["tss"] = np.where(tss <= 40, 0, np.where(tss <= 400, 1, np.where(gb, 2, 3)))   # <=1 kb | 1-10 kb | gene body | intergenic
        P["repeat"] = np.select([rc == 0, rc == 1, rc == 4, np.isin(rc, [7, 8, 9, 10, 11])], [0, 1, 2, 3], 4)
        P["gc_1kb"] = np.digitize(L["gc_1kb"][0][s], [2, 5])                         # GC terciles (approx.)
        P["phastcons"] = (L["phastcons"][0][s] >= 3).astype(int)
        P["ctcf_motif"] = (L["motif_CTCF"][0][s] > 0).astype(int)
        P["umap"] = (L["umap36"][0][s] < 3).astype(int)
        P["ccre_EXTERNAL"] = np.minimum(L["ccre_EXTERNAL"][0][s], 4)
        rng = np.random.default_rng(1)
        P["random_like_tss"] = rng.permutation(P["tss"]); P["random_like_cpg_island"] = rng.permutation(P["cpg_island"])
        PARTS[c] = P


def solve(X, y, lam=1e-4):
    mu = X.mean(0, dtype=np.float64); ym = y.mean(dtype=np.float64)
    Xc = X.astype(np.float64) - mu
    A = Xc.T @ Xc; A += lam * np.trace(A) / len(A) * np.eye(len(A))
    w = np.linalg.solve(A, Xc.T @ (y - ym))
    return w, ym - mu @ w


def one(i):
    t0 = time.time()
    Xtr = np.stack([x[SEL["chr1"]] for _, x in ladder.feats(i, "chr1")], 1)
    ytr = g3.tr(g3.mat("base", "chr1")[i], MEANS[i])[SEL["chr1"]].astype(np.float64)
    Xte = np.concatenate([np.stack([x[SEL[c]] for _, x in ladder.feats(i, c)], 1) for c in TEST])
    yte = np.concatenate([g3.tr(g3.mat("base", c)[i], MEANS[i])[SEL[c]] for c in TEST]).astype(np.float64)
    w, b = solve(Xtr, ytr)
    rtr = ytr - (Xtr @ w + b); rte = yte - (Xte @ w + b)
    r = IDX[i]; out = {"row": i, "track": r["eic_track"], "assay": r["assay"], "cell": r["cell"], "role": r["in_eic"],
                       "var_test": float(yte.var()), "mse_global": float((rte ** 2).mean()), "parts": {}}
    for pn in PARTS["chr1"]:
        ktr = PARTS["chr1"][pn]; kte = np.concatenate([PARTS[c][pn] for c in TEST])
        nc = int(max(ktr.max(), kte.max())) + 1
        seg, sec, ns = np.zeros(nc), np.zeros(nc), np.zeros(nc)
        for k in range(nc):
            a, z = ktr == k, kte == k
            if a.sum() < 20 * Xtr.shape[1] or z.sum() == 0:
                d = rte[z] - (rtr[a].mean() if a.any() else 0); seg[k] = (d ** 2).sum(); sec[k] = seg[k]; ns[k] = z.sum(); continue
            seg[k] = ((rte[z] - rtr[a].mean()) ** 2).sum()                           # global weights, class intercept
            wk, bk = solve(Xtr[a], ytr[a]); sec[k] = ((yte[z] - (Xte[z] @ wk + bk)) ** 2).sum(); ns[k] = z.sum()
        out["parts"][pn] = {"mse_global_icpt": float(seg.sum() / ns.sum()), "mse_by_class": float(sec.sum() / ns.sum()),
                            "n": ns.tolist(), "class_mse_global": (seg / np.maximum(ns, 1)).tolist(),
                            "class_mse_by_class": (sec / np.maximum(ns, 1)).tolist()}
    out["seconds"] = time.time() - t0
    return out


if __name__ == "__main__":
    setup()
    T = [i for i in ladder.targets() if not VAL_ONLY or IDX[i]["in_eic"] == "val"]
    if len(sys.argv) > 4:                     # second job over the same targets in reverse order; merged by collect.py
        T = T[::-1]
    res = []
    with Pool(g3.NCPU) as p:
        for o in p.imap_unordered(one, T):
            res.append(o); print(o["track"], o["assay"], "glob %.4f" % o["mse_global"],
                                 {k: round(v["mse_global_icpt"] - v["mse_by_class"], 5) for k, v in o["parts"].items()}, int(o["seconds"]), flush=True)
            g3.dump("inter.json" if TAG == "disc" else f"inter_{TAG}.json", {"targets": res})
    print("DONE")
