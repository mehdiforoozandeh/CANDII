"""gaze3 question 4: signal classes tied to sequence that look like mapping or copy artifacts.

    python artifact.py [chr1,chr8,chr21] [tag]

1 kb blocks (blocks with at least half their bins valid). Block classes from the sequence only:
clean | segdup (>= half the bins in a segmental duplication) | low_umap (>= half the bins with
fewer than 13 of 25 uniquely mappable 36-mer starts) | both | satellite (>= a quarter of the bins).
Per base view (367 experiments): share of blocks, mean fold (count over track mean) per class,
share of reads that the MAPQ filter removes per class (from the designed no-filter arm), share
of the track's top-1% blocks per class, and the correlation with the mean of the training
controls inside each class. Output out/artifact_<tag>.json.
"""
import sys
import numpy as np
import g3, feat

CHROMS = (sys.argv[1] if len(sys.argv) > 1 else "chr1,chr8,chr21").split(","); TAG = sys.argv[2] if len(sys.argv) > 2 else "disc"
IDX = g3.index(); MEANS = np.array(g3.meta()["means"])
LAB = ["clean", "segdup", "low_umap", "segdup+low_umap", "satellite"]
cls, nv, base, mq = [], [], [], []
for c in CHROMS:
    v = np.load(g3.CACHE / c / "valid.npy"); n = g3.pool_sum(v.astype(np.float32), 40)
    A = lambda nm: np.asarray(g3.ann(nm, c))
    sd = feat.blocks(A("segdup") > 0, 40) >= 0.5; lu = feat.blocks(A("umap36") < 13, 40) >= 0.5
    sat = feat.blocks(A("rep_class") == 13, 40) >= 0.25
    k = sd.astype(int) + 2 * lu; k[sat] = 4
    ok = n >= 20
    cls.append(k[ok]); nv.append(n[ok]); base.append(np.asarray(g3.mat("k1_base", c))[:, ok]); mq.append(np.asarray(g3.mat("k1_mapq0", c))[:, ok])
cls = np.concatenate(cls); nv = np.concatenate(nv); base = np.concatenate(base, 1); mq = np.concatenate(mq, 1)
fold = base / (nv[None] * MEANS[:, None])
ctl = fold[[i for i, r in enumerate(IDX) if r["assay_class"] == "control" and r["in_eic"] == "train"]].mean(0)
out = {"labels": LAB, "block_share": [float((cls == k).mean()) for k in range(5)], "n_blocks": int(cls.size), "tracks": []}
for i, r in enumerate(IDX):
    f = fold[i]; top = f >= np.quantile(f, 0.99)
    d = {"row": i, "assay": r["assay"], "assay_class": r["assay_class"], "role": r["in_eic"], "cell": r["cell"],
         "has_mapq0": int(r["has_mapq0"]), "mean_fold": [], "top1_share": [], "mapq_removed": [], "corr_ctl": [], "var_share": []}
    tv = ((f - f.mean()) ** 2).sum()
    for k in range(5):
        s = cls == k
        d["mean_fold"].append(float(f[s].mean())); d["top1_share"].append(float(top[s].sum() / top.sum()))
        d["var_share"].append(float(((f[s] - f.mean()) ** 2).sum() / tv))
        d["mapq_removed"].append(float(1 - base[i, s].sum() / max(mq[i, s].sum(), 1)) if int(r["has_mapq0"]) else None)
        d["corr_ctl"].append(g3.pearson(np.arcsinh(f[s]).astype(np.float64), np.arcsinh(ctl[s]).astype(np.float64)) if s.sum() > 50 else None)
    out["tracks"].append(d)
g3.dump(f"artifact_{TAG}.json", out)
for ac in sorted({r["assay_class"] for r in IDX}):
    rr = [t for t in out["tracks"] if t["assay_class"] == ac]
    print(ac, len(rr), "fold", np.round(np.median([t["mean_fold"] for t in rr], 0), 2), "top1", np.round(np.median([t["top1_share"] for t in rr], 0), 3),
          "mapq", np.round(np.median([t["mapq_removed"] for t in rr if t["has_mapq0"]], 0), 3))
print("block share", out["block_share"]); print("DONE")
