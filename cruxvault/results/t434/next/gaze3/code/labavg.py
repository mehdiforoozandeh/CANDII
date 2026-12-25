"""gaze3: is a lab-matched cross-cell average a better input than the all-lab average?

    python labavg.py [fit=chr1] [test=chr8,chr21] [tag=disc]

Per non-control base view with at least 2 other training cells of the same assay from the same
lab and at least 2 from other labs. Predictors of the track (arcsinh of count / mean on 1 kb and
10 kb blocks; least squares on the fit chromosome, R^2 on the test chromosomes):
  all        mean of all other training cells (same assay)
  same_lab   mean of the other cells from the track's lab
  other_lab  mean of the other cells from other labs
  all+gc     all, plus GC fraction of the block and of the 10-block neighbourhood (track-specific fit)
  all+same   all and same_lab together
  all+ctl    all, plus the mean of the training controls of the track's lab
Output out/labavg_<tag>.json.
"""
import sys
import numpy as np
import g3, feat

FIT = sys.argv[1] if len(sys.argv) > 1 else "chr1"; TEST = (sys.argv[2] if len(sys.argv) > 2 else "chr8,chr21").split(",")
TAG = sys.argv[3] if len(sys.argv) > 3 else "disc"; CH = [FIT] + TEST
IDX = g3.index(); MEANS = np.array(g3.meta()["means"], np.float32)
out = {"rows": []}
for K in (40, 400):
    T, OK, GC = {}, {}, {}
    for c in CH:
        v = np.load(g3.CACHE / c / "valid.npy"); nv = g3.pool_sum(v.astype(np.float32), 40); k1 = np.asarray(g3.mat("k1_base", c), np.float32)
        m = K // 40; n = (nv.size // m) * m
        nv = nv[:n].reshape(-1, m).sum(1); k1 = k1[:, :n].reshape(len(IDX), -1, m).sum(2)
        T[c] = np.arcsinh(k1 / (np.maximum(nv, 1) * MEANS[:, None])); OK[c] = nv >= 0.5 * K
        gc = feat.blocks(np.asarray(g3.ann("gc", c)), K) / 25
        from scipy.ndimage import uniform_filter1d
        GC[c] = np.stack([gc, uniform_filter1d(gc, 10, mode="nearest")], 1)
    for i, r in enumerate(IDX):
        if r["assay_class"] == "control":
            continue
        oth = [j for j, q in enumerate(IDX) if q["in_eic"] == "train" and q["assay"] == r["assay"] and q["cell"] != r["cell"]]
        same = [j for j in oth if IDX[j]["lab"] == r["lab"]]; diff = [j for j in oth if IDX[j]["lab"] != r["lab"]]
        if len(same) < 2 or len(diff) < 2:
            continue
        ctl = [j for j, q in enumerate(IDX) if q["in_eic"] == "train" and q["assay_class"] == "control" and q["lab"] == r["lab"] and q["cell"] != r["cell"]]
        def X(c, which):
            cols = {"all": [T[c][oth].mean(0)], "same_lab": [T[c][same].mean(0)], "other_lab": [T[c][diff].mean(0)],
                    "all+gc": [T[c][oth].mean(0), GC[c][:, 0], GC[c][:, 1]], "all+same": [T[c][oth].mean(0), T[c][same].mean(0)],
                    "all+ctl": [T[c][oth].mean(0)] + ([T[c][ctl].mean(0)] if ctl else [])}[which]
            return np.stack(cols + [np.ones_like(cols[0])], 1)
        rec = {"k": K, "row": i, "assay": r["assay"], "lab": r["lab"], "role": r["in_eic"], "cell": r["cell"], "n_same": len(same), "n_other": len(diff), "n_ctl": len(ctl)}
        yte = np.concatenate([T[c][i][OK[c]] for c in TEST])
        for which in ("all", "same_lab", "other_lab", "all+gc", "all+same", "all+ctl"):
            w = np.linalg.lstsq(X(FIT, which)[OK[FIT]], T[FIT][i][OK[FIT]], rcond=None)[0]
            p = np.concatenate([X(c, which)[OK[c]] for c in TEST]) @ w
            rec[which] = float(1 - ((yte - p) ** 2).sum() / ((yte - yte.mean()) ** 2).sum())
        out["rows"].append(rec)
    rr = [q for q in out["rows"] if q["k"] == K]
    print(K, len(rr), {w: round(float(np.median([q[w] for q in rr])), 4) for w in ("all", "same_lab", "other_lab", "all+gc", "all+same", "all+ctl")})
g3.dump(f"labavg_{TAG}.json", out)
print("DONE")
