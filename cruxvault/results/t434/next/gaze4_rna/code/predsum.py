"""gaze4: gene-level summaries of the pilot model, the linear baseline and the truth on the predicted tiles.

    python predsum.py chr8,chr21            (discovery)       python predsum.py chr12,chr17   (attack step only)
For each validation target with predictions and each chromosome, over bins that are valid AND inside a predicted tile:
cache/<chrom>/ps_<name>.npy  float32 [targets x genes x 96], names:
  y, pilot, lad, xmean      region means in transform units (truth, pilot model, linear baseline, cross-cell average)
  e2p, e2l, e2x             region means of the squared 25 bp error of the three predictors
  nz                        region mean of the 25 bp noise floor (t(2*half1) - t(2*half2))^2 / 4
  cov                       fraction of the region's bins that are valid and predicted
cache/ps_targets.json       the target rows (index into the base index) in array order
The linear baseline uses the weights the third gaze fitted on chr1 (cache/ladw); on chr8 it is checked against the stored prediction.
"""
import json, sys
from multiprocessing import Pool
import numpy as np
import h5py
from scipy.ndimage import uniform_filter1d
import g4
from g4 import g3

IDX = g4.IDX; MEANS = g4.MEANS
BASE = g3.base_rows()
TRAIN = [i for i, r in enumerate(IDX) if r["in_eic"] == "train"]
NA = {}
for i in TRAIN:
    NA[IDX[i]["assay"]] = NA.get(IDX[i]["assay"], 0) + 1
W = json.loads((g4.CACHE4 / "wins.json").read_text())
TG = json.loads((g4.PRED4 / "targets.json").read_text()) if (g4.PRED4 / "targets.json").exists() else []
ROW = {r["eic_track"]: i for i, r in enumerate(IDX) if r["in_eic"] == "val"}
NAMES = ("y", "pilot", "lad", "xmean", "e2p", "e2l", "e2x", "nz", "cov")


def lad_pred(i, chrom):
    """the third gaze's linear baseline (ladder.py feats order) applied with this gaze's cache paths"""
    z = np.load(g3.CACHE / "ladw" / f"{i}.npz"); w, b = z["w"], float(z["b"])
    B = g4.mat("base", chrom); r = IDX[i]; a = r["assay"]
    own = g3.tr(B[i], MEANS[i]) if r["in_eic"] == "train" else 0.0
    n = NA[a] - (r["in_eic"] == "train")
    xm = (np.load(g4.cdir(chrom) / f"xsum_{a}.npy") - own) / n
    base = [xm]; seen = set()
    for j in TRAIN:
        if IDX[j]["cell"] == r["cell"] and j != i and IDX[j]["assay"] != a and IDX[j]["assay"] not in seen:
            seen.add(IDX[j]["assay"])
            base.append(g3.tr(B[j], MEANS[j]))
            base.append(np.load(g4.cdir(chrom) / f"xsum_{IDX[j]['assay']}.npy") / NA[IDX[j]["assay"]])
    assert len(w) == 3 * len(base), (len(w), len(base))
    p = np.full(xm.size, b, np.float32); k = 0
    for x in base:
        p += np.float32(w[k]) * x; p += np.float32(w[k + 1]) * uniform_filter1d(x, 5, mode="nearest")
        p += np.float32(w[k + 2]) * uniform_filter1d(x, 40, mode="nearest"); k += 3
    return p, xm


def one(job):
    ti, chrom = job
    t = TG[ti]; i = ROW[t["track"]]
    f = g4.PRED4 / f"{t['track']}.{chrom}.npz"
    if not f.exists():
        return ti, chrom, "missing"
    z = np.load(f); st = np.array(W["wins"][chrom]); L = W["L"]
    v = np.load(g4.cdir(chrom) / "valid.npy"); nb = v.size
    pos = (st[:, None] + np.arange(L)[None]).ravel()
    cov = np.zeros(nb, bool); cov[pos] = True; m = v & cov
    y = g3.tr(np.asarray(g4.mat("base", chrom)[i]), MEANS[i])
    assert np.array_equal(np.minimum(np.asarray(g4.mat("base", chrom)[i])[pos], 65535), z["y"].ravel()), "truth mismatch"
    pm = np.zeros(nb, np.float32); pm[pos] = g3.tr(z["mu"].ravel(), MEANS[i])
    lad, xm = lad_pred(i, chrom)
    chk = ""
    if chrom == "chr8":
        old = np.load(g3.CACHE / chrom / "lad" / f"{i}.npy").astype(np.float32)
        chk = float(np.abs(old[v] - lad[v]).max())
    with h5py.File(g3.h5path(BASE[i], "pr1"), "r") as fh:
        p1 = fh[chrom][:].astype(np.float32)
    p2 = np.maximum(np.asarray(g4.mat("base", chrom)[i]).astype(np.float32) - p1, 0)
    nz = (g3.tr(2 * p1, MEANS[i]) - g3.tr(2 * p2, MEANS[i])) ** 2 / 4
    iv = g4.gene_iv(chrom)
    arrs = {"y": y, "pilot": pm, "lad": lad, "xmean": xm, "e2p": (pm - y) ** 2, "e2l": (lad - y) ** 2, "e2x": (xm - y) ** 2, "nz": nz}
    for nm, x in arrs.items():
        o = np.load(g4.CACHE4 / chrom / f"ps_{nm}.npy", mmap_mode="r+"); o[ti] = g4.summarize(x, m, iv); o.flush()
    o = np.load(g4.CACHE4 / chrom / "ps_cov.npy", mmap_mode="r+"); o[ti] = g4.summarize(m.astype(np.float32), np.ones(nb, bool), iv); o.flush()
    tot = {nm: float(arrs[nm][m].mean()) for nm in ("e2p", "e2l", "e2x", "nz")}
    return ti, chrom, {"lad_check_max_abs": chk, "n_bins": int(m.sum()), **tot}


if __name__ == "__main__":
    chroms = sys.argv[1].split(",")
    for c in chroms:
        ng = len(g4.genes(c))
        for nm in NAMES:
            np.lib.format.open_memmap(g4.CACHE4 / c / f"ps_{nm}.npy", mode="w+", dtype=np.float32, shape=(len(TG), ng, g4.NF))[:] = np.nan
    with Pool(g4.NCPU) as p:
        res = p.map(one, [(ti, c) for c in chroms for ti in range(len(TG))], chunksize=1)
    (g4.CACHE4 / "ps_targets.json").write_text(json.dumps([{"ti": ti, "row": ROW[t["track"]], **t} for ti, t in enumerate(TG)], indent=1))
    g4.dump("predsum_%s.json" % "_".join(chroms), [{"ti": a, "chrom": b, "res": c} for a, b, c in res])
    bad = [r for r in res if r[2] == "missing"]
    chk = [r[2]["lad_check_max_abs"] for r in res if isinstance(r[2], dict) and r[2]["lad_check_max_abs"] != ""]
    print("missing", len(bad), "lad check max", max(chk) if chk else None)
    print("DONE")
