"""gaze4: gene-level summaries of the linear baseline for every track that has one (validation + every third training track),
over all valid bins (no tile mask).   python ladsum.py chr8,chr21     |     python ladsum.py chr12,chr17  (attack step only)
cache/<chrom>/ls_<name>.npy float32 [lad rows x genes x 96]: lad, xmean (region means), e2l, e2x, nz (region means of 25 bp squared error / noise floor)
cache/ls_rows.json: the base-index rows in array order. Truth region means are gs_base[row].
"""
import json, sys
from multiprocessing import Pool
import numpy as np
import h5py
import g4
from g4 import g3
import predsum as PS

ROWS = sorted(int(f.stem) for f in (g3.CACHE / "ladw").glob("*.npz"))
NAMES = ("lad", "xmean", "e2l", "e2x", "nz")


def one(job):
    k, chrom = job; i = ROWS[k]
    v = np.load(g4.cdir(chrom) / "valid.npy")
    b = np.asarray(g4.mat("base", chrom)[i]).astype(np.float32); y = g3.tr(b, g4.MEANS[i])
    lad, xm = PS.lad_pred(i, chrom)
    with h5py.File(g3.h5path(PS.BASE[i], "pr1"), "r") as fh:
        p1 = fh[chrom][:].astype(np.float32)
    nz = (g3.tr(2 * p1, g4.MEANS[i]) - g3.tr(2 * np.maximum(b - p1, 0), g4.MEANS[i])) ** 2 / 4
    iv = g4.gene_iv(chrom)
    for nm, x in (("lad", lad), ("xmean", xm), ("e2l", (lad - y) ** 2), ("e2x", (xm - y) ** 2), ("nz", nz)):
        o = np.load(g4.CACHE4 / chrom / f"ls_{nm}.npy", mmap_mode="r+"); o[k] = g4.summarize(x, v, iv); o.flush()
    return 0


if __name__ == "__main__":
    chroms = sys.argv[1].split(",")
    for c in chroms:
        for nm in NAMES:
            np.lib.format.open_memmap(g4.CACHE4 / c / f"ls_{nm}.npy", mode="w+", dtype=np.float32, shape=(len(ROWS), len(g4.genes(c)), g4.NF))
    with Pool(g4.NCPU) as p:
        p.map(one, [(k, c) for c in chroms for k in range(len(ROWS))], chunksize=1)
    (g4.CACHE4 / "ls_rows.json").write_text(json.dumps(ROWS))
    print(len(ROWS), "DONE")
