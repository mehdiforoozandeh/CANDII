"""Low-MAPQ mask of one read length class from the mapq_sim.sbatch output (DIAGNOSIS.md).

A base p is masked when the K-mer that starts at p aligns with MAPQ < 30, or when such a K-mer from anywhere is
reported at p (bowtie2 places a multi-mapped read at one of its equal hits). A ChIP-Atlas read whose leftmost
base is masked is a read that the ENCODE MAPQ >= 30 filter would most likely drop.
With STRIDE > 1 each origin masks the STRIDE bases from it (the K-mers between two sampled origins share all
but STRIDE - 1 bases with them).

usage: mapq_mask.py SIMDIR/kK OUT.bed.gz [STRIDE]
"""
import glob, gzip, sys
import numpy as np

src, out = sys.argv[1:3]
stride = int(sys.argv[3]) if len(sys.argv) > 3 else 1
pos = {}
n_low = 0
for f in sorted(glob.glob(f"{src}/*.low.tsv.gz")):
    c0 = f.split("/")[-1].split(".")[0]
    o, lc, lp = [], [], []
    with gzip.open(f, "rt") as g:
        for line in g:
            a, c, p, _ = line.split("\t")
            o.append(int(a)); lc.append(c); lp.append(int(p))
    n_low += len(o)
    o = np.array(o, np.int64)
    pos.setdefault(c0, []).append((o[:, None] + np.arange(stride)[None, :]).ravel())
    lc = np.array(lc); lp = np.array(lp, np.int64)
    for c in np.unique(lc):
        pos.setdefault(str(c), []).append(lp[lc == c])
with gzip.open(out, "wt") as g:
    tot = 0
    for c in sorted(pos, key=lambda c: (len(c), c)):
        p = np.unique(np.concatenate(pos[c]))
        if not p.size:
            continue
        br = np.flatnonzero(np.diff(p) > 1)
        st = np.r_[p[0], p[br + 1]]; en = np.r_[p[br], p[-1]] + 1
        tot += int((en - st).sum())
        for s, e in zip(st, en):
            g.write(f"{c}\t{s}\t{e}\n")
print(f"low-MAPQ K-mers {n_low}; masked bases {tot}")
