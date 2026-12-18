"""Near-repeat mask from the output of mapq_sim.sbatch (XS=1) for one read-length class K (DIAGNOSIS.md).

A base is masked when the K-mer that starts there, aligned as an error-free read, has MAPQ < 30 or a second-best
alignment score XS within GAP of its best score AS; or when such a K-mer is reported there. AS - XS <= 6 means
another genome copy within about one high-quality mismatch. A sample read from that copy that differs from the
reference (a variant copy, or a sequencing error) then aligns with a low MAPQ, which the error-free simulation
alone does not show. GAP = 0 gives the plain low-MAPQ mask (MAPQ < 30 only).

usage: xs_mask.py SIMDIR/kKxs GENOME.fa.fai OUT.bed.gz GAP [CHROMS]
       CHROMS: comma list of the origin files to read (default: all *.low.tsv.gz); for a one-chromosome test.
"""
import glob, gzip, os, sys
import numpy as np
import pandas as pd

src, fai, out, gap = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
only = set(sys.argv[5].split(",")) if len(sys.argv) > 5 else None
size = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
bm = {}


def mark(c, p):
    if c not in size:
        return
    if c not in bm:
        bm[c] = np.zeros(size[c], bool)
    bm[c][p] = True


n_low = n_xs = 0
for f in sorted(glob.glob(f"{src}/*.low.tsv.gz")):
    c0 = os.path.basename(f).split(".")[0]
    if only and c0 not in only:
        continue
    for ch in pd.read_csv(f, sep="\t", header=None, names=["o", "c", "p", "q"], dtype={"c": str},
                          chunksize=20_000_000):
        n_low += len(ch)
        mark(c0, ch.o.to_numpy())
        for c, g in ch.groupby("c"):
            mark(c, g.p.to_numpy())
    if gap > 0:
        for ch in pd.read_csv(f.replace(".low.", ".xs."), sep="\t", header=None, usecols=[0, 1, 2, 4, 5],
                              names=["o", "c", "p", "AS", "XS"], dtype={"c": str}, chunksize=20_000_000):
            ch = ch[ch.AS - ch.XS <= gap]
            n_xs += len(ch)
            mark(c0, ch.o.to_numpy())
            for c, g in ch.groupby("c"):
                mark(c, g.p.to_numpy())
tot = 0
with gzip.open(out, "wt") as g:
    for c in sorted(bm, key=lambda c: (len(c), c)):
        d = np.diff(np.r_[0, bm[c].view(np.int8), 0])
        st, en = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
        tot += int((en - st).sum())
        g.write("".join(f"{c}\t{s}\t{e}\n" for s, e in zip(st, en)))
print(f"{src} gap {gap}: MAPQ<30 K-mers {n_low}; K-mers with AS-XS <= {gap} {n_xs}; masked bases {tot}")
