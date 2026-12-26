"""t434 dna-encoder investigation, step 1a: is dna.h5 hg38, and is it aligned to the count bins?

    python -m tools.t434.dna_align_check --out OUT.json

(ii) dna.h5 against an independent hg38 source: UCSC `cpgIslandExt` gives, for every CpG island, the
     number of CpG dinucleotides and of G+C bases in [chromStart, chromEnd). Both are recomputed from
     dna.h5 for chr1 and chr21. A shift of one base changes almost every island.
(iii) sequence against counts: per 25 bp bin, the CpG count and the GC fraction from dna.h5, against
     cross-cell average tracks at lags of -40 to +40 bins (lag l pairs sequence bin b with signal bin
     b + l). The profile of a correctly aligned pair is centered at lag 0 (both strands contribute).
     Centroid = sum(l w) / sum(w) with w = r(l) - min r over the lags within 10 bins of the peak.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys

import h5py
import numpy as np

D = "/project/compbio-lab/mfa76/t434_iter"
GEN = f"{D}/pt_tr/genome"
AVG = f"{D}/root_tr/scratch/mforooz/t434/aux/eic_v1_7_acc34of34_nd_average.h5"
CPG = "/project/compbio-lab/mfa76/gaze3/annot/dl/cpgIslandExt.txt.gz"
R = 25


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    res = {"islands": {}, "lag": {}}
    with h5py.File(f"{GEN}/dna.h5", "r") as g:
        dna = {c: g[c][:] for c in ("chr1", "chr21")}
    isl = {c: [] for c in dna}
    with gzip.open(CPG, "rt") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if f[1] in isl:
                isl[f[1]].append((int(f[2]), int(f[3]), int(f[6]), int(f[7])))
    for c, rows in isl.items():
        x = dna[c]
        cg = ((x[:-1] == 1) & (x[1:] == 2)).astype(np.int64)
        ccg = np.concatenate([[0], np.cumsum(cg)])
        cgc = np.concatenate([[0], np.cumsum(np.isin(x, (1, 2)).astype(np.int64))])
        ok = okm = okp = 0
        from collections import Counter
        diffs = Counter()
        for s, e, ncpg, ngc in rows:
            ok += int(ccg[e - 1] - ccg[s] == ncpg and cgc[e] - cgc[s] == ngc)
            diffs[(int(ccg[e - 1] - ccg[s] - ncpg), int(cgc[e] - cgc[s] - ngc))] += 1
            okm += int(ccg[e - 2] - ccg[s - 1] == ncpg and cgc[e - 1] - cgc[s - 1] == ngc)
            okp += int(ccg[e] - ccg[s + 1] == ncpg and cgc[e + 1] - cgc[s + 1] == ngc)
        res["islands"][c] = {"n": len(rows), "exact": ok, "exact_if_shifted_minus_1bp": okm, "exact_if_shifted_plus_1bp": okp,
                             "cpg_and_gc_count_differences_top": [[list(k), v] for k, v in diffs.most_common(8)],
                             "gc_count_exact": sum(v for k, v in diffs.items() if k[1] == 0)}
        print(c, res["islands"][c], flush=True)
    x = dna["chr21"]; nb = len(x) // R
    with h5py.File(f"{GEN}/mask.h5", "r") as m:
        mask = m["chr21"][:nb].astype(bool)
    cpg_bin = ((x[:-1] == 1) & (x[1:] == 2))[: nb * R - 1]
    cpg_bin = np.concatenate([cpg_bin, [False]]).reshape(nb, R).sum(1).astype(np.float64)
    gc_bin = np.isin(x[: nb * R], (1, 2)).reshape(nb, R).mean(1)
    lags = np.arange(-40, 41)
    with h5py.File(AVG, "r") as h:
        assays = [k for k in h if "chr21" in h[k]]
        for assay in assays:
            y = np.arcsinh(h[assay]["chr21"][:nb].astype(np.float64))
            out = {}
            for name, s in (("cpg", cpg_bin), ("gc", gc_bin)):
                r = []
                for l in lags:
                    lo, hi = max(0, -l), min(nb, nb - l)
                    ok = mask[lo:hi] & mask[lo + l:hi + l]
                    u, v = s[lo:hi][ok], y[lo + l:hi + l][ok]
                    r.append(float(np.corrcoef(u, v)[0, 1]))
                r = np.array(r); k = int(np.argmax(np.abs(r))); sg = np.sign(r[k])
                sel = np.abs(lags - lags[k]) <= 10
                w = sg * r[sel]; w = w - w.min()
                out[name] = {"r0": float(r[40]), "peak_lag": int(lags[k]), "peak_r": float(r[k]),
                             "centroid_bins": float((lags[sel] * w).sum() / w.sum()) if w.sum() > 0 else None,
                             "r_m1": float(r[39]), "r_p1": float(r[41])}
            res["lag"][assay] = out
            print(assay, json.dumps(out), flush=True)
    json.dump(res, open(a.out, "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
