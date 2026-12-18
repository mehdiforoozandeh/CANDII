"""Route A of FRAGLEN.md: fragment length from the ChIP-Atlas bigWig alone.

For each chromosome (chr1-22, chrX): de-normalize (N = 1e6 / smallest nonzero value on chr21), decode the
leftmost read positions with span L (recipe.decode), then
 (i)  the autocorrelation of the decoded starts, lags 0..1500 (a plus read at l and the minus reads of its
      fragments sit d - L apart, so a bump is expected at lag d - L);
 (ii) the strand cross-correlation after the recipe's local strand rule (localp1) with a start value d0,
      for d0 = 120, 200, 300: if the estimate follows d0, the rule is circular.
Estimators on the curves are applied later (fraglen_eval.py-style analysis in fraglen_analyze.py).

usage: fraglen_bw.py IN.bw L CLASS OUT.json
"""
import json, sys, time
import numpy as np
import pyBigWig
import recipe as R
from fraglen_xcor import Xcor, sparse_xcor, estimate, CHROMS, KMAX

D0 = (120, 200, 300)


def main():
    bw_path, L, cls, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    t0 = time.time()
    bw = pyBigWig.open(bw_path)
    N = 1e6 / R.min_nonzero(bw, ["chr21"])
    acf = np.zeros(KMAX)
    X = {d0: Xcor() for d0 in D0}
    rng = np.random.default_rng(0)
    reads = 0; share_corr = []
    for c in CHROMS:
        D, _ = R.denormalize(R.bw_chrom(bw, c), N)
        G = D.size
        n, st = R.decode(D, L)
        del D
        share_corr.append(st["share_corrected"])
        pos = np.flatnonzero(n)
        cnt = n[pos].astype(np.int64)
        starts = np.repeat(pos, cnt)
        reads += starts.size
        acf += sparse_xcor(starts, starts)
        for d0 in D0:
            p = R.local_plus_share(n, pos, L, d0, prior=1.0)
            k = rng.binomial(cnt, p)
            plus5 = np.repeat(pos, k); minus5 = np.clip(np.repeat(pos, cnt - k) + L - 1, 0, G - 1)
            X[d0].add(plus5, minus5, G)
        print(f"[{time.strftime('%T')}] {c}: {starts.size} reads", flush=True)
    res = dict(bw=bw_path, L=L, cls=cls, N=N, reads=reads, share_corrected_median=float(np.median(share_corr)),
               acf=acf.round(1).tolist())
    for d0 in D0:
        e = estimate(X[d0].raw, X[d0].curve(), L, cls)
        res[f"strand_d0_{d0}"] = {k: v for k, v in e.items()}
        res[f"strand_d0_{d0}_cc"] = X[d0].curve().tolist()
    res["seconds"] = time.time() - t0
    json.dump(res, open(out, "w"))
    print({k: (v if not isinstance(v, list) else len(v)) for k, v in res.items()})


if __name__ == "__main__":
    main()
