"""Autocorrelation of decoded read starts in ChIP-Atlas bigWigs, for the fragment-length calibration set.

For each paired-end row of the calibration table (fraglen_calib.py), read chr1:0-60 Mb of the ChIP-Atlas bigWig
over HTTPS, denormalize (N = 1e6 / smallest nonzero value), find the read span from the rise-to-fall
cross-correlation (lags 25-200), decode leftmost starts (recipe.decode), and write the autocorrelation of the
starts at lags 0-1000 (sum over 5 bp lag bins). In paired-end data each pair puts two starts T - L apart
(T = insert length), so the curve carries the insert-length distribution.

usage: calib_acf.py fraglen_calib.tsv OUT.tsv [n_workers]
"""
import sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
import pyBigWig
import recipe as R

URL = "https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/{}.bw"
REGION = ("chr1", 0, 60_000_000)
MAXLAG = 1000


def one(srx):
    try:
        b = pyBigWig.open(URL.format(srx))
        c = np.nan_to_num(b.values(*REGION, numpy=True)).astype(np.float64)
        b.close()
        nz = c[c > 0]
        N = 1e6 / nz.min()
        D, share = R.denormalize(c, N)
        d = np.diff(D.astype(np.int64), prepend=0)
        r = np.maximum(d, 0).astype(np.float64); f = np.maximum(-d, 0).astype(np.float64)
        xs = np.array([np.dot(r[:-k], f[k:]) for k in range(20, 206)])
        base = np.array([np.median(xs[max(0, i - 10):i + 11]) for i in range(xs.size)])
        L = int(20 + np.argmax((xs - base)[5:181]) + 5)
        n, _ = R.decode(D, L)
        n = n.astype(np.float64)
        m = 1 << int(np.ceil(np.log2(n.size + MAXLAG)))
        F = np.fft.rfft(n, m)
        acf = np.fft.irfft(F * np.conj(F), m)[:MAXLAG + 1]
        acf = np.rint(acf).astype(np.int64)
        binned = [int(acf[0])] + [int(acf[i:i + 5].sum()) for i in range(1, MAXLAG + 1, 5)]
        return dict(srx=srx, ok=1, N=N, integer_share=share, L_span=L, reads=int(n.sum()),
                    acf=",".join(map(str, binned)))
    except Exception as e:  # noqa: BLE001
        return dict(srx=srx, ok=0, err=repr(e)[:200])


if __name__ == "__main__":
    T = pd.read_csv(sys.argv[1], sep="\t")
    T = T[(T.layout == "PE") & T.enc_d.notna()]
    nw = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    with Pool(nw) as p:
        out = p.map(one, T.srx.tolist(), chunksize=1)
    O = pd.DataFrame(out).merge(T[["srx", "assay", "layout", "read_length", "enc_d", "macs_d"]], on="srx")
    O.to_csv(sys.argv[2], sep="\t", index=False)
    print(O.ok.value_counts())
