"""Decoder span study on spent pairs (FRESH2.md section 3). Development only; it writes no track.

For one pair and some chromosomes: the span histogram of the reference reads; then, for every decoder span L in
a scan, the decoded reads of track 2 (ChIP-Atlas-style coverage of the reference reads, as build_pair.py builds
it) and of track 3 (the ChIP-Atlas bigWig). Track 2 also gets the error of the decoded leftmost positions
against the true ones, after 25 bp binning, per true read.

usage: fresh2_decoder_dev.py --pair-tsv P --srx SRX --data DIR --out OUT.tsv [--chroms chr8,chr21] [--lo -30 --hi 30]
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
import pysam
import pyBigWig

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import recipe as R  # noqa: E402
import build_pair as B  # noqa: E402


def binerr(n, true, G):
    e = n.astype(np.int64) - true
    return float(np.abs(np.add.reduceat(e, np.arange(0, G, 25))).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pair-tsv", required=True); ap.add_argument("--srx", required=True)
    ap.add_argument("--data", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--chroms", default="chr8,chr21")
    ap.add_argument("--lo", type=int, default=-30); ap.add_argument("--hi", type=int, default=30)
    a = ap.parse_args()
    row = pd.read_csv(a.pair_tsv, sep="\t").set_index("srx").loc[a.srx]
    pe = row.layout == "PE"
    bam = pysam.AlignmentFile(f"{a.data}/bam/{row.enc_bam}.bam")
    bw = pyBigWig.open(f"{a.data}/bw/{a.srx}.bw")
    N_ref = sum(s.mapped for s in bam.get_index_statistics())
    N_ca = 1e6 / R.min_nonzero(bw, ["chr21"])
    mn_emu = float(np.float32(B.sig6(np.array([1e6 / N_ref]))[0]))
    L0 = int(row.read_length)
    Ls = list(range(max(20, L0 + a.lo), L0 + a.hi + 1))
    rows = []
    hist = np.zeros(1001, np.int64)
    for c in a.chroms.split(","):
        G = bam.get_reference_length(c)
        st, en, rv, r1, hb = B.read_chrom(bam, c, pe)
        hist += np.bincount(np.clip(en - st, 0, 1000), minlength=1001)
        true = np.bincount(st, minlength=G)[:G]
        D = B.coverage(st, en, G)
        cemu = B.sig6(D * (1e6 / N_ref)).astype(np.float32).astype(np.float64)
        D2, _ = R.denormalize(cemu, 1e6 / mn_emu)
        D3, _ = R.denormalize(R.bw_chrom(bw, c), N_ca)
        for L in Ls:
            n2, s2 = R.decode(D2, L)
            n3, s3 = R.decode(D3, L)
            rows.append(dict(srx=a.srx, chrom=c, L=L, true_reads=int(st.size), t2_reads=s2["reads"],
                             t2_bin_abs_err=binerr(n2, true, G), t2_rebuilt=s2["share_bases_rebuilt_equal"],
                             t3_reads=s3["reads"], t3_rebuilt=s3["share_bases_rebuilt_equal"],
                             t3_mass=float(D3.sum())))
        print(c, "done", flush=True)
    T = pd.DataFrame(rows).groupby(["srx", "L"], as_index=False).sum(numeric_only=True)
    T["t2_reads_per_true"] = T.t2_reads / T.true_reads
    T["t2_bin_err_per_true"] = T.t2_bin_abs_err / T.true_reads
    T["t3_reads_per_true"] = T.t3_reads / T.true_reads
    T["N_ca_over_N_ref"] = N_ca / N_ref
    T["L_metadata"] = L0
    T.drop(columns=["t2_rebuilt", "t3_rebuilt"]).to_csv(a.out, sep="\t", index=False, float_format="%.5g")
    s = hist / hist.sum()
    q = np.cumsum(s)
    span = dict(srx=a.srx, modal=int(np.argmax(hist)), off_modal=float(1 - s.max()),
                q50=int(np.searchsorted(q, 0.5)), q90=int(np.searchsorted(q, 0.9)), q95=int(np.searchsorted(q, 0.95)),
                q99=int(np.searchsorted(q, 0.99)), q999=int(np.searchsorted(q, 0.999)), max=int(np.flatnonzero(hist).max()),
                top=";".join(f"{k}:{s[k]:.3f}" for k in np.argsort(-s)[:12]))
    pd.DataFrame([span]).to_csv(a.out.replace(".tsv", ".spans.tsv"), sep="\t", index=False, float_format="%.4g")
    print(span)


if __name__ == "__main__":
    main()
