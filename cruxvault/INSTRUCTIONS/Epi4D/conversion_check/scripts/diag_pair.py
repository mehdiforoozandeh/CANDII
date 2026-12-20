"""Diagnosis tracks for one pair (DIAGNOSIS.md). Writes an npz and a JSON in the format of build_pair.py, so
metrics.py scores it. Every diagnosis track starts with 't3' so metrics.py also reports it depth-matched by
mappable mass ('@mm'); read the '@mm' rows. All tracks use the reference's own d (ENCODE's value), so the
fragment length does not enter.

Tracks (localp1 strand unless named):
  t3_bw_old        the ChIP-Atlas bigWig, current decoder with the fitted span (best_L)  = t3_localp1_oracle
  t3_bw_rng        the bigWig, range decoder with [Lmin, Lmax] from the rise-to-fall span spectrum
  t3_bw_rng_umf    t3_bw_rng, reads dropped whose leftmost base is outside the Umap k uniquely mappable set
  t3e_uni_old      our reads, ChIP-Atlas-style coverage, current decoder (span = BAM modal)  = track 2, @mm
  t3e_mix_old      our reads with read 2 lengthened by MIX bp at its 3' end (PE only), current decoder, best_L
  t3e_mix_rng      the same coverage, range decoder
  t3e_truepos      the true leftmost positions of our reads (no decoder), localp1 strand
  t3e_truepos_rnd  the true leftmost positions, random strand
  t3e_r1           read 1 only (PE), true positions and true strands, x2 (what a read-1-only pileup gives)
Facts in the JSON: span spectra, decoder statistics, share of reference and decoded read starts in Umap.

usage: diag_pair.py --pair-tsv P --srx S --data DIR --out DIR --enc-fraglen T [--chroms ...] [--mix 2]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import pysam
import pyBigWig

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import recipe as R  # noqa: E402
import build_pair as B  # noqa: E402
import metrics as M  # noqa: E402


def umap_starts(path, chrom, G):
    """Per-base mask of the Umap k uniquely mappable set (metrics.bed_mask)."""
    return M.bed_mask(path, chrom, G)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pair-tsv", required=True); ap.add_argument("--srx", required=True)
    ap.add_argument("--data", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--enc-fraglen", required=True)
    ap.add_argument("--chroms", default="chr1,chr8,chr21")
    ap.add_argument("--mix", type=int, default=2)
    ap.add_argument("--tag", default="diag")
    ap.add_argument("--mask", default="", help="low-MAPQ mask BED (mapq_mask.py); adds t3_bw_mq, t3e_uni_mq")
    ap.add_argument("--only-mask", action="store_true", help="build only ref, halves and the mask tracks")
    a = ap.parse_args()
    t0 = time.time()
    row = pd.read_csv(a.pair_tsv, sep="\t").set_index("srx").loc[a.srx]
    pe = row.layout == "PE"
    chroms = a.chroms.split(",")
    bam = pysam.AlignmentFile(f"{a.data}/bam/{row.enc_bam}.bam")
    bw = pyBigWig.open(f"{a.data}/bw/{a.srx}.bw")
    N_ref = sum(s.mapped for s in bam.get_index_statistics())
    N_ca = 1e6 / R.min_nonzero(bw, ["chr21"])
    d = int(pd.read_csv(a.enc_fraglen, sep="\t").set_index("srx").enc_fraglen[a.srx])
    L0 = int(row.read_length)
    meta = dict(srx=a.srx, enc_bam=row.enc_bam, assay=row.assay, cls="chip", mode="chip", layout=row.layout,
                N_ref=N_ref, N_ca=N_ca, d_ref=d, chroms={}, timing={})
    # spans of the bigWig: fitted (current) and spectrum (new), on the last chromosome as in build_pair.py
    D21, _ = R.denormalize(R.bw_chrom(bw, chroms[-1]), N_ca)
    L_fit, tried = R.best_L(D21, L0)
    Lmin, Lmax, spec = R.span_range(D21, L0)
    del D21
    meta.update(L_ca_fit=L_fit, L_ca_tried=tried, L_ca_range=[Lmin, Lmax], ca_span_spectrum=spec)
    res = {}
    k = max([x for x in (24, 36, 50, 100) if x <= Lmin] or [24])
    umap = f"{a.data}/ref/k{k}.umap.bed.gz"
    meta["umap_k_filter"] = k
    for c in chroms:
        tc = time.time()
        G = bam.get_reference_length(c)
        st, en, rv, r1, hb = B.read_chrom(bam, c, pe)
        cm = {}
        res[f"ref|{c}"] = B.ref_bins(st, en, rv, G, "chip", d)
        for h in (0, 1):
            kk = hb == h
            res[f"h{h + 1}|{c}"] = B.ref_bins(st[kk], en[kk], rv[kk], G, "chip", d)
        spans = np.bincount(np.clip(en - st, 0, 1000)); L_ref = int(np.argmax(spans))
        um = umap_starts(umap, c, G)
        cm["ref_reads"] = int(st.size); cm["L_ref"] = L_ref
        cm["ref_share_start_in_umap"] = float(um[np.clip(st, 0, G - 1)].mean())
        # --- bigWig
        D3, sh = R.denormalize(R.bw_chrom(bw, c), N_ca)
        n_old, s_old = R.decode(D3, L_fit)
        n_rng, s_rng = R.decode_range(D3, Lmin, Lmax)
        cm["t3_old"] = s_old; cm["t3_rng"] = s_rng
        cm["t3_mass_over_mean_span"] = float(D3.sum())
        cm["t3_rng_share_start_in_umap"] = float(n_rng[um].sum() / max(n_rng.sum(), 1))
        if a.mask:
            mq = M.bed_mask(a.mask, c, G)
            cm["t3_share_masked"] = float(n_rng[mq].sum() / max(n_rng.sum(), 1))
            cm["ref_share_start_masked"] = float(mq[np.clip(st, 0, G - 1)].mean())
            res[f"t3_bw_mq|{c}"] = R.extend_bins(np.where(mq, 0, n_old).astype(np.int32), L_fit, d, "chip", "localp1", seed=19)
            res[f"t3_bw_mqumf|{c}"] = R.extend_bins(np.where(mq | ~um, 0, n_old).astype(np.int32), L_fit, d, "chip",
                                                   "localp1", seed=19)
        if a.only_mask:
            res[f"t3_bw_old|{c}"] = R.extend_bins(n_old, L_fit, d, "chip", "localp1", seed=19)
            tl = np.bincount(st, minlength=G)[:G].astype(np.int32)
            if a.mask:
                res[f"t3e_uni_mq|{c}"] = R.extend_bins(np.where(mq, 0, tl).astype(np.int32), L_ref, d, "chip", "localp1", seed=19)
            meta["chroms"][c] = cm
            print(f"[{time.strftime('%T')}] {c} {json.dumps(cm)}", flush=True)
            continue
        res[f"t3_bw_old|{c}"] = R.extend_bins(n_old, L_fit, d, "chip", "localp1", seed=19)
        res[f"t3_bw_rng|{c}"] = R.extend_bins(n_rng, Lmax, d, "chip", "localp1", seed=19)
        n_umf = np.where(um, n_rng, 0).astype(np.int32)
        res[f"t3_bw_rng_umf|{c}"] = R.extend_bins(n_umf, Lmax, d, "chip", "localp1", seed=19)
        del D3, n_old, n_rng, n_umf
        # --- our reads, ChIP-Atlas-style coverage (integer; the float round trip is exact, track 2 shows it)
        Demu = B.coverage(st, en, G).astype(np.int32)
        n2, s2 = R.decode(Demu, L_ref)
        cm["t2_old"] = s2
        res[f"t3e_uni_old|{c}"] = R.extend_bins(n2, L_ref, d, "chip", "localp1", seed=19)
        del Demu, n2
        if pe:
            st2 = st - a.mix * (rv & ~r1); en2 = en + a.mix * (~rv & ~r1)
            Dm = B.coverage(st2, en2, G).astype(np.int32)
            if c == chroms[0]:
                Lf_mix, _ = R.best_L(Dm, L_ref)
                lo_mix, hi_mix, sp_mix = R.span_range(Dm, L_ref)
                meta.update(mix_L_fit=Lf_mix, mix_range=[lo_mix, hi_mix], mix_span_spectrum=sp_mix)
            nm_old, sm_old = R.decode(Dm, meta["mix_L_fit"])
            nm_rng, sm_rng = R.decode_range(Dm, *meta["mix_range"])
            true_left = np.bincount(np.clip(st2, 0, G - 1), minlength=G)[:G]
            cm["mix_old"] = sm_old; cm["mix_rng"] = sm_rng
            cm["mix_old_abs_err_per_read"] = float(np.abs(nm_old - true_left).sum() / st.size)
            cm["mix_rng_abs_err_per_read"] = float(np.abs(nm_rng - true_left).sum() / st.size)
            res[f"t3e_mix_old|{c}"] = R.extend_bins(nm_old, meta["mix_L_fit"], d, "chip", "localp1", seed=19)
            res[f"t3e_mix_rng|{c}"] = R.extend_bins(nm_rng, meta["mix_range"][1], d, "chip", "localp1", seed=19)
            del Dm, nm_old, nm_rng, true_left
            k1 = r1
            res[f"t3e_r1|{c}"] = 2 * B.ref_bins(st[k1], en[k1], rv[k1], G, "chip", d)
        tl = np.bincount(st, minlength=G)[:G].astype(np.int32)
        res[f"t3e_truepos|{c}"] = R.extend_bins(tl, L_ref, d, "chip", "localp1", seed=19)
        res[f"t3e_truepos_rnd|{c}"] = R.extend_bins(tl, L_ref, d, "chip", "random", seed=19)
        del tl
        meta["chroms"][c] = cm
        print(f"[{time.strftime('%T')}] {c} {time.time() - tc:.0f}s {json.dumps(cm)}", flush=True)
    np.savez(f"{a.out}/{a.srx}.{a.tag}.npz", **res)
    meta["timing"]["total"] = time.time() - t0
    json.dump(meta, open(f"{a.out}/{a.srx}.{a.tag}.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
