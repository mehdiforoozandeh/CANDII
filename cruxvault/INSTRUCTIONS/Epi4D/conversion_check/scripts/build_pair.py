"""Build every track of one calibration pair, per chromosome, into one npz of 25 bp bins.

Tracks (VISION section 7):
  ref            reference: fragment-extended pileup at 25i+12 from the ENCODE filtered BAM (SPEC section 4:
                 ChIP: + [5', 5'+d), - (5'-d, 5']; mates one by one; d = strand cross-correlation of the BAM.
                 ATAC: Tn5 +4/-5, then 150 bp centred on the cut. DNase: 150 bp centred on the 5' cut.)
  h1, h2         the same from two halves of the reads (read-name hash; mates stay together): the noise floor
  t2_<v>_<dk>    the BAM pushed through ChIP-Atlas-style coverage (genomecov, no extension, RPM, 6 significant
                 digits, float32), then the recipe variant v with fragment length kind dk
  t3_<v>_<dk>    the real ChIP-Atlas bigWig, then the recipe
  t2_cov, t3_cov the unextended coverage at 25i+12 (no recipe), for reference
dk: 'assay' = fixed per-assay d (ENCODE medians, T400), 'oracle' = the reference's own d, 'est' = estimated
from the bigWig itself (autocorrelation of the decoded read positions). Cut assays have no d (window 150).

usage: build_pair.py --pair-tsv dev_pairs.tsv --srx SRX... --data DIR --out DIR [--chroms chr1,chr8,chr21]
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
import zlib

import numpy as np
import pandas as pd
import pysam
import pyBigWig

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import recipe as R  # noqa: E402

BROAD = {"H3K27me3", "H3K9me3", "H3K36me3", "H3K4me1", "H3K79me2", "H4K20me1", "H3K9me2"}
NARROW = {"H3K4me3", "H3K27ac", "H3K9ac", "H3K4me2", "H2AFZ"}
D_ASSAY = {"broad": 179, "narrow": 150, "tf": 150}   # T400 medians; TF: no ENCODE median measured, 150 assumed
EST_D_RANGE = (50, 400)


def assay_class(a):
    if a == "ATAC-seq":
        return "atac"
    if a == "DNase-seq":
        return "dnase"
    return "broad" if a in BROAD else "narrow" if a in NARROW else "tf"


def sig6(x):
    """Round to 6 significant digits, as bedtools genomecov prints a bedGraph value."""
    out = np.zeros_like(x, dtype=np.float64)
    nz = x != 0
    e = np.floor(np.log10(np.abs(x[nz])))
    f = 10.0 ** (5 - e)
    out[nz] = np.round(x[nz] * f) / f
    return out


def read_chrom(bam, chrom, pe):
    """start, end (exclusive), reverse flag, read1 flag, half bit, for primary mapped non-dup reads."""
    st, en, rv, r1, hb = [], [], [], [], []
    for a in bam.fetch(chrom):
        if a.flag & 0xF04:          # unmapped, secondary, QC fail, duplicate, supplementary
            continue
        st.append(a.reference_start); en.append(a.reference_end); rv.append(a.is_reverse)
        r1.append((not pe) or a.is_read1)
        hb.append(zlib.crc32(a.query_name.encode()) & 1)
    return (np.array(st, np.int64), np.array(en, np.int64), np.array(rv, bool), np.array(r1, bool),
            np.array(hb, np.int8))


def ref_bins(st, en, rv, G, mode, d):
    """MACS2 BED-mode pileup at the bin centres: + pos = start, - pos = end (T400 count rule)."""
    if mode == "chip":
        a = np.where(rv, en - d, st); w = d
    elif mode == "atac":
        a = np.where(rv, en - 5, st + 4) - 75; w = 150
    else:
        a = np.where(rv, en, st) - 75; w = 150
    return np.rint(R.pile_centres(a, w, G)).astype(np.int32)


def coverage(st, en, G):
    dd = np.zeros(G + 1, np.int64)
    np.add.at(dd, np.clip(st, 0, G), 1); np.add.at(dd, np.clip(en, 0, G), -1)
    return np.cumsum(dd)[:G]


def xcor_acc(plus, minus, acc, K=1000, C=1 << 22):
    """acc[k] += sum_x plus[x] minus[x+k], k = 0..K-1, by chunked FFT."""
    G = plus.size
    nfft = 1 << int(np.ceil(np.log2(C + K)))
    for a in range(0, G, C):
        p = plus[a:a + C].astype(np.float64); m = minus[a:a + C + K].astype(np.float64)
        if not p.any() or not m.any():
            continue
        fp = np.fft.rfft(p, nfft); fm = np.fft.rfft(m, nfft)
        acc += np.fft.irfft(np.conj(fp) * fm, nfft)[:K]


def est_d_from_positions(acc_auto, L):
    """Fragment length from the autocorrelation of unstranded leftmost positions: a plus read at l and the
    minus reads of the same fragments sit at l + d - L, so the autocorrelation has a bump at lag d - L.
    Remove the smooth trend (running median of 101 lags), mask lags within 3 of a multiple of L (the
    decoder's own echo), then take the argmax for d in EST_D_RANGE."""
    from scipy.ndimage import median_filter
    a = acc_auto.copy()
    r = a - median_filter(a, size=101, mode="nearest")
    lag = np.arange(r.size)
    r[np.abs((lag + 3) % L - 3) <= 3] = -np.inf
    lo = max(EST_D_RANGE[0] - L, 10); hi = EST_D_RANGE[1] - L
    if hi <= lo:
        return None
    return int(lo + np.argmax(r[lo:hi]) + L)


def mapq_mask(mask_dir, chrom, G, L):
    """Per-base near-repeat mask (xs_mask.py, gap 6) for K = the largest of 36, 50, 75, 100 not above L."""
    import metrics as M
    k = max([x for x in (36, 50, 75, 100) if x <= L] or [36])
    return M.bed_mask(f"{mask_dir}/lowmapq_k{k}.bed.gz", chrom, G), k


def per_assay_d(path, assay, cls):
    """Median ENCODE xcor fragment length of the target (encode_fraglen.py assays); else the T400 class median."""
    try:
        t = pd.read_csv(path, sep="\t", index_col=0)
        if assay in t.index and t.loc[assay, "count"] >= 20:
            return int(round(t.loc[assay, "50%"]))
    except FileNotFoundError:
        pass
    return D_ASSAY.get(cls)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pair-tsv", required=True); ap.add_argument("--srx", required=True)
    ap.add_argument("--data", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--chroms", default=",".join(R.CHROMS_PILOT))
    ap.add_argument("--variants", default=",".join(R.VARIANTS))
    ap.add_argument("--tag", default="pilot")
    ap.add_argument("--no-est", action="store_true", help="skip the bigWig-estimated fragment length kind")
    ap.add_argument("--caps", type=lambda x: [int(v) for v in x.split(",") if v], default=[])
    ap.add_argument("--cap-variants", type=lambda x: x.split(","), default=["center", "random", "localp4"])
    ap.add_argument("--enc-fraglen", default="", help="tsv srx -> enc_fraglen (ENCODE's xcor d of the BAM)")
    ap.add_argument("--assay-fraglen", default="", help="tsv of ENCODE xcor d by target (encode_fraglen.py assays)")
    ap.add_argument("--fraglen-model", default="", help="fraglen_model.tsv: per-experiment d from the ChIP-Atlas "
                    "peak file (METHODS.md section 3, step 7); needs --peaks")
    ap.add_argument("--peaks", default="", help="directory of ChIP-Atlas bed05 files <SRX>.05.bed")
    ap.add_argument("--d-table", default="", help="fresh_dtable.py output (srx, d_recipe, d_model, d_median, d_route, ...): "
                    "d_recipe becomes the 'assay' kind (METHODS.md section 3, step 7); d_model and d_median are added "
                    "as the side kinds 'model' and 'median', with the --extra-variants only (FRESH.md)")
    ap.add_argument("--extra-variants", default="localp1", help="variants built for the side kinds of --d-table; the seed "
                    "stays 17 + the index of the variant in --variants")
    ap.add_argument("--knee-span", action="store_true", help="decoder span of track 2 and of track 3 by the read-count "
                    "knee (recipe.knee_L) on the last chromosome, from the metadata read length; it replaces the modal "
                    "span of the BAM (track 2) and best_L (track 3) for the decoder, the mask class and the boxes "
                    "(FRESH2.md; METHODS.md section 3, step 3)")
    ap.add_argument("--mate-aware", action="store_true", help="paired-end ChIP-seq only: variant localp1 of track 2 and "
                    "track 3 pairs the decoded reads into fragments (recipe.extend_bins_pe with recipe.MATE_DEFAULT; "
                    "MATEFIX.md; METHODS.md section 3, step 5). Single-end pairs are not touched")
    ap.add_argument("--mapq-mask-dir", default="", help="directory of lowmapq_k<K>.bed.gz (xs_mask.py, gap 6); decoded "
                    "reads whose leftmost base is masked are dropped (METHODS.md section 3, step 4b)")
    a = ap.parse_args()
    t0 = time.time()
    row = pd.read_csv(a.pair_tsv, sep="\t").set_index("srx").loc[a.srx]
    cls = assay_class(row.assay); mode = cls if cls in ("atac", "dnase") else "chip"
    pe = row.layout == "PE"
    chroms = a.chroms.split(",")
    variants = a.variants.split(",")
    os.makedirs(a.out, exist_ok=True)
    out_npz = f"{a.out}/{a.srx}.{a.tag}.npz"
    if os.path.exists(out_npz):
        print("exists", out_npz); return
    bam = pysam.AlignmentFile(f"{a.data}/bam/{row.enc_bam}.bam")
    bw = pyBigWig.open(f"{a.data}/bw/{a.srx}.bw")
    N_ref = sum(s.mapped for s in bam.get_index_statistics())
    mn = R.min_nonzero(bw, ["chr21"])
    N_ca = 1e6 / mn
    mate = bool(a.mate_aware and pe and mode == "chip")
    meta = dict(srx=a.srx, enc_bam=row.enc_bam, mate_aware=(dict(R.MATE_DEFAULT) if mate else None), assay=row.assay, cls=cls, mode=mode, layout=row.layout,
                N_ref=N_ref, N_ca=N_ca, ca_min_nonzero=mn, ca_bw_header_min=float(bw.header()["minVal"]),
                ca_spots=float(row.ca_spots), chroms={}, timing={})
    print(f"[{time.strftime('%T')}] {a.srx} {row.assay} {row.layout} N_ref={N_ref} N_ca={N_ca:.1f}", flush=True)

    # ---- pass 1: read the BAM, fragment length by strand cross-correlation (read 1 only for PE)
    reads = {}
    acc = np.zeros(1000)
    spans = []
    for c in chroms:
        G = bam.get_reference_length(c)
        st, en, rv, r1, hb = read_chrom(bam, c, pe)
        reads[c] = (st, en, rv, hb)
        spans.append(np.bincount(np.clip(en - st, 0, 1000), minlength=1001))
        if mode == "chip":
            k = r1
            plus = np.bincount(st[k & ~rv], minlength=G)[:G]
            minus = np.bincount(np.clip(en[k & rv] - 1, 0, G - 1), minlength=G)[:G]
            xcor_acc(plus, minus, acc)
        print(f"[{time.strftime('%T')}] read {c}: {st.size} reads", flush=True)
    span_hist = np.sum(spans, axis=0)
    L_ref = int(np.argmax(span_hist))
    meta["L_ref_modal_span"] = L_ref
    meta["ref_share_off_modal_span"] = float(1 - span_hist[L_ref] / span_hist.sum())
    if mode == "chip":
        lo = max(L_ref + 10, 50)
        d_ref = int(lo + np.argmax(acc[lo:1000]))
        meta["xcor_d"] = d_ref
        if a.enc_fraglen:
            ef = pd.read_csv(a.enc_fraglen, sep="\t").set_index("srx").enc_fraglen.get(a.srx)
            if ef is not None and ef == ef:
                d_ref = int(ef)
        meta["d_ref"] = d_ref
        meta["d_ref_source"] = "encode_qc" if d_ref != meta["xcor_d"] else "own_xcor"
        meta["xcor_curve_head"] = acc[:600].round(1).tolist()
    else:
        d_ref = None
    d_assay = per_assay_d(a.assay_fraglen, row.assay, cls) if mode == "chip" else None
    if mode == "chip" and a.fraglen_model:
        import fraglen_model as FM
        w = [int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in open(f"{a.peaks}/{a.srx}.05.bed")
             if l.split("\t")[1:2] and l.split("\t")[1].isdigit()]
        macs_d = min(w) if w else None
        meta["macs_d"] = macs_d; meta["d_target_median"] = d_assay
        dd, rule = FM.predict(pd.read_csv(a.fraglen_model, sep="\t"), row.assay, row.layout, int(row.read_length),
                              macs_d, d_assay)
        d_assay = int(round(dd)); meta["d_rule"] = rule
    extra = {}
    if mode == "chip" and a.d_table:
        dt = pd.read_csv(a.d_table, sep="\t").set_index("srx").loc[a.srx]
        meta["d_target_median"] = d_assay
        d_assay = int(dt.d_recipe)
        # the median kind is this script's own per-target value (per_assay_d), so that it is bit-equal to the
        # previous recipe; the table's d_median must agree with it
        extra = {"model": int(dt.d_model), "median": int(meta["d_target_median"])}
        assert int(dt.d_median) == extra["median"], (dt.d_median, extra["median"])
        meta["d_table"] = {k: (v.item() if hasattr(v, "item") else v) for k, v in dt.to_dict().items()}
        meta["d_extra"] = extra
    meta["d_assay"] = d_assay
    meta["timing"]["read_bam_xcor"] = time.time() - t0

    # ---- ChIP-Atlas read length: metadata L, checked by the rebuild test on chr21
    t1 = time.time()
    L_ca0 = int(row.read_length)
    D21, _ = R.denormalize(R.bw_chrom(bw, chroms[-1]), N_ca)
    L_ca, tried = R.best_L(D21, L_ca0)
    meta["L_ca_metadata"] = L_ca0; meta["L_ca_fit"] = L_ca; meta["L_ca_tried"] = {str(k): v for k, v in tried.items()}
    L_t2 = L_ref
    if a.knee_span:
        # FRESH2.md: one rule for both tracks, from the coverage and the metadata read length only
        meta["L_ca_bestL"] = L_ca
        L_ca, curve3, end3 = R.knee_L(D21, L_ca0)
        c = chroms[-1]; st, en = reads[c][0], reads[c][1]
        G = bam.get_reference_length(c)
        c_emu = sig6(coverage(st, en, G) * (1e6 / N_ref)).astype(np.float32).astype(np.float64)
        mn_emu = float(np.float32(sig6(np.array([1e6 / N_ref]))[0]))
        L_t2, curve2, end2 = R.knee_L(R.denormalize(c_emu, 1e6 / mn_emu)[0], L_ca0)
        del c_emu
        meta["L_ca_fit"] = L_ca
        meta["knee"] = dict(L_t2=L_t2, L_t3=L_ca, t2_at_scan_end=end2, t3_at_scan_end=end3,
                            t2_curve={str(k): v for k, v in curve2.items()}, t3_curve={str(k): v for k, v in curve3.items()})
    meta["L_t2_decoder"] = L_t2
    del D21
    meta["timing"]["fit_L"] = time.time() - t1

    res = {}
    est_acc = {"t2": np.zeros(1000), "t3": np.zeros(1000)}
    decoded = {}
    for c in chroms:
        tc = time.time()
        G = bam.get_reference_length(c)
        st, en, rv, hb = reads[c]
        cm = {}
        dref = d_ref or 150
        res[f"ref|{c}"] = ref_bins(st, en, rv, G, mode, dref)
        for h in (0, 1):
            k = hb == h
            res[f"h{h + 1}|{c}"] = ref_bins(st[k], en[k], rv[k], G, mode, dref)
        # track 2 input: ChIP-Atlas-style coverage of our reads
        Demu = coverage(st, en, G)
        c_emu = sig6(Demu * (1e6 / N_ref)).astype(np.float32).astype(np.float64)
        mn_emu = float(np.float32(sig6(np.array([1e6 / N_ref]))[0]))
        D2, share2 = R.denormalize(c_emu, 1e6 / mn_emu)
        cm["t2_integer_share"] = share2
        cm["t2_denorm_equal_true_cov"] = float((D2 == Demu).mean())
        n2, st2 = R.decode(D2, L_t2)
        true_left = np.bincount(st, minlength=G)[:G]
        cm["t2_decoder"] = st2
        cm["t2_decoded_vs_true_leftmost_abs_err_per_read"] = float(np.abs(n2 - true_left).sum() / max(st.size, 1))
        if a.mapq_mask_dir:
            mq2, k2 = mapq_mask(a.mapq_mask_dir, c, G, L_t2)
            cm["t2_masked_share"] = float(n2[mq2].sum() / max(n2.sum(), 1)); meta["mapq_k_t2"] = k2
            n2 = np.where(mq2, 0, n2).astype(np.int32); del mq2
        del Demu, c_emu
        # track 3 input: the real bigWig
        c3 = R.bw_chrom(bw, c)
        D3, share3 = R.denormalize(c3, N_ca)
        del c3
        cm["t3_integer_share"] = share3
        n3, st3 = R.decode(D3, L_ca)
        if a.mapq_mask_dir:
            mq3, k3 = mapq_mask(a.mapq_mask_dir, c, G, L_ca)
            cm["t3_masked_share"] = float(n3[mq3].sum() / max(n3.sum(), 1)); meta["mapq_k_t3"] = k3
            n3 = np.where(mq3, 0, n3).astype(np.int32); del mq3
        cm["t3_decoder"] = st3
        cm["t3_mass_over_L"] = float(D3.sum() / L_ca)
        cm["ref_reads"] = int(st.size)
        res[f"t2_cov|{c}"] = R.bins(D2).astype(np.int32)
        res[f"t3_cov|{c}"] = R.bins(D3).astype(np.int32)
        del D2, D3
        for tk, n in (("t2", n2), ("t3", n3)):
            xcor_acc(n, n, est_acc[tk], K=1000)
        sp = lambda n: (np.flatnonzero(n).astype(np.int64), n[n != 0].astype(np.int32))  # noqa: E731
        decoded[c] = (sp(n2), sp(n3))
        del n2, n3
        meta["chroms"][c] = cm
        meta["timing"][f"denorm_decode_{c}"] = time.time() - tc
        print(f"[{time.strftime('%T')}] decoded {c}: t2 {st2} | t3 {st3}", flush=True)

    # fragment length estimated from each track's own decoded positions (no strand needed)
    d_est = {tk: est_d_from_positions(est_acc[tk], L) for tk, L in (("t2", L_t2), ("t3", L_ca))}
    meta["d_est"] = d_est
    meta["autocorr_t3_head"] = est_acc["t3"][:600].round(1).tolist()

    dkinds = {"assay": d_assay, "oracle": d_ref}

    def ext(tk, n, L, d, v, i):
        if mate and v == "localp1" and not tk.startswith("t3cap"):
            sx = {}
            x = R.extend_bins_pe(n, L, int(d), seed=i + 17, stats=sx, **R.MATE_DEFAULT)
            meta["chroms"][c].setdefault("mate", {})[f"{tk}_{d}"] = {k: v for k, v in sx.items() if not k.startswith("_")}
            return x
        return R.extend_bins(n, L, int(d), mode, v, seed=i + 17, frag_for_local=int(d))
    for c in chroms:
        tc = time.time()
        G = bam.get_reference_length(c)

        def dense(pc):
            z = np.zeros(G, np.int32); z[pc[0]] = pc[1]; return z
        n2, n3 = dense(decoded[c][0]), dense(decoded[c][1])
        tracks = [("t2", n2, L_t2), ("t3", n3, L_ca)]
        # duplicate cap: at most `cap` reads per leftmost position (the de-duplication the pipelines differ in)
        for cap in a.caps:
            tracks.append((f"t3cap{cap}", np.minimum(n3, cap), L_ca))
        meta["chroms"][c]["n_hist"] = {tk: np.bincount(np.minimum(n[n > 0], 10), minlength=11).tolist()
                                       for tk, n in (("t2", n2), ("t3", n3))}
        for tk, n, L in tracks:
            if tk.startswith("t3cap"):
                kinds = {"oracle": d_ref} if mode == "chip" else {"win": 200}
            elif mode == "chip":
                kinds = dict(dkinds) if a.no_est else dict(dkinds, est=d_est[tk])
            else:
                kinds = {"win": 200}            # cut assays: window 150; 200 = typical fragment for 'local'
            for dk, d in kinds.items():
                if d is None:
                    continue
                for i, v in enumerate(variants):
                    if tk.startswith("t3cap") and v not in a.cap_variants:
                        continue
                    res[f"{tk}_{v}_{dk}|{c}"] = ext(tk, n, L, d, v, i)
            if mode == "chip" and not tk.startswith("t3cap"):
                for dk, d in extra.items():
                    for i, v in enumerate(variants):
                        if v in a.extra_variants.split(","):
                            res[f"{tk}_{v}_{dk}|{c}"] = ext(tk, n, L, d, v, i)
        meta["timing"][f"extend_{c}"] = time.time() - tc
        print(f"[{time.strftime('%T')}] extended {c} in {time.time() - tc:.0f}s", flush=True)
    ts = time.time()
    np.savez(out_npz, **res)
    meta["timing"]["save"] = time.time() - ts
    meta["timing"]["total"] = time.time() - t0
    json.dump(meta, open(out_npz.replace(".npz", ".json"), "w"), indent=1, default=float)
    print(f"[{time.strftime('%T')}] done {out_npz} {meta['timing']['total']:.0f}s", flush=True)


if __name__ == "__main__":
    main()
