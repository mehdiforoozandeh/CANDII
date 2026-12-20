"""Mate fix, step 2: choose the mate-aware design by measurement on spent paired-end pairs (MATEFIX.md section 3).

usage: matefix_dev.py PAIR.json SRCDET.npz --bam BAM --bw BW --mask-dir MASKS --ref-dir REF --out OUT.tsv
       [--chroms chr1,chr8,chr21]

Rebuilds track 2 and track 3 exactly as build_pair.py (same N, decoder span, mask, recipe d, seed 19) on the pilot
chromosomes, checks that variant localp1 is bit-equal to the stored arrays, then builds each candidate:
  localp1           the frozen recipe (independent strand draw per read)
  fifo_a_b          reads paired left to right, the oldest open read first, fragment a x d to b x d (recipe d)
  near_a_b          the same, the open read whose fragment is closest to d first
  fifog_a_b, nearg_a_b  the same with the sign gate: a pair forms only when left P(+) >= 0.5 >= right P(+) (localp1)
  fifosK_a_b, nearsK_a_b  the same with the sparse gate: only reads with at most K reads of strand evidence pair
  matebox           half of the decoded reads (binomial 0.5 per position, seed 23), each with the localp1 strand,
                    and a second box for its mate at the same place (fragment = d): the third candidate of the brief
Per track and candidate: nMSE in peak bins against the reference (track 3 depth-matched by mappable mass, as
metrics.py @mm), the floor, background variance/mean ratio, the odd and zero shares of all eligible 1,000-bin and
100-bin windows, and (track 2) the strand accuracy against the true reads. Strata as metrics.py, on these chromosomes.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_pair as B  # noqa: E402
import metrics as M  # noqa: E402
import recipe as R  # noqa: E402

RES = 25
CANDS = [("fifo", 0.5, 2.0), ("fifo", 0.4, 3.0), ("fifo", 0.75, 1.5), ("near", 0.5, 2.0), ("near", 0.75, 1.5),
         ("fifog", 0.5, 2.0), ("fifog", 0.75, 1.5), ("fifog", 0.4, 3.0), ("nearg", 0.5, 2.0), ("nearg", 0.75, 1.5),
         ("fifos1", 0.5, 2.0), ("fifos2", 0.5, 2.0), ("fifos4", 0.5, 2.0), ("fifos2", 0.75, 1.5), ("nears2", 0.5, 2.0),
         ("fifos4", 0.75, 1.5), ("fifos8", 0.75, 1.5), ("fifos16", 0.75, 1.5), ("fifos8", 0.85, 1.25), ("nears4", 0.75, 1.5),
         ("fifos8", 0.5, 2.0)]
CANDS_RUN = [c for c in CANDS if c[0].startswith(("fifos", "nears")) or c[0] in ("fifo",) and c[1:] == (0.75, 1.5)]


def matebox(n, L, d, seed=19):
    h = np.random.default_rng(23).binomial(n, 0.5).astype(np.int32)
    return 2 * R.extend_bins(h, L, d, "chip", "localp1", seed=seed, frag_for_local=d)


def win_shares(x, ok, W):
    nw = x.size // W
    X = np.rint(x[:nw * W]).astype(np.int64).reshape(nw, W); good = ok[:nw * W].reshape(nw, W).all(1)
    X = X[good]; nz = X != 0
    odd = np.where(nz.sum(1) > 0, ((X % 2 == 1) & nz).sum(1) / np.maximum(nz.sum(1), 1), 0.0)
    return float(odd.mean()), float((X == 0).mean(1).mean())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("json"); ap.add_argument("npz")
    ap.add_argument("--bam", required=True); ap.add_argument("--bw", required=True)
    ap.add_argument("--mask-dir", required=True); ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--chroms", default="chr1,chr8,chr21")
    ap.add_argument("--feat", default="", help="srcdet feature file of the pair: also write the window features of every "
                    "candidate on the feature windows that lie on these chromosomes (OUT with .feat.npz)")
    a = ap.parse_args()
    import pysam
    import pyBigWig
    meta = json.load(open(a.json)); z = np.load(a.npz)
    pe = meta["layout"] == "PE"
    d_ref, d = int(meta["d_ref"]), int(meta["d_assay"]); L2, L3 = int(meta["L_t2_decoder"]), int(meta["L_ca_fit"])
    N_ref, N_ca = float(meta["N_ref"]), float(meta["N_ca"])
    bam = pysam.AlignmentFile(a.bam); bw = pyBigWig.open(a.bw)
    chroms = a.chroms.split(",")
    names = ["localp1"] + [f"{r}_{lo}_{hi}" for r, lo, hi in CANDS_RUN]
    T = {f"{t}|{v}": [] for t in ("t2", "t3") for v in names}
    ref_l, h1_l, h2_l, keep_l, low_l = [], [], [], [], []
    acc = {v: [0.0, 0.0] for v in names}
    tlen_all = []
    info = dict(srx=meta["srx"], assay=meta["assay"], layout=meta["layout"], d_ref=d_ref, d_recipe=d, L_t2=L2, L_t3=L3)
    k_umap = max([x for x in (24, 36, 50, 100) if x <= L3] or [24])
    umap = os.path.join(a.ref_dir, f"k{k_umap}.umap.bed.gz"); excl = os.path.join(a.ref_dir, "exclusion_ENCFF356LFX.bed.gz")
    equal = []
    perchrom = {}
    for c in chroms:
        G = bam.get_reference_length(c); nb = G // RES
        st, en, rv, r1, hb, tl = [], [], [], [], [], []
        import zlib
        for x in bam.fetch(c):
            if x.flag & 0xF04:
                continue
            st.append(x.reference_start); en.append(x.reference_end); rv.append(x.is_reverse)
            r1.append((not pe) or x.is_read1); hb.append(zlib.crc32(x.query_name.encode()) & 1)
            tl.append(abs(x.template_length) if (pe and x.is_read1 and x.is_proper_pair) else 0)
        st, en, rv, r1, hb, tl = (np.array(st, np.int64), np.array(en, np.int64), np.array(rv, bool), np.array(r1, bool),
                                  np.array(hb, np.int8), np.array(tl, np.int64))
        tlen_all.append(tl[tl > 0])
        ref_l.append(B.ref_bins(st, en, rv, G, "chip", d_ref))
        h1_l.append(B.ref_bins(st[hb == 0], en[hb == 0], rv[hb == 0], G, "chip", d_ref))
        h2_l.append(B.ref_bins(st[hb == 1], en[hb == 1], rv[hb == 1], G, "chip", d_ref))
        keep_l.append(M.bin_frac(M.bed_mask(excl, c, G), nb) == 0)
        low_l.append(M.bin_frac(M.bed_mask(umap, c, G), nb) < 0.5)
        # track 2 input, as build_pair.py
        c_emu = B.sig6(B.coverage(st, en, G) * (1e6 / N_ref)).astype(np.float32).astype(np.float64)
        mn_emu = float(np.float32(B.sig6(np.array([1e6 / N_ref]))[0]))
        D2, _ = R.denormalize(c_emu, 1e6 / mn_emu); del c_emu
        n2, _ = R.decode(D2, L2); del D2
        mq2, _ = B.mapq_mask(a.mask_dir, c, G, L2); n2 = np.where(mq2, 0, n2).astype(np.int32); del mq2
        D3, _ = R.denormalize(R.bw_chrom(bw, c), N_ca)
        n3, _ = R.decode(D3, L3); del D3
        mq3, _ = B.mapq_mask(a.mask_dir, c, G, L3); n3 = np.where(mq3, 0, n3).astype(np.int32); del mq3
        tp = np.bincount(st[~rv], minlength=G)[:G]; tm = np.bincount(st[rv], minlength=G)[:G]
        for tk, n, L in (("t2", n2, L2), ("t3", n3, L3)):
            for v in names:
                sx = {}
                if v == "localp1":
                    x = R.extend_bins(n, L, d, "chip", "localp1", seed=19, frag_for_local=d)
                    stored = z[f"{tk}_localp1_assay|{c}"]
                    equal.append(dict(track=tk, chrom=c, bit_equal=bool(np.array_equal(x, stored))))
                    if tk == "t2":
                        pos = np.flatnonzero(n); p = R.local_plus_share(n, pos, L, d, prior=1.0)
                        k = np.random.default_rng(19).binomial(n[pos], p)
                        plus = np.zeros(G, np.int64); plus[pos] = k
                elif v == "matebox":
                    x = matebox(n, L, d); plus = None
                else:
                    r, lo, hi = v.split("_")
                    rule, gate, k = r[:4], 0, 1
                    if r[4:] == "g":
                        gate = 1
                    elif r[4:].startswith("s"):
                        gate, k = 2, int(r[5:])
                    x = R.extend_bins_pe(n, L, d, seed=19, rule=rule, lo_f=float(lo), hi_f=float(hi), gate=gate,
                                         sparse_k=k, stats=sx)
                    if tk == "t2":
                        plus = np.zeros(G, np.int64); plus[sx["_pos"]] = sx["_plus"].astype(np.int64)
                    info.setdefault(f"{tk}_{v}_paired_share", []).append(sx["paired_reads"] / max(sx["reads"], 1))
                T[f"{tk}|{v}"].append(x.astype(np.float64))
                perchrom[(c, f"{tk}|{v}")] = x.astype(np.float64)
                if tk == "t2" and plus is not None:
                    minus = n - plus
                    acc[v][0] += float((np.minimum(plus, tp) + np.minimum(minus, tm)).sum()); acc[v][1] += float(n.sum())
        print("done", c, flush=True)
    keep = np.concatenate(keep_l); low = np.concatenate(low_l)[keep]
    ref = np.concatenate(ref_l).astype(np.float64)[keep]
    h1 = 2 * np.concatenate(h1_l).astype(np.float64)[keep]; h2 = 2 * np.concatenate(h2_l).astype(np.float64)[keep]
    P = M.pscore(ref, ref.mean())
    peak = (P >= M.PEAK_P) & ~low
    near = np.convolve(peak.astype(np.int32), np.ones(81, np.int32), mode="same") > 0
    bg = ~near & ~low
    vm = lambda x: x.var() / max(x.mean(), 1e-9)  # noqa: E731

    def nm(e, t):
        return float(((e[peak] - t[peak]) ** 2).sum() / ((t[peak] - t[peak].mean()) ** 2).sum())
    floor = nm(h1, h2)
    tl = np.concatenate(tlen_all) if tlen_all else np.array([])
    if tl.size:
        info.update(tlen_median=float(np.median(tl)), tlen_q25=float(np.quantile(tl, .25)), tlen_q75=float(np.quantile(tl, .75)),
                    tlen_share_in_0p5_2d=float(((tl >= 0.5 * d) & (tl <= 2 * d)).mean()))
    rows = []
    okb = ~low
    for name, x in [("ref", ref), ("floor_h1x2", h1)] + [(k, np.concatenate(v)[keep]) for k, v in T.items()]:
        if name.startswith("t3"):
            x = x * (ref[~low].sum() / max(x[~low].sum(), 1e-9))
        o1, z1 = win_shares(x, okb, 1000); o0, z0 = win_shares(x, okb, 100)
        tk, v = (name.split("|") + [""])[:2]
        rows.append(dict(info, track=tk, cand=v, nmse_peak=nm(x, ref) if name != "floor_h1x2" else floor, floor=floor,
                         bg_varmean_ratio=vm(x[bg]) / vm(ref[bg]), odd_w1000=o1, zero_w1000=z1, odd_w100=o0, zero_w100=z0,
                         strand_acc=(acc[v][0] / acc[v][1]) if tk == "t2" and acc.get(v, [0, 0])[1] else np.nan))
    df = pd.DataFrame(rows)
    for col in [c for c in df.columns if df[c].apply(lambda q: isinstance(q, list)).any()]:
        df[col] = df[col].apply(lambda q: float(np.mean(q)) if isinstance(q, list) else q)
    df["x_floor"] = df.nmse_peak / df.floor
    df.to_csv(a.out, sep="\t", index=False, float_format="%.4g")
    print(json.dumps(equal))
    print(df[["track", "cand", "x_floor", "bg_varmean_ratio", "odd_w1000", "zero_w1000", "odd_w100", "zero_w100", "strand_acc"]].to_string())
    if a.feat:
        write_feat(a, meta, bam, chroms, perchrom, list(T))


def write_feat(a, meta, bam, chroms, perchrom, keys):
    """Window features (srcdet_features.win_features) of every candidate track on the feature windows of these
    chromosomes; raw recipe output, no depth scaling, as in the source-detection test."""
    import srcdet_features as F
    f = np.load(a.feat)
    fch = [str(c) for c in f["chroms"]]
    nb = [bam.get_reference_length(c) // RES for c in fch]
    off = dict(zip(fch, np.concatenate([[0], np.cumsum(nb)[:-1]])))
    K = int(meta["mapq_k_t3"])
    nrb = {c: F.dilate(M.bin_frac(M.bed_mask(f"{a.mask_dir}/lowmapq_k{K}.bed.gz", c, bam.get_reference_length(c)),
                                  bam.get_reference_length(c) // RES) > 0, F.NEAR) for c in chroms}
    out = {}
    for W in (100, 1000):
        st0 = f[f"w{W}_start"]; cid = f[f"w{W}_chrom"]
        sel = np.flatnonzero(np.isin(np.array(fch)[cid], chroms))
        out[f"w{W}_sel"] = sel
        for k in keys:
            rows = []
            for i in sel:
                c = fch[cid[i]]; lo = int(st0[i] - off[c])
                rows.append((perchrom[(c, k)][lo:lo + W], nrb[c][lo:lo + W]))
            X = np.array([r[0] for r in rows]); NM = np.array([r[1] for r in rows])
            out[f"w{W}_feat_{k}"] = F.win_features(X, NM).astype(np.float32)
    np.savez(a.out.replace(".tsv", ".feat.npz"), **out)


if __name__ == "__main__":
    main()
