"""Mate fix, step 1: direct test of the cause of the paired-end trace (MATEFIX.md section 2).

usage: matefix_cause.py PAIR.json PAIR.feat.npz --bam BAM --mask-dir MASKS --ref-dir REF --out PAIR.cause.npz

Claimed cause (SOURCE_DETECTION.md section 5.2): the reference extends both mates of a fragment, so their boxes nearly
coincide and the counts move in steps of 2; the recipe gives each decoded read its own strand draw, so the coupling is
lost. Each arm below changes one thing, from the reference reads of the pair (true positions and strands):
  ref_indep  the reference reads (no mask, reference d, true ends) with the strand of each read drawn independently by
             the recipe's rule (localp1 on the true leftmost counts, seed 19). Coupling removed, nothing else changed.
  r1only     read 1 of each fragment only, reference rule (one box per fragment, true strand). Compared with h1
             (half of the fragments, both mates: the same number of reads). Coupling removed without any strand error.
  t2like     track 2 rebuilt from the true leftmost positions: near-repeat mask of the track-2 class, recipe d, decoder
             span L_t2 for the minus end, strand by localp1 (seed 19). Should reproduce track 2.
  t2true     as t2like, but every read gets its true strand (ideal coupling). Differs from t2like only in the strand.
Features: srcdet_features.win_features on the windows of the existing feature file (same windows as every track).
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_pair as B  # noqa: E402
import metrics as M  # noqa: E402
import recipe as R  # noqa: E402
import srcdet_features as F  # noqa: E402

RES = 25


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("json"); ap.add_argument("feat")
    ap.add_argument("--bam", required=True); ap.add_argument("--mask-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import pysam
    meta = json.load(open(a.json)); f = np.load(a.feat)
    pe = meta["layout"] == "PE"
    chroms = [str(c) for c in f["chroms"]]
    d_ref = int(meta["d_ref"]); d_rec = int(meta["d_assay"]); L2 = int(meta["L_t2_decoder"])
    Kmask = int(meta["mapq_k_t3"])
    nrbed = os.path.join(a.mask_dir, f"lowmapq_k{Kmask}.bed.gz")
    bam = pysam.AlignmentFile(a.bam)
    arms = ["ref_indep", "t2like", "t2true"] + (["r1only"] if pe else [])
    X = {k: [] for k in arms}; nr_l = []
    stats = dict(srx=meta["srx"], layout=meta["layout"], d_ref=d_ref, d_recipe=d_rec, L_t2=L2, chroms={})
    for c in chroms:
        G = bam.get_reference_length(c); nb = G // RES
        st, en, rv, r1, hb = B.read_chrom(bam, c, pe)
        # ref_indep: true reads, strand drawn per read by localp1 from the true leftmost counts
        n = np.bincount(st, minlength=G)[:G].astype(np.int32)
        pos = np.flatnonzero(n)
        p = R.local_plus_share(n, pos, int(np.median(en - st)), d_ref, prior=1.0)
        pr = np.zeros(G); pr[pos] = p
        rng = np.random.default_rng(19)
        plus = rng.random(st.size) < pr[st]
        X["ref_indep"].append(B.ref_bins(st, en, ~plus, G, "chip", d_ref))
        stats["chroms"][c] = dict(reads=int(st.size), indep_strand_correct=float((plus == ~rv).mean()))
        if pe:
            X["r1only"].append(B.ref_bins(st[r1], en[r1], rv[r1], G, "chip", d_ref))
        # track 2 rebuilt from the true leftmost positions, with the recipe's mask, d and span
        mq, _ = B.mapq_mask(a.mask_dir, c, G, L2)
        keep = ~mq[st]
        n2 = np.bincount(st[keep], minlength=G)[:G].astype(np.int32)
        X["t2like"].append(R.extend_bins(n2, L2, d_rec, "chip", "localp1", seed=19, frag_for_local=d_rec).astype(np.int64))
        (op, wp), (om, wm) = R.plus_minus_boxes(L2, d_rec, "chip")
        sk, rk = st[keep], rv[keep]
        X["t2true"].append(np.rint(R.pile_centres(sk[~rk] + op, wp, G) + R.pile_centres(sk[rk] + om, wm, G)).astype(np.int64))
        nr_l.append(F.dilate(M.bin_frac(M.bed_mask(nrbed, c, G), nb) > 0, F.NEAR))
        for k in arms:
            assert X[k][-1].size == nb, (k, X[k][-1].size, nb)
        print("done", c, stats["chroms"][c], flush=True)
    X = {k: np.concatenate(v).astype(np.float64) for k, v in X.items()}
    nr = np.concatenate(nr_l)
    out = dict(arms=np.array(arms))
    for W in (100, 1000):
        st0 = f[f"w{W}_start"]; ii = st0[:, None] + np.arange(W)[None, :]
        for k in arms:
            out[f"w{W}_feat_{k}"] = F.win_features(X[k][ii], nr[ii]).astype(np.float32)
    tot = {k: float(v.sum()) for k, v in X.items()}
    stats["mass"] = tot
    out["stats"] = np.array(json.dumps(stats))
    np.savez(a.out, **out)
    print(json.dumps({k: v for k, v in stats.items() if k != "chroms"}), flush=True)


if __name__ == "__main__":
    main()
