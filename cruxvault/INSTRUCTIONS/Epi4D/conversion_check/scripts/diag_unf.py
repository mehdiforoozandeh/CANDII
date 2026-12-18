"""Read-set emulation of ChIP-Atlas from ENCODE's unfiltered BAM of the same replicate (DIAGNOSIS.md).

ChIP-Atlas v1 keeps every mapped primary alignment (no MAPQ filter) and removes duplicates with samtools 0.1.19
rmdup: '-s' for single-end (same 5' end and strand); for paired-end, pairs with the same outer coordinates,
and only proper pairs (rmdup does not handle unpaired or discordant reads, which keep their duplicates).
Read sets built here, each through ChIP-Atlas-style coverage, the current decoder and the localp1 strand with
the reference's own d (all named t3* so metrics.py adds the '@mm' rows):
  t3u_all          mapped primary records, no MAPQ filter, no duplicate removal
  t3u_rmdup        no MAPQ filter, rmdup emulation (the ChIP-Atlas read set)
  t3u_q30_rmdup    MAPQ >= 30, rmdup emulation
  t3u_rmdup_umf    t3u_rmdup with reads dropped whose leftmost base is outside the Umap k set
  t3_bw            the ChIP-Atlas bigWig, current recipe (oracle d), for the side-by-side
JSON: read counts per set and chromosome, against the reads decoded from the bigWig.

usage: diag_unf.py --pair-tsv P --srx S --data DIR --unf BAM --out DIR --enc-fraglen T [--chroms ...]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import zlib

import numpy as np
import pandas as pd
import pysam
import pyBigWig

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import recipe as R  # noqa: E402
import build_pair as B  # noqa: E402
import metrics as M  # noqa: E402


def read_unf(bam, chrom, pe):
    """Every mapped primary record: start, end, reverse, mapq, keep-after-rmdup flag."""
    st, en, rv, mq, key, prop = [], [], [], [], [], []
    for a in bam.fetch(chrom):
        if a.flag & 0x904:              # unmapped, secondary, supplementary
            continue
        st.append(a.reference_start); en.append(a.reference_end); rv.append(a.is_reverse)
        mq.append(a.mapping_quality)
        if pe:
            p = a.is_paired and a.is_proper_pair
            prop.append(p)
            # outer coordinates of the pair: own 5'-side start and the template length; mates share a template
            key.append(hash((a.reference_start if not a.is_reverse else a.reference_end, abs(a.template_length),
                             a.is_reverse, a.is_read1)) if p else zlib.crc32(a.query_name.encode()) * 4 + a.is_read1)
        else:
            prop.append(True)
            key.append(hash((a.reference_end if a.is_reverse else a.reference_start, a.is_reverse)))
    st = np.array(st, np.int64); en = np.array(en, np.int64); rv = np.array(rv, bool); mq = np.array(mq, np.int16)
    key = np.array(key, np.int64); prop = np.array(prop, bool)
    # rmdup: one record per key among proper pairs (SE: all records); improper records keep their duplicates
    _, first = np.unique(key, return_index=True)
    keep = np.zeros(st.size, bool); keep[first] = True
    keep |= ~prop
    return st, en, rv, mq, keep, prop


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pair-tsv", required=True); ap.add_argument("--srx", required=True)
    ap.add_argument("--data", required=True); ap.add_argument("--unf", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--enc-fraglen", required=True)
    ap.add_argument("--chroms", default="chr1,chr8,chr21"); ap.add_argument("--tag", default="unf")
    a = ap.parse_args()
    t0 = time.time()
    row = pd.read_csv(a.pair_tsv, sep="\t").set_index("srx").loc[a.srx]
    pe = row.layout == "PE"
    chroms = a.chroms.split(",")
    bam = pysam.AlignmentFile(f"{a.data}/bam/{row.enc_bam}.bam")
    unf = pysam.AlignmentFile(a.unf)
    bw = pyBigWig.open(f"{a.data}/bw/{a.srx}.bw")
    N_ref = sum(s.mapped for s in bam.get_index_statistics())
    N_ca = 1e6 / R.min_nonzero(bw, ["chr21"])
    d = int(pd.read_csv(a.enc_fraglen, sep="\t").set_index("srx").enc_fraglen[a.srx])
    D21, _ = R.denormalize(R.bw_chrom(bw, chroms[-1]), N_ca)
    L_fit, _ = R.best_L(D21, int(row.read_length)); del D21
    k = max([x for x in (24, 36, 50, 100) if x <= L_fit] or [24])
    meta = dict(srx=a.srx, enc_bam=row.enc_bam, unf=os.path.basename(a.unf), assay=row.assay, cls="chip",
                mode="chip", layout=row.layout, N_ref=N_ref, N_ca=N_ca, d_ref=d, L_ca_fit=L_fit, chroms={})
    res = {}
    for c in chroms:
        tc = time.time()
        G = bam.get_reference_length(c)
        st, en, rv, r1, hb = B.read_chrom(bam, c, pe)
        res[f"ref|{c}"] = B.ref_bins(st, en, rv, G, "chip", d)
        for h in (0, 1):
            kk = hb == h
            res[f"h{h + 1}|{c}"] = B.ref_bins(st[kk], en[kk], rv[kk], G, "chip", d)
        L_ref = int(np.argmax(np.bincount(np.clip(en - st, 0, 1000))))
        cm = dict(ref_reads=int(st.size))
        D3, _ = R.denormalize(R.bw_chrom(bw, c), N_ca)
        n3, s3 = R.decode(D3, L_fit); del D3
        cm["t3_reads"] = s3["reads"]
        res[f"t3_bw|{c}"] = R.extend_bins(n3, L_fit, d, "chip", "localp1", seed=19)
        cm["t3_positions_ge10"] = int((n3 >= 10).sum())
        del n3
        um = M.bed_mask(f"{a.data}/ref/k{k}.umap.bed.gz", c, G)
        ust, uen, urv, umq, ukeep, uprop = read_unf(unf, c, pe)
        sets = {"all": np.ones(ust.size, bool), "rmdup": ukeep, "q30_rmdup": ukeep & (umq >= 30)}
        for name, m in sets.items():
            D = B.coverage(ust[m], uen[m], G).astype(np.int32)
            n, s = R.decode(D, L_ref); del D
            cm[f"{name}_records"] = int(m.sum()); cm[f"{name}_decoded"] = s["reads"]
            cm[f"{name}_positions_ge10"] = int((n >= 10).sum())
            res[f"t3u_{name}|{c}"] = R.extend_bins(n, L_ref, d, "chip", "localp1", seed=19)
            if name == "rmdup":
                res[f"t3u_rmdup_umf|{c}"] = R.extend_bins(np.where(um, n, 0).astype(np.int32), L_ref, d, "chip",
                                                          "localp1", seed=19)
            del n
        cm["unf_mapq_lt30_share"] = float((umq < 30).mean())
        cm["unf_improper_share"] = float((~uprop).mean())
        cm["unf_removed_by_rmdup_share"] = float((~ukeep).mean())
        meta["chroms"][c] = cm
        print(f"[{time.strftime('%T')}] {c} {time.time() - tc:.0f}s {json.dumps(cm)}", flush=True)
    np.savez(f"{a.out}/{a.srx}.{a.tag}.npz", **res)
    meta["seconds"] = time.time() - t0
    json.dump(meta, open(f"{a.out}/{a.srx}.{a.tag}.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
