"""Route B of FRAGLEN.md: strand cross-correlation from the first N reads of the FASTQ.

Input: an unsorted BAM from bowtie2 --reorder of the first NMAX reads (read 1 only, trimmed to 50 bp as the
ENCODE pipeline does for its cross-correlation step), unaligned records kept, so record i is input read i.
For each N: reads with index < N, MAPQ >= 30, none of the flags 0x4/0x100/0x200/0x400/0x800, duplicates
removed by (chromosome, strand, 5' end) as a tagAlign dedup; then fraglen_xcor.estimate on chr1-22, chrX.
Optional second BAM (PE): proper pairs of the first 1 M read pairs, full length; insert-size median and mode.

usage: fraglen_fastq.py R1.bam L_ALIGNED CLASS N1,N2,...[,hN] OUT.json [PAIRS.bam]
"""
import json, sys, time
import numpy as np
import pysam
from fraglen_xcor import Xcor, estimate, CHROMS


def main():
    bam_path, L, cls, Ns, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
    Ns = Ns.split(",")          # an entry "hN" means: the first N reads split into two halves by read parity
    t0 = time.time()
    idx, ci, rv, p5 = [], [], [], []
    cmap = {c: i for i, c in enumerate(CHROMS)}
    i = -1
    bam = pysam.AlignmentFile(bam_path, check_sq=False)
    glen = {c: bam.get_reference_length(c) for c in CHROMS}
    for a in bam.fetch(until_eof=True):
        if a.flag & 0x900:
            continue
        i += 1
        if a.flag & 0x604 or a.mapping_quality < 30 or a.reference_name not in cmap:
            continue
        idx.append(i); ci.append(cmap[a.reference_name]); rv.append(a.is_reverse)
        p5.append(a.reference_end - 1 if a.is_reverse else a.reference_start)
    n_in = i + 1
    idx = np.array(idx); ci = np.array(ci); rv = np.array(rv, bool); p5 = np.array(p5, np.int64)
    res = dict(n_input_reads=n_in, n_q30=int(idx.size), L=L, cls=cls, by_n={})
    sets = []
    for x in Ns:
        if x.startswith("h"):
            N = int(float(x[1:])); sets += [(f"h{N}_0", N, (idx < N) & (idx % 2 == 0)), (f"h{N}_1", N, (idx < N) & (idx % 2 == 1))]
        else:
            N = int(float(x)); sets.append((str(N), N, idx < N))
    for name, N, k in sets:
        if N > n_in:
            continue
        t1 = time.time()
        key = np.unique(np.stack([ci[k], rv[k], p5[k]]), axis=1)   # dedup
        X = Xcor()
        for j, c in enumerate(CHROMS):
            s = key[:, key[0] == j]
            X.add(s[2][s[1] == 0], s[2][s[1] == 1], glen[c])
        e = estimate(X.raw, X.curve(), L, cls)
        e["n_q30_dedup"] = int(key.shape[1])
        e["cc_head"] = X.curve()[:600].tolist()
        e["seconds"] = time.time() - t1
        res["by_n"][name] = e
        print(name, {kk: v for kk, v in e.items() if not isinstance(v, list)}, flush=True)
    if len(sys.argv) > 6:
        tl = np.zeros(2001, np.int64)
        try:            # the pair alignment can be missing (a short read-2 stream kills bowtie2); d does not need it
            for a in pysam.AlignmentFile(sys.argv[6], check_sq=False).fetch(until_eof=True):
                if a.is_read1 and a.is_proper_pair and not a.flag & 0xF04 and a.mapping_quality >= 30 and a.template_length > 0:
                    tl[min(a.template_length, 2000)] += 1
        except Exception as ex:  # noqa: BLE001
            res["insert_error"] = repr(ex)[:200]
        if tl.sum():
            cdf = np.cumsum(tl) / tl.sum()
            res["insert_pairs"] = int(tl.sum())
            res["insert_median"] = int(np.searchsorted(cdf, 0.5)); res["insert_mode"] = int(np.argmax(tl[1:]) + 1)
    res["seconds"] = time.time() - t0
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main()
