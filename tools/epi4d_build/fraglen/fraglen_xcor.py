"""Strand cross-correlation fragment length (FRAGLEN.md), from a BAM, plus the shared estimator code.

Estimators on one cross-correlation curve (lags 0..KMAX-1 of the 5' ends: plus 5' = start, minus 5' = end - 1):
  d_bp   : the rule of build_pair.py: argmax of the raw sum over lags [max(L + 10, 50), 1000).
  d_spp  : an emulation of phantompeakqualtools run_spp.R as the ENCODE pipeline calls it: per-chromosome
           Pearson correlation of the strand tag vectors, weighted by tags, sampled every 5 bp; local maxima
           (run_spp.R lines 721-724); peaks inside the exclusion range [-500, xmax] dropped, with
           xmax = max(L + 10, 100) for histone marks and max(L + 10, 50) otherwise (encode_task_xcor.py,
           get_exclusion_range_max); the highest remaining peak. NSC = peak / cc(1500); RSC = (peak - cc(1500))
           / (phantom - cc(1500)), phantom = max cc in [L - 10, L + 8] (run_spp.R lines 762-773).
           d_spp is NaN when no local maximum lies outside the exclusion range (a failed estimate).
For a BAM, also: the insert size of proper pairs (PE), and the autocorrelation of the unstranded leftmost
positions of all records (as a bigWig holds them), split into the same-strand part (a diagnostic for route A).

usage: fraglen_xcor.py BAM LAYOUT L CLASS OUT.json      (CLASS = histone or tf)
"""
import json, sys, time
import numpy as np

KMAX = 1501
CHROMS = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX",)


def sparse_xcor(a_pos, b_pos, K=KMAX, C=1 << 22):
    """acc[k] = sum_x A[x] B[x + k], k = 0..K-1, where A, B are tag counts at the given (sorted) positions."""
    acc = np.zeros(K)
    if a_pos.size == 0 or b_pos.size == 0:
        return acc
    a_pos = np.sort(a_pos); b_pos = np.sort(b_pos)
    nfft = 1 << int(np.ceil(np.log2(C + K)))
    hi = int(max(a_pos[-1], b_pos[-1])) + 1
    for s in range(0, hi, C):
        ia = a_pos[np.searchsorted(a_pos, s):np.searchsorted(a_pos, s + C)] - s
        if ia.size == 0:
            continue
        ib = b_pos[np.searchsorted(b_pos, s):np.searchsorted(b_pos, s + C + K)] - s
        if ib.size == 0:
            continue
        fa = np.fft.rfft(np.bincount(ia, minlength=C).astype(np.float64), nfft)
        fb = np.fft.rfft(np.bincount(ib, minlength=C + K).astype(np.float64), nfft)
        acc += np.fft.irfft(np.conj(fa) * fb, nfft)[:K]
    return acc


class Xcor:
    """Accumulates the raw sum and the tag-weighted per-chromosome Pearson correlation (as SPP)."""

    def __init__(self):
        self.raw = np.zeros(KMAX); self.cc = np.zeros(KMAX); self.w = 0.0

    def add(self, plus5, minus5, G):
        if plus5.size == 0 or minus5.size == 0:
            return
        acc = sparse_xcor(plus5, minus5)
        self.raw += acc
        cp = np.unique(plus5, return_counts=True)[1].astype(np.float64)
        cm = np.unique(minus5, return_counts=True)[1].astype(np.float64)
        mp, mm = cp.sum() / G, cm.sum() / G
        sp = np.sqrt((cp ** 2).sum() / G - mp ** 2); sm = np.sqrt((cm ** 2).sum() / G - mm ** 2)
        n = plus5.size + minus5.size
        self.cc += n * ((acc / G - mp * mm) / (sp * sm)); self.w += n

    def curve(self):
        return self.cc / max(self.w, 1)


def estimate(raw, cc, L, cls):
    out = {}
    lo = max(L + 10, 50)
    out["d_bp"] = int(lo + np.argmax(raw[lo:1000]))
    out["d_bp_at_bound"] = int(out["d_bp"] == lo)
    x = np.arange(0, KMAX, 5); y = cc[x]
    up = (np.diff(y) >= 0).astype(int)
    pk = np.flatnonzero(np.diff(up) == -1) + 1
    xmax = max(L + 10, 100) if cls == "histone" else max(L + 10, 50)
    out["spp_xmax"] = xmax
    pk = pk[x[pk] > xmax]
    mn = y[-1]
    ph = cc[max(L - 10, 0):L + 9].max()
    out["phantom_cc"] = float(ph); out["min_cc"] = float(mn)
    if pk.size:
        j = pk[np.argmax(y[pk])]
        out["d_spp"] = int(x[j]); out["peak_cc"] = float(y[j])
        out["NSC"] = float(y[j] / mn) if mn > 0 else float("nan")
        out["RSC"] = float((y[j] - mn) / (ph - mn)) if ph != mn else float("nan")
        top = pk[np.argsort(-y[pk])][:3]
        out["spp_top3"] = [int(v) for v in x[top]]
    else:
        out["d_spp"] = None; out["peak_cc"] = None; out["NSC"] = None; out["RSC"] = None; out["spp_top3"] = []
    return out


def smooth_argmax(cc, L, cls, w=51, hi=600):
    """d_smooth (added after the runs, from the saved curves; FRAGLEN.md section 3): the SPP peak rule on the
    per-base curve after a running mean of w bp: the highest local maximum over lags (xmax, hi - w/2), xmax as
    in d_spp. None if no local maximum (the curve only falls, as in a failed experiment). A broad histone
    curve has a flat top, and its raw argmax moves by tens of bp between subsamples; the running mean steadies it."""
    from scipy.ndimage import uniform_filter1d
    c = np.asarray(cc[:hi], float)
    s = uniform_filter1d(c, w, mode="nearest")
    xmax = max(L + 10, 100) if cls == "histone" else max(L + 10, 50)
    i = np.arange(xmax + 1, hi - w // 2 - 1)
    pk = i[(s[i] >= s[i - 1]) & (s[i] > s[i + 1])]
    return int(pk[np.argmax(s[pk])]) if pk.size else None


def main():
    import pysam
    bam_path, layout, L, cls, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
    pe = layout == "PE"
    t0 = time.time()
    bam = pysam.AlignmentFile(bam_path)
    X = Xcor()
    acf_all = np.zeros(KMAX); acf_same = np.zeros(KMAX)
    tl = np.zeros(2001, np.int64); n_r1 = 0; n_all = 0; spans = np.zeros(1001, np.int64)
    for c in CHROMS:
        G = bam.get_reference_length(c)
        st, en, rv, r1, tlen = [], [], [], [], []
        for a in bam.fetch(c):
            if a.flag & 0xF04 or a.mapping_quality < 30:
                continue
            st.append(a.reference_start); en.append(a.reference_end); rv.append(a.is_reverse)
            r1.append((not pe) or a.is_read1); tlen.append(a.template_length if pe and a.is_proper_pair else 0)
        st = np.array(st, np.int64); en = np.array(en, np.int64); rv = np.array(rv, bool); r1 = np.array(r1, bool)
        tlen = np.array(tlen, np.int64)
        spans += np.bincount(np.clip(en - st, 0, 1000), minlength=1001)
        k = r1
        X.add(st[k & ~rv], np.clip(en[k & rv] - 1, 0, G - 1), G)
        n_r1 += int(k.sum()); n_all += st.size
        if pe:
            t = tlen[r1 & (tlen > 0)]
            tl += np.bincount(np.clip(t, 0, 2000), minlength=2001)
        # unstranded leftmost positions of all records (both mates), as a bigWig holds them
        pp = sparse_xcor(st[~rv], st[~rv]); mm = sparse_xcor(st[rv], st[rv])
        acf_same += pp + mm
        acf_all += sparse_xcor(st, st)
        print(f"[{time.strftime('%T')}] {c}: {st.size} records", flush=True)
    raw, cc = X.raw, X.curve()
    L_modal = int(np.argmax(spans))
    res = dict(bam=bam_path, layout=layout, L_meta=L, L_modal=L_modal, cls=cls, n_r1=n_r1, n_records=n_all)
    res.update(estimate(raw, cc, L_modal, cls))
    if pe and tl.sum():
        cdf = np.cumsum(tl) / tl.sum()
        res["insert_median"] = int(np.searchsorted(cdf, 0.5)); res["insert_mode"] = int(np.argmax(tl[1:]) + 1)
        res["insert_hist"] = tl.tolist()
    res["raw"] = raw.round(1).tolist(); res["cc"] = cc.tolist()
    res["acf_all"] = acf_all.round(1).tolist(); res["acf_same"] = acf_same.round(1).tolist()
    res["seconds"] = time.time() - t0
    json.dump(res, open(out, "w"))
    print({k: v for k, v in res.items() if not isinstance(v, list)})


if __name__ == "__main__":
    main()
