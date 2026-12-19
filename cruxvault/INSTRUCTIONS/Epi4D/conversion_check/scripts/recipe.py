"""ChIP-Atlas bigWig -> Epi4D count space (fragment-extended pileup at bin centres 25i+12).

The ChIP-Atlas v1 bigWig holds c(x) = 1e6/N x D(x), where D(x) is the number of deduplicated alignments
whose aligned extent covers base x (bedtools genomecov -bg -scale 1e6/N, no extension; R1 section 2).
The recipe:
  1. N = 1e6 / (smallest nonzero value)                       [denormalize]
  2. D = round(c N / 1e6)                                       integer coverage per base
  3. leftmost read positions n(x) by a tolerant left-to-right decoder of dD(x) = n(x) - n(x-L)  [decode]
  4. one box per read, by the extension VARIANT, piled up and sampled at 25i+12                 [extend]

Extension variants (strand is unknown in the bigWig):
  center   box of d bp centred on the read centre (the 'symmetric-extension recipe' of VISION section 6)
  half     the mean of the plus and the minus extension (weight 0.5 each); not an integer
  random   each read gets a random strand (binomial split of the reads at one position); integer
  local    each read gets a strand by the local evidence: P(+) is the share of the read density at
           l + (d - L) (where the opposite-strand reads of a fragment pile sit for a plus read) over that
           density plus the density at l - (d - L); then a binomial split; integer
  localpK  local with a pseudo-count of K x the mean read count per window on each side (K = 1, 4), so that
           sparse background reads stay near P(+) = 0.5
For ATAC-seq and DNase-seq ('cut' mode) the box is the 150 bp window centred on the cut; the cut is the
5' end (+4 / -5 Tn5 shift for ATAC-seq). 'center' then centres the window on the read centre.

CLI:
  python recipe.py in.bw out.npz --mode chip --L 36 --d 179 --variant center [--chroms chr1,chr8,chr21]
writes one int32 (float32 for 'half') array per chromosome: the 25 bp counts.
"""
from __future__ import annotations

import argparse
import json
import math
import time

import numpy as np

from numba import njit

RES = 25
OFF = 12
WIN = 150            # ATAC/DNase window, centred on the cut
TN5 = (4, -5)        # ATAC-seq shift of the + 5' end and of the - 5' end
VARIANTS = ("center", "half", "random", "local", "localp1", "localp4")
CHROMS_PILOT = ("chr1", "chr8", "chr21")
CHROMS_ALL = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX",)


# ----------------------------------------------------------------------------- 1, 2: de-normalize
def min_nonzero(bw, chroms) -> float:
    """Smallest nonzero value over the given chromosomes. The ChIP-Atlas files hold zero-valued intervals
    (header minVal is 0), so the header cannot be used."""
    m = math.inf
    for c in chroms:
        iv = bw.intervals(c)
        if iv:
            v = np.fromiter((t[2] for t in iv), np.float64, len(iv))
            v = v[v > 0]
            if v.size:
                m = min(m, float(v.min()))
    return m


def bw_chrom(bw, chrom) -> np.ndarray:
    """Per-base values of one chromosome, float64, zeros where the bigWig has no interval."""
    x = np.asarray(bw.values(chrom, 0, bw.chroms()[chrom], numpy=True), dtype=np.float64)
    return np.nan_to_num(x, nan=0.0)


def denormalize(c: np.ndarray, N: float):
    """D = round(c N / 1e6); returns D (int32) and the share of nonzero bases within 0.01 of an integer."""
    y = c * (N / 1e6)
    D = np.rint(y)
    nz = c != 0
    share = float((np.abs(y[nz] - D[nz]) <= 0.01).mean()) if nz.any() else float("nan")
    return D.astype(np.int32), share


# ----------------------------------------------------------------------------- 3: decode
@njit(cache=True)
def _decode(D, L):
    G = D.size
    n = np.zeros(G, np.int32)
    sched = np.zeros(G + L + 2, np.int32)     # reads scheduled to end (coverage drop) at position x
    prev = 0
    cancelled = 0
    unresolved = 0
    for x in range(G):
        dd = D[x] - prev
        prev = D[x]
        v = dd + sched[x]                     # starts at x = observed change + scheduled ends at x
        if v > 0:
            n[x] = v
            sched[x + L] += v
        elif v < 0:                           # more drops than scheduled: some reads were shorter than L
            k = -v
            y = x + 1
            while k > 0 and y <= x + L:
                c = sched[y] if sched[y] < k else k
                sched[y] -= c
                k -= c
                y += 1
            cancelled += -v - k
            unresolved += k
    return n, cancelled, unresolved


def decode(D: np.ndarray, L: int):
    """Leftmost positions n (int32 per base) and decoder statistics."""
    n, canc, unres = _decode(D.astype(np.int32), int(L))
    R = pile_boxes(n, 0, L, D.size)
    m = (D > 0) | (R > 0)
    eq = float((R[m] == D[m]).mean()) if m.any() else float("nan")
    reads = int(n.sum())
    return n, dict(reads=reads, cancelled=int(canc), unresolved=int(unres),
                   share_corrected=(canc + unres) / max(reads, 1), share_bases_rebuilt_equal=eq)


@njit(cache=True)
def _decode_range(D, Lmin, Lmax):
    """Decoder for reads whose spans lie in [Lmin, Lmax] (e.g. read 1 of 100 bp and read 2 of 102 bp).
    At x: a read open since x - Lmax must end (forced); if the coverage falls by more than that, the oldest
    open reads end first (those of age >= Lmin are in range; younger ones count as 'early'); else the rise
    plus the forced ends are new reads. With Lmin == Lmax this is exactly _decode (same n, same counts)."""
    G = D.size
    n = np.zeros(G, np.int32)
    pend = np.zeros(G, np.int32)              # open reads by leftmost base
    prev = 0
    early = 0
    unresolved = 0
    for x in range(G):
        dd = D[x] - prev
        prev = D[x]
        forced = 0
        if x >= Lmax:
            forced = pend[x - Lmax]
            pend[x - Lmax] = 0
        e = -dd - forced                      # ends needed beyond the forced ones
        if e > 0:
            y = x - Lmax + 1
            if y < 0:
                y = 0
            while e > 0 and y < x:
                if pend[y] > 0:
                    c = pend[y] if pend[y] < e else e
                    pend[y] -= c
                    e -= c
                    if y > x - Lmin:
                        early += c
                y += 1
            unresolved += e
        elif e < 0:
            n[x] = -e
            pend[x] = -e
    return n, early, unresolved


def decode_range(D: np.ndarray, Lmin: int, Lmax: int):
    """Leftmost positions for spans in [Lmin, Lmax]; statistics as in decode (rebuilt with span Lmax)."""
    n, early, unres = _decode_range(D.astype(np.int32), int(Lmin), int(Lmax))
    R = pile_boxes(n, 0, Lmax, D.size)
    m = (D > 0) | (R > 0)
    eq = float((R[m] == D[m]).mean()) if m.any() else float("nan")
    reads = int(n.sum())
    return n, dict(reads=reads, cancelled=int(early), unresolved=int(unres), Lmin=int(Lmin), Lmax=int(Lmax),
                   share_corrected=(early + unres) / max(reads, 1), share_bases_rebuilt_equal=eq)


def span_spectrum(D: np.ndarray, L0: int, max_bases=20_000_000, lo=-5, hi=5):
    """Excess of the rise-to-fall cross-correlation at lags L0+lo .. L0+hi over its baseline (lags L0+20 ..
    L0+60), on the first max_bases bases from the first covered base. A read of span s gives a rise at l and
    a fall at l + s, so each span in the read set gives a peak at its lag."""
    nz = np.flatnonzero(D)
    if nz.size == 0:
        return {}
    a = int(nz[0]); b = min(D.size, a + max_bases)
    dD = np.diff(D[a:b].astype(np.int64), prepend=0)
    r = np.maximum(dD, 0).astype(np.float64); f = np.maximum(-dD, 0).astype(np.float64)
    K = L0 + 61
    nfft = 1 << int(np.ceil(np.log2(r.size + K)))
    x = np.fft.irfft(np.conj(np.fft.rfft(r, nfft)) * np.fft.rfft(f, nfft), nfft)[:K]
    base = float(np.median(x[L0 + 20:L0 + 61]))
    return {int(k): float(x[k] / base - 1) for k in range(max(L0 + lo, 1), L0 + hi + 1)}


def span_range(D: np.ndarray, L0: int, rel=0.25, **kw):
    """[Lmin, Lmax]: the smallest and largest lag near L0 whose spectrum excess is >= rel x the largest."""
    s = span_spectrum(D, L0, **kw)
    if not s:
        return L0, L0, s
    top = max(s.values())
    keep = [k for k, v in s.items() if v >= rel * top]
    return min(keep), max(keep), s


KNEE_SCAN = (-15, 30)      # decoder spans tried: L0 - 15 .. L0 + 30 (L0 = the metadata read length)
KNEE_DELTA = 0.005         # a step L -> L + 1 is a knee step when it removes at least 0.5% of the decoded reads


def knee_L(D: np.ndarray, L0: int, scan=KNEE_SCAN, delta=KNEE_DELTA):
    """Decoder span L by the read-count knee (FRESH2.md section 3; METHODS.md section 3, step 3).
    Decoded with span L, a read of span s > L is counted twice (the decoder opens a new read where the coverage
    stays up after l + L); a read of span s <= L is counted once (the cancel step ends it early). So the decoded
    read count r(L) falls by about the number of reads of span L + 1 at each step L -> L + 1, and above the
    longest common span it is flat (it falls by under 0.25% per step on the spent pairs, from reads lost when a
    start and an end fall on one base). L = 1 + the largest L whose step removes at least delta x r(L); with no
    such step, the smallest L of the scan. Returns L, the curve {L: r(L)}, and a flag when the knee is at the
    scan's upper end (a longer span may exist)."""
    Ls = list(range(max(20, L0 + scan[0]), L0 + scan[1] + 2))
    D = D.astype(np.int32)
    r = {L: int(_decode(D, L)[0].sum()) for L in Ls}
    big = [L for L in Ls[:-1] if r[L] - r[L + 1] >= delta * max(r[L], 1)]
    L = max(big) + 1 if big else Ls[0]
    return L, r, bool(big) and L == Ls[-1]


def best_L(D: np.ndarray, L0: int, span=range(-3, 4), max_bases=20_000_000):
    """Pick the span L near L0 whose decoding rebuilds D best on the first max_bases nonzero region."""
    nz = np.flatnonzero(D)
    if nz.size == 0:
        return L0, {}
    a = int(nz[0]); b = min(D.size, a + max_bases)
    sub = D[a:b]
    out = {}
    for k in span:
        L = L0 + k
        if L < 10:
            continue
        out[L] = decode(sub, L)[1]["share_bases_rebuilt_equal"]
    return max(out, key=out.get), out


# ----------------------------------------------------------------------------- 4: extend
def pile_boxes(n, off, width, G, weights=None):
    """Pileup of boxes [x+off, x+off+width) weighted by n[x] (counts per position), length G."""
    w = n if weights is None else weights
    pos = np.flatnonzero(w)
    a = np.clip(pos + off, 0, G); b = np.clip(pos + off + width, 0, G)
    v = w[pos].astype(np.float64)
    d = np.bincount(a, v, minlength=G + 1) - np.bincount(b, v, minlength=G + 1)
    x = np.cumsum(d)[:G]
    return x if w.dtype.kind == "f" else np.rint(x).astype(np.int64)


def pile_centres(starts, width, G, weights=None):
    """Pileup of boxes [s, s+width) sampled at the bin centres 25i+12 only, without a per-base array.
    value(q) = weight of boxes with s <= q minus weight of boxes with s + width <= q."""
    nb = G // RES
    q = np.arange(nb, dtype=np.int64) * RES + OFF
    o = np.argsort(starts, kind="stable")
    s = np.asarray(starts)[o]
    w = np.ones(s.size) if weights is None else np.asarray(weights, np.float64)[o]
    cw = np.concatenate([[0.0], np.cumsum(w)])
    # clipping at 0 (MACS2 clips the start) does not change which centres a box covers
    return cw[np.searchsorted(s, q, "right")] - cw[np.searchsorted(s + width, q, "right")]


def bins(x: np.ndarray) -> np.ndarray:
    """Sample a per-base array at the bin centres 25i+12 (the last partial bin is dropped)."""
    nb = x.size // RES
    return x[OFF:nb * RES:RES][:nb]


def plus_minus_boxes(L, d, mode):
    """(offset, width) of the box for a + read and for a - read, relative to the leftmost base l.
    chip: MACS2 shift 0 extsize d:  + [l, l+d);  - [l+L-d, l+L)
    cut : shift -75 extsize 150 around the 5' cut; ATAC adds the Tn5 shift.
          + 5' at l (+4): [l+4-75, l+4+75);  - pos = end = l+L (-5): [l+L-5-75, l+L-5+75)"""
    if mode == "chip":
        return (0, d), (L - d, d)
    if mode == "atac":
        return (TN5[0] - WIN // 2, WIN), (L + TN5[1] - WIN // 2, WIN)
    if mode == "dnase":
        return (-WIN // 2, WIN), (L - WIN // 2, WIN)
    raise ValueError(mode)


def local_plus_share(n, pos, L, d, smooth=51, prior=0.0, counts=False):
    """P(+) for the reads at positions pos: the read count in a smooth-bp window at pos + (d - L), over that
    count plus the count at pos - (d - L). The opposite-strand reads of a plus read's fragments sit at
    l + d - L; those of a minus read's fragments sit at l - (d - L)."""
    g = max(d - L, 1)
    G = n.size
    cs = np.concatenate([[0.0], np.cumsum(n, dtype=np.float64)])
    h = smooth // 2
    win = lambda c: cs[np.clip(c + h + 1, 0, G)] - cs[np.clip(c - h, 0, G)]  # noqa: E731
    right = win(pos + g); left = win(pos - g)
    if counts:                  # the strand evidence itself: reads in both windows (MATEFIX.md, sparse gate)
        return right + left
    if prior:                   # pseudo-count: prior x the chromosome's mean read count per window
        a = prior * cs[-1] / G * smooth
        return (right + a) / (right + left + 2 * a)
    s = right + left
    return np.where(s > 0, right / np.where(s > 0, s, 1), 0.5)


def extend_bins(n: np.ndarray, L: int, d: int, mode: str, variant: str, seed: int = 0,
                frag_for_local: int | None = None):
    """25 bp bins (int32, float32 for 'half') of the extended pileup of one chromosome from leftmost
    positions n (counts per base)."""
    G = n.size
    pos = np.flatnonzero(n)
    cnt = n[pos].astype(np.float64)
    (op, wp), (om, wm) = plus_minus_boxes(L, d, mode)
    if variant == "center":
        w = d if mode == "chip" else WIN
        return np.rint(pile_centres(pos + int(round(L / 2 - w / 2)), w, G, cnt)).astype(np.int32)
    if variant == "half":
        return (0.5 * (pile_centres(pos + op, wp, G, cnt) + pile_centres(pos + om, wm, G, cnt))).astype(np.float32)
    rng = np.random.default_rng(seed)
    if variant == "random":
        p = np.full(pos.size, 0.5)
    elif variant == "local":
        p = local_plus_share(n, pos, L, frag_for_local or d)
    elif variant.startswith("localp"):          # localp1, localp4: local with a prior of 1 or 4 x mean density
        p = local_plus_share(n, pos, L, frag_for_local or d, prior=float(variant[6:]))
    else:
        raise ValueError(variant)
    k = rng.binomial(n[pos], p).astype(np.float64)
    x = pile_centres(pos + op, wp, G, k) + pile_centres(pos + om, wm, G, cnt - k)
    return np.rint(x).astype(np.int32)


MATE_RULES = ("fifo", "near")
MATE_DEFAULT = dict(rule="fifo", lo_f=0.75, hi_f=1.5, gate=2, sparse_k=2)   # chosen by measurement, MATEFIX.md section 3


@njit(cache=True)
def _mate_pair(pos, cnt, lo, hi, target, rule, pp, gate, elig):
    """Pair decoded reads of paired-end data into fragments (MATEFIX.md section 3). pos: sorted positions with
    cnt > 0 reads. Sweep left to right; a read at x pairs with an open (unpaired) read at y when lo <= x - y <= hi
    (x - y = fragment length - L). rule 0 (fifo): the oldest open read first; rule 1 (near): the open read whose
    x - y is closest to target first. The left read of a pair becomes a plus read, the right read a minus read.
    gate 1 (sign): a pair forms only when it agrees with the local strand evidence pp (localp1 P(+) per position),
    i.e. pp[y] >= 0.5 >= pp[x]. gate 2 (sparse): only reads with elig[.] true take part (sparse strand evidence).
    Returns per position: plus reads (kp), minus reads (km), unpaired reads (rem)."""
    m = pos.size
    kp = np.zeros(m, np.int64)
    km = np.zeros(m, np.int64)
    rem = cnt.astype(np.int64).copy()
    head = 0
    for j in range(m):
        x = pos[j]
        while head < j and (x - pos[head] > hi or rem[head] == 0):
            head += 1
        c = rem[j]
        if (gate == 1 and pp[j] > 0.5) or (gate == 2 and not elig[j]):
            rem[j] = c
            continue
        if rule == 0:
            i = head
            while c > 0 and i < j and x - pos[i] >= lo:
                if rem[i] > 0 and (gate == 0 or (gate == 1 and pp[i] >= 0.5) or (gate == 2 and elig[i])):
                    t = rem[i] if rem[i] < c else c
                    rem[i] -= t; kp[i] += t; km[j] += t; c -= t
                i += 1
        else:
            while c > 0:
                best = -1
                bd = 1 << 40
                i = head
                while i < j and x - pos[i] >= lo:
                    if rem[i] > 0 and x - pos[i] <= hi and (gate == 0 or (gate == 1 and pp[i] >= 0.5) or (gate == 2 and elig[i])):
                        dd = abs(x - pos[i] - target)
                        if dd < bd:
                            bd = dd; best = i
                    i += 1
                if best < 0:
                    break
                t = rem[best] if rem[best] < c else c
                rem[best] -= t; kp[best] += t; km[j] += t; c -= t
        rem[j] = c
    return kp, km, rem


def mate_window(L, d, lo_f, hi_f):
    """Allowed x - y of a mate pair, from fragment lengths lo_f x d .. hi_f x d, never below L + 1 - L = 1."""
    return max(int(round(lo_f * d)) - L, 1), max(int(round(hi_f * d)) - L, 1)


def extend_bins_pe(n: np.ndarray, L: int, d: int, seed: int = 0, rule: str = "fifo", lo_f: float = 0.5,
                   hi_f: float = 2.0, prior: float = 1.0, gate: int = 0, sparse_k: int = 1, stats: dict | None = None):
    """Mate-aware ChIP-seq extension for paired-end data (MATEFIX.md section 3). The decoded reads are paired
    into fragments (_mate_pair); a paired read takes the strand its place in the pair gives (left = plus, right =
    minus); an unpaired read gets the strand of variant localp<prior> by a binomial draw, as in extend_bins. With
    gate 1, a pair forms only when its strands agree with the localp<prior> evidence (left P(+) >= 0.5 >= right P(+)).
    With gate 2, only reads with sparse strand evidence pair: at most sparse_k reads in the two 51 bp windows at
    l + (d - L) and l - (d - L) together (the windows of local_plus_share). Boxes
    and pileup as in extend_bins (plus [l, l + d), minus [l + L - d, l + L))."""
    G = n.size
    pos = np.flatnonzero(n)
    cnt = n[pos].astype(np.int64)
    lo, hi = mate_window(L, d, lo_f, hi_f)
    p = local_plus_share(n, pos, L, d, prior=prior)
    elig = (local_plus_share(n, pos, L, d, prior=0.0, counts=True) <= sparse_k) if gate == 2 else np.ones(pos.size, np.bool_)
    kp, km, rem = _mate_pair(pos.astype(np.int64), cnt, lo, hi, (d - L), MATE_RULES.index(rule), p, int(gate), elig)
    rng = np.random.default_rng(seed)
    ku = rng.binomial(rem, p)
    plus = (kp + ku).astype(np.float64)
    (op, wp), (om, wm) = plus_minus_boxes(L, d, "chip")
    x = pile_centres(pos + op, wp, G, plus) + pile_centres(pos + om, wm, G, cnt - plus)
    if stats is not None:
        stats.update(reads=int(cnt.sum()), paired_reads=int(2 * kp.sum()), unpaired_reads=int(rem.sum()),
                     mate_window=[lo, hi], rule=rule, gate=int(gate), sparse_k=sparse_k)
        stats["_kp"], stats["_km"], stats["_pos"], stats["_plus"] = kp, km, pos, plus
    return np.rint(x).astype(np.int32)


def convert_chrom(D, L, d, mode, variants=VARIANTS, seed=0, decode_L=None):
    """D (integer coverage per base) -> {variant: 25 bp bins}, decoder stats."""
    n, st = decode(D, decode_L or L)
    out = {}
    for i, v in enumerate(variants):
        out[v] = extend_bins(n, decode_L or L, d, mode, v, seed=seed + i)
    return out, st


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bigwig"); ap.add_argument("out_npz")
    ap.add_argument("--mode", choices=("chip", "atac", "dnase"), required=True)
    ap.add_argument("--L", type=int, required=True, help="read length (aligned span)")
    ap.add_argument("--d", type=int, default=150, help="fragment length for chip mode")
    ap.add_argument("--variant", default=None, choices=VARIANTS,
                    help="default: localp1 for chip, random for atac and dnase (METHODS.md section 3)")
    ap.add_argument("--chroms", default=",".join(CHROMS_ALL))
    ap.add_argument("--fit-L", action="store_true", help="choose L in L-3..L+3 by the rebuild check (before 2026-12-18)")
    ap.add_argument("--knee-L", action="store_true", help="choose the decoder span by the read-count knee on the "
                    "last chromosome (knee_L; METHODS.md section 3, step 3, from 2026-12-18)")
    a = ap.parse_args()
    if a.variant is None:
        a.variant = "localp1" if a.mode == "chip" else "random"
    import pyBigWig
    t0 = time.time()
    bw = pyBigWig.open(a.bigwig)
    chroms = [c for c in a.chroms.split(",") if c in bw.chroms()]
    mn = min_nonzero(bw, chroms[-1:])
    N = 1e6 / mn
    res, meta = {}, dict(N=N, min_nonzero=mn, chroms={})
    L = a.L
    if a.knee_L:
        D, _ = denormalize(bw_chrom(bw, chroms[-1]), N)
        L, curve, at_end = knee_L(D, a.L); meta["L_knee"] = dict(chosen=L, at_scan_end=at_end, curve=curve)
        del D
    for c in chroms:
        D, share = denormalize(bw_chrom(bw, c), N)
        if a.fit_L and c == chroms[0]:
            L, tried = best_L(D, a.L); meta["L_fit"] = dict(chosen=L, tried=tried)
        o, st = convert_chrom(D, L, a.d, a.mode, (a.variant,))
        res[c] = o[a.variant]
        meta["chroms"][c] = dict(integer_share=share, **st)
    np.savez_compressed(a.out_npz, **res)
    meta["seconds"] = time.time() - t0
    json.dump(meta, open(a.out_npz + ".json", "w"), indent=1)
    print(json.dumps({k: v for k, v in meta.items() if k != "chroms"}))


if __name__ == "__main__":
    main()
