"""B2 check: what can be recovered from an unstranded, unextended per-base coverage track
(ChIP-Atlas bigWig x N/1e6) toward (c) read starts and (d) the MACS2 extended pileup."""
import numpy as np, json, sys
G = 4_000_000; RES = 25

def make_fragments(rng, depth=1.0, mark="narrow"):
    """fragment centres: background + point-source peaks + broad domains. returns centres, lengths, strata map"""
    nbg = int(0.01 * G * depth)                       # 0.01 reads/bp ~ 30 M reads on 3 Gb
    c = [rng.integers(0, G, nbg)]
    strat = np.zeros(G, np.int8)                      # 0 bg, 1 narrow peak, 2 broad
    pk = np.arange(20_000, G // 2, 20_000)
    ks = np.random.default_rng(123).integers(20, 200, pk.size)   # peak strengths fixed across replicates
    sd = {'narrow': 25, 'wide': 60, 'histone': 300}[mark]
    for p, k0 in zip(pk, ks):
        k = int(k0 * depth * (4 if mark == 'histone' else 1))
        c.append(np.rint(rng.normal(p, sd, k)).astype(int))
        strat[p - (900 if mark == 'histone' else 300):p + (900 if mark == 'histone' else 300)] = 1
    for s in range(G // 2 + 50_000, G - 50_000, 100_000):   # broad 20 kb domains at 4x background
        k = int(0.03 * 20_000 * depth)
        c.append(rng.integers(s, s + 20_000, k)); strat[s:s + 20_000] = 2
    c = np.concatenate(c)
    ell = np.clip(np.rint(rng.normal(200, 30, c.size)), 60, 500).astype(int)
    return c, ell, strat

def reads_se(rng, c, ell, L, frac_var=0.0):
    """one read per fragment, random strand. returns left, span, strand(+1/-1), five_prime"""
    s = c - ell // 2; e = s + ell
    plus = rng.random(c.size) < 0.5
    span = np.full(c.size, L)
    if frac_var:                                      # trimmed reads (shorter) and deletions (longer span)
        v = rng.random(c.size) < frac_var
        span = np.where(v, L + rng.choice([-15, -8, -3, -1, 1, 2], c.size), span)
    left = np.where(plus, s, e - span)
    five = np.where(plus, s, e - 1)
    return left, span, np.where(plus, 1, -1), five

def reads_pe(rng, c, ell, L):
    s = c - ell // 2; e = s + ell
    Lm = np.minimum(L, ell)
    left = np.concatenate([s, e - Lm]); span = np.concatenate([Lm, Lm])
    strand = np.concatenate([np.ones(c.size, int), -np.ones(c.size, int)])
    five = np.concatenate([s, e - 1])
    return left, span, strand, five

def pile(starts, lens):
    """per-base coverage of intervals [start, start+len)"""
    d = np.zeros(G + 2, np.int64)
    a = np.clip(starts, 0, G); b = np.clip(starts + lens, 0, G)
    np.add.at(d, a, 1); np.add.at(d, b, -1)
    return np.cumsum(d)[:G]

def macs_ext(five, strand, d, shift=0):
    """MACS2 -f BED --shift S --extsize d: + [p+S, p+S+d), - (p-S-d, p-S] with p the 5' base"""
    st = np.where(strand > 0, five + shift, five + 1 - shift - d)
    return pile(st, np.full(five.size, d))

def at_centres(x): return x[12::RES][: G // RES]
def overlap_bins(left, span):
    o = np.zeros(G // RES + 2, np.int64)
    a = np.clip(left // RES, 0, G // RES); b = np.clip((left + span - 1) // RES, 0, G // RES)
    np.add.at(o, a, 1); np.add.at(o, b + 1, -1)
    return np.cumsum(o)[: G // RES]

def recover_naive(D, L):
    dD = np.diff(D, prepend=0); n = np.zeros(G, np.int64)
    for off in range(L):                              # n(x) = dD(x) + n(x-L): cumsum along each residue class
        n[off::L] = np.cumsum(dD[off::L])
    return n

def recover_greedy(D, L):
    """left-to-right decoder that tolerates a few non-L spans: unscheduled ends cancel the nearest pending end"""
    dD = np.diff(D, prepend=0); n = np.zeros(G, np.int64); sched = {}
    nz = np.nonzero(dD)[0]
    import heapq, bisect
    pend = []                                         # sorted list of pending scheduled end positions
    xs = sorted(set(nz.tolist()))
    i = 0; hp = []                                    # event positions = dD nonzero or scheduled ends
    for x in xs: heapq.heappush(hp, x)
    seen = set()
    while hp:
        x = heapq.heappop(hp)
        if x in seen: continue
        seen.add(x)
        k = bisect.bisect_right(pend, x); s_here = 0
        while pend and pend[0] <= x:
            if pend[0] == x: s_here += 1
            pend.pop(0)
        v = (dD[x] if x < G else 0) + s_here
        if v > 0:
            n[x] = v
            for _ in range(v): bisect.insort(pend, x + L)
            if x + L < G: heapq.heappush(hp, x + L)
        elif v < 0:
            for _ in range(-v):
                if pend: pend.pop(0)                  # an L-read that ended early: cancel nearest pending end
    return n

def stats(est, tru, strat_b):
    out = {}
    pk = np.arange(20_000, G // 2, 20_000) // RES
    out['summit_ratio_median'] = round(float(np.median([est[p-12:p+13].max() / max(tru[p-12:p+13].max(), 1) for p in pk])), 3)
    for name, m in (("all", slice(None)), ("background", strat_b == 0), ("narrow_peak", strat_b == 1), ("broad", strat_b == 2)):
        e = est[m].astype(float); t = tru[m].astype(float)
        out[name] = dict(mass_ratio=round(e.sum() / t.sum(), 4), pearson=round(float(np.corrcoef(e, t)[0, 1]), 4),
                         nmse=round(float(((e - t) ** 2).sum() / ((t - t.mean()) ** 2).sum()), 4),
                         mean_est=round(e.mean(), 3), mean_true=round(t.mean(), 3),
                         var_est=round(e.var(), 3), var_true=round(t.var(), 3),
                         frac_bins_equal=round(float((np.rint(e) == t).mean()), 4))
    return out

def run(tag, L, mode="se", depth=1.0, frac_var=0.0, mark="narrow", d=200, seed=0):
    rng = np.random.default_rng(seed)
    c, ell, strat = make_fragments(rng, depth, mark); sb = at_centres(strat)
    if mode == "se": left, span, strand, five = reads_se(rng, c, ell, L, frac_var)
    else: left, span, strand, five = reads_pe(rng, c, ell, L)
    N = left.size
    D = pile(left, span)                                  # (b) at bp = ChIP-Atlas bigWig * N / 1e6
    true_d = at_centres(macs_ext(five, strand, d))        # (d)
    # independent replicate of the same fragments' density: the noise floor
    rng2 = np.random.default_rng(seed + 1000)
    c2, ell2, _ = make_fragments(rng2, depth, mark)
    l2, sp2, st2, f2 = (reads_se(rng2, c2, ell2, L, frac_var) if mode == "se" else reads_pe(rng2, c2, ell2, L))
    rep_d = at_centres(macs_ext(f2, st2, d))
    res = dict(tag=tag, N=int(N), L=L, mode=mode, depth=depth, frac_var=frac_var)
    # starts recovery
    true_left = np.bincount(np.clip(left, 0, G - 1), minlength=G)
    nv = recover_naive(D, L); gr = recover_greedy(D, L); ps = np.maximum(np.diff(D, prepend=0), 0)
    for nm, r in (("naive_recursion", nv), ("positive_steps", ps), ("greedy", gr)):
        res["leftmost_" + nm] = dict(frac_bp_wrong=float((r != true_left).mean()), abs_err_per_read=float(np.abs(r - true_left).sum() / N),
                                     total_ratio=float(r.sum() / N), min=int(r.min()))
    # 5' start per 25 bp bin, strand-summed: truth vs "treat leftmost as the 5' end" vs "read centre"
    tb = np.bincount(np.clip(five, 0, G - 1) // RES, minlength=G // RES)[: G // RES]
    lb = np.add.reduceat(gr, np.arange(0, G, RES))[: G // RES]
    res["starts25_from_leftmost"] = stats(lb, tb, sb)
    # (d) estimators
    res["A_cov_times_d_over_L"] = stats(at_centres(D) * d / L, true_d, sb)
    pos = np.repeat(np.arange(G), np.clip(gr, 0, None))
    sym = at_centres(pile(pos + L // 2 - d // 2, np.full(pos.size, d)))
    res["B_symmetric_box_d_from_recovered_leftmost"] = stats(sym, true_d, sb)
    w = d - L + 1; k = np.ones(w) * d / (L * w)
    cv = np.convolve(D.astype(float), k, mode="same")
    res["C_cov_boxsmooth_(d-L+1)_over_L"] = stats(at_centres(cv), true_d, sb)
    res["Z_floor_independent_replicate_true_d"] = stats(rep_d, true_d, sb)
    res["overlap_vs_true_d"] = stats(overlap_bins(left, span) * d / (L + 24), true_d, sb)
    # d - L from the autocorrelation of unstranded leftmost positions (peaks only region)
    x = gr[: G // 2].astype(float); x -= x.mean()
    f = np.fft.rfft(x, 1 << 22); ac = np.fft.irfft(f * np.conj(f))[:600]
    sm = np.convolve(ac, np.ones(21) / 21, mode="same")
    res["autocorr_lag_argmax_40_500"] = int(40 + np.argmax(sm[40:500])); res["true_mean_ell_minus_L"] = float(ell.mean() - L)
    return res

if __name__ == "__main__":
    out = []
    out.append(run("SE50 const L, narrow", 50))
    out.append(run("SE50 3% non-L spans, narrow", 50, frac_var=0.03))
    out.append(run("SE50 const L, narrow, 20x depth (bias, little shot noise)", 50, depth=20.0))
    out.append(run("SE50 const L, wide peaks sd60", 50, mark="wide"))
    out.append(run("SE50 const L, histone-like peaks sd300", 50, mark="histone"))
    out.append(run("SE36 const L, narrow", 36))
    out.append(run("SE100 const L, narrow", 100))
    out.append(run("PE2x100 mates counted separately, narrow", 100, mode="pe", depth=0.5))
    out.append(run("PE2x150 mates overlap, narrow", 150, mode="pe", depth=0.5))
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    for r in out:
        print("\n##", r["tag"], "N", r["N"])
        for k in ("leftmost_naive_recursion", "leftmost_positive_steps", "leftmost_greedy"): print(" ", k, {a: round(b, 5) for a, b in r[k].items()})
        print("  autocorr lag", r["autocorr_lag_argmax_40_500"], "true ell-L", round(r["true_mean_ell_minus_L"], 1))
        for k in ("A_cov_times_d_over_L", "B_symmetric_box_d_from_recovered_leftmost", "C_cov_boxsmooth_(d-L+1)_over_L", "Z_floor_independent_replicate_true_d", "overlap_vs_true_d", "starts25_from_leftmost"):
            print("  " + k)
            print("     summit ratio", r[k]["summit_ratio_median"])
            for s in ("all", "background", "narrow_peak", "broad"):
                v = r[k][s]; print(f"     {s:12s} mass {v['mass_ratio']:.3f} r {v['pearson']:.3f} nMSE {v['nmse']:.3f} mean {v['mean_est']:.2f}/{v['mean_true']:.2f} var {v['var_est']:.2f}/{v['var_true']:.2f} eq {v['frac_bins_equal']:.3f}")
