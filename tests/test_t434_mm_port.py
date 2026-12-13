# (Ported for t434-C1 from Max's sprint 27 scripts/lib/mmlib/test_mmlib.py and sprint 24 scripts/mm/test_mm.py;
# source commit in tools/t434/mm/COPIED_FROM.txt.) Check bodies are copied verbatim; only the imports, the pytest
# wrappers and the cuts named below differ.
"""Unit checks of the copied measurement-model library (tools/t434/mm, tools/t434/mmlib). numpy and scipy only.

Ported: every check of sprint 27 test_mmlib.py except test_formula (it imports sprint 19's own scorer code, which is
not in this repo), and the numpy-only checks of sprint 24 test_mm.py: test_parity without its torch-vs-numpy block,
test_calibration, test_params without its torch batch-tensor check, and test_gate. Not ported (torch or mm.head):
test_gradients, test_formulas, test_synthetic, test_loss. Each check runs on a fresh generator with the source seed
(24 for mmlib, 20261201 for mm), so the draws differ from the sources' single shared generator.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from tools.t434.mm import calibrate as CB  # noqa: E402
from tools.t434.mm import params as P  # noqa: E402
from tools.t434.mm import render as R  # noqa: E402
from tools.t434.mm._mmlib import F, M  # noqa: E402
from tools.t434.mmlib import score as S  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = []


def check(name, ok, detail=""):
    RES.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}", flush=True)


def _run(fn, *args):
    RES.clear()
    fn(*args)
    failed = [(n, d) for n, ok, d in RES if not ok]
    assert RES, "no check ran"
    assert not failed, failed

# ---------------------------------------------------------------------------------------------------- sprint 27 mmlib/test_mmlib.py

def _mmlib_test_level(rng):
    """Is the p-value renderer's level unbiased? Reads are simulated from a known, smooth core (constant over a long
    region) at depth T; MACS2's plug-in formula is applied to each realization and averaged; the renderer's expectation
    must equal that average. Two realizations: (i) the renderer's own model (overlap counts of 25 bp bins, summed over
    the pileup window: the plug-in of the observed window pileup), (ii) MACS2's real pileup (each read extended to its
    fragment in its own direction, -log10 p per base, averaged over the 25 bp bin, then asinh, as ENCODE's binned
    tracks). (Added 2026-12-01 after line grid reported the expectation about 0.1 above the truth's level.)"""
    T, L, d = 2.0e7, 36, 200
    lam, sc = F.flat_lambda(T, d, None)
    w = F.window(L, d); nd = w["nd"]; c_ = d / (nd * (L + 24.0)) * sc
    nbins = 6000; nbp = nbins * 25
    for v in (0.5, 1.0, 3.0, 10.0):
        rate = v * T / F.G_HS                                 # read starts per base (both strands)
        st = rng.poisson(rate, nbp + 2 * d)
        pos = np.repeat(np.arange(len(st)), st) - d          # starts, shifted so the region begins at 0
        strand = rng.random(len(pos)) < 0.5
        # (i) overlap counts per 25 bp bin and the window plug-in
        y = np.zeros(nbins + 20, np.int64)
        b0 = np.floor(pos / 25).astype(int); b1 = np.floor((pos + L - 1) / 25).astype(int)
        for off in range(0, int((L + 24) // 25) + 2):
            bb = b0 + off; ok = (bb <= b1) & (bb >= 0) & (bb < len(y))
            np.add.at(y, bb[ok], 1)
        y = y[:nbins].astype(np.float64)
        S = F.box(y, nd)
        p_i = np.arcsinh(F.mlog10_sf(F.trunc_eff(S * c_, T), lam))[200:-200]
        # (ii) fragment pileup per base: + strand [s, s + d), - strand read [s, s + L) has fragment [s + L - d, s + L)
        fs = np.where(strand, pos, pos + L - d)
        cov = np.zeros(nbp + 1, np.int64)
        lo_, hi_ = np.clip(fs, 0, nbp), np.clip(fs + d, 0, nbp)
        np.add.at(cov, lo_, 1); np.add.at(cov, hi_, -1)
        pile = np.cumsum(cov)[:nbp]
        mp = F.mlog10_sf(pile.astype(np.float64), lam).reshape(nbins, 25).mean(1)
        p_ii = np.arcsinh(mp)[200:-200]
        e = F.render_point(np.full(10, v), "pval", T, L, d)[0]
        se = max(p_i.std(), p_ii.std()) / np.sqrt(len(p_i) / 8)
        check(f"p-value renderer level at core {v}: expectation = mean of plug-in realizations",
              abs(e - p_i.mean()) < max(0.01, 3 * se) and abs(e - p_ii.mean()) < max(0.02, 3 * se),
              f"expectation {e:.4f}; plug-in, window model {p_i.mean():.4f}; plug-in, fragment pileup {p_ii.mean():.4f}")

def _mmlib_test_trunc(rng):
    """MACS2's per-million round trip and integer truncation (added 2026-12-01; line starts' finding, notes/starts.md
    2026-11-30 22:57; its emulation scripts/starts/pileup_truth.py)."""
    for T in (30e6, 60e6, 50e6, 20503307.0):
        k = np.arange(0, 3001, dtype=np.float64)
        sval = np.float32(T / 1e6)
        ref = np.floor(np.round(k / float(sval), 5).astype(np.float32) * sval + np.float32(0.0)).astype(np.float64)
        check(f"macs2_pileup equals line starts' expression bit for bit (T {T:.8g})", np.array_equal(F.macs2_pileup(k, 1.0, T / 1e6), ref))
    lost = {T: [int(k) for k in range(1, 11) if F.macs2_pileup(np.array([k]), 1.0, T / 1e6)[0] < k] for T in (30e6, 60e6, 50e6)}
    check("truncation pattern: T = 30 M loses k = 1, 4, 7, 10; 60 M: 2, 5, 8; 50 M: none",
          lost[30e6] == [1, 4, 7, 10] and lost[60e6] == [2, 5, 8] and lost[50e6] == [], f"{lost}")
    # the table's expectation equals a Monte Carlo of the truncated plug-in under a Poisson pileup per base
    T, L, d = 30e6, 36, 200
    lam, sc = F.flat_lambda(T, d, None)
    w = F.window(L, d); mu_per_er = w["Ek"] * d / (w["nd"] * (L + 24.0))
    tb = F.sampling_table("pval", L, T, d, sc, lam, lam, nl=2, trunc="macs2")
    lam_e = F.macs2_roundtrip(np.array([lam]), T / 1e6).astype(np.float64)[0]
    for mu in (0.5, 2.0, 6.0, 25.0):
        kk = rng.poisson(mu, 400000).astype(np.float64)
        mc = np.arcsinh(F.mlog10_sf(F.macs2_pileup(kk, 1.0, T / 1e6), lam_e)).mean()
        e = F.table_eval(tb, np.array([mu / mu_per_er]), np.array([lam]))[0]
        check(f"truncated expectation = Monte Carlo at pileup mean {mu}", abs(e - mc) < 0.005, f"{e:.4f} vs {mc:.4f}")
    # reproduction of a real ENCODE-pipeline track (test-bed library C19M22, line starts' truth file; laptop copy in
    # output/calib/raw/testbed/, fetched by run.sh): on bins whose 1 bp pileup and lambda are constant (bin means equal to
    # an integer and to the genome background), the truncated plug-in must equal the real track's p-value
    fn = os.path.join(HERE, "..", "..", "output", "calib", "raw", "testbed", "C19M22.npz")
    if not os.path.exists(fn):
        print("[SKIP] test-bed reproduction: output/calib/raw/testbed/C19M22.npz not present", flush=True)
        return
    z = np.load(fn)
    pile, lamb, pr = z["pile"].astype(np.float64), z["lam"].astype(np.float64), z["p_real"].astype(np.float64)
    T, lam_bg = float(z["T"]), float(z["lam_bg"])
    sel = (np.abs(pile - np.round(pile)) < 1e-4) & (np.abs(lamb - lam_bg) < 1e-6) & np.isfinite(pr)
    k = np.round(pile[sel]); y = np.arcsinh(pr[sel])
    sval = T / 1e6        # the test bed's control is deeper than its treatment, so m = T
    pt = np.arcsinh(F.mlog10_sf(F.macs2_pileup(k, 1.0, sval), F.macs2_roundtrip(np.full(len(k), lam_bg), sval).astype(np.float64)))
    praw = np.arcsinh(F.mlog10_sf(k, np.full(len(k), lam_bg)))
    check(f"test-bed C19M22 reproduced with the truncation ({sel.sum()} bins with constant pileup and lambda)",
          S.r2(pt, y) > 0.9995 and S.r2(praw, y) < 0.99, f"R2 truncated {S.r2(pt, y):.5f}, untruncated {S.r2(praw, y):.4f}")

def _mmlib_test_ceil1(rng):
    """The corrected integer step, trunc "macs2_ceil1" (added 2026-12-01 by line h2h at the lead's request; line deep's
    finding, notes/deep.md 06:25 and 06:41; its data output/deep/lattice.tsv and output/deep/step_check.tsv)."""
    import csv
    for T in (30e6, 60e6, 50e6, 20503307.0):
        k = np.arange(0, 3001, dtype=np.float64)
        sval = T / 1e6
        x = np.round(k / float(np.float32(sval)), 5).astype(np.float32).astype(np.float64)
        ref = np.where(x * sval > 0, np.ceil(x * sval) - 1.0, 0.0)                # scripts/deep/rescore.py pileup_rule "ceil1"
        check(f"macs2_pileup_ceil1 equals line deep's expression bit for bit (T {T:.8g})", np.array_equal(F.macs2_pileup_ceil1(k, 1.0, sval), ref))

    def absent(fn, sval, jmax):
        lv = set(fn(np.arange(0, jmax + 12, dtype=np.float64), 1.0, sval).astype(int).tolist())
        return [j for j in range(jmax + 1) if j not in lv]
    a60c, a60m = absent(F.macs2_pileup_ceil1, 60.0, 45), absent(F.macs2_pileup, 60.0, 45)
    check("60 M tags: macs2_ceil1 removes levels 2 5 8 11 15 17 21 23 27 30 32 35 39 42 45 (line deep's 2019 lattices)",
          a60c == [2, 5, 8, 11, 15, 17, 21, 23, 27, 30, 32, 35, 39, 42, 45], f"{a60c}")
    check("60 M tags: macs2 (line starts' rule) removes 14 and 20 instead of 15 and 21", a60m[:7] == [2, 5, 8, 11, 14, 17, 20], f"{a60m[:10]}")
    a30c, a30m = absent(F.macs2_pileup_ceil1, 30.0, 23), absent(F.macs2_pileup, 30.0, 23)
    check("30 M tags: both rules remove levels 1 4 7 10 13 16 19 22", a30c == a30m == [1, 4, 7, 10, 13, 16, 19, 22], f"{a30c} {a30m}")
    kk = np.arange(0, 40, dtype=np.float64)
    src = lambda fn, j: [int(v) for v in kk[fn(kk, 1.0, 30.0) == j]]
    got = {r: [src(fn, j) for j in (14, 15, 20, 21)] for r, fn in (("ceil1", F.macs2_pileup_ceil1), ("macs2", F.macs2_pileup))}
    check("30 M tags: pileups behind levels 14, 15, 20, 21 (ceil1 {14,15}, {16}, {20,21}, {22}; macs2 {14}, {15,16}, {20}, {21,22})",
          got["ceil1"] == [[14, 15], [16], [20, 21], [22]] and got["macs2"] == [[14], [15, 16], [20], [21, 22]], f"{got}")
    out = os.path.join(HERE, "..", "..", "output", "deep")
    fl, fs = os.path.join(out, "lattice.tsv"), os.path.join(out, "step_check.tsv")
    if os.path.exists(fl):
        rows = [r for r in csv.DictReader((l for l in open(fl) if not l.startswith("#")), delimiter="\t") if r["rule"] == "ceil1"]
        ok_c = ok_m = n_hi = 0
        for r in rows:
            jh = int(r["j_hi"]); unt = set() if r["untested"] in ("", "-") else {int(v) for v in r["untested"].split()}
            obs = [] if r["absent_obs"] in ("", "-") else [int(v) for v in r["absent_obs"].split()]
            sv = float(r["sval"])
            pc = [j for j in absent(F.macs2_pileup_ceil1, sv, jh) if j not in unt]
            pm = [j for j in absent(F.macs2_pileup, sv, jh) if j not in unt]
            ok_c += pc == obs; ok_m += pm == obs; n_hi += jh >= 15
        check(f"deep's ChIP-seq lattices ({len(rows)} tracks at sval 60): macs2_ceil1 reproduces every absent-level pattern, macs2 none tested beyond 14",
              ok_c == len(rows) and ok_m == len(rows) - n_hi, f"ceil1 {ok_c}/{len(rows)}, macs2 {ok_m}/{len(rows)} ({n_hi} tested to level 15 or above)")
    else:
        print("[SKIP] deep's lattices: output/deep/lattice.tsv not present", flush=True)
    if os.path.exists(fs):
        rows = list(csv.DictReader((l for l in open(fs) if not l.startswith("#")), delimiter="\t"))
        ok = [float(r["M15"]) < float(r["M14"]) and float(r["M21"]) <= float(r["M20"]) for r in rows]
        check(f"test-bed level masses (deep's step check, {len(rows)} libraries at 30 M): M15 < M14 and M21 <= M20, the ceil1 pattern "
              "(levels 14 and 20 take two pileups under ceil1, one under macs2)", len(rows) == 6 and all(ok),
              "; ".join(f"{r['track']} {float(r['M15']):.0f}/{float(r['M14']):.0f}, {float(r['M21']):.0f}/{float(r['M20']):.0f}" for r in rows))
    else:
        print("[SKIP] deep's step check: output/deep/step_check.tsv not present", flush=True)
    fn = os.path.join(HERE, "..", "..", "output", "calib", "raw", "testbed", "C19M22.npz")
    if os.path.exists(fn):
        z = np.load(fn)
        pile, lamb, pr = z["pile"].astype(np.float64), z["lam"].astype(np.float64), z["p_real"].astype(np.float64)
        T, lam_bg = float(z["T"]), float(z["lam_bg"])
        sel = (np.abs(pile - np.round(pile)) < 1e-4) & (np.abs(lamb - lam_bg) < 1e-6) & np.isfinite(pr)
        k = np.round(pile[sel]); y = np.arcsinh(pr[sel]); sval = T / 1e6
        le = F.macs2_roundtrip(np.full(len(k), lam_bg), sval).astype(np.float64)
        pc = np.arcsinh(F.mlog10_sf(F.macs2_pileup_ceil1(k, 1.0, sval), le)); pm = np.arcsinh(F.mlog10_sf(F.macs2_pileup(k, 1.0, sval), le))
        dif = F.macs2_pileup_ceil1(k, 1.0, sval) != F.macs2_pileup(k, 1.0, sval)
        ec, em = np.abs(pc[dif] - y[dif]), np.abs(pm[dif] - y[dif])
        check(f"test-bed C19M22, the {dif.sum()} constant bins where the rules differ (pileups {sorted(set(k[dif].astype(int).tolist()))}): ceil1 closer to the real value in every bin",
              dif.sum() > 0 and np.all(ec < em) and S.r2(pc, y) >= S.r2(pm, y), f"mean |error| ceil1 {ec.mean():.4f}, macs2 {em.mean():.4f}; R2 all bins {S.r2(pc, y):.6f} vs {S.r2(pm, y):.6f}")
    T, L, d = 30e6, 36, 200
    lam, sc = F.flat_lambda(T, d, None)
    w = F.window(L, d); mu_per_er = w["Ek"] * d / (w["nd"] * (L + 24.0))
    tb = F.sampling_table("pval", L, T, d, sc, lam, lam, nl=2, trunc="macs2_ceil1")
    lam_e = F.macs2_roundtrip(np.array([lam]), T / 1e6).astype(np.float64)[0]
    for mu in (2.0, 18.0, 40.0):
        kk = rng.poisson(mu, 400000).astype(np.float64)
        mc = np.arcsinh(F.mlog10_sf(F.macs2_pileup_ceil1(kk, 1.0, T / 1e6), lam_e)).mean()
        e = F.table_eval(tb, np.array([mu / mu_per_er]), np.array([lam]))[0]
        check(f"macs2_ceil1 expectation = Monte Carlo at pileup mean {mu}", abs(e - mc) < 0.005, f"{e:.4f} vs {mc:.4f}")

def _mmlib_test_em(rng):
    grid = M.RATIO_GRID
    true_pi = np.zeros(len(grid)); true_pi[[8, 14, 20]] = [0.3, 0.5, 0.2]       # three ratios
    n = 400000
    v = rng.gamma(3.0, 1.0, n); c = 0.8
    j = rng.choice(len(grid), n, p=true_pi)
    y = rng.poisson(c * v * grid[j])
    st = M.suff_stats(y, v, c)
    check("suff_stats compresses and keeps the total", abs(st["n"].sum() - n) < 1e-9 and len(st["n"]) < n / 10, f"{len(st['n'])} entries")
    pi, info = M.em_fit(st["y"], st["lv"] * M.QSTEP + st["lc"], st["n"], grid, max_iter=5000)
    mean_true, mean_fit = (true_pi * grid).sum(), (pi * grid).sum()
    check("EM recovers the mixture mean", abs(mean_fit - mean_true) / mean_true < 0.01, f"{mean_fit:.4f} vs {mean_true:.4f}")
    cdf_t, cdf_f = np.cumsum(true_pi), np.cumsum(pi)
    mid = [11, 17]                       # grid points between the true atoms (8, 14, 20): the CDF there is identifiable
    check("EM recovers the mixing CDF between the atoms", np.abs(cdf_t[mid] - cdf_f[mid]).max() < 0.03,
          f"{cdf_f[mid].round(3)} vs {cdf_t[mid].round(3)}")
    # log-likelihood is non-decreasing in iterations
    lls = [M.em_fit(st["y"], st["lv"] * M.QSTEP + st["lc"], st["n"], grid, max_iter=k)[1]["loglik"] for k in (5, 50, 500)]
    check("EM log-likelihood non-decreasing", lls[0] <= lls[1] + 1e-6 and lls[1] <= lls[2] + 1e-6, f"{lls}")
    # stratified fit: strata where the true ratio differs
    v2 = rng.lognormal(0, 1.2, n)
    r_true = np.where(v2 > np.quantile(v2, 0.9), 0.5, 1.5)
    y2 = rng.poisson(c * v2 * r_true)
    st2 = M.suff_stats(y2, v2, c)
    edges = M.strata_edges(st2["lv"], st2["n"])
    G, inf = M.fit_strata(st2, edges)
    mm = M.mix_mean(G)
    k = M.assign(v2, edges)
    top = k == k.max(); low = k == 0
    check("stratified EM: mean ratio per stratum", abs(mm[k[top][0]] - 0.5) < 0.05 and abs(mm[k[low][0]] - 1.5) < 0.1,
          f"top {mm[k[top][0]]:.3f} (0.5), bottom {mm[k[low][0]]:.3f} (1.5); {len(edges) - 1} strata")
    # the local background factor ell: 1 on a uniform control, the enrichment inside a wide enriched control region,
    # and the EM with ell in its kernel recovers the ratio on the FE scale (without ell it absorbs E[ell])
    Lc, Cd = 36.0, 2.0e7
    nbc = 200000
    dens = np.ones(nbc); dens[80000:120000] = 3.0                  # control 3x enriched over 1 Mb
    ctl = rng.poisson(dens * F.counts_per_core(Cd, Lc)).astype(np.float64)
    ell = M.local_ratio(ctl, Lc, Cd, d=200.0)    # depth = the genome average (a 1 Mb region does not move it)
    check("local_ratio ~1 on a uniform control and ~3 inside an enriched region (max over noisy windows: a little above)",
          1.0 <= np.median(ell[20000:60000]) < 1.3 and 2.8 < np.median(ell[90000:110000]) < 3.8,
          f"median {np.median(ell[20000:60000]):.3f} and {np.median(ell[90000:110000]):.3f}")
    n3 = 300000
    v3 = rng.gamma(3.0, 1.0, n3); e3 = np.where(rng.random(n3) < 0.5, 1.0, 2.0); r3 = np.where(rng.random(n3) < 0.5, 0.7, 1.3)
    y3 = rng.poisson(c * e3 * v3 * r3)
    s_l = M.suff_stats(y3, v3, c, ell=e3); s_n = M.suff_stats(y3, v3, c)
    pl, _ = M.em_fit(s_l["y"], s_l["lv"] * M.QSTEP + s_l["lc"], s_l["n"], grid, max_iter=3000)
    pn, _ = M.em_fit(s_n["y"], s_n["lv"] * M.QSTEP + s_n["lc"], s_n["n"], grid, max_iter=3000)
    check("EM with ell recovers E[r] on the FE scale; without ell it absorbs E[ell]",
          abs((pl * grid).sum() - 1.0) < 0.02 and abs((pn * grid).sum() - 1.5) < 0.05,
          f"with ell {(pl * grid).sum():.3f} (1.0), without {(pn * grid).sum():.3f} (1.5)")
    # block statistics: overlap counts of simulated reads, summed over 8 bins / kappa ~ starts ~ Poisson(200 v T / G)
    L, T = 36.0, 3.0e7
    nbins = 400000
    starts = rng.poisson(2.0 * T / F.G_HS, size=nbins * 25).astype(np.int64)   # core 2 everywhere, starts per base
    pos = np.repeat(np.arange(nbins * 25), starts)
    # overlap counts per 25 bp bin: a read [s, s + L) adds 1 to every bin it overlaps
    b0 = pos // 25; b1 = (pos + int(L) - 1) // 25
    y = np.zeros(nbins + 4, np.int64)
    for off in range(0, int((L + 24) // 25) + 1):
        bb = b0 + off
        ok = bb <= b1
        np.add.at(y, bb[ok], 1)
    y = y[:nbins]
    check("overlap counts: mean = core T (L + 24) / G", abs(y.mean() / (2.0 * F.counts_per_core(T, L)) - 1) < 0.02,
          f"{y.mean():.4f} vs {2.0 * F.counts_per_core(T, L):.4f}")
    bs = M.block_stats(y, np.full(nbins, 2.0), np.ones(nbins, bool), L, T)
    Y = np.repeat(bs["y"], bs["n"].astype(int))
    lam_b = 200 * 2.0 * T / F.G_HS
    check("block starts: mean and variance near Poisson", abs(Y.mean() / lam_b - 1) < 0.03 and 0.85 < Y.var() / Y.mean() < 1.2,
          f"mean {Y.mean():.3f} (expected {lam_b:.3f}), var/mean {Y.var() / Y.mean():.3f}")

def _mmlib_test_render(rng):
    T, C, L, d = 3.0e7, 4.0e7, 36.0, 200.0
    n = 20000
    v = np.maximum(rng.gamma(1.5, 1.0, n), M.V_FLOOR)
    strata = (v > 2).astype(int)
    grid = M.RATIO_GRID
    G = np.zeros((2, len(grid)))
    j1 = int(np.argmin(np.abs(grid - 1.0)))
    G[0, j1] = 1.0                                                # point mass at r = 1
    ja, jb = j1 - 3, j1 + 4
    G[1, ja], G[1, jb] = 0.25, 0.75                               # two ratios
    for kind in ("pval", "fe"):
        dm = M.render_mixture(v, strata, G, kind, T, L, d, C)
        p1 = F.render_point(v, kind, T, L, d, C)
        pa = F.render_point(v * grid[ja], kind, T, L, d, C); pb = F.render_point(v * grid[jb], kind, T, L, d, C)
        ref = np.where(strata == 0, p1, 0.25 * pa + 0.75 * pb)
        check(f"render_mixture = weighted point renderings ({kind})", np.abs(dm - ref).max() < 0.02, f"max|diff| {np.abs(dm - ref).max():.4f}")
        ge = M.render_gauss(np.arcsinh(v), np.zeros(n), kind, T, L, d, C)
        check(f"render_gauss with zero spread = render_point ({kind})", np.abs(ge - p1).max() < 0.02, f"max|diff| {np.abs(ge - p1).max():.4f}")
        # a wider distribution with the same mean core lowers the rendered p-value in peaks (concave there) or not:
        # just check finiteness and range
        g2 = M.render_gauss(np.arcsinh(v), np.full(n, 0.5), kind, T, L, d, C)
        check(f"render_gauss finite ({kind})", np.isfinite(g2).all())
    # own-control lambda: per-bin table path agrees with the flat path when the control is flat and small
    ctl = np.full(n, 1e-6)
    lam, sc = F.control_lambda(T, d, ctl, L, C, trunc=False)
    pc = F.render_point(v, "pval", T, L, d, lam=lam, sc=sc)
    pf = F.render_point(v, "pval", T, L, d, C)
    check("control_lambda with an empty control = flat", np.abs(pc - pf).max() < 1e-3, f"max|diff| {np.abs(pc - pf).max():.2e}")
    dm_c = M.render_mixture(v, strata, G, "pval", T, L, d, lam=lam, sc=sc)
    dm_f = M.render_mixture(v, strata, G, "pval", T, L, d, C)
    check("render_mixture with per-bin lambda = flat when the control is empty", np.abs(dm_c - dm_f).max() < 5e-3,
          f"max|diff| {np.abs(dm_c - dm_f).max():.2e}")
    # counts: mixture mean, log-likelihood, PIT
    c = F.counts_per_core(T, L)
    G2 = np.zeros((2, len(grid))); G2[0, j1] = 1.0; G2[1, ja], G2[1, jb] = 0.4, 0.6
    mm = M.counts_mixture_mean(v, strata, G2, c)
    ref = c * v * np.where(strata == 0, 1.0, 0.4 * grid[ja] + 0.6 * grid[jb])
    check("counts_mixture_mean", np.abs(mm - ref).max() < 1e-9)
    nn = 200000
    vv = np.maximum(rng.gamma(1.5, 2.0, nn), M.V_FLOOR); kk = (vv > 3).astype(int)
    jj = np.where(kk == 0, j1, np.where(rng.random(nn) < 0.4, ja, jb))
    cc = 40 * c
    yy = rng.poisson(cc * vv * grid[jj])
    ll = M.mix_loglik(yy[:50], vv[:50], kk[:50], G2, cc)
    from scipy.stats import poisson
    llr = np.log(np.where(kk[:50] == 0, poisson.pmf(yy[:50], cc * vv[:50]),
                          0.4 * poisson.pmf(yy[:50], cc * vv[:50] * grid[ja]) + 0.6 * poisson.pmf(yy[:50], cc * vv[:50] * grid[jb])))
    check("mix_loglik = direct mixture log-pmf", np.abs(ll - llr).max() < 1e-8, f"max|diff| {np.abs(ll - llr).max():.2e}")
    u = M.mix_pit(yy, vv, kk, G2, cc, np.random.default_rng(5))
    h = S.pit_hist(u)
    check("mix_pit uniform on data drawn from the mixture", np.abs(h - 0.1).max() < 0.006, f"hist {h.round(3)}")
    u0 = S.pit_pois(yy, cc * vv * M.mix_mean(G2)[kk], np.random.default_rng(6))
    h0 = S.pit_hist(u0)
    check("plain Poisson at the mean is not uniform on the same data (sanity)", np.abs(h0 - 0.1).max() > 0.01, f"hist {h0.round(3)}")
    gc = M.gauss_counts(yy[:1000], np.arcsinh(vv[:1000]), np.zeros(1000), cc, rng=np.random.default_rng(7))
    check("gauss_counts with zero spread = Poisson at the point", np.abs(gc["loglik"] - S.pois_loglik(yy[:1000], cc * vv[:1000])).max() < 1e-6
          and np.abs(gc["mean"] - cc * vv[:1000]).max() < 1e-6)

def _mmlib_test_score(rng):
    t = rng.normal(0, 1, 10000); p = 0.5 * t + rng.normal(0, 0.5, 10000)
    check("r2 of the truth is 1 and of its mean 0", abs(S.r2(t, t) - 1) < 1e-12 and abs(S.r2(np.full_like(t, t.mean()), t)) < 1e-12)
    x = rng.random(100000) * 10; y = np.sqrt(x) + rng.normal(0, 0.3, 100000)
    sw, sx, sy = S.binned_xy(x, y, np.linspace(0, 10, 201))
    mdl = S.iso_fit(sw, sx, sy)
    check("iso_fit monotone and close to the truth", np.all(np.diff(mdl[1]) >= -1e-12) and np.abs(S.iso_apply(mdl, x) - np.sqrt(x)).mean() < 0.03)
    yb = np.where(x < 5, 2.0, 1.0)                              # decreasing: the isotonic fit must pool to a constant
    mdl2 = S.iso_fit(*S.binned_xy(x, yb, np.linspace(0, 10, 201)))
    check("iso_fit pools a decreasing relation to a constant", np.ptp(mdl2[1]) < 1e-9, f"{mdl2[1][:3]}")
    mu = np.array([0.01, 0.3, 2.0, 50.0])
    sims = np.array([S.pois_dev(rng.poisson(m, 200000), m).mean() for m in mu])
    check("exp_pois_dev matches simulation", np.abs(S.exp_pois_dev(mu) - sims).max() < 0.01, f"{S.exp_pois_dev(mu).round(4)} vs {sims.round(4)}")
    vals = rng.normal(0.02, 0.05, 300); cl = rng.integers(0, 38, 300)
    a = S.boot_ci(vals, cl, "d-a P-T2 all"); b = S.boot_ci(vals, cl, "d-a P-T2 all"); c = S.boot_ci(vals, cl, "d-b P-T2 all")
    check("boot_ci reproducible per label and different across labels", a == b and a[1:] != c[1:], f"{a} {c}")

# ---------------------------------------------------------------------------------------------------- sprint 24 mm/test_mm.py (numpy-only)

def track(T=3e7, L=101.0, rule="se", nb=1.8e8, na=1.5e8, m=1.1, shares=(), nbr=(), nar=(), mr=(), d=200.0, **kw):
    src = {"reads_before_dedup": "recorded"} if np.isfinite(nb) or nbr else {}
    kw.setdefault("sval_rule", "chip")
    return P.TrackParams("t", kw.pop("assay", "H3K4me3"), T=T, read_length=L, dedup_rule=rule, reads_before_dedup=nb,
                         reads_after_dedup=na, pcr_factor=m, frag_len=d, replicate_shares=list(shares),
                         replicate_reads_before_dedup=list(nbr), replicate_reads_after_dedup=list(nar),
                         replicate_pcr_factor=list(mr), source=src, **kw)

def _mm_test_parity(rng):
    # numpy against mmlib, deduplication inactive (paired-end track)
    p = track(rule="pe", T=4.1e7, L=76.0, d=180.0)
    v = rng.gamma(0.6, 2.0, 50000); v[rng.choice(50000, 300, replace=False)] *= 40
    c = R.counts(v, p)["mu"]
    check("counts = mmlib counts_per_core x core (no deduplication)",
          np.allclose(c, np.maximum(v, 0) * F.counts_per_core(p.T, p.read_length), rtol=1e-13))
    pv = R.pvalue(v, p, trunc="s10")
    pv_m = F.render_point(v, "pval", p.T, p.read_length, p.frag_len)
    check("p-value (flat background, no deduplication) = mmlib render_point", np.allclose(pv, pv_m, atol=1e-12))
    # with exact depths the default truncation is mmlib's corrected integer step (macs2_ceil1, 2026-12-01)
    pe = track(rule="pe", T=3.0e7, L=76.0, d=180.0, exact_depth=True)
    vv = v[:5000]
    pv_e = R.pvalue(vv, pe)
    lam_e, sc_e = R.flat_background(pe)
    same = {t: float(np.max(np.abs(pv_e - F.render_point(vv, "pval", pe.T, pe.read_length, pe.frag_len, lam=lam_e,
                                                           sc=sc_e, trunc=t)))) for t in ("macs2_ceil1", "macs2")}
    check("exact depth: the default truncation is mmlib's corrected step (macs2_ceil1)",
          R.default_trunc(pe) == "macs2_ceil1" and same["macs2_ceil1"] < 1e-12 and same["macs2"] > 1e-3
          and np.all(np.isfinite(pv_e)),
          f"(difference from macs2_ceil1 {same['macs2_ceil1']:.0e}, from the old macs2 step {same['macs2']:.3f} in asinh "
          f"units at 30 M tags)")
    # a uniform control gives MACS2's flat background: the rendering with it equals the flat one
    ctl = np.full(len(v), 3.5e7 * (76.0 + 24.0) / F.G_HS)
    pc = track(rule="pe", T=4.1e7, L=76.0, d=180.0, control_depth_used=3.5e7, control_read_length=76.0, sval_rule="min")
    worst = 0.0
    for rule in ("min", "chip"):         # MACS2's depth min(T, C) (ENCODE3) or the ChIP's tags (ENCODE4, EpiATLAS)
        pc = track(rule="pe", T=4.1e7, L=76.0, d=180.0, control_depth_used=3.5e7, control_read_length=76.0,
                   sval_rule=rule)
        lam, sc = R.background(pc, control=ctl)
        worst = max(worst, float(np.max(np.abs(R.pvalue(v, pc, lam=lam, sc=sc, trunc="s10")
                                               - R.pvalue(v, pc, trunc="s10")))))
    # an assay without a control: a uniform own track gives ell = 1
    own = np.full(len(v), 4.1e7 * (76.0 + 24.0) / F.G_HS)
    lam_o, sc_o = R.background(p, self_counts=own)
    worst = max(worst, float(np.max(np.abs(R.pvalue(v, p, lam=lam_o, sc=sc_o, trunc="s10") - pv))))
    check("p-value with a uniform control (both depth rules) or own window = with the flat background", worst < 2e-3,
          f"(max diff {worst:.1e} in asinh units; MACS2's lambda rounding)")
    # the mixture: our per-grid route against mmlib.render_mixture (flat background, no deduplication)
    G = rng.dirichlet(np.ones(len(M.RATIO_GRID)) * 0.3, size=6)
    strata_ = rng.integers(0, 6, len(v))
    d_m = CB.render(v, strata_, G, p, "pval", trunc="s10")
    lam_f, sc_f = R.flat_background(p)
    d_g = CB.render(v, strata_, G, p, "pval", lam=np.full(len(v), lam_f), sc=sc_f, trunc="s10")
    check("calibrated rendering: per-grid route = mmlib render_mixture", np.max(np.abs(d_m - d_g)) < 5e-3,
          f"(max diff {np.max(np.abs(d_m - d_g)):.1e} in asinh units, table interpolation)")
    # with deduplication active but negligible (a very shallow removal), the dedup routes equal mmlib's
    q = track(T=200.0, L=76.0, nb=220.0, na=np.nan, m=1.05, d=180.0)      # f unknown: no 1/f
    y = rng.poisson(CB.counts_mean(v, strata_, G, q, dedup=False))
    a1 = CB.counts_mean(v, strata_, G, q); a0 = CB.counts_mean(v, strata_, G, q, dedup=False)
    l1 = CB.counts_loglik(y, v, strata_, G, q); l0 = CB.counts_loglik(y, v, strata_, G, q, dedup=False)
    fc = q.dedup_inputs()["f_c"][0]
    check("mixture counts: deduplication route = mmlib at negligible depth (mean, log-likelihood)",
          np.allclose(a1 * fc, a0, rtol=2e-3) and np.max(np.abs(l1 - l0)) < 0.02,
          f"(mean rel diff {np.max(np.abs(a1 * fc / a0 - 1)):.1e} after 1/f; loglik max diff {np.max(np.abs(l1 - l0)):.1e})")

def _mm_test_calibration(rng):
    atoms, wts = np.array([0.25, 1.0, 3.0]), np.array([0.3, 0.5, 0.2])
    tracks, libs = [], []
    for i in range(6):
        T = float(rng.uniform(1.5e7, 6e7))
        vhat = rng.gamma(0.7, 2.0, 60000)
        r = rng.choice(atoms, len(vhat), p=wts)
        y = rng.poisson(R.counts_per_core(T, 36.0) * np.maximum(vhat, M.V_FLOOR) * r)
        tracks.append(dict(y=y, vhat=vhat, T=T, L=36.0, library=f"lib{i}"))
    fr = CB.fit(tracks[:5], scale="bin")
    Er = M.mix_mean(fr["G"])
    vall = np.concatenate([t["vhat"] for t in tracks[:5]])
    wk = np.bincount(CB.strata(fr, vall), minlength=len(Er)) / len(vall)
    Ew = float(wk @ Er)
    check("calibration: the fit recovers E[r] of a known mixture (pooled within 2%, every stratum within 10%)",
          abs(Ew / (wts @ atoms) - 1) < 0.02 and np.allclose(Er, wts @ atoms, rtol=0.10),
          f"(E[r] pooled {Ew:.3f}, per stratum {np.round(Er.min(), 3)} to {np.round(Er.max(), 3)}, truth "
          f"{wts @ atoms:.3f}; {fr['n_libraries']} libraries, enough = {fr['enough']})")
    t = tracks[5]
    p = track(rule="pe", T=t["T"], L=36.0)
    st = CB.strata(fr, t["vhat"])
    pit = CB.counts_pit(t["y"], t["vhat"], st, fr["G"], p, rng)
    cov = CB.coverage(pit, 0.9)
    check("calibration: 90% coverage on a held-out library", abs(cov - 0.9) < 0.02, f"(coverage {cov:.3f})")
    fr4 = CB.fit(tracks[:4], scale="bin")
    check("calibration: fewer than 5 libraries is flagged for the group fallback", not fr4["enough"])

def _mm_test_params():
    p = track(shares=(0.5, 0.5), nbr=(1e8, 8e7), nar=(9e7, 7e7), mr=(1.1, 1.05), assay="H3K27ac")
    q = P.TrackParams.from_row(p.to_row())
    same = all(getattr(p, k) == getattr(q, k) or (isinstance(getattr(p, k), float) and np.isnan(getattr(p, k))
               and np.isnan(getattr(q, k))) for k in ("T", "read_length", "dedup_rule", "replicate_shares",
                                                       "replicate_reads_before_dedup", "replicate_pcr_factor"))
    check("params: TSV row round trip", same and set(p.to_row()) <= set(P.COLUMNS) | {"read_length_aligned"})
    u = P.TrackParams("x", "CTCF", T=2e7, read_length=36.0, sval_rule="chip")
    f = P.fill_defaults(u)
    di = f.dedup_inputs()
    check("params: unknown removal depth -> formula off, PCR factor assumed at the median",
          (not di["active"]) and f.source["pcr_factor"] == "assumed" and f.pcr_factor == P.PCR_FACTOR_MEDIAN)
    di2 = f.dedup_inputs(when_unknown="lower_bound")
    check("params: lower_bound fallback = the track is the whole deduplicated library",
          di2["active"] and abs(di2["nd_per_tag"][0] - 1.0) < 1e-12 and di2["f_c"] == [1.0])
    try:
        P.TrackParams("x", "CTCF", T=2e7, read_length=36.0)
        required = False
    except ValueError:
        required = True
    rules = (P.sval_rule_from_pipeline("chip-seq-pipeline2", "ENCODE4 v1.5.1 GRCh38"),
             P.sval_rule_from_pipeline("", "ENCODE3 GRCh38"), P.sval_rule_from_pipeline("", "v2.2"))
    # MACS2's depth with a shallower control (C < T): ENCODE4 keeps T (sc = 1), ENCODE3 takes C (sc = C / T)
    pc4 = track(rule="pe", T=4e7, L=36.0, d=200.0, control_depth_used=2.5e7, sval_rule="chip")
    pc3 = track(rule="pe", T=4e7, L=36.0, d=200.0, control_depth_used=2.5e7, sval_rule="min")
    (l4, s4), (l3, s3) = R.flat_background(pc4), R.flat_background(pc3)
    ok_depth = abs(l4 - 200.0 * 4e7 / F.G_HS) < 1e-12 and s4 == 1.0 and abs(l3 - 200.0 * 2.5e7 / F.G_HS) < 1e-12 \
        and abs(s3 - 2.5e7 / 4e7) < 1e-12
    check("params: the MACS2 depth rule is required, read from the pipeline, and sets MACS2's depth",
          required and rules == ("chip", "min", None) and ok_depth,
          f"(ENCODE4 -> {rules[0]}, ENCODE3 -> {rules[1]}, unknown -> {rules[2]}; C < T: chip m = T, min m = C)")


def _mm_test_gate():
    Tt = 4.0e7
    nan = float("nan")
    pe = lambda **kw: track(rule="pe", nb=nan, na=nan, m=nan, run_type="pe", **kw)
    se = lambda **kw: track(rule="se", run_type="se", **kw)
    a = pe(T=2.5 * Tt, control_depth_used=2.0e7)
    g = R.gate(a, Tt)
    check("gate: PE at 2.5 x T_typ is gated (T = T_typ, sval_rule chip, no control, no deduplication)",
          g.T == Tt and g.sval_rule == "chip" and np.isnan(g.control_depth_used) and g.dedup_rule == "none"
          and g.macs2_depth() == Tt and g.read_length == a.read_length and g.frag_len == a.frag_len
          and g.run_type == "pe")
    check("gate: PE at 1.9 x T_typ is not gated", R.gate(pe(T=1.9 * Tt), Tt).T == 1.9 * Tt)
    check("gate: PE at exactly 2 x T_typ is gated (s >= 1)", R.gate(pe(T=2.0 * Tt), Tt).T == Tt)
    s4 = se(T=4 * Tt)
    gs = R.gate(s4, Tt, "all")
    check("gate: SE at 4 x T_typ is not gated under 'pe' (default) but is under 'all' (single-end deduplication off)",
          R.gate(s4, Tt) is s4 and R.gate(s4, Tt, "pe").T == 4 * Tt and gs.T == Tt and gs.dedup_rule == "none"
          and s4.dedup_rule == "se")
    check("gate: rule 'none' never gates", R.gate(a, Tt, "none").T == a.T and R.gate(s4, Tt, "none").T == s4.T)
    e3 = pe(T=3 * Tt, control_depth_used=1.5 * Tt, sval_rule="min")
    check("gate: ENCODE3 'min' PE track with T = 3 x T_typ but C = 1.5 x T_typ is not gated (m = C)",
          abs(e3.macs2_depth() - 1.5 * Tt) < 1 and R.gate(e3, Tt).T == 3 * Tt)
    ng = pe(T=3 * Tt, control_depth_used=2.2e8, sval_rule="min")
    snap = dict(vars(ng)); R.gate(ng, Tt)
    gn = R.gate(ng, Tt)
    check("gate: the input object is unchanged and the output a new object",
          vars(ng) == snap and gn is not ng and gn.T == Tt and ng.T == 3 * Tt)
    ok_in = a.T == 2.5 * Tt and a.sval_rule == "chip" and a.control_depth_used == 2.0e7
    check("gate: a gated request leaves the input's T, rule and control as they were", ok_in)
    rng = np.random.default_rng(7)
    v = np.exp(rng.normal(0.0, 1.0, 400))
    hand = P.TrackParams("h", a.assay, T=Tt, read_length=a.read_length, run_type="pe", dedup_rule="none",
                         frag_len=a.frag_len, sval_rule="chip")
    pv_g, pv_h = R.pvalue(v, g), R.pvalue(v, hand)
    check("gate: the gated request's rendered p-value = one rendered at T_typ from a hand-built TrackParams",
          np.allclose(pv_g, pv_h, rtol=0, atol=1e-12), f"(max abs diff {np.max(np.abs(pv_g - pv_h)):.1e})")
    gse = R.gate(se(T=4 * Tt, nb=2e8, na=1.6e8, m=1.1), Tt, "all")
    check("gate: a gated single-end request is not thinned by the deduplication formula (as the tested arm)",
          np.allclose(R.pvalue(v, gse), pv_h) and np.allclose(R.dedup_core(v, gse), v))
    bad = 0
    for args in ((a, nan), (a, 0.0), (a, -1.0), (a, None)):
        try:
            R.gate(*args)
        except ValueError:
            bad += 1
    try:
        R.gate(track(T=nan, rule="pe", nb=nan, run_type="pe"), Tt)
    except ValueError:
        bad += 1
    check("gate: unknown or non-positive T_typ or depth raises ValueError", bad == 5)
    tr = [track(T=1e7, assay="A"), track(T=3e7, assay="A"), track(T=2e7, assay="A"), track(T=8e7, assay="A"),
          track(T=5e7, assay="B"), track(T=9e7, assay="B")]
    td = P.typical_depths(tr)
    check("gate: typical_depths = per-assay median of T", td == {"A": 2.5e7, "B": 7e7}, f"({td})")


# ---------------------------------------------------------------------------------------------------- pytest wrappers


def test_mmlib_level():
    _run(_mmlib_test_level, np.random.default_rng(24))


def test_mmlib_trunc():
    _run(_mmlib_test_trunc, np.random.default_rng(24))


def test_mmlib_ceil1():
    _run(_mmlib_test_ceil1, np.random.default_rng(24))


def test_mmlib_em():
    _run(_mmlib_test_em, np.random.default_rng(24))


def test_mmlib_render():
    _run(_mmlib_test_render, np.random.default_rng(24))


def test_mmlib_score():
    _run(_mmlib_test_score, np.random.default_rng(24))


def test_mm_parity():
    _run(_mm_test_parity, np.random.default_rng(20261201))


def test_mm_calibration():
    _run(_mm_test_calibration, np.random.default_rng(20261201))


def test_mm_params():
    _run(_mm_test_params)


def test_mm_gate():
    _run(_mm_test_gate)
