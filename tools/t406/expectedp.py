"""t406 E7: the expected p-value render (re-scoring only). Rules and derivation:
cruxvault/results/t406/expectedp/PREREG.md.

The model's NB(n, mu) is on the extended count, which the frozen conversion takes as the MACS2
treatment pileup at scale 1. A conversion spec (truthmatched.spec or fair_spec) scales the pileup by
kT. The scaled pileup is taken as NB(n, T), T = kT mu + EPS (mean scaled, size kept). The render is
E[g] = sum_k NBpmf(k; n, T) score(k, lambda), with lambda at its point value (from the control, or for
DNase-seq / ATAC-seq from the llocal mean of T), instead of the plug-in score(floor(T), lambda).

Subcommands
  val     (Fir, scorer env) --set sparse|pefold --track T --entry E --pred P --truth-cache TC
          [--s1-cov S --s1-pred Q] [--chroms all|chr21] --out DIR : fair and expectedp rows, checks,
          calibration (sparse only, when --s1-cov is given)
  collect (laptop) --rows DIR --out O --expected-pefold 14 --expected-sparse 43
  blind   (Nibi, scorer env) --cov C --pred P --tm-entry E --avg A --out E2 --scorer R --task-id I
  tables  (laptop) --tm DIR --expectedp DIR --tracks TSV --out DIR
"""
from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
import time
from pathlib import Path

import numpy as np

TAIL = 1e-10               # quadrature: stop a bin when its remaining NB mass is at most this
N_MIN = 1e-3               # numerical guard on the NB size (logged)
EPS = 1e-6                 # = pconv.EPS, truthmatched.EPS (score_entry --eps)
K_MAX = 5_000_000          # hard stop of the k loop (raises; never reached by a finite NB)
CHECK_N = 20_000           # chr21 bins for the second method (frozen nb_expected_neglog10p)
CALIB_N = 500_000          # bins per target for the calibration
SEED = 0
ARM = "expectedp"
ROW_COLS = ("set", "track", "cell", "assay", "assay_class", "arm", "chroms", "n", "r", "s", "offset",
            "r2_raw", "mse", "mse1obs", "gwspear")
CHECK_COLS = ("set", "track", "assay_class", "chroms", "plugin_vs_stored_maxabs", "second_method_maxabs",
              "second_method_n", "n_clipped", "max_k", "seconds_render", "n_bins")
CALIB_COLS = ("track", "assay_class", "n", "cover50", "cover90") + tuple(f"pit{i}" for i in range(10))
MEASURES = (("r2_raw", "mean"), ("r", "median"), ("mse", "median"), ("mse1obs", "median"))
CLASSES = ("narrow_histone", "broad_histone", "accessibility")
BLIND_MEASURES = ("gwcorr", "gwspear", "mse", "mse1obs", "mse1imp", "mseprom", "msegene", "mseenh",
                  "msevar", "combined_rank")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def default_score(k, lam):
    from candi.store.pval_from_counts import log10_upper_tail
    return log10_upper_tail(k, lam)


# ---------------------------------------------------------------------------- the expectation (pure)
def expected_score(T, n, lam, score_fn=None, tail: float = TAIL) -> tuple[np.ndarray, dict]:
    """E over k ~ NB(size n, mean T) of score_fn(k, lam), per bin (float64), by summing the pmf from
    k = 0 (log-space recursion) until the remaining mass is <= tail; divided by the mass kept."""
    score_fn = default_score if score_fn is None else score_fn
    T = np.asarray(T, np.float64)
    lam = np.broadcast_to(np.asarray(lam, np.float64), T.shape)
    n = np.broadcast_to(np.asarray(n, np.float64), T.shape)
    if T.ndim != 1:
        raise ValueError(f"T must be 1-D, got {T.shape}")
    if not np.all(T > 0):
        raise ValueError("T must be > 0 everywhere")
    n_clip = int(np.sum(n < N_MIN))
    n = np.maximum(n, N_MIN)
    logq = -np.log1p(n / T)                              # log(T / (n + T)), no cancellation
    logpmf = -n * np.log1p(T / n)                        # log pmf(0) = n log(n / (n + T))
    acc = np.zeros(T.shape)
    mass = np.zeros(T.shape)
    idx = np.arange(T.size)
    nn, lq, lm = n.copy(), logq.copy(), lam.copy()
    k = 0
    while idx.size:
        pm = np.exp(logpmf)
        s = score_fn(np.full(idx.size, k, np.int64), lm.copy())
        a = acc[idx] + pm * s
        ms = mass[idx] + pm
        acc[idx] = a
        mass[idx] = ms
        step = np.log(k + nn) - math.log(k + 1) + lq      # log pmf(k+1) / pmf(k)
        # remaining mass after k: <= pm m / (1 - m), m = max(ratio now, T / (n + T)) once m < 1
        # (the ratio falls to q for n >= 1 and rises to q for n < 1). The bound also ends bins
        # whose float sum of the pmf cannot reach 1 - tail.
        m = np.exp(np.maximum(step, lq))
        rem = np.where(m < 1.0, pm * m / np.maximum(1.0 - m, 1e-300), np.inf)
        keep = ((1.0 - ms) > tail) & (rem > tail * ms)
        if k >= K_MAX:
            raise RuntimeError(f"k loop passed {K_MAX} with {int(keep.sum())} bins left")
        logpmf = (logpmf + step)[keep]
        idx, nn, lq, lm = idx[keep], nn[keep], lq[keep], lm[keep]
        k += 1
    return acc / mass, {"n_clipped": n_clip, "max_k": k - 1}


def plugin_score(T, lam, score_fn=None) -> np.ndarray:
    """score(floor(T), lam): the frozen plug-in (signal_from_counts.plug_in_neglog10p, scale 1)."""
    score_fn = default_score if score_fn is None else score_fn
    T = np.asarray(T, np.float64)
    return score_fn(np.floor(T).astype(np.int64), np.broadcast_to(np.asarray(lam, np.float64), T.shape).copy())


def lam_of(sfc, T, ctl, cov) -> np.ndarray:
    """lambda at its point value: pconv.chip_lambda from the control, or (no control) MACS2's
    max(lambda_bg, llocal mean of T), as pconv.signal."""
    if ctl is None:
        d = float(cov["extsize"])
        return sfc.macs2_lambda(lambda_bg=d * float(cov["depth_reads"]) / sfc.MACS2_GSIZE_HS, treat_pileup=T)
    from tools.t406.pconv import chip_lambda
    return chip_lambda(sfc, ctl, cov)


def render_chrom(sfc, mu, n, ctl, sp, score_fn=None):
    """(plug-in, expected, lam, T, n, info) of one chromosome under spec `sp` (kT, kC, cov)."""
    T = np.asarray(mu, np.float64) * float(sp["kT"]) + EPS
    c = None if ctl is None else np.asarray(ctl, np.float64) * float(sp["kC"])
    lam = np.asarray(lam_of(sfc, T, c, sp["cov"]), np.float64)
    plug = plugin_score(T, lam, score_fn)
    exp, info = expected_score(T, n, lam, score_fn)
    return plug, exp, lam, T, np.asarray(n, np.float64), info


# ---------------------------------------------------------------------------- calibration (pure)
def randomized_pit(k, mu, n, rng) -> np.ndarray:
    """u = F(k - 1) + V pmf(k), V ~ U(0, 1), for k ~ NB(size n, mean mu)."""
    from scipy.stats import nbinom
    k = np.asarray(k, np.float64)
    mu = np.asarray(mu, np.float64) + EPS
    n = np.maximum(np.asarray(n, np.float64), N_MIN)
    p = n / (n + mu)
    lo = np.where(k > 0, nbinom.cdf(k - 1, n, p), 0.0)
    return lo + rng.random(k.size) * nbinom.pmf(k, n, p)


def calib_row(u) -> dict:
    u = np.asarray(u)
    h = np.histogram(u, bins=10, range=(0.0, 1.0))[0] / u.size
    return {"n": int(u.size), "cover50": float(np.mean((u >= 0.25) & (u <= 0.75))),
            "cover90": float(np.mean((u >= 0.05) & (u <= 0.95))),
            **{f"pit{i}": float(h[i]) for i in range(10)}}


def class_of(assay_class: str) -> str:
    return "accessibility" if assay_class.startswith("accessibility") else assay_class


# ---------------------------------------------------------------------------- val (Fir)
def _row(path, track) -> dict:
    from tools.t406.recipe import read_tsv
    return next(r for r in read_tsv(path) if r["track"] == track)


def cmd_val(a):
    from tools.t406 import common as C
    from tools.t406 import iso as I
    from tools.t406 import recipe as R
    from tools.t406.pconv import frozen, on_grid
    from tools.t406.truthmatched import convert, fair_spec
    SE, sfc = frozen()
    score_fn = getattr(sfc, "log10_upper_tail", None)
    out = Path(a.out)
    for sub in ("rows", "checks", "calib"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    dst = out / "rows" / f"{a.set}_{a.track}.tsv"
    if dst.exists():
        log(f"skip: {dst} exists")
        return 0
    entry = Path(a.entry)
    row = _row(entry / "covariates.tsv", a.track)
    chroms = list(C.CHROMS23) if a.chroms == "all" else [a.chroms]
    route, cls = row["route"], row["assay_class"]
    sp = fair_spec(row)
    fair_raw = C.load_signal(entry / "raw" / a.track / f"{a.track}.npy", chroms)
    h5 = Path(a.pred) / "counts" / f"{a.track}.h5"
    exp_tr, plug_max, info_all, t0 = {}, 0.0, {"n_clipped": 0, "max_k": 0}, time.time()
    conv_max = 0.0
    chk = {"second_method_maxabs": "", "second_method_n": 0}
    for c in chroms:
        mu = C.load_counts(str(h5), chroms=[c])[c]
        n = C.load_counts(str(h5), group="n", chroms=[c])[c]
        ctl = C.load_counts(row["control"], chroms=[c])[c] if route == "chip" else None
        tc = time.time()
        plug, exp, lam, T, nn, info = render_chrom(sfc, mu, n, ctl, sp, score_fn)
        L = fair_raw[c].shape[0]
        plug_max = max(plug_max, float(np.max(np.abs(on_grid(plug.astype(np.float32), L).astype(np.float64)
                                                     - fair_raw[c].astype(np.float64)))))
        if c == chroms[0]:            # the frozen call itself, once: our lambda path = pconv.signal
            ref = on_grid(convert(sfc, SE.ROUTE_CLASS, mu, ctl, sp, route), L)
            conv_max = float(np.max(np.abs(ref.astype(np.float64) - on_grid(plug.astype(np.float32), L))))
        if c == "chr21" and hasattr(sfc, "nb_expected_neglog10p"):
            idx = np.sort(np.random.default_rng(SEED).choice(T.size, size=min(CHECK_N, T.size), replace=False))
            fz = sfc.nb_expected_neglog10p(T[idx], np.maximum(nn[idx], N_MIN), 1.0, lam[idx])
            chk = {"second_method_maxabs": float(np.max(np.abs(fz - exp[idx]))), "second_method_n": int(idx.size)}
        exp_tr[c] = on_grid(exp.astype(np.float32), L)
        info_all["n_clipped"] += info["n_clipped"]
        info_all["max_k"] = max(info_all["max_k"], info["max_k"])
        log(f"{a.track} {c}: {T.size} bins in {time.time() - tc:.1f} s, max k {info['max_k']}, "
            f"plug-in vs stored max abs so far {plug_max:.3g}")
    secs = time.time() - t0
    truth = C.load_truth(a.truth_cache, a.track)
    bl = C.blacklist()
    xf, y = C.scorer_bins(fair_raw, truth, bl=bl, chroms=chroms)
    xe, _ = C.scorer_bins(exp_tr, truth, bl=bl, chroms=chroms)
    base = {"set": a.set, "track": a.track, "cell": a.track[:3], "assay": row.get("assay", ""),
            "assay_class": cls, "chroms": a.chroms}
    rows = [{**base, "arm": "fair", **I._measures(xf, y)}, {**base, "arm": ARM, **I._measures(xe, y)}]
    for r in rows:
        log(f"{r['arm']}: r {r['r']:.4f} r2 {r['r2_raw']:.4f} mse {r['mse']:.4f} mse1obs {r['mse1obs']:.3f}")
    R.write_tsv(out / "checks" / f"{a.set}_{a.track}.tsv", CHECK_COLS + ("convert_vs_plugin_maxabs",), [{
        "set": a.set, "track": a.track, "assay_class": cls, "chroms": a.chroms,
        "plugin_vs_stored_maxabs": plug_max, **chk, **info_all, "seconds_render": secs,
        "n_bins": int(sum(fair_raw[c].shape[0] for c in chroms)), "convert_vs_plugin_maxabs": conv_max}])
    if a.s1_cov:
        own = _row(a.s1_cov, a.track)
        q = Path(a.s1_pred) / "counts" / f"{a.track}.h5"
        mu = C.load_counts(str(q), chroms=chroms)
        n = C.load_counts(str(q), group="n", chroms=chroms)
        ob = C.load_counts(own["observed_counts"], chroms=chroms)
        Lc = {c: min(mu[c].shape[0], ob[c].shape[0]) for c in chroms}    # align per chromosome
        xm, _ = C.scorer_bins({c: mu[c][:Lc[c]] for c in chroms}, None, bl=bl, chroms=chroms)
        xn, _ = C.scorer_bins({c: n[c][:Lc[c]] for c in chroms}, None, bl=bl, chroms=chroms)
        xo, _ = C.scorer_bins({c: ob[c][:Lc[c]] for c in chroms}, None, bl=bl, chroms=chroms)
        L = xm.size
        rng = np.random.default_rng(SEED)
        idx = np.sort(rng.choice(L, size=min(CALIB_N, L), replace=False))
        u = randomized_pit(xo[idx], xm[idx], xn[idx], rng)
        R.write_tsv(out / "calib" / f"{a.track}.tsv", CALIB_COLS,
                    [{"track": a.track, "assay_class": cls, **calib_row(u)}])
        log(f"calibration: {calib_row(u)}")
    R.write_tsv(dst, ROW_COLS, rows)
    log(f"wrote {dst}; render {secs:.0f} s")
    return 0


# ---------------------------------------------------------------------------- collect (laptop)
def gate(eff, meds) -> dict:
    def e(set_, meas):
        return next(x for x in eff if x["set"] == set_ and x["candidate"] == ARM
                    and x["reference"] == "fair" and x["measure"] == meas)
    m = {(x["set"], x["arm"]): x for x in meds}
    pa = e("pefold", "r2_raw")["boot_lo"] > 0
    pb = e("pefold", "gwcorr")["boot_lo"] >= -0.005
    pc = m[("pefold", ARM)]["median_mse1obs"] <= m[("pefold", "fair")]["median_mse1obs"]
    pd = (e("sparse", "r2_raw")["value"] >= 0 and e("sparse", "gwcorr")["boot_lo"] >= -0.005
          and m[("sparse", ARM)]["median_mse1obs"] <= m[("sparse", "fair")]["median_mse1obs"])
    return {"a": pa, "b": pb, "c": pc, "d": pd, "verdict": "pass" if (pa and pb and pc and pd) else "fail"}


def calib_summary(rows: list[dict]) -> list[dict]:
    out = []
    for k in CLASSES + ("all",):
        x = [r for r in rows if k == "all" or class_of(r["assay_class"]) == k]
        if not x:
            continue
        rec = {"assay_class": k, "targets": len(x)}
        for col in ("cover50", "cover90") + tuple(f"pit{i}" for i in range(10)):
            rec[f"median_{col}"] = statistics.median(float(r[col]) for r in x)
        out.append(rec)
    return out


def cmd_collect(a):
    from tools.t406 import iso as I
    from tools.t406 import recipe as R
    d = Path(a.rows)
    pt = [r for p in sorted((d / "rows").glob("*.tsv")) for r in R.read_tsv(p)]
    for r in pt:
        for k in ("r", "s", "offset", "r2_raw", "mse", "mse1obs", "gwspear"):
            r[k] = float(r[k])
    n_p = len({r["track"] for r in pt if r["set"] == "pefold"})
    n_s = len({r["track"] for r in pt if r["set"] == "sparse"})
    if (n_p, n_s) != (a.expected_pefold, a.expected_sparse):
        raise SystemExit(f"incomplete: {n_p} PE fold and {n_s} sparse targets")
    out = Path(a.out)
    R.write_tsv(out / "val_per_target.tsv", ROW_COLS, pt)
    I.ARMS = ("fair", ARM)
    pairs = ((ARM, "fair"),)
    eff = I.effects(pt, "pefold", pairs) + I.effects(pt, "sparse", pairs)
    R.write_tsv(out / "val_effects.tsv", ("set", "candidate", "reference", "n", "measure", "stat",
                                          "value", "boot_lo", "boot_hi"), eff)
    meds = I.arm_medians(pt, "pefold") + I.arm_medians(pt, "sparse")
    R.write_tsv(out / "val_arms.tsv", ("set", "arm", "n", "mean_r2_raw", "median_gwcorr", "median_mse",
                                       "median_mse1obs"), meds)
    # per assay class effects (information)
    cls_eff = []
    for set_ in ("pefold", "sparse"):
        for k in CLASSES:
            sub = [r for r in pt if r["set"] == set_ and class_of(r["assay_class"]) == k]
            if len({r["track"] for r in sub}) >= 2:
                for e in I.effects(sub, set_, pairs):
                    cls_eff.append({**e, "assay_class": k})
    R.write_tsv(out / "val_effects_class.tsv", ("set", "assay_class", "candidate", "reference", "n",
                                                "measure", "stat", "value", "boot_lo", "boot_hi"), cls_eff)
    checks = [r for p in sorted((d / "checks").glob("*.tsv")) for r in R.read_tsv(p)]
    R.write_tsv(out / "val_checks.tsv", tuple(checks[0]), checks)
    calib = [r for p in sorted((d / "calib").glob("*.tsv")) for r in R.read_tsv(p)]
    if calib:
        R.write_tsv(out / "calib_per_target.tsv", CALIB_COLS, calib)
        cs = calib_summary(calib)
        R.write_tsv(out / "calib_summary.tsv", tuple(cs[0]), cs)
    plug_ok = max(float(r["plugin_vs_stored_maxabs"]) for r in checks) <= 1e-4
    g = gate(eff, meds)
    sm = [float(r["second_method_maxabs"]) for r in checks if r["second_method_maxabs"] not in ("", None)]
    summ = [{"key": "pefold_targets", "value": n_p}, {"key": "sparse_targets", "value": n_s},
            {"key": "chroms", "value": ",".join(sorted({r["chroms"] for r in pt}))},
            {"key": "check_plugin_vs_stored_max_abs", "value": f"{max(float(r['plugin_vs_stored_maxabs']) for r in checks):.3g}"},
            {"key": "check_plugin_ok", "value": "yes" if plug_ok else "no"},
            {"key": "check_second_method_max_abs", "value": f"{max(sm):.3g}" if sm else "n/a"},
            {"key": "gate_a_pefold_r2_gain_lo_gt_0", "value": "yes" if g["a"] else "no"},
            {"key": "gate_b_pefold_gwcorr_lo_ge_-0.005", "value": "yes" if g["b"] else "no"},
            {"key": "gate_c_pefold_mse1obs_not_higher", "value": "yes" if g["c"] else "no"},
            {"key": "gate_d_sparse_not_worse", "value": "yes" if g["d"] else "no"},
            {"key": "gate", "value": g["verdict"] if plug_ok else "check_failed"}]
    R.write_tsv(out / "val_summary.tsv", ("key", "value"), summ)
    log(f"collect: gate {g}; plug-in check {plug_ok}")
    return 0


# ---------------------------------------------------------------------------- blind (Nibi)
def cmd_blind(a):
    import h5py
    from tools.t406 import common as C
    from tools.t406.pconv import frozen, on_grid
    from tools.t406.truthmatched import avg_all, lambda_source, mixed_control, read_cov, spec
    SE, sfc = frozen()
    score_fn = getattr(sfc, "log10_upper_tail", None)
    row = read_cov(a.cov)[a.task_id]
    t, route, cls = row["track"], row["route"], row["assay_class"]
    out = Path(a.out)
    if out.resolve() == Path(a.tm_entry).resolve():
        raise SystemExit("refusing to write into the source entry")
    tm_raw = C.load_signal(Path(a.tm_entry) / "raw" / t / f"{t}.npy", C.CHROMS23)
    sp = spec(row)
    chip = route == "chip"
    fa = h5py.File(a.avg, "r") if chip else None
    h5 = Path(a.pred) / "counts" / f"{t}.h5"
    res, tm_max, info_all, t0 = {}, 0.0, {"n_clipped": 0, "max_k": 0}, time.time()
    for c in C.CHROMS23:
        mu = C.load_counts(str(h5), chroms=[c])[c]
        n = C.load_counts(str(h5), group="n", chroms=[c])[c]
        ctl = None
        if chip:
            pc = C.load_counts(row["control"], chroms=[c])[c]
            ctl = mixed_control(pc, avg_all(fa, c), float(row["control_extsize"]))
        plug, exp, _, _, _, info = render_chrom(sfc, mu, n, ctl, sp, score_fn)
        L = tm_raw[c].shape[0]
        tm_max = max(tm_max, float(np.max(np.abs(on_grid(plug.astype(np.float32), L).astype(np.float64)
                                                   - tm_raw[c].astype(np.float64)))))
        res[c] = on_grid(exp.astype(np.float32), L)
        info_all["n_clipped"] += info["n_clipped"]
        info_all["max_k"] = max(info_all["max_k"], info["max_k"])
        log(f"{t} {c}: max k {info['max_k']}; plug-in vs truth-matched max abs so far {tm_max:.3g}")
    dst = out / "raw" / t / f"{t}.npy"
    LP, _ = C._frozen()
    LP.save_track(dst, res)
    meta = json.loads((Path(a.tm_entry) / "raw" / t / f"{t}.npy.json").read_text())
    meta.setdefault("lambda_source", lambda_source(route))
    meta["expectedp"] = {"source_counts": str(h5), "tail": TAIL, "n_min": N_MIN, **info_all,
                         "plugin_vs_truthmatched_maxabs": tm_max, "seconds": time.time() - t0,
                         "rule": "cruxvault/results/t406/expectedp/PREREG.md"}
    LP.write_json(str(dst) + ".json", meta)
    log(f"{t} ({cls}): wrote {dst}; plug-in vs truth-matched max abs {tm_max:.3g}")
    if a.no_score:
        return 0
    sys.path.insert(0, str(Path(a.scorer) / "tools" / "t399"))
    import score_ext  # noqa: F401  (the same score_entry the truth-matched entry used)
    score_ext.SE.score(out, "moesm2", t, dst)
    score_ext.SE.score(out, "moesm4", t, dst)               # raw, no QN, as the truth-matched entry
    return 0


# ---------------------------------------------------------------------------- tables (laptop)
def class_rank_rows(entries: dict, classes: dict) -> list[dict]:
    """Median rank among entrants per board, assay class and measure, for each entry."""
    out = []
    for board in ("moesm2", "moesm4"):
        for k in CLASSES:
            for meas in BLIND_MEASURES[:-1]:
                rec = {"board": board, "assay_class": k, "measure": meas}
                for nm, rs in entries.items():
                    v = [int(r["rank_among_entrants"]) for r in rs if r["board"] == board
                         and r["measure"] == meas and class_of(classes.get(r["experiment"], "")) == k]
                    rec["n"] = len(v)
                    rec[f"median_rank_{nm}"] = statistics.median(v) if v else ""
                out.append(rec)
    return out


def verdict(cb: list[dict]) -> str:
    """PREREG.md: helps iff the all_published position improves on >= 1 board and worsens on none."""
    pos = {r["board"]: (int(r["tm"]), int(r["expectedp"])) for r in cb
           if r["stat"] == "position_all_published"}
    better = sum(n < o for o, n in pos.values())
    worse = sum(n > o for o, n in pos.values())
    return "helps" if better >= 1 and worse == 0 else "does not help"


def cmd_tables(a):
    from tools.t406 import recipe as R
    from tools.t406 import truthmatched as TM
    dirs = {"tm": Path(a.tm), "expectedp": Path(a.expectedp)}
    rows = []
    for board in ("moesm2", "moesm4"):
        rows += TM.compare_rows({nm: TM.board_rows(d / f"board_{board}.tsv") for nm, d in dirs.items()}, board)
    od = Path(a.out)
    R.write_tsv(od / "compare_measures.tsv", tuple(rows[0]), rows)
    st = TM.stats_rows({nm: R.read_tsv(d / "board_stats.tsv") for nm, d in dirs.items()},
                       {nm: R.read_tsv(d / "nmse.tsv") for nm, d in dirs.items()})
    R.write_tsv(od / "compare_board.tsv", ("board", "stat", "tm", "expectedp", "n_teams"), st)
    classes = {r["track"]: r["assay_class"] for r in R.read_tsv(a.tracks) if r["board"] == "blind"}
    ents = {nm: R.read_tsv(d / "board_moesm2.tsv") + R.read_tsv(d / "board_moesm4.tsv")
            for nm, d in dirs.items()}
    R.write_tsv(od / "class_ranks.tsv", ("board", "assay_class", "measure", "n", "median_rank_tm",
                                         "median_rank_expectedp"), class_rank_rows(ents, classes))
    v = verdict(st)
    (od / "verdict.txt").write_text(v + "\n")
    log(f"tables written; verdict: {v}")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("val")
    for k in ("--set", "--track", "--entry", "--pred", "--truth-cache", "--out"):
        s.add_argument(k, required=True)
    s.add_argument("--s1-cov", default="")
    s.add_argument("--s1-pred", default="")
    s.add_argument("--chroms", default="all")
    s = sub.add_parser("collect")
    s.add_argument("--rows", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--expected-pefold", type=int, default=14)
    s.add_argument("--expected-sparse", type=int, default=43)
    s = sub.add_parser("blind")
    for k in ("--cov", "--pred", "--tm-entry", "--avg", "--out", "--scorer"):
        s.add_argument(k, required=True)
    s.add_argument("--task-id", type=int, default=0)
    s.add_argument("--no-score", action="store_true")
    s = sub.add_parser("tables")
    for k in ("--tm", "--expectedp", "--tracks", "--out"):
        s.add_argument(k, required=True)
    a = p.parse_args(argv)
    return {"val": cmd_val, "collect": cmd_collect, "blind": cmd_blind, "tables": cmd_tables}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
