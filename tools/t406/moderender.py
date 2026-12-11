"""t406 E8: the NB-mode render (re-scoring only). Rules: cruxvault/results/t406/moderender/PREREG.md.

The model's NB(size n, mean mu) sits on the extended count (the MACS2 treatment pileup). The arm feeds
the smooth NB mode m = mu * max(0, 1 - 1/n) to the existing count-to-p-value conversion in place of mu.
The conversion path is expectedp's plug-in (lam_of, plugin_score), which equals the stored fair track.

Subcommands
  val     (Fir, scorer env) --set sparse|pefold --track T --entry E --pred P --truth-cache TC
          [--chroms all|chr21] --out DIR : fair and mode rows, checks, n diagnostic (ncheck)
  collect (laptop) --rows DIR --out O --expected-pefold 14 --expected-sparse 43
  blind   (Nibi, scorer env) --cov C --preds P0 P1 P2 --mode-pred M --src S --avg A --out E --scorer R
          --task-id I : seed mean of the modes -> M/counts/<t>.h5, then truthmatched run into E
  tables  (laptop) --ref DIR --mode DIR --out BLIND.md : board compare with the E6 entry
"""
from __future__ import annotations

import json
import statistics
import sys
import time
from pathlib import Path

import numpy as np

from tools.t406 import expectedp as X

ARM = "mode"
F16_MAX = 65504.0
PEAK_FRAC = 0.01
ROW_COLS = X.ROW_COLS
CHECK_COLS = ("set", "track", "assay_class", "chroms", "plugin_vs_stored_maxabs", "seconds_render", "n_bins",
              "mean_mode_over_mu")
NCHECK_COLS = ("set", "track", "assay_class", "chroms", "n_bins", "n_peak") + tuple(
    f"{g}_{k}" for g in ("bg", "peak") for k in ("n_p10", "n_p50", "n_p90", "shrink_mean", "frac_n_le_1",
                                                    "mode_over_mu"))
log = X.log


# ---------------------------------------------------------------------------- the mode (pure)
def shrink(n) -> np.ndarray:
    """max(0, 1 - 1/n) per bin; 0 for n <= 1 (and for n = 0, with no division warning)."""
    n = np.asarray(n, np.float64)
    out = np.zeros(n.shape)
    ok = n > 1.0
    out[ok] = 1.0 - 1.0 / n[ok]
    return out


def nb_mode(mu, n) -> np.ndarray:
    """The smooth NB mode m = mu * max(0, 1 - 1/n) = (n - 1) mu / n for n > 1, else 0 (float64)."""
    return np.asarray(mu, np.float64) * shrink(n)


def seed_mean_mode(mus, ns) -> np.ndarray:
    """Per-bin arithmetic mean over seeds of each seed's mode (float64)."""
    shapes = {np.shape(a) for a in list(mus) + list(ns)}
    if len(shapes) != 1:
        raise ValueError(f"seed arrays differ in shape: {sorted(shapes)}")
    return np.mean(np.stack([nb_mode(m, n) for m, n in zip(mus, ns)]), axis=0)


def render_point(sfc, x, ctl, sp, score_fn=None) -> np.ndarray:
    """The plug-in conversion of a point count x under spec sp: score(floor(kT x + eps), lambda), with
    lambda from the control (kC ctl) or from the treatment (expectedp.lam_of)."""
    T = np.asarray(x, np.float64) * float(sp["kT"]) + X.EPS
    c = None if ctl is None else np.asarray(ctl, np.float64) * float(sp["kC"])
    lam = np.asarray(X.lam_of(sfc, T, c, sp["cov"]), np.float64)
    return X.plugin_score(T, lam, score_fn)


def ncheck_row(n, mu, y) -> dict:
    """n diagnostic on aligned bins: peak bins = the top PEAK_FRAC of the truth y by rank."""
    n, mu, y = (np.asarray(a, np.float64) for a in (n, mu, y))
    k = int(np.ceil(PEAK_FRAC * y.size))
    peak = np.zeros(y.size, bool)
    peak[np.argsort(y, kind="stable")[y.size - k:]] = True
    rec = {"n_bins": int(y.size), "n_peak": k}
    for g, sel in (("bg", ~peak), ("peak", peak)):
        nn, mm = n[sel], mu[sel]
        p10, p50, p90 = np.percentile(nn, [10, 50, 90])
        smu = float(mm.sum())
        rec.update({f"{g}_n_p10": float(p10), f"{g}_n_p50": float(p50), f"{g}_n_p90": float(p90),
                    f"{g}_shrink_mean": float(shrink(nn).mean()), f"{g}_frac_n_le_1": float(np.mean(nn <= 1)),
                    f"{g}_mode_over_mu": float(nb_mode(mm, nn).sum() / smu) if smu > 0 else float("nan")})
    return rec


# ---------------------------------------------------------------------------- val (Fir)
def cmd_val(a):
    from tools.t406 import common as C
    from tools.t406 import iso as I
    from tools.t406 import recipe as R
    from tools.t406.pconv import frozen, on_grid
    from tools.t406.truthmatched import fair_spec
    _, sfc = frozen()
    score_fn = getattr(sfc, "log10_upper_tail", None)
    out = Path(a.out)
    for sub in ("rows", "checks", "ncheck"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    dst = out / "rows" / f"{a.set}_{a.track}.tsv"
    if dst.exists():
        log(f"skip: {dst} exists")
        return 0
    entry = Path(a.entry)
    row = X._row(entry / "covariates.tsv", a.track)
    chroms = list(C.CHROMS23) if a.chroms == "all" else [a.chroms]
    route, cls = row["route"], row["assay_class"]
    sp = fair_spec(row)
    fair_raw = C.load_signal(entry / "raw" / a.track / f"{a.track}.npy", chroms)
    h5 = Path(a.pred) / "counts" / f"{a.track}.h5"
    mode_tr, n_tr, mu_tr, plug_max, t0 = {}, {}, {}, 0.0, time.time()
    s_mu = s_m = 0.0
    for c in chroms:
        mu = C.load_counts(str(h5), chroms=[c])[c]
        n = C.load_counts(str(h5), group="n", chroms=[c])[c]
        ctl = C.load_counts(row["control"], chroms=[c])[c] if route == "chip" else None
        L = fair_raw[c].shape[0]
        plug = render_point(sfc, mu, ctl, sp, score_fn)
        plug_max = max(plug_max, float(np.max(np.abs(on_grid(plug.astype(np.float32), L).astype(np.float64)
                                                     - fair_raw[c].astype(np.float64)))))
        m = nb_mode(mu, n)
        s_mu += float(mu.sum())
        s_m += float(m.sum())
        mode_tr[c] = on_grid(render_point(sfc, m, ctl, sp, score_fn).astype(np.float32), L)
        n_tr[c] = on_grid(n.astype(np.float32), L)
        mu_tr[c] = on_grid(mu.astype(np.float32), L)
        log(f"{a.track} {c}: {mu.size} bins; plug-in vs stored max abs so far {plug_max:.3g}")
    secs = time.time() - t0
    truth = C.load_truth(a.truth_cache, a.track)
    bl = C.blacklist()
    xf, y = C.scorer_bins(fair_raw, truth, bl=bl, chroms=chroms)
    xm, _ = C.scorer_bins(mode_tr, truth, bl=bl, chroms=chroms)
    base = {"set": a.set, "track": a.track, "cell": a.track[:3], "assay": row.get("assay", ""),
            "assay_class": cls, "chroms": a.chroms}
    rows = [{**base, "arm": "fair", **I._measures(xf, y)}, {**base, "arm": ARM, **I._measures(xm, y)}]
    for r in rows:
        log(f"{r['arm']}: r {r['r']:.4f} s {r['s']:.4f} r2 {r['r2_raw']:.4f} mse1obs {r['mse1obs']:.3f}")
    del xf, xm
    xn, _ = C.scorer_bins(n_tr, truth, bl=bl, chroms=chroms)
    xu, _ = C.scorer_bins(mu_tr, truth, bl=bl, chroms=chroms)
    nc = {"set": a.set, "track": a.track, "assay_class": cls, "chroms": a.chroms, **ncheck_row(xn, xu, y)}
    log(f"ncheck: {nc}")
    R.write_tsv(out / "ncheck" / f"{a.set}_{a.track}.tsv", NCHECK_COLS, [nc])
    R.write_tsv(out / "checks" / f"{a.set}_{a.track}.tsv", CHECK_COLS, [{
        "set": a.set, "track": a.track, "assay_class": cls, "chroms": a.chroms,
        "plugin_vs_stored_maxabs": plug_max, "seconds_render": secs,
        "n_bins": int(sum(fair_raw[c].shape[0] for c in chroms)),
        "mean_mode_over_mu": s_m / s_mu if s_mu > 0 else float("nan")}])
    R.write_tsv(dst, ROW_COLS, rows)
    log(f"wrote {dst}; render {secs:.0f} s")
    return 0


# ---------------------------------------------------------------------------- collect (laptop)
def decomp_rows(pt: list[dict]) -> list[dict]:
    out = []
    for set_ in ("pefold", "sparse"):
        key = {(r["track"], r["arm"]): r for r in pt if r["set"] == set_}
        ts = sorted({r["track"] for r in pt if r["set"] == set_})
        for arm in ("fair", ARM):
            x = [key[(t, arm)] for t in ts if (t, arm) in key]
            if not x:
                continue
            rec = {"set": set_, "arm": arm, "n": len(x)}
            for k in ("r", "s", "offset", "r2_raw"):
                rec[f"median_{k}"] = statistics.median(float(r[k]) for r in x)
            rec["n_s_down"] = (sum(float(key[(t, ARM)]["s"]) < float(key[(t, "fair")]["s"]) for t in ts)
                               if arm == ARM else "")
            rec["n_s_gt_r"] = sum(float(r["s"]) > float(r["r"]) for r in x)
            out.append(rec)
    return out


def ncheck_summary(rows: list[dict]) -> list[dict]:
    out = []
    num = NCHECK_COLS[4:]
    for set_ in ("pefold", "sparse"):
        for k in X.CLASSES + ("all",):
            x = [r for r in rows if r["set"] == set_ and (k == "all" or X.class_of(r["assay_class"]) == k)]
            if not x:
                continue
            rec = {"set": set_, "assay_class": k, "targets": len(x)}
            for col in num:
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
    dc = decomp_rows(pt)
    R.write_tsv(out / "val_decomp.tsv", tuple(dc[0]), dc)
    cls_eff = []
    for set_ in ("pefold", "sparse"):
        for k in X.CLASSES:
            sub = [r for r in pt if r["set"] == set_ and X.class_of(r["assay_class"]) == k]
            if len({r["track"] for r in sub}) >= 2:
                cls_eff += [{**e, "assay_class": k} for e in I.effects(sub, set_, pairs)]
    R.write_tsv(out / "val_effects_class.tsv", ("set", "assay_class", "candidate", "reference", "n",
                                                "measure", "stat", "value", "boot_lo", "boot_hi"), cls_eff)
    checks = [r for p in sorted((d / "checks").glob("*.tsv")) for r in R.read_tsv(p)]
    R.write_tsv(out / "val_checks.tsv", CHECK_COLS, checks)
    nc = [r for p in sorted((d / "ncheck").glob("*.tsv")) for r in R.read_tsv(p)]
    R.write_tsv(out / "ncheck_per_target.tsv", NCHECK_COLS, nc)
    ns = ncheck_summary(nc)
    R.write_tsv(out / "ncheck_summary.tsv", tuple(ns[0]), ns)
    pmax = max(float(r["plugin_vs_stored_maxabs"]) for r in checks)
    plug_ok = pmax <= 1e-4
    X.ARM = ARM                                   # expectedp.gate reads the arm name from its module
    g = X.gate(eff, meds)
    summ = [{"key": "pefold_targets", "value": n_p}, {"key": "sparse_targets", "value": n_s},
            {"key": "chroms", "value": ",".join(sorted({r["chroms"] for r in pt}))},
            {"key": "check_plugin_vs_stored_max_abs", "value": f"{pmax:.3g}"},
            {"key": "check_plugin_ok", "value": "yes" if plug_ok else "no"},
            {"key": "gate_a_pefold_r2_gain_lo_gt_0", "value": "yes" if g["a"] else "no"},
            {"key": "gate_b_pefold_gwcorr_lo_ge_-0.005", "value": "yes" if g["b"] else "no"},
            {"key": "gate_c_pefold_mse1obs_not_higher", "value": "yes" if g["c"] else "no"},
            {"key": "gate_d_sparse_not_worse", "value": "yes" if g["d"] else "no"},
            {"key": "gate", "value": g["verdict"] if plug_ok else "check_failed"}]
    R.write_tsv(out / "val_summary.tsv", ("key", "value"), summ)
    log(f"collect: gate {g}; plug-in check {plug_ok}")
    return 0


# ---------------------------------------------------------------------------- blind (Nibi)
def write_mode_h5(preds, dst: Path, track: str) -> dict:
    """Seed mean of the modes of <pred>/counts/<track>.h5 -> dst (group mu, float16 as final_avg)."""
    import h5py
    fs = [h5py.File(Path(p) / "counts" / f"{track}.h5", "r") for p in preds]
    try:
        chroms = sorted(fs[0]["mu"].keys())
        for f, p in zip(fs[1:], preds[1:]):
            if sorted(f["mu"].keys()) != chroms:
                raise ValueError(f"{p}: chromosomes differ from {preds[0]}")
        tmp = dst.with_name(dst.name + ".part")
        tmp.parent.mkdir(parents=True, exist_ok=True)
        s_mu = s_m = 0.0
        with h5py.File(tmp, "w") as g:
            g.attrs.update({k: fs[0].attrs[k] for k in ("measurement_id", "eic_track") if k in fs[0].attrs})
            g.attrs["protocol"] = "t406 E8 seed mean of the NB modes mu*max(0,1-1/n) of the fair protocol"
            g.attrs["seeds"] = json.dumps([str(p) for p in preds])
            g.attrs["dtype_note"] = "float16, clipped to 65504"
            grp = g.create_group("mu")
            for c in chroms:
                mus = [f["mu"][c][:] for f in fs]
                m = seed_mean_mode(mus, [f["n"][c][:] for f in fs])
                s_mu += float(np.mean(np.stack([np.asarray(x, np.float64) for x in mus]), axis=0).sum())
                s_m += float(m.sum())
                grp.create_dataset(c, data=np.clip(m, 0.0, F16_MAX).astype(np.float16))
        tmp.replace(dst)
    finally:
        for f in fs:
            f.close()
    return {"track": track, "chroms": len(chroms), "mean_mode_over_mean_mu": s_m / s_mu if s_mu > 0 else None}


def cmd_blind(a):
    from tools.t406 import truthmatched as TM
    t = TM.read_cov(a.cov)[a.task_id]["track"]
    if Path(a.out).resolve() == Path(a.src).resolve():
        raise SystemExit("refusing to write into the source entry")
    mp = Path(a.mode_pred)
    info = write_mode_h5(a.preds, mp / "counts" / f"{t}.h5", t)
    (mp / "done").mkdir(parents=True, exist_ok=True)
    (mp / "done" / f"{t}.json").write_text(json.dumps({**info, "seeds": a.preds,
                                                       "rule": "cruxvault/results/t406/moderender/PREREG.md"}) + "\n")
    log(f"{t}: mode mean written; {info}")
    argv = ["run", "--cov", a.cov, "--pred", str(mp), "--src", a.src, "--out", a.out, "--avg", a.avg,
            "--scorer", a.scorer, "--track", t]
    return TM.main(argv + (["--no-score"] if a.no_score else []))


# ---------------------------------------------------------------------------- tables (laptop)
def cmd_tables(a):
    from tools.t406 import recipe as R
    from tools.t406 import truthmatched as TM
    dirs = {"e6": Path(a.ref), "mode": Path(a.mode)}
    rows = []
    for board in ("moesm2", "moesm4"):
        rows += TM.compare_rows({nm: TM.board_rows(d / f"board_{board}.tsv") for nm, d in dirs.items()}, board)
    st = TM.stats_rows({nm: R.read_tsv(d / "board_stats.tsv") for nm, d in dirs.items()},
                       {nm: R.read_tsv(d / "nmse.tsv") for nm, d in dirs.items()})
    v = X.verdict([{"board": r["board"], "stat": r["stat"], "tm": r["e6"], "expectedp": r["mode"]}
                   for r in st])
    md = ["# NB-mode render, blind score (t406 E8)", "",
          "Generated by `runall.sh` (`moderender tables`). Rule: `PREREG.md`. Reference: the E6 entry.", "",
          f"Verdict: **{v}**", "", "| board | stat | E6 entry | mode | teams |", "|---|---|---|---|---|"]
    md += [f"| {r['board']} | {r['stat']} | {r['e6']} | {r['mode']} | {r['n_teams']} |" for r in st]
    md += ["", "| board | measure | n | median rank E6 | median rank mode | targets better | targets worse |",
           "|---|---|---|---|---|---|---|"]
    md += [f"| {r['board']} | {r['measure']} | {r['n']} | {r['median_rank_e6']} | {r['median_rank_mode']} | "
           f"{r['n_rank_better_mode']} | {r['n_rank_worse_mode']} |" for r in rows]
    Path(a.out).write_text("\n".join(md) + "\n")
    log(f"wrote {a.out}; verdict {v}")
    return 0


def main(argv=None):
    import argparse
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("val")
    for k in ("--set", "--track", "--entry", "--pred", "--truth-cache", "--out"):
        s.add_argument(k, required=True)
    s.add_argument("--chroms", default="all")
    s = sub.add_parser("collect")
    s.add_argument("--rows", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--expected-pefold", type=int, default=14)
    s.add_argument("--expected-sparse", type=int, default=43)
    s = sub.add_parser("blind")
    for k in ("--cov", "--mode-pred", "--src", "--avg", "--out", "--scorer"):
        s.add_argument(k, required=True)
    s.add_argument("--preds", nargs="+", required=True)
    s.add_argument("--task-id", type=int, default=0)
    s.add_argument("--no-score", action="store_true")
    s = sub.add_parser("tables")
    for k in ("--ref", "--mode", "--out"):
        s.add_argument(k, required=True)
    a = p.parse_args(argv)
    return {"val": cmd_val, "collect": cmd_collect, "blind": cmd_blind, "tables": cmd_tables}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
