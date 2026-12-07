"""t406 D4: what each choice in the count -> -log10 p conversion costs or gains in gwcorr, with the
predicted counts held fixed (plan section "D4 conversion choices").

Validation (Fir), one job per scored track, no model inference; every variant is scored on the
bins gwcorr sees (`common.scorer_bins`) against the validation truth cache:
  entry                the scored raw track (plug-in, entry covariates); must equal board_gwcorr
  predict_plug_in      predict.py signal_plug_in/<track>.npy
  predict_expectation  predict.py signal/<track>.npy
  mu_linear, mu_log1p  the predicted NB mean itself, and log1p of it, no conversion
  fold                 (mu + eps) / lambda, lambda = the entry's own MACS2 lambda
  lambda_genome        plug-in with lambda = lambda_bg only (d x depth / gsize; no control and no
                       local windows)
  scale_0.5, scale_2, scale_4   plug-in (signal_track) of k x (mu + eps)
The conversions call the frozen `onion_eval.signal_from_counts` (read, never edited) exactly as
`tools/t399/score_ext.convert_ext` does: mu + eps (1e-6), mode plug_in, counting extended,
dnase_route macs2_no_control, the signal placed on the raw ceil grid of the entry track.

Blind (Nibi): no conversion and no truth opened. Two existing scored entries only, read from their
board files: `entry` (capped, blind_t401_seed0_cap50M) and `uncapped` (blind_t401_seed0); MOESM2
gwcorr from board_moesm2.tsv (track raw) and MOESM4 gwcorr from board_moesm4.tsv (track qn).

    python -m tools.t406.conversion run --index tracks.tsv --track C02M22 --out <dir>
    python -m tools.t406.conversion collect --index tracks.tsv --out <dir>
    python -m tools.t406.conversion blind --index tracks.tsv --out <dir>
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

from tools.t406 import common as C

EPS = 1e-6                                    # score_entry's --eps default (entry .npy.json "eps")
SCALES = (0.5, 2.0, 4.0)
#: score_entry.ROUTE_CLASS (frozen code), restated: one ChIP route for both classes.
ROUTE_CLASS = {"chip": "narrow_histone", "dnase": "DNase-seq", "atac": "ATAC-seq"}
VARIANTS = ("entry", "predict_plug_in", "predict_expectation", "mu_linear", "mu_log1p", "fold",
            "lambda_genome") + tuple(f"scale_{k:g}" for k in SCALES)
COLS = ("board", "track", "variant", "r_truth", "rlog_truth", "top1_ratio")
CHECK_COLS = ("board", "track", "assay_code", "route", "board_gwcorr", "r_entry", "abs_diff_board",
              "recomputed_vs_raw_max_abs", "lambda_restatement_max_abs", "n_bins")
TOL = 0.002


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def frozen_sfc():
    """The frozen onion_eval.signal_from_counts (after ladder_probe has set up the candi stubs)."""
    LP, _ = C._frozen()
    if LP is None:
        raise RuntimeError(f"the frozen scorer {C.FROZEN} is absent")
    from onion_eval import signal_from_counts as SFC
    return SFC


# ---------------------------------------------------------------------------- conversion
def covariates(row) -> dict:
    """The covariates score_ext.convert_ext passes to signal_track (extended counting)."""
    c = {"depth_reads": float(row["depth_reads"]), "extsize": float(row["extsize"])}
    if row["route"] == "chip":
        c.update(control_depth_reads=float(row["control_depth_reads"]),
                 control_extsize=float(row["control_extsize"]), control_is_predicted=False)
    return c


def lambda_bg(cov, route, sfc) -> float:
    d = float(cov["extsize"]) if route == "chip" else float(sfc.ATAC_SMOOTH_WIN)
    return d * float(cov["depth_reads"]) / sfc.MACS2_GSIZE_HS


def entry_lambda(mu_e, ctl, cov, route, sfc) -> np.ndarray:
    """The MACS2 lambda of signal_from_counts._signal_extended, restated (it returns only the
    score). The job checks plug_in(mu, lambda) against signal_track on every chromosome."""
    if route == "chip":
        d, cext = float(cov["extsize"]), float(cov["control_extsize"])
        return sfc.macs2_lambda(lambda_bg=lambda_bg(cov, route, sfc),
                                control_pileup=np.asarray(ctl, np.float64) * (d / cext),
                                ratio_treat2control=float(cov["depth_reads"])
                                / float(cov["control_depth_reads"]))
    return sfc.macs2_lambda(lambda_bg=lambda_bg(cov, route, sfc), treat_pileup=mu_e)


def convert(mu_e, ctl, cov, route, sfc) -> np.ndarray:
    """score_ext.convert_ext's call: plug-in, extended counting, float32."""
    sig, _ = sfc.signal_track(mu_e, None, ROUTE_CLASS[route], ctl if route == "chip" else None,
                              cov, mode="plug_in", dnase_route="macs2_no_control",
                              counting="extended")
    return sig


def chrom_variants(mu, ctl, cov, route, sfc, eps=EPS):
    """{variant: float32} for one chromosome, the computed variants plus `entry_recomputed`; and
    the max abs difference between plug_in(mu, entry_lambda) and signal_track (restatement check)."""
    mu = np.asarray(mu, np.float64)
    mu_e = mu + eps
    lam = entry_lambda(mu_e, ctl, cov, route, sfc)
    ent = convert(mu_e, ctl, cov, route, sfc)
    restated = sfc.plug_in_neglog10p(mu_e, 1.0, lam).astype(np.float32)
    out = {"entry_recomputed": ent,
           "mu_linear": mu.astype(np.float32),
           "mu_log1p": np.log1p(mu).astype(np.float32),
           "fold": (mu_e / lam).astype(np.float32),
           "lambda_genome": sfc.plug_in_neglog10p(mu_e, 1.0, lambda_bg(cov, route, sfc))
           .astype(np.float32)}
    for k in SCALES:
        out[f"scale_{k:g}"] = convert(mu_e * k, ctl, cov, route, sfc)
    lam_diff = float(np.max(np.abs(restated.astype(np.float64) - ent))) if ent.size else 0.0
    return out, lam_diff


def on_grid(sig, n) -> np.ndarray:
    """convert_ext's placement: zeros on the raw ceil grid, the signal written from bin 0."""
    y = np.zeros(n, np.float32)
    m = min(n, sig.shape[0])
    y[:m] = sig[:m]
    return y


# ---------------------------------------------------------------------------- measures
def top_bins(y, frac=0.01) -> np.ndarray:
    """Indices of the truth's top `frac` bins (ceil(frac x n) bins; ties broken by argpartition)."""
    k = max(1, int(np.ceil(frac * y.shape[0])))
    return np.argpartition(y, y.shape[0] - k)[y.shape[0] - k:]


def measures(x, y, top) -> dict:
    """r_truth, rlog_truth (log1p of both; NaN where x has negatives), top1_ratio."""
    ty = float(np.mean(y[top]))
    rlog = C.pearson_log1p(x, y) if float(np.min(x)) > -1.0 else float("nan")
    return {"r_truth": C.pearson(x, y), "rlog_truth": rlog,
            "top1_ratio": float(np.mean(x[top])) / ty if ty != 0 else float("nan")}


def fmt(v):
    if isinstance(v, float):
        return "NA" if np.isnan(v) else f"{v:.6g}"
    return "NA" if v is None else str(v)


def write_tsv(path, cols, rows):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r.get(c)) for c in cols) + "\n")
    tmp.replace(path)


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _num(v):
    return float("nan") if v in (None, "", "NA") else float(v)


# ---------------------------------------------------------------------------- run (one track)
def cmd_run(a):
    rows = [r for r in C.read_index(a.index, board="validation") if r["track"] == a.track]
    if len(rows) != 1:
        raise SystemExit(f"{a.track}: {len(rows)} scored validation rows")
    r = rows[0]
    route, cov = r["route"], covariates(r)
    sfc = frozen_sfc()
    out = Path(a.out)
    (out / "per_track").mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    raw = C.load_signal(r["pred_raw"])
    grid = {c: raw[c].shape[0] for c in C.CHROMS23}
    truth = C.load_truth(r["truth_cache"], r["track"])
    x_ent, y = C.scorer_bins(raw, truth)
    top = top_bins(y)
    res = {"entry": measures(x_ent, y, top)}
    log(f"{a.track} entry r {res['entry']['r_truth']:.6f} board {r['board_gwcorr']:.6f} "
        f"({x_ent.shape[0]} bins)")
    del x_ent

    for v, col in (("predict_plug_in", "pred_signal_plug"), ("predict_expectation", "pred_signal_exp")):
        s = C.load_signal(r[col])
        lens = {c: s[c].shape[0] - grid[c] for c in C.CHROMS23 if s[c].shape[0] != grid[c]}
        if lens:
            log(f"{v}: length differs from the entry grid (bins, first 3): {list(lens.items())[:3]}")
        x, _ = C.scorer_bins({c: on_grid(s[c], grid[c]) for c in C.CHROMS23}, truth)
        res[v] = measures(x, y, top)
        log(f"{a.track} {v} r {res[v]['r_truth']:.6f}")
        del s, x

    sig, lam_diff, rec_diff = {}, 0.0, 0.0
    for c in C.CHROMS23:
        mu = C.load_counts(r["pred_counts"], "mu", chroms=[c])[c]
        ctl = C.load_counts(r["control"], "mu", chroms=[c])[c] if route == "chip" else None
        vs, ld = chrom_variants(mu, ctl, cov, route, sfc)
        lam_diff = max(lam_diff, ld)
        for v, arr in vs.items():
            sig.setdefault(v, {})[c] = on_grid(arr, grid[c])
        rec_diff = max(rec_diff, float(np.max(np.abs(sig["entry_recomputed"][c].astype(np.float64)
                                                      - raw[c]))))
    del raw
    log(f"{a.track} converted: recomputed vs raw max abs {rec_diff:.3g}, lambda restatement "
        f"max abs {lam_diff:.3g}")
    sig.pop("entry_recomputed")
    for v in VARIANTS:
        if v in res:
            continue
        x, _ = C.scorer_bins(sig.pop(v), truth)
        res[v] = measures(x, y, top)
        log(f"{a.track} {v} r {res[v]['r_truth']:.6f}")
        del x

    write_tsv(out / "per_track" / f"{a.track}.tsv", COLS,
              [dict(board="validation", track=a.track, variant=v, **res[v]) for v in VARIANTS])
    d = abs(res["entry"]["r_truth"] - r["board_gwcorr"])
    write_tsv(out / "per_track" / f"{a.track}.check.tsv", CHECK_COLS,
              [dict(board="validation", track=a.track, assay_code=r["assay_code"], route=route,
                    board_gwcorr=r["board_gwcorr"], r_entry=res["entry"]["r_truth"],
                    abs_diff_board=d, recomputed_vs_raw_max_abs=rec_diff,
                    lambda_restatement_max_abs=lam_diff, n_bins=int(y.shape[0]))])
    log(f"{a.track} done in {time.time() - t0:.0f}s; entry vs board {d:.2e} "
        f"({'OK' if d <= TOL else 'FAIL'})")
    return 0 if d <= TOL else 1


# ---------------------------------------------------------------------------- summaries
def summarize(rows, assay_of, ref="entry", group="board"):
    """One row per (group, variant): median r, the paired bootstrap of the per-track difference to
    `ref` (common.paired_bootstrap), n_better, n, and the median difference per assay code."""
    by = {}
    for r in rows:
        by.setdefault((r[group], r["variant"]), {})[r["track"]] = _num(r["r_truth"])
    assays = sorted(set(assay_of.values()))
    out = []
    for (g, v), d in by.items():
        base = by.get((g, ref), {})
        tr = sorted(t for t in d if t in base and not np.isnan(d[t]) and not np.isnan(base[t]))
        delta = np.array([d[t] - base[t] for t in tr])
        row = {group: g, "variant": v, "median_r_truth": float(np.median([d[t] for t in tr]))
               if tr else float("nan"), "n": len(tr), "n_better": int(np.sum(delta > 0))}
        if len(tr):
            row["median_delta_vs_entry"], row["boot_lo"], row["boot_hi"] = C.paired_bootstrap(delta)
        for a in assays:
            da = [d[t] - base[t] for t in tr if assay_of.get(t) == a]
            row[f"median_delta_{a}"] = float(np.median(da)) if da else float("nan")
            row[f"n_{a}"] = len(da)
        out.append(row)
    order = {v: i for i, v in enumerate(VARIANTS + ("uncapped",))}
    out.sort(key=lambda r: (r[group], order.get(r["variant"], 99)))
    cols = [group, "variant", "median_r_truth", "median_delta_vs_entry", "boot_lo", "boot_hi",
            "n_better", "n"] + [f"{p}_{a}" for a in assays for p in ("median_delta", "n")]
    return cols, out


def cmd_collect(a):
    out = Path(a.out)
    idx = C.read_index(a.index, board="validation")
    rows, checks, missing = [], [], []
    for r in idx:
        f, g = out / "per_track" / f"{r['track']}.tsv", out / "per_track" / f"{r['track']}.check.tsv"
        if not (f.exists() and g.exists()):
            missing.append(r["track"])
            continue
        rows += read_tsv(f)
        checks += read_tsv(g)
    write_tsv(out / "variants_val.tsv", COLS, rows)
    write_tsv(out / "checks_val.tsv", CHECK_COLS, checks)
    cols, summ = summarize(rows, {r["track"]: r["assay_code"] for r in idx})
    write_tsv(out / "variants_summary_val.tsv", cols, summ)
    ok = sum(_num(c["abs_diff_board"]) <= TOL for c in checks)
    print(f"variants_val: {len(rows)} rows, {len(checks)} of {len(idx)} tracks; "
          f"entry gate: {ok} of {len(checks)} within {TOL}; missing: {' '.join(missing) or 'none'}")
    return 0 if (not missing and ok == len(checks)) else 1


# ---------------------------------------------------------------------------- blind
def entry_dir(raw_path) -> Path:
    """<entry>/raw/<track>/<track>.npy -> <entry>."""
    return Path(raw_path).parents[2]


def board_gwcorr(board_tsv, track_label) -> dict:
    """{experiment: gwcorr} from an entry's board_<moesm>.tsv rows (track_label, gwcorr)."""
    return {r["experiment"]: float(r["value"]) for r in read_tsv(board_tsv)
            if r["measure"] == "gwcorr" and r["track"] == track_label}


def cmd_blind(a):
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    idx = C.read_index(a.index, board="blind")
    dirs = {"entry": {entry_dir(r["pred_raw"]) for r in idx},
            "uncapped": {entry_dir(r["uncapped_raw"]) for r in idx}}
    rows = []
    for v in ("entry", "uncapped"):
        if len(dirs[v]) != 1:
            raise SystemExit(f"{v}: {len(dirs[v])} entry folders in the index (need 1)")
        d = dirs[v].pop()
        for moesm, label in (("moesm2", "raw"), ("moesm4", "qn")):
            g = board_gwcorr(d / f"board_{moesm}.tsv", label)
            for r in idx:
                rows.append(dict(board=moesm, track=r["track"], variant=v,
                                 r_truth=g.get(r["track"], float("nan")),
                                 rlog_truth=float("nan"), top1_ratio=float("nan")))
    write_tsv(out / "variants_blind.tsv", COLS, rows)
    cols, summ = summarize(rows, {r["track"]: r["assay_code"] for r in idx})
    write_tsv(out / "variants_summary_blind.tsv", cols, summ)
    n_na = sum(np.isnan(_num(r["r_truth"])) for r in rows)
    print(f"variants_blind: {len(rows)} rows ({n_na} NA)")
    return 0 if n_na == 0 else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 D4 conversion choices")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("run")
    p.add_argument("--index", required=True)
    p.add_argument("--track", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_run)
    for name, fn in (("collect", cmd_collect), ("blind", cmd_blind)):
        p = sp.add_parser(name)
        p.add_argument("--index", required=True)
        p.add_argument("--out", required=True)
        p.set_defaults(fn=fn)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
