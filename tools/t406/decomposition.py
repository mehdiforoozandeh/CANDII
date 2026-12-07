"""t406 D1: where is genome-wide correlation lost? (plan section "D1 decomposition")

Per scored track, on one shared set of bins (the scorer's: raw grid, blacklisted bins deleted, each
chromosome cut to the shortest of all tracks and the truth), it measures:
  decomposition  r_pred_truth, r_floor_truth, r_pred_floor, r_mu_obs, r_obs_truth (linear Pearson),
                 rlog_* (Pearson of log1p), sp_* (common.spearman_sub), the two descriptive shares
                 share_lost_count = 1 - r_mu_obs, share_lost_conversion = r_mu_obs - r_pred_floor,
                 and abs_diff_board = |r_pred_truth - board_gwcorr| (the gate: <= 0.002).
  lag_scan       r of the prediction and of the floor (the control) against the truth with the
                 track shifted by -4..+4 bins on the raw grid (shifted[i] = track[i - lag]).
  per_chrom      r per chromosome, all-zero flags, means; r without chrX; zero-filled chromosomes.
  window_edge    predict.py keeps the centre `stride` bins of each `context`-bin window (tiles()).
                 edge_jump_ratio = mean |first difference| of mu across a kept-segment boundary /
                 the same at every other position (1 = no artifact; obs is the control), and
                 r_mu_obs in the 32 bins nearest a boundary against the rest (no truth opened).
`pred` and `floor` are -log10 p tracks (entry raw .npy), `mu` the predicted NB mean
(predict.py counts/<track>.h5 group mu), `obs` the observed counts (capped on blind).
BLIND RULE: on blind only the capped entry, the uncapped entry and the floor meet the truth.

    python -m tools.t406.decomposition track   --index tracks.tsv --board blind --task-id 0 --out D
    python -m tools.t406.decomposition collect --index tracks.tsv --board blind --out D
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

from tools.t406 import common as C

LAGS = list(range(-4, 5))
EDGE_HALF = 16                     # 32 bins nearest a boundary: b-16 .. b+15
SUFFIX = {"blind": "blind", "validation": "val"}


# ---------------------------------------------------------------------------- bins
def tiles(n: int, L: int = 1024, stride: int = 512):
    """(window start, keep lo, keep hi): a copy of tools/minicandi/predict.py tiles()."""
    if not 0 < stride <= L or (L - stride) % 2:
        raise ValueError(f"stride {stride} must be in (0, {L}] with {L} - stride even")
    if n < L:
        raise ValueError(f"chromosome of {n} bins is shorter than the {L}-bin window")
    m = (L - stride) // 2
    starts = list(range(0, n - L + 1, stride))
    if starts[-1] + L < n:
        starts.append(n - L)
    out, lo = [], 0
    for k, w in enumerate(starts):
        hi = n if k == len(starts) - 1 else w + m + stride
        out.append((w, lo, hi))
        lo = hi
    return out


def boundaries(n: int, L: int = 1024, stride: int = 512) -> np.ndarray:
    """First bin of every kept segment after the first: mu[b-1] and mu[b] come from two windows."""
    return np.array([lo for _, lo, _ in tiles(n, L, stride)[1:]], np.int64)


def _kept_len(n: int, ids) -> int:
    return n - (int(np.count_nonzero(ids < n)) if ids is not None and len(ids) else 0)


def common_lengths(tracks: dict, truth: dict, bl: dict, chroms) -> dict:
    """chrom -> bins every track and the truth share after blacklist deletion (eic_score.align:
    a gap of more than one bin to the truth is an error)."""
    out = {}
    for c in chroms:
        t = len(truth[c])
        ks = []
        for name, tr in tracks.items():
            k = _kept_len(len(tr[c]), bl.get(c))
            if abs(k - t) > 1:
                raise ValueError(f"{c}: {name} {k} vs truth {t} bins: different grids")
            ks.append(k)
        out[c] = min([t] + ks)
    return out


def bins(raw: dict, bl: dict, lens: dict, chroms) -> np.ndarray:
    """Blacklisted bins deleted, each chromosome cut to lens[c], concatenated, float64."""
    xs = []
    for c in chroms:
        x = np.asarray(raw[c])
        ids = bl.get(c)
        if ids is not None and len(ids):
            x = np.delete(x, ids[ids < len(x)])
        xs.append(np.asarray(x[:lens[c]], np.float64))
    return np.concatenate(xs)


def shift(raw: dict, lag: int, chroms) -> dict:
    """shifted[i] = raw[i - lag] within each chromosome, zero-filled at the ends."""
    out = {}
    for c in chroms:
        x = np.asarray(raw[c])
        y = np.zeros_like(x)
        if lag > 0:
            y[lag:] = x[:-lag]
        elif lag < 0:
            y[:lag] = x[-lag:]
        else:
            y[:] = x
        out[c] = y
    return out


# ---------------------------------------------------------------------------- measures
def measure(pred, floor, truth, mu, obs, bl, chroms=C.CHROMS23, uncapped=None,
            context=1024, stride=512) -> dict:
    """Every D1 measure of one track. All inputs are {chrom: array}; truth is blacklist-deleted.
    Returns {"decomposition": {...}, "lag_scan": {...}, "per_chrom": [...], "window_edge": {...}}."""
    tr = {"pred": pred, "floor": floor, "mu": mu, "obs": obs}
    if uncapped is not None:
        tr["uncapped"] = uncapped
    lens = common_lengths(tr, truth, bl, chroms)
    y = bins(truth, {}, lens, chroms)
    x = {k: bins(v, bl, lens, chroms) for k, v in tr.items()}
    P = C.pearson
    d = {
        "r_pred_truth": P(x["pred"], y),
        "r_floor_truth": P(x["floor"], y),
        "r_pred_floor": P(x["pred"], x["floor"]),
        "r_mu_obs": P(x["mu"], x["obs"]),
        "rlog_mu_obs": C.pearson_log1p(x["mu"], x["obs"]),
        "rlog_pred_truth": C.pearson_log1p(x["pred"], y),
        "rlog_floor_truth": C.pearson_log1p(x["floor"], y),
        "r_obs_truth": P(x["obs"], y),
        "sp_pred_truth": C.spearman_sub(x["pred"], y),
        "sp_floor_truth": C.spearman_sub(x["floor"], y),
        "r_uncapped_truth": P(x["uncapped"], y) if uncapped is not None else None,
    }
    d["share_lost_count"] = 1.0 - d["r_mu_obs"]
    d["share_lost_conversion"] = d["r_mu_obs"] - d["r_pred_floor"]
    d["n_bins"] = int(y.shape[0])

    # per chromosome (offsets into the shared bins)
    off = np.cumsum([0] + [lens[c] for c in chroms])
    pc = []
    for i, c in enumerate(chroms):
        s = slice(off[i], off[i + 1])
        xp, xf, yt = x["pred"][s], x["floor"][s], y[s]
        pc.append({"chrom": c, "r_pred_truth": P(xp, yt), "r_floor_truth": P(xf, yt),
                   "pred_all_zero": int(not np.any(xp)), "truth_all_zero": int(not np.any(yt)),
                   "pred_mean": float(xp.mean()), "truth_mean": float(yt.mean())})
    if "chrX" in chroms:
        k = chroms.index("chrX")
        keep = np.ones(y.shape[0], bool)
        keep[off[k]:off[k + 1]] = False
        rx, rfx = P(x["pred"][keep], y[keep]), P(x["floor"][keep], y[keep])
    else:
        rx = rfx = None
    nz = sum(r["pred_all_zero"] for r in pc)
    for r in pc:
        r.update(r_without_chrX=rx, r_floor_without_chrX=rfx, n_zero_filled_chroms=nz)

    # lag scan: the floor is the control
    lag = {}
    for name in ("pred", "floor"):
        for L in LAGS:
            xs = x[name] if L == 0 else bins(shift(tr[name], L, chroms), bl, lens, chroms)
            lag[f"r_{name}_lag_{'m' if L < 0 else 'p' if L > 0 else ''}{abs(L)}"] = P(xs, y)
    x.pop("uncapped", None)
    rp = [lag[f"r_pred_lag_{'m' if L < 0 else 'p' if L > 0 else ''}{abs(L)}"] for L in LAGS]
    rf = [lag[f"r_floor_lag_{'m' if L < 0 else 'p' if L > 0 else ''}{abs(L)}"] for L in LAGS]
    lag["best_lag_pred"] = LAGS[int(np.nanargmax(rp))]
    lag["best_lag_floor"] = LAGS[int(np.nanargmax(rf))]
    lag["gain_at_best_lag"] = float(np.nanmax(rp) - rp[LAGS.index(0)])

    # window edges (mu, obs as the control; no truth)
    num = {"mu": 0.0, "obs": 0.0}
    den = {"mu": 0.0, "obs": 0.0}
    nb = no = 0
    near = {}
    for c in chroms:
        n = min(len(mu[c]), len(obs[c]))
        b = boundaries(len(mu[c]), context, stride)
        b = b[b < n]
        isb = np.zeros(n - 1, bool)                    # diff index j is mu[j+1] - mu[j]
        isb[b - 1] = True
        for k, arr in (("mu", mu[c]), ("obs", obs[c])):
            dd = np.abs(np.diff(np.asarray(arr[:n], np.float64)))
            num[k] += dd[isb].sum()
            den[k] += dd[~isb].sum()
        nb += int(isb.sum())
        no += int((~isb).sum())
        m = np.zeros(len(mu[c]), bool)
        for bb in b:
            m[max(bb - EDGE_HALF, 0):bb + EDGE_HALF] = True
        near[c] = m
    nm = bins(near, bl, lens, chroms).astype(bool)
    def ratio(k):
        return (num[k] / nb) / (den[k] / no) if den[k] > 0 and nb and no else float("nan")
    we = {"context_bins": context, "stride_bins": stride, "n_boundaries": nb,
          "edge_jump_ratio": ratio("mu"), "edge_jump_ratio_obs": ratio("obs"),
          "r_mu_obs_edge": P(x["mu"][nm], x["obs"][nm]),
          "r_mu_obs_rest": P(x["mu"][~nm], x["obs"][~nm]),
          "n_edge_bins": int(nm.sum())}
    return {"decomposition": d, "lag_scan": lag, "per_chrom": pc, "window_edge": we}


# ---------------------------------------------------------------------------- columns
DECOMP = ["board", "track", "assay_code", "assay_class", "n_inputs", "n_same_class_inputs",
          "no_same_class_input", "r_pred_truth", "r_floor_truth", "r_pred_floor", "r_mu_obs",
          "rlog_mu_obs", "rlog_pred_truth", "rlog_floor_truth", "r_obs_truth", "sp_pred_truth",
          "sp_floor_truth", "r_uncapped_truth", "share_lost_count", "share_lost_conversion",
          "abs_diff_board"]
_LAGC = [f"r_{n}_lag_{'m' if L < 0 else 'p' if L > 0 else ''}{abs(L)}"
         for n in ("pred", "floor") for L in LAGS]
LAG = ["board", "track", "assay_code"] + _LAGC + ["best_lag_pred", "best_lag_floor",
                                                  "gain_at_best_lag"]
PERCHROM = ["board", "track", "assay_code", "chrom", "r_pred_truth", "r_floor_truth",
            "pred_all_zero", "truth_all_zero", "pred_mean", "truth_mean", "r_without_chrX",
            "r_floor_without_chrX", "n_zero_filled_chroms"]
EDGE = ["board", "track", "assay_code", "context_bins", "stride_bins", "n_boundaries",
        "edge_jump_ratio", "edge_jump_ratio_obs", "r_mu_obs_edge", "r_mu_obs_rest", "n_edge_bins"]
# medians per group; the paired bootstrap interval (common.paired_bootstrap) for the three below
MED = ["r_pred_truth", "r_floor_truth", "r_uncapped_truth", "r_obs_truth", "r_pred_floor",
       "r_mu_obs", "rlog_mu_obs", "rlog_pred_truth", "rlog_floor_truth", "sp_pred_truth",
       "sp_floor_truth", "share_lost_count", "share_lost_conversion", "gap_floor_minus_pred"]
BOOT = ["gap_floor_minus_pred", "share_lost_count", "share_lost_conversion"]


def fmt(v) -> str:
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return str(int(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return "nan" if np.isnan(v) else f"{float(v):.6g}"
    return str(v)


def write_tsv(path, cols, rows):
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r.get(c)) for c in cols) + "\n")
    tmp.replace(path)


def n_inputs_group(n):
    if n is None:
        return None
    return "1" if n <= 1 else "2-3" if n <= 3 else "4+"


def summarize(rows, key, groups=None):
    """One row per group of `key` (plus 'all'): n, medians of MED, bootstrap intervals of BOOT."""
    out = []
    keys = groups if groups is not None else sorted({key(r) for r in rows if key(r) is not None})
    for g in ["all"] + list(keys):
        sub = rows if g == "all" else [r for r in rows if key(r) == g]
        if not sub:
            continue
        o = {"group": g, "n": len(sub)}
        for m in MED:
            v = np.array([np.nan if r.get(m) is None else float(r[m]) for r in sub])
            o[f"med_{m}"] = float(np.nanmedian(v)) if np.any(~np.isnan(v)) else None
            if m in BOOT and np.any(~np.isnan(v)):
                _, lo, hi = C.paired_bootstrap(v)
                o[f"{m}_lo"], o[f"{m}_hi"] = lo, hi
        out.append(o)
    return out


def summary_cols():
    return ["group_by", "group", "n"] + [f"med_{m}" for m in MED] + \
        [f"{m}_{s}" for m in BOOT for s in ("lo", "hi")]


# ---------------------------------------------------------------------------- commands
def _row(a):
    rows = C.read_index(a.index, board=a.board, scored_only=True)
    if a.track:
        rows = [r for r in rows if r["track"] == a.track]
        return rows[0]
    return rows[a.task_id]


def cmd_track(a):
    r = _row(a)
    t0 = time.time()
    print(f"D1 {a.board} {r['track']}: loading", flush=True)
    truth = C.load_truth(r["truth_cache"], r["track"])
    pred = C.load_signal(r["pred_raw"])
    floor = C.load_signal(r["floor_raw"])
    unc = C.load_signal(r["uncapped_raw"]) if a.board == "blind" else None
    mu = C.load_counts(r["pred_counts"], "mu")
    obs = C.load_counts(r["obs_counts"], "mu")
    print(f"D1 loaded in {time.time() - t0:.0f} s; measuring", flush=True)
    m = measure(pred, floor, truth, mu, obs, C.blacklist(), C.CHROMS23, uncapped=unc,
                context=a.context, stride=a.stride)
    d = m["decomposition"]
    d["abs_diff_board"] = (abs(d["r_pred_truth"] - r["board_gwcorr"])
                           if r["board_gwcorr"] is not None else None)
    d["abs_diff_floor_board"] = (abs(d["r_floor_truth"] - r["floor_board_gwcorr"])
                                 if r["floor_board_gwcorr"] is not None else None)
    nsc = r["n_same_class_inputs"]
    meta = {"board": a.board, "track": r["track"], "assay_code": r["assay_code"],
            "assay_name": r["assay_name"], "assay_class": r["assay_class"],
            "n_inputs": r["n_inputs"], "n_same_class_inputs": nsc,
            "no_same_class_input": None if nsc is None else int(nsc == 0)}
    m["meta"] = meta
    out = Path(a.out) / "parts"
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / f"{r['track']}.json.tmp"
    tmp.write_text(json.dumps(m, default=lambda v: v.item() if hasattr(v, "item") else str(v)))
    tmp.replace(out / f"{r['track']}.json")
    print(f"D1 {r['track']}: r_pred_truth {d['r_pred_truth']:.6f} board {r['board_gwcorr']} "
          f"abs diff {d['abs_diff_board']:.2e}; done in {time.time() - t0:.0f} s", flush=True)
    return 0


def collect(parts_dir, board, out_dir, expected=None):
    """Write the six tables of one board from parts/<track>.json. Returns the missing tracks."""
    sx = SUFFIX[board]
    parts = sorted(Path(parts_dir).glob("*.json"))
    dec, lag, pc, we = [], [], [], []
    for p in parts:
        m = json.loads(p.read_text())
        meta = m["meta"]
        d = dict(meta, **m["decomposition"])
        d["gap_floor_minus_pred"] = d["r_floor_truth"] - d["r_pred_truth"]
        dec.append(d)
        lag.append(dict(meta, **m["lag_scan"]))
        pc.extend(dict(meta, **r) for r in m["per_chrom"])
        we.append(dict(meta, **m["window_edge"]))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / f"decomposition_{sx}.tsv", DECOMP, dec)
    write_tsv(out / f"lag_scan_{sx}.tsv", LAG, lag)
    write_tsv(out / f"per_chrom_{sx}.tsv", PERCHROM, pc)
    write_tsv(out / f"window_edge_{sx}.tsv", EDGE, we)
    by_assay = [dict(o, group_by="assay_code") for o in summarize(dec, lambda r: r["assay_code"])]
    by_class = [dict(o, group_by="assay_class") for o in
                summarize(dec, lambda r: r["assay_class"])][1:]
    write_tsv(out / f"decomposition_by_assay_{sx}.tsv", summary_cols(), by_assay + by_class)
    by_n = [dict(o, group_by="n_inputs") for o in
            summarize(dec, lambda r: n_inputs_group(r["n_inputs"]), ["1", "2-3", "4+"])]
    by_s = [dict(o, group_by="no_same_class_input") for o in
            summarize(dec, lambda r: r["no_same_class_input"], [0, 1])][1:]
    write_tsv(out / f"decomposition_by_inputs_{sx}.tsv", summary_cols(), by_n + by_s)
    have = {p.stem for p in parts}
    return [t for t in (expected or []) if t not in have]


def cmd_collect(a):
    exp = [r["track"] for r in C.read_index(a.index, board=a.board, scored_only=True)]
    missing = collect(Path(a.out) / "parts", a.board, a.out, exp)
    print(f"D1 collect {a.board}: {len(exp) - len(missing)} of {len(exp)} tracks"
          + (f"; missing {' '.join(missing)}" if missing else ""))
    return 1 if missing else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 D1 decomposition")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("track")
    p.add_argument("--index", required=True)
    p.add_argument("--board", required=True, choices=list(SUFFIX))
    p.add_argument("--task-id", type=int, default=0)
    p.add_argument("--track")
    p.add_argument("--out", required=True)
    p.add_argument("--context", type=int, default=1024)    # run.json context_bins
    p.add_argument("--stride", type=int, default=512)      # predict.py default; no job passed it
    p.set_defaults(fn=cmd_track)
    p = sp.add_parser("collect")
    p.add_argument("--index", required=True)
    p.add_argument("--board", required=True, choices=list(SUFFIX))
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
