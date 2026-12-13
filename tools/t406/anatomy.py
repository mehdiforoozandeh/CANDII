"""t406 D2 track anatomy: is the prediction over-smoothed, too low at peaks, or wrong in peak
position? Compares the shape of the predicted, floor and truth -log10 p tracks on the bins gwcorr
sees (common.scorer_bins).

Per track (`track` subcommand, one array task per scored index row), for pred, floor and truth
where it applies:
  q50 q90 q99 q999 max          quantiles of the track
  acf_halfwidth                 first lag (1..400 bins) where the autocorrelation falls under 0.5;
                                pooled over chromosomes, never across a chromosome boundary;
                                401 means "not reached by lag 400" (censored; medians stay valid)
  top1_ratio top01_ratio        mean of the track in the truth's top 1 % / 0.1 % bins over the
                                truth's mean there (truth: 1 by definition, not written)
  r_in_peaks r_in_background    Pearson with the truth inside / outside the truth's top 1 % bins
  top1_recall                   share of the truth's top 1 % bins in the track's own top 1 %
  cov_share_top1                share of the Pearson covariance with the truth carried by the
  cov_share_top100bins          truth's top 1 % bins / its 100 highest bins (copy-number loci)
  r_winsor999                   gwcorr after both tracks are clipped at their own q99.9
  r                             gwcorr on these bins (pred_r is compared with the board value)
Validation only, an oracle upper bound for any height recalibration:
  pred_r_after_monotone_oracle  gwcorr after quantile matching the prediction onto the truth of
                                the same track (tie blocks of the prediction get their mean)

BLIND RULE (plan, FAIRNESS): on blind the tracks are the capped entry, the floor and the truth,
measured descriptively; the oracle is refused there. Blind and validation tables are separate
files (`*_blind.tsv`, `*_val.tsv`).

    python -m tools.t406.anatomy track --index tracks.tsv --board validation --task 0 --out DIR
    python -m tools.t406.anatomy aggregate --index tracks.tsv --board validation --out DIR
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
import time
from pathlib import Path

import numpy as np

from tools.t406 import common as C

QUANTS = (("q50", 50.0), ("q90", 90.0), ("q99", 99.0), ("q999", 99.9))
ACF_MAX_LAG = 400
TAG = {"blind": "blind", "validation": "val"}
PEAK_MEASURES = ("top1_ratio", "top01_ratio", "r_in_peaks", "r_in_background", "top1_recall",
                 "cov_share_top1", "cov_share_top100bins", "r_winsor999", "r")
SHAPE_MEASURES = tuple(q for q, _ in QUANTS) + ("max", "acf_halfwidth")
ORACLE = "r_after_monotone_oracle"


# ---------------------------------------------------------------------------- measures
def top_idx(x, frac=None, k=None) -> np.ndarray:
    """Indices of the k (or round(frac * n), at least 1) largest values of x."""
    n = x.shape[0]
    if k is None:
        k = max(1, int(round(frac * n)))
    k = min(k, n)
    return np.argpartition(x, n - k)[n - k:]


def acf_halfwidth(chunks, thresh=0.5, max_lag=ACF_MAX_LAG) -> int:
    """First lag in 1..max_lag where the pooled autocorrelation is under `thresh`; max_lag + 1
    when it never is. `chunks` is a list of 1-d arrays (one per chromosome); the mean and the
    variance are global, and lag products never cross a chunk boundary."""
    chunks = [np.asarray(c, np.float64) for c in chunks]
    n = sum(c.shape[0] for c in chunks)
    mu = sum(c.sum() for c in chunks) / n
    d = [c - mu for c in chunks]
    var = sum(np.dot(c, c) for c in d) / n
    if not var > 0:
        return max_lag + 1
    for k in range(1, max_lag + 1):
        s, m = 0.0, 0
        for c in d:
            if c.shape[0] > k:
                s += np.dot(c[:-k], c[k:])
                m += c.shape[0] - k
        if m == 0 or s / m / var < thresh:
            return k
    return max_lag + 1


def monotone_oracle(x, t) -> float:
    """gwcorr after the quantile-matching map of x onto t (validation only). Bins of x with equal
    values get the mean of their matched truth values, so the map is a function of x."""
    x = np.asarray(x, np.float64)
    order = np.argsort(x, kind="stable")
    xs = x[order]
    ts = np.sort(np.asarray(t, np.float64))
    n = x.shape[0]
    new = np.empty(n, bool)
    new[0] = True
    np.not_equal(xs[1:], xs[:-1], out=new[1:])
    starts = np.flatnonzero(new)
    cs = np.r_[0.0, np.cumsum(ts)]
    ends = np.r_[starts[1:], n]
    block_mean = (cs[ends] - cs[starts]) / (ends - starts)
    m = np.empty(n, np.float64)
    m[order] = block_mean[np.cumsum(new) - 1]
    return C.pearson(m, t)


def peak_measures(x, t, tt) -> dict:
    """Measures of track x against truth t; `tt` holds the truth's precomputed index sets."""
    out = {}
    top1, top01, top100, in1 = tt["top1"], tt["top01"], tt["top100"], tt["in1"]
    out["top1_ratio"] = float(x[top1].mean() / tt["t_top1_mean"])
    out["top01_ratio"] = float(x[top01].mean() / tt["t_top01_mean"])
    out["r_in_peaks"] = C.pearson(x[in1], t[in1])
    out["r_in_background"] = C.pearson(x[~in1], t[~in1])
    own = np.zeros(x.shape[0], bool)
    own[top_idx(x, k=top1.shape[0])] = True
    out["top1_recall"] = float(own[top1].mean())
    p = (x - x.mean()) * tt["dt"]
    tot = p.sum()
    out["cov_share_top1"] = float(p[top1].sum() / tot) if tot != 0 else float("nan")
    out["cov_share_top100bins"] = float(p[top100].sum() / tot) if tot != 0 else float("nan")
    del p
    out["r_winsor999"] = C.pearson(np.minimum(x, np.percentile(x, 99.9)), tt["t_winsor"])
    out["r"] = C.pearson(x, t)
    return out


def shape_measures(chunks, flat) -> dict:
    qs = np.percentile(flat, [q for _, q in QUANTS])
    out = {name: float(v) for (name, _), v in zip(QUANTS, qs)}
    out["max"] = float(flat.max())
    out["acf_halfwidth"] = acf_halfwidth(chunks)
    return out


def truth_sets(t) -> dict:
    top1 = top_idx(t, frac=0.01)
    top01 = top_idx(t, frac=0.001)
    in1 = np.zeros(t.shape[0], bool)
    in1[top1] = True
    return {"top1": top1, "top01": top01, "top100": top_idx(t, k=100), "in1": in1,
            "t_top1_mean": float(t[top1].mean()), "t_top01_mean": float(t[top01].mean()),
            "dt": t - t.mean(), "t_winsor": np.minimum(t, np.percentile(t, 99.9))}


def anatomy(tracks: dict, truth_chunks: list, oracle: bool) -> dict:
    """`tracks` maps a name (pred, floor) to a list of per-chromosome arrays aligned with
    `truth_chunks`. Returns {'<name>_<measure>': value}."""
    t = np.concatenate(truth_chunks).astype(np.float64)
    tt = truth_sets(t)
    row = {f"truth_{k}": v for k, v in shape_measures(truth_chunks, t).items()}
    for name, chunks in tracks.items():
        x = np.concatenate(chunks).astype(np.float64)
        for k, v in shape_measures(chunks, x).items():
            row[f"{name}_{k}"] = v
        for k, v in peak_measures(x, t, tt).items():
            row[f"{name}_{k}"] = v
        if oracle and name == "pred":
            row[f"pred_{ORACLE}"] = monotone_oracle(x, t)
    return row


def columns(oracle: bool) -> list[str]:
    cols = ["board", "track", "assay_code", "assay_class", "n_inputs", "n_bins"]
    for name in ("pred", "floor", "truth"):
        cols += [f"{name}_{m}" for m in SHAPE_MEASURES]
    for name in ("pred", "floor"):
        cols += [f"{name}_{m}" for m in PEAK_MEASURES]
    if oracle:
        cols.append(f"pred_{ORACLE}")
    cols += ["board_gwcorr", "abs_diff_board"]
    return cols


# ---------------------------------------------------------------------------- loading
def aligned(row, bl=None) -> tuple[dict, list]:
    """Per-chromosome pred, floor and truth on the scorer's bins, cut to a common length."""
    truth = C.load_truth(row["truth_cache"], row["track"])
    raws = {"pred": C.load_signal(row["pred_raw"]), "floor": C.load_signal(row["floor_raw"])}
    tracks = {k: [] for k in raws}
    tchunks = []
    for c in C.CHROMS23:
        xs = {k: C.scorer_bins(v, {c: truth[c]}, bl=bl, chroms=[c]) for k, v in raws.items()}
        L = min(min(x.shape[0] for x, _ in xs.values()), truth[c].shape[0])
        for k, (x, _) in xs.items():
            tracks[k].append(x[:L])
        tchunks.append(np.asarray(truth[c][:L], np.float64))
    return tracks, tchunks


def fmt(v) -> str:
    if v is None:
        return ""
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return "nan" if math.isnan(v) else repr(float(v))
    return str(v)


def write_tsv(path, cols, rows):
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r.get(c)) for c in cols) + "\n")
    tmp.replace(path)


# ---------------------------------------------------------------------------- commands
def cmd_track(a):
    rows = C.read_index(a.index, board=a.board, scored_only=True)
    r = rows[a.task]
    oracle = a.board == "validation"          # BLIND RULE: never an oracle on blind truth
    t0 = time.time()
    tracks, tchunks = aligned(r)
    print(f"{r['board']} {r['track']}: loaded {sum(c.shape[0] for c in tchunks)} bins "
          f"in {time.time() - t0:.0f} s", flush=True)
    row = anatomy(tracks, tchunks, oracle)
    row.update(board=r["board"], track=r["track"], assay_code=r["assay_code"],
               assay_class=r["assay_class"], n_inputs=r["n_inputs"],
               n_bins=sum(c.shape[0] for c in tchunks), board_gwcorr=r["board_gwcorr"])
    if r["board_gwcorr"] is not None:
        row["abs_diff_board"] = abs(row["pred_r"] - r["board_gwcorr"])
    out = Path(a.out) / "rows"
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / f"{TAG[a.board]}_{r['track']}.tsv", columns(oracle), [row])
    print(f"{r['track']}: pred_r {row['pred_r']:.4f} board {fmt(r['board_gwcorr'])} "
          f"in {time.time() - t0:.0f} s", flush=True)
    return 0


def read_rows(path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def by_assay(rows, oracle: bool) -> tuple[list[str], list[dict]]:
    """Long table: per assay (and 'all') and measure, the medians of pred, floor and truth, and
    the paired bootstrap of pred - floor over tracks (common.paired_bootstrap)."""
    def num(r, c):
        v = r.get(c, "")
        return float(v) if v not in ("", None) else float("nan")

    measures = list(SHAPE_MEASURES) + list(PEAK_MEASURES) + ([ORACLE] if oracle else [])
    groups = sorted({r["assay_code"] for r in rows}) + ["all"]
    out = []
    for g in groups:
        sub = rows if g == "all" else [r for r in rows if r["assay_code"] == g]
        for m in measures:
            o = {"assay_code": g, "measure": m, "n_tracks": len(sub)}
            vals = {}
            for name in ("pred", "floor", "truth"):
                c = f"{name}_{m}"
                if c in sub[0]:
                    vals[name] = np.array([num(r, c) for r in sub])
                    o[f"median_{name}"] = float(np.nanmedian(vals[name]))
            if "pred" in vals and "floor" in vals:
                med, lo, hi = C.paired_bootstrap(vals["pred"] - vals["floor"])
                o.update(median_pred_minus_floor=med, boot_lo=lo, boot_hi=hi,
                         effect=int(lo > 0 or hi < 0))
            out.append(o)
    cols = ["assay_code", "measure", "n_tracks", "median_pred", "median_floor", "median_truth",
            "median_pred_minus_floor", "boot_lo", "boot_hi", "effect"]
    return cols, out


def cmd_aggregate(a):
    tag = TAG[a.board]
    want = [r["track"] for r in C.read_index(a.index, board=a.board, scored_only=True)]
    oracle = a.board == "validation"
    rows, missing = [], []
    for tr in want:
        p = Path(a.out) / "rows" / f"{tag}_{tr}.tsv"
        if p.is_file():
            rows += read_rows(p)
        else:
            missing.append(tr)
    if not rows:
        raise SystemExit("no per-track rows")
    write_tsv(Path(a.out) / f"anatomy_{tag}.tsv", columns(oracle), rows)
    cols, agg = by_assay(rows, oracle)
    write_tsv(Path(a.out) / f"anatomy_by_assay_{tag}.tsv", cols, agg)
    print(f"aggregate {a.board}: {len(rows)} of {len(want)} tracks"
          + (f"; missing {' '.join(missing)}" if missing else ""), flush=True)
    return 0 if not missing else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 D2 track anatomy")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("track")
    p.add_argument("--index", required=True)
    p.add_argument("--board", required=True, choices=["blind", "validation"])
    p.add_argument("--task", type=int, required=True, help="0-based scored row of the board")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_track)
    p = sp.add_parser("aggregate")
    p.add_argument("--index", required=True)
    p.add_argument("--board", required=True, choices=["blind", "validation"])
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_aggregate)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
