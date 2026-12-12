"""t406 shared loaders and statistics (numpy and h5py only).

The track readers wrap the frozen t399 scorer at /scratch/mforooz/t399/entry/code (read, never
edited): `ladder_probe.load_track_raw`, `eic_score.load_truth`, `eic_score.load_blacklist_bins`,
`score_entry._control`'s counts.h5 layouts. On a cluster this module puts `<code>/tools` and
`<code>/tools/eic_entry` on sys.path. Where the frozen code is absent (the laptop tests), the .npy
and cache readers fall back to the same few lines of numpy.

The bins gwcorr sees (`eic_score._score_exp`): the prediction on the raw ceil(len / 25) grid,
blacklisted bins deleted (`apply_blacklist`, not masked), then prediction and blacklist-deleted
truth cut to their common length per chromosome (`align`; more than one bin apart is an error),
then all 23 chromosomes concatenated, float64, `np.corrcoef`. `scorer_bins` does exactly that.

    python -m tools.t406.common selfcheck --index cruxvault/results/t406/tracks.tsv --track C19M22
"""
from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path

import numpy as np

FROZEN = Path("/scratch/mforooz/t399/entry/code")
if FROZEN.is_dir():
    for _p in (FROZEN / "tools" / "eic_entry", FROZEN / "tools"):
        if str(_p) not in sys.path:
            sys.path.insert(0, str(_p))

CHROMS23 = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
QNORM_CACHE = "/scratch/mforooz/onion/eic/score_cache/qnorm"   # blind MOESM4 truth cache (Nibi)

_INT = ("n_inputs", "n_same_class_inputs", "scored", "depth_reads", "extsize",
        "control_depth_reads", "control_extsize")
_FLOAT = ("board_gwcorr", "floor_board_gwcorr")


def cluster() -> str:
    """'fir' or 'nibi', by the hostname test of tools/t399/run_score.sh."""
    host = subprocess.run(["hostname", "-f"], capture_output=True, text=True).stdout
    return "fir" if "fir" in host else "nibi"


def _frozen():
    """(ladder_probe, eic_score) from the frozen scorer, or (None, None) when it is absent."""
    if not FROZEN.is_dir():
        return None, None
    import ladder_probe as LP          # sets up the candi stubs; imports onion_eval.eic_score
    return LP, LP.E


# ---------------------------------------------------------------------------- index
def read_index(path, board=None, scored_only=True) -> list[dict]:
    """Rows of tracks.tsv; integer and float columns converted, '' -> None."""
    out = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for k in _INT:
                r[k] = int(r[k]) if r[k] not in ("", None) else None
            for k in _FLOAT:
                r[k] = float(r[k]) if r[k] not in ("", None) else None
            for k, v in r.items():
                if v == "":
                    r[k] = None
            if board is not None and r["board"] != board:
                continue
            if scored_only and not r["scored"]:
                continue
            out.append(r)
    return out


# ---------------------------------------------------------------------------- readers
def load_signal(path, chroms=CHROMS23) -> dict:
    """{chrom: float32} on the raw ceil grid, no blacklist deletion (ladder_probe.load_track_raw)."""
    LP, _ = _frozen()
    if LP is not None:
        return LP.load_track_raw(path, chroms)
    d = np.load(str(path), allow_pickle=True)[()]                    # the .npy branch, verbatim
    return {c: np.asarray(d[c], np.float32) for c in chroms}


def load_truth(cache, track) -> dict:
    """{chrom: float32}, blacklist-deleted, from a score cache (eic_score.load_truth)."""
    _, E = _frozen()
    if E is not None:
        return E.load_truth(cache, track)
    return {c: np.load(Path(cache) / "truth" / track / f"{c}.npy") for c in CHROMS23}


def load_counts(h5_path, group="mu", chroms=CHROMS23) -> dict:
    """{chrom: float64} from a predict.py counts/<track>.h5 (`group`/<chrom>, e.g. mu or n), or
    from a store counts.h5 with one dataset per chromosome at the root (score_entry._control)."""
    import h5py
    with h5py.File(h5_path, "r") as f:
        g = f[group] if group in f else f
        return {c: g[c][:].astype(np.float64) for c in chroms}


_BL = None


def blacklist() -> dict:
    """chrom -> sorted blacklisted bin ids (eic_score.load_blacklist_bins on the scorer's assets)."""
    global _BL
    if _BL is None:
        _, E = _frozen()
        if E is None:
            raise RuntimeError("the frozen scorer is absent; pass bl= explicitly")
        _BL = E.load_blacklist_bins(E.asset_dir())
    return _BL


# ---------------------------------------------------------------------------- bins
def flat(track_dict, chroms=CHROMS23) -> np.ndarray:
    """All chromosomes concatenated in `chroms` order, float64."""
    return np.concatenate([np.asarray(track_dict[c], np.float64) for c in chroms])


def scorer_bins(raw, truth=None, bl=None, chroms=CHROMS23):
    """(x, y): the bins gwcorr sees, float64, concatenated in `chroms` order.

    `raw` is a track on the raw ceil grid (load_signal, or a counts track of the same grid). Its
    blacklisted bins are deleted; with `truth` (load_truth: already blacklist-deleted) both are cut
    to their common length per chromosome, and a gap of more than one bin raises, as
    eic_score.align. Without truth, y is None and x is only blacklist-deleted.
    """
    bl = blacklist() if bl is None else bl
    xs, ys = [], []
    for c in chroms:
        x = np.asarray(raw[c])
        ids = bl.get(c)
        if ids is not None and len(ids):
            x = np.delete(x, ids[ids < len(x)])
        if truth is not None:
            t = np.asarray(truth[c])
            if abs(x.shape[0] - t.shape[0]) > 1:
                raise ValueError(f"{c}: prediction {x.shape[0]} vs truth {t.shape[0]} bins: "
                                 "different grids")
            L = min(x.shape[0], t.shape[0])
            x, t = x[:L], t[:L]
            ys.append(t.astype(np.float64))
        xs.append(x.astype(np.float64))
    return np.concatenate(xs), (np.concatenate(ys) if truth is not None else None)


# ---------------------------------------------------------------------------- statistics
def pearson(x, y) -> float:
    """Pearson r with float64 accumulation."""
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    dx = x - x.mean()
    dy = y - y.mean()
    den = np.sqrt(np.dot(dx, dx) * np.dot(dy, dy))
    return float(np.dot(dx, dy) / den) if den > 0 else float("nan")


def pearson_log1p(x, y) -> float:
    return pearson(np.log1p(np.asarray(x, np.float64)), np.log1p(np.asarray(y, np.float64)))


def _ranks(x):
    """Tie-aware average ranks, 1-based (eic_score.rank_average)."""
    n = x.shape[0]
    order = np.argsort(x, kind="stable")
    xs = x[order]
    isnew = np.empty(n, bool)
    isnew[0] = True
    np.not_equal(xs[1:], xs[:-1], out=isnew[1:])
    starts = np.flatnonzero(isnew)
    ends = np.r_[starts[1:], n]
    avg = (starts + ends - 1) * 0.5 + 1.0
    out = np.empty(n, np.float64)
    out[order] = avg[np.cumsum(isnew) - 1]
    return out


def spearman_sub(x, y, n=5_000_000, seed=0) -> float:
    """Spearman r on a random subsample of n bins (all bins when there are n or fewer)."""
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    if x.shape[0] > n:
        idx = np.sort(np.random.default_rng(seed).choice(x.shape[0], n, replace=False))
        x, y = x[idx], y[idx]
    return pearson(_ranks(x), _ranks(y))


def paired_bootstrap(delta, n_boot=10_000, seed=0) -> tuple[float, float, float]:
    """(median of delta, 2.5 % and 97.5 % points of the medians of n_boot resamples of the tracks
    with replacement). The run's only noise estimate (plan, rule NOISE)."""
    d = np.asarray(delta, np.float64)
    d = d[~np.isnan(d)]
    rng = np.random.default_rng(seed)
    meds = np.median(d[rng.integers(0, d.shape[0], size=(n_boot, d.shape[0]))], axis=1)
    lo, hi = np.percentile(meds, [2.5, 97.5])
    return float(np.median(d)), float(lo), float(hi)


# ---------------------------------------------------------------------------- selfcheck
def cmd_selfcheck(a):
    rows = [r for r in read_index(a.index, scored_only=False) if r["track"] == a.track]
    if a.board:
        rows = [r for r in rows if r["board"] == a.board]
    if len(rows) != 1:
        raise SystemExit(f"{a.track}: {len(rows)} index rows (need 1; pass --board)")
    r = rows[0]
    x, y = scorer_bins(load_signal(r["pred_raw"]), load_truth(r["truth_cache"], r["track"]))
    ours, board = pearson(x, y), r["board_gwcorr"]
    d = abs(ours - board)
    ok = d <= 0.002
    print(f"selfcheck {r['board']} {r['track']}: gwcorr ours {ours:.6f} board {board:.6f} "
          f"abs diff {d:.2e} over {x.shape[0]} bins -> {'OK' if ok else 'FAIL'} (tolerance 0.002)")
    return 0 if ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 shared loaders")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("selfcheck")
    p.add_argument("--index", required=True)
    p.add_argument("--track", required=True)
    p.add_argument("--board", choices=["blind", "validation"])
    p.set_defaults(fn=cmd_selfcheck)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
