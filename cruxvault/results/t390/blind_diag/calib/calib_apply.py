#!/usr/bin/env python3
"""Calibration map of a scored blind -log10 p track, then the board's own scoring (t390 issue 72, Nibi).

  python calib_apply.py <arm> <code root> <src dir> <cov.tsv> <out> <exp> [<maps.tsv>]

  <src dir>/<exp>/<exp>.npy is the scored raw track of a board (challenge .npy, raw 25 bp grid).
  arms (no blind truth enters any of them):
    avgq      rank-preserving map onto the blind Average track's marginal (AVG/<exp>.bigwig), genome-
              wide over the scorer's grid (23 chromosomes, blacklist bins deleted, as eic_score does).
              Ties keep the average rank (eic_score.rank_average). Value v of rank r among n bins ->
              the Average's sorted values at quantile (r - 1) / (n - 1), linear between them. The map
              is a function of the value, so it is also applied to the blacklisted bins (np.interp over
              the distinct values; flat outside their range); the scorer deletes those bins anyway.
    self      the avgq code path with the track's own marginal as the reference: an identity map, to
              check that the path reproduces the raw board's scores.
    valiso    np.interp(v, x, y) with the per-assay isotonic map of <maps.tsv> (calib_valfit.py,
              fitted on validation tracks and validation truth only).
  Then the scorer's own steps (score_entry.py): score on MOESM2; peaks called on the mapped track,
  QN with Max's per-assay reference, score on MOESM4. -> <out>/raw, peaks, qn, scores (board layout,
  so `score_entry.py collect` and board_stats.py run on <out> unchanged).
"""
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

AVG = Path("/project/def-maxwl/mforooz/EIC_REPRO/inputs/average_test")   # team 100, the Average

arm, code, src, cov_path, out, exp = sys.argv[1:7]
sys.path.insert(0, f"{code}/tools/eic_entry")
import score_entry as SE  # noqa: E402
E, LP = SE.E, SE.LP
out = Path(out)
t0 = time.time()
bl = E.load_blacklist_bins(E.asset_dir())
src_npy = Path(src) / exp / f"{exp}.npy"
m = {c: np.asarray(v, np.float32) for c, v in np.load(src_npy, allow_pickle=True)[()].items()}
CH = E.CHROMS
mb = np.concatenate([E.apply_blacklist(m[c], bl.get(c)) for c in CH]).astype(np.float64)
info = dict(arm=arm, source=str(src_npy), n_scored_bins=int(mb.size))

if arm in ("avgq", "self"):
    if arm == "avgq":
        a = E.bin_bigwig(str(AVG / f"{exp}.bigwig"), CH)
        ref = np.concatenate([E.apply_blacklist(a[c][: len(m[c])], bl.get(c)) for c in CH]).astype(np.float64)
        info["reference"] = str(AVG / f"{exp}.bigwig")
        del a
    else:
        ref = mb.copy()
        info["reference"] = "self (identity check)"
    u, cnt = np.unique(mb, return_counts=True)
    start = np.r_[0, np.cumsum(cnt)[:-1]].astype(np.float64)       # 0-based first rank of each value
    r = start + (cnt + 1) / 2.0                                     # average rank, 1-based
    rs = np.sort(ref)
    pos = (r - 1) if rs.size == mb.size else (r - 1) / (mb.size - 1) * (rs.size - 1)
    fu = np.interp(pos, np.arange(rs.size, dtype=np.float64), rs)
    knots_x, knots_y = u, fu
    info.update(n_ref_bins=int(rs.size), n_distinct_values=int(u.size),
                ref_quantiles={k: float(np.quantile(rs, p)) for k, p in
                               (("q50", .5), ("q90", .9), ("q99", .99), ("q999", .999))})
    del rs, ref
elif arm == "valiso":
    maps = sys.argv[7]
    assay = exp[3:]
    with open(maps) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["assay"] == assay]
    if not rows:
        raise SystemExit(f"{exp}: no validation map for assay {assay}")
    knots_x = np.array([float(r["x"]) for r in rows])
    knots_y = np.array([float(r["y"]) for r in rows])
    info.update(maps=maps, assay=assay, n_knots=len(rows))
else:
    raise SystemExit(f"unknown arm {arm}")

y = {c: np.interp(m[c].astype(np.float64), knots_x, knots_y).astype(np.float32) for c in CH}
yb = np.concatenate([E.apply_blacklist(y[c], bl.get(c)) for c in CH]).astype(np.float64)
info.update(before={k: float(np.quantile(mb, p)) for k, p in (("q50", .5), ("q90", .9), ("q99", .99), ("q999", .999))},
            after={k: float(np.quantile(yb, p)) for k, p in (("q50", .5), ("q90", .9), ("q99", .99), ("q999", .999))},
            mean_before=float(mb.mean()), mean_after=float(yb.mean()),
            max_abs_change=float(np.max(np.abs(yb - mb))))
del mb, yb

dst = out / "raw" / exp / f"{exp}.npy"
LP.save_track(dst, y)
meta = json.loads(Path(str(src_npy) + ".json").read_text())     # keeps lambda_source for collect
meta["calibration"] = info
LP.write_json(str(dst) + ".json", meta)
print(json.dumps(info), flush=True)

cov = SE.read_cov(cov_path, exp)
SE.score(out, "moesm2", exp, dst)
(out / "peaks").mkdir(parents=True, exist_ok=True)
qnp = out / "qn" / exp / f"{exp}.npy"
SE.qn(dst, cov, out / "peaks" / f"{exp}.bed", qnp)
SE.score(out, "moesm4", exp, qnp)
print(f"{exp} {arm} done in {time.time() - t0:.0f}s", flush=True)
