"""Headroom on the validation board: noise ceiling, our predictions and the plain average, pooled.

Runs on Fir (CPU), pilot chromosomes chr1, chr8, chr21, one validation target per call:

    python headroom.py <task index into targets.tsv> <out dir>

Tracks compared, each on the challenge 25 bp grid, -log10 p, blacklisted bins removed:
  truth       the organizers' validation bigWig, binned by the frozen scorer (score cache)
  model       the 3-seed average core, rendered by tools.t434.recipe.render at the target's recorded
              processing, control "mixed", no ceiling, then shrunk with the rho and mean the
              share-1.0 board run used (its raw json), i.e. the share-1.0 board track
  blend025    the same at model share 0.25 (fusion.blend_v with the target's ridge), rho and mean
              from the share-0.25 board run's raw json
  average     per-bin mean of the round-1 training bigWigs of the target's assay (score_entry
              cmd_average's rule), i.e. the challenge's Average baseline
  observed    our own reprocessing of the target's reads (extension counts, counts.h5), rendered
              with the frozen signal_from_counts and the observed control counts
  half1/half2 the two pseudoreplicate halves of those reads (pr1.h5, pr2.h5), each scaled up to the
              full read count (x n_lines(all) / n_lines(half)) and rendered like `observed`

Pairs scored: each of model, blend025, average, observed, half1 against truth; half1 against half2.
Scales: 25 bp, 200 bp, 1 kb, 5 kb (mean over windows of 1, 8, 40, 200 bins on the raw grid; a
window is kept when at least half of its bins are scored, blacklisted bins are left out of means).
Measures: Pearson r, Spearman rho, mean squared error, and the variances of both tracks.
"""
from __future__ import annotations

import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

from tools.t434 import recipe as R
from tools.t434 import fusion as FU
from tools.t406 import common as C

CHROMS = ["chr1", "chr8", "chr21"]
SCALES = {"25bp": 1, "200bp": 8, "1kb": 40, "5kb": 200}
W = Path("/scratch/mforooz/t434/valboard")
STORE = Path("/scratch/mforooz/t434/cores")
RIDGE = W / "cores_late/_ridge/base_mm_nd_trainonly/val"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
TRUTH_CACHE = "/scratch/mforooz/eicx/val/score_cache"
SWEEP = Path("/scratch/mforooz/t434/capsweep")
TRAIN_BW = Path("/project/def-maxwl/mforooz/DATA_EIC_SYNAPSE/training_data")
RUN = "base_mm_nd_trainonly"
NOBL = np.zeros(0, np.int64)
COLS = ["track", "assay", "assay_class", "group", "scale", "pair", "n", "pearson", "spearman",
        "mse", "var_pred", "var_ref", "mean_pred", "mean_ref"]


def log(m):
    print(f"[headroom {time.strftime('%H:%M:%S')}] {m}", flush=True)


def ext_dir(measurement_id):
    return Path("/scratch/mforooz/onion/measurements_ext") / measurement_id


def full_grid(compact, ids, L):
    """Scored bins (blacklist deleted) put back on a raw grid of length L, NaN elsewhere."""
    keep = np.ones(L, bool)
    keep[ids[ids < L]] = False
    pos = np.flatnonzero(keep)
    k = min(len(pos), len(compact))
    out = np.full(L, np.nan)
    out[pos[:k]] = np.asarray(compact[:k], np.float64)
    return out


def masked(raw, ids, L):
    x = np.full(L, np.nan)
    k = min(L, len(raw))
    x[:k] = np.asarray(raw[:k], np.float64)
    x[ids[ids < L]] = np.nan
    return x


def pool(x, w):
    if w == 1:
        return x
    n = len(x) // w
    b = x[: n * w].reshape(n, w)
    ok = np.isfinite(b)
    cnt = ok.sum(1)
    s = np.where(ok, b, 0.0).sum(1)
    out = np.full(n, np.nan)
    good = cnt * 2 >= w
    out[good] = s[good] / cnt[good]
    return out


def measures(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    vx, vy = float(x.var()), float(y.var())
    r = float(np.corrcoef(x, y)[0, 1]) if vx > 0 and vy > 0 else float("nan")
    s = float(np.corrcoef(rankdata(x), rankdata(y))[0, 1]) if vx > 0 and vy > 0 else float("nan")
    return dict(n=int(m.sum()), pearson=r, spearman=s, mse=float(np.mean((x - y) ** 2)),
                var_pred=vx, var_ref=vy, mean_pred=float(x.mean()), mean_ref=float(y.mean()))


def board_json(w, track):
    p = SWEEP / f"w_{w}" / "raw" / track / f"{track}.npy.json"
    return json.loads(p.read_text())


def render_model(core, proc, cell, avg, js, ridge_h5=None, d=None, weight=1.0):
    out = {}
    for c in CHROMS:
        v, n, ctl = core[c]
        if ridge_h5 is not None:
            v = FU.blend_v(v, FU.ridge_core(ridge_h5, c, d, v.shape[0]), weight)
        raw = R.render(v, n, ctl, proc, math.inf, R._avg_ctl(avg, c, cell))
        out[c] = R.shrink(raw, float(js["shrink_mean"]), float(js["rho"])).astype(np.float32)
    return out


def render_observed(counts, scale, route, cov, ctl):
    S, _ = R.sfc()
    out = {}
    for c in CHROMS:
        mu = counts[c].astype(np.float64) * scale + R.EPS
        cl = ctl[c] if ctl is not None else None
        sig, src = S.signal_track(mu, None, {"chip": "narrow_histone", "dnase": "DNase-seq"}[route],
                                  cl, cov, mode="plug_in", dnase_route="macs2_no_control",
                                  counting="extended")
        out[c] = np.asarray(sig, np.float32)
    return out, src


def h5_chroms(path):
    import h5py
    with h5py.File(path, "r") as f:
        return {c: f[c][:] for c in CHROMS}


def main(task, out):
    from tools.t406 import recipe as T6
    import h5py
    t0 = time.time()
    trow = R._read_targets(W / "targets.tsv")[task]
    tgt, mid = trow["track"], trow["measurement_id"]
    row = R.target_row_by_id(TABLES, mid)
    assay, cls = row["assay"], row["assay_class"]
    group = T6.mark_group(assay, cls)
    route = R.route_of(cls)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    dst = out / f"headroom_{tgt}.tsv"
    if dst.exists():
        log(f"{dst} exists; skip")
        return 0
    bl = C.blacklist()
    truth_c = C.load_truth(TRUTH_CACHE, tgt)
    tracks = {}
    # ---- predictions (share 1.0 and 0.25), exactly the board's rendering
    proc = R.processing_for(row, "recorded")
    if proc.control != "none":
        import dataclasses
        proc = dataclasses.replace(proc, control="mixed")
    attrs, core = R.load_core(R.core_path(STORE, RUN, "arithmetic", "val", tgt), CHROMS)
    cell = attrs.get("cell", row.get("cell", ""))
    avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
    j1, j25 = board_json("1.0", tgt), board_json("0.25", tgt)
    for js in (j1, j25):
        assert js["processing"]["tags"] == proc.tags and js["cap"] in (math.inf, "Infinity", float("inf")), js
    tracks["model"] = render_model(core, proc, cell, avg, j1)
    rh5 = RIDGE / "pred" / "full" / "counts" / f"{tgt}.h5"
    if rh5.is_file():
        tracks["blend025"] = render_model(core, proc, cell, avg, j25, rh5, FU.target_d(dict(row, track=tgt)), 0.25)
        blend_note = "ridge"
    else:
        tracks["blend025"] = render_model(core, proc, cell, avg, j25)
        blend_note = "no ridge for this target: share 0.25 equals the model core, own rho"
    del core
    if avg is not None:
        avg.close()
    log(f"{tgt}: predictions rendered ({blend_note})")
    # ---- plain average over training cell types (round-1 Average rule), one chromosome and one
    # bigWig at a time with a running sum (binning chr1 holds a 1 GB per-base array)
    import gc
    from tools.t406.common import _frozen
    _, E = _frozen()
    srcs = sorted(TRAIN_BW.glob(f"C*{tgt[3:]}.bigwig"))
    avg_tr = {}
    for c in CHROMS:
        tot, L0 = None, None
        for p in srcs:
            y = E.bin_bigwig(p, [c])[c].astype(np.float64)
            gc.collect()
            if tot is None:
                tot, L0 = y, y.shape[0]
            else:
                L0 = min(L0, y.shape[0])
                tot = tot[:L0] + y[:L0]
        avg_tr[c] = (tot / len(srcs)).astype(np.float32)
    tracks["average"] = avg_tr
    log(f"{tgt}: average of {len(srcs)} training bigWigs")
    # ---- observed reads and their two halves
    ed = ext_dir(mid)
    prov = json.loads((ed / "provenance.json").read_text())
    nl = {k: float(prov["outputs"][k]["n_lines"]) for k in ("counts.h5", "pr1.h5", "pr2.h5")}
    cov = {"depth_reads": float(trow["depth_reads"]), "read_length": float(trow["read_length"]),
           "extsize": float(trow["extsize"])}
    ctl = None
    ctl_note = "none"
    if route == "chip":
        cmid = row["control_measurement_id"]
        cprov = json.loads((ext_dir(cmid) / "provenance.json").read_text())
        cov.update(control_depth_reads=float(row["control_depth_reads"]),
                   control_extsize=float(cprov["ext"]["extsize"]), control_is_predicted=False)
        ctl = {c: v.astype(np.float64) for c, v in h5_chroms(ext_dir(cmid) / "counts.h5").items()}
        ctl_note = cmid
    full = h5_chroms(ed / "counts.h5")
    tracks["observed"], src = render_observed(full, 1.0, route, cov, ctl)
    for h in ("pr1", "pr2"):
        tracks["half" + h[-1]], _ = render_observed(h5_chroms(ed / f"{h}.h5"), nl["counts.h5"] / nl[f"{h}.h5"],
                                                    route, cov, ctl)
    log(f"{tgt}: observed and halves rendered (lambda {src})")
    # ---- grids and measures
    L = {c: len(tracks["model"][c]) for c in CHROMS}
    g = {k: {c: masked(tracks[k][c], bl.get(c, NOBL), L[c]) for c in CHROMS} for k in tracks}
    g["truth"] = {c: full_grid(truth_c[c], bl.get(c, NOBL), L[c]) for c in CHROMS}
    pairs = [("model", "truth"), ("blend025", "truth"), ("average", "truth"), ("observed", "truth"),
             ("half1", "truth"), ("half2", "truth"), ("half1", "half2")]
    rows = []
    for sc, w in SCALES.items():
        P = {k: np.concatenate([pool(g[k][c], w) for c in CHROMS]) for k in g}
        for a, b in pairs:
            rows.append(dict(track=tgt, assay=assay, assay_class=cls, group=group, scale=sc,
                             pair=f"{a}_vs_{b}", **measures(P[a], P[b])))
    tmp = dst.with_suffix(".tmp")
    with open(tmp, "w", newline="") as fh:
        wr = csv.DictWriter(fh, COLS, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    tmp.rename(dst)
    (out / f"headroom_{tgt}.json").write_text(json.dumps(dict(
        track=tgt, measurement_id=mid, assay=assay, group=group, route=route, blend=blend_note,
        n_lines=nl, half_scale={h: nl["counts.h5"] / nl[f"{h}.h5"] for h in ("pr1.h5", "pr2.h5")},
        covariates=cov, control=ctl_note, lambda_source=src, average_sources=[p.name for p in srcs],
        rho_shrink={"1.0": [j1["rho"], j1["shrink_mean"]], "0.25": [j25["rho"], j25["shrink_mean"]]},
        seconds=time.time() - t0), indent=1) + "\n")
    log(f"{tgt}: wrote {dst} in {time.time() - t0:.0f}s")
    return 0


if __name__ == "__main__":
    tasks = [int(t) for t in sys.argv[1].split(",")]
    rc = 0
    for t in tasks:
        try:
            main(t, sys.argv[2])
        except Exception as e:  # keep going over the task list; the failure is in the log
            import traceback
            traceback.print_exc()
            log(f"task {t} FAILED: {e}")
            rc = 1
    sys.exit(rc)
