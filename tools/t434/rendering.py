"""t434 rendering lead: four ways to turn the model's predicted Negative Binomial into the scored
-log10 p track, on existing predictions only (no training, nothing fitted).

The frozen conversion scores the predicted mean as -log10 P(Poisson(lam) > floor(mu))
(`onion_eval/signal_from_counts.py` plug_in_neglog10p, line 301 in the repo and in the frozen copy).
Renderings (all from the model's own output; lam is the frozen point value in every case):
  integer     the frozen plug-in, unchanged (the baseline)
  continuous  -log10 P(mu + 1, lam), P the regularized lower incomplete gamma function. At an
              integer mu this equals the Poisson tail P(X > mu); between integers it is smooth
              and increasing in mu.
  expected    E over k ~ NB(n, mu) of -log10 P(Poisson(lam) > k) (frozen nb_expected_neglog10p)
  median      -log10 P(Poisson(lam) > median of NB(n, mu))
Every rendering then goes through the same recipe steps as the model-share sweep (no ceiling,
the leave-one-cell-out shrinkage of `valboard/fits/loco_late.json`, the shrinkage centre taken
from the rendered track itself).

    rendering.py pilot --task-id i --weights 1,0.25 --kinds integer,continuous,expected,median \
        --chroms chr1,chr8,chr21 --out DIR
        -> DIR/scores/<track>.tsv (one row per weight x rendering x chromosome set: the frozen
           scorer's measures) and DIR/diag/<track>.tsv (top 1% by own prediction, by background)
    rendering.py gw --task-id i --weight 1 --kind continuous --out ENTRY
        -> ENTRY/raw/<track>/<track>.npy rendered genome-wide, for the frozen scorer's `score`
Run on Fir with the kit on PYTHONPATH (tools.t434.recipe, tools.t406, the frozen scorer).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import gammainc, gammaln
from scipy.stats import nbinom

KINDS = ("integer", "continuous", "expected", "median")
MEASURES = ("mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp")
W = "/scratch/mforooz/t434/valboard"
STORE = "/scratch/mforooz/t434/cores"
RUN = "base_mm_nd_trainonly"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
RECIPE = "cruxvault/results/t434/recipe/recipe_v1.json"
LOCO = "cruxvault/results/t434/valboard/fits/loco_late.json"
N_CLIP = (1e-3, 1e4)              # recipe.counts: the mm_head clamp on the NB size
LAM_BANDS = (0.0, 2.0, 4.0, 8.0, 16.0, math.inf)


def log(msg):
    print(f"[rendering {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------- the four scores
def neglog10_tail_cont(x, lam, series_terms: int = 400) -> np.ndarray:
    """-log10 P(x + 1, lam) (regularized lower incomplete gamma), elementwise, float64.

    P(k + 1, lam) = P(Poisson(lam) > k) at integer k, so this extends the frozen tail to real x.
    Where P underflows (x >> lam), log P(a, lam) = a log lam - lam - gammaln(a + 1)
    + log sum_j lam^j / prod_{i=1..j} (a + i), the series log10_upper_tail uses at a = k + 1."""
    x = np.asarray(x, np.float64)
    lam = np.broadcast_to(np.asarray(lam, np.float64), x.shape)
    a = x + 1.0
    p = gammainc(a, lam)
    out = np.empty(x.shape, np.float64)
    ok = p > 1e-280
    out[ok] = -np.log10(p[ok])
    bad = ~ok
    if bad.any():
        ab, lb = a[bad], lam[bad]
        t0 = ab * np.log(lb) - lb - gammaln(ab + 1.0)
        term = np.ones_like(t0)
        tot = np.ones_like(t0)
        for j in range(1, series_terms + 1):
            term = term * lb / (ab + j)
            tot += term
            if np.all(term < 1e-17 * tot):
                break
        out[bad] = -(t0 + np.log(tot)) / np.log(10.0)
    return out


class Patch:
    """Replace the frozen module's plug_in_neglog10p (read by recipe.render for both routes) with
    one rendering; records the last (mu, lam) it saw, for the diagnostics."""

    def __init__(self, S):
        self.S, self.orig = S, S.plug_in_neglog10p
        self.kind, self.n, self.last = "integer", None, None

    def __call__(self, mu, scale, lam):
        mu = np.asarray(mu, np.float64) * float(scale)
        lam = np.broadcast_to(np.asarray(lam, np.float64), mu.shape).copy()
        self.last = (mu, lam)
        if self.kind == "integer":
            return self.orig(mu, 1.0, lam)
        if self.kind == "continuous":
            return neglog10_tail_cont(mu, lam)
        n = np.clip(np.asarray(self.n, np.float64), *N_CLIP)
        if n.shape != mu.shape:
            raise ValueError(f"NB size {n.shape} vs mean {mu.shape}")
        if self.kind == "expected":
            return self.S.nb_expected_neglog10p(mu, n, 1.0, lam)
        if self.kind == "median":
            k = nbinom.ppf(0.5, n, n / (n + mu))
            return self.S.log10_upper_tail(k.astype(np.int64), lam)
        raise ValueError(self.kind)

    def install(self):
        self.S.plug_in_neglog10p = self


# ---------------------------------------------------------------------------- render
def target(task_id: int) -> dict:
    with open(Path(W) / "targets.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))[task_id]


def core_store(weight: float, task_id: int, chroms: str, tmp: Path) -> str:
    """The core store at a model share. Share 1 is the model's own store (the blend at weight 1
    copies the input bit for bit); any other share is blended here, on node-local disk."""
    if weight == 1.0:
        return f"{W}/store_view"
    out = tmp / f"fused_{weight:g}"
    if not (out / RUN / "ens_arithmetic" / "val").is_dir():
        subprocess.run([sys.executable, "-m", "tools.t434.fusion", "blend", "--store", f"{W}/store_view",
                        "--run", RUN, "--split", "val", "--chroms", chroms, "--weight", str(weight),
                        "--out", str(out), "--targets", f"{W}/targets.tsv", "--task-id", str(task_id),
                        "--ridge", f"{W}/cores_late/_ridge/{RUN}/val"], check=True)
    return str(out)


def render_all(task_id, store, chroms, kinds, patch, want_diag=False):
    """{kind: {chrom: scored track float32}} plus {chrom: (mu, lam)} of the last kind, the recipe
    metadata (rho, cap inf) and the per-kind shrink centre."""
    import h5py
    from tools.t434 import recipe as R
    trow = target(task_id)
    tgt = trow["track"]
    cpath = R.core_path(store, RUN, "arithmetic", "val", tgt)
    attrs, _ = R.load_core(cpath, chroms[:1])
    row = R.target_row_by_id(TABLES, trow["measurement_id"])
    proc = R.processing_for(row, "recorded")
    recipe = json.loads(Path(RECIPE).read_text())
    if proc.control != "none":
        import dataclasses
        proc = dataclasses.replace(proc, control=recipe["control"])
    cell = attrs.get("cell", row.get("cell", ""))
    rho = R.rho_of(json.loads(Path(LOCO).read_text())["by_cell"][cell]["rho"], row["assay"],
                   row["assay_class"])
    avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
    bl = R._blacklist()
    out, ml, meta = {}, {}, {"track": tgt, "assay": row["assay"], "assay_class": row["assay_class"],
                            "cell": cell, "rho": rho}
    for kind in kinds:
        patch.kind = kind
        raw = {}
        t0 = time.time()
        for c in chroms:          # one chromosome of the core in memory at a time
            v, n, ctl = R.load_core(cpath, [c])[1][c]
            patch.n = n
            raw[c] = R.render(v, n, ctl, proc, math.inf, R._avg_ctl(avg, c, cell))
            if want_diag and kind == "integer":
                ml[c] = patch.last
            patch.last = None
            del v, n, ctl
        sc = np.concatenate([R._scored(raw[c].astype(np.float64), bl, c) for c in chroms])
        m = float(sc.mean())
        out[kind] = {}
        for c in chroms:
            out[kind][c] = R.shrink(raw.pop(c), m, rho).astype(np.float32)
        meta[f"m_{kind}"] = m
        log(f"{tgt} {kind}: rendered in {time.time() - t0:.0f} s (m {m:.4f}, rho {rho:.4f})")
    return out, ml, meta


# ---------------------------------------------------------------------------- score
def frozen():
    from tools.t406 import common as C
    from tools.t406 import conversion as CV
    SE = CV.frozen()[0]
    _, E = C._frozen()
    return SE, E


def score_rows(E, ann, bl, truth, tracks, chroms, tag):
    rows = []
    for kind, tr in tracks.items():
        pred = {c: E.apply_blacklist(np.asarray(tr[c], np.float32), bl.get(c)) for c in chroms}
        P, T = E.align(pred, truth, chroms)
        for name, cs in [("pooled", chroms)] + [(c, [c]) for c in chroms]:
            r = E.score_reference(T, P, cs, *ann, None)
            yt = np.concatenate([T[c] for c in cs]).astype(np.float64)
            rows.append({**tag, "rendering": kind, "chrom_set": name,
                         **{k: repr(float(r[k])) for k in MEASURES},
                         "nmse": repr(float(r["mse"] / yt.var())), "n_bins": int(yt.shape[0])})
    return rows


def invert_cont(y, lam, iters=60):
    """x >= 0 with neglog10_tail_cont(x, lam) = y (bisection; y <= g(0) gives 0)."""
    lo = np.zeros_like(y)
    hi = np.maximum(4.0 * lam + 50.0, 1.0)
    while True:
        g = neglog10_tail_cont(hi, lam)
        low = g < y
        if not low.any():
            break
        hi = np.where(low, hi * 2.0, hi)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        up = neglog10_tail_cont(mid, lam) < y
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    return 0.5 * (lo + hi)


def diag_rows(E, bl, truth, tracks, ml, chroms, meta, tag):
    """Top 1% of bins by own prediction (the mse1imp bins), per rendering, and for the baseline the
    same bins split by background lam: share of bins, share of squared error, mean signed error,
    and the count-space view (truth turned back into a count at the bin's lam with the continuous
    tail; predicted mean count mu)."""
    mu = {c: E.apply_blacklist(ml[c][0], bl.get(c)) for c in chroms}
    lam = {c: E.apply_blacklist(ml[c][1], bl.get(c)) for c in chroms}
    rows = []
    for kind, tr in tracks.items():
        pred = {c: E.apply_blacklist(np.asarray(tr[c], np.float32), bl.get(c)) for c in chroms}
        P, T = E.align(pred, truth, chroms)
        L = {c: len(P[c]) for c in chroms}
        yp = np.concatenate([P[c] for c in chroms]).astype(np.float64)
        yt = np.concatenate([T[c] for c in chroms]).astype(np.float64)
        lm = np.concatenate([lam[c][:L[c]] for c in chroms])
        mm = np.concatenate([mu[c][:L[c]] for c in chroms])
        sel = yp >= E._top1_threshold(np.sort(yp))
        d = yp[sel] - yt[sel]
        sse = float(np.sum(d * d))
        base = {**tag, "rendering": kind, "band": "all", "n": int(sel.sum()), "share_bins": 1.0,
                "share_sse": 1.0, "mse": sse / sel.sum(), "mean_pred": yp[sel].mean(),
                "mean_truth": yt[sel].mean(), "mean_err": d.mean(), "median_lam": np.median(lm[sel]),
                "median_mu": np.median(mm[sel]), "median_count_ratio": "", "slope_median": ""}
        if kind != "integer":
            rows.append(base)
            continue
        # the truth on the raw (unshrunk) scale: the scored track is m + rho (raw - m)
        raw_p = meta["m_integer"] + (yp[sel] - meta["m_integer"]) / meta["rho"]
        kt = invert_cont(yt[sel], lm[sel])
        ratio = (mm[sel] + 1.0) / (kt + 1.0)
        # local slope of the continuous score in the count, at the predicted mean
        slope = neglog10_tail_cont(mm[sel] + 0.5, lm[sel]) - neglog10_tail_cont(np.maximum(mm[sel] - 0.5, 0), lm[sel])
        base.update(median_count_ratio=float(np.median(ratio)), slope_median=float(np.median(slope)),
                    mean_raw_pred=float(raw_p.mean()))
        rows.append(base)
        for lo, hi in zip(LAM_BANDS[:-1], LAM_BANDS[1:]):
            b = (lm[sel] >= lo) & (lm[sel] < hi)
            if not b.any():
                continue
            db = d[b]
            rows.append({**tag, "rendering": kind, "band": f"lam {lo:g}-{hi:g}", "n": int(b.sum()),
                         "share_bins": b.mean(), "share_sse": float(np.sum(db * db)) / sse,
                         "mse": float(np.mean(db * db)), "mean_pred": yp[sel][b].mean(),
                         "mean_truth": yt[sel][b].mean(), "mean_err": db.mean(),
                         "median_lam": np.median(lm[sel][b]), "median_mu": np.median(mm[sel][b]),
                         "median_count_ratio": float(np.median(ratio[b])),
                         "slope_median": float(np.median(slope[b])),
                         "mean_raw_pred": float(raw_p[b].mean())})
    return rows


def write_tsv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = []
    for r in rows:
        cols += [k for k in r if k not in cols]
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


# ---------------------------------------------------------------------------- commands
def cmd_pilot(a) -> int:
    from tools.t406 import conversion as CV
    S = CV.frozen()[1]
    patch = Patch(S)
    patch.install()
    SE, E = frozen()
    chroms = a.chroms.split(",")
    kinds = a.kinds.split(",")
    adir = E.asset_dir()
    ann = E.load_annotations(adir)
    bl = E.load_blacklist_bins(adir)
    tgt = target(a.task_id)["track"]
    cache = SE.BOARDS["validation"]["cache"]
    truth = {c: np.load(Path(cache) / "truth" / tgt / f"{c}.npy") for c in chroms}
    tmp = Path(os.environ.get("SLURM_TMPDIR", "/tmp"))
    srows, drows = [], []
    for w in [float(x) for x in a.weights.split(",")]:
        store = core_store(w, a.task_id, a.chroms, tmp)
        tracks, ml, meta = render_all(a.task_id, store, chroms, kinds, patch, want_diag=(w == 1.0))
        tag = {"track": tgt, "assay": meta["assay"], "cell": meta["cell"], "weight": w, "rho": meta["rho"]}
        t0 = time.time()
        srows += score_rows(E, ann, bl, truth, tracks, chroms, tag)
        log(f"{tgt} w {w:g}: scored {len(tracks)} renderings in {time.time() - t0:.0f} s")
        if w == 1.0 and ml:
            drows += diag_rows(E, bl, truth, tracks, ml, chroms, meta, tag)
        del tracks, ml
    write_tsv(Path(a.out) / "scores" / f"{tgt}.tsv", srows)
    if drows:
        write_tsv(Path(a.out) / "diag" / f"{tgt}.tsv", drows)
    log(f"{tgt}: wrote {len(srows)} score rows, {len(drows)} diag rows")
    return 0


def cmd_gw(a) -> int:
    from tools.t406 import conversion as CV
    S = CV.frozen()[1]
    patch = Patch(S)
    patch.install()
    chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    tmp = Path(os.environ.get("SLURM_TMPDIR", "/tmp"))
    store = core_store(float(a.weight), a.task_id, "all", tmp)
    tracks, _, meta = render_all(a.task_id, store, chroms, [a.kind], patch)
    tgt = meta["track"]
    out = Path(a.out) / "raw" / tgt / f"{tgt}.npy"
    out.parent.mkdir(parents=True, exist_ok=True)
    arr = np.empty((), dtype=object)
    arr[()] = tracks[a.kind]
    t = out.with_name(out.name + ".tmp.npy")
    np.save(t, arr, allow_pickle=True)
    os.replace(t, out)
    Path(str(out) + ".json").write_text(json.dumps({**meta, "kind": a.kind, "weight": a.weight}, indent=1) + "\n")
    log(f"wrote {out}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="rendering", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("pilot")
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--weights", default="1")
    p.add_argument("--kinds", default=",".join(KINDS))
    p.add_argument("--chroms", default="chr1,chr8,chr21")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_pilot)
    p = sp.add_parser("gw")
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--weight", default="1")
    p.add_argument("--kind", choices=KINDS, required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_gw)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
