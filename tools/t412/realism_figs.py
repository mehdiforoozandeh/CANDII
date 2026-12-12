"""Figure data for the visual inspection of synthetic CANDI training tracks (numpy + h5py only).
Runs on the cluster; writes one small JSON that `realism_figs_svg.py` renders on the laptop.

    python tools/t412/realism_figs.py --real <tables dir> --set v4=<set root> --set v5=<set root> \
        --features <covstudy features h5> --average <Average h5> \
        --exclude tools/t412/pefold_exclude.txt --out figs.json [--chrom chr21] [--max-real 12]

A set root holds `tables/synth/measurements.tsv` and `synthgen/setups.tsv`.

Assays: one sharp mark (H3K27ac or H3K4me3) and one broad mark (H3K27me3 or H3K36me3), each the
one with the most synthetic base rows in the last set, then the most real training cells; it
needs >= 10 real training cells. Real reference tracks: `realism.real_tracks` with the same seed
and the same fold exclusion as `realism.py`, so they are the realism run's sample.

Synthetic tracks per set (picked on the last set; the same library and view ids in every set
when they all exist):
  library A view 0 (typical setup) and view 1 (another setup; preferred: other run type);
  library C view 0 and view 1 (preferred: same run type, other read length);
  library B view 0 (another library); library D: the lowest-depth remaining row of the last
  set ("D lowest depth"; the same row in every set, so in an earlier set its depth can be high).

Region: on chr21, the 200 kb window (step 50 kb, >= 95 % valid bins) with the best sum of two
ranks: peak height (max of the 200 bp means of eta) and broad enrichment (share of 1 kb blocks
with mean eta > 2, capped at 0.6). Zoom: 20 kb around the highest 200 bp mean.
eta = Average / its mean over valid chr21 bins.

Per track: CPM (counts x 1e6 / sum over valid chr21 bins) in the window as 200 bp means
(1000 points) and in the zoom at 25 bp (800 points); invalid bins are null. Checks 1-3 reuse
`realism.track_stats` and `realism.ks_ecdf`; CDFs are evaluated on fixed log grids.
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import sys
import time
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from t412 import realism as RZ  # noqa: E402
from t412.covfx import common as CM  # noqa: E402

SHARP = ("H3K27ac", "H3K4me3")
BROAD = ("H3K27me3", "H3K36me3")
WIN, STEP, ZOOM, COARSE = 8000, 2000, 800, 8          # bins: 200 kb, 50 kb, 20 kb, 200 bp
NGRID = 100

_F: dict = {}
_REG: dict = {}


# ----------------------------------------------------------------------------- selection

def pick_assays(syn_last: list, n_cells: dict) -> list:
    out = []
    for group in (SHARP, BROAD):
        cnt = defaultdict(int)
        for r in syn_last:
            if r["assay"] in group:
                cnt[r["assay"]] += 1
        cand = [a for a in group if cnt[a] > 0 and n_cells.get(a, 0) >= RZ.HIGH_WEIGHT_CELLS]
        if not cand:
            raise SystemExit(f"no assay of {group} has synthetic rows and >= 10 real cells")
        out.append(max(cand, key=lambda a: (cnt[a], n_cells.get(a, 0), a)))
    return out


def _rt(r):
    return "PE" if r.get("run_type") == "paired-ended" else "SE"


def pick_tracks(rows: list) -> list:
    """[(role, cell, view)] from one set's base rows of one assay."""
    lib = defaultdict(dict)
    for r in rows:
        lib[r.get("cell", "")][RZ._view(r)] = r
    cells = sorted(c for c in lib if 0 in lib[c] and 1 in lib[c])
    used, out = set(), []

    def first(pred):
        for c in cells:
            if c not in used and pred(lib[c][0], lib[c][1]):
                return c
        return None

    a = first(lambda v0, v1: _rt(v0) != _rt(v1)) or first(lambda v0, v1: True)
    if a:
        used.add(a)
        out += [("A typical", a, 0), ("A other setup", a, 1)]
    c = first(lambda v0, v1: _rt(v0) == _rt(v1) and v0["read_length"] != v1["read_length"]) \
        or first(lambda v0, v1: True)
    if c:
        used.add(c)
        out += [("C typical", c, 0), ("C other setup", c, 1)]
    b = first(lambda v0, v1: True)
    if b:
        used.add(b)
        out.append(("B typical", b, 0))
    rest = [r for r in rows if r.get("cell") not in used]
    if rest:
        r = min(rest, key=lambda r: float(r.get("depth_reads") or 1e18))
        out.append(("D lowest depth", r["cell"], RZ._view(r)))
    return out


def label(r: dict, setup: dict) -> str:
    d = float(r.get("depth_reads") or 0) / 1e6
    lab = (r.get("lab") or "").split(",")[0]
    s = (f"{r['cell']} V{RZ._view(r)} {setup.get('kind', '')} | {_rt(r)} {r.get('read_length')} bp"
         f" | {d:.1f} M reads | {lab} | dedup {r.get('dedup')} | MAPQ {r.get('mapq_threshold')}")
    if setup.get("snr"):
        s += f" | snr {float(setup['snr']):.2f}"
    return s


# ----------------------------------------------------------------------------- region

def eta_chrom(average: str, assay: str, F: dict) -> np.ndarray:
    n, v = F["lens"][0], F["valid"]
    a = np.zeros(n, np.float64)
    with h5py.File(average, "r") as f:
        g = f[assay]
        x = g[F["chroms"][0]][:n].astype(np.float64)
        a[: x.shape[0]] = x / max(int(g.attrs.get("n_cells", 1)), 1)
    a[~v] = 0.0
    return a / max(float(a[v].mean()), 1e-12)


def _means(x: np.ndarray, w: int) -> np.ndarray:
    n = (x.shape[0] // w) * w
    return x[:n].reshape(-1, w).mean(1)


def pick_region(eta: np.ndarray, valid: np.ndarray) -> dict:
    starts = list(range(0, eta.shape[0] - WIN, STEP))
    peak, broad, ok = [], [], []
    for s in starts:
        e, v = eta[s:s + WIN], valid[s:s + WIN]
        ok.append(v.mean() >= 0.95)
        peak.append(float(_means(e, COARSE).max()))
        broad.append(min(float((_means(e, 40) > 2).mean()), 0.6))
    ok = np.array(ok)
    rp = np.argsort(np.argsort(peak)).astype(float)
    rb = np.argsort(np.argsort(broad)).astype(float)
    i = int(np.argmax(np.where(ok, rp + rb, -1)))
    s = starts[i]
    m = _means(eta[s:s + WIN], COARSE)
    c = s + int(np.argmax(m)) * COARSE + COARSE // 2
    z = int(min(max(c - ZOOM // 2, s), s + WIN - ZOOM))
    return {"start": s, "end": s + WIN, "zstart": z, "zend": z + ZOOM,
            "peak": round(peak[i], 3), "broad_frac": round(broad[i], 3)}


def cut(full: np.ndarray, valid: np.ndarray, reg: dict) -> dict:
    s, e, zs, ze = reg["start"], reg["end"], reg["zstart"], reg["zend"]
    x, v = full[s:e], valid[s:e]
    xs = np.where(v, x, 0.0).reshape(-1, COARSE).sum(1)
    nv = v.reshape(-1, COARSE).sum(1)
    co = [round(float(a / b), 3) if b else None for a, b in zip(xs, nv)]
    zo = [round(float(a), 3) if b else None for a, b in zip(full[zs:ze], valid[zs:ze])]
    return {"coarse": co, "zoom": zo}


# ----------------------------------------------------------------------------- per track

def _cpm(x: np.ndarray, v: np.ndarray) -> np.ndarray:
    full = np.zeros_like(x)
    tot = float(x[v].sum())
    if tot > 0:
        full[v] = x[v] * (1e6 / tot)
    return full


def _work(task):
    key, assay, path = task
    x = RZ.load_counts(path, _F)
    st = RZ.track_stats(x, _F)
    st["region"] = cut(_cpm(x, _F["valid"]), _F["valid"], _REG[assay])
    return key, st


def _grid(stats: list, k: str) -> np.ndarray:
    pos = [s[k][0][s[k][0] > 0] for s in stats]
    lo = min(float(p.min()) for p in pos if p.size)
    hi = max(float(p.max()) for p in pos if p.size)
    return np.concatenate([[0.0], np.logspace(np.log10(lo), np.log10(hi), NGRID - 1)])


def _at(e: tuple, g: np.ndarray) -> list:
    u, cdf = e
    i = np.searchsorted(u, g, side="right") - 1
    return [round(float(y), 5) for y in np.where(i >= 0, cdf[np.maximum(i, 0)], 0.0)]


def _p(v, q):
    a = np.asarray([x for x in v if x is not None and np.isfinite(x)], float)
    return float(np.percentile(a, q)) if a.size else None


def _fin(x):
    return None if x is None or not np.isfinite(x) else round(float(x), 5)


# ----------------------------------------------------------------------------- run

def run(a) -> dict:
    global _F, _REG
    t0 = time.time()
    xids = CM._exclude_ids(a.exclude)
    rng = np.random.default_rng(a.seed)               # the order of realism.run
    rrows = [r for r in RZ.read_tsv(Path(a.real) / "measurements.tsv")
             if not RZ.excluded(r, xids)]
    real_by, n_cells = RZ.real_tracks(rrows, a.max_real, rng)
    sets = []
    for spec in a.set:
        name, root = spec.split("=", 1)
        tdir = Path(root) / "tables" / "synth"
        rows = [r for r in RZ.read_tsv(tdir / "measurements.tsv")
                if RZ._is_base(r) and not RZ.excluded(r, xids)]
        setups = {(s["cell"], s["assay"], int(s["view"])): s
                  for s in RZ.read_tsv(Path(root) / "synthgen" / "setups.tsv")}
        sets.append((name, tdir, rows, setups))
    assays = pick_assays(sets[-1][2], n_cells)

    _F = RZ.load_features(a.features, (a.chrom,))
    valid = _F["valid"]
    eta, regions = {}, {}
    for s in assays:
        eta[s] = eta_chrom(a.average, s, _F)
        regions[s] = pick_region(eta[s], valid)
    _REG = regions

    tasks, tracks = [], {}
    for s in assays:
        roles = pick_tracks([r for r in sets[-1][2] if r["assay"] == s])
        tracks[s] = []
        for name, tdir, rows, setups in sets:
            by = {(r["cell"], RZ._view(r)): r for r in rows if r["assay"] == s}
            own = roles if all((c, v) in by for _, c, v in roles) else \
                pick_tracks([r for r in rows if r["assay"] == s])
            for role, c, v in own:
                r = by[(c, v)]
                key = f"S|{name}|{r['measurement_id']}"
                tracks[s].append({"key": key, "version": name, "role": role, "cell": c,
                                  "view": v, "measurement_id": r["measurement_id"],
                                  "label": f"{name} | {role} | "
                                           + label(r, setups.get((c, s, v), {}))})
                tasks.append((key, s, RZ.counts_path(r, tdir)))
        for r in real_by.get(s, []):
            tasks.append((f"R|{r['measurement_id']}", s, RZ.counts_path(r, Path(a.real))))
    with mp.get_context("fork").Pool(max(a.workers, 1)) as pool:
        stats = dict(pool.map(_work, tasks, chunksize=1))

    out = {"chrom": a.chrom, "real": a.real, "sets": {n: str(t) for n, t, _, _ in sets},
           "features": a.features, "average": a.average, "exclude": a.exclude,
           "n_excluded_experiments": len(xids), "max_real": a.max_real, "seed": a.seed,
           "bin_bp": 25, "coarse_bp": 25 * COARSE, "slurm_job": os.environ.get("SLURM_JOB_ID"),
           "assays": {}}
    for s in assays:
        R = [(r, stats[f"R|{r['measurement_id']}"]) for r in real_by[s]]
        S = [(t, stats[t["key"]]) for t in tracks[s]]
        reg = regions[s]
        ref_r, ref_s = R[0]
        blk = {"n_real_cells_train": n_cells.get(s, 0), "n_real": len(R), "region": reg,
               "region_bp": [reg["start"] * 25, reg["end"] * 25],
               "zoom_bp": [reg["zstart"] * 25, reg["zend"] * 25],
               "eta": cut(eta[s], valid, reg),
               "real_ref": dict(ref_s["region"], label=(
                   f"real | {ref_r.get('cell')} | {ref_r['measurement_id']} | {_rt(ref_r)} "
                   f"{ref_r.get('read_length')} bp | "
                   f"{float(ref_r.get('depth_reads') or 0) / 1e6:.1f} M reads | "
                   f"{(ref_r.get('lab') or '').split(',')[0]}")),
               "real_ids": [r["measurement_id"] for r, _ in R],
               "synthetic": [dict({k: t[k] for k in t if k != "key"}, **st["region"])
                             for t, st in S]}
        c1 = {}
        for res, ek in (("25bp", "ecdf25"), ("1kb", "ecdf1k")):
            g = _grid([x for _, x in R + S], ek)
            rr = [RZ.ks_ecdf(R[i][1][ek], R[j][1][ek]) for i in range(len(R))
                  for j in range(i + 1, len(R)) if R[i][0].get("cell") != R[j][0].get("cell")]
            c1[res] = {"grid": [float(f"{x:.4g}") for x in g],
                       "real": [_at(x[ek], g) for _, x in R],
                       "syn": [_at(x[ek], g) for _, x in S],
                       "ks_real_real": [_fin(x) for x in rr],
                       "ks_real_p": [_fin(_p(rr, q)) for q in (10, 50, 90)],
                       "ks_syn_median": [_fin(float(np.median([RZ.ks_ecdf(x[ek], y[ek])
                                                               for _, y in R]))) for _, x in S]}
        blk["check1"] = c1
        c2 = {}
        for k in RZ.CHECK2:
            rv = [x[k] for _, x in R]
            c2[k] = {"real": [_fin(v) for v in rv],
                     "real_p": [_fin(_p(rv, q)) for q in (10, 50, 90)],
                     "syn": [_fin(x[k]) for _, x in S]}
        blk["check2"] = c2
        rr = [CM._pearson(R[i][1]["l1k"], R[j][1]["l1k"]) for i in range(len(R))
              for j in range(i + 1, len(R)) if R[i][0].get("cell") != R[j][0].get("cell")]
        blk["check3"] = {"real_real": [_fin(x) for x in rr],
                         "real_p": [_fin(_p(rr, q)) for q in (10, 50, 90)],
                         "syn_median": [_fin(float(np.median([CM._pearson(x["l1k"], y["l1k"])
                                                              for _, y in R]))) for _, x in S]}
        out["assays"][s] = blk
    out["seconds"] = round(time.time() - t0, 1)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--real", required=True)
    ap.add_argument("--set", action="append", required=True, help="name=set root; repeatable")
    ap.add_argument("--features", required=True)
    ap.add_argument("--average", required=True)
    ap.add_argument("--exclude", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chrom", default="chr21")
    ap.add_argument("--max-real", type=int, default=12)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workers", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))
    a = ap.parse_args(argv)
    res = run(a)
    Path(a.out).write_text(json.dumps(res, separators=(",", ":")), encoding="utf-8")
    print(f"wrote {a.out}: {os.path.getsize(a.out)} bytes, {res['seconds']} s; "
          + "; ".join(f"{s} {b['region_bp']} zoom {b['zoom_bp']}"
                      for s, b in res["assays"].items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
