"""Cross-cell statistics inputs (t434 lead xcell-stats; default off, absent key = today's model).

The model's Average input is, per 25 bp bin and per assay, the mean over the OTHER training cell
types of the rate counts x 1e6 / depth_reads (`dataset.OnionDataset.average`). This module adds a
second statistic of the same set of values, in the same rate unit:

    cross_cell_stats = "mean_std"     center = that mean (unchanged, `OnionDataset.average`),
                                      spread = their standard deviation (population form, ddof 0)
    cross_cell_stats = "median_iqr"   center = their median (it REPLACES the mean in the batch key
                                      `avg`), spread = their interquartile range (Q75 - Q25, numpy's
                                      default linear interpolation)
    cross_cell_stats_dir              the folder that `build` wrote (one h5 per assay)

The batch gets `avg` (center) and `avg_spread` (spread), float32 [B, L, A]; the U-Net adds
Linear(1, D_TRACK)(log1p(avg_spread)) beside its Average input (`rungs/unet.py`).

The set of values is exactly the Average's: the measurements listed in the `average_h5` of the
config (`measurement_ids` per assay; training tracks only, checked against the dataset's
`train_base`), minus the measurement of the window's own cell type when it is in the list. So the
target cell type never enters its own statistic.

Leave-one-out from stored summaries (per assay file `<dir>/<assay>.h5`, built once):
  sumsq/<chrom>  float32 [n_bins]      sum of squared rates over the n listed measurements. With
                 the sum S1 of `average_h5`: mean = (S1 - x) / m, var = (S2 - x^2) / m - mean^2.
  q/<chrom>      float32 [n_bins, 9]   for q in (0.25, 0.5, 0.75): the order statistics lo, lo + 1,
                 lo + 2 of the n float32 rates, lo = floor(q (n - 2)), indices clipped to n - 1.
                 Removing one value x shifts the sorted list by one place above x's rank, so the
                 quantile of the remaining n - 1 values needs only these three and a comparison
                 with x (`loo_quantile`); the quantile of all n values needs lo' = floor(q (n - 1)),
                 which is lo or lo + 1. Both are exact, not approximations.

    python tools/minicandi/cross_stats.py build --reference <average.h5> --tables <dir> --out <dir>
        [--task i --per k] [--chroms chr21,...]
    python tools/minicandi/cross_stats.py check --config <json> --tables <dir> --out <json>
        [--windows 6]

`build` recomputes the reference's sums on the way and refuses to write an assay whose sum differs
from the reference in any bin (same tables, same measurements, same arithmetic). `check` compares
`window` with a direct computation from the single tracks on random training windows and reports
the ranges of the channels.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import h5py
import numpy as np

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from minicandi import contract as C  # noqa: E402

KINDS = ("mean_std", "median_iqr")
QS = (0.25, 0.5, 0.75)
NQ = 3                       # order statistics kept per quantile
STEP = 1 << 20


def enabled(cfg: dict | None) -> bool:
    return bool((cfg or {}).get("cross_cell_stats"))


def validate(cfg: dict) -> str:
    kind = cfg.get("cross_cell_stats")
    if kind not in KINDS:
        raise ValueError(f"cross_cell_stats {kind!r} not in {KINDS}")
    if not cfg.get("average_input") or not cfg.get("average_h5"):
        raise ValueError("cross_cell_stats needs average_input = true and an average_h5 (its "
                         "measurement lists define the set of cell types)")
    if not cfg.get("cross_cell_stats_dir"):
        raise ValueError("cross_cell_stats needs cross_cell_stats_dir (the folder of `build`)")
    for k in ("read_start", "avg_anchor", "cross_cell"):
        if cfg.get(k):
            raise ValueError(f"cross_cell_stats is not built with {k}")
    return kind


def lo_index(q: float, n: int) -> int:
    return int(math.floor(q * max(n - 2, 0)))


def _ids(attr) -> list[str]:
    return [x.decode() if isinstance(x, bytes) else str(x) for x in np.atleast_1d(attr)]


def loo_quantile(v3: np.ndarray, x: np.ndarray | None, n: int, q: float) -> np.ndarray:
    """Quantile q (linear interpolation, numpy's default) per bin of the n values behind `v3`,
    or of the n - 1 values that remain when `x` is removed. v3 float32 [L, 3] as stored; x float32
    [L] (one of the n values per bin) or None. float64 [L]; 0 when no value remains."""
    v0, v1, v2 = (v3[:, i].astype(np.float64) for i in range(NQ))
    if x is None:
        pos = q * (n - 1)
        j = int(math.floor(pos))
        k = j - lo_index(q, n)                       # 0 or 1
        a, b = (v0, v1) if k == 0 else (v1, v2)
        return a + (pos - j) * (b - a)
    if n < 2:
        return np.zeros(v3.shape[0], np.float64)
    pos = q * (n - 2)
    frac = pos - math.floor(pos)
    xf = x.astype(np.float32)
    below0 = xf <= v3[:, 0]                          # x's rank is at or below lo
    below1 = xf <= v3[:, 1]                          # x's rank is at or below lo + 1
    a = np.where(below0, v1, v0)
    b = np.where(below1, v2, v1)
    return a + frac * (b - a)


def _meta(ds) -> dict:
    """assay -> (n, {cell: measurement id}); built once per dataset object, with the role check."""
    meta = ds.__dict__.get("_cross_stats_meta")
    if meta is not None:
        return meta
    from minicandi.dataset import RoleError
    root = Path(ds.config["cross_cell_stats_dir"])
    sources = set(ds.train_base.values())
    meta = {}
    with h5py.File(ds.config["average_h5"], "r") as fa:
        for track, g in fa.items():
            ids = _ids(g.attrs["measurement_ids"])
            bad = sorted(set(ids) - sources)
            if bad:
                raise RoleError(f"cross_cell_stats: assay {track} lists {bad}, which this dataset "
                                f"may not use (roles {ds.train_roles})")
            with h5py.File(root / f"{track}.h5", "r") as fs:
                if _ids(fs.attrs["measurement_ids"]) != ids \
                        or int(fs.attrs["n_cells"]) != int(g.attrs["n_cells"]):
                    raise ValueError(f"{root}/{track}.h5 was not built from this average_h5")
            own = {}
            for m in ids:
                own.setdefault(ds.rows[m]["cell"], m)
            meta[track] = (int(g.attrs["n_cells"]), own)
    ds.__dict__["_cross_stats_meta"] = meta
    return meta


def _span(dset, start: int, L: int, cols: int | None = None) -> np.ndarray:
    out = np.zeros((L,) if cols is None else (L, cols), dset.dtype)
    end = min(start + L, dset.shape[0])
    if end > start:
        out[: end - start] = dset[start:end]
    return out


def window(ds, cell: str, chrom: str, start: int, L: int) -> tuple[np.ndarray, np.ndarray]:
    """(center, spread), float32 [L, A] each, of the window's cell type (module docstring)."""
    kind = ds.config["cross_cell_stats"]
    root = Path(ds.config["cross_cell_stats_dir"])
    spread = np.zeros((L, C.A), np.float32)
    if kind == "mean_std":
        center = ds.average(cell, chrom, start, L)
        fa = ds._h5file(Path(ds.config["average_h5"]))
    else:
        center = np.zeros((L, C.A), np.float32)
    for track, (n, own_of) in _meta(ds).items():
        t = C.TRACK_INDEX[track]
        fs = ds._h5file(root / f"{track}.h5")
        own = own_of.get(cell)
        x = ds._rate(own, chrom, start, L) if own is not None else None
        m = n - (x is not None)
        if m <= 0:
            continue
        if kind == "mean_std":
            if chrom not in fs["sumsq"]:
                continue
            s1 = _span(fa[track][chrom], start, L).astype(np.float64)
            s2 = _span(fs["sumsq"][chrom], start, L).astype(np.float64)
            if x is not None:
                s1 -= x
                s2 -= x * x
            mean = np.maximum(s1, 0.0) / m
            var = np.maximum(s2, 0.0) / m - mean * mean
            spread[:, t] = np.sqrt(np.maximum(var, 0.0))
        else:
            if chrom not in fs["q"]:
                continue
            v = _span(fs["q"][chrom], start, L, NQ * len(QS))
            x32 = None if x is None else x.astype(np.float32)
            q25, q50, q75 = (loo_quantile(v[:, NQ * i:NQ * i + NQ], x32, n, q)
                             for i, q in enumerate(QS))
            center[:, t] = q50
            spread[:, t] = np.maximum(q75 - q25, 0.0)
    return center, spread


def direct(ds, cell: str, chrom: str, start: int, L: int, kind: str) -> tuple:
    """`window` by the plain route: every other cell type's track is read and numpy computes the
    statistic. For tests and the `check` command."""
    center = np.zeros((L, C.A), np.float64)
    spread = np.zeros((L, C.A), np.float64)
    with h5py.File(ds.config["average_h5"], "r") as fa:
        lists = {track: _ids(g.attrs["measurement_ids"]) for track, g in fa.items()}
    for track, ids in lists.items():
        t = C.TRACK_INDEX[track]
        vals = [ds._rate(m, chrom, start, L) for m in ids if ds.rows[m]["cell"] != cell]
        if not vals:
            continue
        R = np.stack(vals)
        if kind == "mean_std":
            center[:, t], spread[:, t] = R.mean(0), R.std(0)
        else:
            q25, q50, q75 = np.quantile(R.astype(np.float32).astype(np.float64), QS, axis=0)
            center[:, t], spread[:, t] = q50, q75 - q25
    return center, spread


# ------------------------------------------------------------------------------------ build
def build(reference, tables, out, tracks: list | None = None, chroms: list | None = None) -> list:
    from minicandi.dataset import OnionDataset
    ds = OnionDataset(tables, "train", {"context_bins": 1})
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    done = []
    with h5py.File(reference, "r") as fr:
        names = sorted(fr.keys())
        for track in (names if tracks is None else tracks):
            dst = out / f"{track}.h5"
            if dst.is_file():
                print(f"[cross_stats] {track}: exists, skipped", flush=True)
                continue
            gr = fr[track]
            ids = _ids(gr.attrs["measurement_ids"])
            n = len(ids)
            if n != int(gr.attrs["n_cells"]):
                raise ValueError(f"{track}: {n} ids, n_cells {int(gr.attrs['n_cells'])}")
            missing = [m for m in ids if m not in ds.rows]
            if missing:
                raise KeyError(f"assay {track}: {missing} not in {tables}/measurements.tsv")
            idx = [min(lo_index(q, n) + i, n - 1) for q in QS for i in range(NQ)]
            kth = sorted(set(idx))
            t0 = time.time()
            tmp = out / f"{track}.h5.part"
            with h5py.File(tmp, "w") as fo:
                fo.attrs["n_cells"] = n
                fo.attrs["measurement_ids"] = np.asarray(ids, dtype=h5py.string_dtype())
                fo.attrs["quantiles"] = np.asarray(QS)
                fo.attrs["order_index"] = np.asarray(idx)
                g2, gq = fo.create_group("sumsq"), fo.create_group("q")
                for chrom in (sorted(gr.keys()) if chroms is None else chroms):
                    nb = int(gr[chrom].shape[0])
                    d2 = g2.create_dataset(chrom, (nb,), np.float32, chunks=(min(4096, nb),),
                                           compression="gzip", shuffle=True)
                    dq = gq.create_dataset(chrom, (nb, len(idx)), np.float32,
                                           chunks=(min(4096, nb), len(idx)),
                                           compression="gzip", shuffle=True)
                    for k in range(0, nb, STEP):
                        L = min(STEP, nb - k)
                        R = np.empty((n, L), np.float64)
                        s1 = np.zeros(L, np.float64)
                        for i, m in enumerate(ids):
                            r = ds._rate(m, chrom, k, L)
                            if r is None:
                                raise ValueError(f"assay {track}: {m} has no depth_reads")
                            R[i] = r
                            s1 += r                 # the reference's order of summation
                        bad = int(np.count_nonzero(s1.astype(np.float32) != gr[chrom][k:k + L]))
                        if bad:
                            raise ValueError(f"assay {track} {chrom}: {bad} bins of the recomputed "
                                             f"sum differ from {reference}")
                        d2[k:k + L] = np.einsum("ij,ij->j", R, R).astype(np.float32)
                        P = np.partition(R.astype(np.float32), kth, axis=0)
                        dq[k:k + L] = P[idx].T
            tmp.rename(dst)
            done.append(track)
            print(f"[cross_stats] {track}: n = {n}, {time.time() - t0:.0f} s, "
                  f"{dst.stat().st_size / 1e9:.2f} GB", flush=True)
    return done


# ------------------------------------------------------------------------------------ check
def check(config, tables, out, windows: int = 6, seed: int = 0) -> dict:
    from minicandi.dataset import OnionDataset
    cfg = json.loads(Path(config).read_text())
    res = {"config": str(config), "windows": [], "kinds": {}}
    for kind in KINDS:
        c = dict(cfg, cross_cell_stats=kind)
        ds = OnionDataset(tables, "train", c, seed)
        rng = np.random.default_rng([seed, 911])
        L = ds.L
        cells = sorted({cl for (cl, _a) in ds.train_base})
        agg = {"max_abs_center": 0.0, "max_abs_spread": 0.0, "max_rel_center": 0.0,
               "max_rel_spread": 0.0, "center": [], "spread": [], "mean_channel_max_abs": 0.0}
        for w in range(windows):
            chrom = sorted(ds.n_bins)[int(rng.integers(len(ds.n_bins)))]
            start = int(rng.integers(0, ds.n_bins[chrom] - L))
            cell = cells[int(rng.integers(len(cells)))]
            ce, sp = window(ds, cell, chrom, start, L)
            dc, dsp = direct(ds, cell, chrom, start, L, kind)
            for name, got, want in (("center", ce, dc), ("spread", sp, dsp)):
                d = np.abs(got - want)
                agg[f"max_abs_{name}"] = max(agg[f"max_abs_{name}"], float(d.max()))
                agg[f"max_rel_{name}"] = max(agg[f"max_rel_{name}"],
                                             float((d / (np.abs(want) + 1.0)).max()))
                agg[name].append(got)
            if kind == "mean_std":
                agg["mean_channel_max_abs"] = max(
                    agg["mean_channel_max_abs"],
                    float(np.abs(ce - ds.average(cell, chrom, start, L)).max()))
            if kind == KINDS[0]:
                res["windows"].append({"cell": cell, "chrom": chrom, "start": start})
        for name in ("center", "spread"):
            a = np.stack(agg.pop(name))
            z = np.log1p(a)
            agg[f"{name}_range"] = {
                "finite": bool(np.isfinite(a).all()), "min": float(a.min()),
                "max": float(a.max()), "mean": float(a.mean()),
                "share_zero": float((a == 0).mean()), "log1p_mean": float(z.mean()),
                "log1p_p99": float(np.quantile(z, 0.99)), "log1p_max": float(z.max())}
        agg["pass"] = bool(agg["max_rel_center"] < 1e-3 and agg["max_rel_spread"] < 1e-3
                           and agg["center_range"]["finite"] and agg["spread_range"]["finite"]
                           and agg["center_range"]["min"] >= 0 and agg["spread_range"]["min"] >= 0)
        res["kinds"][kind] = agg
    res["pass"] = all(v["pass"] for v in res["kinds"].values())
    Path(out).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))
    print("CHECK PASS" if res["pass"] else "CHECK FAIL")
    return res


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--reference", required=True)
    b.add_argument("--tables", required=True)
    b.add_argument("--out", required=True)
    b.add_argument("--task", type=int)
    b.add_argument("--per", type=int, default=1)
    b.add_argument("--chroms")
    c = sub.add_parser("check")
    c.add_argument("--config", required=True)
    c.add_argument("--tables", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--windows", type=int, default=6)
    a = p.parse_args(argv)
    if a.cmd == "build":
        tracks = None
        if a.task is not None:
            with h5py.File(a.reference, "r") as f:
                names = sorted(f.keys())
            tracks = names[a.task * a.per:(a.task + 1) * a.per]
        build(a.reference, a.tables, a.out, tracks, a.chroms.split(",") if a.chroms else None)
        return 0
    return 0 if check(a.config, a.tables, a.out, a.windows)["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
