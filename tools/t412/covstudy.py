"""t412 covariate study: how each sequencing covariate changes the binned count signal.

Measures, on EIC training rows only (tables eic_v1_3_1, in_eic == train), on chr1, chr8 and chr21
(25 bp bins, genome mask applied), and turns the measurements into `priors.json` for the
synthetic-data generator.

Rows used for the priors ("prior rows"): in_eic == train, minus
  * the shifted-setup holdout: every row (base and augmented views) of a narrow-histone
    experiment with a base row from lab "Michael Snyder, Stanford" or a paired-end 100 bp base
    row (in eic_v1_3_1 this is ENCSR987PNT only; the Snyder ATAC-seq rows stay prior rows);
  * ChIP controls that no EIC row cites (control_measurement_id) and controls without a cell.
The holdout rows are measured too, but only as an out-of-sample check of the priors.
With COVSTUDY_EXCLUDE=<file> (a held-out fold) the listed experiments, all views, are removed
from every stage, and priors.json records them in source.exclude_experiments.

Stages (each is idempotent: it skips outputs that exist):
  features   GC fraction of a 225 bp window centred on each bin (gc225), valid mask
  mapproxy   empirical multi-mapping excess per bin: log of (mean normalised MAPQ-0 view + 0.1) /
             (mean normalised base + 0.1) over prior-row MAPQ-0 pairs of experiments with no crop
             arm; and the crop-36 sensitivity track (mean log ratio crop36 / base, prior rows)
  tracks     per base row: summary statistics, autocorrelation, peaks, domains, curves;
             1 kb and 200 bp log1p(relative signal) arrays for correlations
  pairs      per augmented view: stratified sums of view and base (mappability x GC, signal
             level), profile statistics of both, thinning checks for depth views
  aggregate  read-length model, run-type / MAPQ / dedup effects, between-experiment regression,
             biology priors, blind-setup entry, out-of-sample checks; writes agg/
  verify     the crop and MAPQ-0 stratified effects recomputed on chr12 (other loci)

Counts are the ENCODE/MACS2 fragment pileup at the bin centre (h5 attr counting_rule): every
tagAlign line is extended by extsize (ChIP: fragment length; DNase/ATAC: shift -75, extsize 150).
A paired-end base row counts both mates as lines (provenance lines_per_fragment = 2); the `se`
view counts read 1 only.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import h5py
import numpy as np

TABLES = os.environ.get("COVSTUDY_TABLES", "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_1")
GENOME = os.environ.get("COVSTUDY_GENOME", "/project/def-maxwl/mforooz/ONION/genome")
OUT = os.environ.get("COVSTUDY_OUT", "/scratch/mforooz/t412/covstudy")
#: COVSTUDY_CHROMS / COVSTUDY_VERIFY exist only for the local smoke test on tiny synthetic tables
CHROMS = tuple(os.environ.get("COVSTUDY_CHROMS", "chr1,chr8,chr21").split(","))
VERIFY_CHROMS = tuple(os.environ.get("COVSTUDY_VERIFY", "chr12").split(","))
#: a held-out fold (file, one experiment id per line): every row and view of those experiments
#: is neither a prior nor a holdout row in any stage; run it with its own COVSTUDY_OUT
EXCLUDE = os.environ.get("COVSTUDY_EXCLUDE", "")
RES = 25
SNYDER = "Michael Snyder, Stanford"
CONTROL = "chipseq-control"

ACF_LAGS = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 320, 400)
GC_EDGES = (0.0, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 1.0001)
GC_FINE = tuple(np.round(np.arange(0.20, 0.7501, 0.025), 3))
#: mappability strata: quantiles of the multi-mapping excess over valid bins of CHROMS
MAP_Q = (0.5, 0.75, 0.9, 0.95, 0.98, 0.99, 0.995, 0.999)
SIG_EDGES = (-1.0, 0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 1e18)  # relative signal of the base
ENRICH_REL, ENRICH_P = 4.0, 1e-3
DOMAIN_REL, DOMAIN_W = 2.0, 40
PSEUDO = 0.1


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ----------------------------------------------------------------------------- rows

def excluded_ids(path=None):
    path = EXCLUDE if path is None else path
    if not path:
        return set()
    ids = {ln.split("#", 1)[0].strip() for ln in open(path, encoding="utf-8")} - {""}
    if not ids:
        raise ValueError(f"{path}: no experiment ids")
    return ids


def read_rows(tables=TABLES, exclude=None):
    rows = list(csv.DictReader(open(Path(tables) / "measurements.tsv"), delimiter="\t"))
    xids = excluded_ids(exclude)
    for r in rows:
        r["excluded"] = bool(xids) and any(
            (v or "").split(".", 1)[0] in xids for v in (
                r["experiment"], r["measurement_id"], r.get("parent_measurement_id"),
                r.get("reads_subset_of")))
    by = {r["measurement_id"]: r for r in rows}
    train = [r for r in rows if r["in_eic"] == "train"]
    hold_exp = set()
    for r in train:
        if r["arm_knob"]:
            continue
        if r["assay_class"] == "narrow_histone" and (
                r["lab"] == SNYDER or (r["run_type"] == "paired-ended"
                                       and r["read_length"] == "100")):
            hold_exp.add(r["experiment"])
    cited = {by[r["control_measurement_id"]]["experiment"] for r in rows
             if r["eic_track"] and r["control_measurement_id"] in by}
    for r in rows:
        r["holdout"] = r["experiment"] in hold_exp
        drop = (r["assay"] == CONTROL and (not r["cell"] or r["experiment"] not in cited))
        r["dropped_control"] = drop
        if r["excluded"]:
            r["holdout"] = False
        r["prior"] = r["in_eic"] == "train" and not r["holdout"] and not drop and not r["excluded"]
        r["usable"] = (r["in_eic"] == "train" and not drop  # prior rows + holdout rows
                       and not r["excluded"])
        r["path"] = r["counts_path"][3:] if r["counts_path"].startswith("h5:") else r["counts_path"]
    return rows, by


def base_of(r, by):
    p = by.get(r["parent_measurement_id"])
    return p if (p and os.path.exists(p["path"])) else None


# ----------------------------------------------------------------------------- io

def load_counts(path, chroms):
    with h5py.File(path, "r") as f:
        attrs = {k: (v.item() if hasattr(v, "item") else v) for k, v in f.attrs.items()}
        return {c: f[c][:].astype(np.float64) for c in chroms}, attrs


_F = {}


def feats(chroms):
    key = tuple(chroms)
    if key not in _F:
        d = {}
        with h5py.File(Path(OUT) / "features.h5", "r") as f:
            for c in chroms:
                d[c] = {"valid": f["valid"][c][:].astype(bool), "gc": f["gc225"][c][:]}
                if "mapproxy" in f:
                    d[c]["map"] = f["mapproxy"][c][:]
                    d[c]["mapcls"] = np.searchsorted(f["mapproxy"].attrs["cuts"], d[c]["map"],
                                                     side="right").astype(np.int16)
                d[c]["gccls"] = (np.searchsorted(GC_EDGES, d[c]["gc"], side="right") - 1
                                 ).clip(0, len(GC_EDGES) - 2).astype(np.int16)
        _F[key] = d
    return _F[key]


def cat(arrs, chroms, F, key=None):
    if key is None:
        return np.concatenate([arrs[c][F[c]["valid"]] for c in chroms])
    return np.concatenate([F[c][key][F[c]["valid"]] for c in chroms])


# ----------------------------------------------------------------------------- features

def stage_features(_args):
    out = Path(OUT) / "features.h5"
    if out.exists():
        log("features exist")
        return
    chroms = CHROMS + VERIFY_CHROMS
    with h5py.File(Path(GENOME) / "dna.h5") as dna, h5py.File(Path(GENOME) / "mask.h5") as mk, \
            h5py.File(str(out) + ".tmp", "w") as f:
        for c in chroms:
            seq = dna[c][:]
            n = mk[c].shape[0]
            seq = seq[: n * RES].reshape(n, RES)
            gc = ((seq == 1) | (seq == 2)).sum(1).astype(np.float64)
            ok = (seq != 4).sum(1).astype(np.float64)
            k = np.ones(9)
            gcw = np.convolve(gc, k, "same") / np.maximum(np.convolve(ok, k, "same"), 1)
            f.create_dataset(f"gc225/{c}", data=gcw.astype(np.float32), compression="gzip")
            f.create_dataset(f"valid/{c}", data=mk[c][:].astype(np.uint8), compression="gzip")
            log("features", c, n)
    os.replace(str(out) + ".tmp", out)


# ----------------------------------------------------------------------------- mapproxy

def _accum(task):
    """Sum of normalised base and view over a list of (view path, base path)."""
    pairs, chroms, mode = task
    F = feats(CHROMS)
    sb = {c: None for c in chroms}
    sv = {c: None for c in chroms}
    n = 0
    for vp, bp in pairs:
        v, _ = load_counts(vp, chroms)
        b, _ = load_counts(bp, chroms)
        mv = np.mean(cat(v, CHROMS, F))
        mb = np.mean(cat(b, CHROMS, F))
        if mv <= 0 or mb <= 0:
            continue
        for c in chroms:
            if mode == "ratio":
                x = np.log((v[c] / mv + PSEUDO) / (b[c] / mb + PSEUDO))
                sv[c] = x if sv[c] is None else sv[c] + x
            else:
                sv[c] = v[c] / mv if sv[c] is None else sv[c] + v[c] / mv
                sb[c] = b[c] / mb if sb[c] is None else sb[c] + b[c] / mb
        n += 1
    return sv, sb, n


def _sum_tasks(tasks, workers, chroms):
    tot_v = {c: 0.0 for c in chroms}
    tot_b = {c: 0.0 for c in chroms}
    n = 0
    with Pool(workers) as pool:
        for sv, sb, k in pool.imap_unordered(_accum, tasks):
            if k == 0:
                continue
            for c in chroms:
                tot_v[c] = tot_v[c] + sv[c]
                if sb[c] is not None:
                    tot_b[c] = tot_b[c] + sb[c]
            n += k
    return tot_v, tot_b, n


def stage_mapproxy(args):
    out = Path(OUT) / "features.h5"
    with h5py.File(out, "r") as f:
        if "mapproxy" in f and "crop36" in f:
            log("mapproxy exists")
            return
    rows, by = read_rows()
    crop_exp = {r["experiment"] for r in rows if r["arm_knob"] == "crop"}
    chroms = CHROMS + VERIFY_CHROMS
    mq = [(r["path"], base_of(r, by)["path"]) for r in rows
          if r["prior"] and r["arm_knob"] == "mapq" and base_of(r, by)
          and r["experiment"] not in crop_exp]
    if not mq:  # smoke-test tables: every experiment has a crop arm
        mq = [(r["path"], base_of(r, by)["path"]) for r in rows
              if r["prior"] and r["arm_knob"] == "mapq" and base_of(r, by)]
    cr = [(r["path"], base_of(r, by)["path"]) for r in rows
          if r["prior"] and r["arm_knob"] == "crop" and r["arm_value"] == "36" and base_of(r, by)]
    log(f"mapproxy from {len(mq)} MAPQ-0 pairs; crop36 track from {len(cr)} pairs")
    chunk = max(1, len(mq) // (args.workers * 2))
    tv, tb, n = _sum_tasks([(mq[i:i + chunk], chroms, "sum") for i in range(0, len(mq), chunk)],
                           args.workers, chroms)
    tv2, _, n2 = _sum_tasks([([p], chroms, "ratio") for p in cr], args.workers, chroms)
    F = feats(CHROMS)
    with h5py.File(out, "a") as f:
        m = {c: np.log((tv[c] / n + PSEUDO) / (tb[c] / n + PSEUDO)).astype(np.float32)
             for c in chroms}
        allv = np.concatenate([m[c][F[c]["valid"]] for c in CHROMS])
        cuts = np.quantile(allv, MAP_Q)
        for c in chroms:
            f.create_dataset(f"mapproxy/{c}", data=m[c], compression="gzip")
            f.create_dataset(f"panbase/{c}", data=(tb[c] / n).astype(np.float32),
                             compression="gzip")
            f.create_dataset(f"crop36/{c}", data=(tv2[c] / n2).astype(np.float32),
                             compression="gzip")
        f["mapproxy"].attrs.update({"cuts": cuts, "quantiles": MAP_Q, "n_pairs": n,
                                    "rule": "log((mean_e mq0_e/m_e + 0.1)/(mean_e base_e/m_e + "
                                            "0.1)); m_e = mean over valid bins of chr1,8,21"})
        f["crop36"].attrs.update({"n_pairs": n2, "rule": "mean_e log((crop36_e/m + 0.1)/"
                                                         "(base_e/m + 0.1))"})
    log("mapproxy cuts", cuts.round(4).tolist())
    _F.clear()


# ----------------------------------------------------------------------------- track stats

def _runs(mask):
    d = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    s = np.flatnonzero(d == 1)
    e = np.flatnonzero(d == -1)
    return s, e


def _movavg(x, valid, w):
    k = np.ones(w)
    num = np.convolve(np.where(valid, x, 0.0), k, "same")
    den = np.convolve(valid.astype(np.float64), k, "same")
    return num / np.maximum(den, 1)


def profile_stats(arrs, chroms, F, extra=True):
    """Statistics of one track over the valid bins of `chroms` (dict of float64 arrays)."""
    from scipy.stats import poisson
    allc = cat(arrs, chroms, F)
    m = allc.mean()
    s = {"mean_cov": m, "n_valid": int(allc.size), "total": float(allc.sum())}
    if m <= 0:
        return s, None
    rel_all = allc / m
    srt = np.sort(allc)[::-1]
    cs = np.cumsum(srt)
    for q in (0.001, 0.01, 0.1):
        s[f"top{q * 100:g}pct_frac"] = float(cs[int(q * srt.size) - 1] / cs[-1])
    qs_ = (0.5, 0.75, 0.9, 0.95, 0.99, 0.999, 0.9999)
    for q, val in zip(qs_, np.quantile(rel_all, qs_)):
        s[f"rel_q{q}"] = float(val)
    s["zero_frac"] = float((allc == 0).mean())
    # zero fraction after thinning every fragment to mean coverage 1: P(0) = (1-p)^c
    p = min(1.0, 1.0 / m)
    s["zero_frac_at_cov1"] = float(np.mean((1 - p) ** allc)) if p < 1 else s["zero_frac"]
    # autocorrelation of log1p(rel), direct dot products, invalid bins set to 0 after centring
    x = {c: np.log1p(arrs[c] / m) for c in chroms}
    mu = np.mean(np.concatenate([x[c][F[c]["valid"]] for c in chroms]))
    num = np.zeros(len(ACF_LAGS))
    den = np.zeros(len(ACF_LAGS))
    var = 0.0
    nv = 0
    for c in chroms:
        v = F[c]["valid"]
        y = np.where(v, x[c] - mu, 0.0)
        var += float(y @ y)
        nv += int(v.sum())
        vf = v.astype(np.float64)
        for i, k in enumerate(ACF_LAGS):
            num[i] += float(y[:-k] @ y[k:])
            den[i] += float(vf[:-k] @ vf[k:])
    acf = (num / den) / (var / nv)
    s["acf"] = acf.round(5).tolist()
    below = np.flatnonzero(acf < math.exp(-1))
    if below.size == 0:
        s["acf_len_bins"] = float(ACF_LAGS[-1])
    elif below[0] == 0:
        s["acf_len_bins"] = float(ACF_LAGS[0])
    else:
        i = below[0]
        l0, l1 = math.log(ACF_LAGS[i - 1]), math.log(ACF_LAGS[i])
        a0, a1 = acf[i - 1], acf[i]
        s["acf_len_bins"] = float(math.exp(l0 + (a0 - math.exp(-1)) / (a0 - a1) * (l1 - l0)))
    # GC curve and slope, mappability curve
    gc = cat(None, chroms, F, "gc")
    gidx = np.searchsorted(GC_FINE, gc) - 1
    curve = []
    for i in range(len(GC_FINE) - 1):
        sel = gidx == i
        curve.append(float(rel_all[sel].mean()) if sel.sum() >= 1000 else float("nan"))
    s["gc_curve_fine"] = curve
    mids = np.array([(GC_FINE[i] + GC_FINE[i + 1]) / 2 for i in range(len(GC_FINE) - 1)])
    ok = np.isfinite(curve) & (mids >= 0.30) & (mids <= 0.65) & (np.array(curve) > 0)
    s["gc_slope"] = float(np.polyfit(mids[ok], np.log(np.array(curve)[ok]), 1)[0]) \
        if ok.sum() >= 4 else float("nan")
    if "mapcls" in F[chroms[0]]:
        mc = np.concatenate([F[c]["mapcls"][F[c]["valid"]] for c in chroms])
        mcurve = [float(rel_all[mc == k].mean()) for k in range(len(MAP_Q) + 1)]
        s["map_curve"] = mcurve
        s["map_slope"] = float(math.log(max(mcurve[-1], 1e-6) / max(mcurve[0], 1e-6)))
    if not extra:
        return s, None
    # peaks (enriched runs) and domains
    thr = poisson.isf(ENRICH_P, m)
    lens, heights, dlen = [], [], []
    n_enr = n_dom = 0
    for c in chroms:
        v = F[c]["valid"]
        a = arrs[c]
        e = v & (a / m >= ENRICH_REL) & (a > thr)
        gap = ~e & np.r_[False, e[:-1]] & np.r_[e[1:], False] & v
        e2 = e | gap
        st, en = _runs(e2)
        n_enr += int(e.sum())
        if st.size:
            lens.append(en - st)
            xx = np.append(a / m, 0.0)
            heights.append(np.maximum.reduceat(xx, np.column_stack([st, en]).ravel())[::2])
        sm = _movavg(a / m, v, DOMAIN_W)
        d = v & (sm >= DOMAIN_REL)
        ds, de = _runs(d)
        n_dom += int(d.sum())
        if ds.size:
            dlen.append(de - ds)
    lens = np.concatenate(lens) if lens else np.zeros(0)
    heights = np.concatenate(heights) if heights else np.zeros(0)
    dlen = np.concatenate(dlen) if dlen else np.zeros(0)
    nv_all = rel_all.size
    s["enriched_frac"] = n_enr / nv_all
    s["n_peaks_per_mb"] = lens.size / (nv_all * RES / 1e6)
    s["peak_len_bins_q"] = np.quantile(lens, [0.1, 0.5, 0.9]).tolist() if lens.size else None
    s["peak_len_bins_mean"] = float(lens.mean()) if lens.size else None
    s["peak_height_rel_q"] = np.quantile(heights, [0.1, 0.5, 0.9, 0.99]).tolist() \
        if heights.size else None
    s["domain_frac"] = n_dom / nv_all
    long_d = dlen[dlen >= 8]
    s["domain_len_bins_q"] = np.quantile(long_d, [0.1, 0.5, 0.9]).tolist() if long_d.size \
        else None
    s["domain_len_bins_mean"] = float(long_d.mean()) if long_d.size else None
    # local overdispersion at coverage level: var = mu + phi mu^2 within strata of 41-bin mean
    mus, vs, ms = [], [], []
    loc = np.concatenate([_movavg(arrs[c], F[c]["valid"], 41)[F[c]["valid"]] for c in chroms])
    qs = np.quantile(loc, np.linspace(0, 1, 21))
    li = np.searchsorted(qs[1:-1], loc)
    phis = []
    for k in range(20):
        sel = li == k
        if sel.sum() < 1000:
            continue
        mk, vk = allc[sel].mean(), allc[sel].var()
        if mk > 1:
            phis.append((vk - mk) / mk ** 2)
    s["nb_phi_local"] = float(np.median(phis)) if phis else float("nan")
    # arrays for correlations: log1p(rel) averaged at 200 bp and 1 kb over valid bins
    arr = {}
    for w, name in ((8, "b200"), (40, "b1k")):
        parts = []
        for c in chroms:
            v = F[c]["valid"]
            n = (v.size // w) * w
            num = np.where(v, arrs[c] / m, 0.0)[:n].reshape(-1, w).sum(1)
            den = v[:n].reshape(-1, w).sum(1)
            parts.append(np.where(den >= w // 2, np.log1p(num / np.maximum(den, 1)), np.nan))
        arr[name] = np.concatenate(parts).astype(np.float32)
    return s, arr


def _track_job(task):
    r, outdir = task
    mid = r["measurement_id"]
    jp = Path(outdir) / "tracks" / f"{mid}.json"
    if jp.exists():
        return mid, "skip"
    try:
        F = feats(CHROMS)
        arrs, attrs = load_counts(r["path"], CHROMS)
        s, arr = profile_stats(arrs, CHROMS, F)
        s["extsize"] = attrs.get("ext_extsize")
        s["ext_shift"] = attrs.get("ext_shift")
        s["measurement_id"] = mid
        if arr is not None:
            np.savez(Path(outdir) / "arrays" / f"{mid}.npz", **arr)
        tmp = str(jp) + ".tmp"
        json.dump(s, open(tmp, "w"))
        os.replace(tmp, jp)
        return mid, "ok"
    except Exception as e:  # noqa: BLE001
        return mid, f"ERR {e!r}"


def shard(items, args):
    i, n = (int(x) for x in args.shard.split("/"))
    return [x for k, x in enumerate(items) if k % n == i]


def stage_tracks(args):
    rows, by = read_rows()
    for d in ("tracks", "arrays"):
        (Path(OUT) / d).mkdir(parents=True, exist_ok=True)
    todo = [r for r in rows if r["in_eic"] == "train" and not r["arm_knob"] and not r["excluded"]
            and os.path.exists(r["path"])]
    todo = shard(todo, args)
    log(f"tracks: {len(todo)} train base rows")
    with Pool(args.workers) as pool:
        for i, (mid, st) in enumerate(pool.imap_unordered(_track_job, [(r, OUT) for r in todo])):
            if st != "skip":
                log(i, mid, st)


# ----------------------------------------------------------------------------- pairs

def strat_sums(v, b, chroms, F, mb):
    out = {}
    vv = cat(v, chroms, F)
    bb = cat(b, chroms, F)
    if "mapcls" in F[chroms[0]]:
        mc = cat(None, chroms, F, "mapcls").astype(np.int64)
        gcc = cat(None, chroms, F, "gccls").astype(np.int64)
        idx = mc * (len(GC_EDGES) - 1) + gcc
        K = (len(MAP_Q) + 1) * (len(GC_EDGES) - 1)
        out["mapgc"] = {"V": np.bincount(idx, vv, K).tolist(), "B": np.bincount(idx, bb, K).tolist(),
                        "n": np.bincount(idx, None, K).tolist()}
    rel = bb / mb
    si = np.searchsorted(SIG_EDGES, rel, side="left") - 1
    si = si.clip(0, len(SIG_EDGES) - 2)
    K = len(SIG_EDGES) - 1
    out["signal"] = {"V": np.bincount(si, vv, K).tolist(), "B": np.bincount(si, bb, K).tolist(),
                     "n": np.bincount(si, None, K).tolist()}
    return out, vv, bb


def _pair_job(task):
    r, b, outdir, chroms, tag = task
    mid = r["measurement_id"]
    jp = Path(outdir) / f"pairs{tag}" / f"{mid}.json"
    if jp.exists():
        return mid, "skip"
    try:
        F = feats(chroms)
        v, va = load_counts(r["path"], chroms)
        bc, ba = load_counts(b["path"], chroms)
        mb = cat(bc, chroms, F).mean()
        mv = cat(v, chroms, F).mean()
        s = {"measurement_id": mid, "base": b["measurement_id"], "knob": r["arm_knob"],
             "value": r["arm_value"], "chroms": list(chroms), "mean_view": mv, "mean_base": mb,
             "extsize_view": va.get("ext_extsize"), "extsize_base": ba.get("ext_extsize")}
        ss, vv, bb = strat_sums(v, bc, chroms, F, mb)
        s["strata"] = ss
        lv, lb = np.log1p(vv / mv), np.log1p(bb / mb)
        s["pearson_log1p"] = float(np.corrcoef(lv, lb)[0, 1])
        s["pearson_raw"] = float(np.corrcoef(vv, bb)[0, 1])
        if tag == "":
            extra = r["arm_knob"] in ("se", "crop", "mapq", "nodedup")
            s["view_stats"], _ = profile_stats(v, chroms, F, extra=extra)
            s["base_stats"], _ = profile_stats(bc, chroms, F, extra=extra)
            if r["arm_knob"] == "depth":
                p = float(r["arm_value"])
                pos = bb > 0
                s["thin"] = {"p": p, "frac_view_gt_base": float((vv > bb).mean()),
                             "sum_ratio": float(vv.sum() / bb.sum()),
                             "var_ratio_binomial": float(np.sum((vv - p * bb)[pos] ** 2)
                                                         / np.sum(p * (1 - p) * bb[pos]))}
        tmp = str(jp) + ".tmp"
        json.dump(s, open(tmp, "w"))
        os.replace(tmp, jp)
        return mid, "ok"
    except Exception as e:  # noqa: BLE001
        return mid, f"ERR {e!r}"


def pair_list(rows, by, knobs, depth_sample=48):
    out = []
    nd = Counter()
    for r in rows:
        if not r["usable"] or r["arm_knob"] not in knobs:
            continue
        b = base_of(r, by)
        if b is None:
            continue
        if r["arm_knob"] == "depth":
            k = (r["assay_class"], r["arm_value"])
            if nd[k] >= depth_sample // 4:
                continue
            nd[k] += 1
        out.append((r, b))
    return out


def stage_pairs(args):
    rows, by = read_rows()
    (Path(OUT) / "pairs").mkdir(parents=True, exist_ok=True)
    pl = pair_list(rows, by, ("crop", "se", "mapq", "nodedup", "depth"))
    pl = shard(pl, args)
    log(f"pairs: {len(pl)}", Counter(r["arm_knob"] for r, _ in pl))
    tasks = [(r, b, OUT, CHROMS, "") for r, b in pl]
    with Pool(args.workers) as pool:
        for i, (mid, st) in enumerate(pool.imap_unordered(_pair_job, tasks)):
            if st != "skip":
                log(i, mid, st)


def stage_verify(args):
    rows, by = read_rows()
    (Path(OUT) / "pairs_verify").mkdir(parents=True, exist_ok=True)
    pl = pair_list(rows, by, ("crop", "mapq", "se"))
    pl = shard(pl, args)
    log(f"verify pairs on {VERIFY_CHROMS}: {len(pl)}")
    tasks = [(r, b, OUT, VERIFY_CHROMS, "_verify") for r, b in pl]
    with Pool(args.workers) as pool:
        for i, (mid, st) in enumerate(pool.imap_unordered(_pair_job, tasks)):
            if st != "skip":
                log(i, mid, st)


# ----------------------------------------------------------------------------- aggregate

NMAP = len(MAP_Q) + 1
NGC = len(GC_EDGES) - 1


def map_labels():
    q = (0.0,) + MAP_Q + (1.0,)
    return [f"q{q[i]:g}-{q[i + 1]:g}" for i in range(NMAP)]


def stratum_logratio(p, by_map=True):
    """Depth-normalised log ratio per mappability stratum (GC collapsed) and per GC stratum."""
    st = p["strata"]["mapgc"]
    V = np.array(st["V"]).reshape(NMAP, NGC)
    B = np.array(st["B"]).reshape(NMAP, NGC)
    tv, tb = V.sum(), B.sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        rm = np.log((V.sum(1) / tv) / (B.sum(1) / tb))
        rg = np.log((V.sum(0) / tv) / (B.sum(0) / tb))
        rmg = np.log((V / tv) / (B / tb))
    return rm, rg, rmg, B.sum(1)


def signal_logratio(p):
    st = p["strata"]["signal"]
    V, B = np.array(st["V"]), np.array(st["B"])
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log((V / V.sum()) / (B / B.sum()))


FORMS = {"inv_L": lambda L: 1.0 / np.asarray(L, float),
         "log_L": lambda L: np.log(np.asarray(L, float)),
         "exp_sat_tau20": lambda L: np.exp(-(np.asarray(L, float) - 36) / 20.0),
         "exp_sat_tau40": lambda L: np.exp(-(np.asarray(L, float) - 36) / 40.0)}


def fit_readlen(items, form):
    """items: list of (L_view, L_base, r[NMAP]); per stratum r = beta (h(Lv) - h(Lb)) + c,
    c common to the pair (absorbs the depth normalisation). Returns beta[NMAP] with the
    pair offsets removed by centring each pair's r on the q0-0.5 stratum (well mappable)."""
    h = FORMS[form]
    X, Y = [], []
    for Lv, Lb, r in items:
        X.append(h(Lv) - h(Lb))
        Y.append(r - r[0])
    X, Y = np.array(X), np.array(Y)
    ok = np.isfinite(Y)
    Yz = np.where(ok, Y, 0.0)
    beta = (X @ Yz) / np.maximum((X ** 2) @ ok, 1e-12)
    resid = np.where(ok, Y - np.outer(X, beta), np.nan)
    return beta, resid


def ols(X, y):
    ok = np.isfinite(y) & np.all(np.isfinite(X), 1)
    coef, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
    return coef, ok


def stage_aggregate(args):
    rows, by = read_rows()
    agg = Path(OUT) / "agg"
    agg.mkdir(exist_ok=True)
    T = {}
    for p in (Path(OUT) / "tracks").glob("*.json"):
        s = json.load(open(p))
        T[s["measurement_id"]] = s
    P = {}
    for p in (Path(OUT) / "pairs").glob("*.json"):
        s = json.load(open(p))
        P[s["measurement_id"]] = s
    PV = {}
    for p in (Path(OUT) / "pairs_verify").glob("*.json"):
        s = json.load(open(p))
        PV[s["measurement_id"]] = s
    # cached outputs of excluded (or unknown) rows never enter the aggregate
    T = {m: s for m, s in T.items() if m in by and not by[m]["excluded"]}
    P = {m: s for m, s in P.items() if m in by and not by[m]["excluded"]
         and not by.get(s.get("base"), {}).get("excluded")}
    PV = {m: s for m, s in PV.items() if m in by and not by[m]["excluded"]}
    with h5py.File(Path(OUT) / "features.h5", "r") as f:
        cuts = f["mapproxy"].attrs["cuts"].tolist()
        n_mq = int(f["mapproxy"].attrs["n_pairs"])
        F = feats(CHROMS)
        mp = np.concatenate([f["mapproxy"][c][:][F[c]["valid"]] for c in CHROMS])
        c36 = np.concatenate([f["crop36"][c][:][F[c]["valid"]] for c in CHROMS])
        n_c36 = int(f["crop36"].attrs["n_pairs"])
    res = {"map_strata": map_labels(), "map_cuts": cuts, "gc_edges": list(GC_EDGES)}
    # proxy agreement: multi-mapping excess vs crop36 sensitivity
    mc = np.searchsorted(cuts, mp, side="right")
    res["proxy_check"] = {
        "spearman_like_pearson_of_ranks": float(np.corrcoef(np.argsort(np.argsort(mp)),
                                                            np.argsort(np.argsort(c36)))[0, 1]),
        "crop36_mean_by_map_stratum": [float(c36[mc == k].mean()) for k in range(NMAP)],
        "n_mapq_pairs": n_mq, "n_crop36_pairs": n_c36,
        "bin_frac_by_map_stratum": [float((mc == k).mean()) for k in range(NMAP)]}
    log("proxy check", res["proxy_check"])

    # ---------------- A1 read length (crop)
    crop = [(by[m], s) for m, s in P.items() if s["knob"] == "crop"]
    items_fit, items_hold, tsv = [], [], []
    for r, s in crop:
        b = by[s["base"]]
        Lv, Lb = int(r["read_length"]), int(b["read_length"])
        rm, rg, rmg, nB = stratum_logratio(s)
        glob = (s["mean_view"] / s["mean_base"]) / (float(r["depth_reads"]) /
                                                     float(b["depth_reads"]))
        it = (Lv, Lb, rm)
        (items_hold if r["holdout"] else items_fit).append(it)
        tsv.append([r["measurement_id"], r["assay"], r["assay_class"], r["lab"], Lv, Lb,
                    "holdout" if r["holdout"] else "prior", round(glob, 4)]
                   + [round(x, 4) for x in rm] + [round(x, 4) for x in rg])
    hdr = (["measurement_id", "assay", "class", "lab", "L_view", "L_base", "set",
            "cov_per_read_ratio"] + [f"map_{x}" for x in map_labels()]
           + [f"gc_{GC_EDGES[i]:g}-{GC_EDGES[i + 1]:g}" for i in range(NGC)])
    write_tsv(agg / "crop_pairs.tsv", hdr, tsv)
    rl = {"n_fit_pairs": len(items_fit), "n_holdout_pairs": len(items_hold),
          "fit_pairs_by_L": Counter(f"{a}vs{b}" for a, b, _ in items_fit),
          "holdout_pairs_by_L": Counter(f"{a}vs{b}" for a, b, _ in items_hold), "forms": {}}
    rng = np.random.default_rng(0)
    for form in FORMS:
        beta, resid = fit_readlen(items_fit, form)
        h = FORMS[form]
        boots = []
        for _ in range(500):
            idx = rng.integers(0, len(items_fit), len(items_fit))
            bb, _ = fit_readlen([items_fit[i] for i in idx], form)
            boots.append(bb)
        boots = np.array(boots)
        pred = {}
        for L0, L1 in ((36, 100), (50, 100), (76, 100), (36, 76)):
            d = h(L1) - h(L0)
            pred[f"{L0}to{L1}"] = {"mean": (beta * d).round(4).tolist(),
                                   "sd_boot": (boots * d).std(0).round(4).tolist()}
        # out-of-sample: holdout pairs (base 100 bp)
        oos = []
        for Lv, Lb, r in items_hold:
            obs = r - r[0]
            pr = beta * (h(Lv) - h(Lb))
            ok = np.isfinite(obs)
            oos.append({"L": f"{Lv}vs{Lb}", "obs": obs.round(4).tolist(),
                        "pred": pr.round(4).tolist(),
                        "rmse": float(np.sqrt(np.mean((obs[ok] - pr[ok]) ** 2))),
                        "slope_obs_on_pred": float(np.polyfit(pr[ok], obs[ok], 1)[0])})
        in_rmse = float(np.sqrt(np.nanmean(resid ** 2)))
        # second out-of-sample check: fit on pairs whose base is <= 76 bp, predict the prior
        # pairs whose base is 100 bp (Snyder ATAC-seq)
        le76 = [it for it in items_fit if it[1] <= 76]
        b76, _ = fit_readlen(le76, form)
        chk = []
        for Lv, Lb, r in items_fit:
            if Lb != 100:
                continue
            obs = r - r[0]
            pr = b76 * (h(Lv) - h(Lb))
            ok = np.isfinite(obs)
            chk.append({"L": f"{Lv}vs{Lb}", "obs": obs.round(4).tolist(),
                        "pred": pr.round(4).tolist(),
                        "rmse": float(np.sqrt(np.mean((obs[ok] - pr[ok]) ** 2))),
                        "slope_obs_on_pred": float(np.polyfit(pr[ok], obs[ok], 1)[0])})
        rl["forms"][form] = {"beta": beta.round(5).tolist(), "in_sample_rmse": in_rmse,
                             "pred": pred, "holdout": oos, "beta_fit_le76": b76.round(5).tolist(),
                             "check_base100_from_le76_fit": chk}
    # holdout check summarised over forms
    res["read_length"] = rl
    res["read_length_by_run_type"] = readlen_by_run_type(crop, by, rng)
    # GC dependence of the crop effect (36 vs 76 only, prior)
    g36 = [stratum_logratio(s)[1] for r, s in crop if not r["holdout"] and r["read_length"] == "36"
           and by[s["base"]]["read_length"] == "76"]
    g50 = [stratum_logratio(s)[1] for r, s in crop if not r["holdout"] and r["read_length"] == "50"
           and by[s["base"]]["read_length"] == "76"]
    res["read_length"]["gc_effect_36vs76_mean"] = np.nanmean(g36, 0).round(4).tolist() if g36 \
        else None
    res["read_length"]["gc_effect_50vs76_mean"] = np.nanmean(g50, 0).round(4).tolist() if g50 \
        else None
    # verification on chr12
    ver = []
    for m, s in PV.items():
        if s["knob"] not in ("crop", "mapq") or by[m]["holdout"]:
            continue
        rm_v = stratum_logratio(s)[0]
        rm_m = stratum_logratio(P[m])[0] if m in P else None
        if rm_m is None:
            continue
        ver.append([m, s["knob"], s["value"], by[m]["assay_class"]]
                   + [round(x, 4) for x in rm_m] + [round(x, 4) for x in rm_v])
    write_tsv(agg / "verify_chr12.tsv", ["measurement_id", "knob", "value", "class"]
              + [f"main_{x}" for x in map_labels()] + [f"chr12_{x}" for x in map_labels()], ver)
    vsum = {}
    for knob, val in (("crop", "36"), ("crop", "50"), ("mapq", "0")):
        a = np.array([v[4:4 + NMAP] for v in ver if v[1] == knob and v[2] == val], float)
        bq = np.array([v[4 + NMAP:] for v in ver if v[1] == knob and v[2] == val], float)
        if a.size:
            a = a - a[:, :1]
            bq = bq - bq[:, :1]
            vsum[f"{knob}{val}"] = {"n": len(a), "main_mean": np.nanmean(a, 0).round(4).tolist(),
                                    "chr12_mean": np.nanmean(bq, 0).round(4).tolist(),
                                    "pearson_per_pair_per_stratum": float(np.corrcoef(
                                        a[np.isfinite(a) & np.isfinite(bq)],
                                        bq[np.isfinite(a) & np.isfinite(bq)])[0, 1])}
    res["verify_chr12"] = vsum

    # ---------------- A2 se, mapq, nodedup: profile effects
    prof_keys = ("acf_len_bins", "top1pct_frac", "gc_slope", "map_slope", "peak_len_bins_mean",
                 "enriched_frac", "nb_phi_local", "zero_frac_at_cov1", "domain_frac")
    knob_rows = []
    knob_eff = defaultdict(lambda: defaultdict(list))
    for m, s in P.items():
        r = by[m]
        if s["knob"] not in ("se", "mapq", "nodedup", "crop"):
            continue
        b = by[s["base"]]
        rm, rg, _, _ = stratum_logratio(s)
        sig = signal_logratio(s)
        vs, bs = s["view_stats"], s["base_stats"]
        d = {}
        for k in prof_keys:
            x, y = vs.get(k), bs.get(k)
            d[k] = (x - y) if (x is not None and y is not None) else float("nan")
        d["acf_lag1"] = vs["acf"][0] - bs["acf"][0]
        d["acf_lag8"] = vs["acf"][5] - bs["acf"][5]
        d["log_acf_len_ratio"] = math.log(vs["acf_len_bins"] / bs["acf_len_bins"])
        cov_ratio = (s["mean_view"] / s["mean_base"])
        grp = (s["knob"], s["value"], "holdout" if r["holdout"] else "prior", r["assay_class"])
        for k, v in d.items():
            knob_eff[grp][k].append(v)
        knob_eff[grp]["pearson_log1p"].append(s["pearson_log1p"])
        knob_eff[grp]["log_cov_ratio"].append(math.log(cov_ratio))
        knob_eff[grp]["map_logratio"].append(rm - rm[0])
        knob_eff[grp]["gc_logratio"].append(rg)
        knob_eff[grp]["signal_logratio"].append(sig)
        knob_rows.append([m, s["knob"], s["value"], r["assay"], r["assay_class"], b["run_type"],
                          b["read_length"], grp[2], round(s["pearson_log1p"], 4),
                          round(math.log(cov_ratio), 4)]
                         + [round(d[k], 4) if np.isfinite(d[k]) else "" for k in
                            prof_keys + ("acf_lag1", "acf_lag8", "log_acf_len_ratio")]
                         + [round(x, 3) for x in sig])
    write_tsv(agg / "knob_pairs.tsv",
              ["measurement_id", "knob", "value", "assay", "class", "base_run_type",
               "base_read_length", "set", "pearson_log1p", "log_cov_ratio"]
              + [f"d_{k}" for k in prof_keys + ("acf_lag1", "acf_lag8", "log_acf_len_ratio")]
              + [f"sig_{SIG_EDGES[i]:g}-{SIG_EDGES[i + 1]:g}" for i in range(len(SIG_EDGES) - 1)],
              knob_rows)
    ke = {}
    for grp, dd in knob_eff.items():
        key = "|".join(grp)
        e = {"n": len(dd["pearson_log1p"])}
        for k, v in dd.items():
            arr = np.array(v, float)
            if arr.ndim == 1:
                e[k] = {"median": float(np.nanmedian(arr)), "q25": float(np.nanquantile(arr, .25)),
                        "q75": float(np.nanquantile(arr, .75))}
            else:
                e[k] = {"mean": np.nanmean(arr, 0).round(4).tolist(),
                        "sd": np.nanstd(arr, 0).round(4).tolist()}
        ke[key] = e
    res["knob_effects"] = ke
    # depth thinning
    th = [s["thin"] for s in P.values() if "thin" in s]
    res["depth_thinning"] = {
        "n": len(th),
        "max_frac_view_gt_base": max(t["frac_view_gt_base"] for t in th) if th else None,
        "sum_ratio_over_p": [round(t["sum_ratio"] / t["p"], 4) for t in th],
        "var_ratio_binomial_median": float(np.median([t["var_ratio_binomial"] for t in th]))
        if th else None,
        "var_ratio_binomial_range": [float(min(t["var_ratio_binomial"] for t in th)),
                                     float(max(t["var_ratio_binomial"] for t in th))] if th
        else None}

    # ---------------- B between-experiment
    base = []
    for m, s in T.items():
        r = by[m]
        if r["arm_knob"] or r["dropped_control"]:
            continue
        base.append((r, s))
    # prefer pooled; an experiment with no pooled row keeps its units
    have_pooled = {r["experiment"] for r, _ in base if r["unit"] == "pooled"}
    base = [(r, s) for r, s in base if r["unit"] == "pooled" or r["experiment"] not in have_pooled]
    stat_keys = ("top1pct_frac", "zero_frac_at_cov1", "nb_phi_local", "acf_len_bins", "gc_slope",
                 "map_slope", "enriched_frac", "peak_len_bins_mean", "domain_frac",
                 "domain_len_bins_mean", "rel_q0.99", "rel_q0.999")
    qc_keys = ("nsc", "rsc", "nrf", "pbc1", "pbc2", "frip", "frag_len")
    trows = []
    for r, s in base:
        trows.append([r["measurement_id"], r["assay"], r["assay_class"], r["cell"], r["lab"],
                      r["platform"], r["run_type"], r["read_length"], r["depth_reads"],
                      "holdout" if r["holdout"] else "prior", s.get("extsize"),
                      round(s["mean_cov"], 4)]
                     + [fmt(s.get(k)) for k in stat_keys] + [r[k] for k in qc_keys])
    write_tsv(agg / "track_stats.tsv",
              ["measurement_id", "assay", "class", "cell", "lab", "platform", "run_type",
               "read_length", "depth_reads", "set", "extsize", "mean_cov"] + list(stat_keys)
              + list(qc_keys), trows)
    res["between"] = between_models(base, stat_keys, qc_keys)

    # ---------------- C biology priors (prior rows)
    res["biology"] = biology(base, by)
    res["platforms"] = platform_table(rows)
    json.dump(_clean(res), open(agg / "results.json", "w"), indent=1, default=_np, allow_nan=False)
    priors = make_priors(res, base)
    json.dump(_clean(priors), open(agg / "priors.json", "w"), indent=1, default=_np,
              allow_nan=False)
    log("aggregate done")


def _mean_sd(vs):
    a = np.array(vs, float)
    a = a - a[:, :1]
    n = np.isfinite(a).sum(0)
    return (np.nanmean(a, 0), np.nanstd(a, 0) / np.sqrt(np.maximum(n, 1)), int(len(a)))


def readlen_by_run_type(crop, by, rng):
    """The crop effect depends on the parent's run type (paired-end alignment rescues reads in
    low-mappability bins). Fit the read-length forms separately on single-end and paired-end
    parents (prior rows; `mixed` parents reported apart), test the paired-end fit on the
    holdout pairs, and keep the direct means the blind-setup path uses."""
    out = {}
    groups = defaultdict(list)
    for r, s in crop:
        b = by[s["base"]]
        rm = stratum_logratio(s)[0]
        key = (b["run_type"], "holdout" if r["holdout"] else "prior")
        groups[key].append((int(r["read_length"]), int(b["read_length"]), rm, r["assay_class"]))
    direct = {}
    for (rt, st), items in groups.items():
        for Lv, Lb in sorted({(a, b) for a, b, _, _ in items}):
            for cls_set, name in ((("narrow_histone", "broad_histone"), "histone"),
                                  (("accessibility_atac",), "atac")):
                vs = [x[2] for x in items if (x[0], x[1]) == (Lv, Lb) and x[3] in cls_set]
                if vs:
                    m, se, n = _mean_sd(vs)
                    direct[f"{rt}|{st}|{name}|{Lv}vs{Lb}"] = {"n": n, "mean": m.round(4).tolist(),
                                                               "se": se.round(4).tolist()}
    out["direct_means"] = direct
    fits = {}
    for rt in ("single-ended", "paired-ended"):
        items = [(a, b, r) for a, b, r, _ in groups.get((rt, "prior"), []) if a != b]
        if len(items) < 2:
            continue
        fits[rt] = {}
        for form, h in FORMS.items():
            beta, resid = fit_readlen(items, form)
            boots = []
            for _ in range(500):
                idx = rng.integers(0, len(items), len(items))
                bb, _ = fit_readlen([items[i] for i in idx], form)
                boots.append(bb)
            boots = np.array(boots)
            e = {"n_pairs": len(items), "beta": beta.round(5).tolist(),
                 "in_sample_rmse": float(np.sqrt(np.nanmean(resid ** 2))), "pred": {}}
            for L0, L1 in ((36, 76), (36, 100), (50, 100), (76, 100)):
                d = h(L1) - h(L0)
                e["pred"][f"{L0}to{L1}"] = {"mean": (beta * d).round(4).tolist(),
                                            "sd_boot": (boots * d).std(0).round(4).tolist()}
            hold = []
            for Lv, Lb, r, _ in groups.get((rt, "holdout"), []):
                obs = r - r[0]
                pr = beta * (h(Lv) - h(Lb))
                ok = np.isfinite(obs)
                hold.append({"L": f"{Lv}vs{Lb}", "obs": obs.round(4).tolist(),
                             "pred": pr.round(4).tolist(),
                             "rmse": float(np.sqrt(np.mean((obs[ok] - pr[ok]) ** 2))),
                             "pearson": float(np.corrcoef(obs[ok], pr[ok])[0, 1])})
            e["holdout"] = hold
            fits[rt][form] = e
    out["fits"] = fits
    return out


def _clean(o):
    """Non-finite floats become null, so the files are strict JSON."""
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    return o


def _np(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Counter):
        return dict(o)
    raise TypeError(type(o))


def fmt(x):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return ""
    return round(x, 5) if isinstance(x, float) else x


def write_tsv(path, hdr, rows):
    with open(path, "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def fnum(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def between_models(base, stat_keys, qc_keys):
    """OLS of each statistic on covariates with assay fixed effects (model 1) and assay + cell
    fixed effects (model 2), prior rows only; cell-cluster bootstrap SE. Holdout rows get a
    prediction from model 1 with lab set to the reference lab (Snyder is not estimable)."""
    # ATAC-seq is left out: all its rows are Snyder lab, so lab and assay are not separable
    prior = [(r, s) for r, s in base if r["prior"] and r["assay"] != CONTROL
             and r["assay_class"] != "accessibility_atac"]
    hold = [(r, s) for r, s in base if r["holdout"]]
    assays = sorted({r["assay"] for r, _ in prior})
    cells = sorted({r["cell"] for r, _ in prior})
    labs = [l for l, _ in Counter(r["lab"] for r, _ in prior).most_common()]
    ref_lab = labs[0]

    def design(rr, with_cell):
        cols = ["log2_depth", "read_length_per10", "paired_end"] + \
               [f"lab={l}" for l in labs[1:]] + [f"assay={a}" for a in assays]
        if with_cell:
            cols += [f"cell={c}" for c in cells[1:]]
        X = np.zeros((len(rr), len(cols)))
        for i, r in enumerate(rr):
            X[i, 0] = math.log2(max(float(r["depth_reads"]), 1)) - 24
            X[i, 1] = (float(r["read_length"]) - 36) / 10
            X[i, 2] = 1.0 if r["run_type"] == "paired-ended" else 0.0
            if r["lab"] in labs[1:]:
                X[i, 3 + labs.index(r["lab"]) - 1] = 1
            if r["assay"] in assays:
                X[i, 2 + len(labs) + assays.index(r["assay"])] = 1
            if with_cell and r["cell"] in cells[1:]:
                X[i, 2 + len(labs) + len(assays) + cells.index(r["cell"]) - 1] = 1
        return X, cols

    out = {"reference_lab": ref_lab, "labs": labs, "n_prior_rows": len(prior),
           "n_holdout_rows": len(hold), "models": {}}
    rng = np.random.default_rng(1)
    R = [r for r, _ in prior]
    for key in stat_keys + qc_keys:
        y = np.array([fnum(s.get(key)) if key in stat_keys else fnum(r[key]) for r, s in prior])
        if key in ("top1pct_frac", "enriched_frac", "domain_frac", "zero_frac_at_cov1"):
            y = np.log(np.clip(y, 1e-6, None))
        if key in ("acf_len_bins", "peak_len_bins_mean", "domain_len_bins_mean", "nb_phi_local",
                   "rel_q0.99", "rel_q0.999"):
            y = np.log(np.clip(y, 1e-6, None))
        mo = {"transform": "log" if key in (
            "top1pct_frac", "enriched_frac", "domain_frac", "zero_frac_at_cov1", "acf_len_bins",
            "peak_len_bins_mean", "domain_len_bins_mean", "nb_phi_local", "rel_q0.99",
            "rel_q0.999") else "none"}
        for name, wc in (("assay_fe", False), ("assay_cell_fe", True)):
            X, cols = design(R, wc)
            coef, ok = ols(X, y)
            if ok.sum() < 20:
                continue
            boots = []
            cell_of = np.array([r["cell"] for r in R])
            for _ in range(200):
                pick = rng.choice(cells, len(cells))
                idx = np.concatenate([np.flatnonzero(cell_of == c) for c in pick])
                cb, _ = ols(X[idx], y[idx])
                boots.append(cb)
            boots = np.array(boots)
            resid = y[ok] - X[ok] @ coef
            ent = {"n": int(ok.sum()), "resid_sd": float(resid.std()),
                   "coef": {c: [float(coef[i]), float(boots[:, i].std())]
                            for i, c in enumerate(cols[:3 + len(labs) - 1])}}
            lab_coefs = np.array([0.0] + [coef[3 + i] for i in range(len(labs) - 1)])
            ent["lab_effect_sd"] = float(lab_coefs.std())
            if name == "assay_fe":
                hp = []
                Xh, _ = design([r for r, _ in hold], False)
                for j, (r, s) in enumerate(hold):
                    yo = fnum(s.get(key)) if key in stat_keys else fnum(r[key])
                    if mo["transform"] == "log":
                        yo = math.log(max(yo, 1e-6)) if np.isfinite(yo) else yo
                    has_assay = r["assay"] in assays
                    yp = float(Xh[j] @ coef) if has_assay else float("nan")
                    hp.append({"measurement_id": r["measurement_id"], "assay": r["assay"],
                               "obs": yo, "pred_ref_lab": yp,
                               "resid_in_sd": (yo - yp) / ent["resid_sd"]
                               if np.isfinite(yp) and np.isfinite(yo) else None})
                ent["holdout"] = hp
            mo[name] = ent
        out["models"][key] = mo
    # same cell + same assay across labs (prior rows)
    g = defaultdict(list)
    for r, s in prior:
        g[(r["cell"], r["assay"])].append((r, s))
    cross = []
    for (c, a), lst in g.items():
        if len({r["lab"] for r, _ in lst}) >= 2:
            for r, s in lst:
                cross.append({"cell": c, "assay": a, "lab": r["lab"], "read_length": r["read_length"],
                              "run_type": r["run_type"], "platform": r["platform"],
                              **{k: s.get(k) for k in ("top1pct_frac", "acf_len_bins", "gc_slope",
                                                       "map_slope", "peak_len_bins_mean")}})
    out["same_cell_assay_across_labs"] = cross
    out["atac_rows"] = [{"measurement_id": r["measurement_id"], "cell": r["cell"],
                         "platform": r["platform"], "depth_reads": r["depth_reads"],
                         **{k: s.get(k) for k in stat_keys}, **{k: r[k] for k in qc_keys}}
                        for r, s in base if r["prior"] and r["assay_class"] == "accessibility_atac"]
    return out


def biology(base, by):
    prior = [(r, s) for r, s in base if r["prior"]]
    per = defaultdict(list)
    for r, s in prior:
        per[r["assay"]].append((r, s))
    out = {"per_assay": {}}
    keys = ("top1pct_frac", "top0.1pct_frac", "zero_frac_at_cov1", "enriched_frac",
            "n_peaks_per_mb", "peak_len_bins_mean", "domain_frac", "domain_len_bins_mean",
            "acf_len_bins", "gc_slope", "map_slope", "nb_phi_local") + tuple(
        f"rel_q{q}" for q in (0.5, 0.75, 0.9, 0.95, 0.99, 0.999, 0.9999))
    for a, lst in sorted(per.items()):
        e = {"n_tracks": len(lst), "class": lst[0][0]["assay_class"]}
        for k in keys:
            v = np.array([fnum(s.get(k)) for _, s in lst])
            v = v[np.isfinite(v)]
            if v.size:
                e[k] = {"median": float(np.median(v)), "q25": float(np.quantile(v, .25)),
                        "q75": float(np.quantile(v, .75))}
        for k in ("peak_len_bins_q", "peak_height_rel_q", "domain_len_bins_q", "acf",
                  "gc_curve_fine", "map_curve"):
            v = [s[k] for _, s in lst if s.get(k)]
            if v:
                e[k + "_median"] = np.nanmedian(np.array(v, float), 0).round(5).tolist()
        e["extsize_median"] = float(np.median([s["extsize"] for _, s in lst if s.get("extsize")]))
        e["mean_cov_per_Mread"] = float(np.median([s["mean_cov"] / float(r["depth_reads"]) * 1e6
                                                   for r, s in lst]))
        out["per_assay"][a] = e
    # correlations from 1 kb and 200 bp arrays
    arrdir = Path(OUT) / "arrays"
    A = {}
    for r, _ in prior:
        p = arrdir / f"{r['measurement_id']}.npz"
        if p.exists():
            z = np.load(p)
            A[r["measurement_id"]] = (z["b1k"], z["b200"])
    bycell = defaultdict(dict)
    for r, _ in prior:
        if r["measurement_id"] in A:
            bycell[r["cell"]].setdefault(r["assay"], r["measurement_id"])
    cells_many = [c for c, d in bycell.items() if len(d) >= 6]
    pair_z = defaultdict(lambda: [[], []])
    for c in cells_many:
        d = bycell[c]
        names = sorted(d)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                for w in (0, 1):
                    x, y = A[d[names[i]]][w], A[d[names[j]]][w]
                    ok = np.isfinite(x) & np.isfinite(y)
                    pair_z[(names[i], names[j])][w].append(np.corrcoef(x[ok], y[ok])[0, 1])
    out["cross_assay_corr"] = {
        "cells_used": cells_many, "rule": "Pearson of log1p(mean relative signal), per cell, "
                                          "then median over cells; [1 kb, 200 bp]",
        "pairs": {f"{a}|{b}": {"n_cells": len(v[0]), "r_1kb": float(np.median(v[0])),
                               "r_200bp": float(np.median(v[1]))}
                  for (a, b), v in sorted(pair_z.items())}}
    # same assay across cells
    spec = {}
    for a, lst in per.items():
        mids = [r["measurement_id"] for r, _ in lst if r["measurement_id"] in A]
        cs = []
        for i in range(len(mids)):
            for j in range(i + 1, len(mids)):
                if by[mids[i]]["cell"] == by[mids[j]]["cell"]:
                    continue
                v = []
                for w in (0, 1):
                    x, y = A[mids[i]][w], A[mids[j]][w]
                    ok = np.isfinite(x) & np.isfinite(y)
                    v.append(np.corrcoef(x[ok], y[ok])[0, 1])
                cs.append(v)
                if len(cs) >= 300:
                    break
            if len(cs) >= 300:
                break
        if cs:
            cs = np.array(cs)
            spec[a] = {"n_pairs": len(cs), "r_1kb_median": float(np.median(cs[:, 0])),
                       "r_200bp_median": float(np.median(cs[:, 1])),
                       "r_1kb_q25_q75": np.quantile(cs[:, 0], [.25, .75]).tolist()}
    out["same_assay_across_cells"] = spec
    return out


def platform_table(rows):
    t = defaultdict(Counter)
    for r in rows:
        if r["arm_knob"] or r["in_eic"] != "train":
            continue
        key = "holdout" if r["holdout"] else ("dropped_control" if r["dropped_control"]
                                              else "prior")
        t[f"{r['assay_class']}|{key}"][r["platform"]] += 1
    return {k: dict(v) for k, v in t.items()}


def make_priors(res, base):
    """priors.json: see SCHEMA below."""
    rl = res["read_length"]
    pref = "inv_L"
    forms = rl["forms"]
    prior_base = [(r, s) for r, s in base if r["prior"]]
    typical = {}
    for cls in ("narrow_histone", "broad_histone", "accessibility_dnase", "accessibility_atac",
                "control"):
        lst = [r for r, _ in prior_base if r["assay_class"] == cls]
        if not lst:
            typical[cls] = None
            continue
        typical[cls] = {
            "n": len(lst),
            "read_length_median": float(np.median([float(r["read_length"]) for r in lst])),
            "run_type_mode": Counter(r["run_type"] for r in lst).most_common(1)[0][0],
            "lab_mode": Counter(r["lab"] for r in lst).most_common(1)[0][0],
            "platform_mode": Counter(r["platform"] for r in lst).most_common(1)[0][0],
            "paired_end_frac": float(np.mean([r["run_type"] == "paired-ended" for r in lst])),
            "read_length_max": float(max(float(r["read_length"]) for r in lst))}
    B = res["between"]["models"]
    blind = {}
    for cls, tgt in (("narrow_histone", (100, "paired-ended", SNYDER)),
                     ("broad_histone", (100, "paired-ended", SNYDER)),
                     ("accessibility_atac", (100, "paired-ended", SNYDER)),
                     ("accessibility_dnase", (76, "paired-ended", "John Stamatoyannopoulos, UW"))):
        ty = typical.get(cls)
        L0 = int(round(ty["read_length_median"])) if ty else 36
        L1 = tgt[0]
        per_map = {}
        for f, fo in forms.items():
            h = FORMS[f]
            beta = np.array(fo["beta"])
            per_map[f] = (beta * (h(L1) - h(L0))).round(4).tolist()
        allf = np.array(list(per_map.values()))
        se_key = None
        for k in res["knob_effects"]:
            kn, val, st, c = k.split("|")
            if kn == "se" and st == "prior" and c == cls:
                se_key = k
        fb = {"accessibility_atac": "accessibility_dnase"}.get(cls)
        if se_key is None and fb:
            se_key = next((k for k in res["knob_effects"]
                           if k.startswith("se|") and k.endswith(f"|prior|{fb}")), None)
        se_e = res["knob_effects"].get(se_key) if se_key else None
        se_src = se_key
        scal = {}
        for stat in ("acf_len_bins", "top1pct_frac", "peak_len_bins_mean", "gc_slope",
                     "map_slope"):
            mo = B.get(stat, {}).get("assay_fe")
            if not mo:
                continue
            c = mo["coef"]
            dL = (L1 - L0) / 10
            pe = 1.0 if (ty and ty["run_type_mode"] != "paired-ended") else 0.0
            mean = c["read_length_per10"][0] * dL + c["paired_end"][0] * pe
            sd = math.sqrt((c["read_length_per10"][1] * dL) ** 2 + (c["paired_end"][1] * pe) ** 2
                           + mo["lab_effect_sd"] ** 2)
            scal[stat] = {"transform": B[stat]["transform"], "delta_mean": mean, "delta_sd": sd,
                          "sd_includes_lab_effect_sd": mo["lab_effect_sd"]}
        blind[cls] = {
            "from_typical": ty, "to": {"read_length": L1, "run_type": tgt[1], "lab": tgt[2],
                                       "platform": "OBI:0002049"},
            "read_length_logmult_per_map_stratum": {
                "status": "superseded by blind_setup_path (this fit pools run types)",
                "preferred_form": pref, "mean": per_map[pref],
                "form_range_min": allf.min(0).round(4).tolist(),
                "form_range_max": allf.max(0).round(4).tolist(),
                "boot_sd_preferred": (np.array(forms[pref]["pred"]["36to100"]["sd_boot"])
                                      * (abs(FORMS[pref](L1) - FORMS[pref](L0))
                                         / abs(FORMS[pref](100) - FORMS[pref](36)))).round(4)
                .tolist(),
                "extrapolated": L1 > 76},
            "run_type_se_to_pe": {
                "source": se_src,
                "rule": "PE minus SE = minus the measured (se view - PE base) effect",
                "map_logmult": (-np.array(se_e["map_logratio"]["mean"])).round(4).tolist()
                if se_e else None,
                "signal_logmult": (-np.array(se_e["signal_logratio"]["mean"])).round(4).tolist()
                if se_e else None,
                "log_acf_len_ratio": -se_e["log_acf_len_ratio"]["median"] if se_e else None,
                "applies": bool(ty and ty["run_type_mode"] != "paired-ended")},
            "lab_platform": {"estimable": False,
                             "rule": "target lab and platform have no prior row in this class; "
                                     "draw a lab offset from N(0, lab_effect_sd) per statistic",
                             "lab_effect_sd": {k: v["assay_fe"]["lab_effect_sd"]
                                               for k, v in B.items() if "assay_fe" in v}},
            "scalar_stat_shift_from_regression": scal}
    return {
        "schema": SCHEMA,
        "source": {"tables": TABLES, "chroms": list(CHROMS), "resolution_bp": RES,
                   "rows": "in_eic == train minus the shifted-setup holdout (narrow-histone "
                           "Snyder / PE 100 bp experiment ENCSR987PNT, all views) minus uncited "
                           "and cell-less controls", "features_h5": f"{OUT}/features.h5",
                   "exclude_experiments": sorted(excluded_ids())},
        "map_strata": {"labels": res["map_strata"], "cuts": res["map_cuts"],
                       "track": "features.h5 mapproxy/<chrom>"},
        "gc_edges": res["gc_edges"],
        "typical_setup": typical,
        "biology": res["biology"],
        "covariate_effects": {
            "read_length": {"forms": {f: {"beta": v["beta"], "in_sample_rmse": v["in_sample_rmse"]}
                                      for f, v in forms.items()},
                            "preferred_form": pref,
                            "warning": "forms pool single-end and paired-end parents; the crop "
                                       "effect depends on run type, so use by_run_type",
                            "by_run_type": {rt: {f: {k: v for k, v in e.items() if k != "holdout"}
                                                 for f, e in fs.items()}
                                            for rt, fs in res.get("read_length_by_run_type", {})
                                            .get("fits", {}).items()},
                            "direct_means": res.get("read_length_by_run_type", {})
                            .get("direct_means"),
                            "gc_effect_36vs76": rl.get("gc_effect_36vs76_mean")},
            "knobs": res["knob_effects"],
            "depth": res["depth_thinning"],
            "between_experiment": {k: {m: {kk: vv for kk, vv in v[m].items() if kk != "holdout"}
                                       for m in ("assay_fe", "assay_cell_fe") if m in v}
                                   | {"transform": v["transform"]}
                                   for k, v in B.items()}},
        "blind_setup": blind,
        "blind_setup_path": blind_path(res, typical)}


def blind_path(res, typical):
    """Preferred blind-setup multiplier per map stratum, as a sum of measured steps.

    Histone (typical 36 bp SE -> 100 bp PE):
      step 1  36 SE -> 76 SE  = - mean(crop36 vs 76 of single-end parents)        measured
      step 2  76 SE -> 76 PE  = - mean(se view vs paired-end base, histone)       measured
      step 3  76 PE -> 100 PE = paired-end read-length fit, 76 -> 100             fitted, inside
                                the range of the paired-end parents (76 and 100 bp)
    DNase-seq (typical 36 bp SE -> 76 bp PE):
      step 1  36 SE -> 36 PE  = - mean(se view vs 36 bp paired-end DNase base)    measured
      step 2  36 PE -> 76 PE  = paired-end read-length fit (histone and ATAC parents) transferred
    ATAC-seq: the typical prior setup is already 100 bp PE Snyder; only the platform can differ.
    Lab and platform are not in any step (see lab_platform in blind_setup)."""
    rb = res.get("read_length_by_run_type", {})
    dm = rb.get("direct_means", {})
    fits = rb.get("fits", {})
    ke = res["knob_effects"]
    pe_fit = fits.get("paired-ended", {}).get("inv_L")
    out = {"rule": blind_path.__doc__}

    def neg(v):
        return None if v is None else [(-x if x is not None else None) for x in v]

    def add(*vs):
        a = np.array([np.array(v, float) for v in vs])
        return a.sum(0).round(4).tolist()

    def quad(*vs):
        a = np.array([np.array(v, float) for v in vs])
        return np.sqrt((a ** 2).sum(0)).round(4).tolist()

    s1 = dm.get("single-ended|prior|histone|36vs76")
    se_h = [ke[k] for k in ("se|1|prior|narrow_histone", "se|1|prior|broad_histone") if k in ke]
    if s1 and se_h and pe_fit:
        n_se = sum(e["n"] for e in se_h)
        s2m = np.sum([np.array(e["map_logratio"]["mean"], float) * e["n"] for e in se_h], 0) / n_se
        s2s = np.sqrt(np.sum([(np.array(e["map_logratio"]["sd"], float) ** 2) * e["n"]
                              for e in se_h], 0) / n_se) / np.sqrt(n_se)
        s3 = pe_fit["pred"]["76to100"]
        steps = {"36SE_to_76SE": {"mean": neg(s1["mean"]), "se": s1["se"], "n": s1["n"]},
                 "76SE_to_76PE": {"mean": neg(s2m.round(4).tolist()),
                                  "se": s2s.round(4).tolist(), "n": n_se},
                 "76PE_to_100PE": {"mean": s3["mean"], "se": s3["sd_boot"],
                                   "n": pe_fit["n_pairs"]}}
        out["histone"] = {"steps": steps,
                          "total_mean": add(*[v["mean"] for v in steps.values()]),
                          "total_se": quad(*[v["se"] for v in steps.values()]),
                          "applies_to": ["narrow_histone", "broad_histone"],
                          "typical": [typical.get("narrow_histone"), typical.get("broad_histone")]}
    se_d = ke.get("se|1|prior|accessibility_dnase")
    if se_d and pe_fit:
        s1 = {"mean": neg(se_d["map_logratio"]["mean"]),
              "se": (np.array(se_d["map_logratio"]["sd"], float) / np.sqrt(se_d["n"])).round(4)
              .tolist(), "n": se_d["n"]}
        s2 = {"mean": pe_fit["pred"]["36to76"]["mean"], "se": pe_fit["pred"]["36to76"]["sd_boot"],
              "n": pe_fit["n_pairs"], "transferred_from": "histone and ATAC paired-end parents"}
        out["accessibility_dnase"] = {"steps": {"36SE_to_36PE": s1, "36PE_to_76PE": s2},
                                      "total_mean": add(s1["mean"], s2["mean"]),
                                      "total_se": quad(s1["se"], s2["se"])}
    out["accessibility_atac"] = {"total_mean": [0.0] * NMAP, "note": "typical prior ATAC setup "
                                 "is already 100 bp PE Snyder; 3 of 4 prior rows are OBI:0002049"}
    return out


SCHEMA = {
    "version": 1,
    "map_strata": "mappability strata: quantile classes of the empirical multi-mapping excess "
                  "(features.h5 mapproxy); stratum 0 = the most mappable half of bins",
    "biology.per_assay.<assay>": "medians and IQR over prior base tracks of: top1pct_frac "
                                 "(fraction of counts in the top 1% bins), zero_frac_at_cov1 "
                                 "(zero fraction after thinning to mean coverage 1), "
                                 "enriched_frac (bins >= 4x mean and Poisson p < 1e-3), "
                                 "peak_len_bins (runs of enriched bins, 1-bin gaps merged), "
                                 "domain_frac / domain_len_bins (1 kb mean >= 2x mean, runs >= 8 "
                                 "bins), acf (log1p relative signal at lags ACF_LAGS bins), "
                                 "acf_len_bins (lag where acf < 1/e), gc_curve_fine (mean relative "
                                 "signal per gc225 bin of 0.025 from 0.20), gc_slope (d log rel / "
                                 "d gc on 0.30-0.65), map_curve (mean relative signal per map "
                                 "stratum), nb_phi_local (coverage-level NB 1/size within strata "
                                 "of the 41-bin local mean), rel_q* (quantiles of count / mean), "
                                 "extsize_median (bp the pileup extends each read)",
    "biology.cross_assay_corr": "median over cells with >= 6 assays of Pearson(log1p rel) at 1 kb "
                                "and 200 bp",
    "biology.same_assay_across_cells": "Pearson(log1p rel) of the same assay in two cells",
    "covariate_effects.read_length": "per map stratum: log(rate_L / rate_Lref) - (same in "
                                     "stratum 0) = beta[stratum] * (h(L) - h(Lref)); forms h in "
                                     "inv_L, log_L, exp_sat_tau20, exp_sat_tau40; depth-normalised",
    "covariate_effects.knobs.<knob|value|set|class>": "augmented view vs its base: map_logratio "
                                                      "(per map stratum, stratum 0 = 0), "
                                                      "gc_logratio, signal_logratio (per base "
                                                      "signal stratum), d_<stat> (view - base), "
                                                      "pearson_log1p",
    "covariate_effects.between_experiment.<stat>": "OLS coef [mean, cell-bootstrap SD] of log2 "
                                                   "depth - 24, (read_length - 36)/10, paired_end, "
                                                   "lab dummies; assay FE (and cell FE); "
                                                   "lab_effect_sd = SD of lab coefficients",
    "blind_setup.<class>": "predicted change from the class-typical prior setup to the blind "
                           "setup: per-map-stratum log multiplier for read length (mean, form "
                           "range, bootstrap SD), SE->PE effect, scalar statistic shifts, lab and "
                           "platform as zero-mean offsets with the between-lab SD. Superseded "
                           "for the map multiplier by blind_setup_path",
    "blind_setup_path": "preferred per-map-stratum log multiplier from the typical prior setup to "
                        "the blind setup, as a sum of measured steps (see its rule text)"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stages", nargs="+")
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 8)))
    ap.add_argument("--shard", default="0/1", help="i/n: this job does items k with k %% n == i")
    args = ap.parse_args()
    Path(OUT).mkdir(parents=True, exist_ok=True)
    fns = {"features": stage_features, "mapproxy": stage_mapproxy, "tracks": stage_tracks,
           "pairs": stage_pairs, "verify": stage_verify, "aggregate": stage_aggregate}
    for st in args.stages:
        log("stage", st)
        fns[st](args)


if __name__ == "__main__":
    sys.exit(main())
