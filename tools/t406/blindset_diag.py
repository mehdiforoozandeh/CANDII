"""t406 D5: why miniCANDI's lead over the EIC p-value Average shrinks from validation to blind.

Descriptive only: no training, no prediction, no choice of model. Three modes run on a cluster and
one runs on the laptop over small tables.

  blind      (Nibi, one array task per scored blind track) the capped miniCANDI entry and the EIC
             p-value Average bigWig (EIC_REPRO average_test, the `Average` entrant) against both
             blind truths: `moesm2` (original, score_cache/pe) and `moesm4` (normalized, qnorm
             cache). Per truth: tail statistics of the truth, Pearson / log1p / Spearman / clipped /
             top-excluded / oracle-quantile-mapped correlations of each prediction, and each
             chromosome's additive contribution to the genome-wide Pearson r.
             -> OUT/rows/<track>.tsv, OUT/chrom/<track>.tsv
  collect    (cluster) concatenates rows/ and chrom/ into blind_metrics.tsv and blind_per_chrom.tsv.
  truthprops (Fir, one job) the same truth statistics for the 43 validation truths and the 14 PE
             fold truths (official and normalized caches). -> OUT/truth_props_fir.tsv
  analyze    (laptop) joins the pulled tables with the committed t406 tables and writes every
             summary table of cruxvault/results/t406/blindset/.

Additive chromosome contribution: with z-scored x and y over all N kept bins, r = sum_c S_c / N,
where S_c = sum over chromosome c of z_x * z_y. contrib_c = S_c / N, so contributions sum to r.

Oracle quantile map: the prediction's ranks are given the truth's sorted values (ties broken by
position). It uses the scored truth, so it is an upper bound for a monotone transform, not a fix.

    python -m tools.t406.blindset_diag blind --index tracks.tsv --task K --out D
    python -m tools.t406.blindset_diag collect --out D
    python -m tools.t406.blindset_diag truthprops --index tracks.tsv --pefold-root R --out D
    python -m tools.t406.blindset_diag analyze --t406 cruxvault/results/t406 --out <blindset dir>
"""
from __future__ import annotations

import argparse
import csv
import glob
import math
import os
import sys
from pathlib import Path

import numpy as np

CHROMS23 = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
AVG_DIR = "/project/def-maxwl/mforooz/EIC_REPRO/inputs/average_test"   # Nibi, the Average entrant
QNORM_CACHE = "/scratch/mforooz/onion/eic/score_cache/qnorm"            # Nibi, MOESM4 truth
PI_CACHE = "/scratch/maxwl/epi_imputation/s04/cache"                      # Nibi, the PI's caches (read)
# the blind truth versions (PI report s04/code/report/report.md): moesm2 original; moesm3 original
# quantile-normalized (PI rebuild, ENCODE pseudoreplicated peaks); se single-end reprocessed, not
# normalized (48 tracks, no ATAC); moesm4 single-end reprocessed and normalized
TRUTH_VERSIONS = ("moesm2", "moesm3", "se", "moesm4")
TOP_FRAC = 1e-4          # the truth's top 0.01 % of bins (about 12,000 bins genome-wide)
N_BOOT = 10_000
POOLED = ("validation_sparse", "pefold", "blind_moesm2")   # one row per target, blind-like inputs
SEED = 0


# ---------------------------------------------------------------------------- small helpers
def write_tsv(path, rows, cols=None):
    if not cols:
        cols = []
        for r in rows:
            cols += [c for c in r if c not in cols]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(_fmt(r.get(c)) for c in cols) + "\n")


def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, float):
        if math.isnan(v):
            return "nan"
        return f"{v:.6g}"
    return str(v)


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


# ---------------------------------------------------------------------------- statistics
def pearson(x, y):
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    dx, dy = x - x.mean(), y - y.mean()
    den = math.sqrt(float(np.dot(dx, dx)) * float(np.dot(dy, dy)))
    return float(np.dot(dx, dy) / den) if den > 0 else float("nan")


def top_index(y, frac):
    """Indices of the k = max(1, round(frac * n)) largest values of y."""
    k = max(1, int(round(frac * y.shape[0])))
    return np.argpartition(y, y.shape[0] - k)[y.shape[0] - k:]


def truth_stats(y) -> dict:
    """Tail statistics of a truth track (non-negative -log10 p values)."""
    y = np.asarray(y, np.float64)
    n = y.shape[0]
    tot = float(y.sum())
    q = np.quantile(y, [0.5, 0.99, 0.999, 0.9999])
    i1 = top_index(y, 0.01)
    i01 = top_index(y, 0.001)
    it = top_index(y, TOP_FRAC)
    d = y - y.mean()
    ss = float(np.dot(d, d))
    return dict(n_bins=n, mean=float(y.mean()), q50=float(q[0]), q99=float(q[1]),
                q999=float(q[2]), q9999=float(q[3]), max=float(y.max()),
                top1_share=float(y[i1].sum()) / tot if tot > 0 else float("nan"),
                top01_share=float(y[i01].sum()) / tot if tot > 0 else float("nan"),
                top1_peak=float(y[i1].mean()) / float(y.mean()) if y.mean() > 0 else float("nan"),
                var_share_top001=float(np.dot(d[it], d[it])) / ss if ss > 0 else float("nan"))


def oracle_qmap(x, y):
    """x's ranks given y's sorted values (ties by position)."""
    out = np.empty_like(y, dtype=np.float64)
    out[np.argsort(x, kind="stable")] = np.sort(y)
    return out


def pair_stats(x, y, it) -> dict:
    """Correlations of prediction x with truth y; `it` = indices of the truth's top TOP_FRAC."""
    from tools.t406 import common as C
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    zx = (x - x.mean()) / x.std()
    zy = (y - y.mean()) / y.std()
    n = x.shape[0]
    keep = np.ones(n, bool)
    keep[it] = False
    cx, cy = np.quantile(x, 0.999), np.quantile(y, 0.999)
    return dict(r=float(np.dot(zx, zy) / n),
                r_log1p=pearson(np.log1p(np.maximum(x, 0)), np.log1p(np.maximum(y, 0))),
                spearman=C.spearman_sub(x, y, n=2_000_000, seed=SEED),
                cov_share_top001=float(np.dot(zx[it], zy[it])) / float(np.dot(zx, zy)),
                r_excl_top001=pearson(x[keep], y[keep]),
                r_clip999=pearson(np.minimum(x, cx), np.minimum(y, cy)),
                r_oracle_qmap=pearson(oracle_qmap(x, y), y))


def chrom_contrib(x, y, lengths) -> list[float]:
    """Additive per-chromosome contributions to the genome-wide Pearson r (they sum to r)."""
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    zx = (x - x.mean()) / x.std()
    zy = (y - y.mean()) / y.std()
    p = zx * zy
    out, s = [], 0
    for L in lengths:
        out.append(float(p[s:s + L].sum()) / x.shape[0])
        s += L
    return out


def aligned(raw, truth, bl, chroms=CHROMS23):
    """Per-chromosome (x, y) on the bins gwcorr sees (common.scorer_bins, with lengths kept)."""
    xs, ys, ls = [], [], []
    for c in chroms:
        x = np.asarray(raw[c])
        ids = bl.get(c)
        if ids is not None and len(ids):
            x = np.delete(x, ids[ids < len(x)])
        t = np.asarray(truth[c])
        if abs(x.shape[0] - t.shape[0]) > 1:
            raise ValueError(f"{c}: {x.shape[0]} vs {t.shape[0]} bins")
        L = min(x.shape[0], t.shape[0])
        xs.append(x[:L].astype(np.float64))
        ys.append(t[:L].astype(np.float64))
        ls.append(L)
    return np.concatenate(xs), np.concatenate(ys), ls


def boot_median(d, n_boot=N_BOOT, seed=SEED):
    from tools.t406 import common as C
    return C.paired_bootstrap(d, n_boot, seed)


def spearman_r(a, b):
    a = np.asarray(a, np.float64)
    b = np.asarray(b, np.float64)
    m = ~(np.isnan(a) | np.isnan(b))
    a, b = a[m], b[m]
    if a.shape[0] < 3:
        return float("nan"), 0

    def rk(v):
        from tools.t406.common import _ranks
        return _ranks(v)
    return pearson(rk(a), rk(b)), int(a.shape[0])


def boot_spearman(a, b, n_boot=N_BOOT, seed=SEED):
    """(rho, 2.5 %, 97.5 %, n): resampling targets with replacement, the paired_bootstrap scheme."""
    from tools.t406.common import _ranks
    a = np.asarray(a, np.float64)
    b = np.asarray(b, np.float64)
    m = ~(np.isnan(a) | np.isnan(b))
    a, b = a[m], b[m]
    n = a.shape[0]
    if n < 5 or np.unique(a).shape[0] < 2:
        return float("nan"), float("nan"), float("nan"), n
    rho = pearson(_ranks(a), _ranks(b))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    vals = []
    for row in idx:
        ra, rb = _ranks(a[row]), _ranks(b[row])
        if ra.std() == 0 or rb.std() == 0:
            continue
        vals.append(pearson(ra, rb))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return rho, float(lo), float(hi), n


# ---------------------------------------------------------------------------- cluster modes
def cmd_blind(a):
    from tools.t406 import common as C
    _, E = C._frozen()
    rows = C.read_index(a.index, board="blind")
    r = rows[a.task]
    t = r["track"]
    bl = C.blacklist()
    preds = {"model": C.load_signal(r["pred_raw"]),
             "average": E.bin_bigwig(f"{AVG_DIR}/{t}.bigwig", CHROMS23)}
    caches = {"moesm2": r["truth_cache"], "moesm3": f"{PI_CACHE}/pq", "se": f"{PI_CACHE}/se",
              "moesm4": QNORM_CACHE}
    out_rows, chrom_rows = [], []
    y_ref = None
    for tk in TRUTH_VERSIONS:
        if not os.path.isdir(f"{caches[tk]}/truth/{t}"):
            print(f"{t}: no {tk} truth", flush=True)
            continue
        truth = C.load_truth(caches[tk], t)
        xm, y, ls = aligned(preds["model"], truth, bl)
        xa, y2, ls2 = aligned(preds["average"], truth, bl)
        if ls != ls2:
            raise ValueError(f"{t} {tk}: model and Average grids differ")
        it = top_index(y, TOP_FRAC)
        ts = truth_stats(y)
        base = dict(track=t, assay_code=r["assay_code"], assay_class=r["assay_class"], truth=tk)
        base.update({f"truth_{k}": v for k, v in ts.items()})
        base["r_model_average"] = pearson(xm, xa)
        if tk == "moesm2":
            y_ref = (y, ls)
        elif y_ref is not None and y_ref[1] == ls:
            base["r_vs_moesm2_truth"] = pearson(y, y_ref[0])
            base["spearman_vs_moesm2_truth"] = C.spearman_sub(y, y_ref[0], n=2_000_000, seed=SEED)
        # where the truth's top 1,000 bins fall in each prediction's top 0.1 %
        k = 1000
        tt = np.argpartition(y, y.shape[0] - k)[y.shape[0] - k:]
        for nm, x in (("model", xm), ("average", xa)):
            top = np.zeros(x.shape[0], bool)
            top[top_index(x, 0.001)] = True
            base[f"{nm}_hit_truth_top1000"] = float(top[tt].mean())
            base[f"{nm}_max"] = float(x.max())
            base[f"{nm}_q9999"] = float(np.quantile(x, 0.9999))
            for kk, v in pair_stats(x, y, it).items():
                base[f"{nm}_{kk}"] = v
        out_rows.append(base)
        cm = chrom_contrib(xm, y, ls)
        ca = chrom_contrib(xa, y, ls)
        s = 0
        for c, L, vm, va in zip(CHROMS23, ls, cm, ca):
            chrom_rows.append(dict(track=t, truth=tk, chrom=c, n_bins=L,
                                   model_r=pearson(xm[s:s + L], y[s:s + L]),
                                   average_r=pearson(xa[s:s + L], y[s:s + L]),
                                   model_contrib=vm, average_contrib=va))
            s += L
        del xm, xa, truth
        print(f"{t} {tk}: model r {base['model_r']:.4f} average r {base['average_r']:.4f}", flush=True)
    os.makedirs(f"{a.out}/rows", exist_ok=True)
    os.makedirs(f"{a.out}/chrom", exist_ok=True)
    cols = []
    for row in out_rows:
        cols += [c for c in row if c not in cols]
    write_tsv(f"{a.out}/rows/{t}.tsv", out_rows, cols)
    write_tsv(f"{a.out}/chrom/{t}.tsv", chrom_rows)
    print(f"{t}: done; model r {out_rows[0]['model_r']:.4f} (board {r['board_gwcorr']:.4f})")
    return 0


def cmd_collect(a):
    for sub, name in (("rows", "blind_metrics.tsv"), ("chrom", "blind_per_chrom.tsv")):
        rows = []
        for f in sorted(glob.glob(f"{a.out}/{sub}/*.tsv")):
            rows += read_tsv(f)
        cols = []
        for r in rows:
            for c in r:
                if c not in cols:
                    cols.append(c)
        write_tsv(f"{a.out}/{name}", rows, cols)
        print(f"{name}: {len(rows)} rows")
    return 0


def cmd_truthprops(a):
    from tools.t406 import common as C
    jobs = [("validation", "official", r["track"], r["truth_cache"])
            for r in C.read_index(a.index, board="validation")]
    for kind, sub in (("official", "pefold"), ("normalized", "pefold_norm")):
        for d in sorted(glob.glob(f"{a.pefold_root}/truth/{sub}/truth/C*")):
            jobs.append(("pefold", kind, os.path.basename(d), f"{a.pefold_root}/truth/{sub}"))
    rows = []
    for st, kind, t, cache in jobs:
        y = C.flat(C.load_truth(cache, t))
        row = dict(set=st, truth=kind, track=t)
        row.update({f"truth_{k}": v for k, v in truth_stats(y).items()})
        rows.append(row)
        print(st, kind, t, flush=True)
    write_tsv(f"{a.out}/truth_props_fir.tsv", rows)
    return 0


# ---------------------------------------------------------------------------- analyze (laptop)
ASSAY_NAME = {"M01": "ATAC-seq", "M02": "DNase-seq", "M16": "H3K27ac", "M17": "H3K27me3",
              "M18": "H3K36me3", "M20": "H3K4me1", "M22": "H3K4me3", "M29": "H3K9me3"}
PROPS = ["n_inputs", "n_same_class_inputs", "log10_depth_reads", "frip", "nsc", "rsc",
         "truth_top1_share", "truth_top1_peak", "truth_var_share_top001", "truth_mean",
         "average_gwcorr", "n_cov_out_of_range"]


def ci(d):
    m, lo, hi = boot_median(d)
    return m, lo, hi


def _cls(assay_class):
    return assay_class


def build_targets(T, B):
    """One row per (set, track): model and Average gwcorr, difference, per-target properties."""
    tracks = {(r["board"], r["track"]): r for r in read_tsv(f"{T}/tracks.tsv")}
    meta = {}
    for f in (f"{B}/meta_fir.tsv", f"{B}/meta_nibi.tsv"):
        for r in read_tsv(f):
            meta[r["measurement_id"]] = r
    oor = {}
    for r in read_tsv(f"{T}/covshift/covshift_targets.tsv"):
        if r["role"] != "target":
            continue
        n = sum(1 for k, v in r.items() if k.endswith(".oor_class") and v == "1")
        oor[(r["set"], r["measurement_id"])] = n
    tp = {(r["set"], r["truth"], r["track"]): r for r in read_tsv(f"{B}/truth_props_fir.tsv")}
    bm = {(r["track"], r["truth"]): r for r in read_tsv(f"{B}/blind_metrics.tsv")}
    out = []

    def add(st, t, model, avg, cls, assay, n_in, n_same, mid, truth_pe, props, cov_set):
        m = meta.get(mid, {})
        dep = fnum(m.get("depth_reads"))
        row = dict(set=st, track=t, cell=t[:3], assay=assay, assay_class=cls,
                   model_gwcorr=model, average_gwcorr=avg, diff=model - avg,
                   n_inputs=n_in, n_same_class_inputs=n_same, truth_paired_end=truth_pe,
                   measurement_id=mid, log10_depth_reads=math.log10(dep) if dep > 0 else float("nan"),
                   frip=fnum(m.get("frip")), nsc=fnum(m.get("nsc")), rsc=fnum(m.get("rsc")),
                   n_cov_out_of_range=oor.get((cov_set, mid), float("nan")) if cov_set else float("nan"))
        for k in ("top1_share", "top1_peak", "var_share_top001", "mean", "max"):
            row[f"truth_{k}"] = fnum(props.get(f"truth_{k}")) if props else float("nan")
        out.append(row)

    # validation (dense inputs, the board of the brief)
    avg_val = {r["experiment"]: fnum(r["gwcorr"]) for r in read_tsv(f"{T}/baselines/entrants_long_fir.tsv")
               if r["entrant"] == "Average" and r["board"] == "validation"}
    mod_val = {r["experiment"]: fnum(r["gwcorr"]) for r in read_tsv(f"{T}/baselines/entrants_long_fir.tsv")
               if r["entrant"] == "miniCANDI" and r["board"] == "validation"}
    for (bd, t), r in tracks.items():
        if bd != "validation" or r["scored"] != "1":
            continue
        rt = meta.get(r["measurement_id"], {}).get("run_type", "")
        add("validation", t, mod_val[t], avg_val[t], r["assay_class"], r["assay_name"],
            int(r["n_inputs"]), int(r["n_same_class_inputs"]), r["measurement_id"],
            int(rt.startswith("paired")), tp.get(("validation", "official", t)), "val")
    # sparse validation: the same 43 targets with the blind-like thinned inputs (sparse/)
    for r in read_tsv(f"{T}/sparse/sparse_vs_dense_val.tsv"):
        t = r["track"]
        x = tracks[("validation", t)]
        rt = meta.get(x["measurement_id"], {}).get("run_type", "")
        add("validation_sparse", t, fnum(r["gwcorr_sparse"]), avg_val[t], x["assay_class"],
            x["assay_name"], int(r["n_inputs_sparse"]), int(r["n_same_sparse"]), x["measurement_id"],
            int(rt.startswith("paired")), tp.get(("validation", "official", t)), "val")
    # PE fold
    fm = {r["track"]: r for r in read_tsv(f"{T}/pefold/fold_members.tsv")}
    for r in read_tsv(f"{T}/pefold_run/proxy_per_target.tsv"):
        if r["truth_kind"] != "official":
            continue
        t = r["track"]
        f = fm[t]
        add("pefold", t, fnum(r["gwcorr"]), fnum(r["gwcorr_pavg"]), r["assay_class"], r["assay"],
            int(f["n_inputs"]), int(f["n_same"]), f["target_measurement_id"], 1,
            tp.get(("pefold", "official", t)), None)
    # blind, both truths
    nb = read_tsv(f"{T}/baselines/entrants_long_nibi.tsv")
    for board in ("moesm2", "moesm4"):
        mod = {r["experiment"]: fnum(r["gwcorr"]) for r in nb if r["entrant"] == "miniCANDI" and r["board"] == board}
        avg = {r["experiment"]: fnum(r["gwcorr"]) for r in nb if r["entrant"] == "Average" and r["board"] == board}
        for (bd, t), r in tracks.items():
            if bd != "blind" or r["scored"] != "1":
                continue
            add(f"blind_{board}", t, mod[t], avg[t], r["assay_class"], r["assay_name"],
                int(r["n_inputs"]), int(r["n_same_class_inputs"]), r["measurement_id"], 1,
                bm.get((t, board)), "blind")
    # blind truth versions with no published per-target table here: this module's recomputation
    for board in ("moesm3", "se"):
        for (bd, t), r in tracks.items():
            if bd != "blind" or r["scored"] != "1" or (t, board) not in bm:
                continue
            m = bm[(t, board)]
            add(f"blind_{board}", t, fnum(m["model_r"]), fnum(m["average_r"]), r["assay_class"],
                r["assay_name"], int(r["n_inputs"]), int(r["n_same_class_inputs"]),
                r["measurement_id"], 1, m, "blind")
    return out


def checks(targets, B):
    """This module's recomputed gwcorr against the board tables, MOESM2 and MOESM4."""
    bm = {(r["track"], r["truth"]): r for r in read_tsv(f"{B}/blind_metrics.tsv")}
    rows = []
    for board in ("moesm2", "moesm4"):
        for who in ("model", "average"):
            rs = [r for r in targets if r["set"] == f"blind_{board}" and (r["track"], board) in bm]
            ours = [fnum(bm[(r["track"], board)][f"{who}_r"]) for r in rs]
            d = [abs(o - r[f"{who}_gwcorr"]) for o, r in zip(ours, rs)]
            rows.append(dict(board=board, prediction=who, n=len(d), max_abs_diff=max(d),
                             n_over_0_002=sum(1 for x in d if x > 0.002),
                             median_board=float(np.median([r[f"{who}_gwcorr"] for r in rs])),
                             median_recomputed=float(np.median(ours))))
    # the MOESM4 board scores the entry after its own quantile normalization (score_entry.py,
    # "QN with own peaks"); the recomputation scores the raw entry. Paired raw minus board:
    rs = [r for r in targets if r["set"] == "blind_moesm4"]
    d = [fnum(bm[(r["track"], "moesm4")]["model_r"]) - r["model_gwcorr"] for r in rs]
    m, lo, hi = boot_median(d)
    rows.append(dict(board="moesm4", prediction="model_raw_minus_board", n=len(d), max_abs_diff=m,
                     n_over_0_002=sum(1 for x in d if x > 0), median_board=lo, median_recomputed=hi))
    return rows


def q1_tables(targets):
    """Per assay and class on blind: medians, difference interval, contribution to the median gap."""
    rows = []
    for board in ("moesm2", "moesm3", "se", "moesm4"):
        tg = [r for r in targets if r["set"] == f"blind_{board}"]
        if not tg:
            continue
        gap = float(np.median([r["model_gwcorr"] for r in tg]) - np.median([r["average_gwcorr"] for r in tg]))
        sum_diff = float(np.sum([r["diff"] for r in tg]))
        groups = [("all", "all", tg)]
        for key in ("assay_class", "assay"):
            for g in sorted({r[key] for r in tg}):
                groups.append((key, g, [r for r in tg if r[key] == g]))
        for kind, g, rs in groups:
            d = [r["diff"] for r in rs]
            m, lo, hi = ci(d) if len(rs) >= 2 else (d[0], float("nan"), float("nan"))
            names = {r["track"] for r in rs}
            # median gap if this group's model score were set equal to the Average's
            mod2 = [r["average_gwcorr"] if r["track"] in names else r["model_gwcorr"] for r in tg]
            gap_wo = float(np.median(mod2) - np.median([r["average_gwcorr"] for r in tg]))
            rows.append(dict(board=board, group_kind=kind, group=g, n=len(rs),
                             median_model=float(np.median([r["model_gwcorr"] for r in rs])),
                             median_average=float(np.median([r["average_gwcorr"] for r in rs])),
                             median_diff=m, boot_lo=lo, boot_hi=hi,
                             n_model_better=sum(1 for x in d if x > 0),
                             board_median_gap=gap, gap_if_group_tied=gap_wo,
                             gap_closed_if_group_tied=gap_wo - gap,
                             share_of_sum_diff=float(np.sum(d)) / sum_diff if sum_diff else float("nan")))
    return rows


def q2_tables(targets):
    """Spearman rho of each property with the model-minus-Average difference, per set and pooled."""
    sets = ["validation", "validation_sparse", "pefold", "blind_moesm2", "blind_moesm4"]
    rows = []
    pooled = [r for r in targets if r["set"] in POOLED]
    groups = [(s, [r for r in targets if r["set"] == s]) for s in sets]
    groups.append(("pooled", pooled))
    # within-set: difference and property centered by the set median
    for name, rs in groups:
        for p in PROPS + ["broad_histone", "accessibility"]:
            if p == "broad_histone":
                vals = [1.0 if r["assay_class"] == "broad_histone" else 0.0 for r in rs]
            elif p == "accessibility":
                vals = [1.0 if r["assay_class"].startswith("accessibility") else 0.0 for r in rs]
            else:
                vals = [fnum(r[p]) for r in rs]
            d = [r["diff"] for r in rs]
            rho, lo, hi, n = boot_spearman(vals, d)
            row = dict(set=name, property=p, n=n, rho_with_diff=rho, boot_lo=lo, boot_hi=hi)
            if name == "pooled":
                cv, cd = [], []
                for s in POOLED:
                    idx = [i for i, r in enumerate(rs) if r["set"] == s]
                    v = np.array([vals[i] for i in idx], float)
                    dd = np.array([d[i] for i in idx], float)
                    cv += list(v - np.nanmedian(v)) if np.isfinite(v).any() else list(v)
                    cd += list(dd - np.median(dd))
                rw, lw, hw, nw = boot_spearman(cv, cd)
                row.update(rho_within_set=rw, within_lo=lw, within_hi=hw)
            rows.append(row)
    return rows


def set_summary(targets):
    rows = []
    for s in ("validation", "validation_sparse", "pefold", "blind_moesm2", "blind_moesm3", "blind_se",
              "blind_moesm4"):
        rs = [r for r in targets if r["set"] == s]
        if not rs:
            continue
        m, lo, hi = ci([r["diff"] for r in rs])
        rows.append(dict(set=s, n=len(rs), median_model=float(np.median([r["model_gwcorr"] for r in rs])),
                         median_average=float(np.median([r["average_gwcorr"] for r in rs])),
                         gap_of_medians=float(np.median([r["model_gwcorr"] for r in rs]) -
                                              np.median([r["average_gwcorr"] for r in rs])),
                         median_diff=m, boot_lo=lo, boot_hi=hi,
                         median_n_inputs=float(np.median([r["n_inputs"] for r in rs])),
                         share_broad=float(np.mean([r["assay_class"] == "broad_histone" for r in rs])),
                         median_truth_top1_share=float(np.nanmedian([r["truth_top1_share"] for r in rs])),
                         median_truth_var_share_top001=float(np.nanmedian([r["truth_var_share_top001"] for r in rs]))))
    return rows


def q2_strata(targets):
    """Median difference by class within each set, and by input count, to read rho against."""
    rows = []
    for s in ("validation", "validation_sparse", "pefold", "blind_moesm2", "blind_moesm4"):
        rs = [r for r in targets if r["set"] == s]
        for kind, fn in (("assay_class", lambda r: r["assay_class"]),
                         ("inputs", lambda r: "1" if r["n_inputs"] == 1 else ("2-3" if r["n_inputs"] <= 3 else "4+"))):
            for g in sorted({fn(r) for r in rs}):
                d = [r["diff"] for r in rs if fn(r) == g]
                m, lo, hi = ci(d) if len(d) >= 2 else (d[0], float("nan"), float("nan"))
                rows.append(dict(set=s, stratum_kind=kind, stratum=g, n=len(d), median_diff=m,
                                 boot_lo=lo, boot_hi=hi))
    return rows


def q3_tables(B):
    """DNase blind targets: both truths, both predictions, every correlation variant."""
    bm = read_tsv(f"{B}/blind_metrics.tsv")
    cols = ["track", "truth", "truth_mean", "truth_q50", "truth_q999", "truth_q9999", "truth_max",
            "truth_top1_share", "truth_var_share_top001", "r_vs_moesm2_truth",
            "spearman_vs_moesm2_truth"]
    for nm in ("model", "average"):
        cols += [f"{nm}_{k}" for k in ("r", "r_log1p", "spearman", "r_clip999", "r_excl_top001",
                                       "cov_share_top001", "r_oracle_qmap", "hit_truth_top1000",
                                       "max", "q9999")]
    dn = [{c: r.get(c, "") for c in cols} for r in bm if r["assay_code"] == "M02"]
    # the same variants as medians over every blind class, for contrast
    summ = []
    for tk in TRUTH_VERSIONS:
        for cls in ["all"] + sorted({r["assay_class"] for r in bm}):
            rs = [r for r in bm if r["truth"] == tk and (cls == "all" or r["assay_class"] == cls)]
            if not rs:
                continue
            row = dict(truth=tk, assay_class=cls, n=len(rs),
                       median_truth_var_share_top001=float(np.median([fnum(r["truth_var_share_top001"]) for r in rs])),
                       median_truth_max_over_q999=float(np.median([fnum(r["truth_max"]) / max(fnum(r["truth_q999"]), 1e-9) for r in rs])))
            for v in ("r", "r_log1p", "spearman", "r_clip999", "r_excl_top001", "r_oracle_qmap"):
                d = [fnum(r[f"model_{v}"]) - fnum(r[f"average_{v}"]) for r in rs]
                m, lo, hi = ci(d) if len(d) >= 2 else (d[0], float("nan"), float("nan"))
                row[f"diff_{v}"] = m
                row[f"diff_{v}_lo"] = lo
                row[f"diff_{v}_hi"] = hi
            summ.append(row)
    return dn, summ


def q4_tables(targets, B):
    """Concentration: leave-k-out of the worst targets, and per-chromosome contributions."""
    rows = []
    for board in ("moesm2", "moesm4"):
        tg = sorted([r for r in targets if r["set"] == f"blind_{board}"], key=lambda r: r["diff"])
        n = len(tg)
        for k in (0, 1, 3, 5, 10):
            keep = tg[k:]
            rows.append(dict(board=board, kind="drop_k_worst", k=k, n=len(keep),
                             median_diff=float(np.median([r["diff"] for r in keep])),
                             gap_of_medians=float(np.median([r["model_gwcorr"] for r in keep]) -
                                                  np.median([r["average_gwcorr"] for r in keep]))))
        d = np.array([r["diff"] for r in tg])
        rows.append(dict(board=board, kind="n_negative", k="", n=n, median_diff=float((d < 0).sum())))
        neg = -d[d < 0]
        s = np.sort(neg)[::-1]
        for k in (3, 5, 10):
            rows.append(dict(board=board, kind=f"share_of_negative_mass_in_worst_{k}", k=k, n=n,
                             median_diff=float(s[:k].sum() / s.sum()) if s.sum() > 0 else float("nan")))
    ch = read_tsv(f"{B}/blind_per_chrom.tsv")
    crow = []
    for tk in ("moesm2", "moesm4"):
        for c in CHROMS23:
            rs = [r for r in ch if r["truth"] == tk and r["chrom"] == c]
            d = [fnum(r["model_r"]) - fnum(r["average_r"]) for r in rs]
            dc = [fnum(r["model_contrib"]) - fnum(r["average_contrib"]) for r in rs]
            m, lo, hi = ci(d)
            crow.append(dict(truth=tk, chrom=c, n=len(rs), median_diff_r=m, boot_lo=lo, boot_hi=hi,
                             n_model_better=sum(1 for x in d if x > 0),
                             median_diff_contrib=float(np.median(dc)),
                             mean_diff_contrib=float(np.mean(dc))))
    # which chromosome carries the largest negative contribution per target
    worst = []
    for tk in ("moesm2", "moesm4"):
        by_t = {}
        for r in ch:
            if r["truth"] == tk:
                by_t.setdefault(r["track"], []).append(r)
        for t, rs in sorted(by_t.items()):
            dc = np.array([fnum(r["model_contrib"]) - fnum(r["average_contrib"]) for r in rs])
            j = int(np.argmin(dc))
            tot = float(dc.sum())
            worst.append(dict(truth=tk, track=t, diff_r=tot, worst_chrom=rs[j]["chrom"],
                              worst_chrom_contrib=float(dc[j]),
                              worst_chrom_share_of_diff=float(dc[j] / tot) if tot < 0 else float("nan")))
    return rows, crow, worst


def cmd_analyze(a):
    T, B = a.t406, a.out
    targets = build_targets(T, B)
    cols = ["set", "track", "cell", "assay", "assay_class", "model_gwcorr", "average_gwcorr", "diff",
            "n_inputs", "n_same_class_inputs", "truth_paired_end", "measurement_id",
            "log10_depth_reads", "frip", "nsc", "rsc", "n_cov_out_of_range", "truth_top1_share",
            "truth_top1_peak", "truth_var_share_top001", "truth_mean", "truth_max"]
    write_tsv(f"{B}/targets_pooled.tsv", targets, cols)
    write_tsv(f"{B}/checks.tsv", checks(targets, B))
    write_tsv(f"{B}/set_summary.tsv", set_summary(targets))
    write_tsv(f"{B}/q1_blind_by_assay.tsv", q1_tables(targets))
    write_tsv(f"{B}/q2_property_rho.tsv", q2_tables(targets))
    write_tsv(f"{B}/q2_strata.tsv", q2_strata(targets))
    dn, summ = q3_tables(B)
    write_tsv(f"{B}/q3_dnase_tracks.tsv", dn)
    write_tsv(f"{B}/q3_variants_by_class.tsv", summ)
    conc, crow, worst = q4_tables(targets, B)
    write_tsv(f"{B}/q4_concentration.tsv", conc)
    write_tsv(f"{B}/q4_per_chrom.tsv", crow)
    write_tsv(f"{B}/q4_worst_chrom.tsv", worst)
    print(f"analyze: {len(targets)} target rows")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 D5 blind-set diagnosis")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("blind")
    p.add_argument("--index", required=True)
    p.add_argument("--task", type=int, required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_blind)
    p = sp.add_parser("collect")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_collect)
    p = sp.add_parser("truthprops")
    p.add_argument("--index", required=True)
    p.add_argument("--pefold-root", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_truthprops)
    p = sp.add_parser("analyze")
    p.add_argument("--t406", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_analyze)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
