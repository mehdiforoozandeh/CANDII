"""Realism gate for a synthetic tables dir (tools/t412/synthgen.py): compute on the synthetic
tracks the statistics that the covariate study measured on real training rows (the same code:
tools/t412/covstudy.py profile_stats, biology, strat_sums, stratum_logratio) and compare them with
cruxvault/results/t412/covstudy/priors.json. CPU only.

    python tools/t412/synth_gate.py --tables ROOT/tables/synth --features features.h5 \
        --priors cruxvault/results/t412/covstudy/priors.json --out gate.json [--workers 16] \
        [--exclude-experiments fold.txt]

Statistics and tolerances (a statistic outside its tolerance is flagged `warn`, else `pass`):
  per assay (synthetic median over view-0 tracks vs measured median over prior tracks):
    top1pct_frac         ratio in [1/1.5, 1.5]   (measured IQR spans about x2 for most assays)
    acf_len_bins         ratio in [1/2, 2]       (measured IQR spans x3 to x9)
    peak_len_bins_mean   ratio in [1/2, 2]
    zero_frac_at_cov1    |diff| <= 0.05          (measured IQR about 0.08 wide)
    gc_slope             |diff| <= 2.6           (one between-lab SD, COVSTUDY.md B)
    map_slope            |diff| <= 1.34          (one between-lab SD)
    extsize_median       ratio in [0.8, 1.25]    (ChIP assays)
    mean_cov_per_Mread   ratio in [0.8, 1.25]
    acf_32, acf_400      |diff| <= 0.10          (median autocorrelation at 0.8 kb and 10 kb:
                                                  the broad-domain plateau and its decay, which
                                                  the 1/e crossing acf_len_bins can miss)
    domain_frac          ratio in [1/1.5, 1.5]   (bins whose 1 kb mean is >= 2x the track mean)
    nb_phi_local         reported only (unreliable, COVSTUDY.md B)
  cross-assay Pearson at 1 kb (median over cells with >= 6 assays, assay pairs measured in both):
    per pair pass if |diff| <= 0.15 and no sign flip where |measured| > 0.2; the statistic passes
    when the median |diff| <= 0.10 and >= 70 % of pairs pass
  same assay across cells at 1 kb: per assay |diff| <= 0.15; the statistic passes when >= 70 % pass
  within-assay spread across tracks (pooled robust SD of the residual from the assay median,
  synthetic tracks of --views vs prior tracks of track_stats.tsv): log top-1 % share, log
  extension (ChIP), zero fraction; pass if the SD ratio is in [1/1.33, 1.33]
  read-length contrasts between two views of one track (per map stratum, stratum 0 = 0, depth
  normalised; strata q0.5 to q0.999, i.e. 1 to 7):
    histone 36 bp SE typical -> blind 100 bp PE vs blind_setup_path.histone.total_mean
    DNase 36 bp SE typical -> blind 76 bp PE vs blind_setup_path.accessibility_dnase.total_mean
    every view pair vs the measured model (synthgen.map_logmult with the set's priors, z = 0)
    pass if max |median synthetic - measured| over strata 1-7 <= 0.3 (the noise floor of the
    tail strata, COVSTUDY.md A); stratum 8 is reported only
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
for _p in (_HERE, _HERE.parent):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import covstudy as CS  # noqa: E402
import synthgen as G  # noqa: E402

TOL_RATIO = {"top1pct_frac": 1.5, "acf_len_bins": 2.0, "peak_len_bins_mean": 2.0,
             "extsize_median": 1.25, "mean_cov_per_Mread": 1.25, "domain_frac": 1.5}
TOL_DIFF = {"zero_frac_at_cov1": 0.05, "gc_slope": 2.6, "map_slope": 1.34, "acf_32": 0.10,
            "acf_400": 0.10}
REPORT_ONLY = ("nb_phi_local",)
STATS = ("top1pct_frac", "acf_len_bins", "acf_32", "acf_400", "domain_frac",
         "peak_len_bins_mean", "zero_frac_at_cov1", "gc_slope", "map_slope", "extsize_median",
         "mean_cov_per_Mread", "nb_phi_local")
#: lags whose median autocorrelation is a statistic (acf_<lag>)
ACF_STAT_LAGS = (32, 400)
PAIR_TOL, PAIR_SIGN_MIN, MED_TOL, SHARE = 0.15, 0.2, 0.10, 0.7
CONTRAST_TOL = 0.3
#: within-assay spread across tracks (pooled robust SD of the residual from the assay median):
#: (statistic, transform, ChIP only); pass if synthetic / measured SD in [1/1.33, 1.33]
SPREAD = (("top1pct_frac", "log", False), ("extsize", "log", True),
          ("zero_frac_at_cov1", "none", False))
SPREAD_TOL = 1.33
CONTRAST_STRATA = range(1, 8)

_CH: tuple = ()


def _view(r) -> int:
    m = re.search(r"V(\d+)$", r["experiment"])
    return int(m.group(1)) if m else 0


def counts_path(r, root: Path) -> str:
    """The row's counts h5; a set written with --counts-root (another cluster's path) is read
    from ROOT/measurements/<mid>/counts.h5."""
    p = r["counts_path"][3:] if r["counts_path"].startswith("h5:") else r["counts_path"]
    return p if os.path.exists(p) else str(root / "measurements" / r["measurement_id"] /
                                           "counts.h5")


def _track(task):
    r, path, outdir = task
    F = CS.feats(_CH)
    arrs, attrs = CS.load_counts(path, _CH)
    s, arr = CS.profile_stats(arrs, _CH, F)
    s["extsize"] = attrs.get("ext_extsize")
    s["measurement_id"] = r["measurement_id"]
    if arr is not None:
        np.savez(Path(outdir) / "arrays" / f"{r['measurement_id']}.npz", **arr)
    return r["measurement_id"], s


def _pair(task):
    key, p0, p1 = task
    F = CS.feats(_CH)
    b, _ = CS.load_counts(p0, _CH)
    v, _ = CS.load_counts(p1, _CH)
    mb = CS.cat(b, _CH, F).mean()
    ss, _, _ = CS.strat_sums(v, b, _CH, F, mb)
    rm = CS.stratum_logratio({"strata": ss})[0]
    d = rm - rm[0]
    return key, np.where(np.isfinite(d), d, np.nan).tolist()   # a stratum without base reads


def _flag_ratio(syn, meas, tol):
    if syn is None or meas is None or not np.isfinite(syn) or not np.isfinite(meas) or meas == 0:
        return None, "n/a"
    r = syn / meas
    return r, ("pass" if 1 / tol <= r <= tol else "warn")


def _with_acf_lags(e: dict) -> dict:
    """The per-assay entry with acf_<lag> = its median autocorrelation curve at that lag."""
    e = dict(e)
    curve = e.get("acf_median")
    if curve and len(curve) == len(CS.ACF_LAGS):
        for k in ACF_STAT_LAGS:
            e[f"acf_{k}"] = curve[CS.ACF_LAGS.index(k)]
    return e


def compare_per_assay(syn_bio: dict, meas_bio: dict) -> dict:
    out = {}
    for a, se in sorted(syn_bio["per_assay"].items()):
        me = meas_bio["per_assay"].get(a)
        if not me:
            continue
        se, me = _with_acf_lags(se), _with_acf_lags(me)
        row = {"n_syn": se["n_tracks"], "n_meas": me["n_tracks"]}
        for k in STATS:
            sv = se.get(k)
            mv = me.get(k)
            sv = sv["median"] if isinstance(sv, dict) else sv
            q = mv if isinstance(mv, dict) else {}
            mv = mv["median"] if isinstance(mv, dict) else mv
            if sv is None or mv is None or (isinstance(sv, float) and not math.isfinite(sv)):
                continue
            if k == "extsize_median" and me["class"].startswith("accessibility"):
                continue
            e = {"syn": float(sv), "meas": float(mv), "meas_q25": q.get("q25"),
                 "meas_q75": q.get("q75")}
            if k in TOL_RATIO:
                e["ratio"], e["flag"] = _flag_ratio(sv, mv, TOL_RATIO[k])
            elif k in TOL_DIFF:
                e["diff"] = float(sv - mv)
                e["flag"] = "pass" if abs(sv - mv) <= TOL_DIFF[k] else "warn"
            else:
                e["flag"] = "report"
            row[k] = e
        out[a] = row
    return out


def compare_cross(syn_bio: dict, meas_bio: dict) -> dict:
    sp = syn_bio["cross_assay_corr"]["pairs"]
    mp_ = meas_bio["cross_assay_corr"]["pairs"]
    pairs, diffs = {}, []
    for k in sorted(set(sp) & set(mp_)):
        s, m = sp[k]["r_1kb"], mp_[k]["r_1kb"]
        if not (np.isfinite(s) and np.isfinite(m)):
            continue
        d = s - m
        flip = abs(m) > PAIR_SIGN_MIN and np.sign(s) != np.sign(m)
        pairs[k] = {"syn": s, "meas": m, "diff": d, "n_cells_syn": sp[k]["n_cells"],
                    "n_cells_meas": mp_[k]["n_cells"],
                    "flag": "pass" if abs(d) <= PAIR_TOL and not flip else "warn"}
        diffs.append(d)
    if not diffs:
        return {"pairs": {}, "flag": "n/a"}
    share = float(np.mean([p["flag"] == "pass" for p in pairs.values()]))
    mad = float(np.median(np.abs(diffs)))
    return {"pairs": pairs, "n_pairs": len(diffs), "median_diff": float(np.median(diffs)),
            "median_abs_diff": mad, "share_pass": share,
            "flag": "pass" if mad <= MED_TOL and share >= SHARE else "warn"}


def compare_same(syn_bio: dict, meas_bio: dict) -> dict:
    s, m = syn_bio["same_assay_across_cells"], meas_bio["same_assay_across_cells"]
    out = {}
    for a in sorted(set(s) & set(m)):
        d = s[a]["r_1kb_median"] - m[a]["r_1kb_median"]
        out[a] = {"syn": s[a]["r_1kb_median"], "meas": m[a]["r_1kb_median"], "diff": d,
                  "flag": "pass" if abs(d) <= PAIR_TOL else "warn"}
    if not out:
        return {"assays": {}, "flag": "n/a"}
    share = float(np.mean([v["flag"] == "pass" for v in out.values()]))
    return {"assays": out, "median_diff": float(np.median([v["diff"] for v in out.values()])),
            "share_pass": share, "flag": "pass" if share >= SHARE else "warn"}


def pooled_spread(items, stat, transform, chip_only) -> tuple:
    """items: (assay, assay class, stats dict). Pooled 1.4826 x MAD of the residual from the
    assay median, over assays with >= 3 tracks; (n, robust SD)."""
    by = defaultdict(list)
    for a, cls, s in items:
        if chip_only and cls.startswith("accessibility"):
            continue
        v = s.get(stat)
        try:
            v = float(v)
        except (TypeError, ValueError):
            continue
        if not np.isfinite(v) or (transform == "log" and v <= 0):
            continue
        by[a].append(math.log(v) if transform == "log" else v)
    r = []
    for v in by.values():
        if len(v) >= 3:
            r += list(np.array(v) - np.median(v))
    if len(r) < 5:
        return len(r), None
    return len(r), float(1.4826 * np.median(np.abs(r)))


def compare_spread(syn_items, meas_items) -> dict:
    out = {}
    for stat, tr, chip in SPREAD:
        ns, s = pooled_spread(syn_items, stat, tr, chip)
        nm, m = pooled_spread(meas_items, stat, tr, chip)
        e = {"syn": s, "meas": m, "n_syn": ns, "n_meas": nm, "transform": tr}
        if s is not None and m:
            e["ratio"], e["flag"] = _flag_ratio(s, m, SPREAD_TOL)
        else:
            e["flag"] = "n/a"
        out[stat] = e
    return out


def compare_contrasts(res: dict, meta: dict, pri: dict, P: dict | None) -> dict:
    """res: (cell, assay) -> synthetic per-stratum contrast of view 1 vs view 0."""
    groups = defaultdict(list)
    model_resid = []
    path = pri["blind_setup_path"]
    for key, c in res.items():
        r0, r1 = meta[key]
        cls = r0["assay_class"]
        c = np.array(c, float)
        L0, L1 = int(r0["read_length"]), int(r1["read_length"])
        pe0, pe1 = r0["run_type"] == "paired-ended", r1["run_type"] == "paired-ended"
        blind = (r1["lab"], r1["platform"], L1, r1["run_type"]) == G.BLIND[cls]
        if cls in ("narrow_histone", "broad_histone") and (L0, pe0) == (36, False) and blind:
            groups["histone 36 SE -> blind 100 PE"].append(c)
        if cls == "accessibility_dnase" and (L0, pe0) == (36, False) and blind:
            groups["DNase 36 SE -> blind 76 PE"].append(c)
        if P is not None and P.get("map.empirical", 0) > 0.5:
            exp = G.map_logmult(P, cls, L1, pe1) - G.map_logmult(P, cls, L0, pe0)
            model_resid.append(c - exp)
    meas = {"histone 36 SE -> blind 100 PE": path.get("histone", {}).get("total_mean"),
            "DNase 36 SE -> blind 76 PE": path.get("accessibility_dnase", {}).get("total_mean")}
    out = {}
    for g, lst in groups.items():
        if meas[g] is None:                  # no measured path (e.g. the fold held out)
            continue
        syn = np.nanmedian(np.array(lst), 0)
        m = np.array(meas[g], float)
        d = syn - m
        mx = float(np.nanmax(np.abs(d[list(CONTRAST_STRATA)])))
        out[g] = {"n_pairs": len(lst), "syn": syn.round(3).tolist(), "meas": m.round(3).tolist(),
                  "diff": d.round(3).tolist(), "max_abs_diff_1_7": mx,
                  "flag": "pass" if mx <= CONTRAST_TOL else "warn"}
    if model_resid:
        med = np.nanmedian(np.array(model_resid), 0)
        mx = float(np.nanmax(np.abs(med[list(CONTRAST_STRATA)])))
        out["all view pairs - measured model"] = {
            "n_pairs": len(model_resid), "median_resid": med.round(3).tolist(),
            "max_abs_diff_1_7": mx, "flag": "pass" if mx <= CONTRAST_TOL else "warn"}
    return out


def run(tables, features, priors, out, workers=1, views=(0,), max_pairs=400,
        track_stats=None, exclude_experiments=None) -> dict:
    """exclude_experiments: a held-out fold (file of experiment ids). priors.json must have been
    aggregated without it (covstudy.py COVSTUDY_EXCLUDE); its track_stats.tsv rows are dropped
    from the measured spreads."""
    global _CH
    tables, out = Path(tables).resolve(), Path(out).resolve()
    root = tables.parent.parent
    work = out.parent / (out.stem + "_work")
    (work / "arrays").mkdir(parents=True, exist_ok=True)
    link = work / "features.h5"
    if link.is_symlink() or link.exists():
        link.unlink()
    link.symlink_to(Path(features).resolve())
    CS.OUT = str(work)
    CS._F.clear()
    rows = G.read_tsv(tables / "measurements.tsv")
    base = [r for r in rows if not (r.get("arm_knob") or "").strip()]
    chroms = tuple(c for c in G.chrom_list(root / "genome"))
    _CH = chroms
    CS.feats(chroms)                                  # load once before the fork
    pri = json.loads(Path(priors).read_text(encoding="utf-8"))
    xids = G.read_exclusions(exclude_experiments) if exclude_experiments else set()
    if xids:
        G.check_priors_exclusion(pri, xids, priors)
    pu = root / "synthgen" / "priors_used.json"
    P = json.loads(pu.read_text(encoding="utf-8"))["priors"] if pu.is_file() else None
    track_rows = [r for r in base if _view(r) in views]
    by_track = defaultdict(dict)
    for r in base:
        by_track[(r["cell"], r["assay"])][_view(r)] = r
    pair_tasks, meta = [], {}
    for key, d in sorted(by_track.items()):
        if 0 in d and 1 in d:
            meta[key] = (d[0], d[1])
            pair_tasks.append((key, counts_path(d[0], root), counts_path(d[1], root)))
    pair_tasks = pair_tasks[:max_pairs]
    ctx = mp.get_context("fork")
    with ctx.Pool(max(1, workers)) as pool:
        stats = dict(pool.map(_track, [(r, counts_path(r, root), str(work))
                                       for r in track_rows], chunksize=1))
        contrasts = dict(pool.map(_pair, pair_tasks, chunksize=1))
    base_list = []
    for r in track_rows:
        rr = dict(r)
        rr["prior"] = True
        base_list.append((rr, stats[r["measurement_id"]]))
    by = {r["measurement_id"]: r for r, _ in base_list}
    syn_bio = CS.biology(base_list, by)
    res = {"tables": str(tables), "features": str(features), "priors": str(priors),
           "exclude_experiments": sorted(xids),
           "n_tracks": len(track_rows), "n_view_pairs": len(contrasts),
           "per_assay": compare_per_assay(syn_bio, pri["biology"]),
           "cross_assay": compare_cross(syn_bio, pri["biology"]),
           "same_assay": compare_same(syn_bio, pri["biology"]),
           "contrasts": compare_contrasts(contrasts, meta, pri, P)}
    ts = Path(track_stats) if track_stats else Path(priors).parent / "track_stats.tsv"
    if ts.is_file():
        meas_items = [(t["assay"], t["class"], t) for t in G.read_tsv(ts)
                      if t["set"] == "prior" and not G.row_excluded(t, xids)]
        syn_items = [(r["assay"], r["assay_class"], s) for r, s in base_list]
        res["spread"] = compare_spread(syn_items, meas_items)
    summ = defaultdict(lambda: {"pass": 0, "warn": 0})
    for a, row in res["per_assay"].items():
        for k, e in row.items():
            if isinstance(e, dict) and e.get("flag") in ("pass", "warn"):
                summ[k][e["flag"]] += 1
    res["summary"] = {k: dict(v) for k, v in summ.items()}
    res["summary"]["cross_assay"] = res["cross_assay"].get("flag")
    res["summary"]["same_assay"] = res["same_assay"].get("flag")
    for g, e in res["contrasts"].items():
        res["summary"][f"contrast: {g}"] = e["flag"]
    for k, e in res.get("spread", {}).items():
        res["summary"][f"spread: {k}"] = e["flag"]
    out.write_text(json.dumps(CS._clean(res), indent=1), encoding="utf-8")
    return res


def fmt_table(res: dict) -> str:
    L = []
    L.append(f"tables {res['tables']}  tracks {res['n_tracks']}  view pairs {res['n_view_pairs']}")
    L.append("")
    L.append("per assay: synthetic / measured (ratio or diff) flag")
    hdr = ["assay", "n"] + [k for k in STATS]
    L.append("\t".join(hdr))
    for a, row in res["per_assay"].items():
        cells = [a, f"{row['n_syn']}/{row['n_meas']}"]
        for k in STATS:
            e = row.get(k)
            if not e:
                cells.append("-")
                continue
            q = e.get("ratio")
            q = f"x{q:.2f}" if q is not None else (f"{e['diff']:+.2f}" if "diff" in e else "")
            cells.append(f"{e['syn']:.3g}/{e['meas']:.3g} {q} {e['flag'][0].upper()}")
        L.append("\t".join(cells))
    ca = res["cross_assay"]
    L.append("")
    L.append(f"cross-assay 1 kb: {ca.get('n_pairs', 0)} pairs, median diff "
             f"{ca.get('median_diff', float('nan')):+.3f}, median |diff| "
             f"{ca.get('median_abs_diff', float('nan')):.3f}, share pass "
             f"{ca.get('share_pass', float('nan')):.2f} -> {ca.get('flag')}")
    for k, e in sorted(ca.get("pairs", {}).items(), key=lambda kv: -abs(kv[1]["diff"]))[:12]:
        L.append(f"  {k}\t{e['syn']:.2f}/{e['meas']:.2f}\t{e['diff']:+.2f}\t{e['flag']}")
    sa = res["same_assay"]
    L.append(f"same assay across cells 1 kb: median diff {sa.get('median_diff', float('nan')):+.3f}"
             f", share pass {sa.get('share_pass', float('nan')):.2f} -> {sa.get('flag')}")
    for a, e in sa.get("assays", {}).items():
        L.append(f"  {a}\t{e['syn']:.2f}/{e['meas']:.2f}\t{e['diff']:+.2f}\t{e['flag']}")
    L.append("read-length / run-type contrasts (per map stratum 0..8)")
    for g, e in res["contrasts"].items():
        L.append(f"  {g} (n {e['n_pairs']}): max |diff| strata 1-7 {e['max_abs_diff_1_7']:.2f}"
                 f" -> {e['flag']}")
        for k in ("syn", "meas", "diff", "median_resid"):
            if k in e:
                L.append(f"    {k}\t" + " ".join(f"{x:+.2f}" for x in e[k]))
    L.append("within-assay spread across tracks (robust SD of residual from assay median)")
    for k, e in res.get("spread", {}).items():
        if e.get("syn") is not None and e.get("meas"):
            L.append(f"  {k} ({e['transform']}): {e['syn']:.3f}/{e['meas']:.3f} "
                     f"x{e['ratio']:.2f} {e['flag']} (n {e['n_syn']}/{e['n_meas']})")
    L.append("")
    L.append("summary " + json.dumps(res["summary"]))
    return "\n".join(L)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tables", required=True)
    ap.add_argument("--features", required=True, help="covstudy features h5 (gc225, valid, "
                                                      "mapproxy)")
    ap.add_argument("--priors", required=True, help="covstudy priors.json")
    ap.add_argument("--out", required=True, help="gate JSON")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--views", default="0", help="views whose tracks give the per-assay stats")
    ap.add_argument("--exclude-experiments", help="file of experiment ids held out of the "
                                                  "measured reference")
    ap.add_argument("--track-stats", help="covstudy track_stats.tsv (within-assay spreads); "
                                          "default: beside --priors")
    a = ap.parse_args(argv)
    res = run(a.tables, a.features, a.priors, a.out, a.workers,
              tuple(int(x) for x in a.views.split(",")), track_stats=a.track_stats,
              exclude_experiments=a.exclude_experiments)
    txt = fmt_table(res)
    Path(a.out).with_suffix(".txt").write_text(txt + "\n", encoding="utf-8")
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
