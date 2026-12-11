"""t406 E4: per-mark-group isotonic height calibration of the fair miniCANDI rendering (re-scoring only).

Arm fair_iso: for each mark group (recipe.mark_group), g = the monotone non-decreasing map from the fair
prediction value to the truth value, fitted by isotonic regression (pool-adjacent-violators, `pav`) on
the pooled scorer bins of the sparse validation targets of that group. Each fit target contributes the
same number of bins (a fixed-seed subsample, SUB_N), so each target has equal weight. Fold tracks
(targets_pefold.tsv, which includes the overlap C25M21, C25M26) never enter the fold fit. g is applied to
every scorer bin of the fold targets. The sparse cross-fit is leave-one-cell-type-out on all 43 sparse
targets, as the fair_shrink arm's (recipe.loco). A group with no fit target leaves the track unchanged.
g between knots is linear and outside the fitted range is clipped (as sklearn IsotonicRegression with
out_of_bounds="clip"); the fit job checks `pav` against sklearn where sklearn is importable.

Subcommands (Fir, scorer env, except collect)
  sample  --track T --fair-raw R --truth-cache C --out S.npz : SUB_N scorer bins (seed SEED) + fair moments
  fit     --sub-dir D --targets-sparse S --targets-pefold P --out-dir O : fold maps, LOCO maps, fit_iso.tsv
  apply   --set sparse|pefold --track T --assay A --assay-class K --cell C --fair-raw R --truth-cache C
          --maps-dir O --grid-sparse G --fold-tracks P --out row.tsv : fair, fair_shrink, fair_iso measures
  collect (laptop) --apply-dir D --fit-tsv F --recipe-pt P --out O : effects, gate, ISO.md
"""
from __future__ import annotations

import argparse
import math
import statistics
import sys
from pathlib import Path

import numpy as np

from tools.t406 import recipe as R

SUB_N = 250_000                  # fit bins per target (equal weight per target)
SEED = 0
ARM = "fair_iso"
ARMS = ("fair", "fair_shrink", ARM)
MEASURES = (("r2_raw", "mean"), ("r", "median"), ("mse", "median"), ("mse1obs", "median"))
ROW_COLS = ("set", "track", "cell", "assay", "assay_class", "group", "arm", "fit_targets", "slope",
            "n", "r", "s", "offset", "r2_raw", "mse", "mse1obs", "gwspear")
PAIRS = ((ARM, "fair"), (ARM, "fair_shrink"), ("fair_shrink", "fair"))


# ---------------------------------------------------------------------------- isotonic regression
def pav(x, y, w=None) -> tuple:
    """Isotonic (non-decreasing) least-squares fit of y on x by pool-adjacent-violators.
    Returns knots (kx, ky): every block's min and max x with the block's weighted mean."""
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    w = np.ones_like(x) if w is None else np.asarray(w, np.float64)
    o = np.argsort(x, kind="stable")
    x, y, w = x[o], y[o], w[o]
    ux, start = np.unique(x, return_index=True)          # ties pooled first (sklearn does the same)
    sw = np.add.reduceat(w, start)
    sy = np.add.reduceat(w * y, start)
    vals, wts, lo = [], [], []                           # block value, weight, first unique-x index
    for i in range(ux.size):
        v, wt, s = sy[i] / sw[i], sw[i], i
        while vals and vals[-1] >= v:
            pw = wts.pop()
            v = (vals.pop() * pw + v * wt) / (pw + wt)
            wt += pw
            s = lo.pop()
        vals.append(v)
        wts.append(wt)
        lo.append(s)
    hi = lo[1:] + [ux.size]
    kx = np.empty(2 * len(vals))
    ky = np.empty(2 * len(vals))
    kx[0::2] = ux[np.asarray(lo)]
    kx[1::2] = ux[np.asarray(hi) - 1]
    ky[0::2] = ky[1::2] = np.asarray(vals)
    return kx, ky


def iso_apply(knots, x) -> np.ndarray:
    kx, ky = knots
    return np.interp(np.asarray(x, np.float64), kx, ky)


def subsample_idx(n: int, k: int = SUB_N, seed: int = SEED) -> np.ndarray:
    if n <= k:
        return np.arange(n)
    return np.sort(np.random.default_rng(seed).choice(n, size=k, replace=False))


def group_of(row: dict) -> str:
    return R.mark_group(row["assay"], row["assay_class"])


def fit_groups(samples: dict, meta: dict, exclude=(), groups=None) -> dict:
    """{group: {"knots", "tracks", "n_bins"}}: pooled isotonic fit per mark group over the tracks of
    `samples` ({track: (x, y)}) not in `exclude`; `meta` = {track: row with assay, assay_class}."""
    by = {}
    for t in sorted(samples):
        if t in exclude:
            continue
        g = group_of(meta[t])
        if groups is None or g in groups:
            by.setdefault(g, []).append(t)
    out = {}
    for g, ts in sorted(by.items()):
        x = np.concatenate([samples[t][0] for t in ts])
        y = np.concatenate([samples[t][1] for t in ts])
        out[g] = {"knots": pav(x, y), "tracks": ts, "n_bins": int(x.size)}
    return out


def map_name(kind: str, group: str, cell: str = "") -> str:
    g = group.replace(" ", "_")
    return f"{kind}__{g}.npz" if kind == "fold" else f"{kind}__{cell}__{g}.npz"


# ---------------------------------------------------------------------------- Fir subcommands
def _bins(fair_raw, truth_cache, track):
    from tools.t406 import common as C
    truth = C.load_truth(truth_cache, track)
    return C.scorer_bins(C.load_signal(fair_raw), truth, bl=C.blacklist())


def cmd_sample(a):
    x, y = _bins(a.fair_raw, a.truth_cache, a.track)
    m = R.moments(x, y)
    idx = subsample_idx(x.size)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    np.savez(a.out, x=x[idx], y=y[idx], n_total=x.size, r=m["r"], r2_raw=m["r2_raw"])
    R.log(f"wrote {a.out}: {idx.size} of {x.size} bins; fair r {m['r']:.4f} r2 {m['r2_raw']:.4f}")
    return 0


def cmd_fit(a):
    sp = R.read_tsv(a.targets_sparse)
    fold = {r["track"] for r in R.read_tsv(a.targets_pefold)}
    meta = {r["track"]: r for r in sp}
    samples = {}
    for t in meta:
        z = np.load(Path(a.sub_dir) / f"{t}.npz")
        samples[t] = (z["x"], z["y"])
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    try:
        from sklearn.isotonic import IsotonicRegression
    except ImportError:
        IsotonicRegression = None
    for g, f in fit_groups(samples, meta, exclude=fold).items():
        np.savez(out / map_name("fold", g), kx=f["knots"][0], ky=f["knots"][1])
        chk = ""
        if IsotonicRegression is not None:
            x = np.concatenate([samples[t][0] for t in f["tracks"]])
            y = np.concatenate([samples[t][1] for t in f["tracks"]])
            ir = IsotonicRegression(increasing=True, out_of_bounds="clip").fit(x, y)
            q = np.quantile(x, np.linspace(0, 1, 2001))
            chk = float(np.max(np.abs(ir.predict(q) - iso_apply(f["knots"], q))))
        rows.append({"fit": "fold", "cell": "", "group": g, "fit_targets": len(f["tracks"]),
                     "n_bins": f["n_bins"], "knots": f["knots"][0].size,
                     "tracks": ",".join(f["tracks"]), "sklearn_maxabs": chk})
        R.log(f"fold {g}: {len(f['tracks'])} targets, {f['n_bins']} bins, sklearn max |diff| {chk}")
    for cell in sorted({r["cell"] for r in sp}):
        test = [t for t in meta if meta[t]["cell"] == cell]
        need = {group_of(meta[t]) for t in test}
        fs = fit_groups(samples, meta, exclude=set(test), groups=need)
        for g, f in fs.items():
            np.savez(out / map_name("loco", g, cell), kx=f["knots"][0], ky=f["knots"][1])
            rows.append({"fit": "loco", "cell": cell, "group": g, "fit_targets": len(f["tracks"]),
                         "n_bins": f["n_bins"], "knots": f["knots"][0].size,
                         "tracks": ",".join(f["tracks"]), "sklearn_maxabs": ""})
        R.log(f"loco {cell}: groups {sorted(fs)}")
    R.write_tsv(out / "fit_iso.tsv", ("fit", "cell", "group", "fit_targets", "n_bins", "knots",
                                      "tracks", "sklearn_maxabs"), rows)
    return 0


def _measures(xp, y) -> dict:
    from tools.t406.pefold_score import frozen_measures
    m = R.moments(xp, y)
    f = frozen_measures(xp, y)
    return {"n": m["n"], "r": m["r"], "s": m["s"], "offset": m["offset"], "r2_raw": m["r2_raw"],
            "mse": m["mse"], "mse1obs": f["mse1obs"], "gwspear": f["gwspear"]}


def cmd_apply(a):
    x, y = _bins(a.fair_raw, a.truth_cache, a.track)
    g = R.mark_group(a.assay, a.assay_class)
    grid = R.read_tsv(a.grid_sparse)
    fold = {r["track"] for r in R.read_tsv(a.fold_tracks)}
    if a.set == "pefold":
        set_, fit = "pefold", [r for r in grid if r["track"] not in fold]
        mp = Path(a.maps_dir) / map_name("fold", g)
    else:                                                  # leave-one-cell-type-out, all 43 sparse
        set_ = "sparse_loco"
        cells = {r["track"]: r["cell"] for r in R.read_tsv(a.targets_sparse)}
        fit = [r for r in grid if cells[r["track"]] != a.cell]
        mp = Path(a.maps_dir) / map_name("loco", g, a.cell)
    rf = R.fit_rho(fit, "fair")
    rho = rf[g]["rho"] if g in rf else 1.0
    base = {"set": set_, "track": a.track, "cell": a.cell, "assay": a.assay,
            "assay_class": a.assay_class, "group": g}
    rows = [{**base, "arm": "fair", "fit_targets": "", "slope": 1.0, **_measures(x, y)}]
    mx = float(x.mean())
    rows.append({**base, "arm": "fair_shrink", "fit_targets": rf.get(g, {}).get("n", 0), "slope": rho,
                 **_measures(mx + rho * (x - mx), y)})
    if mp.exists():
        z = np.load(mp)
        xi, nfit = iso_apply((z["kx"], z["ky"]), x), "map"
    else:
        xi, nfit = x, 0                                    # no fit target in the group: unchanged
    rows.append({**base, "arm": ARM, "fit_targets": nfit, "slope": "", **_measures(xi, y)})
    for r in rows:
        R.log(f"{r['arm']}: r {r['r']:.4f} r2 {r['r2_raw']:.4f} mse1obs {r['mse1obs']:.4f}")
    R.write_tsv(a.out, ROW_COLS, rows)
    return 0


# ---------------------------------------------------------------------------- collect (laptop)
def effects(pt: list[dict], set_: str, pairs=PAIRS) -> list[dict]:
    """Paired effects over all targets: mean raw R^2 (recipe.boot_mean), medians (paired_bootstrap)."""
    from tools.t406.common import paired_bootstrap
    key = {(r["track"], r["arm"]): r for r in pt if r["set"] == set_}
    tracks = sorted({r["track"] for r in pt if r["set"] == set_})
    out = []
    for cand, ref in pairs:
        ts = [t for t in tracks if (t, cand) in key and (t, ref) in key]
        for meas, stat in MEASURES:
            d = [float(key[(t, cand)][meas]) - float(key[(t, ref)][meas]) for t in ts]
            v, lo, hi = R.boot_mean(d) if stat == "mean" else paired_bootstrap(d)
            out.append({"set": set_, "candidate": cand, "reference": ref, "n": len(ts),
                        "measure": "gwcorr" if meas == "r" else meas, "stat": stat,
                        "value": v, "boot_lo": lo, "boot_hi": hi})
    return out


def arm_medians(pt: list[dict], set_: str) -> list[dict]:
    out = []
    for arm in ARMS:
        x = [r for r in pt if r["set"] == set_ and r["arm"] == arm]
        if x:
            out.append({"set": set_, "arm": arm, "n": len(x),
                        "mean_r2_raw": statistics.fmean(float(r["r2_raw"]) for r in x),
                        "median_gwcorr": statistics.median(float(r["r"]) for r in x),
                        "median_mse": statistics.median(float(r["mse"]) for r in x),
                        "median_mse1obs": statistics.median(float(r["mse1obs"]) for r in x)})
    return out


def gate(eff: list[dict], meds: list[dict], set_="pefold") -> dict:
    """Pre-registered: (1) mean raw R^2 gain vs fair, 95 % lo > 0; (2) median gwcorr difference lo >=
    -0.005; (3) median mse1obs of fair_iso <= fair's."""
    e = {x["measure"]: x for x in eff if x["set"] == set_ and x["candidate"] == ARM
         and x["reference"] == "fair"}
    m = {x["arm"]: x for x in meds if x["set"] == set_}
    p1 = e["r2_raw"]["boot_lo"] > 0
    p2 = e["gwcorr"]["boot_lo"] >= -0.005
    p3 = m[ARM]["median_mse1obs"] <= m["fair"]["median_mse1obs"]
    return {"r2": e["r2_raw"], "gwcorr": e["gwcorr"], "mse1obs_iso": m[ARM]["median_mse1obs"],
            "mse1obs_fair": m["fair"]["median_mse1obs"], "p1": p1, "p2": p2, "p3": p3,
            "verdict": "pass" if (p1 and p2 and p3) else "fail"}


def _ci(e, nd=3):
    return f"{e['value']:+.{nd}f} [{e['boot_lo']:+.{nd}f}, {e['boot_hi']:+.{nd}f}] (n {e['n']})"


def cmd_collect(a):
    pt = [r for p in sorted(Path(a.apply_dir).glob("*.tsv")) for r in R.read_tsv(p)]
    for r in pt:
        for k in ("r", "s", "offset", "r2_raw", "mse", "mse1obs", "gwspear"):
            r[k] = float(r[k])
    out = Path(a.out)
    R.write_tsv(out / "iso_per_target.tsv", ROW_COLS, pt)
    eff = effects(pt, "pefold") + effects(pt, "sparse_loco")
    R.write_tsv(out / "iso_effects.tsv", ("set", "candidate", "reference", "n", "measure", "stat",
                                          "value", "boot_lo", "boot_hi"), eff)
    meds = arm_medians(pt, "pefold") + arm_medians(pt, "sparse_loco")
    R.write_tsv(out / "iso_arms.tsv", ("set", "arm", "n", "mean_r2_raw", "median_gwcorr",
                                       "median_mse", "median_mse1obs"), meds)
    # second method: our fair and fair_shrink rows against the recipe round's analytic rows
    ref = {(r["set"], r["track"], r["arm"]): r for r in R.read_tsv(a.recipe_pt)}
    dev = {}
    for r in pt:
        q = ref.get((r["set"], r["track"], r["arm"]))
        if q is not None:
            for k in ("r", "r2_raw"):
                dev[(r["arm"], k)] = max(dev.get((r["arm"], k), 0.0), abs(r[k] - float(q[k])))
    n_p = len({r["track"] for r in pt if r["set"] == "pefold"})
    n_s = len({r["track"] for r in pt if r["set"] == "sparse_loco"})
    summ = [{"key": "pefold_targets", "value": n_p}, {"key": "sparse_loco_targets", "value": n_s}]
    summ += [{"key": f"check_maxabs_vs_recipe_{arm}_{k}", "value": f"{v:.3g}"}
             for (arm, k), v in sorted(dev.items())]
    g = gl = None
    if n_p == a.expected_pefold:
        g, gl = gate(eff, meds, "pefold"), gate(eff, meds, "sparse_loco")
        summ += [{"key": "gate_pefold_fair_iso", "value": g["verdict"]},
                 {"key": "gate_r2_gain_lo_gt_0", "value": "yes" if g["p1"] else "no"},
                 {"key": "gate_gwcorr_lo_ge_-0.005", "value": "yes" if g["p2"] else "no"},
                 {"key": "gate_median_mse1obs_not_higher", "value": "yes" if g["p3"] else "no"},
                 {"key": "same_rule_sparse_loco", "value": gl["verdict"]}]
    R.write_tsv(out / "iso_summary.tsv", ("key", "value"), summ)
    fits = R.read_tsv(a.fit_tsv)
    (out / "ISO.md").write_text(iso_md(eff, meds, summ, fits, g, gl))
    R.log(f"collect: {n_p} PE fold and {n_s} sparse targets")
    return 0


def iso_md(eff, meds, summ, fits, g, gl) -> str:
    def e(set_, c, r, m):
        return next(x for x in eff if x["set"] == set_ and x["candidate"] == c
                    and x["reference"] == r and x["measure"] == m)
    L = ["# Per-mark-group isotonic height calibration of the fair rendering (fair_iso)", "",
         "Rebuild: `bash runall.sh`. Tool: `tools/t406/iso.py`. Jobs: `JOBS.txt`. Every number below "
         "is copied by `iso.py collect` from a table in this folder.", "",
         "## Method", "",
         f"For each mark group (`recipe.mark_group`), g is the monotone non-decreasing map from the fair "
         f"-log10 p prediction to the truth -log10 p, fitted by pool-adjacent-violators on pooled scorer "
         f"bins. Each fit target gives {SUB_N:,} bins (seed {SEED}; equal weight per target). The fold "
         "fit excludes every paired-end fold track (with the overlap C25M21, C25M26). g is linear "
         "between knots and clipped outside the fitted range. The sparse cross-fit is "
         "leave-one-cell-type-out on all 43 sparse targets, as for fair_shrink. A group with no fit "
         "target leaves the track unchanged. fair_shrink is re-materialized here (same rho as the "
         "recipe round) so that mse1obs can be measured.", "",
         "| fit | group | fit targets | bins | knots | max abs diff vs sklearn |", "|---|---|---|---|---|---|"]
    for f in fits:
        if f["fit"] == "fold":
            L.append(f"| fold | {f['group']} | {f['fit_targets']} | {f['n_bins']} | {f['knots']} | "
                     f"{f['sklearn_maxabs'] or 'n/a'} |")
    L += ["", "Source: `fit_iso.tsv` (LOCO fits in the same table).", "",
          "## Gate (paired-end fold, pre-registered 2026-12-10 before results)", "",
          "fair_iso passes if (1) the mean raw R^2 gain vs fair has a paired-bootstrap 95 % interval "
          "above 0 (10,000 resamples, seed 0), (2) the median gwcorr difference has its lower bound at "
          "or above -0.005, and (3) the median mse1obs is not higher than fair's.", ""]
    if g is None:
        L.append("- Verdict: incomplete.")
    else:
        L += [f"- Verdict: **{g['verdict']}**.",
              f"- (1) mean raw R^2 gain: {_ci(g['r2'])}: {'pass' if g['p1'] else 'fail'}.",
              f"- (2) median gwcorr difference: {_ci(g['gwcorr'], 4)}: {'pass' if g['p2'] else 'fail'}.",
              f"- (3) median mse1obs {g['mse1obs_iso']:.3f} vs fair {g['mse1obs_fair']:.3f}: "
              f"{'pass' if g['p3'] else 'fail'}.",
              f"- Same rule on the sparse leave-one-cell-type-out cross-fit: {gl['verdict']} "
              f"(gain {_ci(gl['r2'])}; gwcorr {_ci(gl['gwcorr'], 4)}; mse1obs "
              f"{gl['mse1obs_iso']:.3f} vs {gl['mse1obs_fair']:.3f}).", "",
              "## fair_iso against fair_shrink (informational)", ""]
        for s in ("pefold", "sparse_loco"):
            L.append(f"- {s}: mean raw R^2 {_ci(e(s, ARM, 'fair_shrink', 'r2_raw'))}; median gwcorr "
                     f"{_ci(e(s, ARM, 'fair_shrink', 'gwcorr'), 4)}; median mse1obs "
                     f"{_ci(e(s, ARM, 'fair_shrink', 'mse1obs'))}.")
    L += ["", "## Arms", "", "| set | arm | n | mean raw R^2 | median gwcorr | median MSE | median mse1obs |",
          "|---|---|---|---|---|---|---|"]
    for m in meds:
        L.append(f"| {m['set']} | {m['arm']} | {m['n']} | {m['mean_r2_raw']:.3f} | "
                 f"{m['median_gwcorr']:.4f} | {m['median_mse']:.3f} | {m['median_mse1obs']:.3f} |")
    L += ["", "Source: `iso_arms.tsv`, `iso_effects.tsv`.", "", "## Checks", ""]
    L += [f"- {s['key']}: {s['value']}" for s in summ if str(s["key"]).startswith("check_")]
    return "\n".join(L) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sample")
    for k in ("--track", "--fair-raw", "--truth-cache", "--out"):
        s.add_argument(k, required=True)
    s = sub.add_parser("fit")
    for k in ("--sub-dir", "--targets-sparse", "--targets-pefold", "--out-dir"):
        s.add_argument(k, required=True)
    s = sub.add_parser("apply")
    for k in ("--set", "--track", "--assay", "--assay-class", "--cell", "--fair-raw", "--truth-cache",
              "--maps-dir", "--grid-sparse", "--fold-tracks", "--targets-sparse", "--out"):
        s.add_argument(k, required=True)
    s = sub.add_parser("collect")
    for k in ("--apply-dir", "--fit-tsv", "--recipe-pt", "--out"):
        s.add_argument(k, required=True)
    s.add_argument("--expected-pefold", type=int, default=14)
    a = p.parse_args(argv)
    return {"sample": cmd_sample, "fit": cmd_fit, "apply": cmd_apply, "collect": cmd_collect}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
