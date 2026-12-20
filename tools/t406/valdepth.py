#!/usr/bin/env python3
"""t406 F2: the validation board against the blind board, same entry protocol (read-only re-analysis).

Questions: (1) which validation entries rank high, and with what covariates (own depth, observed
control) or the fair protocol; (2) for the fair protocol, why the validation rank (of 11) differs
from the blind rank (of 26): the field, the entry's height relative to a fixed baseline (the
organizers' Average), the target depth, or the truth's tail.

No scoring is redone. Inputs are the bootstrap score rows each entry already has (score_ext.py /
score_entry.py), the published bootstrap rows (MOESM2, MOESM4: 25 final entrants on blind; MOESM6:
10 round-1 entrants on validation) and the board files. Ranking = eic_score.global_ranks, the
organizers' statistic as board_stats.py calls it.

  python tools/t406/valdepth.py --cache <dir from runall.sh> --blindset <results/t406/blindset>
      --tracks <results/t406/tracks.tsv> --out <results/t406/valdepth>
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import rankdata, spearmanr

REPO = Path(__file__).resolve().parents[2]
# `tools`, not `tools/onion_eval`: the latter puts its ladder.py on sys.path as a top-level
# `ladder`, which shadows the tools/t118 `ladder` package that minicandi.contract imports.
sys.path.insert(0, str(REPO / "tools"))
from onion_eval import eic_score as E  # noqa: E402

M9 = E.MEASURES9
M8 = [m for m in M9 if m != "msevar"]          # MOESM6 msevar is not reproduced (score_entry.py)
HIB = E.HIGHER_IS_BETTER
SQUARED = [m for m in M9 if m not in HIB]
ME = "miniCANDI"
FAIR_DEPTH = 50e6

# Teams that entered both the round-1 validation board (MOESM6 name) and the final blind board
# (eic_score.TEAMS name). KKT has two round-1 models; model_1 is taken (stated in REPORT.md).
SHARED = {"BrokenNodes": "BrokenNodes",
          "Hongyang_Li_and_Yuanfang_Guan": "Hongyang Li and Yuanfang Guan",
          "KKT-ENCODE-Impute-model_1": "KKT-ENCODE-Impute",
          "LiPingChun": "LiPingChun",
          "Average": "Average",
          "Avocado_p0": "Avocado"}

# entry key -> (cache folder, boards, what it is)
ENTRIES = {
    "val_t390_depthcap": ("val_t390cap", ["validation"],
                          "t390 final model, dense inputs, own covariates, own depth capped at 20 M, observed control"),
    "val_floor": ("val_floor", ["validation"],
                  "observed target reads (no model), own depth uncapped, observed control"),
    "val_t401_dense_own": ("val_dense", ["validation"],
                           "t401 seed 0, dense inputs, own covariates, own depth, observed control"),
    "val_t401_sparse_own": ("val_s1", ["validation"],
                            "t401 seed 0, sparse inputs, own covariates, own depth, observed control"),
    "val_t401_sparse_fair": ("val_fair", ["validation"],
                             "t401 seed 0, sparse inputs, fair protocol (class-typical covariates, 50 M, predicted control)"),
    "blind_t401_own_cap50M": ("blind_own", ["moesm2", "moesm4"],
                              "t401 seed 0, own covariates with depth capped at 50 M, observed control"),
    "blind_t401_fair": ("blind_fair", ["moesm2", "moesm4"],
                        "t401 seed 0, fair protocol (class-typical covariates, 50 M, predicted control)"),
}
FAIR = {"validation": "val_t401_sparse_fair", "moesm2": "blind_t401_fair", "moesm4": "blind_t401_fair"}


def read_tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([f"{x:.6g}" if isinstance(x, float) else x for x in r])


def boot_median(d, n_boot=10_000, seed=0):
    """(median, 2.5 %, 97.5 %) of the median over n_boot resamples of the experiments (rule NOISE)."""
    d = np.asarray(d, np.float64)
    d = d[~np.isnan(d)]
    if d.size == 0:
        return float("nan"), float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    meds = np.median(d[rng.integers(0, d.size, size=(n_boot, d.size))], axis=1)
    lo, hi = np.percentile(meds, [2.5, 97.5])
    return float(np.median(d)), float(lo), float(hi)


def boot_spearman(x, y, n_boot=10_000, seed=0):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~(np.isnan(x) | np.isnan(y))
    x, y = x[ok], y[ok]
    rho = float(spearmanr(x, y)[0])
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(n_boot):
        i = rng.integers(0, x.size, x.size)
        r = spearmanr(x[i], y[i])[0]
        if not np.isnan(r):
            bs.append(r)
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return rho, float(lo), float(hi), int(x.size)


# ------------------------------------------------------------------------------------- loading
def load_published(cache):
    pub = {}
    for board, name in (("moesm2", "MOESM2"), ("moesm4", "MOESM4")):
        rows = []
        with open(cache / "pub" / f"13059_2023_2915_{name}_ESM.csv") as fh:
            for r in csv.DictReader(fh):
                d = dict(team_id=E.TEAM_NAME[int(r["team_id"])], cell=r["cell"], assay=r["assay"],
                         bootstrap_id=int(r["bootstrap_id"]))
                d.update({m: float(r[m]) for m in M9})
                rows.append(d)
        pub[board] = rows
    rows = []
    with open(cache / "pub" / "13059_2023_2915_MOESM6_ESM.csv") as fh:
        for r in csv.DictReader(fh):
            d = dict(team_id=r["team"], cell=r["cell_id"], assay=r["assay_id"], bootstrap_id=int(r["bootstraip_id"]))
            d.update({m: float(r[m]) for m in M9})
            rows.append(d)
    pub["validation"] = rows
    return pub


def load_entry(cache, folder, board):
    """(bootstrap rows, {exp: all23 row}, {exp: nmse})."""
    boots, all23 = [], {}
    for f in sorted((cache / folder / "scores").glob(f"{board}_C*M*.tsv")):
        for r in E.read_score_rows(f):
            if r["chrom_set"] == "all23":
                all23[r["experiment"]] = r
            elif r["chrom_set"].startswith("boot"):
                boots.append(dict({m: r[m] for m in M9}, team_id=ME, cell=r["experiment"][:3],
                                  assay=r["experiment"][3:], bootstrap_id=int(r["chrom_set"][4:])))
    nmse = {}
    if board == "validation":
        for r in read_tsv(cache / folder / "board_validation.tsv"):
            if r["measure"] == "nmse" and r["value"] not in ("", "nan"):
                nmse[r["experiment"]] = float(r["value"])
    else:
        for r in read_tsv(cache / folder / "nmse.tsv"):
            if r["board"] == board:
                nmse[r["experiment"]] = float(r["nmse"])
    return boots, all23, nmse


# ------------------------------------------------------------------------------------- analyses
def positions(pub, entries, out):
    """Board position of each entry (full field and shared-team field) and of the Average."""
    rows = []
    for key, (folder, boards, what) in ENTRIES.items():
        for board in boards:
            boots = entries[(key, board)][0]
            for field in ("full", "shared"):
                p = pub[board]
                if field == "shared":
                    keep = set(SHARED) if board == "validation" else set(SHARED.values())
                    p = [r for r in p if r["team_id"] in keep]
                for meas_name, meas in (("all", M8 if board == "validation" else M9), ("no_msevar", M8)):
                    if board == "validation" and meas_name == "no_msevar":
                        continue
                    g = E.global_ranks(p + boots, meas)
                    me = [x for x in g if x["team_id"] == ME][0]
                    av = [x for x in g if x["team_id"] == "Average"][0]
                    n_exp = len({(r["cell"], r["assay"]) for r in boots})
                    rows.append([key, board, field, meas_name, me["position"], len(g), me["score_mean"],
                                 av["position"], av["score_mean"], n_exp, what])
    # the Average among the published field alone (no entry of ours)
    for board in ("validation", "moesm2", "moesm4"):
        meas = M8 if board == "validation" else M9
        g = E.global_ranks(pub[board], meas)
        av = [x for x in g if x["team_id"] == "Average"][0]
        rows.append(["(published field only)", board, "full", "all", "", len(g), "", av["position"],
                     av["score_mean"], "", "Average's position among the published entrants"])
    write(out / "positions.tsv", ["entry", "board", "field", "measures", "position", "n_teams", "score_mean",
                                  "average_position", "average_score_mean", "n_scored_experiments", "protocol"],
          rows)
    return rows


def per_experiment(pub, boots, meas):
    """{exp: {measure: dict(rank pct of ours, rank pct of Average among the others, ours, Average,
    median entrant)}} as means over bootstraps."""
    by = {}
    for r in pub:
        by.setdefault((r["cell"] + r["assay"], r["bootstrap_id"]), []).append(r)
    acc = {}
    for r in boots:
        e = r["cell"] + r["assay"]
        field = by.get((e, r["bootstrap_id"]))
        if not field:
            continue
        n = len(field)
        av = [x for x in field if x["team_id"] == "Average"][0]
        others = [x for x in field if x["team_id"] != "Average"]
        d = acc.setdefault(e, {m: [] for m in meas})
        for m in meas:
            v = np.array([x[m] for x in field] + [r[m]], np.float64)
            rk = (rankdata(-v, "average") if m in HIB else rankdata(v, "average"))[-1]
            vo = np.array([x[m] for x in others] + [av[m]], np.float64)
            rka = (rankdata(-vo, "average") if m in HIB else rankdata(vo, "average"))[-1]
            d[m].append(((rk - 1) / n, (rka - 1) / (n - 1), r[m], av[m], float(np.median([x[m] for x in field]))))
    res = {}
    for e, d in acc.items():
        res[e] = {m: tuple(float(np.mean([t[i] for t in d[m]])) for i in range(5)) for m in meas}
    return res


def measures_table(pub, entries, out):
    rows = []
    per = {}
    for board, key in FAIR.items():
        meas = M8 if board == "validation" else M9
        pe = per_experiment(pub[board], entries[(key, board)][0], meas)
        per[board] = pe
        for m in meas:
            ours = [pe[e][m][0] for e in pe]
            avg = [pe[e][m][1] for e in pe]
            if m in HIB:
                rel = [pe[e][m][2] - pe[e][m][3] for e in pe]
                rel_med = [pe[e][m][3] - pe[e][m][4] for e in pe]
            else:
                rel = [math.log2(pe[e][m][2] / pe[e][m][3]) for e in pe]
                rel_med = [math.log2(pe[e][m][3] / pe[e][m][4]) for e in pe]
            a, alo, ahi = boot_median(rel)
            b, blo, bhi = boot_median(rel_med)
            rows.append([board, key, m, len(pe), float(np.median(ours)), float(np.median(avg)),
                         a, alo, ahi, b, blo, bhi])
    write(out / "measures_fair.tsv",
          ["board", "entry", "measure", "n", "median_rank_pct_ours", "median_rank_pct_average",
           "ours_vs_average", "lo", "hi", "average_vs_median_entrant", "lo2", "hi2"], rows)
    return per, rows


def height_table(pub, entries, per, depth, cls, out):
    """Per experiment: nMSE of ours, approximate nMSE of the Average and of the median entrant
    (bootstrap-mean mse / var(truth), with var(truth) = our all23 mse / our nMSE), depth."""
    rows = []
    for board, key in FAIR.items():
        _, all23, nmse = entries[(key, board)]
        pe = per[board]
        for e in sorted(pe):
            if e not in nmse or e not in all23:
                continue
            var = all23[e]["mse"] / nmse[e]
            ours_b, av_b, med_b = pe[e]["mse"][2], pe[e]["mse"][3], pe[e]["mse"][4]
            dep = depth.get((board, e), float("nan"))
            rows.append([board, e, e[3:], cls.get(e, ""), nmse[e], ours_b / var, av_b / var, med_b / var, var,
                         pe[e]["mse1obs"][2] / pe[e]["mse1obs"][3], pe[e]["gwcorr"][2], pe[e]["gwcorr"][3],
                         dep, math.log2(FAIR_DEPTH / dep) if dep == dep else float("nan")])
    write(out / "height_fair.tsv",
          ["board", "experiment", "assay", "assay_class", "nmse_ours_all23", "nmse_ours_boot", "nmse_average_boot",
           "nmse_median_entrant_boot", "var_truth", "mse1obs_ratio_ours_over_average", "gwcorr_ours",
           "gwcorr_average", "store_depth_reads", "log2_50M_over_depth"], rows)
    summ = []
    for board in FAIR:
        R = [r for r in rows if r[0] == board]
        col = lambda i: [r[i] for r in R]  # noqa: E731
        for name, i in (("nmse_ours_all23", 4), ("nmse_ours_boot", 5), ("nmse_average_boot", 6),
                        ("nmse_median_entrant_boot", 7), ("mse1obs_ratio_ours_over_average", 9),
                        ("gwcorr_ours", 10), ("gwcorr_average", 11), ("store_depth_reads", 12),
                        ("abs_log2_50M_over_depth", None)):
            v = np.abs(col(13)) if i is None else np.array(col(i), float)
            m, lo, hi = boot_median(v)
            summ.append([board, name, len(R), m, lo, hi, int(np.sum(v > 1)) if name.startswith("nmse") else ""])
        lr = [math.log2(r[5] / r[6]) for r in R]
        m, lo, hi = boot_median(lr)
        summ.append([board, "log2_nmse_ours_over_average", len(R), m, lo, hi, int(np.sum(np.array(lr) > 0))])
        rho = boot_spearman([math.log10(r[12]) for r in R], lr)
        summ.append([board, "spearman_log2ratio_vs_log10_depth", rho[3], rho[0], rho[1], rho[2], ""])
        rho = boot_spearman([math.log10(r[12]) for r in R], [math.log10(r[4]) for r in R])
        summ.append([board, "spearman_log10_nmse_ours_vs_log10_depth", rho[3], rho[0], rho[1], rho[2], ""])
    # set contrast: blind median minus validation median, independent resamples of each set
    rng = np.random.default_rng(0)
    for name, f in (("log2_nmse_ours_over_average", lambda r: math.log2(r[5] / r[6])),
                    ("log2_mse1obs_ours_over_average", lambda r: math.log2(r[9]))):
        v = np.array([f(r) for r in rows if r[0] == "validation"])
        for board in ("moesm2", "moesm4"):
            b = np.array([f(r) for r in rows if r[0] == board])
            mv = np.median(v[rng.integers(0, v.size, (10_000, v.size))], axis=1)
            mb = np.median(b[rng.integers(0, b.size, (10_000, b.size))], axis=1)
            lo, hi = np.percentile(mb - mv, [2.5, 97.5])
            summ.append([f"{board}_minus_validation", name, f"{b.size},{v.size}",
                         float(np.median(b) - np.median(v)), float(lo), float(hi), ""])
    write(out / "height_fair_summary.tsv", ["board", "quantity", "n", "median_or_rho", "lo", "hi", "n_above_1_or_0"],
          summ)
    return rows, summ


def depth_table(cache, blindset, tracks, out):
    """Store depth of the target experiment (our reads; not the truth's own depth) per set, and the
    depth each validation entry fed or used."""
    depth, cls = {}, {}
    for r in read_tsv(cache / "val_s1" / "covariates.tsv"):
        depth[("validation", r["track"])] = float(r["depth_reads"])
        cls[r["track"]] = r["assay_class"]
    tp = read_tsv(blindset / "targets_pooled.tsv")
    for r in tp:
        if r["set"] == "blind_moesm2" and r["log10_depth_reads"] not in ("", "nan"):
            for b in ("moesm2", "moesm4"):
                depth[(b, r["track"])] = 10 ** float(r["log10_depth_reads"])
            cls[r["track"]] = r["assay_class"]
    for r in read_tsv(tracks):
        cls.setdefault(r["track"], r["assay_class"])
    cap = {r["track"]: float(r["depth_reads"]) for r in read_tsv(cache / "val_t390cap" / "cov.tsv")}
    fed = {}
    for key, folder in (("val_t401_sparse_own", "val_s1"), ("val_t401_sparse_fair", "val_fair"),
                        ("blind_t401_own_cap50M", "blind_own"), ("blind_t401_fair", "blind_fair")):
        for r in read_tsv(cache / folder / "covariates.tsv"):
            ctl = r["control"]
            kind = "none" if ctl in ("", "none") else ("predicted" if "/pred/control/" in ctl else "observed")
            fed[(key, r["track"])] = (float(r["depth_reads"]), kind)
    rows = []
    for (b, t), d in sorted(depth.items()):
        if b == "moesm4":
            continue
        s = "validation" if b == "validation" else "blind"
        own = fed.get(("val_t401_sparse_own" if s == "validation" else "blind_t401_own_cap50M", t), ("", ""))
        fr = fed.get(("val_t401_sparse_fair" if s == "validation" else "blind_t401_fair", t), ("", ""))
        c = cap.get(t, float("nan")) if s == "validation" else float("nan")
        t390 = min(c, 20e6) if (s == "validation" and cls.get(t, "").endswith("histone") and c == c) else c
        rows.append([s, t, cls.get(t, ""), d, own[0], own[1], t390, fr[0], fr[1]])
    write(out / "depth.tsv", ["set", "track", "assay_class", "store_depth_reads", "own_entry_depth_fed",
                              "own_entry_control", "t390_depthcap_depth_used", "fair_depth_fed", "fair_control"], rows)
    summ = []
    for s in ("validation", "blind"):
        d = np.array([r[3] for r in rows if r[0] == s])
        q = np.percentile(d, [10, 25, 50, 75, 90])
        summ.append([s, len(d), *[float(x) / 1e6 for x in q], int(np.sum(d > 50e6)), int(np.sum(d < 20e6)),
                     float(np.median(np.abs(np.log2(50e6 / d))))])
    write(out / "depth_summary.tsv", ["set", "n", "q10_M", "q25_M", "median_M", "q75_M", "q90_M", "n_above_50M",
                                      "n_below_20M", "median_abs_log2_50M_over_depth"], summ)
    return depth, cls, rows, summ


def truth_tail(blindset, out):
    """Truth-track tail statistics, validation (official truth) against the MOESM2 blind truth."""
    tp = read_tsv(blindset / "targets_pooled.tsv")
    rows = []
    for s in ("validation", "blind_moesm2"):
        R = [r for r in tp if r["set"] == s]
        for q in ("truth_mean", "truth_max", "truth_top1_share", "truth_var_share_top001", "average_gwcorr"):
            v = np.array([float(r[q]) for r in R if r[q] not in ("", "nan")])
            m, lo, hi = boot_median(v)
            rows.append([s, q, v.size, m, lo, hi])
    write(out / "truth_tail.tsv", ["set", "quantity", "n", "median", "lo", "hi"], rows)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cache", required=True)
    ap.add_argument("--blindset", required=True)
    ap.add_argument("--tracks", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    cache, out = Path(a.cache), Path(a.out)
    pub = load_published(cache)
    entries = {(k, b): load_entry(cache, f, b) for k, (f, bs, _) in ENTRIES.items() for b in bs}
    pos = positions(pub, entries, out)
    for r in pos:
        if r[2] == "full" and r[3] == "all":
            print("position", r[0], r[1], r[4], "of", r[5])
    depth, cls, _, dsum = depth_table(cache, Path(a.blindset), Path(a.tracks), out)
    per, _ = measures_table(pub, entries, out)
    height_table(pub, entries, per, depth, cls, out)
    truth_tail(Path(a.blindset), out)
    print("wrote", ", ".join(sorted(p.name for p in out.glob("*.tsv"))))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
