#!/usr/bin/env python3
"""Rank-loss attribution of the miniCANDI EIC entries (t406, read-only analysis).

Which EIC measures cost the entry the most leaderboard position, scale (the seven squared-error
measures) or shape (gwcorr, gwspear)? Counterfactuals replace the entry's value of one measure (or
group) in every (experiment, bootstrap) by the median or the best published entrant's value there,
then rerun the organizers' leaderboard (eic_score.global_ranks, the code board_stats.py calls).

  python rankloss.py <code> <pub dir> <blind entry dir> <val entry dir> <tracks.tsv> <tracks_sparse.tsv> <out>

<code>        tools/ of Nibi /scratch/mforooz/t399/entry/code (onion_eval/eic_score.py)
<pub dir>     13059_2023_2915_MOESM{2,4,6}_ESM.csv (Nibi /project/def-maxwl/mforooz/ONION/eic/published)
<blind dir>   board_moesm{2,4}.tsv, nmse.tsv, scores/ of Nibi /scratch/mforooz/t399/entry/blind_t401_seed0_cap50M
<val dir>     board_validation.tsv, scores/ of Fir /scratch/mforooz/t406/entry/val_t401_seed0_sparse
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

code, pubd, blind, val, tracks, tracks_sp, out = (Path(a) for a in sys.argv[1:8])
sys.path.insert(0, str(code / "onion_eval"))
import eic_score as E  # noqa: E402

M9 = E.MEASURES9
SCALE = ["mse", "mseprom", "msegene", "mseenh", "msevar", "mse1obs", "mse1imp"]
SHAPE = ["gwcorr", "gwspear"]
HIB = E.HIGHER_IS_BETTER
ME = (-1, "entry")   # entry team id: int on MOESM2/4 (as board_stats.py), str on MOESM6
out.mkdir(parents=True, exist_ok=True)


def read_tsv(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


assay_name = {}
for p in (tracks, tracks_sp):
    for r in read_tsv(p):
        assay_name[r["assay_code"]] = (r["assay_name"], r["assay_class"])


def load_board(board):
    """published rows, entry boot rows, measures, n+1 per experiment group."""
    if board == "validation":
        pub = []
        with open(pubd / "13059_2023_2915_MOESM6_ESM.csv") as fh:
            for r in csv.DictReader(fh):
                d = dict(team_id=r["team"], cell=r["cell_id"], assay=r["assay_id"],
                         bootstrap_id=int(r["bootstraip_id"]))
                d.update({m: float(r[m]) for m in M9})
                pub.append(d)
        files = sorted((val / "scores").glob("validation_C*M*.tsv"))
        meas = [m for m in M9 if m != "msevar"]
    else:
        name = {"moesm2": "13059_2023_2915_MOESM2_ESM.csv", "moesm4": "13059_2023_2915_MOESM4_ESM.csv"}[board]
        pub = _read_pub(pubd / name)
        files = sorted((blind / "scores").glob(f"{board}_C*M*.tsv"))
        meas = M9
    mine = []
    for f in files:
        for r in E.read_score_rows(f):
            if r["chrom_set"].startswith("boot"):
                mine.append(dict(r, team_id=ME[board == "validation"], cell=r["experiment"][:3], assay=r["experiment"][3:],
                                 bootstrap_id=int(r["chrom_set"][4:])))
    return pub, mine, meas


def _read_pub(path):   # eic_score.read_published without the sha256 pin (the pinned copy was pulled as is)
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh):
            d = dict(team_id=int(r["team_id"]), cell=r["cell"], assay=r["assay"], bootstrap_id=int(r["bootstrap_id"]))
            d.update({m: float(r[m]) for m in M9})
            rows.append(d)
    return rows


def position(pub, mine, meas):
    g = E.global_ranks(pub + mine, meas)
    d = [x for x in g if x["team_id"] in ME][0]
    return d["position"], d["rank_stat"], d["score_mean"], len(g)


def groups(pub):
    by = {}
    for r in pub:
        by.setdefault((r["cell"] + r["assay"], r["bootstrap_id"]), []).append(r)
    return by


def replace(mine, by, measures, how, only_exps=None):
    """entry rows with `measures` set to the median ('median') or best ('best') published value."""
    new = []
    for r in mine:
        e = r["cell"] + r["assay"]
        r = dict(r)
        if only_exps is None or e in only_exps:
            for m in measures:
                v = np.array([x[m] for x in by[(e, r["bootstrap_id"])]])
                if how == "median":
                    r[m] = float(np.median(v))
                elif how == "median_if_better":   # only where the median entrant beats the entry
                    md_ = float(np.median(v))
                    r[m] = max(r[m], md_) if m in HIB else min(r[m], md_)
                else:   # strictly better than the best entrant: rank 1
                    r[m] = float(v.max() + 1e-9 * abs(v.max())) if m in HIB else float(v.min() - 1e-9 * abs(v.min()))
        new.append(r)
    return new


def per_cell_ranks(pub, mine, meas, by):
    """per (experiment, boot): entry rank per measure among n, combined rank, squashed score."""
    res = []
    for r in mine:
        e = r["cell"] + r["assay"]
        sub = by[(e, r["bootstrap_id"])] + [r]
        n = len(sub)
        rk = {}
        for m in meas:
            v = np.array([x[m] for x in sub], np.float64)
            rk[m] = float((rankdata(-v, "average") if m in HIB else rankdata(v, "average"))[-1])
        comb = float(E.combined_ranks(sub, meas)[-1])
        res.append(dict(exp=e, assay=r["assay"], boot=r["bootstrap_id"], n=n, comb=comb,
                        sq=min(0.5, comb / (n + 1)), **{f"rk_{m}": rk[m] for m in meas}))
    return res


def fmt(x, nd=3):
    return f"{x:.{nd}f}" if isinstance(x, float) else str(x)


def write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


md = []
oracle = []
for board in ("moesm2", "moesm4", "validation"):
    pub, mine, meas = load_board(board)
    by = groups(pub)
    base = position(pub, mine, meas)
    cells = per_cell_ranks(pub, mine, meas, by)
    n = cells[0]["n"]
    exps = sorted({c["exp"] for c in cells})
    n_sat = sum(c["sq"] >= 0.5 for c in cells)

    # table 1: per measure
    loss = {m: float(np.mean([np.log(c[f"rk_{m}"]) for c in cells])) for m in meas}
    tot = sum(loss.values())
    t1 = []
    for m in meas:
        per_exp = [np.mean([c[f"rk_{m}"] for c in cells if c["exp"] == e]) for e in exps]
        lr = float(np.mean([np.log(c[f"rk_{m}"] / (n + 1)) for c in cells]))
        pm = position(pub, replace(mine, by, [m], "median"), meas)
        pi = position(pub, replace(mine, by, [m], "median_if_better"), meas)
        pb = position(pub, replace(mine, by, [m], "best"), meas)
        t1.append([board, m, "shape" if m in SHAPE else "scale", fmt(float(np.median(per_exp)), 1),
                   fmt(lr), fmt(loss[m] / tot), base[0], pm[0], base[0] - pm[0], pi[0], base[0] - pi[0],
                   pb[0], base[0] - pb[0]])
    for gname, gm in (("scale_all7", [m for m in SCALE if m in meas]), ("shape_both", SHAPE),
                      ("all", meas)):
        pm = position(pub, replace(mine, by, gm, "median"), meas)
        pi = position(pub, replace(mine, by, gm, "median_if_better"), meas)
        pb = position(pub, replace(mine, by, gm, "best"), meas)
        sh = sum(loss[m] for m in gm) / tot
        t1.append([board, gname, "group", "", "", fmt(sh), base[0], pm[0], base[0] - pm[0], pi[0], base[0] - pi[0],
                   pb[0], base[0] - pb[0]])
    write(out / f"by_measure_{board}.tsv",
          ["board", "measure", "kind", "median_rank_over_experiments", "mean_log_rank_over_n_plus_1",
           "share_of_log_rank_loss_vs_rank1", "position_now", "position_if_median_entrant",
           "gain_median", "position_if_median_where_better", "gain_median_where_better",
           "position_if_rank1", "gain_rank1"], t1)

    # table 2: per assay
    t2 = []
    tot_ex = sum(c["sq"] - 1 / (n + 1) for c in cells)
    for a in sorted({c["assay"] for c in cells}):
        cs = [c for c in cells if c["assay"] == a]
        ea = sorted({c["exp"] for c in cs})
        sc = float(np.mean([np.mean([np.log(c[f"rk_{m}"]) for m in meas if m in SCALE]) for c in cs]))
        sh = float(np.mean([np.mean([np.log(c[f"rk_{m}"]) for m in SHAPE]) for c in cs]))
        p_sc = position(pub, replace(mine, by, [m for m in SCALE if m in meas], "median", set(ea)), meas)[0]
        p_sh = position(pub, replace(mine, by, SHAPE, "median", set(ea)), meas)[0]
        p_all = position(pub, replace(mine, by, meas, "best", set(ea)), meas)[0]
        t2.append([board, a, assay_name.get(a, ("?", "?"))[0], assay_name.get(a, ("?", "?"))[1], len(ea),
                   fmt(float(np.mean([c["comb"] for c in cs])), 1), fmt(float(np.mean([c["sq"] for c in cs]))),
                   fmt(sum(c["sq"] - 1 / (n + 1) for c in cs) / tot_ex), fmt(float(np.exp(sc)), 1),
                   fmt(float(np.exp(sh)), 1), base[0], p_sc, p_sh, p_all])
    write(out / f"by_assay_{board}.tsv",
          ["board", "assay", "assay_name", "assay_class", "n_experiments", "mean_combined_rank",
           "mean_squashed_score", "share_of_excess_score", "geomean_rank_scale7", "geomean_rank_shape2",
           "position_now", "position_if_scale_to_median_here", "position_if_shape_to_median_here",
           "position_if_rank1_all_measures_here"], t2)

    # table 3: per experiment, scale vs shape signature
    t3 = []
    for e in exps:
        cs = [c for c in cells if c["exp"] == e]
        rsc = float(np.exp(np.mean([np.log(c[f"rk_{m}"]) for c in cs for m in meas if m in SCALE])))
        rsh = float(np.exp(np.mean([np.log(c[f"rk_{m}"]) for c in cs for m in SHAPE])))
        mid = (n + 1) / 2
        sig = ("both_good" if rsc <= mid and rsh <= mid else "scale_only" if rsh <= mid else
               "shape_only" if rsc <= mid else "both_bad")
        t3.append([board, e, e[3:], fmt(float(np.mean([c["comb"] for c in cs])), 1), fmt(rsc, 1), fmt(rsh, 1), sig])
    # nmse / gwcorr / affine-oracle nmse on the all23 rows
    if board == "validation":
        brd = read_tsv(val / "board_validation.tsv")
        nm = {r["experiment"]: float(r["value"]) for r in brd if r["measure"] == "nmse"}
    else:
        brd = read_tsv(blind / f"board_{board}.tsv")
        nm = {r["experiment"]: float(r["nmse"]) for r in read_tsv(blind / "nmse.tsv") if r["board"] == board}
    a23 = {(r["experiment"], r["measure"]): r for r in brd}
    for row in t3:
        e = row[1]
        g = a23.get((e, "gwcorr"))
        mse = a23.get((e, "mse"))
        r_ = float(g["value"]) if g else float("nan")
        nme = nm.get(e, float("nan"))
        aff_mse = float(mse["value"]) * (1 - r_ ** 2) / nme if mse and nme == nme else float("nan")
        best = float(mse["best_entrant"]) if mse and mse["best_entrant"] else float("nan")
        med = float(mse["median_entrant"]) if mse and mse["median_entrant"] else float("nan")
        where = ("nan" if aff_mse != aff_mse or best != best else "<=best" if aff_mse <= best else
                 "<=median" if aff_mse <= med else ">median")
        row += [fmt(r_), g["median_entrant"] if g else "", fmt(nme), fmt(1 - r_ ** 2), fmt(aff_mse, 4),
                mse["value"] if mse else "", mse["median_entrant"] if mse else "", mse["best_entrant"] if mse else "", where]
    write(out / f"by_experiment_{board}.tsv",
          ["board", "experiment", "assay", "mean_combined_rank", "geomean_rank_scale7", "geomean_rank_shape2",
           "signature", "gwcorr_all23", "gwcorr_median_entrant", "nmse", "oracle_affine_nmse_1_minus_r2",
           "oracle_affine_mse", "mse", "mse_median_entrant", "mse_best_entrant", "oracle_affine_mse_vs_entrants"], t3)
    # oracle-affine sensitivity (uses blind truth through nmse: a ceiling, never a protocol number).
    # f_e = (1 - r^2) / nmse = best affine mse / current mse on all23; applied per bootstrap to mse
    # only (exact on all23 for mse), or to all seven squared-error measures (assumes each falls by f_e).
    f = {}
    for e in exps:
        g = a23.get((e, "gwcorr"))
        if g and nm.get(e) == nm.get(e):
            f[e] = min(1.0, (1 - float(g["value"]) ** 2) / nm[e])
    sc7 = [m for m in SCALE if m in meas]
    # half: f' = (1 + f) / 2, half of the oracle's reduction (a fix that recovers half the affine gain)
    for tag, ms, half in (("mse_only", ["mse"], 0), ("mse_prom_gene_enh", ["mse", "mseprom", "msegene", "mseenh"], 0),
                          ("all_scale", sc7, 0), ("all_scale_half_gain", sc7, 1),
                          ("mse_prom_gene_enh_half_gain", ["mse", "mseprom", "msegene", "mseenh"], 1)):
        new = []
        for r in mine:
            r = dict(r)
            e = r["cell"] + r["assay"]
            fe = f.get(e, 1.0)
            fe = (1 + fe) / 2 if half else fe
            for m in ms:
                r[m] = r[m] * fe
            new.append(r)
        p = position(pub, new, meas)
        oracle.append([board, tag, base[0], p[0], f"{p[2]:.6g}", fmt(float(np.median(list(f.values()))))])
    sigc = {s: sum(r[6] == s for r in t3) for s in ("both_good", "scale_only", "shape_only", "both_bad")}
    where = {s: sum(r[-1] == s for r in t3) for s in ("<=best", "<=median", ">median")}
    md.append([board, base, n, len(exps), n_sat, len(cells), sigc, where])

write(out / "baseline.tsv", ["board", "position", "rank_stat", "score_mean", "n_teams", "n_per_experiment",
                             "n_experiments", "cells_saturated_at_0.5", "n_cells", "signatures", "oracle_affine_mse"],
      [[b, p[0], p[1], f"{p[2]:.6g}", p[3], n, ne, s, nc, sg, w] for b, p, n, ne, s, nc, sg, w in md])
write(out / "oracle_affine.tsv", ["board", "scaled_measures", "position_now", "position_oracle_affine",
                                   "score_mean_oracle_affine", "median_factor_f"], oracle)
print((out / "baseline.tsv").read_text())
print((out / "oracle_affine.tsv").read_text())
