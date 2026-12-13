"""Paired per-target comparison of one retrain arm against the S1 sparse entry (val_t401_seed0_sparse).

    python compare_vs_sparse.py <arm> <arm_board.tsv> <arm_decomposition.tsv> \
        <baseline_board.tsv> <baseline_decomposition.tsv> <out.tsv>

Measures: gwcorr and gwspear (board_validation.tsv, raw track), r_mu_obs (decomposition_val.tsv).
Higher is better for all three. Pass "-" as <arm_decomposition.tsv> to skip r_mu_obs (its
decomposition job, /scratch/mforooz/t406/arm_rmuobs/<arm>/, not finished yet). Interval: the paired bootstrap of tools/t406/common.paired_bootstrap
(median of per-target deltas, 10,000 resamples, seed 0, 2.5/97.5 %), copied here because the exp
branch does not carry tools/t406. Sets: all 43 targets and the 42 outside C25M21 (the one target
that reads a t403-changed row). Verdict rule, fixed before any arm number was read:
pass when boot_lo > 0, fail when boot_hi < 0, else null.
"""
import csv
import sys

import numpy as np


def paired_bootstrap(delta, n_boot=10_000, seed=0):
    d = np.asarray(delta, np.float64)
    d = d[~np.isnan(d)]
    rng = np.random.default_rng(seed)
    meds = np.median(d[rng.integers(0, d.shape[0], size=(n_boot, d.shape[0]))], axis=1)
    lo, hi = np.percentile(meds, [2.5, 97.5])
    return float(np.median(d)), float(lo), float(hi)


def board(path, measure):
    return {r["experiment"]: float(r["value"]) for r in csv.DictReader(open(path), delimiter="\t")
            if r["track"] == "raw" and r["measure"] == measure and r["value"] != ""}


def decomp(path, col):
    return {r["track"]: float(r[col]) for r in csv.DictReader(open(path), delimiter="\t")
            if r["board"] == "validation" and r[col] != ""}


def main(arm, ab, ad, bb, bd, out):
    meas = {"gwcorr": (board(ab, "gwcorr"), board(bb, "gwcorr")),
            "gwspear": (board(ab, "gwspear"), board(bb, "gwspear")),
            "r_mu_obs": (decomp(ad, "r_mu_obs"), decomp(bd, "r_mu_obs")) if ad != "-" else None}
    meas = {k: v for k, v in meas.items() if v is not None}
    rows = [("arm", "set", "n", "measure", "median_arm", "median_base", "median_delta", "boot_lo",
             "boot_hi", "n_worse", "verdict")]
    for m, (a, b) in meas.items():
        if set(a) != set(b) or len(a) != 43:
            raise SystemExit(f"{m}: arm {len(a)} targets, baseline {len(b)}, not the same 43")
        for name, keep in (("all", lambda t: True), ("no_C25M21", lambda t: t != "C25M21")):
            ts = sorted(t for t in a if keep(t))
            d = np.array([a[t] - b[t] for t in ts])
            med, lo, hi = paired_bootstrap(d)
            v = "pass" if lo > 0 else ("fail" if hi < 0 else "null")
            rows.append((arm, name, len(ts), m, f"{np.median([a[t] for t in ts]):.6g}",
                         f"{np.median([b[t] for t in ts]):.6g}", f"{med:.6g}", f"{lo:.6g}",
                         f"{hi:.6g}", int((d < 0).sum()), v))
    with open(out, "w") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)
    for r in rows:
        print("\t".join(map(str, r)))


if __name__ == "__main__":
    main(*sys.argv[1:])
