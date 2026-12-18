"""Second route for the headroom tables: the genome-wide validation board files.

    python check_board.py        -> board_check.tsv, board_check_by_assay.tsv, board_check_agreement.tsv

Reads per_target.tsv (25 bp rows; pilot chromosomes chr1, chr8, chr21; headroom.py + analyze.py) and
the board files of the blend-share sweep, ../../capsweep/boards_w/w_1.0.tsv (model alone) and
w_0.25.tsv (model share 0.25). The board values are genome-wide and come from the frozen scorer, a
different code path from headroom.py.

(a) Agreement: our pilot Pearson, Spearman and squared error of the model track at 25 bp against
    the board's gwcorr, gwspear and mse of the same experiment. If headroom.py rebuilt the board
    tracks correctly, the two agree up to the difference between 3 chromosomes and the genome.
(b) Where a read-noise-limited prediction would stand: the pilot ceiling (floor for squared error)
    against the best of the 10 other entries on the genome-wide board. An approximation: pilot
    chromosomes against genome-wide, and the ceiling is in our rendering of the reads.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BOARDS = HERE.parent.parent / "capsweep" / "boards_w"
PAIRS = [("pearson", "gwcorr"), ("spearman", "gwspear"), ("mse", "mse")]


def board(w):
    out = defaultdict(dict)
    for r in csv.DictReader(open(BOARDS / f"w_{w}.tsv"), delimiter="\t"):
        if r["measure"] in ("gwcorr", "gwspear", "mse"):
            out[r["experiment"]][r["measure"]] = r
    return out


def f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})


def main():
    T = [r for r in csv.DictReader(open(HERE / "per_target.tsv"), delimiter="\t") if r["scale"] == "25bp"]
    B1, B25 = board("1.0"), board("0.25")
    rows = []
    for r in T:
        t = r["track"]
        rec = dict(track=t, assay=r["assay"], group=r["group"])
        for m, bm in PAIRS:
            rec[f"pilot_model_{m}"] = f(r[f"model_{m}"])
            rec[f"board_model_{m}"] = f(B1[t][bm]["value"])
            rec[f"pilot_blend025_{m}"] = f(r[f"blend025_{m}"])
            rec[f"board_blend025_{m}"] = f(B25[t][bm]["value"])
            rec[f"best_other_entry_{m}"] = f(B1[t][bm]["best_entrant"])
            rec[f"median_other_entry_{m}"] = f(B1[t][bm]["median_entrant"])
            c = f(r["mse_floor"]) if m == "mse" else f(r[f"ceil_{m}"])
            rec[f"ceiling_{m}"] = c
            best = rec[f"best_other_entry_{m}"]
            rec[f"ceiling_beats_best_{m}"] = int(c < best if m == "mse" else c > best)
            rec[f"model_rank_{m}"] = B1[t][bm]["rank_among_entrants"]
            rec[f"blend025_rank_{m}"] = B25[t][bm]["rank_among_entrants"]
        rows.append(rec)
    write(HERE / "board_check.tsv", rows)

    agree = []
    for who in ("model", "blend025"):
        for m, _ in PAIRS:
            a = np.array([r[f"pilot_{who}_{m}"] for r in rows])
            b = np.array([r[f"board_{who}_{m}"] for r in rows])
            la, lb = (np.log10(a), np.log10(b)) if m == "mse" else (a, b)
            agree.append(dict(track=who, measure=m, n=len(a),
                              pearson_across_targets=float(np.corrcoef(la, lb)[0, 1]),
                              median_abs_diff=float(np.median(np.abs(a - b))),
                              median_ratio_pilot_over_board=float(np.median(a / b)),
                              note="log10 values correlated" if m == "mse" else ""))
    write(HERE / "board_check_agreement.tsv", agree)

    by = defaultdict(list)
    for r in rows:
        by[r["assay"]].append(r)
    out = []
    for a, rs in sorted(by.items()):
        rec = dict(assay=a, group=rs[0]["group"], n_targets=len(rs))
        for k in rs[0]:
            if isinstance(rs[0][k], float):
                rec[k] = float(np.mean([r[k] for r in rs]))
        for m, _ in PAIRS:
            rec[f"n_ceiling_beats_best_{m}"] = sum(r[f"ceiling_beats_best_{m}"] for r in rs)
        out.append(rec)
    write(HERE / "board_check_by_assay.tsv", out)
    for r in agree:
        print(r)
    for m, _ in PAIRS:
        print(m, "ceiling beats the best other entry on", sum(r[f"ceiling_beats_best_{m}"] for r in rows),
              "of", len(rows))


if __name__ == "__main__":
    main()
