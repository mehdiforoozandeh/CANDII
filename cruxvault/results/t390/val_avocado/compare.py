#!/usr/bin/env python3
"""Avocado (training only) vs miniCANDI's primary validation board (20 M depth cap), per experiment
-> PER_EXPERIMENT.tsv, MEASURES.tsv; summary on stdout. Run from this folder: python3 compare.py"""
import csv
import statistics as st

A = "avocado_train_only/board_validation.tsv"
M = "../val_boards_final45/rcp_s0_depthcap/board_validation.tsv"
HIB = {"gwcorr", "gwspear"}
RANKED = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]


def load(p):
    d, pos = {}, None
    for r in csv.DictReader(open(p), delimiter="\t"):
        if r["experiment"] == "all":
            pos = r["value"]
            continue
        d.setdefault(r["experiment"], {})[r["measure"]] = (float(r["value"]), r["rank_among_entrants"])
    return d, pos


a, apos = load(A)
m, mpos = load(M)
joint = {(r["experiment"], r["entry"]): float(r["combined_rank_mean"])
         for r in csv.DictReader(open("joint_combined.tsv"), delimiter="\t")}
exps = sorted(set(a) & set(m))
with open("PER_EXPERIMENT.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["experiment", "avocado_combined_rank_of_11", "minicandi_combined_rank_of_11",
                "avocado_combined_rank_of_12", "minicandi_combined_rank_of_12", "avocado_nmse", "minicandi_nmse"]
               + [f"{k}_{x}" for x in RANKED for k in ("avocado", "minicandi")])
    for e in exps:
        w.writerow([e, f"{a[e]['combined_rank'][0]:.4g}", f"{m[e]['combined_rank'][0]:.4g}",
                    f"{joint[(e, 'avocado')]:.4g}", f"{joint[(e, 'minicandi')]:.4g}",
                    f"{a[e]['nmse'][0]:.4g}", f"{m[e]['nmse'][0]:.4g}"]
                   + [f"{d[e][x][0]:.4g}" for x in RANKED for d in (a, m)])
rows = []
for x in ["combined_rank", "nmse"] + RANKED:
    av = [a[e][x][0] for e in exps]
    mv = [m[e][x][0] for e in exps]
    hib = x in HIB
    better = sum((p > q) if hib else (p < q) for p, q in zip(av, mv))
    worse = sum((p < q) if hib else (p > q) for p, q in zip(av, mv))
    ar = [float(a[e][x][1]) for e in exps] if x in RANKED else []
    mr = [float(m[e][x][1]) for e in exps] if x in RANKED else []
    rows.append([x, f"{st.mean(av):.4g}", f"{st.mean(mv):.4g}", f"{st.median(av):.4g}", f"{st.median(mv):.4g}",
                 f"{st.mean(ar):.3g}" if ar else "", f"{st.mean(mr):.3g}" if mr else "", better, worse,
                 len(exps) - better - worse])
with open("MEASURES.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["measure", "avocado_mean", "minicandi_mean", "avocado_median", "minicandi_median",
                "avocado_mean_rank_among_10", "minicandi_mean_rank_among_10",
                "avocado_better", "avocado_worse", "tied"])
    w.writerows(rows)
print(f"{len(exps)} common experiments; position of 11: avocado {apos}, minicandi {mpos}")
for r in rows:
    print("\t".join(map(str, r)))
