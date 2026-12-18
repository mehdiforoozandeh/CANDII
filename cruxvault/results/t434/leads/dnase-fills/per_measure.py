"""Per-measure values (mean over bootstraps 0-9) of the two DNase-seq experiments: the Average
fill, the model at three model shares, and the best and median round-1 entry (from the existing
0.625 board file). Runs on the laptop from this folder: python per_measure.py > per_measure.tsv
"""
import csv
import statistics as st

M = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]


def bm(p):
    r = [x for x in csv.DictReader(open(p), delimiter="\t") if x["chrom_set"].startswith("boot")]
    return {m: st.mean(float(x[m]) for x in r) for m in M}


board = {(x["experiment"], x["measure"]): x
         for x in csv.DictReader(open("../../capsweep/boards_w/w_0.625.tsv"), delimiter="\t")}
print("experiment\tmeasure\tfill\tmodel_share_1.0\tmodel_share_0.625\tmodel_share_0.25\t"
      "best_entrant\tmedian_entrant")
for t in ("C34M02", "C50M02"):
    cols = [bm(f"scores/{d}/validation_{t}.tsv") for d in ("fill", "w_1.0", "w_0.625", "w_0.25")]
    for m in M:
        b = board[(t, m)]
        print(t, m, *[f"{c[m]:.5g}" for c in cols], f"{float(b['best_entrant']):.5g}",
              f"{float(b['median_entrant']):.5g}", sep="\t")
