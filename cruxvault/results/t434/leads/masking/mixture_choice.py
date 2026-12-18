"""Choose the leave-one mixture probability q from the TRAINING table only (no validation data).

Per training cell type (52, drawn uniformly per window as in dataset.py plan()), n = its tracks
(assays plus the control). Under p ~ U(0.2, 0.8), each track masked with p (plan() unmasks one when
all are masked). Reports, by cell-type size bin: the share of windows that are the board task
(exactly one non-control track masked, control visible), and the mean number of masked tracks
(imputation targets) per window, for q in a grid. Reads ../../room_diag/train_pairs.tsv.
"""
import csv
from collections import Counter
from scipy import integrate

rows = list(csv.reader(open("../../room_diag/train_pairs.tsv"), delimiter="\t"))
cells = Counter(r[0] for r in rows if len(r) >= 2 and r[0] != "chipseq-control" and r[1] != "")
ctl = {r[0] for r in rows if len(r) >= 2 and r[1] == "chipseq-control"}
def board(n_assay, has_ctl):  # exactly one of the n_assay non-control masked, control visible
    f = lambda p: n_assay * p * (1 - p) ** (n_assay - 1) * ((1 - p) if has_ctl else 1)
    return integrate.quad(f, 0.2, 0.8)[0] / 0.6
def masked_mean(n):  # mean masked tracks (all-masked case keeps one visible)
    f = lambda p: n * p - (p ** n)  # E[masked] minus 1 when all masked
    return integrate.quad(f, 0.2, 0.8)[0] / 0.6
def bin_of(a):
    return "4 or fewer" if a <= 4 else "5 to 8" if a <= 8 else "9 to 12" if a <= 12 else "more than 12"
print("q\tbin\tn_cells\tboard_task_share\tmasked_per_window")
for q in (0.0, 0.1, 0.25, 0.5):
    agg = {}
    for c, k in cells.items():
        a = k - (1 if c in ctl else 0)   # non-control assays
        n = k
        b = q * 1.0 + (1 - q) * board(a, c in ctl)
        m = q * 1.0 + (1 - q) * masked_mean(n)
        agg.setdefault(bin_of(a), []).append((b, m))
    allv = [v for vs in agg.values() for v in vs]
    for name in ("4 or fewer", "5 to 8", "9 to 12", "more than 12"):
        vs = agg.get(name, [])
        if vs:
            print(f"{q}\t{name}\t{len(vs)}\t{sum(v[0] for v in vs)/len(vs):.4f}\t{sum(v[1] for v in vs)/len(vs):.2f}")
    print(f"{q}\tall\t{len(allv)}\t{sum(v[0] for v in allv)/len(allv):.4f}\t{sum(v[1] for v in allv)/len(allv):.2f}")
