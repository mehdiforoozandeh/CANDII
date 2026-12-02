"""Aspect 1 of the deep blind diagnosis: miniCANDI among the 25 published EIC entrants (MOESM2).

Per experiment and measure, rank the 25 entrants plus miniCANDI (26) on the all23 value; then
mean rank per entrant over the 51 blind experiments, and per-assay means of the values.
Source A (primary): Max's sprint 04 pe score files, the same rows `score_entry.py collect` uses.
Source B (check): the sha256-pinned MOESM2 csv, mean over bootstraps 0-9.
miniCANDI: score_raw/board_moesm2.tsv (all23 values).
Writes TSVs into the output folder. Runs on Nibi (numpy).
"""
import csv, hashlib, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

PE = Path("/project/def-maxwl/maxwl/epi_imputation/s04/scores/pe")
MOESM2 = "/project/def-maxwl/mforooz/ONION/eic/published/13059_2023_2915_MOESM2_ESM.csv"
MOESM2_SHA = "48ad2e8da394034eab61e6c40e4e96e4fa2ee9ebb1295711f3423f211dbff7b1"
BOARD = "/scratch/mforooz/eicx_blind/score_raw/board_moesm2.tsv"
OUT = Path(sys.argv[1])
M9 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "msevar", "mse1obs", "mse1imp"]
HIB = {"gwcorr", "gwspear"}
ME = "miniCANDI"

# --- source A
val = defaultdict(dict)        # val[exp][team] = {m: v}
assay = {}
for d in sorted(PE.iterdir()):
    if d.name.startswith("candi."):
        continue
    for f in d.glob("C*M*.csv"):
        for r in csv.DictReader(open(f)):
            if r["chrom_set"] == "all23":
                val[r["experiment"]][d.name] = {m: float(r[m]) for m in M9}
                assay[r["experiment"]] = r["assay_name"]
for r in csv.DictReader(open(BOARD), delimiter="\t"):
    if r["measure"] in M9:
        val[r["experiment"]].setdefault(ME, {})[r["measure"]] = float(r["value"])
exps = sorted(val)
teams = sorted({t for e in exps for t in val[e]})
print("experiments", len(exps), "teams", len(teams), file=sys.stderr)


def ranks(vals, m):
    """Competition-free average rank, 1 = best (ties averaged)."""
    x = np.array(vals, float)
    s = -x if m in HIB else x
    order = s.argsort(kind="stable")
    r = np.empty(len(x))
    r[order] = np.arange(1, len(x) + 1)
    for u in np.unique(s):                      # average ties
        k = s == u
        r[k] = r[k].mean()
    return r


rk = defaultdict(lambda: defaultdict(list))     # rk[team][m] = [rank per exp]
for e in exps:
    ts = [t for t in teams if t in val[e]]
    for m in M9:
        r = ranks([val[e][t][m] for t in ts], m)
        for t, x in zip(ts, r):
            rk[t][m].append(x)
with open(OUT / "mean_rank_A.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["team", "n_exp"] + [f"rank_{m}" for m in M9] + ["rank_gwspear_minus_gwcorr"])
    rows = []
    for t in teams:
        mr = [np.mean(rk[t][m]) for m in M9]
        rows.append([t, len(rk[t]["mse"])] + mr + [mr[2] - mr[1]])
    rows.sort(key=lambda r: r[3])            # by gwcorr rank
    for r in rows:
        w.writerow(r[:2] + [f"{x:.2f}" for x in r[2:]])

# per-assay means of values, and per-experiment gaps to the best entrant
assays = sorted(set(assay.values()))
with open(OUT / "assay_means_A.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["assay", "n_exp", "measure", "miniCANDI", "Average", "Avocado", "best_team",
                "best_team_mean", "median_entrant_mean", "miniCANDI_rank_of_26_by_assay_mean"])
    for a in assays:
        es = [e for e in exps if assay[e] == a]
        for m in ["gwcorr", "gwspear", "mse", "mseprom", "msegene", "mse1obs"]:
            mean = {t: np.mean([val[e][t][m] for e in es]) for t in teams if all(t in val[e] for e in es)}
            ent = {t: v for t, v in mean.items() if t != ME}
            best = (max if m in HIB else min)(ent, key=ent.get)
            better = sum((v > mean[ME]) if m in HIB else (v < mean[ME]) for v in ent.values())
            w.writerow([a, len(es), m, f"{mean[ME]:.4g}", f"{mean['Average']:.4g}",
                        f"{mean['Avocado']:.4g}", best, f"{ent[best]:.4g}",
                        f"{np.median(list(ent.values())):.4g}", better + 1])

# per-experiment table: miniCANDI vs best entrant vs Average on gwcorr, gwspear, mse
with open(OUT / "per_exp_A.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["experiment", "assay", "measure", "miniCANDI", "Average", "best_team", "best",
                "median_entrant", "miniCANDI_rank_of_26", "Average_rank_of_26"])
    for e in exps:
        ts = [t for t in teams if t in val[e]]
        for m in ["gwcorr", "gwspear", "mse"]:
            ent = {t: val[e][t][m] for t in ts if t != ME}
            best = (max if m in HIB else min)(ent, key=ent.get)
            r = dict(zip(ts, ranks([val[e][t][m] for t in ts], m)))
            w.writerow([e, assay[e], m, f"{val[e][ME][m]:.4g}", f"{val[e]['Average'][m]:.4g}", best,
                        f"{ent[best]:.4g}", f"{np.median(list(ent.values())):.4g}",
                        f"{r[ME]:.1f}", f"{r['Average']:.1f}"])

# --- source B: MOESM2 bootstrap means, entrants only, as a check on source A's entrant ranks
h = hashlib.sha256(open(MOESM2, "rb").read()).hexdigest()
assert h == MOESM2_SHA, h
names = {}
import re
sys.path.insert(0, "/scratch/mforooz/eicx_blind/entry/code/tools")
TEAMS = None
src = open("/scratch/mforooz/eicx_blind/entry/code/tools/onion_eval/eic_score.py").read()
for tid, name in re.findall(r'\((\d+), "([^"]+)", f"\{_(?:SYN|REPRO)\}', src):
    names[int(tid)] = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
bv = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
for r in csv.DictReader(open(MOESM2)):
    bv[r["cell"] + r["assay"]][names[int(r["team_id"])]]["x"].append([float(r[m]) for m in M9])
rkB = defaultdict(lambda: defaultdict(list))
rkA = defaultdict(lambda: defaultdict(list))
for e in exps:
    ts = sorted(bv[e])
    for i, m in enumerate(M9):
        rB = ranks([np.mean(np.array(bv[e][t]["x"])[:, i]) for t in ts], m)
        rA = ranks([val[e][t][m] for t in ts], m)
        for t, x, y in zip(ts, rB, rA):
            rkB[t][m].append(x)
            rkA[t][m].append(y)
with open(OUT / "mean_rank_entrants_A_vs_B.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["team"] + [f"{s}_{m}" for m in ("gwcorr", "gwspear", "mse") for s in "AB"])
    for t in sorted(rkB):
        w.writerow([t] + [f"{np.mean(d[t][m]):.2f}" for m in ("gwcorr", "gwspear", "mse")
                          for d in (rkA, rkB)])
print("done", file=sys.stderr)
