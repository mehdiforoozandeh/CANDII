"""Pilot draw of BUILD_PLAN.md section 9 (agent row ar): about 90 kept ChIP-Atlas tracks, drawn with a fixed seed
from the build list before any track is opened.

usage: pilot_draw.py BUILD_LIST.tsv OUT.tsv [--seed 20261220]

Strata (route F rows with a listed read length): each of the 11 testable ChIP-seq assays, 4 single-end and 3
paired-end; H2AFZ and H4K20me1, 2 each (layout free); input controls, 5 single-end and 4 paired-end. Within each
cell the tracks are a random draw (numpy default_rng(seed), cells in sorted order). Then, while fewer than 10 drawn
tracks have read length <= 36 (or >= 100), one drawn track of the other classes is swapped for an undrawn track of
the missing class in the same cell, cells visited in a seeded random order; a swap never removes a track of the
other constrained class."""
import argparse

import numpy as np
import pandas as pd

TESTABLE = ["CTCF", "H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me2", "H3K4me3", "H3K79me2", "H3K9ac",
            "H3K9me3", "POLR2A"]
CELLS = [(a, "SINGLE", 4) for a in TESTABLE] + [(a, "PAIRED", 3) for a in TESTABLE] + \
        [("H2AFZ", None, 2), ("H4K20me1", None, 2), ("control", "SINGLE", 5), ("control", "PAIRED", 4)]

ap = argparse.ArgumentParser()
ap.add_argument("build_list"); ap.add_argument("out"); ap.add_argument("--seed", type=int, default=20261220)
a = ap.parse_args()
T = pd.read_csv(a.build_list, sep="\t")
T = T[(T.route == "F") & T.read_length_listed.notna()].sort_values("srx").reset_index(drop=True)
T["rl_class"] = np.where(T.read_length_listed <= 36, "short", np.where(T.read_length_listed >= 100, "long", "mid"))
rng = np.random.default_rng(a.seed)
pick, cellof = [], {}
for i, (assay, lay, k) in enumerate(CELLS):
    m = (T.assay == assay) & ((T.layout == lay) if lay else True)
    idx = np.flatnonzero(m.to_numpy())
    ch = rng.choice(idx, size=min(k, idx.size), replace=False)
    pick += sorted(ch.tolist()); cellof.update({j: i for j in ch})
pick = set(pick)
swaps = []
for need, other in (("short", "long"), ("long", "short")):
    order = rng.permutation(len(CELLS))
    while (T.rl_class[list(pick)] == need).sum() < 10:
        done = False
        for ci in order:
            assay, lay, _ = CELLS[ci]
            m = (T.assay == assay) & ((T.layout == lay) if lay else True)
            cand = [j for j in np.flatnonzero(m.to_numpy()) if j not in pick and T.rl_class[j] == need]
            out = [j for j in sorted(pick) if cellof.get(j) == ci and T.rl_class[j] == "mid"]
            if cand and out:
                jin = int(rng.choice(cand)); jout = out[0]
                pick.remove(jout); pick.add(jin); cellof[jin] = ci
                swaps.append((T.srx[jout], T.srx[jin], need)); done = True
                break
        if not done:
            raise SystemExit(f"cannot reach 10 {need} tracks")
P = T.loc[sorted(pick)].copy()
P["cell"] = [f"{CELLS[cellof[j]][0]}|{CELLS[cellof[j]][1] or 'any'}" for j in P.index]
P["seed"] = a.seed
P[["srx", "assay", "layout", "read_length_listed", "rl_class", "cell", "band", "cell_type", "variable_read_length",
   "d_from_chip_srx", "seed"]].to_csv(a.out, sep="\t", index=False)
print(len(P), "tracks;", P.rl_class.value_counts().to_dict(), "; swaps", len(swaps))
print(P.groupby(["assay", "layout"]).size().unstack(fill_value=0).to_string())
