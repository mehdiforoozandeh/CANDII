"""t434 dna-encoder: arm minus reference, by the number of input assays of the target's cell type.

    python dna_by_inputs.py "<arm pattern {s}>" "<ref pattern {s}>" 0,1,2,3,4,5 [out.json]

Reads evalkit score files (rows with cond = full). Targets are cut in three groups of equal size by
`n_inputs`. Per group: mean over targets of the seed-mean paired difference in gwcorr, ln mse and
ln mse1obs, with the standard error over targets.
"""
import json
import sys

import numpy as np

arm, ref, seeds = sys.argv[1], sys.argv[2], sys.argv[3].split(",")


def load(pat):
    out = {}
    for s in seeds:
        for r in json.load(open(pat.format(s=s)))["rows"]:
            if r["cond"] == "full":
                out[(r["track"], s)] = r
    return out


A, B = load(arm), load(ref)
tracks = sorted({k[0] for k in A})
n_in = np.array([A[(t, seeds[0])]["n_inputs"] for t in tracks])
order = np.argsort(n_in, kind="stable"); cuts = np.array_split(order, 3)
res = {}
for g in cuts:
    lab = f"{n_in[g].min()} to {n_in[g].max()} inputs (n={len(g)})"; line = []
    for m, ln in (("gwcorr", False), ("mse", True), ("mse1obs", True)):
        f = (lambda x: np.log(x)) if ln else (lambda x: x)
        d = np.array([np.mean([f(A[(tracks[i], s)][m]) - f(B[(tracks[i], s)][m]) for s in seeds]) for i in g])
        se = d.std(ddof=1) / np.sqrt(len(d))
        line.append(f"{'ln ' if ln else ''}{m} {d.mean():+.4f} (se {se:.4f})"); res[f"{lab}/{m}"] = [float(d.mean()), float(se)]
    print(lab + ": " + "; ".join(line))
if len(sys.argv) > 4:
    json.dump(res, open(sys.argv[4], "w"), indent=1)
