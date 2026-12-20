"""Mate fix, step 1: score the cause-test arms with the source-detection classifier (MATEFIX.md section 2).

usage: matefix_cause_score.py PAIRS.tsv FEATDIR CAUSEDIR OUT.tsv

For each pair with a CAUSEDIR/<srx>.cause.npz: train the main classifier (track 3 against the depth-matched reference,
normalized features, L2 logistic regression; srcdet_classify.lopo; shrinkage LDA as the second method) on the other 21 main pairs, then score the
comparisons below on the pair's windows. AUC 0.5 means that the classifier cannot tell label 1 from label 0.
Also reports the mean odd share and zero share of the windows of each track.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import srcdet_classify as SC  # noqa: E402

COMPS = [("t3", "refthin3"), ("t2", "refthin2"), ("t2like", "refthin2"), ("t2true", "refthin2"),
         ("ref_indep", "ref"), ("r1only", "h1"), ("h2", "h1")]


def main():
    pairs_f, featdir, causedir, out = sys.argv[1:5]
    pairs = pd.read_csv(pairs_f, sep="\t")
    D = SC.load(featdir, pairs)
    main_srx = [s for s in pairs.srx[pairs.group == "main"] if s in D]
    rows = []
    for srx in sorted(s for s in D if os.path.exists(f"{causedir}/{s}.cause.npz")):
        cz = np.load(f"{causedir}/{srx}.cause.npz")
        d = dict(D[srx])
        for k in cz.files:
            if k.startswith("w"):
                d[k] = cz[k]
        DD = dict(D); DD[srx] = d
        for W in SC.WS:
            names = list(d["win_feats"]); io, iz = names.index("odd"), names.index("zero")
            for fset in ("norm", "raw"):
                tr = [s for s in main_srx if s != srx]
                X = np.vstack([SC.comp_data(DD, s, W, "main", fset)[0] for s in tr])
                y = np.concatenate([SC.comp_data(DD, s, W, "main", fset)[1] for s in tr])
                sd = SC.Std().fit(X); w = SC.logreg(sd(X), y); v = SC.lda(sd(X), y)
                for t1, t0 in COMPS:
                    if f"w{W}_feat_{t1}" not in d:
                        continue
                    Xt, yt, st, nr = SC.comp_data(DD, srx, W, (t1, t0), fset)
                    F1 = d[f"w{W}_feat_{t1}"]; F0 = d[f"w{W}_feat_{t0}"]
                    rows.append(dict(srx=srx, layout=pairs.set_index("srx").layout[srx], W=W, fset=fset,
                                     label1=t1, label0=t0, auc=SC.fast_auc(SC.lr_score(w, sd(Xt)), yt),
                                     auc_lda=SC.fast_auc(sd(Xt) @ v, yt),
                                     odd1=float(F1[:, io].mean()), odd0=float(F0[:, io].mean()),
                                     zero1=float(F1[:, iz].mean()), zero0=float(F0[:, iz].mean())))
        print(srx, "scored", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(out, sep="\t", index=False, float_format="%.4f")
    print(R[R.fset == "norm"].to_string())


if __name__ == "__main__":
    main()
