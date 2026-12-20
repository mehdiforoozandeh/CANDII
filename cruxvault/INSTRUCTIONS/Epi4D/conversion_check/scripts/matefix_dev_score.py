"""Mate fix, step 2: score each design candidate with the source-detection classifier (MATEFIX.md section 3).

usage: matefix_dev_score.py PAIRS.tsv FEATDIR DEVDIR OUT.tsv

For each pair with DEVDIR/<srx>.dev.feat.npz (matefix_dev.py --feat): train the main classifier (track 3 against the
depth-matched reference; normalized and raw features; logistic regression) on the other 21 main pairs, as in
srcdet_classify.lopo, then score candidate track 3 against refthin3 and candidate track 2 against refthin2 on the
feature windows of the pilot chromosomes. Check: the features of candidate localp1 equal the stored features of the
frozen recipe on the same windows (column localp1_equal).
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import srcdet_classify as SC  # noqa: E402


def main():
    pairs_f, featdir, devdir, out = sys.argv[1:5]
    pairs = pd.read_csv(pairs_f, sep="\t")
    D = SC.load(featdir, pairs)
    main_srx = [s for s in pairs.srx[pairs.group == "main"] if s in D]
    rows = []
    for srx in sorted(s for s in D if os.path.exists(f"{devdir}/{s}.dev.feat.npz")):
        z = np.load(f"{devdir}/{srx}.dev.feat.npz")
        cands = sorted({k.split("|")[1] for k in z.files if "|" in k})
        for W in SC.WS:
            sel = z[f"w{W}_sel"]
            names = list(D[srx]["win_feats"])
            for fset in ("norm", "raw"):
                cols = SC.feat_cols(names, fset)
                tr = [s for s in main_srx if s != srx]
                X = np.vstack([SC.comp_data(D, s, W, "main", fset)[0] for s in tr])
                y = np.concatenate([SC.comp_data(D, s, W, "main", fset)[1] for s in tr])
                sd = SC.Std().fit(X); w = SC.logreg(sd(X), y)
                for tk, lab0 in (("t3", "refthin3"), ("t2", "refthin2")):
                    X0 = np.nan_to_num(D[srx][f"w{W}_feat_{lab0}"][sel][:, cols].astype(np.float64))
                    stored = D[srx][f"w{W}_feat_{tk}"][sel]
                    for cnd in cands:
                        F1 = z[f"w{W}_feat_{tk}|{cnd}"]
                        X1 = np.nan_to_num(F1[:, cols].astype(np.float64))
                        sc = SC.lr_score(w, sd(np.vstack([X1, X0])))
                        yy = np.r_[np.ones(len(X1)), np.zeros(len(X0))]
                        rows.append(dict(srx=srx, W=W, fset=fset, track=tk, cand=cnd, n_windows=len(sel),
                                         auc=SC.fast_auc(sc, yy),
                                         localp1_equal=bool(np.allclose(F1, stored, atol=1e-5)) if cnd == "localp1" else None))
        print(srx, "scored", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(out, sep="\t", index=False, float_format="%.4f")
    S = R.groupby(["W", "fset", "track", "cand"]).auc.median().unstack(["W", "track"])
    pd.set_option("display.width", 220)
    print(R[R.cand == "localp1"].localp1_equal.value_counts())
    print(S.round(3).to_string())


if __name__ == "__main__":
    main()
