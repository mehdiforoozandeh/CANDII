"""Step D3: fit and save the source-detection classifier of the MATEFIX rerun (BUILD_PLAN.md section 8).

usage: train_classifier.py PAIRS.tsv FEATDIR OUT.json

Exactly the training of conversion_check/scripts/matefix_fresh3_score.py: the 22 main pairs of PAIRS.tsv
(srcdet_pairs.tsv), comparison main (track 3 against the reference thinned to its depth), feature set norm,
standardized, L2 logistic regression by Newton steps (srcdet_classify.logreg), for W = 100 and 1000 bins.
Saves per W the feature names, the standardization (mean, sd) and the weights (intercept last)."""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "frozen"))
import srcdet_classify as SC  # noqa: E402

pairs_f, featdir, out = sys.argv[1:4]
pairs = pd.read_csv(pairs_f, sep="\t")
D = SC.load(featdir, pairs)
main_srx = [s for s in pairs.srx[pairs.group == "main"] if s in D]
assert len(main_srx) == 22, main_srx
o = dict(train_pairs=main_srx, comparison="t3 vs refthin3", feature_set="norm", method="L2 logistic regression, "
         "Newton steps, lam 1e-3 (srcdet_classify.logreg)", source="matefix_fresh3_score.py training", W={})
names = list(D[main_srx[0]]["win_feats"])
cols = SC.feat_cols(names, "norm")
for W in SC.WS:
    X = np.vstack([SC.comp_data(D, s, W, "main", "norm")[0] for s in main_srx])
    y = np.concatenate([SC.comp_data(D, s, W, "main", "norm")[1] for s in main_srx])
    sd = SC.Std().fit(X); w = SC.logreg(sd(X), y)
    auc = SC.fast_auc(SC.lr_score(w, sd(X)), y)
    o["W"][str(W)] = dict(features=[names[i] for i in cols], cols=cols, mean=sd.m.tolist(), sd=sd.s.tolist(),
                          w=w.tolist(), n_windows=int(y.size), train_auc=auc)
    print(W, y.size, "train AUC", round(auc, 4))
json.dump(o, open(out, "w"), indent=1)
