"""Third fresh batch: score its pairs with the source-detection classifier trained on the spent pairs (MATEFIX.md
section 6).

usage: matefix_fresh3_score.py PAIRS.tsv FEATDIR OUT.tsv

PAIRS.tsv is the source-detection pair table plus the fresh pairs (group fresh3). Train on all 22 main pairs (as in
srcdet_classify.py: normalized features; L2 logistic regression and shrinkage LDA), then score each fresh pair's
main comparison (track 3 against the reference thinned to its depth) and control (b) (track 2 against the reference
thinned to its depth), on 2.5 kb and 25 kb windows. Also writes the mean odd share and zero share of both tracks.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import srcdet_classify as SC  # noqa: E402

pairs_f, featdir, out = sys.argv[1:4]
pairs = pd.read_csv(pairs_f, sep="\t")
D = SC.load(featdir, pairs)
main_srx = [s for s in pairs.srx[pairs.group == "main"] if s in D]
fresh = [s for s in pairs.srx[pairs.group == "fresh3"] if s in D]
print("main", len(main_srx), "fresh", fresh, flush=True)
info = pairs.set_index("srx")
rows = []
for W in SC.WS:
    fset = "norm"
    X = np.vstack([SC.comp_data(D, s, W, "main", fset)[0] for s in main_srx])
    y = np.concatenate([SC.comp_data(D, s, W, "main", fset)[1] for s in main_srx])
    sd = SC.Std().fit(X); w = SC.logreg(sd(X), y); v = SC.lda(sd(X), y)
    names = list(D[fresh[0]]["win_feats"]); io, iz = names.index("odd"), names.index("zero")
    for s in fresh:
        for comp, (t1, t0) in (("main", ("t3", "refthin3")), ("ctrl_b_countspace", ("t2", "refthin2"))):
            Xt, yt, _, _ = SC.comp_data(D, s, W, (t1, t0), fset)
            F1 = D[s][f"w{W}_feat_{t1}"]; F0 = D[s][f"w{W}_feat_{t0}"]
            rows.append(dict(srx=s, assay=info.assay[s], layout=info.layout[s], W=W, comparison=comp,
                             auc_lr=SC.fast_auc(SC.lr_score(w, sd(Xt)), yt), auc_lda=SC.fast_auc(sd(Xt) @ v, yt),
                             odd_track=float(np.nanmean(F1[:, io])), odd_ref=float(np.nanmean(F0[:, io])),
                             zero_track=float(np.nanmean(F1[:, iz])), zero_ref=float(np.nanmean(F0[:, iz]))))
R = pd.DataFrame(rows)
R.to_csv(out, sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 220)
print(R.round(3).to_string())
