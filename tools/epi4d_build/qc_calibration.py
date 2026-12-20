"""QC calibration options for the PI (nothing is frozen here). Reads the qc_freeze outputs.

usage: qc_calibration.py QCFREEZE_LIST QCDIR ENCODE_BG.tsv THRESHOLDS.json OUT.tsv

Rows (kind):
  own_copy       per spent main pair: track 3 background ratio against ITS OWN exact ENCODE copy, with the production
                 background definition (track's own p-score) and the mappable-mass depth match; tests whether the
                 production fails come from the cross-experiment comparison
  loo_assay      per assay (class when the assay has fewer than 3 exact tracks): leave-one-out background ratio of the
                 exact ENCODE tracks against the other exact tracks: n, median, 2.5th and 97.5th percentiles
  srcdet         fraction of exact reference tracks and of converted tracks (track 3 of the 22 main pairs) above
                 the frozen 0.55142
  track3_fail    the 22 main pairs' track 3: fail fraction under the current rule and under the leave-one-out band"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qc as Q  # noqa: E402

lst, qcdir, enc_f, th_f, out = sys.argv[1:6]
rows = []
for line in open(lst):
    npz, key, L, assay, srx, tag, eb = line.split()
    j = json.load(open(f"{qcdir}/{srx}.{tag}.json"))
    rows.append(dict(srx=srx, tag=tag, assay=assay.replace("_", " "), enc_bam=eb, **{k: j[k] for k in
                     ("srcdet_score", "bg_varmean", "mappable_mass")}))
T = pd.DataFrame(rows)
E = pd.read_csv(enc_f, sep="\t")
p95 = json.load(open(th_f))["srcdet_p95"]


def pool(assay, excl=None):
    R = E[(E.assay == assay) & (E.enc_bam != excl)]
    if len(R) < 3:
        R = E[(E.cls == Q.assay_class(assay)) & (E.enc_bam != excl)]
        return R, "class"
    return R, "assay"


def ratio(vm, mass, R):
    return float(np.median([(r.mappable_mass / mass) * vm / r.bg_varmean for r in R.itertuples()]))


out_rows = []
# own copy
ref = T[T.tag == "ref_main"].set_index("srx"); t3 = T[T.tag == "t3_main"].set_index("srx")
own = {s: (ref.loc[s, "mappable_mass"] / t3.loc[s, "mappable_mass"]) * t3.loc[s, "bg_varmean"] / ref.loc[s, "bg_varmean"]
       for s in t3.index}
for s, v in own.items():
    out_rows.append(dict(kind="own_copy", key=s, assay=t3.loc[s, "assay"], n=1, value=v, in_band_0p8_1p4=int(0.8 <= v <= 1.4)))
# leave-one-out of exact tracks
E["loo"] = [ratio(r.bg_varmean, r.mappable_mass, pool(r.assay, r.enc_bam)[0]) for r in E.itertuples()]
bands = {}
for key in sorted(set(E.assay)):
    R, basis = pool(key)
    v = E.loc[E.enc_bam.isin(R.enc_bam), "loo"].to_numpy()
    lo, hi = np.percentile(v, [2.5, 97.5])
    bands[key] = (lo, hi)
    out_rows.append(dict(kind="loo_assay", key=key, assay=key, basis=basis, n=len(v), median=np.median(v), p2_5=lo, p97_5=hi,
                         in_band_0p8_1p4=float(((v >= .8) & (v <= 1.4)).mean())))
v = E.loo.to_numpy(); lo_all, hi_all = np.percentile(v, [2.5, 97.5])
out_rows.append(dict(kind="loo_assay", key="all", assay="all", basis="all", n=len(v), median=np.median(v), p2_5=lo_all,
                     p97_5=hi_all, in_band_0p8_1p4=float(((v >= .8) & (v <= 1.4)).mean())))
# source detection
ex = T[T.tag.str.startswith("ref")].drop_duplicates("enc_bam")
out_rows.append(dict(kind="srcdet", key="exact_all_38", n=len(ex), value=float((ex.srcdet_score > p95).mean())))
out_rows.append(dict(kind="srcdet", key="exact_main_22", n=22, value=float((ref.srcdet_score > p95).mean())))
out_rows.append(dict(kind="srcdet", key="converted_track3_22", n=22, value=float((t3.srcdet_score > p95).mean())))
# track 3 fail fractions
cur, opt = [], []
for s, r in t3.iterrows():
    R, _ = pool(r.assay)
    b = ratio(r.bg_varmean, r.mappable_mass, R)
    lo, hi = bands.get(r.assay, (lo_all, hi_all)) if r.assay in bands else bands[[k for k in bands if k == r.assay][0]]
    sd = r.srcdet_score > p95
    cur.append(sd or not (0.8 <= b <= 1.4)); opt.append(sd or not (lo <= b <= hi))
    out_rows.append(dict(kind="track3", key=s, assay=r.assay, value=b, srcdet=r.srcdet_score, band_lo=lo, band_hi=hi,
                         fail_current=int(cur[-1]), fail_option_a=int(opt[-1]), fail_bg_only_option_a=int(not (lo <= b <= hi))))
out_rows.append(dict(kind="track3_fail", key="current_rule", n=22, value=float(np.mean(cur))))
out_rows.append(dict(kind="track3_fail", key="option_a_band", n=22, value=float(np.mean(opt))))
O = pd.DataFrame(out_rows)
O.to_csv(out, sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 220)
print(O[O.kind != "track3"].to_string())
print("own copy in band:", int(sum(0.8 <= v <= 1.4 for v in own.values())), "of", len(own))
