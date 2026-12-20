"""Step D3: freeze the QC tables from the qc_freeze job outputs (before the pilot; BUILD_PLAN.md section 8).

usage: freeze_qc.py LIST QCDIR OUTDIR
Writes OUTDIR/qc_thresholds.json (srcdet_p95: the 95th percentile, numpy linear interpolation, of the
source-detection score of the exact reference tracks of the 22 main pairs) and OUTDIR/encode_bg.tsv (one row per
distinct ENCODE reference track: assay, class, background var/mean, mappable mass). Also prints the scores of
track 3 of the same pairs and their background ratio by the production rule, for information."""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qc as Q  # noqa: E402

lst, qcdir, outdir = sys.argv[1:4]
rows = []
for line in open(lst):
    npz, key, L, assay, srx, tag, eb = line.split()
    j = json.load(open(f"{qcdir}/{srx}.{tag}.json"))
    rows.append(dict(srx=srx, tag=tag, assay=assay.replace("_", " "), cls=Q.assay_class(assay.replace("_", " ")),
                     enc_bam=eb, L=int(L), **{k: j[k] for k in ("srcdet_score", "n_windows", "bg_varmean", "bg_mean",
                                                                 "mappable_mass", "n_bg", "n_peak", "qc_seconds")}))
T = pd.DataFrame(rows)
ref_main = T[T.tag == "ref_main"]
assert len(ref_main) == 22, len(ref_main)
p95 = float(np.percentile(ref_main.srcdet_score, 95))
enc = T[T.tag.str.startswith("ref")].drop_duplicates("enc_bam")
enc[["enc_bam", "srx", "assay", "cls", "L", "bg_varmean", "bg_mean", "mappable_mass", "n_bg"]].to_csv(
    f"{outdir}/encode_bg.tsv", sep="\t", index=False, float_format="%.6g")
th = dict(srcdet_p95=p95, n_reference_tracks=22, percentile_method="numpy linear", window_bins=Q.W,
          ref_scores=dict(zip(ref_main.srx, ref_main.srcdet_score.round(6))),
          bg_band=list(Q.BAND), frozen="2026-12-20, before the pilot draw is converted", encode_bg_rows=int(len(enc)))
json.dump(th, open(f"{outdir}/qc_thresholds.json", "w"), indent=1)
t3 = T[T.tag == "t3_main"].copy()
st = lambda r: dict(bg_varmean=r.bg_varmean, mappable_mass=r.mappable_mass)  # noqa: E731
t3["bg_ratio"] = [Q.bg_ratio(st(r), r.assay, f"{outdir}/encode_bg.tsv")["bg_ratio"] for r in t3.itertuples()]
t3["fail_srcdet"] = t3.srcdet_score > p95
t3["fail_bg"] = ~t3.bg_ratio.between(*Q.BAND)
pd.set_option("display.width", 200)
print("reference scores:", ref_main.srcdet_score.describe().round(4).to_dict())
print("srcdet_p95 =", round(p95, 5))
print(t3[["srx", "assay", "srcdet_score", "bg_ratio", "fail_srcdet", "fail_bg", "qc_seconds"]].round(4).to_string())
print("track 3 of the main pairs: fail srcdet", int(t3.fail_srcdet.sum()), "fail bg", int(t3.fail_bg.sum()), "of", len(t3))
t3.to_csv(f"{outdir}/qc_freeze_track3_main.tsv", sep="\t", index=False, float_format="%.5g")
