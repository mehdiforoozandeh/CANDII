"""Pilot report table (BUILD_PLAN.md section 9) from the pilot outputs of both clusters.

usage: pilot_report.py PILOT_JOBS_ALL.tsv OUTDIR[,OUTDIR2] CONTROL_PAIRS.tsv OUT.tsv OUT_summary.json

Per track: cluster, d route, N, L, decoded reads over N (check 0.98 to 1.02), conversion seconds and peak memory,
the count track size (npz bytes, and int32 bytes before compression), the source-detection score, the background
ratio, and the QC verdict. Summary: the five stop-rule values of section 9:
  1. control pairs passing the frozen control rule (ruling 34): stop when fewer than 8 of 10
  2. share of pilot tracks failing the QC score: stop above 10%
  3. share of streams ending on route C for a stream failure: stop above 25%
  4. recipe time with the mask and the mate-aware step against 3 x 325 s: stop above
  5. count track size per measurement against 0.5 GB: stop above"""
import json
import os
import sys

import numpy as np
import pandas as pd

jobs, outdirs, ctrl, out_tsv, out_json = sys.argv[1:6]
# thresholds are applied here, from the raw scores (qc.json keeps srcdet_score, bg_ratio, bg_varmean, mappable_mass), so
# a PI ruling on a threshold needs no rerun: SRCDET_MAX (default: the frozen srcdet_p95) and BG_BAND ("lo,hi")
SRCDET_MAX = float(os.environ.get("SRCDET_MAX", "0.55142"))
BG_LO, BG_HI = map(float, os.environ.get("BG_BAND", "0.8,1.4").split(","))
# stop rule 2 limit: 10% in BUILD_PLAN section 9; 0.36 under PI ruling 45 (the fail share of converted calibration tracks)
QC_FAIL_MAX = float(os.environ.get("QC_FAIL_MAX", "0.10"))
J = pd.read_csv(jobs, sep="\t")
rows = []
for r in J.itertuples():
    row = dict(srx=r.srx, assay=r.assay, layout=r.layout, read_length=r.read_length, cluster=r.cluster, d=r.d,
               d_route=r.d_route, d_reason=r.d_reason, v2=r.v2, status="missing")
    for od in outdirs.split(","):
        j, q = f"{od}/{r.srx}.json", f"{od}/{r.srx}.qc.json"
        if os.path.exists(j):
            m = json.load(open(j))
            row.update(status="converted", N=m["N"], L=m["L"], mask_k=m["mask_k"], decoded_over_N=m["decoded_over_N"],
                       check_decoded=m["check_decoded_over_N"], convert_s=m["timing"]["total"],
                       peak_rss_mb=m["peak_rss_mb"], npz_bytes=m.get("out_bytes"),
                       paired_share=(np.mean([c["mate"]["paired_reads"] / max(c["mate"]["reads"], 1)
                                              for c in m["chroms"].values() if "mate" in c]) if r.layout == "PE" else None))
            if os.path.exists(q):
                s = json.load(open(q))
                row.update(status="scored", srcdet_score=s["srcdet_score"], bg_ratio=s["bg_ratio"],
                           bg_varmean=s["bg_varmean"], mappable_mass=s["mappable_mass"], qc_s=s["qc_seconds"],
                           fail_srcdet=bool(s["srcdet_score"] > SRCDET_MAX),
                           fail_bg=bool(not (BG_LO <= s["bg_ratio"] <= BG_HI)))
                row["qc_fail"] = row["fail_srcdet"] or row["fail_bg"]
            break
    if r.v2:
        row["status"] = "v2 pipeline, not converted"
    rows.append(row)
T = pd.DataFrame(rows)
T.to_csv(out_tsv, sep="\t", index=False, float_format="%.5g")
sc = T[T.status == "scored"]
C = pd.read_csv(ctrl, sep="\t") if os.path.exists(ctrl) else pd.DataFrame(columns=["srx", "pass"])
stream_fail = J.d_reason.astype(str).str.contains("stream|attempt", case=False) & (J.d_route == "C")
S = {
    "thresholds_applied": dict(srcdet_max=SRCDET_MAX, bg_band=[BG_LO, BG_HI], qc_fail_max=QC_FAIL_MAX),
    "tracks_drawn": int(len(T)), "tracks_scored": int(len(sc)),
    "1_control_pairs_pass": f"{int(C['pass'].sum())} of {len(C)}", "1_stop": bool(len(C) and C["pass"].sum() < 8),
    "2_qc_fail_share": float(sc.qc_fail.mean()) if len(sc) else None,
    "2_stop": bool(len(sc) and sc.qc_fail.mean() > QC_FAIL_MAX),
    "2_fail_by_reason": dict(srcdet=int(sc.fail_srcdet.sum()), bg=int(sc.fail_bg.sum())) if len(sc) else None,
    "3_route_C_stream_failure_share": float(stream_fail.mean()),
    "3_route_C_any_share": float((J.d_route == "C").mean()), "3_stop": bool(stream_fail.mean() > 0.25),
    "4_convert_s_median_max": [float(sc.convert_s.median()), float(sc.convert_s.max())] if len(sc) else None,
    "4_limit_s": 3 * 325, "4_stop": bool(len(sc) and sc.convert_s.max() > 975),
    "5_npz_gb_median_max": [float(sc.npz_bytes.median() / 1e9), float(sc.npz_bytes.max() / 1e9)] if len(sc) else None,
    "5_stop": bool(len(sc) and sc.npz_bytes.max() / 1e9 > 0.5),
    "decoded_over_N_out_of_band": int((~sc.check_decoded.astype(bool)).sum()) if len(sc) else None,
    "qc_s_median": float(sc.qc_s.median()) if len(sc) else None,
}
json.dump(S, open(out_json, "w"), indent=1)
print(json.dumps(S, indent=1))
