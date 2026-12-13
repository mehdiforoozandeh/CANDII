#!/usr/bin/env python3
"""Self-consistent conversion, step 1 (t390 issue 72): depth_reads := the prediction's own library size.

predicted lines = sum over every chromosome in <pred>/counts/<T>.h5 `mu` / kappa(read_length),
kappa = (read_length + 25) / 25: the store overlap rule (tools/t112/records.py COUNT_RULE, +1 to
bins start//25 .. end//25 inclusive; mean bins touched per tagAlign line = rl/25 + 1;
tools/onion_eval/signal_from_counts.py SPAN_EXTRA = BIN, used by pileup_from_counts).
Diagnostic only (not used for the new depth): the observed store counts' sum / kappa vs depth_reads.

  python selfdepth_cov.py <pred> <cov in> <cov out> <side tsv>
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np

pred, cin, cout, side = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
with open(cin) as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
cols = list(rows[0].keys())
out_rows, sides = [], []
for r in rows:
    t, rl = r["track"], float(r["read_length"])
    kappa = (rl + 25.0) / 25.0
    with h5py.File(pred / "counts" / f"{t}.h5", "r") as f:
        chroms = sorted(f["mu"].keys())
        smu = float(sum(np.sum(f["mu"][c][:], dtype=np.float64) for c in chroms))
    sobs, ochroms = float("nan"), ""
    if r.get("observed_counts"):
        try:
            with h5py.File(r["observed_counts"], "r") as g:
                oc = [c for c in chroms if c in g]
                sobs = float(sum(np.sum(g[c][:], dtype=np.float64) for c in oc))
                ochroms = str(len(oc))
        except OSError as e:
            print(f"{t}: observed counts unreadable: {e}", flush=True)
    orig = float(r["depth_reads"])
    new = smu / kappa
    s = dict(track=t, route=r["route"], read_length=r["read_length"], kappa=repr(kappa),
             n_chroms_mu=str(len(chroms)), chroms_mu=",".join(chroms), sum_mu=repr(smu),
             depth_reads_orig=r["depth_reads"], depth_reads_pred=repr(new), ratio_pred_orig=repr(new / orig),
             control_depth_reads=r["control_depth_reads"],
             ratio_td_ctl_orig=repr(orig / float(r["control_depth_reads"])) if r["control_depth_reads"] else "",
             ratio_td_ctl_pred=repr(new / float(r["control_depth_reads"])) if r["control_depth_reads"] else "",
             sum_obs_counts=repr(sobs), n_chroms_obs=ochroms,
             obs_lines_by_rule=repr(sobs / kappa), obs_lines_by_rule_over_depth_reads=repr(sobs / kappa / orig))
    sides.append(s)
    print("\t".join(s[k] for k in ("track", "route", "kappa", "depth_reads_orig", "depth_reads_pred",
                                     "ratio_pred_orig", "obs_lines_by_rule_over_depth_reads")), flush=True)
    r2 = dict(r)
    r2["depth_reads"] = repr(new)
    r2["depth_reads_orig"] = r["depth_reads"]
    out_rows.append(r2)
with open(cout, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols + ["depth_reads_orig"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out_rows)
with open(side, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(sides[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sides)
