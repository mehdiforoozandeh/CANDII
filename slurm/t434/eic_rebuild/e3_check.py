"""Check the ENCODE3 recount (D260): every recounted measurement exists, passed its overlap gate
(zero differing bins, i.e. the read set is the one behind the store), and its total count moved by
the ratio its new extension length implies.

    python3 e3_check.py <tables dir> <side_encode3.tsv> <new store> <out tsv>

Also writes, for verification only, an overlay table folder <out tsv>.tables/ with the tables'
measurements.tsv (counts_path of the recounted rows pointing into the new store) and
ext_encode3.tsv as ext.tsv. It is not a table release; the staging agent rebuilds the tables.
"""
import csv
import json
import os
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

TABLES, SIDE, STORE, OUT = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), sys.argv[4]


def read(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def total(p):
    with h5py.File(p, "r") as f:
        return sum(int(np.asarray(f[c], dtype=np.int64).sum()) for c in f.keys())


meas = read(TABLES / "measurements.tsv")
cp = {r["measurement_id"]: r["counts_path"].removeprefix("h5:") for r in meas}
rows, bad = [], []
for s in read(SIDE):
    mid = s["measurement_id"]
    new = STORE / mid / "counts.h5"
    prov = STORE / mid / "provenance.json"
    r = {"measurement_id": mid, "extsize_before": s["extsize_before"],
         "extsize_after": s["frag_len_estimated"], "ratio_implied": float(s["ratio_implied"])}
    if not new.exists() or not prov.exists():
        r["status"] = "missing"
        bad.append(mid)
        rows.append(r)
        continue
    pv = json.loads(prov.read_text())
    r["gate_passed"] = pv["gate_passed"]
    r["n_differing"] = sum(o["overlap_gate"]["n_differing"] for o in pv["outputs"].values())
    r["extsize_used"] = pv["ext"]["extsize"]
    old_t, new_t = total(cp[mid]), total(new)
    r["total_before"], r["total_after"] = old_t, new_t
    r["ratio_measured"] = new_t / old_t if old_t else float("nan")
    r["rel_diff"] = abs(r["ratio_measured"] - r["ratio_implied"]) / r["ratio_implied"]
    ok = (r["gate_passed"] and r["n_differing"] == 0 and str(r["extsize_used"]) == s["frag_len_estimated"]
          and r["rel_diff"] < 0.01)
    r["status"] = "ok" if ok else "FAIL"
    if not ok:
        bad.append(mid)
    rows.append(r)

keys = list(dict.fromkeys(k for r in rows for k in r))
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, keys, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
done = [r for r in rows if "rel_diff" in r]
print(f"recounted {len(done)} of {len(rows)}; failures {len(bad)}; "
      f"max relative difference measured vs implied ratio "
      f"{max((r['rel_diff'] for r in done), default=float('nan')):.6f}; "
      f"total differing bins {sum(r['n_differing'] for r in done)}")
if bad:
    print("FAILED:", " ".join(bad[:20]))

# overlay tables for verification only
ov = Path(OUT + ".tables")
ov.mkdir(exist_ok=True)
side_ids = {r["measurement_id"] for r in rows if r["status"] == "ok"}
with open(TABLES / "measurements.tsv") as fh, open(ov / "measurements.tsv", "w") as out:
    rd = csv.DictReader(fh, delimiter="\t")
    w = csv.DictWriter(out, rd.fieldnames, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rd:
        if r["measurement_id"] in side_ids:
            r["counts_path"] = f"h5:{STORE / r['measurement_id'] / 'counts.h5'}"
        w.writerow(r)
shutil.copy(Path(SIDE).parent / "ext_encode3.tsv", ov / "ext.tsv")
sys.exit(1 if bad else 0)
