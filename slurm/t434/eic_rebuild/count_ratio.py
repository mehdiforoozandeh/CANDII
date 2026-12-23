"""Did the recount actually move the counts, and by the amount the fragment length implies?

The extension length sets how many 25 bp bin centres each read covers, so to first order a
track's total count scales with it. This reads the total of the old counts file and of the new
one for every recounted measurement and compares the measured ratio with the ratio the two
extension lengths imply. A measured ratio of 1.000 where the extension length moved means the
recount did not read the corrected side table, which is the failure this is here to catch.

    python3 count_ratio.py <head tables> <new tables> <affected.tsv> <old store> <new store>
"""
import csv
import os
import statistics
import sys

import h5py
import numpy as np

HEAD, NEW, AUDIT, OLD_STORE, NEW_STORE = sys.argv[1:6]
RECOUNT_FIXES = ("needs a published-value rule, then recount", "recount after A2",
                 "rerun extended_counts fraglen + run (code fixed)")


def total(store, mid):
    p = os.path.join(store, mid, "counts.h5")
    if not os.path.isfile(p):
        return None
    with h5py.File(p, "r") as f:
        return sum(int(np.asarray(f[c], dtype=np.int64).sum()) for c in f.keys())


old_ext = {r["measurement_id"]: int(r["extsize"]) for r in
           csv.DictReader(open(os.path.join(HEAD, "ext.tsv")), delimiter="\t")}
new_ext = {r["measurement_id"]: int(r["extsize"]) for r in
           csv.DictReader(open(os.path.join(NEW, "ext.tsv")), delimiter="\t")}
want = [r["measurement_id"] for r in csv.DictReader(open(AUDIT), delimiter="\t")
        if r["fix"] in RECOUNT_FIXES]

rows, flat, missing = [], [], []
for mid in want:
    if mid not in old_ext or mid not in new_ext:
        continue
    a, b = total(OLD_STORE, mid), total(NEW_STORE, mid)
    if a is None or b is None or a == 0:
        missing.append(mid)
        continue
    implied = new_ext[mid] / old_ext[mid]
    measured = b / a
    rows.append((mid, old_ext[mid], new_ext[mid], implied, measured))
    if old_ext[mid] != new_ext[mid] and abs(measured - 1.0) < 1e-9:
        flat.append(mid)

print(f"recounted measurements compared: {len(rows)}  (unreadable: {len(missing)})")
if rows:
    err = [abs(m - i) / i for _, _, _, i, m in rows]
    meas = sorted(m for *_, m in rows)
    print(f"  measured count ratio new/old: min {meas[0]:.4f}  median "
          f"{statistics.median(meas):.4f}  max {meas[-1]:.4f}")
    print(f"  measured against implied, relative difference: median {statistics.median(err):.4f}"
          f"  max {max(err):.4f}")
    print("  ten examples (measurement, old extension, new extension, implied, measured):")
    for r in rows[:10]:
        print(f"    {r[0]:44s} {r[1]:4d} -> {r[2]:4d}  implied {r[3]:.3f}  measured {r[4]:.3f}")
print(f"  rows whose extension length moved but whose counts did not: {len(flat)}")
if flat:
    print(f"    {flat[:5]}")
    raise SystemExit("a recount that does not move means the side table was not read")
