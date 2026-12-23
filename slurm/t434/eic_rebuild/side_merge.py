"""Merge the two fragment-length side tables, the published native values winning.

The audit's only merge rule: on a measurement that appears in both, the published native table
wins. Columns are the union; a column a row does not have is empty.
"""
import csv
import sys

OLD = sys.argv[1]
NATIVE = sys.argv[2]
OUT = sys.argv[3]

old = list(csv.DictReader(open(OLD), delimiter="\t"))
nat = list(csv.DictReader(open(NATIVE), delimiter="\t"))
cols = list(dict.fromkeys(list(old[0].keys()) + list(nat[0].keys())))

merged = {r["measurement_id"]: r for r in old}
collisions = [r["measurement_id"] for r in nat if r["measurement_id"] in merged]
merged.update({r["measurement_id"]: r for r in nat})

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for mid in merged:
        w.writerow({c: merged[mid].get(c, "") for c in cols})

print(f"old {len(old)} + native {len(nat)} -> merged {len(merged)}; "
      f"collisions where the published native value won: {len(collisions)}")
