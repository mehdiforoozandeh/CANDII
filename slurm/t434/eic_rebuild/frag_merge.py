"""Merge the head's frozen fragment-length table with the regenerated one.

The head's row wins on every shared measurement, because regenerating from the
cross-correlation tree on this cluster reverts the rows a later rebuild corrected: that
rebuild's own cross-correlation files are on no cluster here. Rows for new measurements come
from the regenerated table. Every override is recorded.
"""
import csv
import sys

F = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2/ext.tsv"
G = "/scratch/mforooz/t434_rebuild/tables/ext_v1_5_regen.tsv"
T = "/scratch/mforooz/t434_rebuild/tables/eic_v1_4fd/measurements.tsv"
OUT = "/scratch/mforooz/t434_rebuild/tables/ext_v1_5.tsv"
OVR = "/scratch/mforooz/t434_rebuild/tables/ext_overridden.tsv"

fz = list(csv.DictReader(open(F), delimiter="\t"))
frozen = {r["measurement_id"]: r for r in fz}
regen = {r["measurement_id"]: r for r in csv.DictReader(open(G), delimiter="\t")}
cols = list(fz[0].keys())
ids = [r["measurement_id"] for r in csv.DictReader(open(T), delimiter="\t")]

miss = [m for m in ids if m not in frozen and m not in regen]
if miss:
    sys.exit(f"no fragment-length row for {len(miss)} measurements: {miss[:5]}")

ovr = [(m, frozen[m], regen[m]) for m in ids
       if m in frozen and m in regen and frozen[m] != regen[m]]

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for m in ids:
        src = frozen.get(m) or regen[m]
        w.writerow({k: src[k] for k in cols})

with open(OVR, "w", newline="") as fh:
    fh.write("measurement_id\tcolumn\tkept_from_head\tregenerated_here\n")
    for m, a, b in ovr:
        for k in cols:
            if a[k] != b[k]:
                fh.write(f"{m}\t{k}\t{a[k]}\t{b[k]}\n")

new_only = [m for m in ids if m not in frozen]
print(f"rows {len(ids)}; kept from the head {len(ids) - len(new_only)}; new {len(new_only)}; "
      f"frozen rows the regeneration would have changed {len(ovr)} "
      f"(kept as the head has them, listed in ext_overridden.tsv)")
