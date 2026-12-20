"""Every shared row of the merged fragment-length table must equal the head's frozen row."""
import csv
import sys

old = {r["measurement_id"]: r for r in csv.DictReader(
    open("/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2/ext.tsv"), delimiter="\t")}
new = {r["measurement_id"]: r for r in csv.DictReader(
    open("/scratch/mforooz/t434_rebuild/tables/ext_v1_5.tsv"), delimiter="\t")}
shared = set(old) & set(new)
diff = [m for m in shared if old[m] != new[m]]
print(f"shared rows {len(shared)}; differing {len(diff)}; new-only {len(set(new) - set(old))}")
sys.exit(1 if diff else 0)
