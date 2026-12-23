"""Where every row of a tables version came from, so the two provenances are never confused.

carried_forward          the row is in the production head already.
recovered_already_on_disk the measurement was complete on disk before the head was built, and a
                         false entry in the head's own missing list kept it out. No compute.
built_after_head         the measurement directory was made after the head was built, so the row
                         is the product of a build.

The date is the ALIGNMENT measurement directory's own creation time, read from its
provenance.json. It is deliberately not read from the row's counts_path, because in an
extension version that path points at the recount store and would give the date of the recount
rather than the date of the build. Written beside measurements.tsv; `dataset.tables_sha256`
hashes a fixed list of table files, so this extra file does not change the tables hash.
"""
import csv
import json
import os
import sys

NEW = sys.argv[1]
HEAD = sys.argv[2] if len(sys.argv) > 2 else \
    "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2"
MEAS = sys.argv[3] if len(sys.argv) > 3 else "/scratch/mforooz/onion/measurements"
HEAD_BUILT = "2026-12-09"

head = {r["measurement_id"] for r in
        csv.DictReader(open(HEAD + "/measurements.tsv"), delimiter="\t")}
print("measurement_id\trow_source\tmeasurement_dir_created_utc")
for r in csv.DictReader(open(NEW + "/measurements.tsv"), delimiter="\t"):
    mid = r["measurement_id"]
    d = os.path.join(MEAS, mid)
    try:
        created = json.load(open(os.path.join(d, "provenance.json"))).get("created_utc", "")
    except (OSError, ValueError):
        created = ""
    if mid in head:
        src = "carried_forward"
    elif created and created[:10] <= HEAD_BUILT:
        src = "recovered_already_on_disk"
    else:
        src = "built_after_head"
    print(f"{mid}\t{src}\t{created}")
