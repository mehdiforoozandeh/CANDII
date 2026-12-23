"""Rows whose pseudoreplicate read halves are on no cluster, so no extension counts can be made.

A derived view (a depth, mapping-quality or deduplication arm) keeps its counts file but its
read halves are an intermediate that was not always archived. The recount reads those halves,
so a row without them cannot enter an extension version at all. Listing them here, rather than
letting the recount fail, keeps the failure a decision instead of a crash.

A row that already has usable extension counts is never listed, whatever its reads.
"""
import csv
import json
import os
import sys

TABLES = sys.argv[1] if len(sys.argv) > 1 else \
    "/scratch/mforooz/t434_rebuild/tables/eic_v1_4f/measurements.tsv"
MEAS = sys.argv[2] if len(sys.argv) > 2 else "/scratch/mforooz/onion/measurements"
EXT = sys.argv[3] if len(sys.argv) > 3 else "/scratch/mforooz/onion/measurements_ext"
WORK_PREFIX = "/scratch/mforooz"
ROOTS = ["/scratch/mforooz/t400/work", "/scratch/mforooz"]


def resolved(p):
    for root in ROOTS:
        q = root + p[len(WORK_PREFIX):] if p.startswith(WORK_PREFIX + "/") else p
        if os.path.isfile(q):
            return True
    return False


for r in csv.DictReader(open(TABLES), delimiter="\t"):
    mid = r["measurement_id"]
    try:
        if json.load(open(os.path.join(EXT, mid, "provenance.json"))).get("gate_passed"):
            continue
    except (OSError, ValueError):
        pass
    try:
        prov = json.load(open(os.path.join(MEAS, mid, "provenance.json")))
    except (OSError, ValueError):
        print(mid)
        continue
    paths = []
    for half in ("pr1", "pr2"):
        v = prov["halves"][half]
        if isinstance(v, dict):
            v = v["tagalign"]
        if isinstance(v, str):
            v = [v]
        paths += [str(x) for x in v]
    if not all(resolved(p) for p in paths):
        print(mid)
