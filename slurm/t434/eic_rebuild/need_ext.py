"""Measurements of the tables that have no usable extension counts yet.

A directory is not enough: `extended_counts.py run` writes provenance.json last and records the
overlap gate in it, so a run killed part way leaves a directory that looks done and is not. The
test here is the same one the tool itself uses, a provenance.json whose gate passed.
"""
import csv
import json
import os
import sys

TABLES = sys.argv[1] if len(sys.argv) > 1 else \
    "/scratch/mforooz/t434_rebuild/tables/eic_v1_4fd/measurements.tsv"
EXT = sys.argv[2] if len(sys.argv) > 2 else "/scratch/mforooz/onion/measurements_ext"

for r in csv.DictReader(open(TABLES), delimiter="\t"):
    mid = r["measurement_id"]
    p = os.path.join(EXT, mid, "provenance.json")
    try:
        ok = bool(json.load(open(p)).get("gate_passed"))
    except (OSError, ValueError):
        ok = False
    if not ok:
        print(mid)
