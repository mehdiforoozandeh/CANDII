"""What the rebuilt tables changed against the production head, in counts.

An unchanged table would mean the corrected measurements never reached it, so this prints the
deltas rather than a pass or fail.
"""
import collections
import csv
import json
import sys

NEW = sys.argv[1]
EVALSET = sys.argv[2] if len(sys.argv) > 2 else ""
AVERAGE = sys.argv[3] if len(sys.argv) > 3 else ""
HEAD = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2"
HEAD_EVALSET = "/project/def-maxwl/mforooz/ONION/eval/eic_v1_3_2/evalset.json"
HEAD_AVERAGE = "/scratch/mforooz/onion/aux/eic_v1_3_2_average.h5"


def load(d):
    return list(csv.DictReader(open(d + "/measurements.tsv"), delimiter="\t"))


h, n = load(HEAD), load(NEW)
hid = {r["measurement_id"] for r in h}
nid = {r["measurement_id"] for r in n}
print("== measurements (one row is one track of one view)")
print(f"  head {len(h)}   new {len(n)}   gained {len(nid - hid)}   lost {len(hid - nid)}")
print("  gained by assay class:", dict(collections.Counter(
    r["assay_class"] for r in n if r["measurement_id"] not in hid)))
print("  lost by assay class:", dict(collections.Counter(
    r["assay_class"] for r in h if r["measurement_id"] not in nid)))

print("== experiments")
he = {r["experiment"] for r in h}
ne = {r["experiment"] for r in n}
print(f"  head {len(he)}   new {len(ne)}   gained {len(ne - he)}   lost {len(he - ne)}")

print("== accessibility experiments with a primary view, by split")
for tag, rows in (("head", h), ("new", n)):
    out = []
    for assay in ("DNase-seq", "ATAC-seq"):
        for split in ("train", "val", "blind"):
            have = {r["experiment"] for r in rows
                    if r["assay"] == assay and r["in_eic"] == split}
            prim = {r["experiment"] for r in rows
                    if r["assay"] == assay and r["in_eic"] == split
                    and r["measurement_id"].endswith(".base")}
            if have:
                out.append(f"{assay} {split} {len(prim)}/{len(have)}")
    print(f"  {tag}: " + "; ".join(out))

print("== measurements the model can sum (a primary view with a depth)")
for tag, rows in (("head", h), ("new", n)):
    k = sum(1 for r in rows if r["measurement_id"].endswith(".base") and r["depth_reads"])
    tot = sum(int(r["depth_reads"]) for r in rows
              if r["measurement_id"].endswith(".base") and r["depth_reads"])
    print(f"  {tag}: {k} primary views, {tot:,} reads in all")

if EVALSET:
    a = json.load(open(HEAD_EVALSET))
    b = json.load(open(EVALSET))
    print("== validation evaluation set")
    for k in ("imputation_targets", "control_targets", "correction_pairs",
              "replicate_pairs", "scorable", "regions", "fit_regions"):
        print(f"  {k:20s} head {len(a[k]):6d}  new {len(b[k]):6d}  "
              f"delta {len(b[k]) - len(a[k]):+d}")
    print(f"  include_blind head {a['include_blind']}  new {b['include_blind']}")

if AVERAGE:
    import h5py
    a = h5py.File(HEAD_AVERAGE, "r")
    b = h5py.File(AVERAGE, "r")
    print("== average file, tracks whose summed measurement count changed")
    for t in sorted(set(a) | set(b)):
        na = int(a[t].attrs["n_cells"]) if t in a else 0
        nb = int(b[t].attrs["n_cells"]) if t in b else 0
        if na != nb:
            print(f"  {t:24s} head {na:4d}  new {nb:4d}  delta {nb - na:+d}")
    print(f"  tracks: head {len(a)}  new {len(b)}")
