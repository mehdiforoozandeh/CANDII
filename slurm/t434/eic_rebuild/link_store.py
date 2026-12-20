"""A counts store for the corrected tables that reuses the frozen one without copying it.

The production head's rows name files in the frozen extension store by hash, so a recount must
not write over them. Copying the store instead would be hundreds of gigabytes. So the corrected
store is a directory of per-measurement symlinks into the frozen store, and only the
measurements the audit invalidated are replaced by real recounted directories.

A measurement listed for recounting gets no link, so `extended_counts.py run` writes a real
directory there and does not skip it: the tool skips a measurement whose provenance records a
passed gate, and through a link it would see the old, wrong one.

    python3 link_store.py <tables measurements.tsv> <frozen store> <new store> <recount list>
"""
import csv
import os
import sys

TABLES, FROZEN, NEW, RECOUNT = sys.argv[1:5]

recount = {ln.strip() for ln in open(RECOUNT) if ln.strip() and not ln.startswith("#")}
ids = [r["measurement_id"] for r in csv.DictReader(open(TABLES), delimiter="\t")]
os.makedirs(NEW, exist_ok=True)

linked = skipped = already = 0
for mid in ids:
    dest = os.path.join(NEW, mid)
    if mid in recount:
        if os.path.islink(dest):
            os.unlink(dest)
        skipped += 1
        continue
    src = os.path.join(FROZEN, mid)
    if not os.path.isdir(src):
        continue
    if os.path.islink(dest) or os.path.isdir(dest):
        already += 1
        continue
    os.symlink(src, dest)
    linked += 1

print(f"store {NEW}: {linked} new links to the frozen store, {already} already there, "
      f"{skipped} left empty for the recount")
