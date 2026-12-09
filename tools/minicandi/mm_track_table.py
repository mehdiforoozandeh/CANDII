"""Side table of `mm_head.py` (t408): measurement_id, extsize, removal_reads, from a tables dir.

    python tools/minicandi/mm_track_table.py <tables dir> <out tsv>

extsize: `ext.tsv` (the MACS2 extension of each eic_v1_3 row). removal_reads: the reads kept by the
library's deduplication before any depth thinning: `depth_reads` of the row, or, for a depth view
(`arm_knob` = depth), of the row it was thinned from (`parent_measurement_id`, followed to the first
row that is not a depth view). Empty when the row records no depth.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path


def build(tables: Path) -> list:
    rows = {r["measurement_id"]: r for r in csv.DictReader(
        open(tables / "measurements.tsv", encoding="utf-8"), delimiter="\t")}
    ext = {r["measurement_id"]: r["extsize"] for r in csv.DictReader(
        open(tables / "ext.tsv", encoding="utf-8"), delimiter="\t")}
    out = []
    for mid, r in rows.items():
        root = r
        while root.get("arm_knob") == "depth" and root.get("parent_measurement_id") in rows:
            root = rows[root["parent_measurement_id"]]
        if mid not in ext:
            raise KeyError(f"{mid}: no ext.tsv row")
        out.append((mid, ext[mid], (root.get("depth_reads") or "").strip()))
    return out


def main(argv) -> int:
    tables, dst = Path(argv[0]), Path(argv[1])
    rows = build(tables)
    with open(dst, "w", encoding="utf-8") as fh:
        fh.write("measurement_id\textsize\tremoval_reads\n")
        for t in rows:
            fh.write("\t".join(t) + "\n")
    print(f"{dst}: {len(rows)} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
