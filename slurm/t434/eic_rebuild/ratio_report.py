"""How far the corrected fragment lengths moved, and the count ratio that implies.

The extension length sets how many 25 bp bin centres each read covers, so to first order the
total count of a track scales with the extension length. new / old is therefore the ratio the
recount should produce. The audit predicted 0.75 to 1.43; this prints the range actually
implied, which is the number the measured counts are later checked against.
"""
import csv
import statistics
import sys

OLD, NEW, AUDIT = sys.argv[1], sys.argv[2], sys.argv[3]
RECOUNT_FIXES = ("needs a published-value rule, then recount", "recount after A2",
                 "rerun extended_counts fraglen + run (code fixed)")

old = {r["measurement_id"]: r for r in csv.DictReader(open(OLD), delimiter="\t")}
new = {r["measurement_id"]: r for r in csv.DictReader(open(NEW), delimiter="\t")}
audit = [r for r in csv.DictReader(open(AUDIT), delimiter="\t") if r["fix"] in RECOUNT_FIXES]

rows, unmoved = [], []
for r in audit:
    m = r["measurement_id"]
    if m not in old or m not in new:
        continue
    a, b = int(old[m]["extsize"]), int(new[m]["extsize"])
    (rows if a != b else unmoved).append((m, a, b, b / a))

print(f"audit rows for recounting present in both tables: {len(rows) + len(unmoved)}")
print(f"  extension length moved: {len(rows)}")
print(f"  extension length unchanged: {len(unmoved)}")
if rows:
    rr = sorted(x[3] for x in rows)
    print(f"  implied count ratio new/old: min {rr[0]:.3f}  median "
          f"{statistics.median(rr):.3f}  max {rr[-1]:.3f}")
    print("  the audit predicted 0.75 to 1.43")
    outside = [x for x in rows if not 0.70 <= x[3] <= 1.50]
    print(f"  rows outside 0.70-1.50: {len(outside)} {[(x[0], x[1], x[2]) for x in outside[:5]]}")
    print("  five examples (measurement, old extension, new extension, ratio):")
    for x in rows[:5]:
        print(f"    {x[0]}  {x[1]} -> {x[2]}  {x[3]:.3f}")
if unmoved:
    print(f"  five unchanged: {[x[0] for x in unmoved[:5]]}")
