"""The measurements the processing audit says must be recounted, restricted to rows the tables
actually hold. A row the audit lists but the tables dropped is reported, not silently skipped.
"""
import csv
import sys

AUDIT = sys.argv[1]
TABLES = sys.argv[2]
RECOUNT_FIXES = ("needs a published-value rule, then recount", "recount after A2",
                 "rerun extended_counts fraglen + run (code fixed)")

want = [r["measurement_id"] for r in csv.DictReader(open(AUDIT), delimiter="\t")
        if r["fix"] in RECOUNT_FIXES]
have = {r["measurement_id"] for r in csv.DictReader(open(TABLES), delimiter="\t")}
absent = [m for m in want if m not in have]
if absent:
    print(f"# {len(absent)} audit rows are not rows of these tables: {absent[:5]}",
          file=sys.stderr)
for m in want:
    if m in have:
        print(m)
print(f"# audit asks for {len(want)}, tables hold {len(want) - len(absent)}", file=sys.stderr)
