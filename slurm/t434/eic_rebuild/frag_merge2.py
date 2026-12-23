"""Fragment lengths for the corrected tables: the head's frozen row wins, except where the
processing audit says the frozen row is wrong.

Two rules, in this order:
  1. A measurement the audit lists for recounting takes the REGENERATED value. The audit found
     that the native histone layer took an assay median instead of the published fragment
     length, so the frozen value for those rows is the fault, not the authority.
  2. Every other shared measurement keeps the head's frozen value. Regenerating from the
     cross-correlation tree on this cluster would otherwise revert rows a later rebuild
     corrected, whose cross-correlation files are on no cluster here.
New measurements take the regenerated value, which is the only one there is.

It fails rather than guess if a shared row changes that the audit did not list.
"""
import csv
import sys

FROZEN = sys.argv[1]
REGEN = sys.argv[2]
TABLES = sys.argv[3]
AUDIT = sys.argv[4]
OUT = sys.argv[5]
OVR = sys.argv[6]

RECOUNT_FIXES = ("needs a published-value rule, then recount", "recount after A2",
                 "rerun extended_counts fraglen + run (code fixed)")

fz = list(csv.DictReader(open(FROZEN), delimiter="\t"))
frozen = {r["measurement_id"]: r for r in fz}
regen = {r["measurement_id"]: r for r in csv.DictReader(open(REGEN), delimiter="\t")}
cols = list(fz[0].keys())
ids = [r["measurement_id"] for r in csv.DictReader(open(TABLES), delimiter="\t")]
audit = {r["measurement_id"] for r in csv.DictReader(open(AUDIT), delimiter="\t")
         if r["fix"] in RECOUNT_FIXES}

miss = [m for m in ids if m not in frozen and m not in regen]
if miss:
    sys.exit(f"no fragment-length row for {len(miss)} measurements: {miss[:5]}")

changed, kept = [], []
rows = []
for m in ids:
    if m in audit and m in regen:
        rows.append(regen[m])
        if m in frozen and frozen[m] != regen[m]:
            changed.append((m, frozen[m], regen[m]))
    elif m in frozen:
        rows.append(frozen[m])
        if m in regen and frozen[m] != regen[m]:
            kept.append((m, frozen[m], regen[m]))
    else:
        rows.append(regen[m])

unexpected = [m for m, _, _ in kept if m in audit]
if unexpected:
    sys.exit(f"shared rows changed that the audit did not list: {unexpected[:5]}")

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k: r[k] for k in cols})

with open(OVR, "w", newline="") as fh:
    fh.write("measurement_id\trule\tcolumn\told\tnew\n")
    for tag, group in (("audit_corrected", changed), ("head_kept", kept)):
        for m, a, b in group:
            for k in cols:
                if a[k] != b[k]:
                    fh.write(f"{m}\t{tag}\t{k}\t{a[k]}\t{b[k]}\n")

new_only = [m for m in ids if m not in frozen]
print(f"rows {len(ids)}; new {len(new_only)}; "
      f"audit rows whose fragment length the correction moved {len(changed)}; "
      f"other shared rows kept as the head has them {len(kept)}")
