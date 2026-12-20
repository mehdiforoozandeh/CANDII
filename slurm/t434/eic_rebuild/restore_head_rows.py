"""Keep the production head's own line for any row this rebuild was not asked to change.

WHY THIS EXISTS. Rebuilding the tables whole reads the measurement directories as they stand.
Three experiments were rebuilt by an earlier correction into their own stores
(`measurements_t403`, `measurements_ext_t403`), and a whole rebuild reading the original store
silently reverts them: 23 rows went back to the truncated replicate, with the wrong depth, run
type, read length, quality covariates and fragment length. The superset check is what caught
it.

THE RULE. A measurement the head already holds keeps the head's line exactly, unless the
processing audit listed it for correction, in which case the rebuilt line stands. New
measurements keep their rebuilt line. So this rebuild can only add rows and apply the audit; it
cannot quietly change anything else. Every restored row is printed, because a long list here
means the rebuild is reverting work and someone must look.

    python3 restore_head_rows.py <head tables> <new tables> <out tables> <affected_measurements.tsv>
"""
import collections
import csv
import json
import os
import shutil
import sys

HEAD, NEW, OUT, AUDIT = sys.argv[1:5]
ALLOWED = sys.argv[5] if len(sys.argv) > 5 else ""
if os.path.exists(OUT):
    sys.exit(f"{OUT} exists; a tables version is written once")

audit = {r["measurement_id"] for r in csv.DictReader(open(AUDIT), delimiter="\t")}

landed, pending = {}, {}
if ALLOWED:
    lines = [ln for ln in open(ALLOWED).read().splitlines() if not ln.startswith("#")]
    for r in csv.DictReader(lines, delimiter="\t"):
        (landed if r["status"] == "landed" else pending)[r["pattern"]] = r


def allowed_by_decision(mid):
    """A pattern is an experiment accession or one full measurement id."""
    for pat, r in landed.items():
        if mid == pat or mid.split(".")[0] == pat:
            return r
    return None

head_lines = open(os.path.join(HEAD, "measurements.tsv")).read().splitlines()
new_lines = open(os.path.join(NEW, "measurements.tsv")).read().splitlines()
header = new_lines[0]
if head_lines[0] != header:
    sys.exit("the head and the rebuild do not share a column order")
cols = header.split("\t")
idx = cols.index("measurement_id")
head = {ln.split("\t")[idx]: ln for ln in head_lines[1:]}

out, restored, let_through = [header], [], []
for ln in new_lines[1:]:
    mid = ln.split("\t")[idx]
    if mid in head and head[mid] != ln and (mid in audit or allowed_by_decision(mid)):
        d = allowed_by_decision(mid)
        let_through.append((mid, "the processing audit" if mid in audit else d["decision"]))
    if mid in head and mid not in audit and not allowed_by_decision(mid) and head[mid] != ln:
        out.append(head[mid])
        a, b = head[mid].split("\t"), ln.split("\t")
        restored.append((mid, [cols[i] for i in range(len(cols)) if a[i] != b[i]]))
    else:
        out.append(ln)

tmp = OUT + ".tmp"
os.makedirs(tmp)
for f in sorted(os.listdir(NEW)):
    p = os.path.join(NEW, f)
    if os.path.isfile(p) and f not in ("measurements.tsv", "build_info.json", "CHANGES.md"):
        shutil.copy2(p, os.path.join(tmp, f))
open(os.path.join(tmp, "measurements.tsv"), "w").write("\n".join(out) + "\n")
info = json.load(open(os.path.join(NEW, "build_info.json")))
info["restored_from_head"] = [m for m, _ in restored]
info["changes_allowed"] = sorted({r for _, r in let_through})
info["changes_pending"] = sorted(pending)
info["restored_from_head_rule"] = (
    "a row the head holds keeps the head's line unless the processing audit listed it")
json.dump(info, open(os.path.join(tmp, "build_info.json"), "w"), indent=1)
shutil.copy2(os.path.join(NEW, "CHANGES.md"), os.path.join(tmp, "CHANGES.md"))
with open(os.path.join(tmp, "CHANGES.md"), "a") as fh:
    fh.write(f"\n## Rows kept from the head ({len(restored)})\n\n"
             "A whole rebuild reads the measurement directories as they stand and so reverts any\n"
             "measurement an earlier correction rebuilt into its own store. These rows keep the\n"
             "head's line exactly.\n\n")
    for m, c in restored:
        fh.write(f"- `{m}`: {', '.join(c)}\n")
os.replace(tmp, OUT)

print(f"wrote {OUT}: {len(out) - 1} rows in all; {len(let_through)} changed rows allowed, "
      f"{len(restored)} kept from the head")
by_reason = collections.Counter(r for _, r in let_through)
for reason, n in by_reason.most_common():
    print(f"  allowed {n:4d} rows, by {reason}")
for m, r in let_through[:10]:
    if r != "the processing audit":
        print(f"    allowed {m}, by {r}")
for m, c in restored:
    print(f"  kept {m}: would have changed {', '.join(c)}")
for pat, r in pending.items():
    n = sum(1 for ln in new_lines[1:] if ln.split("\t")[idx].split(".")[0] == pat
            or ln.split("\t")[idx] == pat)
    print(f"  PENDING {pat} ({r['decision']}): {n} rows still hold the head's line, because "
          f"the new source is not in place yet")
