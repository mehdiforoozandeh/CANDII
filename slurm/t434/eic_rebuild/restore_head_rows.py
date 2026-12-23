"""Keep the production head's own line for any row this rebuild was not asked to change.

WHY THIS EXISTS. Rebuilding the tables whole reads the measurement directories as they stand.
Three experiments were rebuilt by an earlier correction into their own stores
(`measurements_t403`, `measurements_ext_t403`), and a whole rebuild reading the original store
silently reverts them: 23 rows went back to the truncated replicate, with the wrong depth, run
type, read length, quality covariates and fragment length. The superset check is what caught
it.

THE RULE. A measurement the head already holds keeps the head's line, unless it is allowed to
change. Two things allow a change: the processing audit listed the row for correction, or a
decision wrote the row into ALLOWED_CHANGES.tsv with status `landed`. New measurements keep
their rebuilt line. So this rebuild can only add rows and apply changes some decision asked
for; it cannot quietly change anything else.

A row whose only difference is counts_path has not changed in content: pointing the tables at a
different counts store renames the path while the bytes stay the same, and sha256 proves it.
Such a row keeps the head's line too, so the tables stay an exact superset of the head and the
superset check stays a sharp instrument. It is counted apart from a real revert, which is the
signal worth reading. A long list of reverts means the rebuild is undoing work.

The pending patterns are printed as well, because a decision that expected a row to change and
never flipped it to `landed` is work that stalled.

    python3 restore_head_rows.py <head tables> <new tables> <out tables> \
        <affected_measurements.tsv> [ALLOWED_CHANGES.tsv]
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

landed, pending, reversed_ = {}, {}, {}
if ALLOWED:
    lines = [ln for ln in open(ALLOWED).read().splitlines() if not ln.startswith("#")]
    for r in csv.DictReader(lines, delimiter="\t"):
        {"landed": landed, "reversed": reversed_}.get(r["status"], pending)[r["pattern"]] = r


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

# Pointing the tables at a different counts store moves every row's counts_path while the
# bytes it names stay the same, and sha256 proves that. So counts_path alone is not a change.
PATH_COL = cols.index("counts_path")


def content(ln):
    f = ln.split("\t")
    f[PATH_COL] = ""
    return f

out, reverts, same, let_through = [header], [], [], []
for ln in new_lines[1:]:
    mid = ln.split("\t")[idx]
    differs = mid in head and head[mid] != ln
    real = mid in head and content(head[mid]) != content(ln)
    if real and (mid in audit or allowed_by_decision(mid)):
        d = allowed_by_decision(mid)
        let_through.append((mid, "the processing audit" if mid in audit else d["decision"]))
    if differs and not (real and (mid in audit or allowed_by_decision(mid))):
        out.append(head[mid])
        a, b = content(head[mid]), content(ln)
        changed = [cols[i] for i in range(len(cols)) if a[i] != b[i]]
        (reverts if changed else same).append((mid, changed))
    else:
        out.append(ln)

tmp = OUT + ".tmp"
os.makedirs(tmp)
PAIR_FILES = ("pairs.tsv", "pairs_shared_reads.tsv")
for f in sorted(os.listdir(NEW)):
    p = os.path.join(NEW, f)
    if os.path.isfile(p) and f not in ("measurements.tsv", "build_info.json", "CHANGES.md") \
            + PAIR_FILES:
        shutil.copy2(p, os.path.join(tmp, f))

# A held-back row keeps the head's pairs too: the pairs are derived from the measurement
# directories, so a whole rebuild re-derives them from the same reverted source. Every pair that
# names a held-back measurement comes from the head's file; every other pair from the rebuild's.
held = {m for m, _ in reverts}
pairs_restored = {}
for f in PAIR_FILES:
    hp, np_ = os.path.join(HEAD, f), os.path.join(NEW, f)
    if not os.path.exists(np_):
        continue
    nl = open(np_).read().splitlines()
    hl = open(hp).read().splitlines() if os.path.exists(hp) else [nl[0]]
    if hl[0] != nl[0]:
        sys.exit(f"{f}: the head and the rebuild do not share a column order")
    ia, ib = nl[0].split("\t").index("a"), nl[0].split("\t").index("b")

    def touches(ln):
        x = ln.split("\t")
        return x[ia] in held or x[ib] in held
    keep_new = [ln for ln in nl[1:] if not touches(ln)]
    from_head = [ln for ln in hl[1:] if touches(ln)]
    pairs_restored[f] = {"from_head": len(from_head),
                         "rebuilt_dropped": sum(1 for ln in nl[1:] if touches(ln))}
    open(os.path.join(tmp, f), "w").write("\n".join([nl[0]] + keep_new + from_head) + "\n")
open(os.path.join(tmp, "measurements.tsv"), "w").write("\n".join(out) + "\n")
info = json.load(open(os.path.join(NEW, "build_info.json")))
info["held_back_from_head"] = [m for m, _ in reverts]
info["changes_allowed"] = sorted({r for _, r in let_through})
info["changes_pending"] = sorted(pending)
info["changes_reversed"] = sorted(reversed_)
info["pairs_held_back"] = pairs_restored
info["held_back_rule"] = (
    "a row the head holds keeps the head's line unless the processing audit listed it")
json.dump(info, open(os.path.join(tmp, "build_info.json"), "w"), indent=1)
shutil.copy2(os.path.join(NEW, "CHANGES.md"), os.path.join(tmp, "CHANGES.md"))
with open(os.path.join(tmp, "CHANGES.md"), "a") as fh:
    fh.write(f"\n## Rows held back from the head ({len(reverts)})\n\n"
             "A whole rebuild reads the measurement directories as they stand and so reverts any\n"
             "measurement an earlier correction rebuilt into its own store. These rows keep the\n"
             "head's line exactly.\n\n")
    for m, c in reverts:
        fh.write(f"- `{m}`: {', '.join(c)}\n")
os.replace(tmp, OUT)

print(f"wrote {OUT}: {len(out) - 1} rows in all; {len(let_through)} changed rows allowed; "
      f"{len(same)} unchanged rows keep the head's line, so the tables stay an exact superset; "
      f"{len(reverts)} rows HELD BACK because the rebuild would have changed them")
for f, c in pairs_restored.items():
    print(f"  {f}: {c['from_head']} pairs naming a held-back row come from the head; "
          f"{c['rebuilt_dropped']} rebuilt pairs naming one are dropped")
by_reason = collections.Counter(r for _, r in let_through)
for reason, n in by_reason.most_common():
    print(f"  allowed {n:4d} rows, by {reason}")
for m, r in let_through[:10]:
    if r != "the processing audit":
        print(f"    allowed {m}, by {r}")
for m, c in reverts:
    print(f"  HELD BACK {m}: the rebuild would have changed {', '.join(c)}")
for pat, r in pending.items():
    n = sum(1 for ln in new_lines[1:] if ln.split("\t")[idx].split(".")[0] == pat
            or ln.split("\t")[idx] == pat)
    print(f"  PENDING {pat} ({r['decision']}): {n} rows still hold the head's line, because "
          f"the new source is not in place yet")
for pat, r in reversed_.items():
    print(f"  REVERSED {pat} ({r['decision']}): the change was undone, so its rows keep the "
          f"head's line")
