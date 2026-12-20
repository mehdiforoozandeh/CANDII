"""Step F2: move part of the Nibi queue to a second worker pool on Fir (2026-12-20). Run once, on the Nibi login node.

Fixed rule: an experiment moves to Fir when (a) its queue row is attempt 1 (never claimed), (b) it has no attempt
record in out/ and no line in state/claims.log, and (c) the number of its accession (SRX12345 -> 12345) is even.
Everything else stays on Nibi, so no experiment runs on both clusters. Under the queue lock, the moved rows leave
state/queue.tsv; tables/mine_nibi.tsv loses them (the old table is kept as mine_nibi_presplit.tsv);
tables/mine_fir.tsv and tables/split_fir.tsv (srx, rule, utc) list them. Copy mine_fir.tsv to Fir.

usage: split_fir.py W
"""
import fcntl, glob, os, re, sys
from datetime import datetime, timezone

W = sys.argv[1]
utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
tried = {os.path.basename(f).split(".a")[0] for f in glob.glob(f"{W}/out/*.a[0-9].json")}
for l in open(f"{W}/state/claims.log"):
    p = l.split()
    if len(p) >= 4:
        tried.add(p[3])
assert not os.path.exists(f"{W}/tables/split_fir.tsv"), "split already done"
with open(f"{W}/state/queue.lock", "w") as lk:
    fcntl.flock(lk, fcntl.LOCK_EX)
    ql = open(f"{W}/state/queue.tsv").readlines()
    move = []
    for l in ql:
        s, k = l.split("\t")[:2]
        if k == "1" and s not in tried and int(re.sub(r"\D", "", s)) % 2 == 0:
            move.append(s)
    ms = set(move)
    open(f"{W}/state/queue.tsv.tmp", "w").writelines(l for l in ql if l.split("\t")[0] not in ms)
    os.replace(f"{W}/state/queue.tsv.tmp", f"{W}/state/queue.tsv")
mine = [l.strip() for l in open(f"{W}/tables/mine_nibi.tsv")][1:]
os.replace(f"{W}/tables/mine_nibi.tsv", f"{W}/tables/mine_nibi_presplit.tsv")
open(f"{W}/tables/mine_nibi.tsv", "w").write("srx\n" + "".join(s + "\n" for s in mine if s not in ms))
open(f"{W}/tables/mine_fir.tsv", "w").write("srx\n" + "".join(s + "\n" for s in move))
open(f"{W}/tables/split_fir.tsv", "w").write("srx\trule\tutc\n" + "".join(
    f"{s}\tattempt 1 in queue, never claimed, even accession number\t{utc}\n" for s in move))
print(f"{utc} moved {len(move)} of {len(ql)} queued units to Fir; Nibi keeps {len(mine) - len(move)} units")
