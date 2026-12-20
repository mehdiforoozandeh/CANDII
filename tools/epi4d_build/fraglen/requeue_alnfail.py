"""Step F2: queue again every experiment of this cluster whose only result is a bowtie2-align abort of the combined
ENA-stream worker (status alnfail, reason "bowtie2 failed", no "src" field: records before 2026-12-20 22:00 UTC).
ctl.py no longer counts those records. Each gets one new download attempt (its last attempt + 1, due now), unless it
has an ok record, is already queued, or is downloaded. Run once, on the login node, after the old array has ended.

usage: requeue_alnfail.py W CLUSTER
"""
import fcntl, glob, json, os, sys, time
W, CL = sys.argv[1], sys.argv[2]
mine = {l.strip() for l in open(f"{W}/tables/mine_{CL}.tsv")} - {"srx"}
by = {}
for f in glob.glob(f"{W}/out/*.a[0-9].json"):
    r = json.load(open(f)); by.setdefault(r["srx"], []).append(r)
ondisk = {os.path.basename(f).split(".a")[0] for f in glob.glob(f"{W}/reads/*.fq.gz")}
aq = {l.split("\t")[0] for l in open(f"{W}/state/aq.tsv")} if os.path.exists(f"{W}/state/aq.tsv") else set()
add = []
with open(f"{W}/state/queue.lock", "w") as lk:
    fcntl.flock(lk, fcntl.LOCK_EX)
    inq = {l.split("\t")[0] for l in open(f"{W}/state/queue.tsv")}
    for s, rs in by.items():
        if s not in mine or s in inq or s in ondisk or s in aq or any(r["status"] == "ok" for r in rs):
            continue
        if any(r["status"] == "alnfail" and "src" not in r and r["reason"].startswith("bowtie2 failed") for r in rs):
            add.append(f"{s}\t{max(int(r['attempt']) for r in rs) + 1}\t{int(time.time())}\n")
    open(f"{W}/state/queue.tsv", "a").writelines(add)
open(f"{W}/state/requeue_alnfail.tsv", "a").writelines(add)
print(f"queued {len(add)} experiments again")
