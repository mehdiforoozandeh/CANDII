"""Step F2 controller (BUILD_PLAN.md sections 6 and 8; DECISIONS.md agent rows aq, az; ruling 36). Run once an hour.

(1) Collect the attempt records out/<srx>.a<k>.json. A claim older than 2 h with no record is a failed attempt
    ("worker ended without result") and is queued again (attempt k + 1, due 1 h later) when k < 3.
(2) Per experiment: route B when an attempt gave d; route C with its reason when route B has no local maximum,
    when 3 attempts failed, or when the largest ENA run has fewer than 2 M reads (tables/prefilter_C.tsv).
(3) Concurrency (agent row az): attempts finished in the last 60 min; when at least 10 finished and fewer than
    10% failed, and the last doubling was at least 55 min ago, the array throttle doubles (cap CAP).
(4) Stop rule (section 8): when more than 25% of the experiments finished in the last 60 min (at least 20) end on
    route C for a stream failure, the worker arrays are held and state/PAUSED is written.
(5) When units are due and no worker task is pending, a new worker array is submitted at the current throttle.
(6) Writes tables/d_table_<cluster>.tsv (finished experiments) and tables/attempts_<cluster>.tsv.
Since 2026-12-20 22:00 UTC downloads and alignments are separate pools (worker.sbatch MODE=dl, job name
epi4d_fraglen_w, arrays in state/arrays.txt; MODE=aln, job name epi4d_fraglen_a, arrays in state/aarrays.txt). A
downloaded unit waits in state/aq.tsv with its reads in reads/; an alignment claim (state/aclaims.log) older than
2 h with no record goes back to aq.tsv while its reads file exists. Throttle, stop rule and doubling apply to the
download pool; the alignment pool runs at state/athrottle (default 100).
--timebox, or any run after DEADLINE (ruling 36 as moved by the PI on 2026-12-20: 2026-12-22 08:00 UTC): cancel the
download arrays, and mark d_route C, d_reason "time box", every unfinished experiment with no reads on disk (no
reads file, not in aq.tsv, no live alignment claim). Alignments of saved reads go on after the cutoff, and the
controller keeps running until every unit is final.

usage: ctl.py W CLUSTER [--timebox] [--dry]
"""
import fcntl, glob, json, os, subprocess, sys, time
from datetime import datetime, timezone
import pandas as pd

W, CL = sys.argv[1], sys.argv[2]
DEADLINE = 1797926400                     # 2026-12-22 08:00 UTC (ruling 36 as moved by the PI, 2026-12-20)
TIMEBOX, DRY = "--timebox" in sys.argv or time.time() >= DEADLINE, "--dry" in sys.argv
CAP, ARRAY_N, NMIN = 64, 300, 2000000     # CAP: download slots (each 4 fastq-dump ranges)
now = time.time()
utc = lambda t: datetime.fromtimestamp(t, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
ts = lambda s: datetime.strptime(s, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc).timestamp()
log = open(f"{W}/state/ctl.log", "a")


def say(*a):
    m = f"{utc(time.time())} " + " ".join(map(str, a))
    print(m, flush=True); log.write(m + "\n"); log.flush()


def sh(cmd):
    if DRY:
        say("DRY", cmd); return ""
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    say("$", cmd, "->", r.returncode, (r.stdout + r.stderr).strip()[:300])
    return r.stdout


def queue_append(lines):
    with open(f"{W}/state/queue.lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        with open(f"{W}/state/queue.tsv", "a") as q:
            q.writelines(lines)


def aqueued():
    if not os.path.exists(f"{W}/state/aq.tsv"):
        return []
    with open(f"{W}/state/aq.tsv.lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        return [l.rstrip("\n").split("\t") for l in open(f"{W}/state/aq.tsv") if l.strip()]


def queued():
    with open(f"{W}/state/queue.lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        return [l.rstrip("\n").split("\t") for l in open(f"{W}/state/queue.tsv") if l.strip()]


U = pd.read_csv(f"{W}/tables/mine_{CL}.tsv", sep="\t")            # this cluster's units (srx)
mine = list(U.srx)
pre = pd.read_csv(f"{W}/tables/prefilter_C.tsv", sep="\t")
pre = pre[pre.srx.isin(mine)].set_index("srx")

# (1) attempt records, and stale claims
A = {}
for f in glob.glob(f"{W}/out/*.a[0-9].json"):
    try:
        r = json.load(open(f)); A[(r["srx"], int(r["attempt"]))] = r
    except Exception as e:  # noqa: BLE001
        say("bad record", f, repr(e)[:100])
Q = queued()
inq = {(s, int(k)) for s, k, _ in Q}
AQ = aqueued()
inaq = {(r[0], int(r[1])) for r in AQ}
ondisk = {tuple(os.path.basename(f)[:-6].rsplit(".a", 1)) for f in glob.glob(f"{W}/reads/*.a[0-9].fq.gz")}
ondisk = {(s, int(k)) for s, k in ondisk}
aclaims = {}                       # (srx, k) -> (time, aq line) of the last alignment claim
if os.path.exists(f"{W}/state/aclaims.log"):
    for l in open(f"{W}/state/aclaims.log"):
        p = l.rstrip("\n").split(" ", 3)
        try:
            f = p[3].split("\t"); aclaims[(f[0], int(f[1]))] = (ts(p[0]), p[3])
        except (IndexError, ValueError):
            continue
newq, newaq = [], []
for key, (t, line) in aclaims.items():   # an alignment that died: its reads go back to the alignment queue
    if key not in A and key not in inaq and key in ondisk and now - t >= 7200:
        newaq.append(line + "\n"); say("stale alignment claim", *key)
if newaq and not DRY:
    with open(f"{W}/state/aq.tsv.lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        open(f"{W}/state/aq.tsv", "a").writelines(newaq)
    for key, (t, line) in aclaims.items():
        if line + "\n" in newaq:
            open(f"{W}/state/aclaims.log", "a").write(f"{utc(now)} ctl-requeue {line}\n")
downloaded = inaq | ondisk | set(aclaims)
if os.path.exists(f"{W}/state/claims.log"):
    for l in open(f"{W}/state/claims.log"):
        p = l.split()
        if len(p) < 6:
            continue
        try:   # concurrent appends from workers can tear a line ('026-12-20T18:10:19Z' crashed ctl from 19:06 UTC)
            t, wkr, srx, k = ts(p[0]), p[1], p[3], int(p[5])
        except ValueError:
            continue
        if (srx, k) in A or (srx, k) in downloaded or now - t < 7200:
            continue
        r = dict(srx=srx, attempt=k, run=p[7] if len(p) > 7 else "", reads=0, status="fail",
                 reason="worker ended without result", d=None, prefix=None, t_stream=None, t_align=None,
                 t_xcor=None, bytes=0, cluster=CL, worker=wkr, host="", finished_utc=utc(now))
        A[(srx, k)] = r
        if not DRY:
            json.dump(r, open(f"{W}/out/{srx}.a{k}.json", "w"))
        if k < 3 and (srx, k + 1) not in inq and (srx, k + 1) not in A:
            newq.append(f"{srx}\t{k + 1}\t{int(now + 3600)}\n")
        say("stale claim", srx, k)
if newq and not DRY:
    queue_append(newq)

# (2) per-experiment result
by = {}
for (s, k), r in A.items():
    by.setdefault(s, []).append(r)
rows = []
for s in mine:
    if s in pre.index:
        rows.append(dict(srx=s, d="", d_route="C", d_reason=pre.loc[s, "d_reason"], attempts=0, run=pre.loc[s, "run"],
                         reads=0, cluster=CL, finished_utc=pre.loc[s, "finished_utc"]))
        continue
    rs = sorted(by.get(s, []), key=lambda r: int(r["attempt"]))
    ok = [r for r in rs if r["status"] == "ok"]
    for r in rs:   # an alignment error on >= 2 M streamed reads is not a stream failure (records before 13:15 UTC)
        if r["status"] == "fail" and r["reason"].startswith("alignment or cross") and int(r["reads"]) >= NMIN:
            r["status"] = "alnfail"
        # bowtie2-align aborts (SIGABRT) of the combined ENA-stream worker (records with no "src", before 2026-12-20
        # 22:00 UTC) are a worker defect, not a property of the reads: they do not count; requeue_alnfail.py retries them
        if r["status"] == "alnfail" and "src" not in r and r["reason"].startswith("bowtie2 failed"):
            r["status"] = "superseded"
    rs = [r for r in rs if r["status"] != "superseded"]
    nm = [r for r in rs if r["status"] in ("nomax", "alnfail")]
    fails = [r for r in rs if r["status"] == "fail"]
    last = rs[-1] if rs else None
    if ok:
        r = ok[0]; route, why, d = "B", r["reason"], int(r["d"])
    elif nm:
        r = nm[0]; route, why, d = "C", r["reason"], ""
    elif len(fails) >= 3:
        r = last; route, why, d = "C", f"stream failed 3 times; last: {r['reason']}", ""
    else:
        continue
    rows.append(dict(srx=s, d=d, d_route=route, d_reason=why, attempts=len(rs), run=r["run"], reads=r["reads"],
                     cluster=CL, finished_utc=r["finished_utc"]))
done = {r["srx"] for r in rows}
if not DRY:
    with open(f"{W}/state/queue.lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        ql = open(f"{W}/state/queue.tsv").readlines()
        keep = [l for l in ql if l.split("\t")[0] not in done]
        if len(keep) < len(ql):
            open(f"{W}/state/queue.tsv", "w").writelines(keep)
            say("dropped", len(ql) - len(keep), "queued units that are already final")

# worker arrays of this route
arrays = [l.split()[0] for l in open(f"{W}/state/arrays.txt")] if os.path.exists(f"{W}/state/arrays.txt") else []
sq = sh(f"squeue -h -u $USER -n epi4d_fraglen_w -o '%F %t'") if arrays else ""
live = [l.split() for l in sq.splitlines() if l.split() and l.split()[0] in arrays]
n_run = sum(1 for _, st in live if st == "R"); n_pd = sum(1 for _, st in live if st == "PD")
live_arrays = sorted({a for a, _ in live})

aarrays = [l.split()[0] for l in open(f"{W}/state/aarrays.txt")] if os.path.exists(f"{W}/state/aarrays.txt") else []
asq = sh(f"squeue -h -u $USER -n epi4d_fraglen_a -o '%F %t'") if aarrays else ""
alive = [l.split() for l in asq.splitlines() if l.split() and l.split()[0] in aarrays]
a_run = sum(1 for _, st in alive if st == "R"); a_pd = sum(1 for _, st in alive if st == "PD")
inflight = {s for s, k in downloaded if (s, k) not in A}
if TIMEBOX:
    for a in live_arrays:
        sh(f"scancel {a}")
    for s in mine:
        if s not in done and s not in inflight:
            rs = by.get(s, [])
            rows.append(dict(srx=s, d="", d_route="C", d_reason="time box", attempts=len(rs),
                             run=(rs[-1]["run"] if rs else ""), reads=(rs[-1]["reads"] if rs else 0), cluster=CL,
                             finished_utc=utc(now)))
    if not DRY:
        open(f"{W}/state/TIMEBOX_DONE", "w").write(utc(now) + "\n")

# (3) throttle and (4) stop rule
T = int(open(f"{W}/state/throttle").read()) if os.path.exists(f"{W}/state/throttle") else 18
recent = [r for r in A.values() if now - ts(r["finished_utc"]) <= 3600]
nf = sum(r["status"] == "fail" for r in recent)
frac = nf / len(recent) if recent else float("nan")
hist = f"{W}/state/throttle.tsv"
lastdbl = max([ts(l.split()[0]) for l in open(hist) if "double" in l] or [0]) if os.path.exists(hist) else 0
action = "keep"
fin_recent = [r for r in rows if r["finished_utc"] and now - ts(r["finished_utc"]) <= 3600 and r["attempts"]]
c_stream = sum(r["d_route"] == "C" and r["d_reason"].startswith("stream failed") for r in fin_recent)
if not TIMEBOX and len(fin_recent) >= 20 and c_stream / len(fin_recent) > 0.25 and not os.path.exists(f"{W}/state/PAUSED"):
    action = "pause"
    for a in live_arrays:
        sh(f"scontrol hold {a}")
    if not DRY:
        open(f"{W}/state/PAUSED", "w").write(f"{utc(now)} {c_stream}/{len(fin_recent)} on route C for a stream failure\n")
elif not TIMEBOX and len(recent) >= 10 and frac < 0.10 and T < CAP and now - lastdbl >= 55 * 60 \
        and not os.path.exists(f"{W}/state/PAUSED"):
    T = min(2 * T, CAP); action = "double"
    for a in live_arrays:
        sh(f"scontrol update JobId={a} ArrayTaskThrottle={T}")
    if not DRY:
        open(f"{W}/state/throttle", "w").write(f"{T}\n")
if not DRY:
    with open(hist, "a") as h:
        h.write(f"{utc(now)}\t{T}\t{len(recent)}\t{nf}\t{frac:.3f}\t{action}\n")

# (5) worker supply
Q = queued()
due = sum(1 for _, _, t in Q if int(t) <= now)
if not TIMEBOX and due and n_pd == 0 and n_run < T and not os.path.exists(f"{W}/state/PAUSED"):
    o = sh(f"cd {W} && MODE=dl CLUSTER={CL} sbatch --parsable --job-name=epi4d_fraglen_w --mem=8000M --array=0-{ARRAY_N - 1}%{T} "
           f"--export=ALL code/worker.sbatch")
    if o.strip():
        open(f"{W}/state/arrays.txt", "a").write(f"{o.strip().split(';')[0]} {utc(now)} throttle {T}\n")
AT = int(open(f"{W}/state/athrottle").read()) if os.path.exists(f"{W}/state/athrottle") else 100
AQ = aqueued()
if AQ and a_pd == 0 and a_run < AT:
    o = sh(f"cd {W} && MODE=aln CLUSTER={CL} sbatch --parsable --job-name=epi4d_fraglen_a --array=0-{ARRAY_N - 1}%{AT} "
           f"--export=ALL code/worker.sbatch")
    if o.strip():
        open(f"{W}/state/aarrays.txt", "a").write(f"{o.strip().split(';')[0]} {utc(now)} throttle {AT}\n")

# (6) tables
D = pd.DataFrame(rows, columns=["srx", "d", "d_route", "d_reason", "attempts", "run", "reads", "cluster", "finished_utc"])
if not DRY:
    D.to_csv(f"{W}/tables/d_table_{CL}.tsv.tmp", sep="\t", index=False)
    os.replace(f"{W}/tables/d_table_{CL}.tsv.tmp", f"{W}/tables/d_table_{CL}.tsv")
    pd.DataFrame(list(A.values())).to_csv(f"{W}/tables/attempts_{CL}.tsv", sep="\t", index=False)
    # the merged table: every cluster's partial table present in tables/ (a Solar partial is copied in, if any)
    M = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in sorted(glob.glob(f"{W}/tables/d_table_*.tsv"))])
    M.drop_duplicates("srx").to_csv(f"{W}/tables/d_table.tsv.tmp", sep="\t", index=False)
    os.replace(f"{W}/tables/d_table.tsv.tmp", f"{W}/tables/d_table.tsv")
say(f"units {len(mine)} final {len(D)} (B {int((D.d_route == 'B').sum())}, C {int((D.d_route == 'C').sum())}); "
    f"attempts {len(A)}; queue {len(Q)} (due {due}); workers running {n_run} pending {n_pd}; "
    f"last hour {len(recent)} attempts, {nf} failed; throttle {T} ({action}); "
    f"aq {len(AQ)}, reads on disk {len(ondisk)}, aligners running {a_run} pending {a_pd} (throttle {AT})")
