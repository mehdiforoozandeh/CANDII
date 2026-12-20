"""Step F2 setup: the queue of attempt 1 and the experiments that cannot reach 2 M reads.

An experiment whose largest ENA run has 1 to 1,999,999 reads (ENA read_count) cannot give the 2 M reads route B
needs (METHODS.md section 3, step 7(c)); it takes route C now, with no stream. An experiment with no ENA run takes
route C ("no ENA run"), and so does one whose runs have no ENA FASTQ file. Runs with read_count 0 (unknown) are streamed.
usage: prefilter.py UNITS.tsv CLUSTER W   (writes W/tables/prefilter_C.tsv, W/tables/mine_<CLUSTER>.tsv,
                                           W/state/queue.tsv; the queue order is the units order)
"""
import sys, time
from datetime import datetime, timezone
import pandas as pd

units, cl, W = sys.argv[1:4]
U = pd.read_csv(units, sep="\t", dtype={"runs": str, "run_reads": str, "url1": str})
now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
pre, q = [], []
for u in U.itertuples():
    reads = [int(x) for x in str(u.run_reads).split(";") if x not in ("", "nan")]
    run0 = str(u.runs).split(";")[0] if u.runs == u.runs else ""
    if not reads:
        pre.append(dict(srx=u.srx, run="", d_reason="no ENA run", finished_utc=now))
    elif not any(x.startswith("http") for x in str(u.url1).split(";")):
        pre.append(dict(srx=u.srx, run=run0, d_reason="no ENA FASTQ file for any run", finished_utc=now))
    elif 0 < reads[0] < 2000000:
        pre.append(dict(srx=u.srx, run=run0, d_reason=f"largest run has {reads[0]} reads (< 2000000)", finished_utc=now))
    else:
        q.append(f"{u.srx}\t1\t0\n")
pd.DataFrame(pre, columns=["srx", "run", "d_reason", "finished_utc"]).to_csv(f"{W}/tables/prefilter_C.tsv", sep="\t", index=False)
U[["srx"]].to_csv(f"{W}/tables/mine_{cl}.tsv", sep="\t", index=False)
open(f"{W}/state/queue.tsv", "w").writelines(q)
print("units", len(U), "route C without a stream", len(pre), "queued", len(q))
