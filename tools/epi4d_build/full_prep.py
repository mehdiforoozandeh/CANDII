"""Full-scale conversion (step F3), job list of one batch on one cluster: every route-F track of the build list
whose bigWig is in this cluster's mirror, whose fragment length d is final, that has no QC sidecar yet, and
that no earlier batch listed (--retry lists those again, for failed tasks).

usage: full_prep.py BUILD_LIST.tsv D_TABLE.tsv MIRROR_DIR CLUSTER WORKDIR BATCH [--done-dirs D1,D2] [--max N] [--want T]

d final: the d table row has a numeric d (route B). A control takes the d of its ChIP experiment (ruling 30,
column d_from_chip_srx). Tracks without a final d wait for a later batch; after the cutoff of ruling 44
(2026-12-22 08:00 UTC) a route C batch gives them d (not built here). Build-list order, so batches are reproducible.
Writes WORKDIR/lists/BATCH.txt (srx assay layout read_length d d_route, space separated, for full_convert.sbatch)
and appends the batch rows to WORKDIR/jobs_all.tsv (the columns of pilot_jobs_all.tsv, read by pilot_report.py).
Prints the counts: listed, done, no bigWig, waiting for d, in this batch."""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

ap = argparse.ArgumentParser()
for k in ("build_list", "d_table", "mirror", "cluster", "workdir", "batch"):
    ap.add_argument(k)
ap.add_argument("--done-dirs", default="")
ap.add_argument("--max", type=int, default=0)
ap.add_argument("--want", default="", help="tsv srx<TAB>want: a bigWig counts only when its size equals want (copied mirrors)")
ap.add_argument("--route-c", action="store_true", help="after the time box (ruling 44): a track with no final d takes "
                "route C (route_c.py; a control takes route C of its ChIP experiment)")
ap.add_argument("--dry", action="store_true", help="count only: write nothing, call no route C")
ap.add_argument("--retry", action="store_true", help="also list tracks of earlier batches that have no QC sidecar")
a = ap.parse_args()
B = pd.read_csv(a.build_list, sep="\t", dtype={"srx": str, "d_from_chip_srx": str})
BALL = B.drop_duplicates("srx").set_index("srx")
B = B[B.route == "F"]
DT = pd.read_csv(a.d_table, sep="\t", dtype={"srx": str}).drop_duplicates("srx", keep="last").set_index("srx")
DT = DT[pd.to_numeric(DT.d, errors="coerce").notna()]
have = {f[:-3] for f in os.listdir(a.mirror) if f.endswith(".bw")}
incomplete = 0
if a.want:      # a copy in progress (Globus writes in place): only files whose size equals the source size
    want = pd.read_csv(a.want, sep="\t", header=None, names=["srx", "want"], dtype={"srx": str}).drop_duplicates("srx", keep="last")
    want = dict(zip(want.srx, want.want))
    ok = {s for s in have if s in want and os.path.getsize(f"{a.mirror}/{s}.bw") == int(want[s])}
    incomplete, have = len(have) - len(ok), ok
done = set()
for d in [x for x in a.done_dirs.split(",") if x] + [f"{a.workdir}/out"]:
    if os.path.isdir(d):
        done |= {f[:-8] for f in os.listdir(d) if f.endswith(".qc.json")}
ja = f"{a.workdir}/jobs_all.tsv"
if not a.retry and os.path.exists(ja):     # a track of an earlier batch may still be queued: never list it twice
    done |= set(pd.read_csv(ja, sep="\t", dtype={"srx": str}).srx)
lay = {"SINGLE": "SE", "PAIRED": "PE"}
rows, wait, nobw, rc_fail = [], 0, 0, 0
RCC = {}


def route_c_d(src):
    """route C d of experiment src (cached), or None when src is not in the build list or route C fails"""
    if src not in RCC:
        try:
            import route_c as RC
            b = BALL.loc[src]
            c = RC.route_c(src, b.assay, b.layout, int(b.read_length_listed))
            RCC[src] = (c["d"], f"time box: route C ({c['d_rule']}, MACS2 d {c['macs_d']})")
        except Exception as e:  # noqa: BLE001
            print(f"route C failed for {src}: {e!r}"[:200], file=sys.stderr)
            RCC[src] = None
    return RCC[src]
for r in B.itertuples():
    if r.srx not in have:
        nobw += 1
        continue
    if r.srx in done:
        continue
    src = r.d_from_chip_srx if r.assay == "control" else r.srx
    if not isinstance(src, str) or src not in DT.index:
        wait += 1
        if not a.route_c:
            continue
        if a.dry or not isinstance(src, str):
            rc_fail += not isinstance(src, str)
            continue
        c = route_c_d(src)
        if c is None:
            rc_fail += 1
            continue
        d, route, reason = c[0], "C", c[1]
    else:
        t = DT.loc[src]
        d, route, reason = int(round(float(t.d))), str(t.d_route), str(t.d_reason) if pd.notna(t.d_reason) else ""
    rows.append(dict(srx=r.srx, assay=r.assay, layout=lay[r.layout], read_length=int(r.read_length_listed),
                     d=d, d_route=route, d_reason=reason, d_source_srx=src, log_ok=1, v2=0, cluster=a.cluster, batch=a.batch))
O = pd.DataFrame(rows)
if a.max and len(O) > a.max:
    O = O.iloc[:a.max]
os.makedirs(f"{a.workdir}/lists", exist_ok=True)
if len(O) and not a.dry:
    O[["srx", "assay", "layout", "read_length", "d", "d_route"]].to_csv(f"{a.workdir}/lists/{a.batch}.txt", sep=" ",
                                                                     index=False, header=False)
    O.to_csv(ja, sep="\t", index=False, mode="a", header=not os.path.exists(ja))
print(f"route F listed {len(B)}; in this mirror {len(have & set(B.srx))}; done {len(done & set(B.srx))}; "
      f"no bigWig here {nobw}; incomplete copies {incomplete}; waiting for d {wait}"
      + (f"; route C {'(dry) ' if a.dry else ''}listed {wait - rc_fail}, route C failed {rc_fail}" if a.route_c else "")
      + f"; batch {a.batch}: {len(O)}")
