"""Free Fir /scratch (foreman ruling L34, 2026-12-21): delete step E's own transient files that no
running work needs, and list every deletion in a TSV.

    python clean_fir.py --kit <kit> --root /scratch/mforooz/epi4d_build/encode --out <tsv> [--do]

Deleted, in each pass directory (first pass `<root>`, second pass `<root>/p2`, third `<root>/p3`):
  work/<mid>   of a measurement that is not done (a .fail marker, or no marker) and not in a running
               unit: every file of 10 MB or more (logs, meta.json and the other small files stay,
               so the failure stays diagnosable);
  reads/<mid>  of the same measurements (prepared tagAligns, all transient);
  dl/<file>    a downloaded BAM (or .part, .md5ok) that no running unit and no live pool claim
               needs.
A running unit is a task of a step E array in squeue (its list file, as pool_queue.py reads it), or
a pool unit whose fetch or count claim has a live owner. Without --do it only writes the TSV.
"""
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path

BIG = 10 * 2**20


def rd(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--kit", required=True)
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--do", action="store_true")
    a = ap.parse_args()
    K, R = Path(a.kit), Path(a.root)
    E = K / "configs/epi4d_build/encode"
    sys.path.insert(0, str(K / "tools/epi4d_build"))
    import encode_pool as P
    import pool_queue as Q

    units = {}
    for f, cat in (("units.tsv", "catalogue"), ("units_p2.tsv", "catalogue_p2"),
                   ("units_p3.tsv", "catalogue_p3")):
        for u in rd(E / f):
            units[u["unit_id"]] = set(filter(None, u["members"].split(","))) | (
                {u["control"]} if u["control"] else set())
    running = Q.running_units()
    alive = P.squeue_alive()
    if not alive:
        raise SystemExit("squeue lists nothing: refuse to clean")
    pool = R / "pool"
    for sub in ("fetch", "count"):
        for c in (pool / sub).glob("*.claim"):
            key = c.name[:-6]
            uid = key.split("_")[1]
            fres, cres = P.result(pool / "fetch", key), P.result(pool / "count", key)
            if sub == "fetch" and fres == "ok" and cres not in ("done", "fail"):
                running.add(uid)  # fetched, waiting for its count
                continue
            if P.result(pool / sub, key):
                continue
            try:
                own = (c / "owner").read_text().split("\t")[0]
            except FileNotFoundError:
                running.add(uid)  # a claim being made: keep
                continue
            if own in alive:
                running.add(uid)
    protect = set()
    for u in running:
        protect |= units.get(u, set())
    files = set()
    for cat in ("catalogue", "catalogue_p2", "catalogue_p3"):
        for r in rd(E / cat / "inputs.tsv"):
            if r["unit_id"] in protect:
                files.add(r["file"])
    rows = []
    for d in (R, R / "p2", R / "p3"):
        st = d / "status"
        done = {p.name[:-5] for p in st.glob("*.done")} if st.is_dir() else set()
        for sub in ("work", "reads"):
            base = d / sub
            if not base.is_dir():
                continue
            for w in base.iterdir():
                mid = w.name
                if mid in done or mid in protect or not w.is_dir():
                    continue
                why = "failed" if (st / f"{mid}.fail").exists() else "not done, not running"
                for root, _, fs in os.walk(w):
                    for f in fs:
                        p = Path(root) / f
                        n = p.lstat().st_size
                        if sub == "reads" or n >= BIG:
                            rows.append({"path": str(p), "bytes": n, "reason": f"{sub}: {why}"})
        dl = d / "dl"
        if dl.is_dir():
            for e in os.scandir(dl):
                base = e.name.removesuffix(".md5ok").removesuffix(".part")
                if base not in files:
                    rows.append({"path": e.path, "bytes": e.stat().st_size,
                                 "reason": "dl: no running unit or live claim needs it"})
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, ["path", "bytes", "reason"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tot = {}
    for r in rows:
        k = r["reason"].split(":")[0] + ":" + r["reason"].split(": ")[1][:20]
        tot[k] = tot.get(k, 0) + r["bytes"]
    print(f"running units {len(running)}, protected measurements {len(protect)}, files {len(files)}")
    print("; ".join(f"{k} {v / 1e12:.3f} TB" for k, v in sorted(tot.items())),
          f"| total {sum(r['bytes'] for r in rows) / 1e12:.3f} TB in {len(rows)} files")
    if a.do:
        for r in rows:
            try:
                os.unlink(r["path"])
            except FileNotFoundError:
                pass
        print("deleted")
    return 0


if __name__ == "__main__":
    sys.exit(main())
