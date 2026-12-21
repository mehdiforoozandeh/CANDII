"""Build the Fir pool queue (encode_pool.py) from every Fir unit of step E that is not done and not
running: first pass (units.tsv, ledger cluster fir), second pass phase A (units_p2.tsv) and the
ctlmix rebuilds (units_p3.tsv phase C). Run on a Fir login node after the pending tasks of the
unit arrays are cancelled.

    python pool_queue.py --kit <kit> --root /scratch/mforooz/epi4d_build/encode --out <pool>/queue.tsv

Rerun it at any time: the pool tasks re-read the queue, and a failed unit comes back under a new
key. Running units are read from squeue (%F array job, %K index) and the array's sacct SubmitLine. Order: smallest
unit first, so fetched units are counted and their BAMs deleted soon (Fir /scratch space).
"""
from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path

PASSES = {  # key prefix: (config, units, catalogue, status root, unit filter)
    "p1": ("configs/epi4d_build/encode_fir.json", "configs/epi4d_build/encode/units.tsv",
           "configs/epi4d_build/encode/catalogue", ""),
    "p2": ("configs/epi4d_build/encode_fir_p2.json", "configs/epi4d_build/encode/units_p2.tsv",
           "configs/epi4d_build/encode/catalogue_p2", "p2"),
    "p3": ("configs/epi4d_build/encode_fir_p3.json", "configs/epi4d_build/encode/units_p3.tsv",
           "configs/epi4d_build/encode/catalogue_p3", "p3"),
}


def rd(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def running_units() -> set:
    """Unit ids of running tasks: the list file from the array's sbatch line (sacct SubmitLine)."""
    import os
    out = subprocess.run(["squeue", "-u", os.environ["USER"], "-h", "-r", "-t", "R,CG",
                          "-o", "%j|%F|%K"], capture_output=True, text=True, check=True).stdout
    lists, run = {}, set()
    for line in out.splitlines():
        name, arr, idx = line.split("|")
        if not name.startswith("epi4d_enc") or not idx.isdigit() \
                or name.startswith(("epi4d_enc_fetch", "epi4d_enc_count")):  # pool tasks
            continue
        if arr not in lists:
            sl = subprocess.run(["sacct", "-j", arr, "-X", "-n", "-o", "SubmitLine%4000"],
                                capture_output=True, text=True).stdout.split("\n")[0].split()
            lst = next((x for x in sl if x.endswith(".txt")), None)
            lists[arr] = [x.strip() for x in open(lst) if x.strip()] if lst and Path(lst).exists() else []
            if not lists[arr]:
                raise SystemExit(f"no list file for running array {arr} ({name})")
        if int(idx) < len(lists[arr]):
            run.add(lists[arr][int(idx)])
    return run


def key_for(pool: Path, base: str) -> str:
    """The unit's pool key: a unit whose fetch or count failed gets a new key (`_r1`, `_r2`, ...),
    so the pool takes it again; a key in progress keeps its name."""
    key, n = base, 0
    while ((pool / "fetch" / f"{key}.fail").exists() or (pool / "count" / f"{key}.fail").exists()):
        n += 1
        key = f"{base}_r{n}"
    return key


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--kit", required=True)
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    k, R = Path(a.kit), Path(a.root)
    run = running_units()
    led = {r["unit_id"]: r["cluster"] for r in rd(k / "configs/epi4d_build/encode/ledger.tsv")}
    rows = []
    for pre, (cfg, units, cat, sub) in PASSES.items():
        st = R / sub / "status" / "units" if sub else R / "status" / "units"
        for u in rd(k / units):
            uid = u["unit_id"]
            if pre == "p1" and led.get(uid) != "fir":
                continue
            if pre == "p2" and u["phase"] != "A":
                continue
            if pre == "p3" and u["phase"] != "C":
                continue
            if (st / f"{uid}.done").exists() or uid in run:
                continue
            rows.append({"key": key_for(Path(a.out).parent, f"{pre}_{uid}"), "config": cfg, "units": units, "catalogue": cat,
                         "unit_id": uid, "bytes": u["bytes"]})
    rows.sort(key=lambda r: int(r["bytes"]))  # smallest first: units land and drain fast (Fir /scratch space, 2026-12-21)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, ["key", "config", "units", "catalogue", "unit_id", "bytes"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    by = {}
    for r in rows:
        p = r["key"][:2]
        by[p] = (by.get(p, (0, 0))[0] + 1, by.get(p, (0, 0))[1] + int(r["bytes"]))
    print(f"running units {len(run)}; queue {len(rows)} units, "
          f"{sum(int(r['bytes']) for r in rows) / 1e12:.2f} TB; "
          + "; ".join(f"{p} {n} units {b / 1e12:.2f} TB" for p, (n, b) in sorted(by.items())))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
