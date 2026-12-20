"""Build the Fir pool queue (encode_pool.py) from every Fir unit of step E that is not done and not
running: first pass (units.tsv, ledger cluster fir), second pass phase A (units_p2.tsv) and the
ctlmix rebuilds (units_p3.tsv phase C). Run on a Fir login node after the pending tasks of the
unit arrays are cancelled.

    python pool_queue.py --kit <kit> --root /scratch/mforooz/epi4d_build/encode --out <pool>/queue.tsv

Running units are read from squeue (%K array index, %o command: its list file). Order: largest
unit first, so the longest counts start early.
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
    out = subprocess.run(["squeue", "-u", __import__("os").environ["USER"], "-h", "-r", "-t", "R,CG",
                          "-o", "%j|%K|%o"], capture_output=True, text=True, check=True).stdout
    run = set()
    for line in out.splitlines():
        name, idx, cmd = line.split("|", 2)
        if not name.startswith("epi4d_enc") or not idx.isdigit():
            continue
        args = cmd.split()
        lst = next((x for x in args if x.endswith(".txt")), None)
        if lst and Path(lst).exists():
            ids = [x.strip() for x in open(lst) if x.strip()]
            if int(idx) < len(ids):
                run.add(ids[int(idx)])
    return run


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
            rows.append({"key": f"{pre}_{uid}", "config": cfg, "units": units, "catalogue": cat,
                         "unit_id": uid, "bytes": u["bytes"]})
    rows.sort(key=lambda r: -int(r["bytes"]))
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
