"""Step E ledger: assign the work units of `configs/epi4d_build/encode/units.tsv` to clusters.

    python tools/epi4d_build/encode_ledger.py [--nibi 3 --solar 2] [--gate-n 30]

Writes `configs/epi4d_build/encode/ledger.tsv` (unit_id, cluster, n_members, bytes, state) and one
unit list per cluster (`units_<cluster>.txt`, in the order of units.tsv: largest units first). The
probe units (`probe_units.txt`) ran on both clusters; the ledger gives them to Nibi, state `probe`.
The shares are a weighted round robin over the units in size order (default 3 Nibi : 2 Solar, the
60% / 40% of BUILD_PLAN.md section 2), so each cluster gets a mix of large and small units.
`gate_sample.txt`: the gate (b) sample, a seeded draw of --gate-n measurements from the Nibi units
(gates run on Nibi, whose work directories are on shared storage), plus every probe measurement.
"""
from __future__ import annotations

import argparse
import csv
import random
from pathlib import Path

D = Path(__file__).resolve().parents[2] / "configs" / "epi4d_build" / "encode"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--nibi", type=int, default=3)
    ap.add_argument("--solar", type=int, default=2)
    ap.add_argument("--gate-n", type=int, default=30)
    a = ap.parse_args()
    units = list(csv.DictReader(open(D / "units.tsv"), delimiter="\t"))
    probe = set((D / "probe_units.txt").read_text().split())
    wheel = ["nibi"] * a.nibi + ["solar"] * a.solar
    rows, k = [], 0
    for u in units:
        if u["unit_id"] in probe:
            cl, st = "nibi", "probe"
        else:
            cl, st = wheel[k % len(wheel)], "planned"
            k += 1
        rows.append({"unit_id": u["unit_id"], "cluster": cl, "n_members": u["n_members"],
                     "bytes": u["bytes"], "state": st})
    with open(D / "ledger.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for cl in ("nibi", "solar"):
        ids = [r["unit_id"] for r in rows if r["cluster"] == cl and r["state"] == "planned"]
        (D / f"units_{cl}.txt").write_text("\n".join(ids) + "\n")
        nb = sum(int(r["bytes"]) for r in rows if r["cluster"] == cl and r["state"] == "planned")
        nm = sum(int(r["n_members"]) for r in rows if r["cluster"] == cl and r["state"] == "planned")
        print(f"{cl}: {len(ids)} units, {nm} ChIP/other members, {nb / 1e12:.2f} TB of inputs")
    nibi = {r["unit_id"] for r in rows if r["cluster"] == "nibi" and r["state"] == "planned"}
    pool, probe_ids = [], []
    for u in units:
        mids = [m for m in u["members"].split(",") if m]
        if u["control_kind"] == "control_built":
            mids.append(u["control"])
        (probe_ids if u["unit_id"] in probe else pool if u["unit_id"] in nibi else []).extend(mids)
    sample = sorted(random.Random(20261220).sample(sorted(pool), a.gate_n))
    (D / "gate_sample.txt").write_text("\n".join(sorted(probe_ids) + sample) + "\n")
    print(f"gate sample: {len(probe_ids)} probe + {len(sample)} drawn")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
