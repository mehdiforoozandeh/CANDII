"""Step E rate: measurements done per cluster, their input bytes, and the rate since the first start.

    python tools/epi4d_build/rate_encode.py        # reads the done markers over ssh (small text)

A done marker (`<status>/<measurement_id>.done`) holds: step, rc, wall seconds, host, job id, UTC
time of the end. Bytes are the catalogue's input bytes of the measurement (what its prep downloads,
plus unused unfiltered rows of non-ChIP measurements, so an upper bound).
"""
from __future__ import annotations

import csv
import datetime as dt
import subprocess
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CAT = REPO / "configs" / "epi4d_build" / "encode" / "catalogue"
ROOTS = {"fir": "/scratch/mforooz/epi4d_build/encode", "nibi": "/scratch/mforooz/epi4d_build/encode",
         "solar": "/project/compbio-lab/mfa76/epi4d_build/encode"}
HOUR0 = dt.datetime(2026, 12, 20, 11, 25, tzinfo=dt.timezone.utc)


def main() -> int:
    nbytes = defaultdict(int)
    for r in csv.DictReader(open(CAT / "inputs.tsv"), delimiter="\t"):
        if r["in_scope"] == "1" and r["bytes"].isdigit():
            nbytes[r["unit_id"]] += int(r["bytes"])
    total_b = sum(nbytes.values())
    now = dt.datetime.now(dt.timezone.utc)
    all_done = set()
    for cl, root in ROOTS.items():
        cmd = f"cd {root}/status 2>/dev/null && grep -H . *.done 2>/dev/null | grep -v '\\.prep\\.done'"
        r = subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=20", cl, cmd],
                           capture_output=True, text=True)
        rows = []
        for line in r.stdout.splitlines():
            name, rest = line.split(":", 1)
            f = rest.split("\t")
            rows.append((name.removesuffix(".done"), float(f[2]), f[5]))
        b = sum(nbytes.get(m, 0) for m, _, _ in rows)
        all_done |= {m for m, _, _ in rows}
        hours = (now - HOUR0).total_seconds() / 3600
        wall = sum(w for _, w, _ in rows) / 3600
        print(f"{cl}: {len(rows)} done, {b / 1e12:.3f} TB of inputs, "
              f"{b / 1e6 / max(1, (now - HOUR0).total_seconds()):.1f} MB/s since hour 0 "
              f"({hours:.1f} h), mean task wall {wall / max(1, len(rows)):.2f} h")
    done_b = sum(nbytes.get(m, 0) for m in all_done)
    print(f"all: {len(all_done)} of {len(nbytes)} measurements, {done_b / 1e12:.2f} of "
          f"{total_b / 1e12:.2f} TB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
