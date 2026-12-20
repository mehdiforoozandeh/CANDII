"""Cross-cluster identity gate (CP1b, BUILD_PLAN.md section 2) for step E.

    python tools/epi4d_build/identity_encode.py

Reads `digest_probe_<cluster>.tsv` (written on each cluster by `epi4d collect digest` over the
probe measurements; content_sha256 hashes every dataset's name, dtype, shape and bytes) over ssh and
compares the content hash of each (measurement, file) across clusters. Prints one line per pair of
clusters: files in both, equal, different; exit 1 when any file differs.
"""
from __future__ import annotations

import csv
import io
import itertools
import subprocess
import sys

PATHS = {"fir": "/scratch/mforooz/epi4d_build/encode/digest_probe_fir.tsv",
         "nibi": "/scratch/mforooz/epi4d_build/encode/digest_probe_nibi.tsv",
         "solar": "/project/compbio-lab/mfa76/epi4d_build/encode/digest_probe_solar.tsv"}


def main() -> int:
    got = {}
    for cl, p in PATHS.items():
        r = subprocess.run(["ssh", "-o", "BatchMode=yes", cl, f"cat {p}"], capture_output=True,
                           text=True)
        if r.returncode != 0:
            print(f"{cl}: no digest ({p})")
            continue
        got[cl] = {(x["measurement_id"], x["file"]): x["content_sha256"]
                   for x in csv.DictReader(io.StringIO(r.stdout), delimiter="\t")}
        print(f"{cl}: {len(got[cl])} files")
    bad = 0
    for a, b in itertools.combinations(sorted(got), 2):
        both = sorted(set(got[a]) & set(got[b]))
        diff = [k for k in both if got[a][k] != got[b][k]]
        bad += len(diff)
        print(f"{a} vs {b}: {len(both)} files in both, {len(both) - len(diff)} equal, "
              f"{len(diff)} differ" + (f", e.g. {diff[:3]}" if diff else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
