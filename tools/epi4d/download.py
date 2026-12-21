"""Download one catalogue input file with md5 verification (from the pilot's
`cruxvault/results/t399/pilot/download.py::fetch`).

    download.fetch(row, dl_dir) -> {"file", "bytes", "wall_s", "md5_ok", "attempts", "skipped"}
    python -m epi4d.download <inputs.tsv> <dl_dir> [--unit <unit_id>] [--streams N]

`row` is an `inputs.tsv` row (`file`, `url`, `md5`, `bytes`). The file lands at `<dl_dir>/<file>`,
and `<dl_dir>/<file>.md5ok` (the md5, one line) marks a verified copy; a file with its marker is not
fetched again. A copy whose md5 (or byte count, when `bytes` is a number) differs from the row is
deleted and fetched once more; a second mismatch raises RuntimeError. Nothing downloaded is executed.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor


def md5(path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def file_name(row) -> str:
    return row.get("file") or row["url"].rstrip("/").split("/")[-1]


def fetch(row, dl_dir) -> dict:
    name = file_name(row)
    dst = os.path.join(dl_dir, name)
    if os.path.exists(dst) and os.path.exists(dst + ".md5ok"):
        return {"file": name, "bytes": os.path.getsize(dst), "wall_s": 0.0, "md5_ok": True,
                "attempts": 0, "skipped": True}
    os.makedirs(dl_dir, exist_ok=True)
    want_bytes = int(row["bytes"]) if str(row.get("bytes", "")).isdigit() else None
    # Fir compute nodes see "transfer closed" (curl 18) on slow streams, about 9,300 times in
    # 10 h on 2026-12-21; ENCODE (S3) and IHEC both answer byte ranges (HTTP 206), so every retry
    # resumes the partial file at its byte offset (-C -). A server that refuses the resume (curl
    # 33 or 36) gets the file again from byte 0. Up to 6 transfers, at most 2 md5 mismatches.
    bad = 0
    resume = True
    for attempt in range(1, 7):
        t0 = time.time()
        if not resume and os.path.exists(dst + ".part"):
            os.remove(dst + ".part")
        cmd = ["curl", "-fsSL", "--retry", "8", "--retry-all-errors", "--retry-delay", "15",
               "-A", "generic-client", "-o", dst + ".part"]
        r = subprocess.run(cmd + (["-C", "-"] if resume else []) + [row["url"]])
        wall = time.time() - t0
        if r.returncode in (33, 36):
            resume = False
            continue
        if r.returncode != 0:
            continue
        os.replace(dst + ".part", dst)
        ok = md5(dst) == row["md5"] and (want_bytes is None or os.path.getsize(dst) == want_bytes)
        if ok:
            with open(dst + ".md5ok", "w") as fh:
                fh.write(row["md5"] + "\n")
            return {"file": name, "bytes": os.path.getsize(dst), "wall_s": round(wall, 2),
                    "md5_ok": True, "attempts": attempt, "skipped": False}
        os.remove(dst)
        resume = True
        bad += 1
        if bad == 2:
            break
    raise RuntimeError(f"{name}: download or md5 failed ({bad} md5 mismatches in 6 transfers)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="epi4d download")
    ap.add_argument("inputs_tsv")
    ap.add_argument("dl_dir")
    ap.add_argument("--unit", action="append", default=[], help="unit_id to fetch (repeatable)")
    ap.add_argument("--streams", type=int, default=4)
    a = ap.parse_args(argv)
    with open(a.inputs_tsv, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if not a.unit or r["unit_id"] in a.unit]
    with ThreadPoolExecutor(max(1, a.streams)) as ex:
        for res in ex.map(lambda r: fetch(r, a.dl_dir), rows):
            print("\t".join(str(res[k]) for k in ("file", "bytes", "wall_s", "attempts", "skipped")),
                  flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
