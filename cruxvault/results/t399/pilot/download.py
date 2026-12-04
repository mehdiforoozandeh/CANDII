"""Epi4D pilot: download every pick file with md5 verification, and measure throughput at 1, 4 and
8 parallel streams.

usage: python download.py <files.tsv> <dl root> <out throughput.tsv> <out downloads.tsv>

Throughput rounds use distinct files (no file is fetched twice): round 1 is one stream on one file,
round 2 is 4 files at once, round 3 is 8 files at once. Each round's rate is total bytes over the
round's wall time. The rest is then fetched 8 at a time. A file whose md5 differs from the source
record is deleted and retried once; a second mismatch is an error.
Each file lands at <dl root>/<file name>; nothing here is executed.
"""
import csv
import hashlib
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def fetch(row, root):
    name = row["url"].rstrip("/").split("/")[-1]
    dst = os.path.join(root, name)
    if os.path.exists(dst) and os.path.exists(dst + ".md5ok"):
        return {"file": name, "bytes": os.path.getsize(dst), "wall_s": 0.0, "md5_ok": True,
                "attempts": 0, "skipped": True}
    for attempt in (1, 2):
        t0 = time.time()
        r = subprocess.run(["curl", "-fsSL", "--retry", "3", "-A", "generic-client", "-o",
                            dst + ".part", row["url"]])
        wall = time.time() - t0
        if r.returncode != 0:
            continue
        os.replace(dst + ".part", dst)
        ok = md5(dst) == row["md5"]
        if ok:
            open(dst + ".md5ok", "w").write(row["md5"] + "\n")
            return {"file": name, "bytes": os.path.getsize(dst), "wall_s": round(wall, 2),
                    "md5_ok": True, "attempts": attempt, "skipped": False}
        os.remove(dst)
    raise SystemExit(f"{name}: download or md5 failed twice")


def main(files_tsv, root, tp_out, dl_out):
    os.makedirs(root, exist_ok=True)
    rows = {}
    for r in csv.DictReader(open(files_tsv), delimiter="\t"):
        rows.setdefault(r["url"], r)
    rows = list(rows.values())
    # throughput rounds: ENCODE unfiltered BAMs of 0.6-3.2 GB, distinct files
    pool = sorted([r for r in rows if r["kind"] == "unfiltered alignments"
                   and 0.6e9 <= int(r["size"]) <= 3.2e9], key=lambda r: r["file"])
    rounds = [(1, pool[:1]), (4, pool[1:5]), (8, pool[5:13])]
    used = {r["url"] for _, rr in rounds for r in rr}
    log = []
    tp = []
    for n, rr in rounds:
        t0 = time.time()
        with ThreadPoolExecutor(n) as ex:
            res = list(ex.map(lambda r: fetch(r, root), rr))
        wall = time.time() - t0
        b = sum(x["bytes"] for x in res)
        tp.append({"streams": n, "files": len(rr), "bytes": b, "wall_s": round(wall, 1),
                   "MB_per_s": round(b / 1e6 / wall, 1),
                   "MB_per_s_per_stream": round(b / 1e6 / wall / n, 1)})
        print(tp[-1], flush=True)
        for x in res:
            x["round"] = f"throughput_{n}"
        log += res
    rest = [r for r in rows if r["url"] not in used]
    t0 = time.time()
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(lambda r: fetch(r, root), rest))
    wall = time.time() - t0
    b = sum(x["bytes"] for x in res if not x["skipped"])
    tp.append({"streams": 8, "files": len(rest), "bytes": b, "wall_s": round(wall, 1),
               "MB_per_s": round(b / 1e6 / max(wall, 1e-9), 1),
               "MB_per_s_per_stream": round(b / 1e6 / max(wall, 1e-9) / 8, 1)})
    print("bulk", tp[-1], flush=True)
    for x in res:
        x["round"] = "bulk_8"
    log += res
    for path, data in ((tp_out, tp), (dl_out, log)):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(data)


if __name__ == "__main__":
    main(*sys.argv[1:5])
