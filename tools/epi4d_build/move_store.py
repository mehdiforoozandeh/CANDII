"""Finish the Globus moves of done Fir store directories to Nibi (configs/epi4d_build/encode/
store_moves.tsv). For each row in state `submitted`: when the Globus task SUCCEEDED, compare the
file count and bytes of every listed measurement directory on Fir and on Nibi; if all are equal,
delete the Fir copies and set the state to `moved`; else set `mismatch` and delete nothing.

    python tools/epi4d_build/move_store.py        # laptop (Globus CLI, ssh fir and nibi)
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

E = Path(__file__).resolve().parents[2] / "configs" / "epi4d_build" / "encode"
G = str(Path.home() / ".local/bin/globus")
SRC = "/scratch/mforooz/epi4d_build/encode/store"
DST = "/scratch/mforooz/epi4d_build/encode_from_fir/store"
PY = ("import os,sys,json\nout={}\nfor m in sys.stdin.read().split():\n p=os.path.join(sys.argv[1],m)\n"
      " n=b=0\n for r,d,fs in os.walk(p):\n  for f in fs:\n   n+=1;b+=os.lstat(os.path.join(r,f)).st_size\n"
      " out[m]=[n,b]\nprint(json.dumps(out))")


def sizes(host: str, root: str, mids: list[str]) -> dict:
    r = subprocess.run(["ssh", "-o", "BatchMode=yes", host, f"python3 -c '{PY}' {root}"],
                       input="\n".join(mids), capture_output=True, text=True, check=True)
    return json.loads(r.stdout.strip().splitlines()[-1])


def main() -> int:
    rows = list(csv.DictReader(open(E / "store_moves.tsv"), delimiter="\t"))
    for r in rows:
        if r["state"] != "submitted":
            continue
        st = json.loads(subprocess.run([G, "task", "show", r["task_id"], "-F", "json"],
                                       capture_output=True, text=True, check=True).stdout)["status"]
        if st != "SUCCEEDED":
            print(f"{r['task_id']}: {st}")
            if st == "FAILED":
                r["state"] = "globus_failed"
            continue
        mids = [x.strip() for x in open(E / r["mids"]) if x.strip()]
        a, b = sizes("fir", SRC, mids), sizes("nibi", DST, mids)
        bad = [m for m in mids if a.get(m) != b.get(m) or a[m][0] == 0]
        if bad:
            r["state"] = f"mismatch ({len(bad)} dirs, e.g. {bad[0]})"
            print(f"{r['task_id']}: {r['state']}; nothing deleted")
            continue
        n, nb = sum(v[0] for v in a.values()), sum(v[1] for v in a.values())
        subprocess.run(["ssh", "-o", "BatchMode=yes", "fir",
                        f"cd {SRC} && xargs -r rm -rf --"], input="\n".join(mids), text=True,
                       check=True)
        r["state"] = f"moved ({len(mids)} dirs, {n} files, {nb} bytes; Fir copy deleted)"
        print(f"{r['task_id']}: {r['state']}")
    with open(E / "store_moves.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, ["task_id", "mids", "state"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
