"""Move done step E store directories from Fir and Solar to Nibi by Globus, and delete a source
copy only after its Globus task SUCCEEDED and every directory has the same file count and bytes
on both sides (foreman rulings of 2026-12-21; ledger configs/epi4d_build/encode/store_moves.tsv).

    python tools/epi4d_build/move_store.py            # laptop (Globus CLI, ssh fir, solar, nibi)

Each run: (1) for every row in state `submitted` whose task SUCCEEDED, compare and delete (state
`moved`), or set `mismatch` and delete nothing; (2) for Fir and Solar, submit one transfer of the
done measurement directories (a `.done` marker under the status roots) that no row lists yet.
"""
from __future__ import annotations

import csv
import os
import json
import subprocess
import sys
from pathlib import Path

E = Path(__file__).resolve().parents[2] / "configs" / "epi4d_build" / "encode"
G = str(Path.home() / ".local/bin/globus")
NIBI = "07baf15f-d7fd-4b6a-bf8a-5b5ef2e229d3"
SRC = {  # host: (collection, store, status roots, Nibi destination)
    "fir": ("8dec4129-9ab4-451d-a45f-5b4b8471f7a3", "/scratch/mforooz/epi4d_build/encode/store",
            ["/scratch/mforooz/epi4d_build/encode/status",
             "/scratch/mforooz/epi4d_build/encode/p2/status"],
            "/scratch/mforooz/epi4d_build/encode_from_fir/store"),
    "solar": ("80a788b7-fcc9-11f1-ae4d-0effe8d0743d",
              "/project/compbio-lab/mfa76/epi4d_build/encode/store",
              ["/project/compbio-lab/mfa76/epi4d_build/encode/status"],
              "/scratch/mforooz/epi4d_build/from_solar/encode_store"),
}
COLS = ["task_id", "host", "mids", "state"]
PY = ("import os,sys,json\nout={}\nfor m in sys.stdin.read().split():\n p=os.path.join(sys.argv[1],m)\n"
      " n=b=0\n for r,d,fs in os.walk(p):\n  for f in fs:\n   n+=1;b+=os.lstat(os.path.join(r,f)).st_size\n"
      " out[m]=[n,b]\nprint(json.dumps(out))")


def ssh(host, cmd, inp=None):
    return subprocess.run(["ssh", "-o", "BatchMode=yes", host, cmd], input=inp,
                          capture_output=True, text=True, check=True).stdout


def sizes(host: str, root: str, mids: list[str]) -> dict:
    return json.loads(ssh(host, f"python3 -c '{PY}' {root}", "\n".join(mids)).strip().splitlines()[-1])


def finish(r: dict) -> None:
    st = json.loads(subprocess.run([G, "task", "show", r["task_id"], "-F", "json"],
                                   capture_output=True, text=True, check=True).stdout)["status"]
    if st != "SUCCEEDED":
        print(f"{r['host']} {r['task_id']}: {st}")
        if st == "FAILED":
            r["state"] = "globus_failed"
        return
    _, store, _, dst = SRC[r["host"]]
    mids = [x.strip() for x in open(E / r["mids"]) if x.strip()]
    a, b = sizes(r["host"], store, mids), sizes("nibi", dst, mids)
    bad = [m for m in mids if a.get(m) != b.get(m) or not a.get(m) or a[m][0] == 0]
    if bad:
        r["state"] = f"mismatch ({len(bad)} dirs, e.g. {bad[0]}); nothing deleted"
    else:
        ssh(r["host"], f"cd {store} && xargs -r rm -rf --", "\n".join(mids))
        r["state"] = (f"moved ({len(mids)} dirs, {sum(v[0] for v in a.values())} files, "
                      f"{sum(v[1] for v in a.values())} bytes; source copy deleted)")
    print(f"{r['host']} {r['task_id']}: {r['state']}")


def submit(host: str, listed: set, rows: list) -> None:
    coll, store, status, dst = SRC[host]
    out = ssh(host, f"ls {store} 2>/dev/null; echo ==; " + "; ".join(
        f"ls {s} 2>/dev/null | grep '\\.done$' | grep -v '\\.prep\\.done$'" for s in status)
        + "; true")
    dirs, done = out.split("==", 1)
    done_mids = {x[:-5] for x in done.split()}
    mids = sorted(m for m in set(dirs.split()) & done_mids if m not in listed)
    if not mids:
        print(f"{host}: nothing new to move")
        return
    n = 1 + sum(1 for r in rows if r["host"] == host)
    name = f"moves/{host}_{n:03d}.txt"
    (E / name).write_text("".join(m + "\n" for m in mids))
    batch = "".join(f"{store}/{m}/ {dst}/{m}/ --recursive\n" for m in mids)
    res = subprocess.run([G, "transfer", coll, NIBI, "--batch", "-", "--sync-level", "checksum",
                          "--verify-checksum", "--notify", "off", "--label",
                          f"epi4d encode store {host} to nibi {n}", "-F", "json"],
                         input=batch, capture_output=True, text=True, check=True)
    tid = json.loads(res.stdout)["task_id"]
    rows.append({"task_id": tid, "host": host, "mids": name, "state": "submitted"})
    print(f"{host}: submitted {len(mids)} dirs, task {tid}")


def main() -> int:
    rows = list(csv.DictReader(open(E / "store_moves.tsv"), delimiter="\t"))
    for r in rows:
        r["host"] = r.get("host") or "fir"
    for r in rows:
        if r["state"] == "submitted":
            try:
                finish(r)
            except subprocess.CalledProcessError as e:
                print(f"{r['host']} {r['task_id']}: check failed: {(e.stderr or '')[-200:]}")
    listed = set()
    for r in rows:
        if not r["state"].startswith(("mismatch", "globus_failed")):
            listed |= {x.strip() for x in open(E / r["mids"]) if x.strip()}
    # Nibi /scratch soft quota is 20 TB (PI, 2026-11-17): no new move once Nibi reports 17 TiB (diskusage_report rounds to whole TiB);
    # stores then stay on Fir, where the aggregation runs anyway.
    use = ssh("nibi", "diskusage_report 2>/dev/null | grep '/scratch (user' | sed -E 's/.*\\) *(-> *)?([0-9.]+)([TG])iB.*/\\2 \\3/'").split()
    tib = (float(use[0]) / (1024 if use[1] == "G" else 1)) if len(use) == 2 else 99.0
    if tib >= float(os.environ.get("NIBI_MOVE_MAX_TIB", "17")):
        print(f"nibi scratch {tib} TiB: no new store move")
        SRC_NOW = {}
    else:
        SRC_NOW = SRC
    for host in SRC_NOW:
        try:
            submit(host, listed, rows)
        except subprocess.CalledProcessError as e:
            print(f"{host}: submit failed: {(e.stderr or '')[-200:]}")
    with open(E / "store_moves.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
