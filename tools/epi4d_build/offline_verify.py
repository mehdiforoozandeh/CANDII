"""Per-cluster offline verification of Epi4D count tracks (PI ruling 53: each cluster verifies its own
part offline; one merge on Fir after 2027-01-05). Reads only; writes one TSV per source and a summary.

    python offline_verify.py encode    --store DIR [--manifest-dir DIR] [--ids F] --label L --out OUT.tsv [--procs N]
    python offline_verify.py chipatlas --jobs jobs_all.tsv --out-dir DIR --label L --out OUT.tsv [--procs N]
    python offline_verify.py summary   --out REPORT.md TSV [TSV ...]

encode: every measurement of an Epi4D store (`tools/epi4d/store.py` layout) gets
`verify.check_measurement`. `--manifest-dir` points at the `MANIFEST.d` of the store the measurement
directories were built in, for stores moved by Globus without their manifests (`move_store.py`).
States: ok, fail (the verify lines), manifest_only (a manifest row set whose directory is not in this
store: moved away), no_manifest (a directory with no manifest).
chipatlas: every row of the converter's jobs_all.tsv: ok (npz opens, every array reads, 23 chromosomes of
`extended|<chrom>` [n] and `starts|<chrom>` [n, 2], int32, no negative value, npz bytes equal the sidecar
`out_bytes`), fail (the first problem), missing (no sidecar json or no npz). The sidecar decoded/N check
and the qc.json verdict are copied, not judged.
Each TSV is written row by row to OUT.tsv.partial and renamed at the end; a rerun skips the rows already in
the partial file, so the job can be requeued.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

CHROMS = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX",)
ENC_COLS = ("label", "store", "measurement_id", "state", "n_files", "bytes", "detail")
CA_COLS = ("label", "srx", "assay", "cluster", "state", "npz_bytes", "decoded_over_N", "check_decoded",
           "qc_fail", "detail")


def _done(partial: Path, key: str) -> set:
    if not partial.exists():
        return set()
    with open(partial, newline="") as f:
        return {r[key] for r in csv.DictReader(f, delimiter="\t")}


def _run(rows_in, fn, out: Path, cols, key, procs):
    partial = Path(str(out) + ".partial")
    done = _done(partial, key)
    todo = [r for r in rows_in if r[key] not in done]
    new = not partial.exists()
    t0 = time.time()
    print(f"{len(rows_in)} items, {len(done)} already done, {len(todo)} to check", flush=True)
    with open(partial, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        if new:
            w.writeheader()
        with Pool(procs) as pool:
            for i, row in enumerate(pool.imap_unordered(fn, todo, chunksize=1), 1):
                w.writerow(row)
                f.flush()
                if i % 200 == 0:
                    print(f"{i}/{len(todo)} {time.time() - t0:.0f}s", flush=True)
    os.replace(partial, out)
    print(f"wrote {out} in {time.time() - t0:.0f}s", flush=True)


# --------------------------------------------------------------------------- encode (Epi4D store)

_MDIR = None


def _enc_one(item):
    from epi4d import store as S
    from epi4d import verify as V
    store, mid, label = Path(item["store"]), item["measurement_id"], item["label"]
    mp = (Path(_MDIR) if _MDIR else store / "MANIFEST.d") / f"{mid}.tsv"
    rows = S.read_manifest(mp)
    row = dict(label=label, store=str(store), measurement_id=mid, n_files=len(rows),
               bytes=sum(int(r["bytes"]) for r in rows))
    if not (store / mid).is_dir():
        return dict(row, state="manifest_only", detail="directory not in this store")
    if not rows:
        return dict(row, state="no_manifest", detail=f"{mp} missing or empty")
    try:
        r = V.check_measurement(store, mid)
    except Exception as e:  # a broken h5 must not stop the scan
        return dict(row, state="fail", detail=f"exception {type(e).__name__}: {e}"[:2000])
    return dict(row, state="ok" if r["ok"] else "fail", detail=" | ".join(r["failures"])[:2000])


def cmd_encode(a):
    global _MDIR
    store = Path(a.store)
    mdir = Path(a.manifest_dir) if a.manifest_dir else store / "MANIFEST.d"
    if a.manifest_dir:
        _MDIR = str(mdir)
        from epi4d import store as S
        S.manifest_path = lambda root, mid: mdir / f"{mid}.tsv"  # inherited by the forked workers
    mids = {p.stem for p in mdir.glob("*.tsv")} if mdir.is_dir() else set()
    if a.manifest_dir:  # a borrowed manifest dir lists the whole source store: keep only what is here
        mids &= {p.name for p in store.iterdir() if p.is_dir()}
    mids |= {p.parent.name for p in store.glob("*/meta.json")}
    if a.ids:  # a probe: only these measurements
        mids &= set(Path(a.ids).read_text().split())
    items = [dict(store=str(store), measurement_id=m, label=a.label) for m in sorted(mids)]
    _run(items, _enc_one, Path(a.out), ENC_COLS, "measurement_id", a.procs)
    return 0


# --------------------------------------------------------------------------- chipatlas (converter npz)

def _ca_one(item):
    od, srx = Path(item["out_dir"]), item["srx"]
    row = dict(label=item["label"], srx=srx, assay=item.get("assay", ""), cluster=item.get("cluster", ""))
    js, npz, qc = od / f"{srx}.json", od / f"{srx}.npz", od / f"{srx}.qc.json"
    if not js.exists() or not npz.exists():
        return dict(row, state="missing", detail=f"json {js.exists()} npz {npz.exists()}")
    try:
        m = json.loads(js.read_text())
        row.update(npz_bytes=npz.stat().st_size, decoded_over_N=m.get("decoded_over_N"),
                   check_decoded=m.get("check_decoded_over_N"))
        if qc.exists():
            row["qc_fail"] = json.loads(qc.read_text()).get("qc_fail")
        if m.get("out_bytes") is not None and int(m["out_bytes"]) != npz.stat().st_size:
            return dict(row, state="fail", detail=f"npz bytes {npz.stat().st_size} != out_bytes {m['out_bytes']}")
        with np.load(npz) as z:
            keys = set(z.files)
            want = {f"{k}|{c}" for k in ("extended", "starts") for c in CHROMS}
            if want - keys:
                return dict(row, state="fail", detail=f"keys missing: {','.join(sorted(want - keys)[:5])}")
            for c in CHROMS:
                e, s = z[f"extended|{c}"], z[f"starts|{c}"]   # reading checks the zip CRC
                if e.ndim != 1 or s.shape != (e.shape[0], 2):
                    return dict(row, state="fail", detail=f"{c}: shapes {e.shape} {s.shape}")
                if e.dtype != np.int32 or s.dtype != np.int32:
                    return dict(row, state="fail", detail=f"{c}: dtypes {e.dtype} {s.dtype}")
                if (e.size and e.min() < 0) or (s.size and s.min() < 0):
                    return dict(row, state="fail", detail=f"{c}: negative value")
    except Exception as e:  # zipfile, zlib, OSError, ValueError: any unreadable npz is a fail row
        return dict(row, state="fail", detail=f"{type(e).__name__}: {e}"[:2000])
    return dict(row, state="ok", detail="")


def cmd_chipatlas(a):
    with open(a.jobs, newline="") as f:
        jobs = list(csv.DictReader(f, delimiter="\t"))
    items = [dict(out_dir=a.out_dir, label=a.label, srx=r["srx"], assay=r.get("assay", ""),
                  cluster=r.get("cluster", "")) for r in jobs]
    _run(items, _ca_one, Path(a.out), CA_COLS, "srx", a.procs)
    return 0


# --------------------------------------------------------------------------- summary

def cmd_summary(a):
    lines = [f"# Offline verify report, {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}", "",
             "| file | label | state | rows | bytes |", "|---|---|---|---|---|"]
    for t in a.tsv:
        with open(t, newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        agg: dict = {}
        for r in rows:
            k = (r["label"], r["state"])
            n, b = agg.get(k, (0, 0))
            agg[k] = (n + 1, b + int(r.get("bytes") or r.get("npz_bytes") or 0))
        for (lab, st), (n, b) in sorted(agg.items()):
            lines.append(f"| {Path(t).name} | {lab} | {st} | {n} | {b / 1e9:.1f} GB |")
    Path(a.out).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="offline_verify.py")
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("encode")
    e.add_argument("--store", required=True)
    e.add_argument("--manifest-dir")
    e.add_argument("--ids", help="file of measurement ids to check (a probe); default: all")
    c = sub.add_parser("chipatlas")
    c.add_argument("--jobs", required=True)
    c.add_argument("--out-dir", required=True)
    for p in (e, c):
        p.add_argument("--label", required=True)
        p.add_argument("--out", required=True)
        p.add_argument("--procs", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    s = sub.add_parser("summary")
    s.add_argument("--out", required=True)
    s.add_argument("tsv", nargs="+")
    a = ap.parse_args(argv)
    return {"encode": cmd_encode, "chipatlas": cmd_chipatlas, "summary": cmd_summary}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
