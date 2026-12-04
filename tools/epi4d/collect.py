"""Collect the cost of an Epi4D build on one cluster into small TSVs (t405, chunk C12).

    python -m epi4d collect --config <json> --out <dir> [--catalogue <dir>] [--sacct <file>]
                            [--since YYYY-MM-DD]
    python -m epi4d collect digest --config <json> --ids <file> --out <file>

Runs as a cluster job (job.sh collect / digest), never on a login node. It generalizes the pilot's
`cruxvault/results/t399/pilot/collect.py`.

collect reads `<store>/<measurement_id>/steps_<stage>.tsv`, `<work>/<measurement_id>/meta.json`,
`<store>/MANIFEST.d/<measurement_id>.tsv` (or the h5 files when it is absent), the catalogue's
`inputs.tsv` bytes, and `sacct` for every job whose name starts with `e4b_` (or the recorded
`--sacct` text: `sacct -P --format=JobID,JobName%200,State,ElapsedRaw,AllocCPUS,ReqMem,MaxRSS`,
batch and step rows both). It writes:

    steps.tsv                every step row, with cluster, measurement_id, kind, cpus, job_h
    jobs.tsv                 one row per e4b_ job: stage, measurement_id, state, cpus, job_h, rss
    meta.tsv                 one row per meta.json: paired_end, fraglen, fraglen_source, lines
    cost_by_measurement.tsv  per cluster x measurement x view
    cost_summary.tsv         per cluster x view

Units. 1 job-h = 1 wall hour of a 4-CPU job (PILOT.md section 4): job_h = wall s x cpus / 4 / 3600.
A step's cpus is its `cpus` (or `threads`) column, else the CPUs of the completed job named
`e4b_<stage>_<measurement_id>`, else 4.

Gate and production. A step is a gate step when its stage is `gate`, its `gate` column is true, or
its step name is in GATE_STEPS or starts with `gate`: the pilot's gate-only steps (MACS2 signal
tracks for gate (a), MACS2 treat_pileup for gate (b), compare_bw, the gate checks) and the
filtered-count gate. Every other logged step is production. The `all` row of a measurement also has
`jobs_job_h` (sacct, every e4b_ job of the measurement, any state), `failed_job_h` (the jobs that
did not complete) and `unlogged_job_h` = jobs_job_h - failed_job_h - gate_job_h - production_job_h
(time outside logged steps in completed jobs).

Download rate: the steps named `download*`; bytes from the step's `bytes` column, else the sum of
`inputs.tsv` bytes of the measurement. MBps = bytes / 1e6 / wall s.

Output bytes: per view, every `<view>.v<version>[.pr1|.pr2].h5` of the measurement.

digest (rule 11): one row per view h5 of each listed measurement: `cluster, measurement_id, file,
bytes, file_sha256, content_sha256`. content_sha256 hashes, for every dataset in sorted name order,
its name, dtype, shape and C-order bytes, so 2 files with equal arrays and different h5 layout
bytes still match.
"""
from __future__ import annotations

import argparse
import csv
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

try:
    from . import catalogue as _catalogue
    from . import config as _config
    from . import ids as _ids
except ImportError:  # run as a script
    import catalogue as _catalogue  # type: ignore
    import config as _config  # type: ignore
    import ids as _ids  # type: ignore

PREFIX = "e4b_"
STAGES = ("prep", "count")
GATE_STEPS = frozenset({
    "gate_a", "gate_b", "macs2_pileup", "signal_chip", "signal_atac", "signal_dnase",
    "compare_bw", "filtered_count", "reproduction", "emulation",
})
SACCT_FMT = "JobID,JobName%200,State,ElapsedRaw,AllocCPUS,ReqMem,MaxRSS"
H5_RE = re.compile(r"^(?P<view>[A-Za-z0-9_-]+)\.v(?P<ver>\d+)(?:\.(?P<half>pr1|pr2))?\.h5$")
DEFAULT_CATALOGUE = Path(__file__).resolve().parents[2] / "configs" / "epi4d_v1"


def write(path, rows, keys=None):
    if keys is None:
        keys = []
        for r in rows:
            keys += [k for k in r if k not in keys]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)


def rnd(x, n=3):
    return "" if x is None or x == "" else round(x, n)


def parse_size_kb(v: str) -> float:
    """sacct MaxRSS / ReqMem text in KiB ('3.5G', '1024K', '16000M', '123')."""
    v = (v or "").strip()
    if not v:
        return 0.0
    if v[-1] in "nc":  # old ReqMem suffix (per node / per cpu)
        v = v[:-1]
    mult = {"K": 1, "M": 1024, "G": 1024 ** 2, "T": 1024 ** 3}
    if v[-1] in mult:
        return float(v[:-1]) * mult[v[-1]]
    return float(v) / 1024  # bytes


def job_name_parts(name: str) -> tuple[str, str]:
    """('prep', mid) from 'e4b_prep_<mid>'; ('', '') for anything else."""
    if not name.startswith(PREFIX):
        return "", ""
    stage, _, mid = name[len(PREFIX):].partition("_")
    return stage, mid


# ------------------------------------------------------------------------------- sacct

def sacct_text(since: str) -> str:
    return subprocess.run(["sacct", "-u", os.environ.get("USER", ""), "-S", since, "-P",
                           f"--format={SACCT_FMT}"], capture_output=True, text=True).stdout


def parse_sacct(text: str) -> list[dict]:
    """One row per e4b_ job (allocation), MaxRSS = the largest over its steps."""
    lines = [x for x in text.splitlines() if x.strip()]
    if not lines:
        return []
    hdr = lines[0].split("|")
    jobs, rss = {}, {}
    order = []
    for line in lines[1:]:
        d = dict(zip(hdr, line.split("|")))
        jid = d.get("JobID", "")
        base = jid.split(".")[0]
        if d.get("MaxRSS"):
            rss[base] = max(rss.get(base, 0.0), parse_size_kb(d["MaxRSS"]))
        if "." in jid:
            continue
        if not d.get("JobName", "").startswith(PREFIX):
            continue
        if base not in jobs:
            order.append(base)
        jobs[base] = d  # a requeued job: the last row wins
    out = []
    for jid in order:
        d = jobs[jid]
        stage, mid = job_name_parts(d["JobName"])
        el, cpus = int(d.get("ElapsedRaw") or 0), int(d.get("AllocCPUS") or 0)
        out.append({"jobid": jid, "name": d["JobName"], "stage": stage, "measurement_id": mid,
                    "state": d.get("State", "").split(" ")[0], "elapsed_s": el, "cpus": cpus,
                    "req_mem": d.get("ReqMem", ""),
                    "max_rss_gb": rnd(rss.get(jid, 0.0) / 1024 ** 2, 2),
                    "job_h": rnd(el * cpus / 4 / 3600)})
    return out


# ------------------------------------------------------------------------------- steps

def is_gate(row: dict) -> bool:
    if row.get("stage") == "gate" or _catalogue.truthy(row.get("gate", "")):
        return True
    step = row.get("step", "")
    return step in GATE_STEPS or step.startswith("gate")


def read_steps(store: Path, cluster: str, job_cpus: dict) -> list[dict]:
    rows = []
    for sp in sorted(glob.glob(str(store / "*" / "steps_*.tsv"))):
        mid_dir = Path(sp).parent.name
        with open(sp, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                mid = r.get("measurement_id") or r.get("experiment") or mid_dir
                stage = r.get("stage", "")
                cpus = r.get("cpus") or r.get("threads") or job_cpus.get((stage, mid)) or 4
                wall = float(r.get("wall_s") or 0)
                rows.append({"cluster": cluster, "measurement_id": mid, **r,
                             "kind": "gate" if is_gate(r) else "production",
                             "cpus": int(float(cpus)), "job_h": wall * int(float(cpus)) / 4 / 3600})
    return rows


def output_bytes(store: Path, mid: str) -> dict:
    """{view: bytes} over the view h5 files and their halves."""
    out: dict[str, int] = {}
    man = store / "MANIFEST.d" / f"{mid}.tsv"
    if man.exists():
        with open(man, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                m = H5_RE.match(Path(r["path"]).name)
                if m:
                    out[m["view"]] = out.get(m["view"], 0) + int(r["bytes"])
        return out
    for p in sorted((store / mid).glob("*.h5")):
        m = H5_RE.match(p.name)
        if m:
            out[m["view"]] = out.get(m["view"], 0) + p.stat().st_size
    return out


def input_bytes(cat, mid) -> int:
    if cat is None:
        return 0
    return sum(int(r["bytes"]) for r in cat.inputs_by_unit.get(mid, [])
               if str(r.get("bytes", "")).isdigit())


# ------------------------------------------------------------------------------- tables

def cost_tables(cluster, steps, jobs, outb, inb) -> tuple[list[dict], list[dict]]:
    by: dict[tuple[str, str], dict] = {}

    def cell(mid, view):
        return by.setdefault((mid, view), {
            "cluster": cluster, "measurement_id": mid, "view": view, "gate_job_h": 0.0,
            "production_job_h": 0.0, "peak_rss_gb": 0.0, "output_bytes": 0,
            "download_bytes": 0, "download_s": 0.0})

    for s in steps:
        mid, view = s["measurement_id"], s.get("view", "") or "-"
        for c in (cell(mid, view), cell(mid, "all")):
            c[f"{s['kind']}_job_h"] += s["job_h"]
            if s.get("rss_kb"):
                c["peak_rss_gb"] = max(c["peak_rss_gb"], float(s["rss_kb"]) / 1024 ** 2)
            if s.get("step", "").startswith("download"):
                b = int(float(s["bytes"])) if s.get("bytes") else 0
                c["download_bytes"] += b
                c["download_s"] += float(s.get("wall_s") or 0)
                c["_dl_explicit"] = c.get("_dl_explicit", False) or bool(b)
    for mid, views in outb.items():
        for v, b in views.items():
            cell(mid, v)["output_bytes"] += b
            cell(mid, "all")["output_bytes"] += b
    for (mid, view), c in by.items():
        if c["download_s"] and not c.get("_dl_explicit"):
            c["download_bytes"] = inb.get(mid, 0)
    jobs_by_mid: dict[str, list[dict]] = {}
    for j in jobs:
        if j["measurement_id"]:
            jobs_by_mid.setdefault(j["measurement_id"], []).append(j)
    for mid, js in jobs_by_mid.items():
        c = cell(mid, "all")
        c["jobs_job_h"] = sum(float(j["job_h"] or 0) for j in js)
        c["failed_job_h"] = sum(float(j["job_h"] or 0) for j in js if j["state"] != "COMPLETED")
        c["unlogged_job_h"] = (c["jobs_job_h"] - c["failed_job_h"] - c["gate_job_h"]
                               - c["production_job_h"])
        c["job_max_rss_gb"] = max(float(j["max_rss_gb"] or 0) for j in js)
        c["n_jobs"] = len(js)
    rows = []
    for (mid, view), c in sorted(by.items()):
        r = dict(c)
        r.pop("_dl_explicit", None)
        r["download_MBps"] = (rnd(r["download_bytes"] / 1e6 / r["download_s"], 2)
                              if r["download_s"] and r["download_bytes"] else "")
        for k in ("gate_job_h", "production_job_h", "jobs_job_h", "failed_job_h",
                  "unlogged_job_h"):
            if k in r:
                r[k] = rnd(r[k])
        r["peak_rss_gb"] = rnd(r["peak_rss_gb"], 2)
        r["download_s"] = rnd(r["download_s"], 1)
        rows.append(r)
    summ: dict[str, dict] = {}
    for r in rows:
        s = summ.setdefault(r["view"], {"cluster": cluster, "view": r["view"], "n_measurements": 0,
                                        "gate_job_h": 0.0, "production_job_h": 0.0,
                                        "peak_rss_gb": 0.0, "output_bytes": 0,
                                        "download_bytes": 0, "download_s": 0.0})
        s["n_measurements"] += 1
        s["gate_job_h"] += float(r["gate_job_h"] or 0)
        s["production_job_h"] += float(r["production_job_h"] or 0)
        s["peak_rss_gb"] = max(s["peak_rss_gb"], float(r["peak_rss_gb"] or 0))
        s["output_bytes"] += r["output_bytes"]
        if r["download_bytes"] and r["download_s"]:
            s["download_bytes"] += r["download_bytes"]
            s["download_s"] += float(r["download_s"])
        for k in ("jobs_job_h", "failed_job_h", "unlogged_job_h"):
            if k in r:
                s[k] = s.get(k, 0.0) + float(r[k] or 0)
    summary = []
    for v in sorted(summ):
        s = summ[v]
        n = s["n_measurements"]
        s["gate_job_h_per_measurement"] = rnd(s["gate_job_h"] / n)
        s["production_job_h_per_measurement"] = rnd(s["production_job_h"] / n)
        s["download_MBps"] = (rnd(s["download_bytes"] / 1e6 / s["download_s"], 2)
                              if s["download_s"] else "")
        for k in ("gate_job_h", "production_job_h", "jobs_job_h", "failed_job_h",
                  "unlogged_job_h", "download_s"):
            if k in s:
                s[k] = rnd(s[k])
        summary.append(s)
    return rows, summary


BY_COLS = ("cluster", "measurement_id", "view", "gate_job_h", "production_job_h", "jobs_job_h",
           "failed_job_h", "unlogged_job_h", "n_jobs", "peak_rss_gb", "job_max_rss_gb",
           "download_bytes", "download_s", "download_MBps", "output_bytes")
SUM_COLS = ("cluster", "view", "n_measurements", "gate_job_h", "production_job_h",
            "gate_job_h_per_measurement", "production_job_h_per_measurement", "jobs_job_h",
            "failed_job_h", "unlogged_job_h", "peak_rss_gb", "download_bytes", "download_s",
            "download_MBps", "output_bytes")


def meta_rows(work: Path) -> list[dict]:
    rows = []
    for mp in sorted(glob.glob(str(work / "*" / "meta.json"))):
        m = json.load(open(mp))
        rows.append({"measurement_id": m.get("measurement_id", Path(mp).parent.name),
                     "paired_end": m.get("paired_end", ""), "fraglen": m.get("fraglen", ""),
                     "fraglen_source": m.get("fraglen_source", ""),
                     "lines": json.dumps(m.get("lines", {}), sort_keys=True),
                     "views": ",".join(sorted(m.get("views", {})))})
    return rows


def collect(cfg: dict, out: Path, cat=None, sacct: str | None = None) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    cluster, store, work = cfg["cluster"], Path(cfg["store"]), Path(cfg["work"])
    jobs = parse_sacct(sacct or "")
    job_cpus = {}
    for j in jobs:
        if j["state"] == "COMPLETED":
            job_cpus[(j["stage"], j["measurement_id"])] = j["cpus"]
    steps = read_steps(store, cluster, job_cpus)
    mids = sorted({s["measurement_id"] for s in steps}
                  | {p.name for p in store.glob("*") if p.is_dir() and p.name != "MANIFEST.d"})
    outb = {m: output_bytes(store, m) for m in mids}
    inb = {m: input_bytes(cat, m) for m in mids}
    by, summary = cost_tables(cluster, steps, jobs, outb, inb)
    for s in steps:
        s["job_h"] = rnd(s["job_h"], 4)
    write(out / "steps.tsv", steps)
    write(out / "jobs.tsv", jobs, ("jobid", "name", "stage", "measurement_id", "state",
                                   "elapsed_s", "cpus", "req_mem", "max_rss_gb", "job_h"))
    write(out / "meta.tsv", meta_rows(work), ("measurement_id", "paired_end", "fraglen",
                                              "fraglen_source", "lines", "views"))
    write(out / "cost_by_measurement.tsv", by, BY_COLS)
    write(out / "cost_summary.tsv", summary, SUM_COLS)
    return {"steps": len(steps), "jobs": len(jobs), "measurements": len(mids)}


# ------------------------------------------------------------------------------- digest

def content_sha256(path) -> str:
    import h5py  # cluster env and laptop env both have it

    h = hashlib.sha256()
    names = []
    with h5py.File(path, "r") as f:
        f.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) else None)
        for n in sorted(names):
            d = f[n]
            a = d[()]
            h.update(n.encode() + b"\0" + d.dtype.str.encode() + b"\0"
                     + repr(tuple(d.shape)).encode() + b"\0")
            h.update(a.tobytes(order="C") if hasattr(a, "tobytes") else bytes(a))
    return h.hexdigest()


def digest(cfg: dict, ids: list[str], out: Path) -> int:
    store = Path(cfg["store"])
    rows = []
    for mid in ids:
        for p in sorted((store / mid).glob("*.h5")):
            rows.append({"cluster": cfg["cluster"], "measurement_id": mid, "file": p.name,
                         "bytes": p.stat().st_size, "file_sha256": _ids.sha256_file(p),
                         "content_sha256": content_sha256(p)})
    out.parent.mkdir(parents=True, exist_ok=True)
    write(out, rows, ("cluster", "measurement_id", "file", "bytes", "file_sha256",
                      "content_sha256"))
    return len(rows)


def read_id_list(path) -> list[str]:
    out = []
    for line in open(path):
        mid = line.strip().split("\t")[0]
        if mid and mid != "measurement_id" and not mid.startswith("#"):
            out.append(mid)
    return out


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "digest":
        ap = argparse.ArgumentParser(prog="epi4d collect digest")
        ap.add_argument("--config", required=True)
        ap.add_argument("--ids", required=True)
        ap.add_argument("--out", required=True)
        a = ap.parse_args(argv[1:])
        n = digest(_config.load(a.config), read_id_list(a.ids), Path(a.out))
        print(f"digest {n} files -> {a.out}")
        return 0
    ap = argparse.ArgumentParser(prog="epi4d collect")
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--catalogue", default=str(DEFAULT_CATALOGUE))
    ap.add_argument("--sacct", default=None, help="recorded sacct text instead of running sacct")
    ap.add_argument("--since", default="2026-12-04")
    a = ap.parse_args(argv)
    cfg = _config.load(a.config)
    cat = _catalogue.load(a.catalogue) if Path(a.catalogue).is_dir() else None
    text = open(a.sacct).read() if a.sacct else sacct_text(a.since)
    n = collect(cfg, Path(a.out), cat, text)
    print(f"collect cluster {cfg['cluster']} steps {n['steps']} jobs {n['jobs']} "
          f"measurements {n['measurements']} -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
