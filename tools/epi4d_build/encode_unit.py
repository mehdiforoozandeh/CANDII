"""Step E worker: build one work unit of `configs/epi4d_build/encode/units.tsv` on a cluster node.

    python encode_unit.py --kit <kit> --config <json> --units <units.tsv> --list <unit ids file>
                          --index <array task id> [--par 3] [--keep <ids file>]

A unit is one control and the ChIP-seq measurements that use it, or one measurement alone. Order:
(1) the control's prep (`epi4d build --stage prep`, or `submit.py prep-control` for a control outside
the build list); (2) every member, `--par` at a time: `epi4d build --stage all` (prep, then the count
into the store; the prep downloads its BAMs, checks each md5, and deletes them when it ends);
(3) the control's count (`--stage count`; its extension is the mean fragment length of its users).

Markers under `<root>/status/`: `<mid>.done` or `<mid>.fail` (rc, wall seconds, host), and
`units/<unit>.done` or `.fail`. A member with a `.done` marker is skipped, so a requeued task redoes
only what is not done. After a measurement is done its work directory is reduced to `meta.json` and
the step tables, and its kept reads are deleted; a measurement that is not done starts from an
empty work directory (storage budget of BUILD_PLAN.md section 5), unless
its id is in `--keep` (the gate (b) sample). The input BAMs of the unit that are still on disk are
deleted when the unit ends, done or not.

Second pass (the pending rows, `encode_pending.py units`; `--catalogue` names its catalogue) adds
two control kinds. `control_reprep`: a control that another unit counts; only its prep runs here,
for the ctlmix views of the members. `control_count`: a control whose ChIP-seq users were built in
other units, maybe on other clusters; each user without a prep meta.json in this work directory gets
one that holds only its `fraglen`, read from `--fraglens` (the `fraglen` of the user's store
meta.json, collected from every cluster), and then the control runs `--stage all`.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import socket
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

KEEP_FILES = ("meta.json", "gates.json")


def sh(cmd: list[str], log: Path) -> tuple[int, float]:
    t0 = time.time()
    with open(log, "a") as fh:
        fh.write(f"== {time.strftime('%FT%TZ', time.gmtime())} {' '.join(cmd)}\n")
        fh.flush()
        rc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT).returncode
    return rc, time.time() - t0


def marker(root: Path, mid: str, ok: bool, rc: int, wall: float, step: str) -> None:
    d = root / "status"
    d.mkdir(parents=True, exist_ok=True)
    for s in ("done", "fail"):
        (d / f"{mid}.{s}").unlink(missing_ok=True)
    (d / f"{mid}.{'done' if ok else 'fail'}").write_text(
        f"{step}\t{rc}\t{wall:.0f}\t{socket.gethostname()}\t{os.environ.get('SLURM_JOB_ID', '')}"
        f"\t{time.strftime('%FT%TZ', time.gmtime())}\n")


def is_done(root: Path, cfg: dict, mid: str, need=()) -> bool:
    """The marker, and the prep meta.json in the work directory (node-local on Solar: a task
    requeued on another node redoes the unit)."""
    w = Path(cfg["work"]) / mid.removesuffix(".prep")
    return ((root / "status" / f"{mid}.done").exists() and (w / "meta.json").exists()
            and all(Path(p).exists() for p in need))


def reduce_work(cfg: dict, mid: str) -> None:
    """Keep meta.json, gates.json and the progress files of a done measurement; drop the rest."""
    w = Path(cfg["work"]) / mid
    if w.is_dir():
        for p in w.iterdir():
            if p.name in KEEP_FILES or p.name.startswith(("progress_", "steps_", "run_types")):
                continue
            shutil.rmtree(p) if p.is_dir() and not p.is_symlink() else p.unlink(missing_ok=True)
    shutil.rmtree(Path(cfg["reads"]) / mid, ignore_errors=True)


def fresh(cfg: dict, mid: str) -> None:
    """A measurement that is not done starts from an empty work directory: a step killed by a
    cancel, a preemption or a time limit can leave a partial output that a rerun would take as
    done."""
    shutil.rmtree(Path(cfg["work"]) / mid, ignore_errors=True)
    shutil.rmtree(Path(cfg["reads"]) / mid, ignore_errors=True)


def count_control(root, cfg, a, cat, uid, ctl, build, common, log) -> int:
    """A `control_count` unit: stage the users' fraglen, then `--stage all` of the control."""
    sys.path.insert(0, f"{a.kit}/tools")
    from epi4d import catalogue as _cat
    users = _cat.load(cat).users(ctl)
    fl = {}
    if a.fraglens:
        with open(a.fraglens, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["fraglen"] not in ("", "None"):
                    fl[r["measurement_id"]] = (int(float(r["fraglen"])), r.get("cluster", ""))
    work = Path(cfg["work"])
    missing = []
    for u in users:
        if (work / u / "meta.json").exists():
            continue
        if u not in fl:
            missing.append(u)
            continue
        (work / u).mkdir(parents=True, exist_ok=True)
        (work / u / "meta.json").write_text(json.dumps(
            {"fraglen": fl[u][0], "staged_from": f"store meta.json on {fl[u][1]}"}) + "\n")
    ok = False
    if missing:
        print(f"unit {uid}: {len(missing)} of {len(users)} users have no fraglen: "
              f"{','.join(missing)}", flush=True)
        marker(root, ctl, False, -1, 0, "users without fraglen")
    elif is_done(root, cfg, ctl):
        ok = True
    else:
        fresh(cfg, ctl)
        rc, wall = sh(build + [ctl] + common + ["--stage", "all"], log)
        ok = rc == 0
        marker(root, ctl, ok, rc, wall, "all")
        if ok:
            reduce_work(cfg, ctl)
    dl = Path(cfg["dl"])
    with open(Path(cat) / "inputs.tsv", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["unit_id"] == ctl:
                for p in (dl / r["file"], dl / (r["file"] + ".md5ok"), dl / (r["file"] + ".part")):
                    p.unlink(missing_ok=True)
    (root / "status" / "units" / f"{uid}.{'done' if ok else 'fail'}").write_text(
        json.dumps({"results": {ctl: ok}, "users": len(users), "missing_fraglen": missing,
                    "host": socket.gethostname()}) + "\n")
    print(f"unit {uid} {'done' if ok else 'FAILED'}", flush=True)
    return 0 if ok else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--kit", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--units", required=True)
    ap.add_argument("--list", required=True)
    ap.add_argument("--index", type=int, required=True)
    ap.add_argument("--par", type=int, default=3)
    ap.add_argument("--keep", default="")
    ap.add_argument("--catalogue", default="configs/epi4d_build/encode/catalogue",
                    help="catalogue directory, relative to the kit")
    ap.add_argument("--fraglens", default="", help="TSV measurement_id, fraglen, cluster")
    a = ap.parse_args(argv)
    cfg = json.load(open(a.config))
    root = Path(cfg.get("status_root") or cfg["root"])  # shared storage: markers and logs
    cat = f"{a.kit}/{a.catalogue}"
    ids = [x.strip() for x in open(a.list) if x.strip()]
    uid = ids[a.index]
    with open(a.units, newline="") as f:
        unit = next(r for r in csv.DictReader(f, delimiter="\t") if r["unit_id"] == uid)
    keep = {x.strip() for x in open(a.keep)} if a.keep and os.path.exists(a.keep) else set()
    logd = root / "logs" / "units"
    logd.mkdir(parents=True, exist_ok=True)
    log = logd / f"{uid}.log"
    py = sys.executable
    build = [py, "-m", "epi4d", "build"]
    common = ["--config", a.config, "--catalogue", cat]
    ctl, kind = unit["control"], unit["control_kind"]
    members = [m for m in unit["members"].split(",") if m]
    print(f"unit {uid} control {ctl or '-'} ({kind}) members {len(members)} host "
          f"{socket.gethostname()}", flush=True)
    (root / "status" / "units").mkdir(parents=True, exist_ok=True)
    for s in ("done", "fail"):
        (root / "status" / "units" / f"{uid}.{s}").unlink(missing_ok=True)

    if kind == "control_count":
        return count_control(root, cfg, a, cat, uid, ctl, build, common, log)
    ok_ctl = True
    ctl_reads = [Path(cfg["reads"]) / ctl / "base.tagAlign.gz"] if ctl else []
    if ctl and not is_done(root, cfg, ctl + ".prep", ctl_reads):
        fresh(cfg, ctl)
        if kind in ("control_built", "control_reprep"):
            rc, wall = sh(build + [ctl] + common + ["--stage", "prep"], log)
        else:
            rc, wall = sh([py, f"{a.kit}/slurm/epi4d/submit.py", "prep-control", ctl] + common, log)
        ok_ctl = rc == 0
        marker(root, ctl + ".prep", ok_ctl, rc, wall, "prep")

    def one(mid: str) -> bool:
        if is_done(root, cfg, mid):
            return True
        fresh(cfg, mid)
        mv = ["--views", unit["views"]] if unit.get("views") else []  # units_p3 phase C: ctlmix only
        rc, wall = sh(build + [mid] + common + ["--stage", "all"] + mv, logd / f"{uid}.{mid}.log")
        ok = rc == 0
        marker(root, mid, ok, rc, wall, "all")
        if ok and mid not in keep:
            reduce_work(cfg, mid)
        return ok

    results = {}
    if ok_ctl:
        with ThreadPoolExecutor(max(1, a.par)) as ex:
            results = dict(zip(members, ex.map(one, members)))
    else:
        for mid in members:
            marker(root, mid, False, -1, 0, "control prep failed")
            results[mid] = False
    if ctl and kind == "control_built" and ok_ctl:
        if not is_done(root, cfg, ctl):
            rc, wall = sh(build + [ctl] + common + ["--stage", "count"], log)
            marker(root, ctl, rc == 0, rc, wall, "count")
            results[ctl] = rc == 0
        else:
            results[ctl] = True
    elif ctl and kind == "control_built":
        marker(root, ctl, False, -1, 0, "control prep failed")
        results[ctl] = False
    if ctl and all(results.values()) and ok_ctl:
        if ctl not in keep:
            reduce_work(cfg, ctl)
    # the unit's BAMs that are still on disk (a failed prep leaves them)
    dl = Path(cfg["dl"])
    inputs = Path(cat) / "inputs.tsv"
    mine = set(members) | ({ctl} if ctl else set())
    with open(inputs, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["unit_id"] in mine:
                for p in (dl / r["file"], dl / (r["file"] + ".md5ok"), dl / (r["file"] + ".part")):
                    p.unlink(missing_ok=True)
    ok = all(results.values()) and ok_ctl
    (root / "status" / "units" / f"{uid}.{'done' if ok else 'fail'}").write_text(
        json.dumps({"results": results, "control_prep_ok": ok_ctl,
                    "host": socket.gethostname()}) + "\n")
    print(f"unit {uid} {'done' if ok else 'FAILED'}: "
          f"{sum(results.values())}/{len(results)} ok", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
