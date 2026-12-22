"""t434 C2: the core store (plan interface I2). One forward pass per target writes the head's core,
so every processing is rendered later (tools/t434/recipe.py) without a new pass.

    python -m tools.t434.core predict --kit K --run RUN_DIR --tables T --evalset E \
        --split val|blind --targets targets.tsv [--task-id i] --chroms chr1,chr8,chr21|all \
        --out STORE [--allow-blind --freeze F --look ID] [--stats-tables S] [--stride-bins 512] \
        [--device cpu|cuda|auto] [--repeat-blind-reason TEXT]
    python -m tools.t434.core mean --store STORE --run RUN --seeds 0,1,2 --split S \
        --rule arithmetic|geometric

predict. RUN_DIR is `<...>/<run>/seed<k>` (a checkpoint of the Max-head `model_file`
tools/minicandi/mm_head.py, which returns `core` and `n_core`). targets.tsv has a header with a
`track` column (EIC track, e.g. C02M16); task i is its i-th data row (0-based; default: every row;
an i past the last row exits 0). Each track must be a leave-one-assay-out imputation target of the
split in the eval set (its inputs come from there; the target's own counts are never read, as in
minicandi/predict.py). Output `STORE/<run>/seed<k>/<split>/<track>.h5`:
  v/<chrom>      float32 core per 25 bp bin (1 = uniform-library background)
  n/<chrom>      float32 NB size before the deduplication render (`n_core`)
  ctl_v/<chrom>  float32 predicted control core (ChIP-seq only; second pass, the control channel
                 asked at the target's request C', as predict.py does it)
  attrs          track, assay, assay_class, cell, run, seed, ckpt_sha256, request_json, chroms
                 (chroms and request_json are JSON strings)
`<track>.h5.done` (JSON {"chroms", "utc"}) marks a finished file. It is removed before a call
changes the file and rewritten after the last requested chromosome. A chromosome already in the
file's `chroms` attribute is never recomputed, so a second call with more chromosomes only adds.

Request C' (I2): the target's own `log2_depth`, `run_type_pe`, `read_length`, `dedup_on`; every
other column the class-typical training value of tools/t406/fair_protocol.py `class_typical`, over
the in_eic == train rows of `--stats-tables` (default `--tables`).

Blind (`--split blind`): refused before any read unless `--allow-blind`, `--freeze F` (must name
the run; minicandi/predict.py `check_freeze`) and `--look ID`, a row of the repository's
`cruxvault/results/t434/prereg/LOOKS.tsv` with status `registered` whose gate has opened
(`gate_open_utc` set by `python -m tools.t434.prereg gate`); that row and the registration commit
must be on origin/exp/t434-final-recipe (fetched; needs a git checkout with origin access).
A compute node has neither, so the check also accepts a gate stamp (C23): `core stamp --look ID`
runs that git check where origin is reachable (laptop or login node, after `prereg gate` and the
push of LOOKS.tsv) and writes `$T434_GATE_DIR/<look>.json` (default /scratch/mforooz/t434/gate),
which the job reads instead (`check_look`: a stamp, when present, replaces the git check; it is
checked for its own sha256, the look id, status `registered`, an open gate, the registration commit
and a verification time not before the gate opened). `core check-look --look ID` runs the same
check for a job body that reads blind data without core.py. Each call is ledgered in the eval set's BLIND_PASSES.tsv as
predict.py does (key `predict:<run dir>`); the pass is closed once every listed target holds every
challenge chromosome.

mean. For each track finished in every seed, writes `STORE/<run>/ens_<rule>/<split>/<track>.h5`
over the chromosomes common to all members (kept ones are not recomputed), attribute `members`
(JSON: members [seed, ckpt_sha256, path], v_rule, n_rule). `arithmetic` averages v and ctl_v; `geometric` takes
exp(mean log) of v and ctl_v. n is the plain arithmetic mean of the members' sizes under both
rules; this ignores the between-seed spread of v (a mixture of the seeds would be wider than the
pooled NB). The same statement is in each ensemble file's `members` attribute (key `n_rule`).
Members must share one request_json.
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
LOOKS_REL = "cruxvault/results/t434/prereg/LOOKS.tsv"
OWN = ("log2_depth", "run_type_pe", "read_length", "dedup_on")
RULES = ("arithmetic", "geometric")
N_RULE = ("arithmetic mean of the members' n under every rule; ignores the between-seed spread "
          "of v")
SEED_DIR = re.compile(r"^seed(\d+)$")
ATTRS = ("track", "assay", "assay_class", "cell", "run", "seed", "ckpt_sha256", "request_json")


class CoreRefused(Exception):
    """The job may not run; nothing was read."""


def log(msg):
    print(f"[t434.core {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _tools(kit=None):
    t = Path(kit) / "tools" if kit else ROOT / "tools"
    if str(t) not in sys.path:
        sys.path.insert(0, str(t))


def run_seed(run_dir) -> tuple[str, int]:
    """(run name, seed) of `<...>/<run>/seed<k>`."""
    p = Path(str(run_dir).rstrip("/"))
    m = SEED_DIR.match(p.name)
    if not m or not p.parent.name:
        raise CoreRefused(f"--run {run_dir}: want <...>/<run>/seed<k>")
    return p.parent.name, int(m.group(1))


def read_targets(path) -> list[str]:
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or "track" not in rows[0]:
        raise CoreRefused(f"{path}: needs a header with a `track` column and one row per target")
    return [r["track"].strip() for r in rows]


GATE_DIR_ENV = "T434_GATE_DIR"
GATE_DIR_DEFAULT = "/scratch/mforooz/t434/gate"
STAMP_KEYS = ("look_id", "row", "registration_commit", "verified_utc", "verified_on", "sha256")
HEX40 = re.compile(r"^[0-9a-f]{40}$")


def stamp_path(look) -> Path:
    """Where a job looks for the look's gate stamp: $T434_GATE_DIR/<look>.json."""
    return Path(os.environ.get(GATE_DIR_ENV) or GATE_DIR_DEFAULT) / f"{look}.json"


def _stamp_sha(d: dict) -> str:
    body = {k: d[k] for k in STAMP_KEYS if k != "sha256"}
    return hashlib.sha256(json.dumps(body, sort_keys=True).encode()).hexdigest()


def write_stamp(look, out, repo: Path | None = None, fetch: bool = True) -> dict:
    """Run the git form of check_look (origin reachable) and write the look's gate stamp to
    `out`. Refuses (CoreRefused) exactly when check_look refuses; never writes LOOKS.tsv."""
    from tools.t434 import prereg as PR
    repo = Path(repo or ROOT)
    row = _check_look_git(look, repo, fetch)
    try:
        commit = PR.resolve_commit(repo, row)
    except PR.PreregError as e:
        raise CoreRefused(str(e)) from e
    d = {"look_id": look, "row": row, "registration_commit": commit,
         "verified_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
         "verified_on": os.uname().nodename}
    d["sha256"] = _stamp_sha(d)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    tmp.write_text(json.dumps(d, indent=1, sort_keys=True) + "\n")
    tmp.replace(out)
    return d


def read_stamp(look, path: Path) -> dict:
    """The LOOKS.tsv row held by a gate stamp, after every check of the stamp; else CoreRefused."""
    from tools.t434 import prereg as PR
    try:
        d = json.loads(Path(path).read_text())
    except (OSError, ValueError) as e:
        raise CoreRefused(f"gate stamp {path}: unreadable ({e})") from e
    if not isinstance(d, dict) or set(d) != set(STAMP_KEYS):
        raise CoreRefused(f"gate stamp {path}: keys must be {sorted(STAMP_KEYS)}")
    if d["sha256"] != _stamp_sha(d):
        raise CoreRefused(f"gate stamp {path}: sha256 does not match its content")
    row = d["row"]
    if not isinstance(row, dict) or sorted(row) != sorted(PR.COLS):
        raise CoreRefused(f"gate stamp {path}: row must have the LOOKS.tsv columns")
    if d["look_id"] != look or row["look_id"] != look:
        raise CoreRefused(f"gate stamp {path} is for look {d['look_id']}, not {look}")
    if row["status"] != "registered":
        raise CoreRefused(f"gate stamp {path}: look {look} had status {row['status']}")
    gate = str(row["gate_open_utc"]).strip()
    if gate in ("", "-"):
        raise CoreRefused(f"gate stamp {path}: look {look}: the gate had not opened")
    if not HEX40.match(str(d["registration_commit"])):
        raise CoreRefused(f"gate stamp {path}: registration_commit is not a commit sha")
    try:
        if PR._parse_utc(d["verified_utc"]) < PR._parse_utc(gate):
            raise CoreRefused(f"gate stamp {path}: verified {d['verified_utc']} before the gate "
                              f"opened {gate}")
    except ValueError as e:
        raise CoreRefused(f"gate stamp {path}: bad time ({e})") from e
    return row


def check_look(look, repo: Path | None = None, fetch: bool = True) -> dict:
    """The look's LOOKS.tsv row: status `registered`, gate open, and the same row (gate_open_utc
    included) on origin/exp/t434-final-recipe, whose registration commit
    `tools.t434.prereg.resolve_commit` finds on origin. On a compute node (no origin), the gate
    stamp `stamp_path(look)` replaces that git check when it exists (read_stamp). Else
    CoreRefused. Never writes."""
    if not look:
        raise CoreRefused("--split blind needs --look ID (a registered look, gate open)")
    sp = stamp_path(look)
    if sp.is_file():
        return read_stamp(look, sp)
    return _check_look_git(look, Path(repo or ROOT), fetch)


def _check_look_git(look, repo: Path, fetch: bool) -> dict:
    from tools.t434 import prereg as PR
    if not look:
        raise CoreRefused("--split blind needs --look ID (a registered look, gate open)")
    try:
        row = PR._row(PR.read_looks(repo), look)
        if row is None:
            raise CoreRefused(f"look {look} is not registered in {LOOKS_REL}")
        if row["status"] != "registered":
            raise CoreRefused(f"look {look} has status {row['status']}; want `registered`")
        if row["gate_open_utc"].strip() in ("", "-"):
            raise CoreRefused(f"look {look}: the gate has not opened (`python -m tools.t434."
                              f"prereg gate --look {look}`, then commit and push LOOKS.tsv)")
        if fetch:
            PR._fetch(repo)
        PR.resolve_commit(repo, row)
        shown = PR._git(repo, "show", f"{PR.REMOTE}/{PR.BRANCH}:{LOOKS_REL}", check=False)
        if shown.returncode != 0:
            raise CoreRefused(f"{LOOKS_REL} is not on {PR.REMOTE}/{PR.BRANCH}")
        lines = shown.stdout.splitlines()
        remote = [dict(zip(PR.COLS, ln.split("\t"))) for ln in lines[1:] if ln.strip()]
        if PR._row(remote, look) != row:
            raise CoreRefused(f"look {look}: the row with its gate_open_utc is not on "
                              f"{PR.REMOTE}/{PR.BRANCH}; commit and push LOOKS.tsv")
    except PR.PreregError as e:
        raise CoreRefused(str(e)) from e
    return row


def store_dir(store, run, seed_or_ens, split) -> Path:
    tag = seed_or_ens if str(seed_or_ens).startswith("ens_") else f"seed{int(seed_or_ens)}"
    return Path(store) / run / tag / split


def file_chroms(path: Path) -> list[str]:
    if not path.is_file():
        return []
    with h5py.File(path, "r") as f:
        return list(json.loads(f.attrs.get("chroms", "[]")))


def done_chroms(path: Path) -> list[str] | None:
    d = Path(str(path) + ".done")
    return list(json.loads(d.read_text())["chroms"]) if d.is_file() else None


def _mark_done(path: Path, chroms) -> None:
    d = Path(str(path) + ".done")
    tmp = d.with_name(d.name + ".tmp")
    tmp.write_text(json.dumps({"chroms": sorted(chroms),
                               "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}) + "\n")
    tmp.replace(d)


def write_chrom(path: Path, attrs: dict, chrom: str, arrays: dict) -> None:
    """Add `chrom` to the store file; its name enters `chroms` only after the data are flushed."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "a") as f:
        for k, v in attrs.items():
            if k in f.attrs and k != "chroms" and str(f.attrs[k]) != str(v):
                raise CoreRefused(f"{path}: attribute {k} {f.attrs[k]!r} != {v!r} of this call")
            f.attrs[k] = v
        for name, arr in arrays.items():
            g = f.require_group(name)
            if chrom in g:
                del g[chrom]                       # a partial write of an earlier, killed call
            g.create_dataset(chrom, data=np.asarray(arr, np.float32))
        f.flush()
        have = list(json.loads(f.attrs.get("chroms", "[]")))
        f.attrs["chroms"] = json.dumps(sorted(set(have) | {chrom}))
        f.flush()


# ---------------------------------------------------------------------------- predict
def core_predictor(kit=None):
    _tools(kit)
    import torch
    from minicandi import contract as K
    from minicandi.predict import Predictor, tiles

    class CorePredictor(Predictor):
        def predict_core(self, job, chrom, values: dict, want_ctl: bool):
            """(v, n, ctl_v or None), float64 [n_bins] of one chromosome at the request C'."""
            from tools.t406 import cf_predict as CF
            row = self.ds.rows[job["target"]]
            t = K.TRACK_INDEX[row["assay"]]
            ci = K.TRACK_INDEX[K.CONTROL]
            nb = self.ds.n_bins[chrom]
            v, n = np.empty(nb), np.empty(nb)
            ctl = np.empty(nb) if want_ctl else None
            tl = tiles(nb, self.L, self.stride)
            for b0 in range(0, len(tl), self.bs):
                part = tl[b0:b0 + self.bs]
                with self._hidden_target(job):
                    batch = K.collate([self.ds.window(chrom, w, job["inputs"], [job["target"]])
                                       for w, _, _ in part])
                batch = CF.apply_override(batch, t, values)
                p = self._core(batch)
                if want_ctl:
                    b2 = {k: (x.clone() if torch.is_tensor(x) else x) for k, x in batch.items()}
                    b2["c_out"][:, ci] = b2["c_out"][:, t]
                    b2["y_avail"][:, ci] = True
                    b2["y_kind"][:, ci] = K.KIND_IMPUTE
                    pc = self._core(b2)["core"][:, :, ci]
                for i, (w, lo, hi) in enumerate(part):
                    v[lo:hi] = p["core"][i, lo - w:hi - w, t]
                    n[lo:hi] = p["n_core"][i, lo - w:hi - w, t]
                    if want_ctl:
                        ctl[lo:hi] = pc[i, lo - w:hi - w]
            return v, n, ctl

        def _core(self, batch):
            b = {k: (x.to(self.device) if torch.is_tensor(x) else x) for k, x in batch.items()}
            with torch.no_grad():
                o = self.model(b)
            if "core" not in o or "n_core" not in o:
                raise CoreRefused("the model returns no `core`/`n_core` (not the Max head of "
                                  "tools/minicandi/mm_head.py at t434 or later)")
            return {k: o[k].detach().cpu().double().numpy() for k in ("core", "n_core")}

    return CorePredictor


def request_values(p, row, stats_tables, kit, lab: str = "typical") -> tuple[dict, list]:
    """({column index: value} of the request C', the list in META_COLUMNS order).

    `lab` (t434 proto_train, the lab-scramble evaluation; default `typical` = the request above):
    `own` feeds the target's recorded `lab_id`; `swap` feeds the most frequent `lab_id` of the
    in_eic == train rows of the target's class that differs from the class-typical one (the
    class-typical one is kept when the class has a single lab)."""
    from minicandi import contract as K
    from tools.t406 import fair_protocol as FP
    typ, _ = FP.class_typical(stats_tables, kit)
    cls = row["assay_class"]
    if cls not in typ:
        raise CoreRefused(f"no in_eic == train row of class {cls!r} in {stats_tables}")
    own = [float(x) for x in p.ds.encoder.c_out(row)]
    fed = [own[i] if c in OWN else float(typ[cls][i]) for i, c in enumerate(K.META_COLUMNS)]
    if lab != "typical":
        li = K.META_COLUMNS.index("lab_id")
        if lab == "own":
            fed[li] = own[li]
        elif lab == "swap":
            from collections import Counter
            cnt = Counter(float(p.ds.encoder.meta(r)[li])
                          for r in FP.read_tsv(Path(stats_tables) / "measurements.tsv")
                          if r.get("in_eic") == "train" and r.get("assay_class") == cls)
            other = [v for v, _ in cnt.most_common() if v != fed[li]]
            if other:
                fed[li] = other[0]
        else:
            raise CoreRefused(f"--lab {lab!r}: want typical, own or swap")
    return dict(enumerate(fed)), fed


def cmd_predict(a) -> int:
    run, seed = run_seed(a.run)
    if a.split == "blind":                      # every blind check before anything is read
        if not a.allow_blind:
            raise CoreRefused("--split blind needs --allow-blind")
        if not a.freeze:
            raise CoreRefused("--split blind needs --freeze <FREEZE.md>")
        look = check_look(a.look)
    else:
        look = None
    tracks = read_targets(a.targets)
    if a.task_id is not None:
        if a.task_id >= len(tracks):
            log(f"task {a.task_id} >= {len(tracks)} targets; nothing to do")
            return 0
        mine = [tracks[a.task_id]]
    else:
        mine = list(tracks)
    _tools(a.kit)
    import torch
    from minicandi import contract as K
    from onion_eval import score as S
    from onion_eval import signal_from_counts as SIG
    device = a.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    out = store_dir(a.out, run, seed, a.split)
    from minicandi.predict import PredictRefused
    try:
        p = core_predictor(a.kit)(a.run, a.tables, a.evalset, split=a.split,
                                  allow_blind=a.allow_blind, freeze=a.freeze, out=out,
                                  device=device, stride_bins=a.stride_bins,
                                  chroms=None if a.chroms == "all" else a.chroms.split(","),
                                  repeat_blind_reason=a.repeat_blind_reason, log=log)
    except (PredictRefused, PermissionError) as e:
        raise CoreRefused(str(e)) from e
    jobs = {j["track"]: j for j in p.jobs}
    bad = [t for t in tracks if t not in jobs]
    if bad:
        raise CoreRefused(f"targets {bad} are not {a.split} leave-one-assay-out imputation "
                          f"targets of {a.evalset}")
    ckpt = Path(a.run) / "ckpt.pt"
    ckpt_sha = S.sha256_file(ckpt) if ckpt.is_file() else ""
    ledger = entry = None
    if a.split == "blind":
        try:
            ledger, entry = p._ledger_start()
        except PredictRefused as e:
            raise CoreRefused(str(e)) from e
    stats = a.stats_tables or a.tables
    for track in mine:
        job = jobs[track]
        path = out / f"{track}.h5"
        have = done_chroms(path)
        if have is not None and set(p.chroms) <= set(have):
            log(f"skip: {track} holds {p.chroms}")
            continue
        row = p.ds.rows[job["target"]]
        values, fed = request_values(p, row, stats, a.kit, a.lab)
        want_ctl = SIG.route_of(row["assay_class"] or row["assay"]) == "chip"
        if want_ctl and not p.predict_control:
            raise CoreRefused(f"{track}: a ChIP-seq core needs the run's predicted control "
                              f"(predict_control)")
        request = {"c_out": dict(zip(K.META_COLUMNS, fed)), "own": list(OWN),
                   **({"lab": a.lab} if a.lab != "typical" else {}),
                   "stats_tables": str(stats), "measurement_id": job["target"],
                   "inputs": job["inputs"], "evalset": str(p.evalset_path), "look": look and
                   look["look_id"]}
        attrs = {"track": track, "assay": row["assay"], "assay_class": row["assay_class"],
                 "cell": row["cell"], "run": run, "seed": seed, "ckpt_sha256": ckpt_sha,
                 "request_json": json.dumps(request, sort_keys=True)}
        Path(str(path) + ".done").unlink(missing_ok=True)
        present = set(file_chroms(path))
        for c in p.chroms:
            if c in present:
                continue
            t0 = time.time()
            v, n, ctl = p.predict_core(job, c, values, want_ctl)
            arrays = {"v": v, "n": n} | ({"ctl_v": ctl} if want_ctl else {})
            write_chrom(path, attrs, c, arrays)
            log(f"{track} {c}: {len(v)} bins in {time.time() - t0:.1f} s")
        _mark_done(path, file_chroms(path))
    if ledger is not None:
        full = set(p.full)
        if all(set(done_chroms(out / f"{t}.h5") or []) >= full for t in tracks):
            p._ledger_finish(ledger, entry)
            log("blind pass ledgered as predicted")
    return 0


# ---------------------------------------------------------------------------- mean
def _pool(arrs, rule):
    x = np.stack([np.asarray(a, np.float64) for a in arrs])
    if rule == "geometric":
        with np.errstate(divide="ignore"):
            return np.exp(np.log(x).mean(0))
    return x.mean(0)


def cmd_mean(a) -> int:
    if a.rule not in RULES:
        raise CoreRefused(f"--rule {a.rule}: want one of {RULES}")
    seeds = [int(s) for s in a.seeds.split(",")]
    dirs = {s: store_dir(a.store, a.run, s, a.split) for s in seeds}
    sets = [{p.name[:-len(".h5.done")] for p in d.glob("*.h5.done")} for d in dirs.values()]
    tracks = sorted(set.intersection(*sets)) if sets else []
    out = store_dir(a.store, a.run, f"ens_{a.rule}", a.split)
    for track in tracks:
        paths = {s: dirs[s] / f"{track}.h5" for s in seeds}
        common = set.intersection(*(set(done_chroms(p) or []) for p in paths.values()))
        dst = out / f"{track}.h5"
        have = set(file_chroms(dst))
        todo = sorted(common - have)
        if not todo:
            if done_chroms(dst) is None and have:
                _mark_done(dst, have)
            continue
        fs = {s: h5py.File(p, "r") for s, p in paths.items()}
        with contextlib.ExitStack() as st:
            for f in fs.values():
                st.enter_context(f)
            reqs = {f.attrs["request_json"] for f in fs.values()}
            if len(reqs) != 1:
                raise CoreRefused(f"{track}: seeds {seeds} were predicted at different requests")
            f0 = fs[seeds[0]]
            members = {"members": [{"seed": s, "ckpt_sha256": str(fs[s].attrs["ckpt_sha256"]),
                                    "path": str(paths[s])} for s in seeds],
                       "v_rule": a.rule, "n_rule": N_RULE}
            attrs = {k: f0.attrs[k] for k in ("track", "assay", "assay_class", "cell",
                                              "request_json")}
            attrs.update(run=a.run, seed=f"ens_{a.rule}", ckpt_sha256="",
                         members=json.dumps(members))
            Path(str(dst) + ".done").unlink(missing_ok=True)
            for c in todo:
                arrays = {"v": _pool([fs[s]["v"][c][:] for s in seeds], a.rule),
                          "n": _pool([fs[s]["n"][c][:] for s in seeds], "arithmetic")}
                if "ctl_v" in f0:
                    arrays["ctl_v"] = _pool([fs[s]["ctl_v"][c][:] for s in seeds], a.rule)
                write_chrom(dst, attrs, c, arrays)
        _mark_done(dst, file_chroms(dst))
        log(f"{track}: ens_{a.rule} over seeds {seeds}, added {todo}")
    log(f"{len(tracks)} tracks finished in every seed of {a.run}/{a.split}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("predict")
    for k in ("kit", "run", "tables", "evalset", "targets", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--split", required=True, choices=("val", "blind"))
    p.add_argument("--task-id", type=int, default=None)
    p.add_argument("--chroms", required=True, help="comma list or `all`")
    p.add_argument("--stats-tables", default=None, help="class-typical C' source (default "
                                                        "--tables)")
    p.add_argument("--stride-bins", type=int, default=512)
    p.add_argument("--lab", default="typical", choices=("typical", "own", "swap"),
                   help="lab_id of the request C' (request_values; t434 proto_train)")
    p.add_argument("--device", default="cpu", help="cpu, cuda or auto")
    p.add_argument("--allow-blind", action="store_true")
    p.add_argument("--freeze", default=None)
    p.add_argument("--look", default=None)
    p.add_argument("--repeat-blind-reason", default=None)
    p.set_defaults(fn=cmd_predict)
    p = sp.add_parser("mean")
    for k in ("store", "run", "seeds", "split"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--rule", required=True, choices=RULES)
    p.set_defaults(fn=cmd_mean)
    p = sp.add_parser("stamp", help="write the look's gate stamp (origin must be reachable)")
    p.add_argument("--look", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--no-fetch", action="store_true")
    p.set_defaults(fn=lambda a: (print(json.dumps(write_stamp(a.look, a.out, fetch=not a.no_fetch)
                                                  ["row"]["gate_open_utc"])), 0)[1])
    p = sp.add_parser("check-look", help="exit 0 only if check_look accepts the look")
    p.add_argument("--look", required=True)
    p.add_argument("--no-fetch", action="store_true")
    p.set_defaults(fn=lambda a: (log(f"look {check_look(a.look, fetch=not a.no_fetch)['look_id']}"
                                     f" accepted"), 0)[1])
    a = ap.parse_args(argv)
    try:
        return a.fn(a)
    except CoreRefused as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
