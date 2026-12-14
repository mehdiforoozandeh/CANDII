#!/usr/bin/env python3
"""t434 C13: ChromImpute on the ICC board (plan I9). CPU only; Jason Ernst's jar (v1.0.5) unchanged.

ChromImpute is run with its own five data commands and their defaults (`../README.md`, "What we do
not pass"). This module is I/O and job plumbing on both sides of the jar.

    python competitors/chromimpute/icc/icc.py prepare --run RUN --evalset E --work W [--workers N]
        The compendium. Tracks: the scorer's training base views (`ds.train_base` of the identity
        run), one per (cell, assay); every column must be an `in_eic == train` row and none may be
        an item target, else FairnessError. A validation or blind row is never read. Value:
        extension counts x REF / depth, depth = 2**log2_depth of the row's C' (the rule of the
        Average and of the Avocado and eDICE rivals), REF the median depth of the columns.
        Grid: the POSITION PANEL, i.e. the eval set's 256 scored regions then its 16 fit_regions,
        each declared as its own chromosome `r000` .. `r271` of (region_bins + 2 PAD) x 25 bp: the
        region and PAD = 400 bins of its real flank on each side (no feature window spans two
        regions, the rule of the repo's D32 region grid; Apply writes 0 on the outer 400 bins). Writes
        W/input/{chrominfo.txt, inputinfofile.txt, signal/<sample>.<mark>.bedgraph.gz},
        W/targets.tsv (target, sample, mark, depth) and W/panel.json (written last).
    python competitors/chromimpute/icc/icc.py stages --work W --jar JAR --java JAVA
        [--workers N] [--mx 3000M] [--only-target T]
        Convert and ComputeGlobalDist for every compendium mark, then GenerateTrainData for every
        target mark, then Train and Apply (-printonefile) for every target. Every flag is the jar's
        default. Each item leaves W/done/<stage>.<item>; a rerun skips it. Seconds per item go to
        W/timing.tsv. `--only-target` restricts the last three stages to one target.
    python competitors/chromimpute/icc/icc.py collect --work W --out PRED [--only-target T]
        Apply's one-file wig of each target -> PRED/<target>.npz with `mu` [256 x region_bins],
        `mu_fit` [16 x region_bins], `assay`: max(prediction, 0) x depth(C' of the target) / REF.
        The input of `python -m tools.t434.rival_store prepare`.
    python competitors/chromimpute/icc/icc.py run --run RUN --evalset E --work W --out PRED
        --jar JAR --java JAVA [--workers N] [--mx M] [--probe]
        prepare, stages, collect. `--probe`: one target only (the target whose assay has the most
        compendium tracks, the costliest GenerateTrainData, Train and Apply), then W/probe.json
        with the measured seconds per stage and the projected CPU-h of the rest.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
CI_DIR = HERE.parent
REPO = CI_DIR.parents[1]
for _p in (str(REPO / "tools"), str(REPO / "src")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

RESOLUTION = 25
TRAIN_SPLIT = "train"
NOCELL = "NOCELL"              # a training row with no cell id (one control library) gets this sample
NAME_RE = re.compile(r"^[A-Za-z0-9_-]+$")
STAGES = ("convert", "dist", "gtd", "train", "apply")
PROJECTION_SLACK = 1.3         # allocated CPU-h over summed item seconds (stage barriers, JVM tails)
# Apply writes 0 on the first and last 400 bins of every declared chromosome (the default wide
# window, 400 bins; measured on Fir with the jar, 2026-12-14). Each region-chromosome therefore
# carries PAD bins of its real genomic flank on both sides; predictions are read from the middle.
PAD = 400


class FairnessError(ValueError):
    pass


def _log(*m):
    print(time.strftime("%H:%M:%S"), *m, flush=True)


# ------------------------------------------------------------------------------------ pure parts

def region_name(i: int) -> str:
    return f"r{i:03d}"


def sample_name(cell: str) -> str:
    s = str(cell) if cell else NOCELL
    if not NAME_RE.match(s):
        raise ValueError(f"cell id {cell!r} is not a usable ChromImpute sample name")
    return s


def signal_file(sample: str, mark: str) -> str:
    if not NAME_RE.match(mark):
        raise ValueError(f"assay {mark!r} is not a usable ChromImpute mark name")
    return f"{sample}.{mark}.bedgraph.gz"


def compendium(train_base: dict, rows: dict, item_targets) -> list:
    """[(cell, assay, measurement id)] in (cell, assay) order. FairnessError on a column whose row
    is not a training library or is an item target: no validation value may enter the jar."""
    cols, bad = [], []
    tset = set(item_targets)
    for (cell, assay), m in sorted(train_base.items()):
        if rows[m].get("in_eic") != TRAIN_SPLIT or m in tset:
            bad.append((m, rows[m].get("in_eic")))
        cols.append((str(cell), str(assay), m))
    if bad:
        raise FairnessError(f"compendium columns that are not {TRAIN_SPLIT} libraries or are item "
                            f"targets: {bad[:5]}")
    if not cols:
        raise FairnessError("no compendium columns")
    return cols


def bedgraph_block(values, chrom: str, decimals: int = 4) -> str:
    """Run-length bedgraph of one region-chromosome (`prepare.bedgraph_lines`, the repo's writer)."""
    return "".join(_prepare_mod().bedgraph_lines(values, chrom, decimals=decimals))


_PREP = None


def _prepare_mod():
    """`competitors/chromimpute/prepare.py`, loaded by path (no clash with another `prepare`)."""
    global _PREP
    if _PREP is None:
        import importlib.util
        spec = importlib.util.spec_from_file_location("chromimpute_prepare", CI_DIR / "prepare.py")
        _PREP = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(_PREP)
    return _PREP


def read_padded(read, m, chrom, start, rb, pad=PAD):
    """Counts of bins [start - pad, start + rb + pad); bins left of the chromosome start are 0
    (`read` returns 0 past the end)."""
    import numpy as np
    lo = int(start) - pad
    out = np.zeros(rb + 2 * pad, np.float64)
    a = max(lo, 0)
    out[a - lo:] = np.asarray(read(m, chrom, a, rb + 2 * pad - (a - lo)), np.float64)
    return out


def parse_onefile(text_lines, n_chroms: int, rb: int):
    """Apply -printonefile output -> float64 [n_chroms x rb]. Blocks must be r000.. in order, each
    exactly rb values (fixedStep, step 25). Header lines are skipped. `rb` is the declared length."""
    import numpy as np
    out = np.full((n_chroms, rb), np.nan)
    cur, k = None, 0
    for ln in text_lines:
        ln = ln.strip()
        if not ln or ln.startswith("track"):
            continue
        if ln.startswith("fixedStep"):
            if cur is not None and k != rb:
                raise ValueError(f"{region_name(cur)}: {k} values, expected {rb}")
            kv = dict(t.split("=", 1) for t in ln.split()[1:])
            if kv.get("step") != str(RESOLUTION) or kv.get("start") != "1":
                raise ValueError(f"unexpected wig header {ln!r}")
            m = re.match(r"^r(\d+)$", kv["chrom"])
            if not m or int(m.group(1)) >= n_chroms:
                raise ValueError(f"unexpected chromosome {kv['chrom']!r}")
            cur, k = int(m.group(1)), 0
            continue
        if ln.startswith("variableStep"):
            raise ValueError("variableStep wig: Apply writes fixedStep")
        if cur is None or k >= rb:
            raise ValueError(f"value outside a block or past {rb} bins (block {cur})")
        out[cur, k] = float(ln)
        k += 1
    if cur is not None and k != rb:
        raise ValueError(f"{region_name(cur)}: {k} values, expected {rb}")
    if np.isnan(out).any():
        miss = sorted({region_name(int(i)) for i in np.where(np.isnan(out).any(1))[0]})
        raise ValueError(f"no prediction for {len(miss)} region(s): {miss[:5]}")
    return out


def to_pred(block, n_regions: int, depth_target: float, ref_depth: float, pad: int = PAD):
    """[n_chroms x (rb + 2 pad)] at REF -> (mu [n_regions x rb], mu_fit [rest x rb]) at the
    target's depth; the flanks are dropped."""
    import numpy as np
    x = np.asarray(block, np.float64)
    x = x[:, pad:x.shape[1] - pad]
    x = np.maximum(x, 0.0) * (float(depth_target) / float(ref_depth))
    return x[:n_regions].astype(np.float32), x[n_regions:].astype(np.float32)


def stage_items(stage: str, marks: list, targets: list) -> list:
    """The work items of a stage: a mark (convert, dist, gtd) or a target row (train, apply)."""
    if stage in ("convert", "dist"):
        return list(marks)
    if stage == "gtd":
        return sorted({t[2] for t in targets})
    return list(targets)


def java_args(stage: str, item, W: Path) -> list:
    """The jar's argument list for one item; every option at the jar's default (`../README.md`)."""
    i = W / "input"
    ii, ci = str(i / "inputinfofile.txt"), str(i / "chrominfo.txt")
    conv, dist, td = str(W / "CONVERTEDDIR"), str(W / "DISTANCEDIR"), str(W / "TRAINDATADIR")
    pred, imp = str(W / "PREDICTORDIR"), str(W / "OUTPUTIMPUTEDIR")
    if stage == "convert":
        return ["Convert", "-m", item, str(i / "signal"), ii, ci, conv]
    if stage == "dist":
        return ["ComputeGlobalDist", "-m", item, conv, ii, ci, dist]
    if stage == "gtd":
        return ["GenerateTrainData", conv, dist, ii, ci, td, item]
    t, s, m = item[0], item[1], item[2]
    if stage == "train":
        return ["Train", td, ii, pred, s, m]
    if stage == "apply":
        return ["Apply", "-printonefile", "-o", f"{t}.wig", conv, dist, pred, ii, ci, imp, s, m]
    raise ValueError(stage)


def item_key(stage: str, item) -> str:
    return item if isinstance(item, str) else item[0]


def rest_cpu_h(gtd_s: float, train_s: float, apply_s: float, n_gtd_marks: int, n_targets: int,
               cpus: int) -> float:
    """Allocated CPU-h of the rest after a one-target probe, on a job of `cpus` CPUs with one item
    per CPU and a barrier between stages: cpus x sum over the stages GenerateTrainData (G - 1
    items), Train and Apply (N - 1 items each) of ceil(items / cpus) x the probe's item seconds,
    x PROJECTION_SLACK. The probe target's assay has the most compendium tracks, so its item
    seconds are the per-item maximum; CPUs idle at a barrier are counted."""
    import math
    cpus = int(cpus)
    if cpus < 1:
        raise ValueError("cpus must be >= 1")
    wall = 0.0
    for items, sec in ((n_gtd_marks - 1, gtd_s), (n_targets - 1, train_s),
                       (n_targets - 1, apply_s)):
        wall += math.ceil(max(int(items), 0) / cpus) * float(sec)
    return round(cpus * wall * PROJECTION_SLACK / 3600.0, 2)


def projection(timing: list, n_gtd_marks: int, n_targets: int, probe_target, probe_mark,
               cpus: int = 16) -> dict:
    """The probe's item seconds and `rest_cpu_h` on a full job of `cpus` CPUs."""
    sec = {}
    for stage, key, s, rc in timing:
        if rc == 0:
            sec.setdefault(stage, {})[key] = s
    need = {"gtd": probe_mark, "train": probe_target, "apply": probe_target}
    miss = [st for st, k in need.items() if k not in sec.get(st, {})]
    if miss:
        raise ValueError(f"probe timing lacks {miss}")
    g, tr, ap = sec["gtd"][probe_mark], sec["train"][probe_target], sec["apply"][probe_target]
    return {"gtd_s": g, "train_s": tr, "apply_s": ap,
            "convert_s_sum": sum(sec.get("convert", {}).values()),
            "dist_s_sum": sum(sec.get("dist", {}).values()),
            "n_gtd_marks": n_gtd_marks, "n_targets": n_targets, "slack": PROJECTION_SLACK,
            "cpus": int(cpus),
            "rest_cpu_h": rest_cpu_h(g, tr, ap, n_gtd_marks, n_targets, cpus)}


def project(argv=None) -> int:
    """`project --probe-json probe.json --cpus N`: print rest_cpu_h for a full job of N CPUs from
    the probe's item seconds (stdlib only; runs on the laptop)."""
    ap = argparse.ArgumentParser(prog="icc project")
    ap.add_argument("--probe-json", required=True)
    ap.add_argument("--cpus", type=int, required=True)
    a = ap.parse_args(argv)
    d = json.loads(Path(a.probe_json).read_text(encoding="utf-8"))
    print(rest_cpu_h(d["gtd_s"], d["train_s"], d["apply_s"], d["n_gtd_marks"], d["n_targets"],
                     a.cpus))
    return 0


# ------------------------------------------------------------------------------------ files

def read_targets(W: Path) -> list:
    rows = []
    for ln in (W / "targets.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        t, s, m, d = ln.split("\t")
        rows.append((t, s, m, float(d)))
    return rows


def read_inputinfo(W: Path) -> list:
    return [tuple(ln.split("\t")[:2]) for ln in
            (W / "input" / "inputinfofile.txt").read_text(encoding="utf-8").splitlines() if ln]


def read_timing(W: Path) -> list:
    p = W / "timing.tsv"
    if not p.is_file():
        return []
    out = []
    for ln in p.read_text(encoding="utf-8").splitlines():
        st, k, s, rc = ln.split("\t")
        out.append((st, k, float(s), int(rc)))
    return out


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


# ------------------------------------------------------------------------------------ prepare

def _scorer(run, evalset):
    from t434 import rival_store as RS
    return RS._scorers(run, evalset, _log)["model"]


def _depth(sc, row) -> float:
    import numpy as np
    return 2.0 ** float(np.asarray(sc._encoder_depth(row))[0])


def _item_targets(sc) -> list:
    from onion_eval import predict_store as P
    from t434 import rival_store as RS
    return sorted(RS._item_targets(P.requests(sc)))


_MAT = None        # [n_bins_total x n_cols] for the forked bedgraph writers


def _write_column(args):
    j, path, n_chroms, rb = args
    tmp = Path(str(path) + ".part")
    with gzip.open(tmp, "wt", compresslevel=1) as fh:
        for r in range(n_chroms):
            fh.write(bedgraph_block(_MAT[r * rb:(r + 1) * rb, j], region_name(r)))
    os.replace(tmp, path)
    return j


def prepare(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="icc prepare")
    ap.add_argument("--run", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args(argv)
    W = Path(a.work)
    if (W / "panel.json").is_file():
        _log(f"prepare: skip, {W / 'panel.json'} exists")
        return 0
    import numpy as np
    global _MAT
    sc = _scorer(a.run, a.evalset)
    rows = sc.ds.rows
    if sc.fit_on != "fit_regions":
        raise ValueError("the eval set has no fit_regions: the dispersion fit needs them")
    targets = _item_targets(sc)
    cols = compendium(sc.ds.train_base, rows, targets)
    regs = list(sc.regions) + list(sc.fit_regions)
    rb, nr = int(sc.rb), len(regs)
    depth = {m: _depth(sc, rows[m]) for _, _, m in cols}
    ref = float(np.median(list(depth.values())))
    samples = {(sample_name(c), x) for c, x, _ in cols}
    if len(samples) != len(cols):
        raise ValueError("two compendium columns map to one (sample, mark)")
    trows, missing = [], []
    for t in targets:
        r = sc._row(t)
        s, m = sample_name(r["cell"]), str(r["assay"])
        if not any(ss == s for ss, _ in samples) or not any(mm == m for _, mm in samples):
            missing.append((t, s, m))
        trows.append((t, s, m, _depth(sc, r)))
    if missing:
        raise ValueError(f"targets with no compendium track of their cell or assay: {missing[:5]}")
    t0 = time.time()
    L = rb + 2 * PAD
    _MAT = np.zeros((nr * L, len(cols)), np.float32)
    rd = lambda m, c, s, n: sc.ds.read(m, c, int(s), int(n), "counts")   # noqa: E731
    for j, (_, _, m) in enumerate(cols):
        f = ref / depth[m]
        for r, (c, s) in enumerate(regs):
            _MAT[r * L:(r + 1) * L, j] = read_padded(rd, m, c, s, rb) * f
    _log(f"prepare: {nr} regions x {len(cols)} tracks read in {time.time() - t0:.0f} s")
    inp = W / "input"
    (inp / "signal").mkdir(parents=True, exist_ok=True)
    (inp / "chrominfo.txt").write_text(
        "".join(f"{region_name(r)}\t{L * RESOLUTION}\n" for r in range(nr)), encoding="utf-8")
    (inp / "inputinfofile.txt").write_text(
        "".join(f"{sample_name(c)}\t{x}\t{signal_file(sample_name(c), x)}\n" for c, x, _ in cols),
        encoding="utf-8")
    (W / "targets.tsv").write_text(
        "target\tsample\tmark\tdepth\n" + "".join(f"{t}\t{s}\t{m}\t{d!r}\n" for t, s, m, d in trows),
        encoding="utf-8")
    jobs = [(j, inp / "signal" / signal_file(sample_name(c), x), nr, L)
            for j, (c, x, _) in enumerate(cols)]
    t0 = time.time()
    if a.workers > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(a.workers) as pool:
            for _ in pool.imap_unordered(_write_column, jobs):
                pass
    else:
        for jb in jobs:
            _write_column(jb)
    _log(f"prepare: {len(cols)} bedgraphs written in {time.time() - t0:.0f} s")
    _MAT = None
    from onion_eval import score as S
    doc = {"run": str(Path(a.run).resolve()), "evalset": str(Path(a.evalset).resolve()),
           "evalset_sha256": S.sha256_file(sc.evalset_path), "tables_sha256": sc.tables_sha256,
           "region_bins": rb, "pad_bins": PAD, "n_regions": len(sc.regions), "n_fit_regions": len(sc.fit_regions),
           "chromosomes": f"{region_name(0)}..{region_name(nr - 1)}: scored regions, then fit_regions",
           "regions": [[c, int(s)] for c, s in regs],
           "n_columns": len(cols), "n_marks": len({x for _, x, _ in cols}),
           "n_samples": len({c for c, _, _ in cols}), "n_targets": len(trows),
           "split_of_every_column": TRAIN_SPLIT, "ref_depth": ref,
           "value": "extension counts x ref_depth / 2**log2_depth(C') of the column, 4 decimals",
           "columns": [[c, x, m, depth[m]] for c, x, m in cols],
           "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    (W / "panel.json").write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    _log(f"prepare: {W}")
    return 0


# ------------------------------------------------------------------------------------ the jar

_TLOCK = threading.Lock()


def _run_item(stage, item, W: Path, java: str, jar: str, mx: str, tries: int = 3) -> int:
    key = item_key(stage, item)
    done = W / "done" / f"{stage}.{key}"
    if done.is_file():
        return 0
    env = dict(os.environ)
    env.pop("JAVA_TOOL_OPTIONS", None)        # the java module's -Xmx2g overrides -mx
    cmd = [java, f"-mx{mx}", "-jar", jar] + java_args(stage, item, W)
    logp = W / "jlogs" / f"{stage}.{key}.log"
    rc, t0 = 1, time.time()
    for k in range(tries):
        with open(logp, "w") as fh:
            rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env)
        if rc == 0:
            break
        time.sleep(10 * (k + 1))       # Lustre's transient open failures (`../README.md`)
    if rc == 0 and stage == "train":   # Train exits 0 when it trains nothing (`../slurm/stage.sh`)
        if not list((W / "PREDICTORDIR").glob(f"classifier_{item[1]}_{item[2]}_*")):
            rc = 3
    if rc == 0 and stage == "apply" and not (W / "OUTPUTIMPUTEDIR" / f"{key}.wig.gz").is_file():
        rc = 4
    dt = time.time() - t0
    with _TLOCK:
        with open(W / "timing.tsv", "a") as fh:
            fh.write(f"{stage}\t{key}\t{dt:.1f}\t{rc}\n")
    if rc == 0:
        done.write_text(f"{dt:.1f}\n")
    else:
        _log(f"{stage} {key}: exit {rc} (log {logp})")
    return rc


def stages(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="icc stages")
    ap.add_argument("--work", required=True)
    ap.add_argument("--jar", required=True)
    ap.add_argument("--java", required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--mx", default="3000M")
    ap.add_argument("--only-target", default=None)
    a = ap.parse_args(argv)
    W = Path(a.work)
    if not (W / "panel.json").is_file():
        raise SystemExit(f"{W}: no panel.json; run prepare first")
    for d in ("CONVERTEDDIR", "DISTANCEDIR", "TRAINDATADIR", "PREDICTORDIR", "OUTPUTIMPUTEDIR",
              "done", "jlogs"):
        (W / d).mkdir(parents=True, exist_ok=True)
    marks = sorted({m for _, m in read_inputinfo(W)})
    targets = read_targets(W)
    if a.only_target:
        targets = [t for t in targets if t[0] == a.only_target]
        if not targets:
            raise SystemExit(f"{a.only_target}: not in targets.tsv")
    for st in STAGES:
        items = stage_items(st, marks, targets)
        t0 = time.time()
        with ThreadPoolExecutor(max_workers=max(1, a.workers)) as ex:
            rcs = list(ex.map(lambda it: _run_item(st, it, W, a.java, a.jar, a.mx), items))
        bad = [item_key(st, it) for it, rc in zip(items, rcs) if rc]
        _log(f"{st}: {len(items) - len(bad)} of {len(items)} items in {time.time() - t0:.0f} s")
        if bad:
            _log(f"{st}: failed {bad[:10]}")
            return 1
    return 0


# ------------------------------------------------------------------------------------ collect

def collect(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="icc collect")
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only-target", default=None)
    a = ap.parse_args(argv)
    import numpy as np
    from t434 import rival_store as RS
    W, out = Path(a.work), Path(a.out)
    doc = json.loads((W / "panel.json").read_text(encoding="utf-8"))
    rb, nr, pad = int(doc["region_bins"]), int(doc["n_regions"]), int(doc["pad_bins"])
    nch = nr + int(doc["n_fit_regions"])
    targets = read_targets(W)
    if a.only_target:
        targets = [t for t in targets if t[0] == a.only_target]
    out.mkdir(parents=True, exist_ok=True)
    for t, s, m, d in targets:
        if (out / f"{t}.npz").is_file():
            continue
        with gzip.open(W / "OUTPUTIMPUTEDIR" / f"{t}.wig.gz", "rt") as fh:
            block = parse_onefile(fh, nch, rb + 2 * pad)
        mu, mu_fit = to_pred(block, nr, d, doc["ref_depth"], pad)
        RS._write_npz(out / f"{t}.npz", mu=mu, mu_fit=mu_fit, assay=np.array(m))
    if not a.only_target:
        (out / "PREDICT.json").write_text(json.dumps(
            {"method": "ChromImpute 1.0.5 (jar unchanged, every option at its default)",
             "work": str(W.resolve()), "n_targets": len(targets), "ref_depth": doc["ref_depth"],
             "rule": "max(Apply output, 0) x depth(C' of the target) / ref_depth",
             "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, indent=1) + "\n",
            encoding="utf-8")
    _log(f"collect: {len(targets)} targets in {out}")
    return 0


# ------------------------------------------------------------------------------------ run

def probe_target(W: Path) -> tuple:
    """The target whose assay has the most compendium tracks (ties: first by id)."""
    n = {}
    for _, m in read_inputinfo(W):
        n[m] = n.get(m, 0) + 1
    tg = read_targets(W)
    return sorted(tg, key=lambda t: (-n.get(t[2], 0), t[0]))[0]


def run(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="icc run")
    for k in ("--run", "--evalset", "--work", "--out", "--jar", "--java"):
        ap.add_argument(k, required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--mx", default="3000M")
    ap.add_argument("--probe", action="store_true")
    a = ap.parse_args(argv)
    W = Path(a.work)
    t0 = time.time()
    prepare(["--run", a.run, "--evalset", a.evalset, "--work", a.work,
             "--workers", str(a.workers)])
    t_prep = time.time() - t0
    common = ["--work", a.work, "--jar", a.jar, "--java", a.java, "--workers", str(a.workers),
              "--mx", a.mx]
    if a.probe:
        t = probe_target(W)
        rc = stages(common + ["--only-target", t[0]])
        if rc:
            return rc
        collect(["--work", a.work, "--out", a.out, "--only-target", t[0]])
        tg = read_targets(W)
        pj = projection(read_timing(W), len({x[2] for x in tg}), len(tg), t[0], t[2])
        pj.update({"probe_target": t[0], "probe_mark": t[2], "prepare_s": round(t_prep, 1),
                   "workers": a.workers, "mx": a.mx, "wall_s": round(time.time() - t0, 1),
                   "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
        (W / "probe.json").write_text(json.dumps(pj, indent=1) + "\n", encoding="utf-8")
        _log(f"probe: {json.dumps(pj)}")
        return 0
    rc = stages(common)
    if rc:
        return rc
    return collect(["--work", a.work, "--out", a.out])


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    cmds = {"prepare": prepare, "stages": stages, "collect": collect, "run": run,
            "project": project}
    if not argv or argv[0] not in cmds:
        print(f"usage: icc.py {{{','.join(cmds)}}} ...", file=sys.stderr)
        return 2
    return cmds[argv[0]](argv[1:])


if __name__ == "__main__":
    sys.exit(main())
