"""t406 C1: dedup-off pre-test on the sparse validation set (plan amendment "PE fold round", arm C).

Unit: the scored sparse validation targets that hold a pooled `nodedup` validation view (same
experiment and layer, arm_knob nodedup, bio_rep pooled, in_eic val). Two decodes of mu under the
fair protocol (fair_protocol.class_typical: the whole target C' is the class training-typical
setup): `on` feeds that C' (its dedup_on is the class mode, 1), `off` feeds the same C' with the one
column dedup_on set to the encoder's value of dedup "0" (cf_predict.apply_override). Inputs are
unchanged. Rule (pinned before the measurement, PASS_RULES.md "Dedup-off rule"):
  D1  paired median of r_log(mu_off, nodedup counts) - r_log(mu_on, nodedup counts), interval
      common.paired_bootstrap; r_log = Pearson of log1p
  D2  paired median of [mean mu in the nodedup view's top-1 % bins] off / on
  responsive when the D1 interval is above 0 and D2 >= 1.10; else not_responsive.

    units    (python3 stdlib)  python dedup_pretest.py units --index tracks_sparse.tsv --tables T
             --out units.tsv          -> one row per unit, sorted by track; skipped targets on stderr
    predict  (kit venv; torch) python dedup_pretest.py predict --kit K --run R --tables T
             --stats-tables S --evalset E --out O (--units U --task-id i | --track C##M## |
             --task-id i over the split's targets sorted by track) [--arms on,off] [--chroms ..]
             mu only, chr1, chr8, chr21 by default -> O/<arm>/counts/<track>.h5, O/echo/<track>.tsv,
             O/done/<track>.<arms>.json
             --full: genome-wide decode with dedup_on off, plus the control pass (ChIP-seq), in the
             fair_protocol layout O/counts, O/control, O/echo, O/done/<track>.json, so that
             `fair_protocol cov` and `score-raw` (the fair conversion and scoring) read it (chunk C2)
    metrics  (D4 env)          python -m tools.t406.dedup_pretest metrics --units U --task-id i
             --pred O --out M [--on-fp FP] [--check-on DIR] [--chroms ..] -> M/parts/<track>.json
             `on` is read from FP/counts/<track>.h5 when FP/done/<track>.json exists (the stored
             fair prediction, the same decode), else from O/on/counts.
    collect  (laptop)          python tools/t406/dedup_pretest.py collect --parts P --out D
             -> D/dedup_per_target.tsv, D/dedup_summary.tsv; last line the verdict
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

CHROMS = ("chr1", "chr8", "chr21")
ARMS = ("on", "off")
TOP_FRAC = 0.01
D2_MIN = 1.10
MIN_GROUP_CI = 5                     # reading rule (3): a smaller group gets median and n only
PER_TARGET_COLS = ("track", "cell", "assay", "assay_class", "nodedup_measurement_id",
                   "rlog_on_nodedup", "rlog_off_nodedup", "rlog_on_base", "rlog_off_base",
                   "top1_mu_ratio_off_on", "fed_dedup_on", "fed_dedup_off")
UNIT_COLS = ("task", "track", "cell", "assay", "assay_class", "measurement_id",
             "nodedup_measurement_id", "nodedup_counts", "base_counts")
SUMMARY_COLS = ("key", "median", "lo95", "hi95", "n", "n_positive")
GROUP_KINDS = ("assay", "assay_class", "cell")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def read_tsv(path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _g(v):
    if v is None:
        return "NA"
    return f"{v:.6g}" if isinstance(v, float) else str(v)


# ---------------------------------------------------------------------------- units (stdlib)
def _strip_h5(p: str) -> str:
    return p[3:] if p.startswith("h5:") else p


def match_units(index_rows, table_rows) -> tuple[list[dict], list[str]]:
    """(units sorted by track, tracks skipped). A unit is a scored validation target of the index
    whose experiment holds a pooled nodedup row of the target's layer with in_eic == val."""
    nd = {}
    for r in table_rows:
        if (r.get("arm_knob") == "nodedup" and r.get("in_eic") == "val"
                and r.get("bio_rep") == "pooled"):
            nd[(r["experiment"], r["layer"])] = r
    tab = {r["measurement_id"]: r for r in table_rows}
    units, skipped = [], []
    for r in sorted(index_rows, key=lambda r: r["track"]):
        if r.get("board") != "validation" or str(r.get("scored")) != "1":
            continue
        t = tab.get(r["measurement_id"], {})
        exp = t.get("experiment") or r["measurement_id"].split(".")[0]
        layer = t.get("layer") or r["measurement_id"].split(".")[2]
        n = nd.get((exp, layer))
        if n is None:
            skipped.append(r["track"])
            continue
        units.append({"track": r["track"], "cell": r["cell"], "assay": r["assay_name"],
                      "assay_class": r["assay_class"], "measurement_id": r["measurement_id"],
                      "nodedup_measurement_id": n["measurement_id"],
                      "nodedup_counts": _strip_h5(n["counts_path"]),
                      "base_counts": r["obs_counts"]})
    for i, u in enumerate(units):
        u["task"] = i
    return units, skipped


def cmd_units(a):
    units, skipped = match_units(read_tsv(a.index), read_tsv(Path(a.tables) / "measurements.tsv"))
    write_tsv(a.out, UNIT_COLS, units)
    print(f"units {len(units)}; skipped (no pooled nodedup validation view): "
          f"{' '.join(skipped) or 'none'}", file=sys.stderr)
    return 0


# ---------------------------------------------------------------------------- covariates
def dedup_index() -> int:
    from minicandi import contract as K
    return K.META_COLUMNS.index("dedup_on")


def arm_values(typical: list, encoder) -> dict:
    """{arm: {c_out column: value}}: `on` the fair C' (all 11 columns); `off` the same with
    dedup_on = the encoder's raw value of a row with dedup "0" (never typed by hand)."""
    i = dedup_index()
    on = {j: float(v) for j, v in enumerate(typical)}
    off = dict(on)
    off[i] = float(encoder.meta({"dedup": "0"})[i])
    return {"on": on, "off": off}


# ---------------------------------------------------------------------------- predict (kit venv)
def _resolve(a, jobs) -> dict:
    if a.units:
        track = next(u["track"] for u in read_tsv(a.units) if int(u["task"]) == a.task_id)
    elif a.track:
        track = a.track
    else:
        return sorted(jobs, key=lambda j: j["track"])[a.task_id]
    hit = [j for j in jobs if j["track"] == track]      # by track: cf_predict's lookup by target
    if not hit:                                          # id missed C25M26 (an `se` target)
        raise SystemExit(f"{track}: not among the predictor's jobs")
    return hit[0]


def cmd_predict(a):
    from tools.t406 import cf_predict as CF
    from tools.t406 import fair_protocol as FP
    CF._tools(a.kit)
    from minicandi import contract as K
    out = Path(a.out)
    chroms = None if (a.full and not a.chroms) else (a.chroms or ",".join(CHROMS)).split(",")
    cls_ = FP.fair_class(a.kit) if a.full else CF.cf_class(a.kit)
    p = cls_(a.run, a.tables, a.evalset, split="val", out=out, device="cpu", chroms=chroms, log=log)
    job = _resolve(a, p.jobs)
    tr = job["track"]
    arms = ["off"] if a.full else a.arms.split(",")
    done = out / "done" / (f"{tr}.json" if a.full else f"{tr}.{'_'.join(arms)}.json")
    if done.is_file():
        log(f"skip: {done} exists")
        return 0
    t0 = time.time()
    row = p.ds.rows[job["target"]]
    cls = row["assay_class"]
    typ, ntr = FP.class_typical(a.stats_tables, a.kit)
    vals = arm_values(typ[cls], p.ds.encoder)
    orig = [float(x) for x in p.ds.encoder.c_out(row)]
    di = dedup_index()
    log(f"{tr} ({cls}, {ntr[cls]} training rows) original C' {dict(zip(K.META_COLUMNS, orig))}")
    for x in arms:
        log(f"{tr} arm {x} C' {dict(zip(K.META_COLUMNS, (vals[x][i] for i in range(len(orig)))))}")
    echo = {}
    if a.full:
        srows = FP.read_tsv(Path(a.stats_tables) / "measurements.tsv")
        ext = {r["measurement_id"]: r for r in FP.read_tsv(Path(a.stats_tables) / "ext.tsv")}
        setup = FP.scoring_setup(srows, ext, cls)
        want_ctl = setup["route"] == "chip"
        counts, ctls = {"mu": {}, "n": {}}, {}
        for c in p.chroms:
            tc = time.time()
            n, mu, ctl, f = p.predict_fair(job, c, vals["off"], want_ctl)
            echo = echo or {"off": f}
            counts["mu"][c], counts["n"][c] = mu, n
            if want_ctl:
                ctls[c] = ctl
            log(f"{tr} {c}: {p.ds.n_bins[c]} bins in {time.time() - tc:.1f} s")
        import os
        for d, groups in (("counts", counts), ("control", {"mu": ctls} if want_ctl else None)):
            if groups is None:
                continue
            dst = out / d / f"{tr}.h5"
            tmp = dst.with_name(dst.name + ".part")
            FP._write_h5(tmp, job, groups)
            os.replace(tmp, dst)
    else:
        for c in chroms:
            tc = time.time()
            res, e = p.predict_arms(job, c, {x: vals[x] for x in arms})
            echo = echo or e
            for x, (n, mu) in res.items():
                CF.write_counts(out / x / "counts" / f"{tr}.h5", job, c, n, mu)
            log(f"{tr} {c}: {p.ds.n_bins[c]} bins, {len(arms)} arms in {time.time() - tc:.1f} s")
    ed = out / "echo"
    ed.mkdir(parents=True, exist_ok=True)
    with open(ed / f"{tr}.tsv", "w") as fh:
        fh.write("track\tassay_class\tcovariate\toriginal\t" + "\t".join(f"fed_{x}" for x in arms)
                 + "\n")
        for i, col in enumerate(K.META_COLUMNS):
            fh.write(f"{tr}\t{cls}\t{col}\t{orig[i]:g}\t"
                     + "\t".join(f"{echo[x][i]:g}" for x in arms) + "\n")
    rec = {"track": tr, "measurement_id": job["target"], "assay_class": cls, "arms": arms,
           "chroms": list(p.chroms if a.full else chroms), "seconds": time.time() - t0,
           "original": orig, "fed": {x: echo[x] for x in arms},
           "value_dedup_on": {x: vals[x][di] for x in ARMS}, "full": bool(a.full)}
    done.parent.mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps(rec) + "\n")
    log(f"{tr} done in {time.time() - t0:.0f} s")
    return 0


# ---------------------------------------------------------------------------- metrics (pure)
def kept(raw: dict, bl: dict, chroms) -> dict:
    """{chrom: array} with the blacklisted bins deleted."""
    out = {}
    for c in chroms:
        x = np.asarray(raw[c], np.float64)
        ids = bl.get(c)
        if ids is not None and len(ids):
            x = np.delete(x, ids[ids < len(x)])
        out[c] = x
    return out


def shared_bins(tracks: dict, bl: dict, chroms) -> dict:
    """{name: float64 vector}: every track blacklist-deleted, each chromosome cut to the shortest
    track, chromosomes concatenated in `chroms` order. Lengths more than 1 bin apart raise."""
    k = {n: kept(t, bl, chroms) for n, t in tracks.items()}
    out = {n: [] for n in tracks}
    for c in chroms:
        lens = [len(k[n][c]) for n in tracks]
        if max(lens) - min(lens) > 1:
            raise ValueError(f"{c}: bin counts {dict(zip(tracks, lens))}: different grids")
        for n in tracks:
            out[n].append(k[n][c][:min(lens)])
    return {n: np.concatenate(v) for n, v in out.items()}


def top_ratio(off, on, ref, frac=TOP_FRAC) -> float:
    """mean(off) / mean(on) over the top `frac` bins of `ref` (k = ceil(frac x n) bins)."""
    ref = np.asarray(ref, np.float64)
    k = max(1, int(math.ceil(frac * ref.shape[0])))
    idx = np.argpartition(-ref, k - 1)[:k]
    den = float(np.mean(np.asarray(on, np.float64)[idx]))
    return float(np.mean(np.asarray(off, np.float64)[idx])) / den if den > 0 else float("nan")


def target_metrics(on, off, nd, base) -> dict:
    from tools.t406 import common as CM
    return {"rlog_on_nodedup": CM.pearson_log1p(on, nd), "rlog_off_nodedup": CM.pearson_log1p(off, nd),
            "rlog_on_base": CM.pearson_log1p(on, base), "rlog_off_base": CM.pearson_log1p(off, base),
            "top1_mu_ratio_off_on": top_ratio(off, on, nd), "n_bins": int(np.asarray(nd).shape[0]),
            "mean_mu_ratio_off_on": float(np.mean(off) / np.mean(on))}


def cmd_metrics(a):
    from tools.t406 import common as CM
    u = next(r for r in read_tsv(a.units) if int(r["task"]) == a.task_id)
    tr, chroms = u["track"], a.chroms.split(",")
    pred = Path(a.pred)
    fp_done = Path(a.on_fp) / "done" / f"{tr}.json" if a.on_fp else None
    on_src = (Path(a.on_fp) / "counts" / f"{tr}.h5" if fp_done and fp_done.is_file()
              else pred / "on" / "counts" / f"{tr}.h5")
    t = {"on": CM.load_counts(str(on_src), "mu", chroms),
         "off": CM.load_counts(str(pred / "off" / "counts" / f"{tr}.h5"), "mu", chroms),
         "nd": CM.load_counts(u["nodedup_counts"], "mu", chroms),
         "base": CM.load_counts(u["base_counts"], "mu", chroms)}
    v = shared_bins(t, CM.blacklist(), chroms)
    m = target_metrics(v["on"], v["off"], v["nd"], v["base"])
    done = sorted(glob.glob(str(pred / "done" / f"{tr}.*.json")))
    rec = json.loads(Path(done[0]).read_text()) if done else {}
    fed = rec.get("value_dedup_on", {})
    part = {k: u[k] for k in ("track", "cell", "assay", "assay_class", "nodedup_measurement_id")}
    part.update(m, fed_dedup_on=fed.get("on"), fed_dedup_off=fed.get("off"), on_source=str(on_src))
    if a.check_on:                                # smoke: re-predicted `on` vs the stored decode
        ref = CM.load_counts(str(Path(a.check_on) / f"{tr}.h5"), "mu", chroms)
        mine = CM.load_counts(str(pred / "on" / "counts" / f"{tr}.h5"), "mu", chroms)
        part["on_repro_max_abs"] = max(float(np.max(np.abs(ref[c] - mine[c]))) for c in chroms)
        part["on_repro_r"] = CM.pearson(CM.flat(ref, chroms), CM.flat(mine, chroms))
    log(json.dumps(part))
    out = Path(a.out) / "parts"
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / f"{tr}.json.tmp"
    tmp.write_text(json.dumps(part, indent=1))
    tmp.replace(out / f"{tr}.json")
    return 0


# ---------------------------------------------------------------------------- collect (pure)
def stat_row(key, vals, center=0.0) -> dict:
    """median, and the paired-bootstrap interval when n >= MIN_GROUP_CI; n_positive counts values
    above `center` (0 for a difference, 1 for a ratio)."""
    from tools.t406 import common as CM
    v = np.asarray([x for x in vals if x is not None and not np.isnan(x)], np.float64)
    r = {"key": key, "n": int(v.shape[0]), "n_positive": int(np.sum(v > center))}
    if v.shape[0] == 0:
        return {**r, "median": float("nan"), "lo95": None, "hi95": None}
    if v.shape[0] < MIN_GROUP_CI:
        return {**r, "median": float(np.median(v)), "lo95": None, "hi95": None}
    med, lo, hi = CM.paired_bootstrap(v)
    return {**r, "median": med, "lo95": lo, "hi95": hi}


def verdict(d1: dict, d2: dict) -> str:
    ok1 = d1.get("lo95") is not None and d1["lo95"] > 0
    ok2 = d2["median"] >= D2_MIN
    return "responsive" if ok1 and ok2 else "not_responsive"


def summarize(rows) -> list[dict]:
    def d1(r):
        return float(r["rlog_off_nodedup"]) - float(r["rlog_on_nodedup"])

    def d1b(r):
        return float(r["rlog_off_base"]) - float(r["rlog_on_base"])

    def d2(r):
        return float(r["top1_mu_ratio_off_on"])

    s1, s2 = stat_row("D1", [d1(r) for r in rows]), stat_row("D2", [d2(r) for r in rows], 1.0)
    out = [{"key": "n_targets", "median": None, "n": len(rows)}, s1, s2,
           stat_row("D1_base", [d1b(r) for r in rows]),
           {"key": "verdict_dedup", "median": verdict(s1, s2), "n": len(rows)}]
    for kind in GROUP_KINDS:
        for g in sorted({r[kind] for r in rows}):
            sub = [r for r in rows if r[kind] == g]
            out.append(stat_row(f"D1:{kind}:{g}", [d1(r) for r in sub]))
            out.append(stat_row(f"D2:{kind}:{g}", [d2(r) for r in sub], 1.0))
    return out


def cmd_collect(a):
    rows = [json.loads(f.read_text()) for f in sorted(Path(a.parts).glob("*.json"))]
    rows.sort(key=lambda r: r["track"])
    out = Path(a.out)
    with open(out / "dedup_per_target.tsv", "w") as fh:
        fh.write("\t".join(PER_TARGET_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(_g(r.get(c)) for c in PER_TARGET_COLS) + "\n")
    summ = summarize(rows)
    with open(out / "dedup_summary.tsv", "w") as fh:
        fh.write("\t".join(SUMMARY_COLS) + "\n")
        for r in summ:
            fh.write("\t".join(_g(r.get(c)) if r.get(c) is not None else "" for c in SUMMARY_COLS)
                     + "\n")
    if len(rows) < a.expected:
        print(f"INCOMPLETE {len(rows)} of {a.expected} targets")
        return 1
    s = {r["key"]: r for r in summ}
    print(f"VERDICT {s['verdict_dedup']['median']}: D1 {s['D1']['median']:+.4f} "
          f"[{s['D1']['lo95']:+.4f}, {s['D1']['hi95']:+.4f}], D2 {s['D2']['median']:.4f} "
          f"[{s['D2']['lo95']:.4f}, {s['D2']['hi95']:.4f}] (n {len(rows)})")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("units")
    for k in ("index", "tables", "out"):
        p.add_argument(f"--{k}", required=True)
    p.set_defaults(fn=cmd_units)
    p = sp.add_parser("predict")
    for k in ("kit", "run", "tables", "stats_tables", "evalset", "out"):
        p.add_argument(f"--{k.replace('_', '-')}", dest=k, required=True)
    p.add_argument("--units")
    p.add_argument("--track")
    p.add_argument("--task-id", type=int, default=0)
    p.add_argument("--arms", default="on,off")
    p.add_argument("--chroms", default=None, help=f"default {','.join(CHROMS)}; all with --full")
    p.add_argument("--full", action="store_true")
    p.set_defaults(fn=cmd_predict)
    p = sp.add_parser("metrics")
    for k in ("units", "pred", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--on-fp")
    p.add_argument("--check-on")
    p.add_argument("--chroms", default=",".join(CHROMS))
    p.set_defaults(fn=cmd_metrics)
    p = sp.add_parser("collect")
    p.add_argument("--parts", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--expected", type=int, default=42)
    p.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    if a.cmd == "predict":
        sys.path.insert(0, str(Path(a.kit) / "tools"))
    elif a.cmd != "units":
        t = Path(__file__).resolve().parents[1]
        if str(t) not in sys.path:
            sys.path.append(str(t))
    return a.fn(a)


if __name__ == "__main__":
    if __package__ in (None, ""):                 # run as a script: make `tools.t406` importable
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    sys.exit(main())
