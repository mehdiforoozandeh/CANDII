"""t434 C16: late fusion on the cores (fork 8 default; plan C16, open task t432).

The model's core is blended, after prediction, with a ridge regression on the same assay in
neighbor cell types (tools/t409/late.py predict -> tools/t406/xcell_regress.py, ontology pool):

    v = expm1(w log1p(v_model) + (1 - w) log1p(s v_ridge))    w = 0.25 (PI 2026-12-19)

The ridge's core is mean-matched to the model's core before the blend: s = sum(v_model) /
sum(v_ridge) over the scored chromosomes, both sums taken over the clipped cores max(v, 0). The
ridge regression predicts a smaller total than the model, so without s the blend lowers the whole
track. One blend form serves every target (PI 2026-12-19; `mean_match_scale` below, ported from the
blend-fix lead's board `cruxvault/results/t434/leads/xcell-blendfix/gwboard.py`).

    python -m tools.t434.fusion targets --split blind [--truth-depth TSV] --out targets_blind.tsv
        The blind targets file from recipe.load_blind_rows (the fairness loader: recorded metadata
        columns of blindtruth/truth_depth.tsv only): track, measurement_id = "blind:<track>"
        (7 of the 51 blind experiments have rows in tables eic_v1_3, all in_eic blind, layer
        testbed; the ridge never needs the target's row), cell, assay, assay_class, experiment,
        d_xcor_encode. Validation targets: cruxvault/results/t434/arms/default/targets.tsv.
    python -m tools.t434.fusion ridge --targets T --task-id i --tables M --average H5 \
        --ontology O --chroms chr1,chr8,chr21|all --out RIDGE
        One target: kept inputs = every training track of the target's cell that is an Average
        member (the target's assay and experiment left out); RIDGE/inputs/<track>/ holds the
        xcell_regress assignment and index of that one target; RIDGE/pred/full/counts/<track>.h5
        is the ridge's count prediction at COMMON_DEPTH reads. A target the regression cannot
        fit (no training cell with its assay and a kept assay) gets RIDGE/rows/fail_<track>.txt;
        its blend is the model core unchanged (no fusion), recorded in the file's `fusion` attr.
    python -m tools.t434.fusion blend --store STORE --run RUN --split S --chroms C \
        --weight 0.25 --out STORE2 [--targets T --task-id i --ridge RIDGE --look ID]
        [--no-mean-match]
        For each source of STORE/RUN (seed<k>, ens_<rule>) and each target with a finished core:
        STORE2/RUN/<source>/S/<track>.h5 (I2 layout) with v blended, n and ctl_v copied, the
        core's attributes kept plus `fusion` (JSON). v_ridge = mu_ridge G_BP / (COMMON_DEPTH d):
        the ridge's counts at COMMON_DEPTH reads converted to a core (I1: mu0 = v T d / G_BP)
        with T = COMMON_DEPTH and the target's d (extsize for ChIP-seq, ACC_D for DNase-seq and
        ATAC-seq). The mean-match factor s is taken over every chromosome of --chroms, so a
        resumed blend writes the same values as a blend that runs once. Weight 1 copies the input
        file bit for bit. RIDGE defaults to STORE2/_ridge/RUN/S.
    python -m tools.t434.fusion collect --grid G --default-grid D --root R
        (laptop) fork 8: the default recipe on the fused cores (late fusion, the PI's default)
        against the same recipe on the unfused cores (no fusion, the arm), I7 via
        tools.t434.arms.compare; R/fork8/{pt_fork8_late.tsv, pt_fork8_no_fusion.tsv, ARM.tsv,
        FORK8.md, seed_noise.tsv}.

Fairness. The ridge reads training rows only (xcell_regress.Store refuses any other row), so no
validation or blind track of the target is read; the kept inputs are training rows of the
target's cell; the fit cells are training cells. The target row itself is never opened. A blind
split needs --look ID (tools.t434.core.check_look) for the blend.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

WEIGHT = 0.25                      # model share of the blend (PI 2026-12-19; was 0.625)
POOL = "ontology"
G_BP = 2.7e9                       # I1


def log(msg):
    print(f"[t434.fusion {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    tmp.replace(path)


def chrom_list(s: str) -> list[str]:
    if s == "all":
        return [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    return [c for c in s.split(",") if c]


def target_d(row: dict) -> float:
    """The target's d of the core conversion: ACC_D for DNase-seq and ATAC-seq, else its extsize
    (validation) or d_xcor_encode (blind)."""
    from tools.t434 import recipe as R
    if R.route_of(row["assay_class"]) != "chip":
        return float(R.ACC_D)
    for k in ("extsize", "d_xcor_encode"):
        if str(row.get(k, "")).strip() not in ("", "NA", "nan"):
            return float(row[k])
    raise SystemExit(f"{row['track']}: no extsize or d_xcor_encode for a ChIP-seq target")


# ---------------------------------------------------------------------------- ridge
def kept_inputs(meas: dict, average_h5, target: dict) -> list[str]:
    """Training rows of the target's cell that are Average members, in Average-group order; the
    target's assay and the target's experiment are left out."""
    import h5py
    cell, assay = target["cell"], target["assay"]
    exp = target.get("experiment") or target["measurement_id"].split(".")[0]
    out = []
    with h5py.File(average_h5, "r") as f:
        for a in sorted(f.keys()):
            if a == assay:
                continue
            ids = [x.decode() if isinstance(x, bytes) else str(x)
                   for x in f[a].attrs.get("measurement_ids", [])]
            for m in ids:
                r = meas.get(m)
                if (r is not None and r["cell"] == cell and r["in_eic"] == "train"
                        and m.split(".")[0] != exp):
                    out.append(m)
    return out


def target_of(t: dict, meas: dict, tables) -> dict:
    """{track, cell, assay, measurement_id, experiment} of one targets-file row. A validation row
    names its measurement_id in the tables. A blind row (`fusion targets --split blind`) carries
    cell, assay and experiment from the recorded metadata; its measurement_id ("blind:<target>")
    is in no table. A target that is a training row is refused."""
    mid = t["measurement_id"]
    m = meas.get(mid)
    if m is not None:
        if m["in_eic"] == "train":
            raise SystemExit(f"{t['track']}: target {mid} is a training row")
        for k in ("cell", "assay"):
            if t.get(k) and t[k] != m[k]:
                raise SystemExit(f"{t['track']}: targets {k} {t[k]!r} != tables {m[k]!r}")
        return {"track": t["track"], "cell": m["cell"], "assay": m["assay"], "measurement_id": mid,
                "experiment": m.get("experiment") or mid.split(".")[0]}
    if not (t.get("cell") and t.get("assay") and t.get("experiment")):
        raise SystemExit(f"{t['track']}: {mid} is not in {tables}, and the row has no "
                         "cell, assay and experiment")
    return {"track": t["track"], "cell": t["cell"], "assay": t["assay"], "measurement_id": mid,
            "experiment": t["experiment"]}


TARGET_COLS = ("track", "measurement_id", "cell", "assay", "assay_class", "experiment",
               "d_xcor_encode")


def cmd_targets(a) -> int:
    """targets_blind.tsv from the fairness loader (recipe.load_blind_rows: recorded metadata
    columns only). cell = the EIC track's cell prefix (C05 of C05M17)."""
    from tools.t434 import recipe as R
    if a.split != "blind":
        raise SystemExit("--split blind only; the validation targets are ../default/targets.tsv")
    rows = R.load_blind_rows(a.truth_depth)
    out = []
    for t in sorted(rows):
        r = rows[t]
        cell = t.split("M")[0]
        if not (cell.startswith("C") and cell[1:].isdigit()):
            raise SystemExit(f"{t}: not an EIC track id C<nn>M<nn>")
        out.append({"track": t, "measurement_id": f"blind:{t}", "cell": cell, "assay": r["assay"],
                    "assay_class": r["assay_class"], "experiment": r["experiment"],
                    "d_xcor_encode": r["d_xcor_encode"]})
    write_tsv(a.out, list(TARGET_COLS), out)
    log(f"wrote {a.out}: {len(out)} blind targets")
    return 0


def cmd_ridge(a) -> int:
    from tools.t406 import xcell_regress as XR
    from tools.t409 import late as LT
    targets = read_tsv(a.targets)
    if a.task_id >= len(targets):
        log(f"task {a.task_id}: only {len(targets)} targets; nothing to do")
        return 0
    t = targets[a.task_id]
    track = t["track"]
    out = Path(a.out)
    full = out / "pred" / "full" / "counts" / f"{track}.h5"
    rows = out / "rows" / f"fit_{track}.tsv"
    fail = out / "rows" / f"fail_{track}.txt"
    if (full.is_file() and rows.is_file()) or fail.is_file():
        log(f"skip: {track} ridge exists")
        return 0
    meas = {r["measurement_id"]: r for r in XR.read_tsv(a.tables)}
    tgt = target_of(t, meas, a.tables)
    m = {"cell": tgt["cell"], "assay": tgt["assay"]}
    kept = kept_inputs(meas, a.average, tgt)
    if not kept:
        fail.parent.mkdir(parents=True, exist_ok=True)
        fail.write_text(f"{track}: the target's cell has no training track in the Average\n")
        log(f"{track}: no kept input; no fusion")
        return 0
    inp = out / "inputs" / track
    write_tsv(inp / "assignment.tsv", ["track", "measurement_id", "kept_inputs"],
              [{"track": track, "measurement_id": t["measurement_id"], "kept_inputs": ",".join(kept)}])
    # xcell_regress's index format; depth_reads = COMMON_DEPTH so the prediction is at that depth
    write_tsv(inp / "index.tsv", ["board", "track", "cell", "assay_name", "measurement_id",
                                  "depth_reads"],
              [{"board": "validation", "track": track, "cell": m["cell"], "assay_name": m["assay"],
                "measurement_id": t["measurement_id"], "depth_reads": repr(XR.COMMON_DEPTH)}])
    argv = ["predict", "--pool", a.pool, "--task", "0", "--assignment", str(inp / "assignment.tsv"),
            "--index", str(inp / "index.tsv"), "--tables", a.tables, "--average", a.average,
            "--out", str(out), "--chroms", *chrom_list(a.chroms)]
    if a.pool == "ontology":
        argv[3:3] = ["--ontology", a.ontology]
    if a.n_sample:
        argv += ["--n-sample", str(a.n_sample)]
    log(f"{track} ({m['cell']}, {m['assay']}): {len(kept)} kept inputs; late.py {' '.join(argv[:4])}")
    try:
        LT.main(argv)
    except SystemExit as e:
        msg = str(e.code) if not isinstance(e.code, int) else ""
        if "no training cell has" in msg:
            fail.parent.mkdir(parents=True, exist_ok=True)
            fail.write_text(msg + "\n")
            log(f"{track}: {msg}; no fusion")
            return 0
        raise
    for other in ("same_cell", "same_cell_average"):      # only `full` is blended
        (out / "pred" / other / "counts" / f"{track}.h5").unlink(missing_ok=True)
    return 0


# ---------------------------------------------------------------------------- blend
def blend_v(v_model, v_ridge, w: float):
    import numpy as np
    x = np.asarray(v_model, np.float64)
    y = np.asarray(v_ridge, np.float64)
    if x.shape != y.shape:
        raise SystemExit(f"blend: {x.shape} and {y.shape} bins")
    z = w * np.log1p(np.maximum(x, 0)) + (1 - w) * np.log1p(np.maximum(y, 0))
    return np.expm1(z).astype(np.float32)


def pos_sum(x) -> float:
    """Sum of max(x, 0) in float64: the mass a core carries over one chromosome."""
    import numpy as np
    return float(np.maximum(np.asarray(x, np.float64), 0.0).sum(dtype=np.float64))


def mean_match_scale(sum_model: float, sum_ridge: float) -> float:
    """sum(model core) / sum(ridge core) over the scored chromosomes.

    Multiplying the ridge core by this puts the two cores on one mean before the blend, so the
    blend moves the shape of the track and not its level."""
    if not (sum_ridge > 0.0):
        raise SystemExit(f"mean match: the ridge core sums to {sum_ridge!r} over the scored "
                         "chromosomes; it carries no mass to match")
    if not (sum_model > 0.0):
        raise SystemExit(f"mean match: the model core sums to {sum_model!r} over the scored "
                         "chromosomes")
    return sum_model / sum_ridge


def ridge_core(ridge_h5, chrom: str, d: float, n_bins: int):
    """The ridge's counts at COMMON_DEPTH as a core on the model's grid (cut or zero-padded)."""
    import h5py
    import numpy as np
    from tools.t406 import xcell_regress as XR
    with h5py.File(ridge_h5, "r") as f:
        mu = f["mu"][chrom][:].astype(np.float64)
    y = np.zeros(n_bins, np.float64)
    k = min(n_bins, mu.shape[0])
    y[:k] = mu[:k]
    if abs(mu.shape[0] - n_bins) > 1:
        raise SystemExit(f"{ridge_h5} {chrom}: {mu.shape[0]} bins vs the core's {n_bins}")
    return y * G_BP / (XR.COMMON_DEPTH * d)


def sources(store, run, split) -> list[str]:
    base = Path(store) / run
    return sorted(p.name for p in base.iterdir()
                  if p.is_dir() and (p / split).is_dir()
                  and (p.name.startswith("ens_") or p.name.startswith("seed")))


def cmd_blend(a) -> int:
    import h5py
    from tools.t434 import core as CO
    if not 0.0 <= a.weight <= 1.0:
        raise SystemExit(f"--weight {a.weight}: want 0..1")
    if a.split == "blind":
        CO.check_look(a.look)
    chroms = chrom_list(a.chroms)
    ridge = Path(a.ridge or Path(a.out) / "_ridge" / a.run / a.split)
    rows = {r["track"]: r for r in read_tsv(a.targets)} if a.targets else {}
    only = None
    if a.task_id is not None:
        tl = read_tsv(a.targets)
        if a.task_id >= len(tl):
            log(f"task {a.task_id}: only {len(tl)} targets; nothing to do")
            return 0
        only = tl[a.task_id]["track"]
    n_done = 0
    for src in sources(a.store, a.run, a.split):
        sdir = Path(a.store) / a.run / src / a.split
        tracks = sorted(p.name[:-len(".h5.done")] for p in sdir.glob("*.h5.done"))
        for track in tracks:
            if only is not None and track != only:
                continue
            src_h5 = sdir / f"{track}.h5"
            dst = Path(a.out) / a.run / src / a.split / f"{track}.h5"
            dst.parent.mkdir(parents=True, exist_ok=True)
            if a.weight == 1.0:                               # no ridge term: the input, as is
                shutil.copyfile(src_h5, dst)
                shutil.copyfile(str(src_h5) + ".done", str(dst) + ".done")
                n_done += 1
                continue
            if track not in rows:
                raise SystemExit(f"{track}: not in --targets (its d is needed)")
            have_src = set(CO.done_chroms(src_h5) or [])
            miss = [c for c in chroms if c not in have_src]
            if miss:
                raise SystemExit(f"{src_h5}: chromosomes {miss} are not finished")
            todo = [c for c in chroms if c not in set(CO.file_chroms(dst))]
            if not todo:
                if CO.done_chroms(dst) is None:
                    CO._mark_done(dst, CO.file_chroms(dst))
                continue
            rh5 = ridge / "pred" / "full" / "counts" / f"{track}.h5"
            failed = ridge / "rows" / f"fail_{track}.txt"
            d = target_d(rows[track])
            if rh5.is_file():
                info = {"mode": "late", "weight": a.weight, "pool": POOL, "d": d,
                        "ridge": str(rh5), "v_ridge": "mu_ridge * G_BP / (COMMON_DEPTH * d)"}
            elif failed.is_file():
                info = {"mode": "none", "weight": 1.0, "reason": failed.read_text().strip()}
            else:
                raise SystemExit(f"{track}: no ridge prediction {rh5} and no fail record")
            with h5py.File(src_h5, "r") as f:
                scale = 1.0
                if info["mode"] == "late" and a.mean_match:
                    # Over every chromosome of --chroms, not only `todo`, so a resumed blend and a
                    # blend that runs once write the same values.
                    sm = sr = 0.0
                    for c in chroms:
                        v = f["v"][c][:]
                        sm += pos_sum(v)
                        sr += pos_sum(ridge_core(rh5, c, d, v.shape[0]))
                    scale = mean_match_scale(sm, sr)
                    info.update(mean_match=True, ridge_scale=scale, sum_model=sm, sum_ridge=sr,
                                mean_match_chroms=list(chroms))
                elif info["mode"] == "late":
                    info["mean_match"] = False
                attrs = {k: f.attrs[k] for k in f.attrs if k != "chroms"}
                attrs["fusion"] = json.dumps(info)
                Path(str(dst) + ".done").unlink(missing_ok=True)
                for c in todo:
                    v = f["v"][c][:]
                    arrays = {"v": (blend_v(v, ridge_core(rh5, c, d, v.shape[0]) * scale, a.weight)
                                    if info["mode"] == "late" else v),
                              "n": f["n"][c][:]}
                    if "ctl_v" in f:
                        arrays["ctl_v"] = f["ctl_v"][c][:]
                    CO.write_chrom(dst, attrs, c, arrays)
            CO._mark_done(dst, CO.file_chroms(dst))
            n_done += 1
            log(f"{src}/{track}: {info['mode']} w {info['weight']} "
                f"ridge scale {info.get('ridge_scale', 1.0):.4f} on {todo}")
    if only is not None and n_done == 0:
        raise SystemExit(f"{only}: no finished core in {a.store}/{a.run}/*/{a.split}")
    log(f"blended {n_done} files -> {a.out}/{a.run}")
    return 0


# ---------------------------------------------------------------------------- collect (laptop)
ARM_TEXT = (f"late fusion: ridge of neighbor cell types blended at w = {WEIGHT} (default)",
            "no fusion (the model core alone)")


def tables_of(grid_dir, source):
    from tools.t434 import arms as AR
    tabs, _ = AR.arm_tables(AR.load_grid(grid_dir), source)
    return tabs["default"]


def cmd_collect(a) -> int:
    from tools.t434 import arms as AR
    root = Path(a.root)
    out = root / "fork8"
    gf, g0 = AR.load_grid(a.grid), AR.load_grid(a.default_grid)
    late = AR.arm_tables(gf, "ens")[0]["default"]
    nofu = AR.arm_tables(g0, "ens")[0]["default"]
    AR.write_tsv(out / "pt_fork8_late.tsv", AR.PT_COLS, late)
    AR.write_tsv(out / "pt_fork8_no_fusion.tsv", AR.PT_COLS, nofu)
    rows, verdict = AR.compare(late, nofu, "8", "no_fusion", n_boot=a.n_boot)
    AR.write_tsv(out / "ARM.tsv", AR.ARM_COLS, rows)
    seeds = sorted({r["source"] for r in gf if r["source"].startswith("seed")}
                   & {r["source"] for r in g0 if r["source"].startswith("seed")})
    noise = []
    for s in seeds:
        fl = AR.floored_mean(r["r2_raw"] for r in AR.arm_tables(gf, s)[0]["default"])
        f0 = AR.floored_mean(r["r2_raw"] for r in AR.arm_tables(g0, s)[0]["default"])
        noise.append({"seed": s, "late": fl, "no_fusion": f0, "delta_no_fusion_minus_late": f0 - fl})
    AR.write_tsv(out / "seed_noise.tsv", ("seed", "late", "no_fusion", "delta_no_fusion_minus_late"),
                 noise)
    fails = sorted(p.name[5:-4] for p in Path(a.grid).parent.glob("fails/fail_*.txt"))
    (out / "FORK8.md").write_text(fork8_md(rows, verdict, noise, len(late), fails))
    print(f"fork 8: {AR.decision_text(verdict)}")
    return 0


def fork8_md(rows, verdict, noise, n_all, fails) -> str:
    from tools.t434 import arms as AR
    by = {(r["arm"], r["metric"]): r for r in rows}
    n = AR._n
    L = [f"# Fork 8: {ARM_TEXT[0]} against {ARM_TEXT[1]}", "",
         "Written by `tools.t434.fusion collect` (C16). Set: "
         f"{rows[0]['n_targets']} validation targets (of {n_all} with a core), chr1, chr8, chr21, "
         "train-only twin `base_mm_nd_trainonly`, 3-seed arithmetic ensemble core. Both sides use "
         "the default recipe (mixed control, ceiling and rho fitted leaving the target's cell type "
         "out); each side's ceiling and rho are fitted on its own renderings. Intervals: 95 % "
         "bootstrap over cell types (10,000 draws). Rule: `R/arms/RULES.md` (I7); the default is "
         "late fusion (PI fork 8), the arm is no fusion.", "",
         f"**Verdict: {verdict} ({AR.decision_text(verdict)}).**", "",
         "| metric | late fusion (default) | no fusion (arm) | arm - default [95 % CI] |",
         "|---|---|---|---|"]
    for m in AR.METRICS:
        dr, ar = by[("default", m)], by[("no_fusion", m)]
        L.append(f"| {m} | {n(dr['value'])} [{n(dr['lo'])}, {n(dr['hi'])}] | {n(ar['value'])} "
                 f"[{n(ar['lo'])}, {n(ar['hi'])}] | {n(ar['delta_vs_default'])} "
                 f"[{n(ar['delta_lo'])}, {n(ar['delta_hi'])}] |")
    L.append("")
    if noise:
        dv = [x["delta_no_fusion_minus_late"] for x in noise]
        sdv = AR.sd(dv)
        dp = float(by[("no_fusion", AR.PRIMARY)]["delta_vs_default"])
        beyond = (not math.isnan(sdv)) and abs(dp) > 2 * sdv
        L.append(f"Seed noise: the per-seed delta (no fusion - late fusion) of {AR.PRIMARY} "
                 f"({', '.join(x['seed'] for x in noise)}, each with its own LOCO fits) is "
                 f"{', '.join(n(x) for x in dv)}; SD {n(sdv)}. The ensemble delta {n(dp)} is "
                 f"{'above' if beyond else 'within'} 2 x that SD. Late fusion's per-seed "
                 f"{AR.PRIMARY} is {', '.join(n(x['late']) for x in noise)} (SD "
                 f"{n(AR.sd([x['late'] for x in noise]))}).")
    L += ["", f"Fusion: v = expm1({WEIGHT} log1p(v_model) + {1 - WEIGHT:g} log1p(s v_ridge)), s the "
          "mean-match factor sum(v_model) / sum(v_ridge) over the scored chromosomes; v_ridge is the "
          "ridge of `tools/t409/late.py predict` (ontology pool, 5 nearest cells, kept inputs = "
          "every training track of the target's cell in the Average), fitted on training cells "
          "only, converted to a core with T = 1e7 reads and the target's d. "
          + (f"No ridge for {', '.join(fails)} (the regression cannot fit them); their fused "
             "core is the model core." if fails else "Every target has a ridge."),
          "", "PI fork: a verdict of `replace` would overturn the PI's fork 8 default; it is "
          "reported to the PI and changes no recipe until the PI rules (RULES.md, PI forks).",
          "", AR.look_line(), ""]
    return "\n".join(L)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="tools.t434.fusion", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("targets")
    p.add_argument("--split", required=True)
    p.add_argument("--truth-depth", default=str(ROOT / "cruxvault/results/t406/blindtruth/truth_depth.tsv"))
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_targets)
    p = sp.add_parser("ridge")
    p.add_argument("--targets", required=True)
    p.add_argument("--task-id", type=int, required=True)
    p.add_argument("--tables", required=True, help="measurements.tsv")
    p.add_argument("--average", required=True)
    p.add_argument("--ontology", default=str(ROOT / "cruxvault/results/t409/ontology.tsv"))
    p.add_argument("--pool", choices=["ontology", "empirical"], default=POOL)
    p.add_argument("--chroms", default="chr1,chr8,chr21")
    p.add_argument("--n-sample", type=int, default=0)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_ridge)
    p = sp.add_parser("blend")
    p.add_argument("--store", required=True)
    p.add_argument("--run", required=True)
    p.add_argument("--split", required=True, choices=["val", "blind"])
    p.add_argument("--chroms", required=True)
    p.add_argument("--weight", type=float, default=WEIGHT)
    p.add_argument("--no-mean-match", dest="mean_match", action="store_false",
                   help="blend the ridge core as it is, without the mean match (the form before "
                        "the PI's ruling of 2026-12-19)")
    p.add_argument("--out", required=True)
    p.add_argument("--targets", default="")
    p.add_argument("--task-id", type=int)
    p.add_argument("--ridge", default="")
    p.add_argument("--look", default="")
    p.set_defaults(fn=cmd_blend)
    p = sp.add_parser("collect")
    p.add_argument("--grid", required=True)
    p.add_argument("--default-grid", required=True)
    p.add_argument("--root", required=True)
    p.add_argument("--n-boot", type=int, default=10_000)
    p.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    if a.cmd == "blend" and a.weight != 1.0 and not a.targets:
        raise SystemExit("blend: --targets is needed (the target's d) unless --weight 1")
    if a.cmd == "blend" and a.task_id is not None and not a.targets:
        raise SystemExit("blend: --task-id needs --targets")
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
