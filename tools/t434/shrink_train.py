"""t434 lead shrink-train: fit the recipe's shrinkage factor (rho per mark group) on TRAINING
libraries, so that no validation or target experiment enters it (PI order 2026-12-18).

The recipe's rule (tools/t406/recipe.py fit_rho): rho of a mark group = mean over the group's fit
libraries of max(r, 0), r = Pearson correlation between the uncapped rendered signal track and the
observed signal track on the scorer's bins. Here the fit libraries are training libraries, each
hidden and imputed from the other training assays of its cell type.

    python shrink_train.py core --kit K --run RUN_DIR --tables T --libs fold0.tsv --task i [--per n]
        --inputs-tables T_FOLD --chroms chr1,chr8,chr21 --out STORE
        Library i of `libs` (columns target, assay, cell): the core (v, n, ctl_v; tools/t434/core.py
        layout) of the model in RUN_DIR with the library hidden. Inputs: the base views (the
        evaluation set's rule) of the other training assays of the cell under --inputs-tables,
        so the training-only model and the fold model read the same inputs. The request is the
        one of tools.t434.core.request_values (the library's own depth, run type, read length and
        deduplication; class-typical otherwise). STORE/<run>/seed<k>/train/<eic track>.h5.
    python shrink_train.py grid --core H5 --tables T --avg-ctl H5 --truth-root DIR --cache DIR
        --chroms chr1,chr8,chr21 --out DIR [--split train|val]
        One library: its official signal track (bigWig of its eic_track, binned and blacklist-
        deleted as the frozen scorer does) against the core rendered at the library's recorded
        processing (tools.t434.recipe.render, mixed control), uncapped and at every ceiling.
        Writes DIR/grid_<track>.tsv in the columns of tools.t434.recipe GRID_COLS.
    python shrink_train.py share --core H5 --ridge RIDGE_DIR --tables T --avg-ctl H5 --cache DIR
        --shares 0,0.125,... --rhos 1,0.6,0.3 --out DIR
        One library: its core blended with its ridge prediction (tools.t434.fusion blend_v) at
        each model share, rendered as `grid` (uncapped), shrunk toward the render's mean at each
        factor, and scored with the frozen scorer's measures (eic_score.score_reference) against
        the cached official track. Writes DIR/share_<track>.tsv (one row per share and factor).
    python shrink_train.py fit --grid DIR --out fit.json [--n-boot 10000]      (laptop, stdlib+numpy)
        rho per mark group by the recipe's rule, with the standard error and a 95% bootstrap
        interval over libraries, and the ceiling per assay by the recipe's rule.
    python shrink_train.py fits-json --rho fit.json|none --cells loco_late.json --out arm.json
        A `recipe materialize --loco-fits` file that gives every cell type the same rho (no
        validation data in it); `none` writes rho = 1 (no shrinkage).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np


def log(msg):
    print(f"[shrink_train {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------------------- core
def eval_base(ds) -> dict:
    """(cell, assay) -> the base view of each training track by the evaluation set's rule (the
    `base` view first, then the dataset's base rank); as calib_head.Frozen.eval_base."""
    from minicandi.dataset import view_of, _base_rank
    out = {}
    for k, v in ds.train_tracks.items():
        v = [m for m in v if m not in ds.defective]
        v = [m for m in v if view_of(ds.rows[m])[0] == "base"]
        if v:
            out[k] = min(v, key=lambda m: _base_rank(ds.rows[m]))
    return out


def cmd_core(a) -> int:
    kit = Path(a.kit)
    for p in (kit / "src", kit / "tools", kit):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))
    import torch
    from minicandi import contract as K
    from minicandi.dataset import OnionDataset
    from minicandi.registry import load_run
    from onion_eval import score as S
    from onion_eval import signal_from_counts as SIG
    from tools.t434 import core as CO
    torch.set_num_threads(int(a.threads))
    libs = read_tsv(a.libs)
    mine = libs[a.task * a.per:(a.task + 1) * a.per]
    if not mine:
        log(f"task {a.task}: no library")
        return 0
    run, seed = CO.run_seed(a.run)
    model, config = load_run(a.run, map_location="cpu")
    cfg = dict(config or {})
    cfg.pop("chroms", None)
    cfg["allow_blind"] = False
    cfg.setdefault("batch_size", 8)
    ds = OnionDataset(a.tables, "val", cfg, seed=0)
    # the inputs: the other training assays of the cell under --inputs-tables (the fold's tables)
    if Path(a.inputs_tables).resolve() == Path(a.tables).resolve():
        eb = eval_base(ds)
    else:
        cfg2 = dict(cfg)
        cfg2["average_input"] = False
        cfg2.pop("average_h5", None)
        eb = eval_base(OnionDataset(a.inputs_tables, "val", cfg2, seed=0))
    P = CO.core_predictor(a.kit)
    p = object.__new__(P)                    # the Predictor without its evaluation-set checks
    p.log, p.split, p.run = log, "val", Path(a.run)
    p.model, p.device, p.ds = model.to("cpu").eval(), "cpu", ds
    p.L, p.stride, p.bs = ds.L, int(a.stride_bins), int(ds.config["batch_size"])
    p.predict_control = bool(ds.config.get("predict_control"))
    chroms = a.chroms.split(",")
    ckpt = Path(a.run) / "ckpt.pt"
    ckpt_sha = S.sha256_file(ckpt)
    out = CO.store_dir(a.out, run, seed, "train")
    for lib in mine:
        tgt = lib["target"]
        row = ds.check_row(tgt)
        assert (row["cell"], row["assay"]) == (lib["cell"], lib["assay"]), tgt
        track = (row.get("eic_track") or "").strip()
        if not track:
            raise SystemExit(f"{tgt}: no eic_track, so no official signal track")
        inputs = sorted(m for (c, s), m in eb.items() if c == row["cell"] and s != row["assay"])
        if not [m for m in inputs if ds.rows[m]["assay"] != K.CONTROL]:
            raise SystemExit(f"{tgt}: no other training assay in the cell")
        for m in inputs:
            ds.check_row(m)
        role = row["in_eic"]
        seen = (row["cell"], row["assay"]) in ds.train_base
        job = {"target": tgt, "inputs": inputs, "track": track, "cell": row["cell"],
               "assay": row["assay"]}
        path = out / f"{track}.h5"
        have = CO.done_chroms(path)
        if have is not None and set(chroms) <= set(have):
            log(f"skip: {track} holds {chroms}")
            continue
        values, fed = CO.request_values(p, row, a.stats_tables or a.tables, a.kit)
        want_ctl = SIG.route_of(row["assay_class"] or row["assay"]) == "chip"
        request = {"c_out": dict(zip(K.META_COLUMNS, fed)), "own": list(CO.OWN),
                   "stats_tables": str(a.stats_tables or a.tables), "measurement_id": tgt,
                   "inputs": inputs, "tables": str(a.tables), "inputs_tables": str(a.inputs_tables),
                   "role_in_tables": role, "training_track_of_this_model": bool(seen)}
        attrs = {"track": track, "assay": row["assay"], "assay_class": row["assay_class"],
                 "cell": row["cell"], "run": run, "seed": seed, "ckpt_sha256": ckpt_sha,
                 "request_json": json.dumps(request, sort_keys=True)}
        Path(str(path) + ".done").unlink(missing_ok=True)
        present = set(CO.file_chroms(path))
        log(f"{track} {tgt} ({row['assay']} in {row['cell']}): role {role}, a training track of "
            f"this model: {seen}, {len(inputs)} inputs")
        for c in chroms:
            if c in present:
                continue
            t0 = time.time()
            v, n, ctl = p.predict_core(job, c, values, want_ctl)
            CO.write_chrom(path, attrs, c, {"v": v, "n": n} | ({"ctl_v": ctl} if want_ctl else {}))
            log(f"{track} {c}: {len(v)} bins in {time.time() - t0:.1f} s")
        CO._mark_done(path, CO.file_chroms(path))
    return 0


# ---------------------------------------------------------------------------- grid
def official_truth(track: str, truth_root, cache, chroms, E, bl) -> dict:
    """{chrom: float32} of the official bigWig, binned and blacklist-deleted as the frozen
    scorer's truth cache (eic_score._bin_truth_one); cached under `cache`."""
    out = {}
    d = Path(cache) / "truth" / track
    if all((d / f"{c}.npy").is_file() for c in chroms):
        return {c: np.load(d / f"{c}.npy") for c in chroms}
    bw = None
    for sub in ("training_data", "validation_data"):
        f = Path(truth_root) / sub / f"{track}.bigwig"
        if f.is_file():
            bw = f
    if bw is None:
        raise SystemExit(f"{track}: no official bigWig under {truth_root}")
    y = E.bin_bigwig(bw, list(chroms))
    d.mkdir(parents=True, exist_ok=True)
    for c in chroms:
        out[c] = E.apply_blacklist(y[c], bl.get(c)).astype(np.float32)
        tmp = d / f"{c}.tmp.npy"
        np.save(tmp, out[c])
        tmp.replace(d / f"{c}.npy")
    return out


def cmd_grid(a) -> int:
    import h5py
    from tools.t406 import common as C
    from tools.t406 import recipe as T6
    from tools.t434 import recipe as R
    _, E = C._frozen()
    if E is None:
        raise SystemExit("the frozen scorer is absent")
    chroms = a.chroms.split(",")
    attrs, core = R.load_core(a.core, chroms)
    req = json.loads(attrs["request_json"])
    row = R.target_row_by_id(a.tables, req["measurement_id"])
    track = attrs["track"]
    out = Path(a.out) / f"grid_{track}.tsv"
    if out.is_file():
        log(f"skip {out}")
        return 0
    proc = R.processing_for(row, "recorded")
    avg = h5py.File(a.avg_ctl, "r") if proc.control == "mixed" else None
    bl = C.blacklist()
    truth = official_truth(track, a.truth_root, a.cache, chroms, E, bl)
    meta = {"split": a.split, "track": track, "cell": attrs["cell"], "assay": attrs["assay"],
            "assay_class": row["assay_class"]}
    rows = []
    for cap in R.CEILS:
        raw = {c: R.render(*core[c], proc, cap, R._avg_ctl(avg, c, meta["cell"])) for c in chroms}
        x, y = C.scorer_bins(raw, truth, bl=bl, chroms=chroms)
        rows.append({**meta, "rendering": "recorded", "ceiling": cap, **R.moments(x, y)})
    T6.write_tsv(out, R.GRID_COLS, rows)
    r_inf = rows[-1]["r"]
    log(f"wrote {out}: r uncapped {r_inf:.4f} ({meta['assay']} in {meta['cell']}, "
        f"control {proc.control}, conversion {R.sfc()[1]})")
    return 0


# ---------------------------------------------------------------------------- share
M8 = ("mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp")


def cmd_share(a) -> int:
    import h5py
    from tools.t406 import common as C
    from tools.t434 import fusion as F
    from tools.t434 import recipe as R
    _, E = C._frozen()
    if E is None:
        raise SystemExit("the frozen scorer is absent")
    chroms = sorted(a.chroms.split(","))
    attrs, core = R.load_core(a.core, chroms)
    track = attrs["track"]
    out = Path(a.out) / f"share_{track}.tsv"
    if out.is_file():
        log(f"skip {out}")
        return 0
    req = json.loads(attrs["request_json"])
    row = R.target_row_by_id(a.tables, req["measurement_id"])
    proc = R.processing_for(row, "recorded")
    avg = h5py.File(a.avg_ctl, "r") if proc.control == "mixed" else None
    rh5 = Path(a.ridge) / "pred" / "full" / "counts" / f"{track}.h5"
    fail = Path(a.ridge) / "rows" / f"fail_{track}.txt"
    if not rh5.is_file():
        if not fail.is_file():
            raise SystemExit(f"{track}: no ridge prediction {rh5} and no fail record")
        Path(a.out).mkdir(parents=True, exist_ok=True)
        (Path(a.out) / f"noridge_{track}.txt").write_text(fail.read_text())
        log(f"{track}: the ridge could not be fitted; no share row")
        return 0
    d = F.target_d(dict(row, track=track))
    adir = E.asset_dir()
    ann = E.load_annotations(adir)
    bl = E.load_blacklist_bins(adir)
    truth = {c: np.load(Path(a.cache) / "truth" / track / f"{c}.npy") for c in chroms}
    vr = {c: F.ridge_core(rh5, c, d, core[c][0].shape[0]) for c in chroms}
    rows = []
    for w in [float(x) for x in a.shares.split(",")]:
        t0 = time.time()
        raw = {}
        for c in chroms:
            v, n, ctl = core[c]
            vb = v if w == 1.0 else F.blend_v(v, vr[c], w)
            raw[c] = R.render(vb, n, ctl, proc, math.inf, R._avg_ctl(avg, c, attrs["cell"]))
        sc = np.concatenate([R._scored(raw[c].astype(np.float64), bl, c) for c in chroms])
        m = float(sc.mean())
        for rho in [float(x) for x in a.rhos.split(",")]:
            pred = {c: E.apply_blacklist(R.shrink(raw[c], m, rho).astype(np.float32), bl.get(c))
                    for c in chroms}
            P, T = E.align(pred, truth, chroms)
            r = E.score_reference(T, P, chroms, *ann, None)
            rows.append({"track": track, "assay": attrs["assay"], "assay_class": row["assay_class"],
                         "cell": attrs["cell"], "share": repr(w), "rho": repr(rho),
                         "shrink_mean": repr(m), **{k: repr(float(r[k])) for k in M8}})
        log(f"{track} share {w}: {time.time() - t0:.0f} s, r {rows[-1]['gwcorr']}")
    from tools.t406 import recipe as T6
    T6.write_tsv(out, ("track", "assay", "assay_class", "cell", "share", "rho", "shrink_mean") + M8, rows)
    log(f"wrote {out}")
    return 0


# ---------------------------------------------------------------------------- fit (laptop)
def boot_mean(v, n_boot: int, seed: int = 0) -> tuple:
    v = np.asarray(v, np.float64)
    if len(v) < 2:
        return float("nan"), float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    m = v[rng.integers(0, len(v), (n_boot, len(v)))].mean(1)
    return float(v.std(ddof=1) / math.sqrt(len(v))), float(np.percentile(m, 2.5)), float(
        np.percentile(m, 97.5))


def fit_grid(rows: list[dict], n_boot: int = 10_000) -> dict:
    """The recipe's fits of one grid: rho per mark group (tools.t406.recipe.fit_rho through
    tools.t434.recipe.fit_rho), each with its libraries, SE and bootstrap interval; ceilings."""
    from tools.t406 import recipe as T6
    from tools.t434 import recipe as R
    fr = R._fit_rows(rows)
    rho = T6.fit_rho(fr)
    per = {}
    for r in fr:
        if not math.isinf(T6.ceil_of(r["ceiling"])):
            continue
        for g in T6.group_members(r["assay"], r["assay_class"]):
            per.setdefault(g, []).append((r["track"], r["assay"], r["cell"], max(float(r["r"]), 0.0)))
    out = {"rho": {}, "cap": {}, "n_libraries": len({r["track"] for r in fr})}
    for g, d in rho.items():
        v = [x[3] for x in per[g]]
        assert abs(sum(v) / len(v) - d["rho"]) < 1e-12
        se, lo, hi = boot_mean(v, n_boot)
        out["rho"][g] = {"rho": d["rho"], "n": d["n"], "min": d["min"], "max": d["max"], "se": se,
                         "boot_lo": lo, "boot_hi": hi,
                         "assays": sorted({x[1] for x in per[g]}),
                         "libraries": [list(x) for x in sorted(per[g])]}
    for assay, d in T6.fit_ceilings(fr).items():
        out["cap"][assay] = {k: (None if isinstance(v, float) and math.isinf(v) else v)
                             for k, v in d.items()}
    return out


def cmd_fit(a) -> int:
    from tools.t434 import recipe as R
    res = fit_grid(R.read_grid(a.grid), a.n_boot)
    res["grid"] = str(a.grid)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    for g, d in res["rho"].items():
        print(f"{g:14s} rho {d['rho']:.4f}  n {d['n']:2d}  se {d['se']:.4f}  "
              f"[{d['boot_lo']:.4f}, {d['boot_hi']:.4f}]")
    return 0


def cmd_fits_json(a) -> int:
    cells = sorted(json.loads(Path(a.cells).read_text())["by_cell"])
    if a.rho == "none":
        rho, src = {g: 1.0 for g in ("accessibility", "broad active", "repressive", "sharp active")}, "no shrinkage"
    else:
        rho = {g: d["rho"] for g, d in json.loads(Path(a.rho).read_text())["rho"].items()}
        src = str(a.rho)
    by = {c: {"cap": {}, "rho": rho} for c in cells}
    Path(a.out).write_text(json.dumps({"loco": "none: one fixed rho for every cell type",
                                       "source": src, "by_cell": by}, indent=1) + "\n")
    print(f"wrote {a.out}: {rho}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="shrink_train", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("core")
    for k in ("kit", "run", "tables", "libs", "inputs-tables", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--task", type=int, default=0)
    p.add_argument("--per", type=int, default=1)
    p.add_argument("--chroms", default="chr1,chr8,chr21")
    p.add_argument("--stats-tables", default="")
    p.add_argument("--stride-bins", type=int, default=512)
    p.add_argument("--threads", type=int, default=2)
    p.set_defaults(fn=cmd_core)
    p = sp.add_parser("grid")
    for k in ("core", "tables", "avg-ctl", "truth-root", "cache", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--chroms", default="chr1,chr8,chr21")
    p.add_argument("--split", default="train", choices=("train", "val"))
    p.set_defaults(fn=cmd_grid)
    p = sp.add_parser("share")
    for k in ("core", "ridge", "tables", "avg-ctl", "cache", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--chroms", default="chr1,chr8,chr21")
    p.add_argument("--shares", default="0,0.125,0.25,0.375,0.5,0.625,0.75,1")
    p.add_argument("--rhos", default="1,0.6,0.3")
    p.set_defaults(fn=cmd_share)
    p = sp.add_parser("fit")
    p.add_argument("--grid", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--n-boot", type=int, default=10_000)
    p.set_defaults(fn=cmd_fit)
    p = sp.add_parser("fits-json")
    for k in ("rho", "cells", "out"):
        p.add_argument(f"--{k}", required=True)
    p.set_defaults(fn=cmd_fits_json)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
