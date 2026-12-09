"""t412 fast loop: the fixed evaluation inputs, and the filter every training tables dir passes.

    python tools/t412/fastloop/prep.py eval --tables <real c3 tables> --evalset <sparse evalset>
        --out <eval dir> [--chroms chr1,chr8,chr21]
      -> <eval dir>/holdout.tsv            the shifted-setup holdout experiments (rule below)
         <eval dir>/dropped_controls.tsv   the control experiments the PI ruling drops
         <eval dir>/evalset_holdout.json   leave-one-assay-out targets of the holdout (split holdout)
         <eval dir>/typical_setup.json     arm F covariates per assay class (rule below)
         <eval dir>/core/tables/core/      the real tables after `filter_rows` (the loop's real
                                           training set); its genome is the source's
         <eval dir>/core_average.h5        the per-position Average of the core tables, 3 chromosomes
    python tools/t412/fastloop/prep.py filter --tables <any tables> --eval-dir <eval dir> --out <dir>
      -> <dir>/tables/<name>/ (filtered measurements.tsv and pairs.tsv; other table files copied)

Shifted-setup holdout (PI, 2026-12-08; corrected the same day). Narrow-histone training base rows
(in_eic = train, arm_knob empty) whose setup is close to the blind setup: paired-ended 100 bp, or
lab "Michael Snyder, Stanford". (The first rule also took every Snyder row; all 4 ATAC-seq training
experiments are Snyder-lab, so it removed ATAC-seq from training. ATAC-seq stays.) The holdout is the set of their EXPERIMENTS: every row of those
experiments (every unit, every augmented view) leaves every training tables dir of the loop.

Controls (PI, 2026-12-08). A control experiment stays only when some non-control row cites one of
its measurements (control_measurement_id) and every one of its rows has a cell.

Arm F, the training-typical setup of an assay class. Over the core tables' pooled base training
rows of the class (in_eic = train, arm_knob empty, unit pooled): numeric columns (run_type_pe,
read_length, dedup_on, mapq_threshold) take the median of the encoded values; pipeline,
pipeline_version, lab and platform take the mode of the strings (ties: the first in sort order);
log2_depth = log2(50e6) (the published depth cap). Two columns are not a sequencing setup and
follow what an entrant knew: antibody = the mode over the training rows of the same ASSAY, donor =
the mode over the training rows of the same CELL (each falls back to the class mode).
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import math
import shutil
import statistics
import sys
from pathlib import Path

_TOOLS = Path(__file__).resolve().parents[2]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import contract as K  # noqa: E402
from minicandi.covariates import CATEGORICAL, CovariateEncoder, load_covariates_json  # noqa: E402
from minicandi.dataset import (MEASUREMENT_COLUMNS, PAIR_COLUMNS, TABLE_FILES,  # noqa: E402
                               read_tsv)

CHROMS = ("chr1", "chr8", "chr21")
SNYDER = "Michael Snyder, Stanford"
TYPICAL_DEPTH = 50e6
SETUP_NUMERIC = ("run_type_pe", "read_length", "dedup_on", "mapq_threshold")
SETUP_CATEG = ("pipeline", "pipeline_version", "lab", "platform")


def row_class(r: dict) -> str:
    return r.get("assay_class") or K.assay_class(r["assay"])


def is_base(r: dict) -> bool:
    return (r.get("arm_knob") or "").strip() in ("", "base")


def holdout_experiments(rows: list[dict]) -> list[dict]:
    """One dict per held-out experiment: experiment, cell, assay, class, reason."""
    out = {}
    for r in rows:
        if r["in_eic"] != "train" or not is_base(r):
            continue
        if row_class(r) != "narrow_histone":
            continue
        why = []
        if r["run_type"] == "paired-ended" and str(r["read_length"]).strip() == "100":
            why.append("pe100")
        if r["lab"] == SNYDER:
            why.append("snyder_lab")
        if why:
            d = out.setdefault(r["experiment"], {"experiment": r["experiment"], "cell": r["cell"],
                                                 "assay": r["assay"], "assay_class": row_class(r),
                                                 "reason": set()})
            d["reason"].update(why)
    return [dict(d, reason="+".join(sorted(d["reason"]))) for _, d in sorted(out.items())]


def holdout_from_file(rows: list[dict], path) -> list[dict]:
    """The PI paired-end hold-out fold (2026-12-08): one dict per experiment listed in `path`
    (ENCSR<TAB>cell<TAB>assay<TAB>role; '#' lines skipped), every role. The fold's rows may carry
    in_eic = val (tables eic_v1_3_2*); every row of each listed experiment leaves training."""
    listed = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#"):
            f = line.split("\t")
            listed[f[0]] = f[3] if len(f) > 3 else ""
    out = {}
    for r in rows:
        if r["experiment"] in listed and r["experiment"] not in out:
            out[r["experiment"]] = {"experiment": r["experiment"], "cell": r["cell"],
                                    "assay": r["assay"], "assay_class": row_class(r),
                                    "reason": "pe_fold_" + listed[r["experiment"]].split("(")[0]}
    missing = set(listed) - set(out)
    if missing:
        raise SystemExit(f"holdout file lists experiments absent from the tables: {sorted(missing)}")
    return [out[e] for e in sorted(out)]


def dropped_controls(rows: list[dict]) -> list[dict]:
    """Control experiments that no non-control row cites, or with a row without a cell."""
    by_id = {r["measurement_id"]: r for r in rows}
    cited = {by_id[r["control_measurement_id"]]["experiment"] for r in rows
             if row_class(r) != "control" and r.get("control_measurement_id")
             and r["control_measurement_id"] in by_id}
    exps = collections.defaultdict(list)
    for r in rows:
        if row_class(r) == "control":
            exps[r["experiment"]].append(r)
    out = []
    for e, rs in sorted(exps.items()):
        why = ([] if e in cited else ["uncited"]) + \
              ([] if all(x["cell"] for x in rs) else ["no_cell"])
        if why:
            out.append({"experiment": e, "rows": len(rs), "reason": "+".join(why)})
    return out


def write_tsv(path: Path, rows: list[dict], cols) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cols), delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def drop_set(eval_dir) -> set:
    """Experiments every training tables dir of the loop loses (holdout + dropped controls)."""
    d = Path(eval_dir)
    return ({r["experiment"] for r in read_tsv(d / "holdout.tsv")}
            | {r["experiment"] for r in read_tsv(d / "dropped_controls.tsv")})


def filter_tables(src, out_root, drop: set) -> tuple[Path, dict]:
    """Copy tables dir `src` to <out_root>/tables/<name> without the rows of experiments in `drop`
    (pairs that touch a dropped row go too). Returns (tables dir, counts)."""
    src = Path(src)
    dst = Path(out_root) / "tables" / src.name
    dst.mkdir(parents=True, exist_ok=True)
    rows = read_tsv(src / "measurements.tsv", MEASUREMENT_COLUMNS)
    keep = [r for r in rows if r["experiment"] not in drop]
    ids = {r["measurement_id"] for r in keep}
    write_tsv(dst / "measurements.tsv", keep, MEASUREMENT_COLUMNS)
    n_pairs = n_pairs_kept = 0
    if (src / "pairs.tsv").is_file():
        pairs = read_tsv(src / "pairs.tsv", PAIR_COLUMNS)
        kp = [p for p in pairs if p["a"] in ids and p["b"] in ids]
        n_pairs, n_pairs_kept = len(pairs), len(kp)
        write_tsv(dst / "pairs.tsv", kp, PAIR_COLUMNS)
    for name in TABLE_FILES:
        if name not in ("measurements.tsv", "pairs.tsv") and (src / name).is_file():
            shutil.copyfile(src / name, dst / name)
    return dst, {"rows": len(rows), "rows_kept": len(keep), "pairs": n_pairs,
                 "pairs_kept": n_pairs_kept, "source": str(src)}


def _mode(values):
    c = collections.Counter(v for v in values if v not in (None, ""))
    if not c:
        return ""
    top = max(c.values())
    return sorted(v for v, k in c.items() if k == top)[0]


def typical_setup(rows: list[dict], encoder: CovariateEncoder) -> dict:
    """{class: {field or column: value}} (module docstring, 'Arm F'), strings for categoricals."""
    tr = [r for r in rows if r["in_eic"] == "train" and is_base(r)]
    pooled = [r for r in tr if r["unit"] == "pooled"]
    out = {}
    for cls in sorted({row_class(r) for r in pooled}):
        rs = [r for r in pooled if row_class(r) == cls]
        enc = [dict(zip(K.META_COLUMNS, (float(x) for x in encoder.meta(r)))) for r in rs]
        d = {"n_rows": len(rs), "log2_depth": math.log2(TYPICAL_DEPTH)}
        for c in SETUP_NUMERIC:
            d[c] = float(statistics.median(e[c] for e in enc))
        for f in SETUP_CATEG:
            d[f] = _mode(r[f] for r in rs)
        d["antibody_class_mode"] = _mode(r["antibody"] for r in rs)
        d["donor_class_mode"] = _mode(r["donor"] for r in rs)
        out[cls] = d
    out["_antibody_by_assay"] = {a: _mode(r["antibody"] for r in tr if r["assay"] == a)
                                 for a in sorted({r["assay"] for r in tr})}
    out["_donor_by_cell"] = {c: _mode(r["donor"] for r in tr if r["cell"] == c)
                             for c in sorted({r["cell"] for r in tr if r["cell"]})}
    return out


def holdout_evalset(core_rows: list[dict], all_rows: list[dict], held: list[dict], sparse: dict,
                    chroms) -> dict:
    """Leave-one-assay-out targets of the held-out experiments' pooled base rows (controls are not
    targets); inputs = the base view (dataset rule: uniform layer, pooled unit first) of every
    other assay of the same cell among the core training rows. Regions: the sparse evalset's
    regions on `chroms`."""
    from minicandi.dataset import _base_rank
    base = {}
    for r in core_rows:
        if r["in_eic"] == "train" and is_base(r):
            k = (r["cell"], r["assay"])
            if k not in base or _base_rank(r) < _base_rank(base[k]):
                base[k] = r
    held_exp = {h["experiment"] for h in held}
    targets = []
    for r in all_rows:
        if (r["experiment"] in held_exp and is_base(r) and r["unit"] == "pooled"
                and row_class(r) != "control"):
            ins = sorted(m["measurement_id"] for (c, a), m in base.items()
                         if c == r["cell"] and a != r["assay"])
            targets.append({"target": r["measurement_id"], "inputs": ins,
                            "regime": "leave_one_assay_out", "split": "holdout",
                            "assay": r["assay"], "cell": r["cell"]})
    regions = [[c, int(s)] for c, s in sparse["regions"] if c in chroms]
    return {"tables": sparse.get("tables"), "regions": regions,
            "region_bins": int(sparse.get("region_bins", 16384)), "imputation_targets": targets,
            "note": "t412 fast-loop shifted-setup holdout; regions = the sparse evalset's on "
                    + ",".join(chroms)}


def cmd_eval(a) -> int:
    from minicandi.dataset import build_average_h5
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    chroms = a.chroms.split(",")
    src = Path(a.tables)
    rows = read_tsv(src / "measurements.tsv", MEASUREMENT_COLUMNS)
    held = holdout_from_file(rows, a.holdout_file) if a.holdout_file else holdout_experiments(rows)
    write_tsv(out / "holdout.tsv", held, ("experiment", "cell", "assay", "assay_class", "reason"))
    dc = dropped_controls(rows)
    write_tsv(out / "dropped_controls.tsv", dc, ("experiment", "rows", "reason"))
    core, info = filter_tables(src, out / "core", drop_set(out))
    gsrc = src.parent.parent / "genome"
    if not (out / "core" / "genome").exists():
        (out / "core" / "genome").symlink_to(gsrc.resolve())
    core_rows = read_tsv(core / "measurements.tsv", MEASUREMENT_COLUMNS)
    enc = CovariateEncoder(load_covariates_json(src / "covariates.json"))
    (out / "typical_setup.json").write_text(json.dumps(typical_setup(core_rows, enc), indent=1),
                                            encoding="utf-8")
    sparse = json.loads(Path(a.evalset).read_text(encoding="utf-8"))
    ev = holdout_evalset(core_rows, rows, held, sparse, chroms)
    (out / "evalset_holdout.json").write_text(json.dumps(ev, indent=1), encoding="utf-8")
    avg = out / "core_average.h5"
    if not avg.is_file():
        build_average_h5(core, avg.with_suffix(".part.h5"), {"chroms": chroms, "dna": "off"})
        avg.with_suffix(".part.h5").rename(avg)
    c3 = headline_evalset(sparse, src, chroms)
    (out / "evalset_c3.json").write_text(json.dumps(c3, indent=1), encoding="utf-8")
    od = out / "baselines" / "oracle_floor" / "seed0"
    if not (od / "oracle_floor.json").is_file():
        from onion_eval import oracle_floor as OF
        OF.compute(out / "evalset_c3.json", od, tables=src)
    print(json.dumps({"holdout_experiments": len(held), "holdout_targets":
                      len(ev["imputation_targets"]), "dropped_control_experiments": len(dc),
                      "core": info, "regions": len(ev["regions"]),
                      "headline_regions": len(c3["regions"]),
                      "headline_fit_regions": len(c3["fit_regions"])}))
    return 0


def headline_evalset(sparse: dict, tables, chroms) -> dict:
    """The sparse evalset for the project scorer (onion_eval/score.py) on `chroms` only: regions
    and fit_regions on other chromosomes dropped; tables_dir and tables_sha256 point at the
    3-chromosome tables; every target, pair and scorable list unchanged."""
    from minicandi.dataset import tables_sha256
    ev = dict(sparse)
    ev["regions"] = [[c, int(s)] for c, s in sparse["regions"] if c in chroms]
    ev["fit_regions"] = [[c, int(s)] for c, s in sparse.get("fit_regions", []) if c in chroms]
    ev["tables"] = Path(tables).name
    ev["tables_dir"] = str(Path(tables).resolve())
    ev["tables_sha256"] = tables_sha256(tables)
    # cost: only the headline correction pairs (never trained, not a subset pair: the pairs of
    # the correction term) are scored; replicate pairs feed no goal term
    ev["correction_pairs"] = [p for p in sparse.get("correction_pairs", [])
                              if int(p.get("never_trained") or 0) == 1
                              and int(p.get("subset_pair") or 0) == 0]
    ev["replicate_pairs"] = []
    # PIT strata are diagnostics outside the three goal terms; their mask file is not on Solar
    ev["t412_fastloop"] = {"source_tables_sha256": sparse.get("tables_sha256"),
                           "chroms": list(chroms), "dropped_strata": sparse.get("strata"),
                           "dropped_strata_path": sparse.get("strata_path")}
    ev["strata"], ev["strata_path"] = [], None
    return ev


def cmd_filter(a) -> int:
    dst, info = filter_tables(a.tables, a.out, drop_set(a.eval_dir))
    print(json.dumps({"tables": str(dst), **info}))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("eval")
    p.add_argument("--tables", required=True)
    p.add_argument("--evalset", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--chroms", default=",".join(CHROMS))
    p.add_argument("--holdout-file", default=None,
                   help="PI paired-end fold list (tools/t412/pefold_holdout.txt); replaces the "
                        "shifted-setup rule")
    p.set_defaults(fn=cmd_eval)
    p = sp.add_parser("filter")
    p.add_argument("--tables", required=True)
    p.add_argument("--eval-dir", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_filter)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
