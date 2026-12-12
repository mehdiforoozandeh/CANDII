"""t406 CS: covariate-shift audit of the blind and validation targets and inputs (metadata only).

miniCANDI reads the 11 metadata covariates of `minicandi.contract.META_COLUMNS` for every input (C)
and every target (C'), encoded by `minicandi.covariates.CovariateEncoder.meta` from the row of the
tables' `measurements.tsv` (qc_on_input is false in the t401 run, so no QC column is read). This
tool places each covariate value of a validation or blind target or input in the distribution of
the same covariate over the training rows (in_eic == train of the run's tables).

    ssh <host> python3 - extract --tables <dir> --evalset <json> --split val|blind \
        [--with-train] < tools/t406/covshift.py  > rows.tsv
        (cluster login node, standard library only) one row per training measurement (with
        --with-train) and per (target, measurement) of the split's leave_one_assay_out targets:
        the raw measurements.tsv fields the encoder reads. No count, signal or truth file is opened.
    python tools/t406/covshift.py summarize --train <tsv> --val <tsv> --blind <tsv>
        --covariates <covariates.json> --out <dir>
        (laptop) covshift_targets.tsv (one row per set, role, target, measurement, covariate) and
        covshift_summary.tsv (training ranges, and flag counts by set, role and assay class).

Reference distributions. `all`: every training row. `class`: the training rows of the row's own
assay class (`minicandi.contract.assay_class`). For log2_depth the training reference also holds,
for each row with pseudoreplicates, its half-depth value (log2 depth - 1), because the t401 run
trains with train_halves = pairs (C' and C at depth scale 0.5).

Numeric covariate: qpos is the mid-rank training quantile, (#below + #equal / 2) / n; `oor` = the
value is below the training minimum or above the maximum; `tail` = below the 1st or above the 99th
percentile (numpy linear interpolation). Categorical covariate: qpos is the share of training rows
with the same encoded id; `oor` = that share is 0 (a value the run never trained on, or id 0 =
unknown, when no training row has id 0); `tail` = the share is below 0.01.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

REGIME = "leave_one_assay_out"
RAW_FIELDS = ("depth_reads", "run_type", "read_length", "dedup", "mapq_threshold", "pipeline",
              "pipeline_version", "lab", "platform", "antibody", "donor")
ROW_FIELDS = ("measurement_id", "cell", "assay", "assay_class", "in_eic", "layer", "arm_knob",
              "arm_value", "has_pseudoreps") + RAW_FIELDS
OUT_HEAD = ("set", "role", "target") + ROW_FIELDS
NUMERIC_COLS = ("log2_depth", "run_type_pe", "read_length", "dedup_on", "mapq_threshold")
TAIL_SHARE = 0.01
_TRUE = {"1", "true", "yes", "on", "t", "y"}


# ------------------------------------------------------------------ extract (cluster, stdlib only)
def extract(tables: str, evalset: str, split: str, with_train: bool, out=sys.stdout) -> int:
    with open(Path(tables) / "measurements.tsv", newline="", encoding="utf-8") as fh:
        rows = {r["measurement_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    ev = json.loads(Path(evalset).read_text(encoding="utf-8"))
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(OUT_HEAD)
    n = 0
    if with_train:
        for m, r in rows.items():
            if r["in_eic"] == "train":
                w.writerow(["train", "train", ""] + [r.get(f, "") for f in ROW_FIELDS])
                n += 1
    for t in ev["imputation_targets"]:
        if t["split"] != split or t.get("regime", REGIME) != REGIME:
            continue
        for role, ids in (("target", [t["target"]]), ("input", t["inputs"])):
            for m in ids:
                r = rows[m]
                w.writerow([split, role, t["target"]] + [r.get(f, "") for f in ROW_FIELDS])
                n += 1
    return n


# ------------------------------------------------------------------ pure statistics (tested)
def qpos_numeric(ref, v: float) -> float:
    """Mid-rank training quantile of v: (#ref < v + #ref == v / 2) / len(ref)."""
    import numpy as np
    ref = np.asarray(ref, float)
    return float(((ref < v).sum() + 0.5 * (ref == v).sum()) / ref.size)


def flags_numeric(ref, v: float) -> tuple:
    """(qpos, oor, tail) of v against the training values `ref`."""
    import numpy as np
    ref = np.asarray(ref, float)
    lo, hi = float(ref.min()), float(ref.max())
    p1, p99 = (float(x) for x in np.percentile(ref, [1, 99]))
    return qpos_numeric(ref, v), int(v < lo or v > hi), int(v < p1 or v > p99)


def flags_categorical(ref, v) -> tuple:
    """(share of training rows equal to v, oor = share is 0, tail = share < TAIL_SHARE)."""
    ref = list(ref)
    share = sum(1 for x in ref if x == v) / len(ref)
    return share, int(share == 0.0), int(share < TAIL_SHARE)


def range_row(ref) -> dict:
    import numpy as np
    ref = np.asarray(ref, float)
    q = np.percentile(ref, [0, 1, 5, 25, 50, 75, 95, 99, 100])
    return dict(zip(("min", "p01", "p05", "p25", "p50", "p75", "p95", "p99", "max"),
                    (f"{x:.4g}" for x in q)))


# ------------------------------------------------------------------ summarize (laptop)
def _read(path) -> list:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def encode(rows: list, covariates_json) -> None:
    """Adds `cls` and `enc` (the 11 META_COLUMNS values, CovariateEncoder.meta) to each row."""
    tools = Path(__file__).resolve().parents[1]
    if str(tools) not in sys.path:
        sys.path.insert(0, str(tools))
    from minicandi import contract as C
    from minicandi.covariates import CovariateEncoder, load_covariates_json
    enc = CovariateEncoder(load_covariates_json(covariates_json))
    for r in rows:
        r["cls"] = r["assay_class"] or C.assay_class(r["assay"])
        r["enc"] = dict(zip(C.META_COLUMNS, (float(x) for x in enc.meta(r))))


def _ref_values(train: list, col: str, cls: str | None) -> list:
    sel = [r for r in train if cls is None or r["cls"] == cls]
    vals = [r["enc"][col] for r in sel]
    if col == "log2_depth":
        vals += [r["enc"][col] - 1.0 for r in sel
                 if (r.get("has_pseudoreps") or "").strip().lower() in _TRUE]
    return vals


def _summarize(train: list, evalrows: list, cols: tuple, out_dir: Path) -> int:
    import numpy as np
    out_dir.mkdir(parents=True, exist_ok=True)
    classes = sorted({r["cls"] for r in train} | {r["cls"] for r in evalrows})
    refs = {}
    for col in cols:
        for cls in [None] + classes:
            refs[col, cls] = _ref_values(train, col, cls)
    tgt_cls = {r["target"]: r["cls"] for r in evalrows if r["role"] == "target"}

    long = []
    for r in evalrows:
        for col in cols:
            v = r["enc"][col]
            rec = {"set": r["set"], "role": r["role"], "target": r["target"],
                   "target_class": tgt_cls[r["target"]], "measurement_id": r["measurement_id"],
                   "assay": r["assay"], "assay_class": r["cls"], "covariate": col,
                   "kind": "numeric" if col in NUMERIC_COLS else "categorical",
                   "raw": r.get(_RAW_OF.get(col, col), ""),
                   "value": f"{v:.6g}"}
            for tag, cls in (("all", None), ("class", r["cls"])):
                ref = refs[col, cls]
                if not ref:
                    rec.update({f"n_train_{tag}": 0, f"qpos_{tag}": "", f"oor_{tag}": 1,
                                f"tail_{tag}": 1})
                    continue
                f = flags_numeric if col in NUMERIC_COLS else flags_categorical
                q, oor, tail = f(ref, v)
                rec.update({f"n_train_{tag}": len(ref), f"qpos_{tag}": f"{q:.4f}",
                            f"oor_{tag}": oor, f"tail_{tag}": tail})
            long.append(rec)
    wide, order = {}, []
    for x in long:          # one row per (set, role, target, measurement); covariate columns
        k = (x["set"], x["role"], x["target"], x["measurement_id"])
        if k not in wide:
            order.append(k)
            wide[k] = {f: x[f] for f in ("set", "role", "target", "target_class",
                                         "measurement_id", "assay", "assay_class")}
        c = x["covariate"]
        wide[k].update({f"{c}.raw": x["raw"], f"{c}.value": x["value"],
                        f"{c}.qpos_all": x["qpos_all"], f"{c}.oor_all": x["oor_all"],
                        f"{c}.tail_all": x["tail_all"], f"{c}.qpos_class": x["qpos_class"],
                        f"{c}.oor_class": x["oor_class"], f"{c}.tail_class": x["tail_class"]})
    head = list(wide[order[0]])
    with open(out_dir / "covshift_targets.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, head, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(wide[k] for k in order)

    summ = []
    for col in cols:
        for cls in [None] + classes:
            ref = refs[col, cls]
            if not ref:
                continue
            row = {"kind": "train_range", "covariate": col, "assay_class": cls or "all",
                   "set": "train", "role": "", "n": len(ref)}
            if col in NUMERIC_COLS:
                row.update(range_row(ref))
            else:
                row["n_levels"] = len(set(ref))
            summ.append(row)
    for s in ("val", "blind"):
        for role in ("target", "input"):
            sub = [x for x in long if x["set"] == s and x["role"] == role]
            for cls in ["all"] + classes:
                for col in list(cols) + ["any"]:
                    rr = [x for x in sub if (cls == "all" or x["assay_class"] == cls)
                          and (col == "any" or x["covariate"] == col)]
                    if not rr:
                        continue
                    keyf = (lambda x: (x["target"], x["measurement_id"]))
                    meas = sorted({keyf(x) for x in rr})
                    row = {"kind": "flags", "covariate": col, "assay_class": cls, "set": s,
                           "role": role, "n": len(meas)}
                    for k in ("oor_all", "tail_all", "oor_class", "tail_class"):
                        row[f"n_{k}"] = len({keyf(x) for x in rr if int(x[k])})
                    if col != "any":
                        qs = [float(x["qpos_class"]) for x in rr if x["qpos_class"] != ""]
                        row["median_qpos_class"] = f"{np.median(qs):.4f}" if qs else ""
                        vs = [float(x["value"]) for x in rr]
                        row["median_value"] = f"{np.median(vs):.4g}"
                    summ.append(row)
    head = ["kind", "covariate", "assay_class", "set", "role", "n", "min", "p01", "p05", "p25",
            "p50", "p75", "p95", "p99", "max", "n_levels", "median_value", "median_qpos_class",
            "n_oor_all", "n_tail_all", "n_oor_class", "n_tail_class"]
    with open(out_dir / "covshift_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, head, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(summ)
    return len(order)


#: encoded column -> the measurements.tsv field it reads
_RAW_OF = {"log2_depth": "depth_reads", "run_type_pe": "run_type", "dedup_on": "dedup",
           "pipeline_id": "pipeline", "pipeline_version_id": "pipeline_version",
           "lab_id": "lab", "platform_id": "platform", "antibody_id": "antibody",
           "donor_id": "donor"}


def run_summarize(train_tsv, val_tsv, blind_tsv, covariates_json, out_dir) -> int:
    train = _read(train_tsv)
    evalrows = _read(val_tsv) + _read(blind_tsv)
    encode(train + evalrows, covariates_json)
    from minicandi.contract import META_COLUMNS
    return _summarize(train, evalrows, tuple(META_COLUMNS), Path(out_dir))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract")
    e.add_argument("--tables", required=True)
    e.add_argument("--evalset", required=True)
    e.add_argument("--split", required=True, choices=("val", "blind"))
    e.add_argument("--with-train", action="store_true")
    s = sub.add_parser("summarize")
    for k in ("--train", "--val", "--blind", "--covariates", "--out"):
        s.add_argument(k, required=True)
    a = ap.parse_args(argv)
    if a.cmd == "extract":
        n = extract(a.tables, a.evalset, a.split, a.with_train)
        print(f"extracted {n} rows", file=sys.stderr)
        return 0
    n = run_summarize(a.train, a.val, a.blind, a.covariates, a.out)
    print(f"WROTE {n} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
