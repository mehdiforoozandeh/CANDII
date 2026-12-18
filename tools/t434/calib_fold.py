"""Calibration lead (t434): one fold of training libraries left out of the trunk's training.

    python3 calib_fold.py <tables dir> <libs.tsv> <base config.json> <out dir> [--fold 0]

Stdlib only. Writes under <out dir>:
  tables_fold<k>/   a copy of the tables directory in which every row (every view) of each
                    left-out track (cell, assay) has `in_eic` changed from `train` to `val`.
                    Nothing else changes. In mode train the dataset then never reads the track:
                    it is never a loss target, never an input, and it is not in the cross-cell
                    average. That is exactly the status of a validation library under the
                    training-only run. In mode val the track stays readable (as a target, and as
                    an input where the evaluation set lists it).
  fold<k>.tsv       the left-out libraries (base view): target, assay, cell, mark_group
  fold<k>.json      the base config with `average_h5` pointing at <out dir>/average_fold<k>.h5

The fold is chosen on training metadata only (assay, cell): the training libraries of libs.tsv
(the base view of every training track that has one and has another assay in its cell; the
control is never left out), sorted by (mark group, cell, assay), every 5th from offset 2 + fold.
A pick that would leave its cell with fewer than 2 other training assays is moved to the next
library in the order.
"""
import csv
import json
import shutil
import sys
from pathlib import Path

GROUPS = {"repressive": ("H3K27me3", "H3K9me3"),
          "broad_active": ("H3K36me3", "H3K79me2", "H3K79me1", "H4K20me1", "H3K4me1"),
          "accessibility": ("DNase-seq", "ATAC-seq")}
CONTROL = "chipseq-control"


def mark_group(assay):
    for g, a in GROUPS.items():
        if assay in a:
            return g
    return "sharp_active"


def main(argv):
    tables, libs, cfg, out = Path(argv[0]), Path(argv[1]), Path(argv[2]), Path(argv[3])
    k = int(argv[argv.index("--fold") + 1]) if "--fold" in argv else 0
    rows = list(csv.DictReader(open(tables / "measurements.tsv", encoding="utf-8"),
                               delimiter="\t"))
    cols = list(rows[0])
    tr = [l for l in csv.DictReader(open(libs, encoding="utf-8"), delimiter="\t")
          if l["role"] == "train" and l["assay"] != CONTROL]
    tr.sort(key=lambda l: (mark_group(l["assay"]), l["cell"], l["assay"]))
    # training assays per cell (any view), without the control
    left = {}
    for r in rows:
        if r["in_eic"] == "train" and r["assay"] != CONTROL:
            left.setdefault(r["cell"], set()).add(r["assay"])
    fold, carry = [], False
    for i, l in enumerate(tr):
        if i % 5 == (2 + k) % 5 or carry:
            if len(left[l["cell"]] - {l["assay"]}) >= 2:
                fold.append(l)
                left[l["cell"]].discard(l["assay"])
                carry = False
            else:
                carry = True
    keys = {(l["cell"], l["assay"]) for l in fold}
    td = out / f"tables_fold{k}"
    td.mkdir(parents=True, exist_ok=True)
    for p in tables.iterdir():
        if p.is_file() and p.name != "measurements.tsv":
            shutil.copyfile(p, td / p.name)
    n = 0
    with open(td / "measurements.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            if (r["cell"], r["assay"]) in keys and r["in_eic"] == "train":
                r = dict(r, in_eic="val")
                n += 1
            w.writerow(r)
    with open(out / f"fold{k}.tsv", "w", encoding="utf-8") as fh:
        fh.write("target\tassay\tcell\tmark_group\n")
        for l in fold:
            fh.write(f"{l['target']}\t{l['assay']}\t{l['cell']}\t{mark_group(l['assay'])}\n")
    c = json.loads(cfg.read_text())
    c["average_h5"] = str(out / f"average_fold{k}.h5")
    c["_t434_calibration_fold"] = f"fold {k}: {len(fold)} training tracks left out (in_eic = val)"
    (out / f"fold{k}.json").write_text(json.dumps(c, indent=1))
    by = {}
    for l in fold:
        by[mark_group(l["assay"])] = by.get(mark_group(l["assay"]), 0) + 1
    tot = {}
    for l in tr:
        tot[mark_group(l["assay"])] = tot.get(mark_group(l["assay"]), 0) + 1
    print(f"fold {k}: {len(fold)} of {len(tr)} libraries, {n} rows changed, "
          f"{len({l['cell'] for l in fold})} of {len({l['cell'] for l in tr})} cells")
    print("by mark group (left out / all):", {g: f"{by.get(g, 0)}/{tot[g]}" for g in tot})


if __name__ == "__main__":
    main(sys.argv[1:])
