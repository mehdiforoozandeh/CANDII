"""Zero-shot baseline (t434, cross-cell-type programme): whole training cell types left out.

    python3 zs_tables.py <tables dir> <base config.json> <out dir> <tag> <cell>[,<cell>...]

Stdlib only. Same mechanism as tools/t434/calib_fold.py (calibration lead), at the level of a
cell type. Writes under <out dir>:
  tables_<tag>/     a copy of the tables directory in which EVERY row of each left-out cell type
                    whose `in_eic` is `train` (every assay, every view, the control included) has
                    `in_eic` changed to `val`. Nothing else changes. In mode train the dataset
                    then never reads a row of these cell types: no loss target, no input, no
                    member of the cross-cell average. In mode val the rows stay readable.
  <tag>.json        the base config with `average_h5` pointing at <out dir>/average_<tag>.h5
  <tag>_rows.tsv    one line per changed row: measurement_id, cell, assay, unit, layer, arm_knob,
                    arm_value, run_type
  <tag>_check.tsv   per left-out cell type: rows by `in_eic` before and after
It refuses to run when a row of another cell type names a left-out control.
"""
import csv
import json
import shutil
import sys
from pathlib import Path


def main(argv):
    tables, cfg, out, tag = Path(argv[0]), Path(argv[1]), Path(argv[2]), argv[3]
    cells = set(argv[4].split(","))
    rows = list(csv.DictReader(open(tables / "measurements.tsv", encoding="utf-8"),
                               delimiter="\t"))
    cols = list(rows[0])
    known = {r["cell"] for r in rows}
    assert cells <= known, f"unknown cell types {sorted(cells - known)}"
    by_id = {r["measurement_id"]: r for r in rows}
    cross = [r["measurement_id"] for r in rows if r["cell"] not in cells
             and r["control_measurement_id"] in by_id
             and by_id[r["control_measurement_id"]]["cell"] in cells]
    assert not cross, f"rows of other cell types use a left-out control: {cross[:5]}"
    td = out / f"tables_{tag}"
    td.mkdir(parents=True, exist_ok=True)
    for p in tables.iterdir():
        if p.is_file() and p.name != "measurements.tsv":
            shutil.copyfile(p, td / p.name)
    before, after, changed = {}, {}, []
    with open(td / "measurements.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            if r["cell"] in cells:
                before[(r["cell"], r["in_eic"])] = before.get((r["cell"], r["in_eic"]), 0) + 1
                if r["in_eic"] == "train":
                    r = dict(r, in_eic="val")
                    changed.append(r)
                after[(r["cell"], r["in_eic"])] = after.get((r["cell"], r["in_eic"]), 0) + 1
            w.writerow(r)
    with open(out / f"{tag}_rows.tsv", "w", encoding="utf-8") as fh:
        k = ["measurement_id", "cell", "assay", "unit", "layer", "arm_knob", "arm_value", "run_type"]
        fh.write("\t".join(k) + "\n")
        for r in changed:
            fh.write("\t".join(r[c] for c in k) + "\n")
    with open(out / f"{tag}_check.tsv", "w", encoding="utf-8") as fh:
        fh.write("cell\tin_eic\trows_before\trows_after\n")
        for key in sorted(set(before) | set(after)):
            fh.write(f"{key[0]}\t{key[1]}\t{before.get(key, 0)}\t{after.get(key, 0)}\n")
    c = json.loads(cfg.read_text())
    c["average_h5"] = str(out / f"average_{tag}.h5")
    c["_t434_xcell_zeroshot"] = (f"{tag}: cell types {sorted(cells)} left out "
                                 f"({len(changed)} rows, in_eic = val)")
    (out / f"{tag}.json").write_text(json.dumps(c, indent=1))
    left = [r for r in rows if r["cell"] in cells and r["in_eic"] == "train"]
    tracks = {(r["cell"], r["assay"]) for r in left}
    print(f"{tag}: {len(changed)} rows changed; {len(tracks)} (cell type, assay) tracks, "
          f"{len({t for t in tracks if t[1] != 'chipseq-control'})} without the control")
    still = [r for r in csv.DictReader(open(td / "measurements.tsv", encoding="utf-8"),
                                       delimiter="\t")
             if r["cell"] in cells and r["in_eic"] == "train"]
    assert not still, f"{len(still)} training rows of left-out cell types remain"
    print("training rows of the left-out cell types in the new table: 0")


if __name__ == "__main__":
    main(sys.argv[1:])
