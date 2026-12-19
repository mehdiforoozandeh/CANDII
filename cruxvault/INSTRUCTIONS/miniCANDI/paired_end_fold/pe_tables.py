"""Paired-end fold (t434 lead pe-fold): chosen training libraries left out of the model's training.

    python3 pe_tables.py <tables dir> <base config.json> <out dir> <tag> <track>[,<track>...]

Stdlib only. Same mechanism as the calibration lead's calib_fold.py and the zero-shot lead's
zs_tables.py, at the level of a named track (the challenge track id, column `eic_track`).
Writes under <out dir>:
  tables_<tag>/     a copy of the tables directory in which EVERY row (every view, every replicate)
                    of each left-out (cell, assay) whose `in_eic` is `train` has `in_eic` = `val`.
                    Nothing else changes. In mode train the dataset then never reads the track: no
                    loss target, no input, no member of the cross-cell average. In mode val the
                    rows stay readable. The control of a cell type is never left out.
  <tag>.json        the base config with `average_h5` pointing at <out dir>/average_<tag>.h5
  <tag>_rows.tsv    one line per changed row
  <tag>_check.tsv   per left-out track: rows by `in_eic` before and after
  lists/libs_<tag>.tsv      the left-out libraries (base pooled view): target, assay, cell,
                            mark_group, track, run_type, depth_reads, scored (1 when the cell has
                            another training assay and the library is not in --no-score)
  lists/ridge_targets.tsv   track, measurement_id, cell, assay of the scored libraries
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
DEFECTIVE = ("ENCSR539TKY",)        # reads on chr1 to chr4 only; the training code drops it itself


def mark_group(assay):
    for g, a in GROUPS.items():
        if assay in a:
            return g
    return "sharp_active"


def main(argv):
    tables, cfg, out, tag = Path(argv[0]), Path(argv[1]), Path(argv[2]), argv[3]
    tracks = argv[4].split(",")
    rows = list(csv.DictReader(open(tables / "measurements.tsv", encoding="utf-8"), delimiter="\t"))
    cols = list(rows[0])
    base = {}
    for r in rows:
        if (r["eic_track"] in tracks and r["in_eic"] == "train" and r["unit"] == "pooled"
                and r["layer"] == "uniform" and r["arm_knob"] == ""):
            assert r["eic_track"] not in base, r["eic_track"]
            base[r["eic_track"]] = r
    assert sorted(base) == sorted(tracks), sorted(set(tracks) - set(base))
    left = {(r["cell"], r["assay"]): t for t, r in base.items()}
    assert len(left) == len(tracks) and all(a != CONTROL for _, a in left)
    td = out / f"tables_{tag}"
    td.mkdir(parents=True, exist_ok=True)
    (out / "lists").mkdir(exist_ok=True)
    for p in tables.iterdir():
        if p.is_file() and p.name != "measurements.tsv":
            shutil.copyfile(p, td / p.name)
    before, after, changed = {}, {}, []
    with open(td / "measurements.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            k = (r["cell"], r["assay"])
            if k in left:
                assert r["in_eic"] != "blind", r["measurement_id"]
                b = (left[k], r["in_eic"])
                before[b] = before.get(b, 0) + 1
                if r["in_eic"] == "train":
                    r = dict(r, in_eic="val")
                    changed.append(r)
                b = (left[k], r["in_eic"])
                after[b] = after.get(b, 0) + 1
            w.writerow(r)
    with open(out / f"{tag}_rows.tsv", "w", encoding="utf-8") as fh:
        k = ["measurement_id", "eic_track", "cell", "assay", "unit", "layer", "arm_knob", "arm_value", "run_type"]
        fh.write("\t".join(k) + "\n")
        for r in changed:
            fh.write("\t".join(r[c] for c in k) + "\n")
    with open(out / f"{tag}_check.tsv", "w", encoding="utf-8") as fh:
        fh.write("track\tin_eic\trows_before\trows_after\n")
        for key in sorted(set(before) | set(after)):
            fh.write(f"{key[0]}\t{key[1]}\t{before.get(key, 0)}\t{after.get(key, 0)}\n")
    c = json.loads(cfg.read_text())
    c["average_h5"] = str(out / f"average_{tag}.h5")
    c["_t434_pe_fold"] = f"{tag}: tracks {sorted(tracks)} left out ({len(changed)} rows, in_eic = val)"
    (out / f"{tag}.json").write_text(json.dumps(c, indent=1))
    # the other training assays of each cell in the ORIGINAL table (the inputs a prediction reads)
    other = {}
    for r in rows:
        if r["in_eic"] == "train" and r["assay"] != CONTROL and r["experiment"] not in DEFECTIVE:
            other.setdefault(r["cell"], set()).add(r["assay"])
    lc = ["target", "assay", "cell", "mark_group", "track", "run_type", "depth_reads", "scored"]
    libs = []
    for t in sorted(base, key=lambda t: (base[t]["cell"], base[t]["assay"])):
        r = base[t]
        ok = bool(other.get(r["cell"], set()) - {r["assay"]}) and r["experiment"] not in DEFECTIVE
        libs.append({"target": r["measurement_id"], "assay": r["assay"], "cell": r["cell"],
                     "mark_group": mark_group(r["assay"]), "track": t, "run_type": r["run_type"],
                     "depth_reads": r["depth_reads"], "scored": "1" if ok else "0"})
    for name, sel, cc in ((f"libs_{tag}.tsv", libs, lc),
                          (f"libs_{tag}_scored.tsv", [l for l in libs if l["scored"] == "1"], lc)):
        with open(out / "lists" / name, "w", encoding="utf-8") as fh:
            fh.write("\t".join(cc) + "\n")
            for l in sel:
                fh.write("\t".join(l[k] for k in cc) + "\n")
    with open(out / "lists" / "ridge_targets.tsv", "w", encoding="utf-8") as fh:
        fh.write("track\tmeasurement_id\tcell\tassay\n")
        for l in libs:
            if l["scored"] == "1":
                fh.write(f"{l['track']}\t{l['target']}\t{l['cell']}\t{l['assay']}\n")
    still = [r for r in csv.DictReader(open(td / "measurements.tsv", encoding="utf-8"), delimiter="\t")
             if (r["cell"], r["assay"]) in left and r["in_eic"] == "train"]
    assert not still, f"{len(still)} training rows of left-out tracks remain"
    print(f"{tag}: {len(changed)} rows changed over {len(left)} tracks; "
          f"{sum(l['scored'] == '1' for l in libs)} scored; training rows of the left-out tracks "
          f"in the new table: 0")
    for l in libs:
        print("  ", "\t".join(l[k] for k in lc))


if __name__ == "__main__":
    main(sys.argv[1:])
