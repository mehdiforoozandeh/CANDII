"""Paired-end fold: what the neighbor-cell ridge may read for ONE left-out library.

    python pe_ridge_prep.py <tables dir> <source average.h5> <ridge_targets.tsv> <task> <out dir>

Adapted from the zero-shot lead's zs_ridge_prep.py. The ridge (tools/t406/xcell_regress.py) takes
its cell types and tracks from the member lists of an average file, and its `Store` refuses every
row whose `in_eic` is not `train`. For target (cell type c, assay a) this writes
<out dir>/<track>/:
  measurements.tsv   the ORIGINAL table in which every training row of (1) the target's own track
                     (c, a), every view, and (2) the defective H3K4me3 library ENCSR539TKY (reads on
                     chr1 to chr4 only) has `in_eic` = `val`. So the ridge cannot open them.
                     Every other training library stays readable, as it is for a blind target:
                     the ridge is not the model, and at prediction time it may read every training
                     library except the target.
  members.h5         the member lists of the source average (the scored run's average: one base
                     view per training cell type and assay) without the target and without the
                     defective library. Only the lists, `n_cells` and the chromosome lengths are
                     stored; the ridge rebuilds every average from counts.
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np

DEFECT_EXP = "ENCSR539TKY"


def main(argv):
    tables, src, targets, task, out = Path(argv[0]), argv[1], argv[2], int(argv[3]), Path(argv[4])
    tg = list(csv.DictReader(open(targets, encoding="utf-8"), delimiter="\t"))
    if task >= len(tg):
        return 0
    t = tg[task]
    c, a = t["cell"], t["assay"]
    rows = list(csv.DictReader(open(tables / "measurements.tsv", encoding="utf-8"), delimiter="\t"))
    cols = list(rows[0])
    d = out / t["track"]
    d.mkdir(parents=True, exist_ok=True)
    n1 = n2 = 0
    role = {}
    with open(d / "measurements.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            if r["in_eic"] == "train":
                if r["cell"] == c and r["assay"] == a:
                    r = dict(r, in_eic="val"); n2 += 1
                elif r["experiment"] == DEFECT_EXP:
                    r = dict(r, in_eic="val"); n1 += 1
            role[r["measurement_id"]] = (r["in_eic"], r["cell"], r["assay"], r["experiment"])
            w.writerow(r)
    assert role[t["measurement_id"]][0] == "val"
    assert n2 > 0 and (n1 > 0 or (c, a) == ("C25", "H3K4me3"))
    kept = dropped = own = 0
    gone = []
    with h5py.File(src, "r") as f, h5py.File(d / "members.h5", "w") as g:
        for track in f:
            ids = [x.decode() if isinstance(x, bytes) else str(x)
                   for x in np.atleast_1d(f[track].attrs["measurement_ids"])]
            keep = [m for m in ids if role[m][0] == "train"]
            assert not [m for m in keep if (role[m][1] == c and role[m][2] == a) or role[m][3] == DEFECT_EXP]
            gone += [m for m in ids if m not in keep]
            dropped += len(ids) - len(keep)
            kept += len(keep)
            own += sum(role[m][1] == c for m in keep)
            if not keep:
                continue
            q = g.create_group(track)
            q.attrs["n_cells"] = len(keep)
            q.attrs["measurement_ids"] = np.asarray(keep, dtype=h5py.string_dtype())
            for chrom in f[track]:
                q.create_dataset(chrom, shape=f[track][chrom].shape, dtype="f4")   # lengths only
    (d / "prep.txt").write_text(
        f"{t['track']} ({a} in {c}): {n2} rows of the target track and {n1} rows of the defective "
        f"library made unreadable; members kept {kept} (of them {own} of {c}), dropped {dropped}: "
        f"{','.join(gone)}\n")
    print((d / "prep.txt").read_text().strip(), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
