"""Zero-shot baseline: what the neighbor-cell ridge may read for ONE left-out library.

    python zs_ridge_prep.py <tables dir> <source average.h5> <ridge_targets.tsv> <task> <out dir> <cells>

The ridge (tools/t406/xcell_regress.py) takes its cell types and tracks from the member lists of
an average file, and its `Store` refuses every row whose `in_eic` is not `train`. For target
(cell type c, assay a) this writes <out dir>/<track>/:
  measurements.tsv   the original table in which (1) every training row of the OTHER left-out
                     cell types and (2) every training row of the target's own track (c, a) has
                     `in_eic` = `val`. So the ridge cannot open them. The other libraries of c
                     stay readable: they are the inputs that a new cell type brings.
  members.h5         the member lists of the source average (the scored run's average: one base
                     view per training cell type and assay) without the members of the other
                     left-out cell types and without (c, a). Only the lists, `n_cells` and the
                     chromosome lengths are stored; the ridge rebuilds every average from counts
                     and never reads the summed data.
So the fit cell types and the nearest cell types are never left-out cell types, the cross-cell
average holds no left-out cell type, and the target library is unreadable.
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np


def main(argv):
    tables, src, targets, task, out = Path(argv[0]), argv[1], argv[2], int(argv[3]), Path(argv[4])
    left = set(argv[5].split(","))
    tg = list(csv.DictReader(open(targets, encoding="utf-8"), delimiter="\t"))
    if task >= len(tg):
        return 0
    t = tg[task]
    c, a = t["cell"], t["assay"]
    assert c in left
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
                if r["cell"] in left and r["cell"] != c:
                    r = dict(r, in_eic="val"); n1 += 1
                elif r["cell"] == c and r["assay"] == a:
                    r = dict(r, in_eic="val"); n2 += 1
            role[r["measurement_id"]] = (r["in_eic"], r["cell"], r["assay"])
            w.writerow(r)
    assert role[t["measurement_id"]][0] == "val"
    kept = dropped = own = 0
    with h5py.File(src, "r") as f, h5py.File(d / "members.h5", "w") as g:
        for track in f:
            ids = [x.decode() if isinstance(x, bytes) else str(x)
                   for x in np.atleast_1d(f[track].attrs["measurement_ids"])]
            keep = [m for m in ids if role[m][0] == "train"]
            assert all(role[m][1] not in (left - {c}) for m in keep)
            assert not [m for m in keep if role[m][1] == c and role[m][2] == a]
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
    print(f"[ridge_prep] {t['track']} ({a} in {c}): {n1} rows of the other left-out cell types and "
          f"{n2} rows of the target track made unreadable; members kept {kept} (of them {own} of "
          f"{c}), dropped {dropped}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
