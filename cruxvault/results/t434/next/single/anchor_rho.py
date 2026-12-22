"""t434 next/single: the height anchor followed by a training-fitted shrink, from the stored sums.

    python anchor_rho.py <rows.tsv of `single collect`> <out rows.tsv>

The `+top` and `+qn` rows give a track the height of an OBSERVED training track. A prediction that
correlates r with the truth has its least squared error at height r x the observed height, so the
anchored track is shrunk about its own mean by the mark group's factor rho: x'' = m + rho (x' - m).
rho is the factor fitted on left-out TRAINING libraries only (lead shrink-train, RESULT.md section
3, file `fit_train_honest.json` on origin/exp/t434-lead-shrink-train): the mean of max(r, 0) over
the group's left-out training libraries. No scored experiment enters it. The shrink is affine, so
its measures are exact from the sums (`tools.t434.proxy.measures`). Adds rows `<source>+rho`
for every source, anchored or not, and writes all rows.
"""
import csv
import sys

from tools.t406 import recipe as T6
from tools.t434 import proxy as PX
from tools.t434 import single as S

RHO_TRAIN = {"sharp active": 0.5653, "broad active": 0.3845, "repressive": 0.2893,
             "accessibility": 0.6754}


def main(argv):
    rows = S.read_tsv(argv[0])
    out = list(rows)
    for r in rows:
        g = T6.TARGET_GROUP.get(r["assay"]) or T6.CLASS_GROUP[r["assay_class"]]
        acc = {k: float(r[k]) for k in S.SUM_KEYS}
        m = PX.measures(acc, slope=RHO_TRAIN[g])
        out.append(dict(r, source=r["source"] + "+rho", mse=m["mse"], r=m["r"], s=m["s"],
                        r2_raw=m["r2_raw"], mse1obs=m.get("mse1obs"), anchor=(r["anchor"] + "+rho").strip("+"),
                        x_top=""))
    # Half anchor: the contrast is moved half way (in log) from the model's own to the reference,
    # x' = m + b^0.5 (x - m), b = reference contrast / own contrast, read back from the stored
    # x_top of the plain row and of its `+top` row. 0.5 is a fixed midpoint, not a fitted value.
    by = {(r["track"], r["source"]): r for r in rows}
    for r in rows:
        top = by.get((r["track"], r["source"] + "+top"))
        if r["anchor"] or top is None:
            continue
        g = T6.TARGET_GROUP.get(r["assay"]) or T6.CLASS_GROUP[r["assay_class"]]
        acc = {k: float(r[k]) for k in S.SUM_KEYS}
        mean = acc["sx"] / acc["n"]
        b = (float(top["x_top"]) - mean) / (float(r["x_top"]) - mean)
        for tag, slope in (("+half", b ** 0.5), ("+half+rho", b ** 0.5 * RHO_TRAIN[g])):
            m = PX.measures(acc, slope=slope)
            out.append(dict(r, source=r["source"] + tag, mse=m["mse"], r=m["r"], s=m["s"],
                            r2_raw=m["r2_raw"], mse1obs=m.get("mse1obs"), anchor=tag.strip("+"),
                            x_top=""))
    S.write_tsv(argv[1], S.COLS, out)


if __name__ == "__main__":
    csv.field_size_limit(10 ** 9)
    main(sys.argv[1:])
