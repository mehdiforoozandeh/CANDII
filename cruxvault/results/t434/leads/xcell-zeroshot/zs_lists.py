"""Zero-shot baseline: the library lists (login node, stdlib only).

    python3 zs_lists.py <tables dir> <calibration libs.tsv> <shrink-train fold0.tsv> <out dir> <cells>

  libs_zs.tsv        every training library of the left-out cell types that has a base view and
                     another assay in its cell type (the calibration lead's library table, role
                     train): target, assay, cell, mark_group, track, run_type
  libs_foldin.tsv    the subset that the library fold also left out (same columns)
  libs_se.tsv        the single-end views (arm `se`) of the paired-end or mixed libraries
  ridge_targets.tsv  track, measurement_id, cell, assay of libs_zs.tsv (tools.t434.fusion ridge)
"""
import csv
import sys
from pathlib import Path

GROUPS = {"repressive": ("H3K27me3", "H3K9me3"),
          "broad_active": ("H3K36me3", "H3K79me2", "H3K79me1", "H4K20me1", "H3K4me1"),
          "accessibility": ("DNase-seq", "ATAC-seq")}


def mark_group(assay):
    for g, a in GROUPS.items():
        if assay in a:
            return g
    return "sharp_active"


def rd(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def main(argv):
    tables, libs, fold, out = Path(argv[0]), argv[1], argv[2], Path(argv[3])
    cells = set(argv[4].split(","))
    meas = {r["measurement_id"]: r for r in rd(tables / "measurements.tsv")}
    out.mkdir(parents=True, exist_ok=True)
    cols = ["target", "assay", "cell", "mark_group", "track", "run_type"]

    def row(mid):
        r = meas[mid]
        assert r["in_eic"] == "train" and r["cell"] in cells, mid
        return {"target": mid, "assay": r["assay"], "cell": r["cell"],
                "mark_group": mark_group(r["assay"]), "track": r["eic_track"],
                "run_type": r["run_type"]}

    def wr(name, rows, c=cols):
        with open(out / name, "w", encoding="utf-8") as fh:
            fh.write("\t".join(c) + "\n")
            for r in rows:
                fh.write("\t".join(r[k] for k in c) + "\n")
        print(name, len(rows))

    zs = sorted((row(l["target"]) for l in rd(libs) if l["role"] == "train" and l["cell"] in cells),
                key=lambda r: (r["cell"], r["assay"]))
    assert len({r["track"] for r in zs}) == len(zs)
    wr("libs_zs.tsv", zs)
    ids = {r["target"] for r in zs}
    fi = [row(l["target"]) for l in rd(fold) if l["cell"] in cells]
    assert all(r["target"] in ids for r in fi)
    wr("libs_foldin.tsv", fi)
    pe = {r["target"].split(".")[0]: r for r in zs if r["run_type"] != "single-ended"}
    se = sorted((row(m) for m, r in meas.items()
                 if r["experiment"] in pe and r["unit"] == "pooled" and r["layer"] == "uniform"
                 and r["arm_knob"] == "se" and r["in_eic"] == "train"),
                key=lambda r: r["track"])
    assert len(se) == len(pe), (len(se), len(pe))
    wr("libs_se.tsv", se)
    wr("ridge_targets.tsv", [{"track": r["track"], "measurement_id": r["target"], "cell": r["cell"],
                              "assay": r["assay"]} for r in zs],
       ["track", "measurement_id", "cell", "assay"])
    by = {}
    for r in zs:
        k = (r["cell"], r["run_type"])
        by[k] = by.get(k, 0) + 1
    print(sorted(by.items()))


if __name__ == "__main__":
    main(sys.argv[1:])
