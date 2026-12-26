"""t434 latent_loss: build a chromosome slice of the dataset copy on Solar (exploration only).

    python -m tools.t434.ll_slice --src SRC --like LIKE --dst DST --chroms chr8,chr21 [--pr-chroms chr1]

SRC, LIKE and DST are `.../scratch/mforooz` roots. For every counts.h5 under LIKE (the pilot slice,
which fixes the measurement set), the datasets `--chroms` of the same file under SRC are copied to
DST with their filters and the file attributes; with `--pr-chroms`, pr1.h5 and pr2.h5 of SRC are
sliced to those chromosomes when they exist. The Average file and the measurement-model track table
of LIKE's `t434/` folder are sliced or copied from SRC. Nothing under SRC or LIKE is changed.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py


def slice_file(src: Path, dst: Path, chroms) -> int:
    if dst.is_file():
        return 0
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".tmp")
    with h5py.File(src, "r") as s, h5py.File(tmp, "w") as d:
        for k, v in s.attrs.items():
            d.attrs[k] = v
        for c in chroms:
            if c in s:
                s.copy(c, d)
    tmp.replace(dst)
    return 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True)
    ap.add_argument("--like", required=True)
    ap.add_argument("--dst", required=True)
    ap.add_argument("--chroms", required=True)
    ap.add_argument("--pr-chroms", default="")
    ap.add_argument("--threads", type=int, default=16)
    a = ap.parse_args(argv)
    src, like, dst = Path(a.src), Path(a.like), Path(a.dst)
    chroms = a.chroms.split(",")
    prc = [c for c in a.pr_chroms.split(",") if c]
    jobs = []
    for f in sorted(like.rglob("counts.h5")):
        rel = f.relative_to(like)
        jobs.append((src / rel, dst / rel, chroms))
        for pr in ("pr1.h5", "pr2.h5"):
            if prc and (src / rel.parent / pr).is_file():
                jobs.append((src / rel.parent / pr, dst / rel.parent / pr, prc))
    with ThreadPoolExecutor(a.threads) as ex:
        n = sum(ex.map(lambda j: slice_file(*j), jobs))
    print(f"sliced {n} of {len(jobs)} files", flush=True)
    for f in sorted((like / "t434").rglob("*")):
        if not f.is_file():
            continue
        rel = f.relative_to(like)
        out = dst / rel
        if out.is_file():
            continue
        out.parent.mkdir(parents=True, exist_ok=True)
        if f.suffix == ".h5":                      # the Average: groups per assay, datasets per chrom
            tmp = out.with_suffix(".tmp")
            with h5py.File(src / rel, "r") as s, h5py.File(tmp, "w") as d:
                for k, v in s.attrs.items():
                    d.attrs[k] = v
                for g in s:
                    dg = d.create_group(g)
                    for k, v in s[g].attrs.items():
                        dg.attrs[k] = v
                    for c in chroms:
                        if c in s[g]:
                            s.copy(f"{g}/{c}", dg)
            tmp.replace(out)
        else:
            shutil.copy2(src / rel, out)
        print(f"wrote {out}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
