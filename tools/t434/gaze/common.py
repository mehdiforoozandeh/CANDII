"""Shared pieces of the t434 data study ("gaze"): table reading, the cache layout, the transform.

Runs on Fir only (the counts never leave the cluster). Blind rows are dropped at the table read,
so no blind file is ever opened. Chromosomes: chr1, chr8, chr21 (PI rule), chr21 from bin 400,000
(10 Mb) on, because its first ~200 windows are all zero.
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import numpy as np

TABLES = Path(os.environ.get("GAZE_TABLES",
                             "/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34"))
OUT = Path(os.environ.get("GAZE_OUT", "/scratch/mforooz/t434/gaze"))
CACHE = OUT / "cache"
RES = OUT / "out"
FIG = OUT / "fig"
CHROMS = (("chr1", 0), ("chr8", 0), ("chr21", 400_000))
ROLES = ("train", "val")
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rows():
    """Every measurement row a training or validation experiment owns. Blind rows never leave here."""
    return [r for r in read_tsv(TABLES / "measurements.tsv") if r["in_eic"] in ROLES]


def base_rows(rs=None):
    rs = rows() if rs is None else rs
    return [r for r in rs if r["unit"] == "pooled" and r["arm_knob"] == ""]


def rep_rows(rs=None):
    rs = rows() if rs is None else rs
    return [r for r in rs if r["unit"].startswith("br") and r["arm_knob"] == ""]


def read_counts(path, which="counts"):
    """uint32 vector of the study bins of one measurement file (chr1 | chr8 | chr21 from 10 Mb)."""
    import h5py
    p = Path(path[3:])
    if which != "counts":
        p = p.parent / f"{which}.h5"
    with h5py.File(p, "r") as f:
        return np.concatenate([f[c][o:] for c, o in CHROMS])


def meta():
    return json.loads((CACHE / "meta.json").read_text())


def index(group):
    return read_tsv(CACHE / f"{group}.index.tsv")


def mat(group):
    return np.load(CACHE / f"{group}.npy", mmap_mode="r")


def valid():
    return np.load(CACHE / "valid.npy")


def segs():
    """[(chrom, start, stop)] of the cache columns; chr1 is the fit part, the rest the test part."""
    return [tuple(s) for s in meta()["segments"]]


def fit_test_masks():
    v = valid()
    s = segs()
    fit = np.zeros(v.size, bool)
    fit[s[0][1]:s[0][2]] = True
    return fit & v, (~fit) & v


def tr(c, mean):
    """The study transform: arcsinh of the count over the experiment's mean count on valid bins,
    i.e. arcsinh of fold over a uniform library. A stand-in for the challenge's
    arcsinh(-log10 p), which needs a control-based p-value track we do not hold for most rows."""
    return np.arcsinh(np.asarray(c, np.float32) / np.float32(mean))


def pool(c, v, k):
    """Sum counts over windows of k bins; keep windows with at least half the bins valid."""
    n = (c.size // k) * k
    s = (c[:n].astype(np.float64) * v[:n]).reshape(-1, k).sum(1)
    ok = v[:n].reshape(-1, k).mean(1) >= 0.5
    return s, ok


def dump(name, obj):
    RES.mkdir(parents=True, exist_ok=True)
    (RES / name).write_text(json.dumps(obj, indent=1, default=float))


def pearson(a, b):
    a = a - a.mean()
    b = b - b.mean()
    return float(np.dot(a, b) / np.sqrt(np.dot(a, a) * np.dot(b, b) + 1e-30))
