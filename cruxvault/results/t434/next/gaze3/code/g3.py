"""gaze3 shared pieces: paths, table reading, chromosome split, transform, small statistics.

Discovery chromosomes: chr1, chr8, chr21 (chr21 from bin 400,000). Confirmation chromosomes
(chosen before any look, opened once in the attack step): chr10, chr19. Blind rows are dropped
at the table read. Layout mirrors tools/t434/gaze/common.py, with one cache folder per chromosome.
"""
import csv, json, os
from pathlib import Path
import numpy as np

EIC = Path("/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34")
TABLES = EIC / "tables_solar"
GENOME = EIC / "root/scratch/mforooz/t434_rebuild_v2/genome"
G = Path("/project/compbio-lab/mfa76/gaze3")
CACHE, ANNOT, OUT, PRED = G / "cache", G / "annot", G / "out", G / "pred"
DISC = ("chr1", "chr8", "chr21")
CONF = ("chr10", "chr19")
OFFSET = {"chr21": 400_000}
ROLES = ("train", "val")
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
LONG = ("H3K9me3", "H3K27me3", "H3K36me3", "H3K79me1", "H3K79me2", "H4K20me1")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rows():
    return [r for r in read_tsv(TABLES / "measurements.tsv") if r["in_eic"] in ROLES]


def base_rows(rs=None):
    rs = rows() if rs is None else rs
    return [r for r in rs if r["unit"] == "pooled" and r["arm_knob"] == ""]


def h5path(r, which="counts"):
    p = Path(r["counts_path"][3:])
    return p if which == "counts" else p.parent / f"{which}.h5"


def index():
    return read_tsv(CACHE / "base.index.tsv")


def meta():
    return json.loads((CACHE / "meta.json").read_text())


def mat(name, chrom):
    return np.load(CACHE / chrom / f"{name}.npy", mmap_mode="r")


def ann(name, chrom):
    return np.load(ANNOT / chrom / f"{name}.npy", mmap_mode="r")


def tr(c, mean):
    return np.arcsinh(np.asarray(c, np.float32) / np.float32(mean))


def pool_sum(x, k):
    n = (x.shape[-1] // k) * k
    return x[..., :n].reshape(*x.shape[:-1], -1, k).sum(-1)


def pearson(a, b):
    a = a - a.mean(); b = b - b.mean()
    return float(np.dot(a, b) / np.sqrt(np.dot(a, a) * np.dot(b, b) + 1e-30))


def dump(name, obj):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(json.dumps(obj, indent=1, default=float))


def boot_ci(v, n=2000, seed=0):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if v.size < 2:
        return [float("nan")] * 2
    r = np.random.default_rng(seed)
    m = v[r.integers(0, v.size, (n, v.size))].mean(1)
    return [float(np.quantile(m, 0.025)), float(np.quantile(m, 0.975))]


def summ(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return {"mean": float(v.mean()) if v.size else None, "median": float(np.median(v)) if v.size else None,
            "n": int(v.size), "ci95": boot_ci(v), "n_pos": int((v > 0).sum())}
