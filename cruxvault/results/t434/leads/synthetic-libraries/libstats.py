#!/usr/bin/env python
"""Synthetic-libraries lead (t434): per-library statistics, covariate identifiability, mixtures.

No model is read. Training and validation rows only (a blind row is never opened). Pilot
chromosomes chr1, chr8, chr21. Counts are the 25 bp pileup counts of the table's base view
(`<experiment>.pooled.uniform.base`). A "block" is 40 bins (1 kb); only blocks whose 40 bins are
all valid in the genome mask are used.

    python libstats.py --tables T --mask M.h5 --defective D.tsv --out OUT [--pairs 12]

Writes OUT/per_library.tsv   one row per base library: covariates, count statistics, and the
                             enrichment contrast = log2(mean rate in the top 1% of blocks of the
                             leave-one-cell-out training average of the assay / mean rate in the
                             bottom half of its blocks)
       OUT/covariate_id.tsv  how many training libraries a covariate tuple identifies
       OUT/val_covariates.tsv  per validation library: is each covariate value seen in training
       OUT/mix.tsv           count-level mixtures of two training cell types, their depth-matched
                             parents, and enrichment perturbations of one parent
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np

CHROMS = ("chr1", "chr8", "chr21")
POOL = 40
CORE = ("H3K4me3", "H3K27ac", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3", "DNase-seq")
CAT = ("pipeline", "pipeline_version", "lab", "platform", "antibody", "donor")
NUM = ("run_type", "read_length", "dedup", "mapq_threshold")
CONTROL = "chipseq-control"


def load_valid(mask_path, sizes):
    """chrom -> bool [n_blocks] of fully valid 1 kb blocks, and the number of bins used."""
    out = {}
    with h5py.File(mask_path, "r") as f:
        for c in CHROMS:
            n = sizes[c] // POOL * POOL
            if c in f:
                m = np.asarray(f[c][:n]).astype(bool)
                if m.shape[0] < n:
                    m = np.concatenate([m, np.zeros(n - m.shape[0], bool)])
            else:
                m = np.ones(n, bool)
            frac = float(m.mean())
            print(f"[mask] {c} bins {n} valid share {frac:.4f}", flush=True)
            if frac < 0.5:
                raise SystemExit(f"mask of {c} marks {frac:.3f} valid; check its meaning")
            out[c] = m.reshape(-1, POOL).all(1)
    return out


def read_blocks(row, valid, which="counts"):
    """int32 [NB, 40]: the valid blocks of the three chromosomes."""
    p = row["counts_path"]
    assert p.startswith("h5:"), p
    p = Path(p[3:])
    if which != "counts":
        p = p.parent / f"{which}.h5"
    parts = []
    with h5py.File(p, "r") as f:
        for c in CHROMS:
            v = valid[c]
            n = v.shape[0] * POOL
            d = f[c]
            x = np.zeros(n, np.int32)
            e = min(n, d.shape[0])
            x[:e] = d[:e]
            parts.append(x.reshape(-1, POOL)[v])
    return np.concatenate(parts)


def top_share(flat, q):
    n = flat.shape[0]
    k = max(1, int(round(q * n)))
    part = np.partition(flat, n - k)
    return float(part[n - k:].sum() / max(flat.sum(), 1e-12)), float(part[n - k])


def stats(X):
    """Count statistics of one library ([NB, 40] counts)."""
    flat = X.reshape(-1).astype(np.float64)
    tot = flat.sum()
    x1 = X.sum(1).astype(np.float64)
    m25, m1 = flat.mean(), x1.mean()
    s25, _ = top_share(flat, 0.01)
    _, q999_25 = top_share(flat, 0.001)
    s1, q99_1 = top_share(x1, 0.01)
    s5, _ = top_share(x1, 0.05)
    _, q999_1 = top_share(x1, 0.001)
    l = np.log1p(x1 / max(m1, 1e-12))
    a, b = l[:-10] - l.mean(), l[10:] - l.mean()
    acf = float((a * b).mean() / max(l.var(), 1e-12))
    return {"reads_pilot": tot, "zero_frac25": float((flat == 0).mean()), "top1_share25": s25,
            "q999_over_mean25": q999_25 / max(m25, 1e-12), "top1_share1k": s1,
            "top5_share1k": s5, "q99_over_mean1k": q99_1 / max(m1, 1e-12),
            "q999_over_mean1k": q999_1 / max(m1, 1e-12),
            "median_over_mean1k": float(np.median(x1) / max(m1, 1e-12)), "acf10k": acf}


def contrast(z, A):
    """Enrichment of the mean-1 block rate z against a mean-1 reference profile A."""
    hi = A >= np.quantile(A, 0.99)
    lo = A <= np.median(A)
    pk, bg = float(z[hi].mean()), float(z[lo].mean())
    cov = float(((z - z.mean()) * (A - A.mean())).mean())
    la, lz = np.log1p(A), np.log1p(z)
    r = float(np.corrcoef(la, lz)[0, 1])
    return {"contrast_log2": math.log2(max(pk, 1e-9) / max(bg, 1e-9)), "peak_level": pk,
            "bg_level": bg, "slope_k": cov / max(float(A.var()), 1e-12), "r_log_avg": r}


def ks(a, b, grid):
    return float(np.max(np.abs(np.searchsorted(np.sort(a), grid, side="right") / a.shape[0]
                               - np.searchsorted(np.sort(b), grid, side="right") / b.shape[0])))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", required=True)
    ap.add_argument("--mask", required=True)
    ap.add_argument("--defective", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pairs", type=int, default=12)
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    T = Path(a.tables)
    rows = list(csv.DictReader(open(T / "measurements.tsv"), delimiter="\t"))
    bad = {r["measurement_id"] for r in csv.DictReader(open(a.defective), delimiter="\t")}
    rows = [r for r in rows if r["in_eic"] in ("train", "val")]          # never a blind row
    base = [r for r in rows if r["measurement_id"].endswith(".pooled.uniform.base")
            and r["counts_path"].startswith("h5:")]
    if a.limit:
        base = base[: a.limit]
    print(f"[rows] train+val rows {len(rows)} base libraries {len(base)} "
          f"train {sum(r['in_eic'] == 'train' for r in base)} val {sum(r['in_eic'] == 'val' for r in base)}",
          flush=True)

    # ---------------------------------------------------------------- covariate identifiability
    tr_all = [r for r in rows if r["in_eic"] == "train" and r["measurement_id"] not in bad]

    def tup(r, cols):
        return tuple(r[c] for c in cols)
    idrows = []
    for name, cols in (("categorical ids (pipeline, version, lab, platform, antibody, donor)", CAT),
                       ("categorical ids + run type, read length, dedup, MAPQ", CAT + NUM),
                       ("donor", ("donor",)), ("antibody", ("antibody",)), ("lab", ("lab",)),
                       ("lab + donor", ("lab", "donor")), ("platform", ("platform",))):
        g = defaultdict(set)
        for r in tr_all:
            g[(r["assay"],) + tup(r, cols)].add(r["experiment"])
        exps = {(r["assay"], r["experiment"]) for r in tr_all}
        uniq = sum(1 for v in g.values() if len(v) == 1)
        sizes = [len(v) for v in g.values() for _ in v]
        idrows.append({"key": "assay + " + name, "training_libraries": len(exps),
                       "distinct_keys": len(g), "libraries_identified_uniquely": uniq,
                       "share_unique": uniq / len(exps),
                       "median_libraries_per_key": float(np.median(sizes))})
    # depth: the fractional part of log2 depth survives the pseudoreplicate half and the depth views
    tb = [r for r in base if r["in_eic"] == "train" and r["measurement_id"] not in bad]
    by = defaultdict(list)
    for r in tb:
        if r["depth_reads"]:
            by[r["assay"]].append(math.log2(float(r["depth_reads"])))
    gaps, gaps_frac = [], []
    for v in by.values():
        if len(v) < 2:
            continue
        v = np.sort(np.array(v))
        d = np.diff(v)
        gaps += list(np.minimum(np.r_[d, np.inf], np.r_[np.inf, d]))
        fr = np.sort(v % 1.0)
        df = np.diff(np.r_[fr, fr[0] + 1.0])
        gaps_frac += list(np.minimum(df, np.roll(df, 1)))
    gaps, gaps_frac = np.array(gaps), np.array(gaps_frac)
    for nm, g_ in (("log2 depth, gap to the nearest training library of the assay", gaps),
                   ("fractional part of log2 depth, same gap", gaps_frac)):
        idrows.append({"key": nm, "training_libraries": int(g_.shape[0]), "distinct_keys": "",
                       "libraries_identified_uniquely": int((g_ > 0.02).sum()),
                       "share_unique": float((g_ > 0.02).mean()),
                       "median_libraries_per_key": float(np.median(g_))})
    with open(out / "covariate_id.tsv", "w") as f:
        w = csv.DictWriter(f, list(idrows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(idrows)
    seen = {c: {r[c] for r in tr_all} for c in CAT + NUM}
    seen_assay = {c: {(r["assay"], r[c]) for r in tr_all} for c in CAT + NUM}
    seen_cell = {c: {(r["cell"], r[c]) for r in tr_all} for c in CAT}
    tup_assay = {(r["assay"],) + tup(r, CAT + NUM) for r in tr_all}
    dr = defaultdict(list)
    for r in tb:
        if r["depth_reads"]:
            dr[r["assay"]].append(math.log2(float(r["depth_reads"])))
    with open(out / "val_covariates.tsv", "w") as f:
        cols = (["measurement_id", "assay", "cell"] + [f"{c}_seen_any" for c in CAT + NUM]
                + [f"{c}_seen_in_assay" for c in CAT + NUM] + [f"{c}_seen_in_cell" for c in CAT]
                + ["full_tuple_seen_in_assay", "log2_depth", "train_depth_min", "train_depth_max",
                   "depth_in_train_range"])
        f.write("\t".join(cols) + "\n")
        for r in base:
            if r["in_eic"] != "val":
                continue
            d = math.log2(float(r["depth_reads"])) if r["depth_reads"] else float("nan")
            v = dr.get(r["assay"], [float("nan")])
            vals = ([r["measurement_id"], r["assay"], r["cell"]]
                    + [int(r[c] in seen[c]) for c in CAT + NUM]
                    + [int((r["assay"], r[c]) in seen_assay[c]) for c in CAT + NUM]
                    + [int((r["cell"], r[c]) in seen_cell[c]) for c in CAT]
                    + [int((r["assay"],) + tup(r, CAT + NUM) in tup_assay), f"{d:.4f}",
                       f"{min(v):.4f}", f"{max(v):.4f}", int(min(v) <= d <= max(v))])
            f.write("\t".join(str(x) for x in vals) + "\n")
    print("[covariates] written", flush=True)

    # ---------------------------------------------------------------- per-library statistics
    with h5py.File(base[0]["counts_path"][3:], "r") as f0:      # bins per chromosome
        sizes = {c: int(f0[c].shape[0]) for c in CHROMS}
    valid = load_valid(a.mask, sizes)
    Z, S, t0 = {}, {}, time.time()
    for i, r in enumerate(base):
        X = read_blocks(r, valid)
        S[r["measurement_id"]] = stats(X)
        x1 = X.sum(1).astype(np.float64)
        Z[r["measurement_id"]] = (x1 / max(x1.mean(), 1e-12)).astype(np.float32)
        if i % 25 == 0:
            print(f"[read] {i} of {len(base)} {time.time() - t0:.0f} s", flush=True)
    train = [r for r in base if r["in_eic"] == "train" and r["measurement_id"] not in bad]
    by_assay = defaultdict(list)
    for r in train:
        by_assay[r["assay"]].append(r)

    def average(assay, drop_cells=()):
        ms = [r["measurement_id"] for r in by_assay.get(assay, []) if r["cell"] not in drop_cells]
        if not ms:
            return None, 0
        return np.mean([Z[m] for m in ms], axis=0, dtype=np.float64), len(ms)
    cols = (["measurement_id", "experiment", "assay", "assay_class", "cell", "in_eic", "defective",
             "depth_reads", "run_type", "read_length", "lab", "platform", "antibody", "donor",
             "pipeline_version", "nsc", "rsc", "frag_len", "n_train_other"]
            + list(next(iter(S.values()))) + ["contrast_log2", "peak_level", "bg_level", "slope_k",
                                              "r_log_avg"])
    with open(out / "per_library.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in base:
            m = r["measurement_id"]
            A, n = average(r["assay"], (r["cell"],) if r["in_eic"] == "train" else ())
            c = contrast(Z[m].astype(np.float64), A) if n >= 1 else {}
            d = {**{k: r.get(k, "") for k in cols}, "defective": int(m in bad), "n_train_other": n,
                 **S[m], **c}
            f.write("\t".join(f"{d[k]:.6g}" if isinstance(d.get(k), float) else str(d.get(k, ""))
                              for k in cols) + "\n")
    print("[per_library] written", flush=True)

    # ---------------------------------------------------------------- mixtures and perturbations
    rng = np.random.default_rng(434)
    bavg, _ = average(CONTROL)
    mrows = []

    def record(assay, pair, kind, X, A, others, extra=None):
        x1 = X.sum(1).astype(np.float64)
        z = x1 / max(x1.mean(), 1e-12)
        grid = np.quantile(np.concatenate([Z[o] for o in others]), np.linspace(0.5, 0.9995, 60))
        d = {"assay": assay, "pair": pair, "kind": kind, **stats(X), **contrast(z, A),
             "ks1k_vs_real_median": float(np.median([ks(z, Z[o], grid) for o in others]))}
        d.update(extra or {})
        mrows.append(d)
    for assay in CORE:
        libs = by_assay.get(assay, [])
        if len(libs) < 6:
            continue
        done, tries = 0, 0
        while done < a.pairs and tries < 200:
            tries += 1
            i, j = rng.choice(len(libs), 2, replace=False)
            ri, rj = libs[i], libs[j]
            if ri["cell"] == rj["cell"]:
                continue
            A, n = average(assay, (ri["cell"], rj["cell"]))
            others = [r["measurement_id"] for r in libs if r["cell"] not in (ri["cell"], rj["cell"])]
            others = list(rng.choice(others, min(8, len(others)), replace=False))
            Xi, Xj = read_blocks(ri, valid), read_blocks(rj, valid)
            ti, tj = float(Xi.sum()), float(Xj.sum())
            D = min(ti, tj)
            pair = f"{ri['cell']}+{rj['cell']}"
            ex = {"depth_pilot": D, "lib_a": ri["measurement_id"], "lib_b": rj["measurement_id"],
                  "r_log_parents": float(np.corrcoef(np.log1p(Z[ri["measurement_id"]]),
                                                     np.log1p(Z[rj["measurement_id"]]))[0, 1])}
            Pi = rng.binomial(Xi, D / ti)
            Pj = rng.binomial(Xj, D / tj)
            record(assay, pair, "parent_a", Pi, A, others, ex)
            record(assay, pair, "parent_b", Pj, A, others, ex)
            for w in (0.5, 0.25):
                M = rng.binomial(Xi, w * D / ti) + rng.binomial(Xj, (1 - w) * D / tj)
                record(assay, pair, f"mix_{w}", M, A, others, ex)
            # enrichment perturbations of parent a, at the same depth D
            if bavg is not None:
                for rho in (0.25, 0.5):          # reads replaced by a smooth background
                    lam = rho * D / (Pi.shape[0] * POOL) * bavg
                    Y = rng.binomial(Pi, 1 - rho) + rng.poisson(lam[:, None], Pi.shape)
                    record(assay, pair, f"a_background_{rho}", Y, A, others, ex)
            for g in (0.5, 1.0):                 # reads kept in proportion to the assay average
                p = np.clip((A / np.quantile(A, 0.99)) ** g, 0.0, 1.0)
                Y = rng.binomial(Pi, p[:, None] * np.ones((1, POOL)))
                record(assay, pair, f"a_average_thin_{g}", Y, A, others, ex)
            done += 1
            print(f"[mix] {assay} {done} {pair} {time.time() - t0:.0f} s", flush=True)
    cols = list(mrows[0])
    with open(out / "mix.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for d in mrows:
            f.write("\t".join(f"{d[k]:.6g}" if isinstance(d[k], float) else str(d[k])
                              for k in cols) + "\n")
    print(f"[done] {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
