#!/usr/bin/env python
"""Strength-targets lead (t434): the per-library table that `target_strength_draw` reads.

    python strength_stats.py rows  --tables T --mask M.h5 --out D --task i --n-tasks k
    python strength_stats.py merge --out D --average-h5 A.h5 --mask M.h5 --stats S.tsv

`rows` reads every training row of the tables that is not a control (mode train of the dataset
never reads another role) on chr1, chr8 and chr21, valid bins only, and writes D/part_<i>.tsv:
  mean_counts   mean count per 25 bp bin of `counts.h5`
  mean_pr1      the same for the `pr1` half
  q99_pr1       99th percentile of the pr1 half smoothed over 40 bins (1 kb)
  kept_e<e>     share of the pr2 reads kept by the upward transform at exponent e
                (`dataset.strength_keep_prob`, the same function the dataset applies)
`merge` joins the parts and adds the header line `# control_rate_mean=<x>`: the mean over the
same bins of the control track of the training average (rate per million reads).
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import h5py
import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))
from minicandi import dataset as D  # noqa: E402

CHROMS = ("chr1", "chr8", "chr21")
CONTROL = "chipseq-control"
SMOOTH = int(D.STRENGTH_DEFAULTS["smooth_bins"])


def valid_mask(mask_path, chroms=None) -> dict:
    out = {}
    with h5py.File(mask_path, "r") as f:
        for c in chroms or CHROMS:
            out[c] = np.asarray(f[c][:]).astype(bool)
    return out


def read_chrom(path: Path, chrom: str, n: int) -> np.ndarray:
    with h5py.File(path, "r") as f:
        d = f[chrom]
        x = np.zeros(n, np.int64)
        e = min(n, d.shape[0])
        x[:e] = d[:e]
    return x


def row_stats(row: dict, valid: dict) -> dict:
    base = Path(row["counts_path"][3:])
    tot = {"counts": 0.0, "pr1": 0.0, "pr2": 0.0}
    nbins, smooth_all, parts = 0, [], []
    for c in valid:
        v = valid[c]
        n = v.shape[0]
        cnt = read_chrom(base, c, n)
        pr1 = read_chrom(base.parent / "pr1.h5", c, n)
        pr2 = read_chrom(base.parent / "pr2.h5", c, n)
        tot["counts"] += float(cnt[v].sum())
        tot["pr1"] += float(pr1[v].sum())
        tot["pr2"] += float(pr2[v].sum())
        nbins += int(v.sum())
        smooth_all.append(D.boxcar_mean(pr1, SMOOTH)[v][::SMOOTH])
        parts.append((pr1, pr2, v))
    mean_pr1 = tot["pr1"] / nbins
    q99 = float(np.quantile(np.concatenate(smooth_all), 0.99))
    out = {"measurement_id": row["measurement_id"], "mean_counts": tot["counts"] / nbins,
           "mean_pr1": mean_pr1, "q99_pr1": q99}
    for e in D.STRENGTH_E_GRID:
        kept = sum(float((pr2[v] * D.strength_keep_prob(pr1, q99, mean_pr1, e, SMOOTH)[v]).sum())
                   for pr1, pr2, v in parts)
        out[f"kept_e{e:g}"] = kept / max(tot["pr2"], 1e-12)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("rows", "merge"))
    ap.add_argument("--tables")
    ap.add_argument("--mask", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--task", type=int, default=0)
    ap.add_argument("--n-tasks", type=int, default=1)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--average-h5")
    ap.add_argument("--stats")
    ap.add_argument("--chroms", default=",".join(CHROMS))
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    valid = valid_mask(a.mask, a.chroms.split(","))
    cols = D.STRENGTH_STATS_COLUMNS
    if a.mode == "rows":
        rows = [r for r in csv.DictReader(open(Path(a.tables) / "measurements.tsv"), delimiter="\t")
                if r["in_eic"] == "train" and r["assay"] != CONTROL]
        rows = sorted(rows, key=lambda r: r["measurement_id"])[a.task::a.n_tasks]
        if a.limit:
            rows = rows[: a.limit]
        t0 = time.time()
        with open(out / f"part_{a.task}.tsv.tmp", "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for i, r in enumerate(rows):
                s = row_stats(r, valid)
                fh.write("\t".join(str(s[c]) if c == "measurement_id" else f"{s[c]:.8g}"
                                   for c in cols) + "\n")
                if i % 20 == 0:
                    print(f"[stats] {i} of {len(rows)} {time.time() - t0:.0f} s", flush=True)
        (out / f"part_{a.task}.tsv.tmp").rename(out / f"part_{a.task}.tsv")
        print(f"[stats] done {len(rows)} rows {time.time() - t0:.0f} s", flush=True)
        return 0
    tot, nb = 0.0, 0
    with h5py.File(a.average_h5, "r") as f:
        g = f[CONTROL]
        n_cells = int(g.attrs["n_cells"])
        for c in valid:
            v = valid[c]
            x = np.zeros(v.shape[0], np.float64)
            e = min(v.shape[0], g[c].shape[0])
            x[:e] = g[c][:e]
            tot += float(x[v].sum()) / n_cells
            nb += int(v.sum())
    lines = []
    for p in sorted(out.glob("part_*.tsv")):
        body = p.read_text().splitlines()
        assert tuple(body[0].split("\t")) == cols, p
        lines += body[1:]
    with open(a.stats, "w") as fh:
        fh.write("# roles_read=train\n")
        fh.write(f"# chroms={','.join(valid)}\n")
        fh.write(f"# control_rate_mean={tot / nb:.8g}\n")
        fh.write("\t".join(cols) + "\n")
        fh.write("\n".join(sorted(lines)) + "\n")
    print(f"[stats] merged {len(lines)} rows; control_rate_mean {tot / nb:.6g}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
