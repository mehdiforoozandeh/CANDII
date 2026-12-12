"""t409 neighbour tables for the cross-cell context (`tools/minicandi/cross_cell.py`).

    python -m tools.t409.neighbors corr --tables DIR --out corr.tsv [--chrom chr21]
        -> m1, m2, assay, r: Pearson r of log1p(counts x 1e6 / depth_reads) on --chrom between every
           two training base views (`OnionDataset.train_base`) of one assay, m1 < m2. Only training
           rows are read.
    python -m tools.t409.neighbors ontology --cells cell_ontology.tsv --out ontology.tsv
        -> cell, other, score: the cell pairs that are close enough, both directions.

Ontology closeness (PI's ontology-nearest pool, 2026-12-08). Each cell has one ENCODE biosample
term (cruxvault/results/t409/cell_ontology.tsv, read from the ENCODE portal per experiment) with its
organ, system and cell slims (ENCODE's coarse ontology groupings). Two cells are close enough when
they share at least one organ slim. Their score is the Jaccard index of their slim sets, each slim
tagged by its kind (organ, system, cell), so a cell slim never matches an organ slim of the same
name. Two cells with the same term score 1.
"""
from __future__ import annotations

import argparse
import csv
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

SLIM_KINDS = ("organ_slims", "system_slims", "cell_slims")


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, cols, rows) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")


def pearson(x, y) -> float:
    x = x - x.mean()
    y = y - y.mean()
    d = float(np.sqrt((x * x).sum() * (y * y).sum()))
    return float((x * y).sum() / d) if d > 0 else float("nan")


# ------------------------------------------------------------------------------- ontology
def slim_set(row: dict) -> set:
    return {f"{k}:{s}" for k in SLIM_KINDS for s in row.get(k, "").split(";") if s}


def ontology_pairs(cells: list[dict]) -> list[dict]:
    by = {r["cell"]: r for r in cells}
    if len(by) != len(cells):
        raise SystemExit("cell_ontology: a cell is listed twice")
    out = []
    for a, b in combinations(sorted(by), 2):
        ra, rb = by[a], by[b]
        organs = lambda r: {s for s in r.get("organ_slims", "").split(";") if s}   # noqa: E731
        same = ra["term_id"] == rb["term_id"]
        if not same and not organs(ra) & organs(rb):
            continue
        sa, sb = slim_set(ra), slim_set(rb)
        score = 1.0 if same else len(sa & sb) / len(sa | sb)
        for c, o in ((a, b), (b, a)):
            out.append({"cell": c, "other": o, "score": f"{score:.6f}"})
    return out


def cmd_ontology(a) -> None:
    rows = ontology_pairs(read_tsv(a.cells))
    write_tsv(a.out, ("cell", "other", "score"), rows)
    print(f"{len(rows) // 2} close pairs -> {a.out}")


# ------------------------------------------------------------------------------- correlation
def corr_rows(ds, chrom: str) -> list[dict]:
    """Pairwise r per assay over `ds.train_base` (training base views only)."""
    by_assay: dict[str, list[str]] = {}
    for (c, assay), m in sorted(ds.train_base.items()):
        by_assay.setdefault(assay, []).append(m)
    L = int(ds.n_bins[chrom])
    out = []
    for assay, mids in sorted(by_assay.items()):
        x = {}
        for m in mids:
            r = ds._rate(m, chrom, 0, L)
            if r is not None:
                x[m] = np.log1p(r)
        for m1, m2 in combinations(sorted(x), 2):
            out.append({"m1": m1, "m2": m2, "assay": assay,
                        "r": f"{pearson(x[m1], x[m2]):.6f}"})
        print(f"{assay}: {len(x)} tracks", flush=True)
    return out


def cmd_corr(a) -> None:
    from minicandi.dataset import OnionDataset
    ds = OnionDataset(a.tables, "train", {"context_bins": 1})
    rows = corr_rows(ds, a.chrom)
    write_tsv(a.out, ("m1", "m2", "assay", "r"), rows)
    print(f"{len(rows)} pairs -> {a.out}")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("corr")
    c.add_argument("--tables", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--chrom", default="chr21")
    o = sub.add_parser("ontology")
    o.add_argument("--cells", required=True)
    o.add_argument("--out", required=True)
    a = p.parse_args(argv)
    {"corr": cmd_corr, "ontology": cmd_ontology}[a.cmd](a)


if __name__ == "__main__":
    main()
