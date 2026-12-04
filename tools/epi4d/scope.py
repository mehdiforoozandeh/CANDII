"""Epi4D scope tables: the unit-table selection, the 3+ panel-assay filter and the greedy cap of 3.

The selection and the cap are the logic of cruxvault/results/t399/recount/recount.py (decision rows 1,
2, A6, A12), with one change (decision A22): panel assays with a BAM, one row per read-set component
(stable sort by source, so ENCODE is kept before EpiATLAS, then by uid; the recount's unstable sort made
the kept row depend on row order), cell types with 3 or more non-control panel assays, then at
most 3 measurements per cell type x assay, picked greedily for covariate spread (lab, run type, read
length bin, donor, source; ties by uid).

    PYTHONPATH=tools python -m epi4d.scope --survey-root <SURVEY> --out configs/epi4d_v1

The command refuses to run when an input's sha256 differs from <out>/inputs_pin.tsv. It asserts the
stage counts (exit 1 on a mismatch, also under python -O) and the cell-type and pair counts, and reports the uid difference against the t399
<SURVEY>/scope_capped.tsv.
It writes <out>/measurements.tsv and <out>/assays.tsv, and, with --results, stage_counts.tsv.
"""
from __future__ import annotations

import argparse
import hashlib
import re
import sys
from pathlib import Path

import pandas as pd

# The 11 histone marks of the panel; with DNase-seq, ATAC-seq, CTCF and POLR2A they are the 15 panel
# assays. `control` is the 16th assay value.
MARKS = {"H3K4me1", "H3K4me3", "H3K27ac", "H3K27me3", "H3K36me3", "H3K9me3", "H3K4me2", "H3K9ac",
         "H3K79me2", "H2AFZ", "H4K20me1"}
# ENCODE histone standards: narrow and broad marks.
NARROW = {"H3K4me2", "H3K4me3", "H3K9ac", "H3K27ac", "H2AFZ"}
CAP_KEYS = ["lab", "layout", "rl_bin", "donor", "source"]

# Counts under the deterministic component dedup (decision A22). The t399 recount gave 12,140 / 5,420 /
# 2,828 with an unstable sort; see cruxvault/results/t405/scope/SCOPE.md.
EXPECT = {"candidate": 13355, "panel": 13214, "three_plus": 12141, "capped": 5421,
          "cell_types": 330, "pairs": 2829, "assays": 16}

MEAS_COLS = ["measurement_id", "uid", "source", "accession", "cell_key", "assay", "assay_class",
             "lab", "project", "donor", "run_type", "read_length", "rl_bin", "component"]
ASSAY_COLS = ["assay", "assay_class", "pipeline", "mapq", "multimapping", "filter_chrs",
              "tn5_shift", "ext_shift", "ext_extsize"]
PIN_COLS = ["path", "bytes", "sha256", "authority"]


# Unit-table builder functions (cruxvault/results/t399/scripts/build_units.py), kept verbatim.
def cell_key(x):
    return re.sub(r"[^a-z0-9]", "", x.lower())


def rl_bin(x):
    if x is None:
        return "unknown"
    for hi, lab in [(36, "<=36"), (50, "37-50"), (75, "51-75"), (100, "76-100"),
                    (150, "101-150")]:
        if x <= hi:
            return lab
    return ">150"


def assay_group(a):
    if a in ("DNase-seq", "ATAC-seq"):
        return "accessibility"
    if a in ("CTCF", "POLR2A"):
        return a
    if a == "control":
        return "control"
    if a == "RNA-seq":
        return "RNA-seq"
    return "histone"


def assay_class(a: str) -> str:
    """DESIGN.md section 1: narrow histone, broad histone, TF, accessibility, control."""
    g = assay_group(a)
    if g == "histone":
        return "narrow_histone" if a in NARROW else "broad_histone"
    if g in ("CTCF", "POLR2A"):
        return "TF"
    return g


def measurement_id(uid: str) -> str:
    """Pinned rule (plan, Pinned interfaces): uid with | -> ., plus .pooled; other chars -> _."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", uid.replace("|", ".") + ".pooled")


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_units(path) -> pd.DataFrame:
    # Same read as recount.py: dtype str with pandas' default NA handling.
    return pd.read_csv(path, sep="\t", dtype=str)


def _stages(units: pd.DataFrame):
    U = units.copy()
    if U.candidate.dtype != bool:
        U["candidate"] = U.candidate == "True"
    A = U[(U.status == "bam") & (U.candidate | (U.assay_group == "control")) & (U.assay_group != "RNA-seq")]
    A = A.sort_values(["source", "uid"], kind="stable").drop_duplicates("component")
    B = U[U.status == "bam"].copy()
    B = B[(B.assay.isin(MARKS)) | (B.assay_group.isin(["accessibility", "CTCF", "POLR2A", "control"]))]
    B["a"] = B.assay.where(B.assay_group != "control", "control")
    B = B.sort_values(["source", "uid"], kind="stable").drop_duplicates("component")
    na = B[B.a != "control"].groupby("cell_key").a.nunique()
    S = B[B.cell_key.isin(na[na >= 3].index)].copy()
    return A, B, S


def select(units_df: pd.DataFrame) -> pd.DataFrame:
    """Panel assays with a BAM, one row per component, cell types with 3+ non-control panel assays.
    Adds column `a` (the assay, or `control`)."""
    return _stages(units_df)[2]


def greedy_cap(df: pd.DataFrame, cap: int = 3) -> pd.DataFrame:
    """At most `cap` rows per (cell_key, a), picked greedily for spread over CAP_KEYS; ties by uid."""
    keep = []
    for _, g in df.sort_values("uid").groupby(["cell_key", "a"], sort=True):
        if len(g) <= cap:
            keep += list(g.uid)
            continue
        rows = g.to_dict("records")
        seen = {k: set() for k in CAP_KEYS}
        picked = []
        while len(picked) < cap:
            best = max((r for r in rows if r["uid"] not in picked),
                       key=lambda r: (tuple(r[k] not in seen[k] for k in CAP_KEYS),
                                      [-ord(c) for c in r["uid"]]))
            picked.append(best["uid"])
            for k in CAP_KEYS:
                seen[k].add(best[k])
        keep += picked
    return df[df.uid.isin(keep)].copy()


def _rl(x) -> str:
    if pd.isna(x):
        return "unknown"
    v = float(x)
    return str(int(v)) if v.is_integer() else str(v)


def measurements_table(K: pd.DataFrame) -> pd.DataFrame:
    M = pd.DataFrame({
        "measurement_id": K.uid.map(measurement_id),
        "uid": K.uid, "source": K.source, "accession": K.exp_id, "cell_key": K.cell_key,
        "assay": K.a, "assay_class": K.a.map(assay_class),
        "lab": K.lab, "project": K.project, "donor": K.donor, "run_type": K.layout,
        "read_length": K.read_length.map(_rl), "rl_bin": K.rl_bin, "component": K.component,
    })
    M = M.fillna("unknown")
    _gate(M.measurement_id.is_unique, "measurement_id not unique")
    _gate(M.measurement_id.str.fullmatch(r"[A-Za-z0-9._-]+").all(), "measurement_id has a bad character")
    return M.sort_values("measurement_id").reset_index(drop=True)[MEAS_COLS]


def assays_table(assays) -> pd.DataFrame:
    """Counting parameters per assay: pilot_run.py docstring and SPEC.md section 4."""
    rows = []
    for a in assays:
        c = assay_class(a)
        if a == "ATAC-seq":
            r = ("atac-seq-pipeline", 30, 4, "chrM", 1, -75, "150")
        elif a == "DNase-seq":
            r = ("dnase-seq-pipeline", 10, 0, "chrM,chrEBV", 0, -75, "150")
        else:  # histone, TF and control ChIP-seq
            r = ("chip-seq-pipeline2", 30, 0, "none", 0, 0, "fraglen")
        rows.append((a, c) + r)
    return pd.DataFrame(rows, columns=ASSAY_COLS).sort_values("assay").reset_index(drop=True)


def stage_counts(A, B, S, K) -> pd.DataFrame:
    rows = [("stage", "candidate", len(A)), ("stage", "panel", len(B)),
            ("stage", "three_plus", len(S)), ("stage", "capped", len(K)),
            ("capped", "cell_types", K.cell_key.nunique()),
            ("capped", "pairs", K.groupby(["cell_key", "a"]).ngroups),
            ("capped", "assays", K.a.nunique()),
            ("three_plus", "cell_types", S.cell_key.nunique()),
            ("three_plus", "pairs", S.groupby(["cell_key", "a"]).ngroups)]
    for col, sec in [("source", "capped_by_source"), ("layout", "capped_by_run_type")]:
        for k, n in sorted(K[col].value_counts().items()):
            rows.append((sec, k, n))
    for k, n in sorted(K.a.map(assay_class).value_counts().items()):
        rows.append(("capped_by_assay_class", k, n))
    return pd.DataFrame(rows, columns=["section", "name", "n"])


REQUIRED_PINS = ("work/units.tsv", "scope_capped.tsv")


def _gate(ok, msg: str) -> None:
    """Explicit check that survives python -O: exit nonzero with a message."""
    if not ok:
        sys.exit(f"gate failed: {msg}")


def check_pins(survey_root: Path, pin_path: Path) -> None:
    P = pd.read_csv(pin_path, sep="\t", dtype=str, keep_default_na=False)
    if list(P.columns) != PIN_COLS:
        sys.exit(f"refuse: bad pin columns {list(P.columns)} in {pin_path}")
    missing = [p for p in REQUIRED_PINS if p not in set(P.path)]
    if missing:
        sys.exit(f"refuse: {pin_path} has no pin row for {missing}")
    for r in P.itertuples():
        f = survey_root / r.path
        got = sha256_file(f)
        if got != r.sha256 or str(f.stat().st_size) != r.bytes:
            sys.exit(f"refuse: {f} sha256 {got} bytes {f.stat().st_size} differ from pin "
                     f"{r.sha256} {r.bytes} (authority {r.authority})")


def _write(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, sep="\t", index=False, lineterminator="\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m epi4d.scope")
    ap.add_argument("--survey-root", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--results", type=Path, default=None,
                    help="directory for stage_counts.tsv (e.g. cruxvault/results/t405/scope)")
    a = ap.parse_args(argv)
    check_pins(a.survey_root, a.out / "inputs_pin.tsv")
    A, B, S = _stages(read_units(a.survey_root / "work" / "units.tsv"))
    K = greedy_cap(S, cap=3)
    got = {"candidate": len(A), "panel": len(B), "three_plus": len(S), "capped": len(K),
           "cell_types": K.cell_key.nunique(), "pairs": S.groupby(["cell_key", "a"]).ngroups,
           "assays": K.a.nunique()}
    _gate(got == EXPECT, f"counts {got} != {EXPECT}")
    ref = pd.read_csv(a.survey_root / "scope_capped.tsv", sep="\t", dtype=str, usecols=["uid"])
    n_in, n_out = len(set(K.uid) - set(ref.uid)), len(set(ref.uid) - set(K.uid))
    M = measurements_table(K)
    _gate(M.groupby(["cell_key", "assay"]).size().max() <= 3, "a cell type x assay has more than 3 rows")
    _write(M, a.out / "measurements.tsv")
    _write(assays_table(sorted(K.a.unique())), a.out / "assays.tsv")
    if a.results is not None:
        a.results.mkdir(parents=True, exist_ok=True)
        sc = stage_counts(A, B, S, K)
        sc.loc[len(sc)] = ("vs_t399_scope_capped", "in_new_not_t399", n_in)
        sc.loc[len(sc)] = ("vs_t399_scope_capped", "in_t399_not_new", n_out)
        _write(sc, a.results / "stage_counts.tsv")
    print(" ".join(f"{k} {v}" for k, v in got.items()), f"vs_t399 in {n_in} out {n_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
