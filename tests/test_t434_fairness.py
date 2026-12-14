"""t434 C3: the blind request uses recorded metadata only (plan interface I3, PI ruling).

Every column of truth_depth.tsv that is not on the allow list (the truth-derived columns of
FORBIDDEN_BLIND, and any other) is scrambled; each Processing must stay the same."""
import csv
from pathlib import Path

import numpy as np
import pytest

from tools.t434 import recipe as R

TRUTH_DEPTH = Path(__file__).resolve().parents[1] / "cruxvault/results/t406/blindtruth/truth_depth.tsv"


def _read():
    with open(TRUTH_DEPTH, encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return list(rd.fieldnames), list(rd)


def _write(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _procs(path):
    return {t: (R.processing_for(r, "recorded"), R.processing_for(r, "corrected"))
            for t, r in R.load_blind_rows(path).items()}


def _scramble(rows, cols, seed):
    rng = np.random.default_rng(seed)
    out = [dict(r) for r in rows]
    for c in cols:
        vals = [r[c] for r in rows]
        perm = rng.permutation(len(vals))
        for i, r in enumerate(out):        # shuffle across rows, then perturb numbers
            v = vals[perm[i]]
            try:
                v = repr(float(v) * rng.uniform(0.1, 10.0) + rng.normal())
            except ValueError:
                v = f"scrambled{rng.integers(1_000_000)}"
            r[c] = v
    return out


def test_forbidden_columns_exist_and_are_not_allowed():
    cols, _ = _read()
    assert set(R.FORBIDDEN_BLIND) <= set(cols)             # the test scrambles real columns
    assert not set(R.FORBIDDEN_BLIND) & set(R.ALLOWED_BLIND)
    assert set(R.ALLOWED_BLIND) <= set(cols)


def test_loader_drops_every_non_allowed_column():
    cols, _ = _read()
    dropped = set(cols) - set(R.ALLOWED_BLIND)
    assert set(R.FORBIDDEN_BLIND) <= dropped
    for r in R.load_blind_rows(TRUTH_DEPTH).values():
        assert not dropped & set(r)
        assert set(r) <= set(R.ALLOWED_BLIND) | {"row_kind", "assay_class"}


def test_scrambled_forbidden_columns_leave_every_processing_unchanged(tmp_path):
    cols, rows = _read()
    ref = _procs(TRUTH_DEPTH)
    assert len(ref) == 51
    other = [c for c in cols if c not in R.ALLOWED_BLIND]
    for i, group in enumerate([[c] for c in other] + [other]):    # each column alone, then all
        p = tmp_path / f"s{i}.tsv"
        _write(p, cols, _scramble(rows, group, seed=i))
        assert _procs(p) == ref, group


def test_a_row_with_a_truth_column_is_refused():
    _, rows = _read()
    raw = dict(rows[0], row_kind="blind", assay_class=R.BLIND_CLASS[rows[0]["class"]])
    with pytest.raises(ValueError, match="truth-derived"):
        R.processing_for(raw, "recorded")


def test_recorded_blind_processing_follows_the_pipeline_record():
    rows = R.load_blind_rows(TRUTH_DEPTH)
    for t, r in rows.items():
        rec, cor = R.processing_for(r, "recorded"), R.processing_for(r, "corrected")
        route = R.route_of(r["assay_class"])
        cap = {"chip": 60_000_000, "dnase": 100_000_000, "atac": 100_000_000}[route]
        assert rec.tags == min(float(r["treatment_reads_reported"]), cap)
        assert rec.run_type == "paired" and rec.removal_reads is None   # PE: no single-end dedup
        assert rec.frag_len == (float(r["d_xcor_encode"]) if route == "chip" else 73.0)
        assert cor.run_type == "single" and cor.dedup and cor.tags == R.CORRECTED_TAGS[route]
        assert cor.frag_len == (float(r["d_xcor_encode"]) if route == "chip" else 150.0)
        assert (rec.control == "mixed") == (route == "chip")
        doc = R.processing_for(r, "recorded", "docs")
        assert doc.tags == min(float(r["treatment_reads_reported"]), 50_000_000)
        assert doc.frag_len == (float(r["d_xcor_encode"]) if route == "chip" else 150.0)


def test_pipeline_2019_table_is_pinned():
    T = R.PIPELINE_2019
    assert R.PIPELINE_2019_DEFAULT == "inferred" and set(T) == {"inferred", "docs"}
    assert T["inferred"]["cap_tags"] == {"chip": 60_000_000, "dnase": 100_000_000, "atac": 100_000_000}
    assert T["inferred"]["acc_window_bp"] == 73.0
    assert T["docs"]["cap_tags"] == {"chip": 50_000_000, "dnase": 50_000_000, "atac": 50_000_000}
    assert T["docs"]["acc_window_bp"] == 150.0
    assert "PI ruling pending 2026-12-13" in T["inferred"]["provenance"]
    for v in T.values():
        assert "REPORT.md lines" in v["provenance"]


def test_moesm2_accessibility_renders_with_the_73_bp_window():
    S, _ = R.sfc()
    rows = R.load_blind_rows(TRUTH_DEPTH)
    r = next(r for r in rows.values() if r["assay_class"] == "accessibility_dnase")
    p = R.processing_for(r, "recorded")
    assert p.frag_len == 73.0 and p.control == "none"
    v = np.random.default_rng(0).gamma(0.4, 2.5, 3000)
    mu = v * p.tags * 73.0 / R.G_BP + R.EPS
    lam = S.macs2_lambda(lambda_bg=73.0 * p.tags / S.MACS2_GSIZE_HS, treat_pileup=mu)
    np.testing.assert_array_equal(R.render(v, None, None, p),
                                  S.plug_in_neglog10p(mu, 1.0, lam).astype(np.float32))
