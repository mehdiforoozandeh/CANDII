"""covariates.check_vocab: inference on tables whose categorical vocabulary differs from the
run's training vocabulary must fail (a categorical id is 1 + the index in the vocabulary of the
tables being read, so a shifted vocabulary silently shifts every id)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

from minicandi import covariates as C  # noqa: E402

V13 = {"pipeline": ["atac-seq-pipeline", "chip-seq-pipeline2"], "pipeline_version": ["v2.2.2"],
       "lab": ["a"], "platform": ["p"], "antibody": [], "donor": ["d"]}
V17 = {**V13, "pipeline": ["DNase-seq pipeline", "atac-seq-pipeline", "chip-seq-pipeline2"]}


def tables(d: Path, vocab) -> Path:
    d.mkdir(parents=True)
    (d / "covariates.json").write_text(json.dumps({"schema": 1, "vocab": vocab}))
    return d


def run_dir(d: Path, **info) -> Path:
    d.mkdir(parents=True)
    (d / "run.json").write_text(json.dumps(info))
    return d


def test_the_shift_that_was_found_changes_an_id():
    row = {"pipeline": "chip-seq-pipeline2"}
    assert C.CovariateEncoder({"vocab": V13}).cat_id("pipeline", row["pipeline"]) == 2
    assert C.CovariateEncoder({"vocab": V17}).cat_id("pipeline", row["pipeline"]) == 3


def test_refuses_tables_with_another_vocabulary(tmp_path):
    run = run_dir(tmp_path / "run", covariate_vocab=V17)
    with pytest.raises(ValueError, match=r"differs from the run's training vocabulary.*\['pipeline'\]"):
        C.check_vocab(run, tables(tmp_path / "blind", V13))


def test_passes_on_an_equal_vocabulary_and_names_its_source(tmp_path):
    run = run_dir(tmp_path / "run", covariate_vocab=V17)
    assert "covariate_vocab" in C.check_vocab(run, tables(tmp_path / "t", V17))


def test_an_existing_run_is_checked_against_its_training_tables(tmp_path):
    train = tables(tmp_path / "train", V17)
    run = run_dir(tmp_path / "run", tables=str(train))          # no covariate_vocab key
    assert C.check_vocab(run, tables(tmp_path / "same", V17)).endswith("train/covariates.json")
    with pytest.raises(ValueError, match="differs"):
        C.check_vocab(run, tables(tmp_path / "blind", V13))


def test_a_moved_run_reads_the_copy_beside_the_checkpoint(tmp_path):
    run = run_dir(tmp_path / "run", tables="/not/on/this/machine")
    with pytest.raises(ValueError, match="cannot check the covariate vocabulary"):
        C.check_vocab(run, tables(tmp_path / "blind", V13))
    (run / "covariates_train.json").write_text(json.dumps({"schema": 1, "vocab": V17}))
    with pytest.raises(ValueError, match="differs"):
        C.check_vocab(run, tmp_path / "blind")
    assert C.check_vocab(run, tables(tmp_path / "t17", V17)).endswith("covariates_train.json")


def test_the_real_tables_of_2026_12_21_differ_in_exactly_two_columns():
    v13 = {"pipeline": ["atac-seq-pipeline", "chip-seq-pipeline2", "dnase-seq-pipeline", "native-redacted-bam"],
           "pipeline_version": ["bwa-alignment-step-v-1-1", "v2.2.2", "v2.2.3", "v3.0.0"]}
    v17 = {"pipeline": ["DNase-seq pipeline", *v13["pipeline"]],
           "pipeline_version": ["3.0.0-alpha.2", *v13["pipeline_version"]]}
    for f in v13:
        a, b = C.CovariateEncoder({"vocab": v13}), C.CovariateEncoder({"vocab": v17})
        assert all(b.cat_id(f, x) == a.cat_id(f, x) + 1 for x in v13[f])
