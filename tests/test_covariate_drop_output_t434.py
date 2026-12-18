"""t434: `covariate_drop_fields_output` removes covariate columns from the output side (C') only.
Off by default: an absent or empty key gives the return value and the tensors of today."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest
import torch

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "tools") not in sys.path:
    sys.path.insert(0, str(REPO / "tools"))

from minicandi import covariates as CV  # noqa: E402
from minicandi.contract import META_COLUMNS  # noqa: E402

IDS = [c for c in META_COLUMNS if c.endswith("_id")]


def _batch():
    g = torch.Generator().manual_seed(3)
    k = len(META_COLUMNS)
    return {"c_in": torch.rand(2, 5, k, generator=g) + 1.0,
            "c_out": torch.rand(2, 5, k, generator=g) + 1.0,
            "x_avail": torch.ones(2, 5), "y_avail": torch.ones(2, 5)}


def test_absent_or_empty_key_is_today():
    assert CV.drop_field_indices({}) is None
    assert CV.drop_field_indices({"covariate_drop_fields_output": []}) is None
    both = {"covariate_drop_fields": ["lab_id", "log2_depth"]}
    i = META_COLUMNS.index
    assert CV.drop_field_indices(both) == ((i("lab_id"), i("log2_depth")),
                                           (i("lab_id"), i("log2_depth")))
    b = _batch()
    out = CV.model_covariates(b, "none", True, drop=CV.drop_field_indices({}))
    assert all(o is t for o, t in zip(out, (b["c_in"], b["c_out"], b["c_in"], b["c_out"])))


def test_output_side_only():
    drop = CV.drop_field_indices({"covariate_drop_fields_output": IDS})
    assert drop == ((), tuple(META_COLUMNS.index(c) for c in IDS))
    b = _batch()
    for training in (True, False):
        e_in, e_out, t_in, t_out = CV.model_covariates(b, "none", training, drop=drop)
        assert torch.equal(e_in, b["c_in"])                       # the input side keeps every column
        assert torch.equal(t_in, b["c_in"]) and torch.equal(t_out, b["c_out"])   # transform copies
        for j, c in enumerate(META_COLUMNS):
            if c in IDS:
                assert torch.all(e_out[..., j] == CV.neutral_value(c))
            else:
                assert torch.equal(e_out[..., j], b["c_out"][..., j])


def test_with_both_keys_and_refusals():
    i = META_COLUMNS.index
    d = CV.drop_field_indices({"covariate_drop_fields": ["read_length"],
                               "covariate_drop_fields_output": ["lab_id"]})
    assert d == ((i("read_length"),), (i("read_length"), i("lab_id")))
    for bad in ({"covariate_drop_fields_output": "lab_id"},
                {"covariate_drop_fields_output": ["lab_id", "lab_id"]},
                {"covariate_drop_fields_output": ["no_such_column"]},
                {"covariate_drop_fields": ["lab_id"], "covariate_drop_fields_output": ["lab_id"]}):
        with pytest.raises(ValueError):
            CV.drop_field_indices(bad)


def test_train_knows_the_key():
    from minicandi import train as T
    T.check_config_keys({"covariate_drop_fields_output": IDS})
