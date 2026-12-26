"""t434 diffusion: the three corrupted-target forms of tools/minicandi/diffusion_head.py."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

_ROOT = Path(__file__).resolve().parents[1]
for _p in (_ROOT / "tools", _ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import contract as C  # noqa: E402
from minicandi import registry as R  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi import train as T  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402

L = 64
CFGS = _ROOT / "tools/minicandi/configs/t434"


@pytest.fixture(scope="module")
def tables(tmp_path_factory):
    td = synth.make_synthetic_tables(tmp_path_factory.mktemp("onion_diff"))
    (td / "mm_tracks.tsv").write_text("measurement_id\textsize\tremoval_reads\n")
    return td


def _small(name, tables, **kw):
    cfg = json.loads((CFGS / name).read_text())
    cfg.update(context_bins=L, mm_track_table=str(tables / "mm_tracks.tsv"))
    for k in ("average_h5", "nodedup_base_view", "heldout_loss", "train_halves"):
        cfg.pop(k, None)
    cfg.update(kw)
    return cfg


def _batch(tables, cfg):
    b = OnionDataset(tables, "train", cfg, 0).batch(4, np.random.default_rng(0))
    if "avg" not in b:
        b["avg"] = torch.rand(b["x_counts"].shape, generator=torch.Generator().manual_seed(1))
    return b


@pytest.mark.parametrize("form", ["thin", "mask", "gauss"])
def test_forms_train_sample_and_reduce_to_plain(tables, form):
    cfg = _small(f"diffusion/{form}_trainonly.json", tables)
    T.check_config_keys(cfg)
    torch.manual_seed(0)
    model = R.build_model(cfg)
    torch.manual_seed(0)
    plain = R.build_model(_small("holiday/base_trainonly.json", tables))
    sd = {k: v for k, v in model.state_dict().items() if not k.startswith(("df_", "sc_in"))}
    plain.load_state_dict(sd)
    b = _batch(tables, cfg)
    # one plain pass in evaluation is the plain model
    model.eval(); plain.eval()
    with torch.no_grad():
        a, p = model(dict(b)), plain(dict(b))
    assert torch.equal(a["mu"], p["mu"]) and torch.equal(a["n"], p["n"])
    # training: the batch is corrupted in place, stays a valid batch, and the loss is finite
    model.train()
    hit = 0
    for _ in range(6):
        bb = {k: (v.clone() if torch.is_tensor(v) else v) for k, v in b.items()}
        loss = T.step_loss(model, bb, cfg)
        assert torch.isfinite(loss)
        C.validate_batch({k: v for k, v in bb.items() if k != "sc_prev"})
        hit += int(any(not torch.equal(bb[k], b[k]) for k in ("x_counts", "y_kind"))
                   or "sc_prev" in bb and bool(bb["sc_prev"].abs().sum() > 0))
        if form == "thin":      # kept + not kept = the target
            sel = (b["y_kind"] == C.KIND_IMPUTE) & (bb["y_kind"] == C.KIND_CORRECT)
            tot = (bb["x_counts"] + bb["y_counts"])[:, :, :][sel[:, None, :].expand_as(b["y_counts"])]
            assert torch.equal(tot, b["y_counts"][sel[:, None, :].expand_as(b["y_counts"])])
    loss.backward()
    assert hit > 0
    # the sampler and the teacher-forced pass run and return finite NB parameters
    model.eval()
    for spec in ("K=2,S=2,end=0.5", "tf=0.5"):
        model.df_spec = spec
        bb = dict(b)
        bb["df_truth"] = b["y_counts"]
        with torch.no_grad():
            o = model(bb)
        assert torch.isfinite(o["mu"]).all() and torch.isfinite(o["n"]).all()
        assert ("df_y" in o) == spec.startswith("tf")
