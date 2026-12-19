"""t434 C8, plan interface I1b: our core called through Max's library (tools/t434/mm) gives the
head's counts. Max's counts are 25 bp overlap counts, mu0 = v T (L + kappa_offset) / G_HS; ours are
extension counts at the bin center, mu0 = v T d / G_BP. With TrackParams(read_length = d - 25) and
kappa_offset = 25, `mm.render.counts` must equal the head's `mu` (and `n`) to 1e-5 relative, for one
single-end deduplicated target (the collision render active) and one paired-end target."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

_ROOT = Path(__file__).resolve().parents[1]
for p in (_ROOT / "tools", _ROOT):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from minicandi import contract as C  # noqa: E402
from minicandi import mm_head as MM  # noqa: E402
from minicandi import registry as R  # noqa: E402
from minicandi import synth  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402
from tools.t434.mm import render as MR  # noqa: E402
from tools.t434.mm.params import TrackParams  # noqa: E402

L = 64
RTOL = 1e-5


@pytest.fixture(scope="module")
def out(tmp_path_factory):
    td = synth.make_synthetic_tables(tmp_path_factory.mktemp("t434_units"))
    synth.make_evalset(td, n_regions=2, region_bins=4 * L)
    cfg = json.loads((_ROOT / "tools/minicandi/configs/rung4/base.json").read_text())
    cfg.update(context_bins=L, param_budget=1.5e5, batch_size=4)
    batch = OnionDataset(td, "train", cfg, 0).batch(4, np.random.default_rng(0))
    mids = sorted({m for mt in batch["meta"] for m in mt["measurements_out"] if m})
    table = td / "mm_tracks.tsv"
    # removal depths far above the tags (many collisions), so the collision render changes the mean by a visible amount
    table.write_text("measurement_id\textsize\tremoval_reads\n"
                     + "".join(f"{m}\t{170 + 10 * (i % 4)}\t{1e11 * (1 + i % 3)}\n"
                               for i, m in enumerate(mids)))
    torch.manual_seed(0)
    model = R.build_model(dict(cfg, model_file="tools/minicandi/mm_head.py",
                               mm_track_table=str(table)))
    model.eval()
    # two target slots: (b0, a0) single-end deduplicated, (b1, a1) paired-end
    slots = [(b, a) for b, mt in enumerate(batch["meta"])
             for a, m in enumerate(mt["measurements_out"]) if m and m in model.mm_table]
    se, pe = slots[0], next(s for s in slots if s[0] != slots[0][0])
    col = MM.COL
    c = batch["c_out"]
    c[se[0], se[1], col["run_type_pe"]], c[se[0], se[1], col["dedup_on"]] = 0.0, 1.0
    c[pe[0], pe[1], col["run_type_pe"]], c[pe[0], pe[1], col["dedup_on"]] = 1.0, 1.0
    with torch.no_grad():
        o = model(batch)
    d, active, nd = model.track_params(batch, torch.device("cpu"))
    assert bool(active[se]) and not bool(active[pe])
    return model, batch, o, {"se": se, "pe": pe}


def _params(model, batch, slot, run_type):
    b, a = slot
    mid = batch["meta"][b]["measurements_out"][a]
    d, removal = model.mm_table[mid]
    T = float(2.0 ** batch["c_out"][b, a, MM.COL["log2_depth"]].double())
    return TrackParams(track_id=mid, assay="x", T=T, read_length=d - 25.0, run_type=run_type,
                       dedup_rule="se" if run_type == "se" else "pe",
                       reads_before_dedup=removal, pcr_factor=1.0, sval_rule="chip"), T, d


@pytest.mark.parametrize("kind", ["se", "pe"])
def test_max_render_of_our_core_equals_the_head_counts(out, kind):
    model, batch, o, slots = out
    b, a = slots[kind]
    p, T, d = _params(model, batch, (b, a), kind)
    v = o["core"][b, :, a].double().numpy()
    size = o["n_core"][b, :, a].double().numpy()
    got = MR.counts(v, p, size=size, kappa_offset=25.0)
    mu = o["mu"][b, :, a].double().numpy()
    n = o["n"][b, :, a].double().numpy()
    inside = (mu > MM.MU_MIN) & (mu < MM.MU_MAX)
    assert inside.sum() > L // 2
    assert np.allclose(got["mu0"], v * T * d / MM.G_BP, rtol=1e-12)
    assert np.max(np.abs(got["mu"][inside] / mu[inside] - 1)) < RTOL
    assert np.max(np.abs(got["n"][inside] / n[inside] - 1)) < RTOL
    if kind == "se":   # the render is active: counts differ from mu0 somewhere, so the test has teeth
        assert np.max(np.abs(got["mu"] / got["mu0"] - 1)) > 1e-3
    else:              # no single-end deduplication on a paired-end library: mu == core T d / G_BP
        assert np.max(np.abs(mu[inside] / (v * T * d / MM.G_BP)[inside] - 1)) < RTOL


def test_dedup_rate_units_agree(out):
    """Max's distinct reads per position and strand mu0 (N_d / T) / (2 (L + kappa_offset)) equals the
    head's mu0 (N_d / T) / (2 d) once L + kappa_offset = d (POS_STRANDS = 50 = 2 x 25)."""
    model, batch, o, slots = out
    p, T, d = _params(model, batch, slots["se"], "se")
    di = p.dedup_inputs()
    kap = float(MR.kappa(p.read_length, 25.0))
    assert abs(kap * MR.POS_STRANDS - 2 * d) < 1e-9
    assert abs(di["nd_per_tag"][0] - p.reads_before_dedup / T) < 1e-12 and di["active"]
    assert C.K_META == len(MM.COL)
