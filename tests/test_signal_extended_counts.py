"""t399: `signal_from_counts.signal_track(..., counting="extended")`, the count-to-p conversion for
the ENCODE-convention counts of tables eic_v1_3 (each bin = MACS2's treat_pileup at the bin
centre). The count is then the pipeline's pileup: scale 1, no box spread, MACS2's lambda rules
read on it directly (cruxvault/results/t400/REPORT.md, "Where code still assumes overlap
counts"). The default `counting = overlap` is the old rule."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
for _p in (_ROOT / "tools", _ROOT / "src"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from candi.store.pval_from_counts import local_lambda, log10_upper_tail  # noqa: E402
from onion_eval import signal_from_counts as SFC  # noqa: E402

G = SFC.MACS2_GSIZE_HS
RNG = np.random.default_rng(0)
MU = RNG.gamma(1.0, 6.0, 2000) + 0.1
CTL = RNG.gamma(2.0, 3.0, 2000)


def _tail(mu, lam):
    return log10_upper_tail(np.floor(mu).astype(np.int64), np.asarray(lam, np.float64).copy())


def test_atac_extended_is_macs2_on_the_count():
    cov = {"depth_reads": 4e7, "read_length": 100}
    sig, src = SFC.signal_track(MU, None, "ATAC-seq", None, cov, mode="plug_in",
                                counting="extended")
    lam = np.maximum(local_lambda(MU, int(round(SFC.MACS2_LLOCAL / 25))), 150 * 4e7 / G)
    assert src == "local_background"
    np.testing.assert_allclose(sig, _tail(MU, lam).astype(np.float32))


@pytest.mark.parametrize("cext", [180.0, 120.0])
def test_chip_extended_control_rescaled_to_d(cext):
    d = 180.0
    cov = {"depth_reads": 3e7, "extsize": d, "control_depth_reads": 2e7, "control_extsize": cext}
    sig, src = SFC.signal_track(MU, None, "narrow_histone", CTL, cov, mode="plug_in",
                                counting="extended")
    lam = SFC.macs2_lambda(lambda_bg=d * 3e7 / G, control_pileup=CTL * d / cext,
                           ratio_treat2control=1.5)
    assert src == "observed_control"
    np.testing.assert_allclose(sig, _tail(MU, lam).astype(np.float32))


def test_extended_expectation_is_nb_on_the_pileup():
    n = np.full_like(MU, 2.0)
    cov = {"depth_reads": 4e7}
    sig, _ = SFC.signal_track(MU, n, "DNase-seq", None, cov, mode="expectation",
                              counting="extended")
    lam = np.maximum(local_lambda(MU, int(round(SFC.MACS2_LLOCAL / 25))), 150 * 4e7 / G)
    np.testing.assert_allclose(sig, SFC.nb_expected_neglog10p(MU, n, 1.0, lam).astype(np.float32))


def test_hotspot2_extended_density():
    sig, src = SFC.signal_track(MU, None, "DNase-seq", None, {"depth_reads": 5e7},
                                dnase_route="hotspot2_density", counting="extended")
    assert src == "hotspot2_density"
    np.testing.assert_allclose(sig, (MU * 1e6 / 5e7).astype(np.float32))


def test_default_is_overlap_and_unknown_rule_raises():
    cov = {"depth_reads": 4e7, "read_length": 36}
    a, _ = SFC.signal_track(MU, None, "ATAC-seq", None, cov, mode="plug_in")
    b, _ = SFC.signal_track(MU, None, "ATAC-seq", None, cov, mode="plug_in", counting="overlap")
    assert np.array_equal(a, b)
    with pytest.raises(ValueError):
        SFC.signal_track(MU, None, "ATAC-seq", None, cov, counting="span")
    with pytest.raises(KeyError):
        SFC.signal_track(MU, None, "narrow_histone", CTL, {"depth_reads": 1e7,
                         "control_depth_reads": 1e7}, counting="extended")
