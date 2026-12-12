"""t406 F2 valdepth: the shared-team map and the bootstrap helper."""
import numpy as np

from tools.t406 import valdepth as V


def test_shared_teams_exist_on_blind_board():
    names = set(V.E.TEAM_NAME.values())
    assert set(V.SHARED.values()) <= names
    assert len(V.SHARED) == 6


def test_boot_median_deterministic_and_brackets():
    d = np.arange(21, dtype=float)
    m, lo, hi = V.boot_median(d)
    assert m == 10.0 and lo <= m <= hi
    assert V.boot_median(d) == (m, lo, hi)


def test_measures_without_msevar():
    assert "msevar" not in V.M8 and len(V.M8) == 8
