"""t434 next/proto_height: the mean-size-scale loss option and the row helpers."""
import sys
from pathlib import Path

import pytest

torch = pytest.importorskip("torch")
ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "tools"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from minicandi import losses as L  # noqa: E402
from tools.t434 import proto_height as PH  # noqa: E402


def _draw():
    torch.manual_seed(0)
    n = (torch.rand(64) * 5 + 0.2).requires_grad_()
    mu = (torch.rand(64) * 30 + 0.1).requires_grad_()
    y = torch.poisson(torch.rand(64) * 40)
    return n, mu, y


def test_scale_one_has_the_nb_gradients():
    n, mu, y = _draw()
    ga = torch.autograd.grad(L.nb_nll_per(n, mu, y).sum(), [n, mu])
    gb = torch.autograd.grad(L.mean_size_scale_per(n, mu, y, 1.0).sum(), [n, mu])
    assert torch.allclose(ga[0], gb[0], atol=1e-6) and torch.allclose(ga[1], gb[1], atol=1e-6)


def test_large_scale_has_the_poisson_mean_gradient():
    n, mu, y = _draw()
    ga = torch.autograd.grad(L.poisson_mean_detached_size_per(n, mu, y).sum(), [mu])[0]
    gb = torch.autograd.grad(L.mean_size_scale_per(n, mu, y, 1e8).sum(), [mu])[0]
    assert torch.allclose(ga, gb, atol=1e-2)


def test_scale_raises_the_pull_of_a_tall_bin():
    n = torch.tensor([2.0])
    y = torch.tensor([200.0])
    g = []
    for c in (1.0, 4.0):
        mu = torch.tensor([50.0], requires_grad=True)
        g.append(float(torch.autograd.grad(L.mean_size_scale_per(n, mu, y, c).sum(), [mu])[0]))
    assert g[1] < g[0] < 0 and abs(g[1] / g[0] - (4 * 2 / (4 * 2 + 50)) / (2 / (2 + 50))) < 1e-3


def test_top_mean_and_view():
    import numpy as np
    x = np.arange(1000, dtype=float)
    assert PH.top_mean(x, 0.01) == pytest.approx(np.mean(x[-10:]))
    assert PH.view("ENCSR1.pooled.uniform.base") == "uniform.base"
