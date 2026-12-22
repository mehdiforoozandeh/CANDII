"""Max Libbrecht's measurement-model head (version 2) on the rung-4 U-Net, as a `model_file` (t408).

Source: github.com/mlibbrecht/01_2026-10-19_research, projects/03_2026-10-20_epi_imputation/
sprints/24_2026-11-30/scripts/mm/head.py (`render_nb`, `kept_share`) and scripts/spec/mm_unet.py
(the miniCANDI wiring Max trained as arm `avg_kd1_mm`). Design: notes/measurement_model_v2.md.

Use: `"model_file": "tools/minicandi/mm_head.py"` in a rung-4 config, plus the keys below. Without a
`model_file` nothing here runs, so every existing config builds today's model, bit for bit.

The network's mean at the target's depth, mu_net (`NBHead`, mu = s exp(eta)), is read as a core v
(fold enrichment before deduplication; depth-free). Fixed formulas, with no trained parameter, render
v into the negative binomial of the observed track, and the loss (unchanged) sees the rendered NB:

  fragment length   mu0 = mu_net d / d_ref. The eic_v1_3 targets are MACS2 pileups (each read
                    extended to d = the track's extsize, read at the bin centre), so the expected
                    value is v T d / G. Max's overlap-count rule (L + 24) / 25 becomes d / 25 here,
                    the same structure; d_ref (`mm_ref_extsize`, default 150 bp) is a constant the
                    network absorbs.
  SE deduplication  on single-end, deduplicated targets (C' run_type_pe 0, dedup_on 1) whose removal
                    depth is in the table: lambda = mu0 (N_d / T) / (2 d), the distinct reads per
                    5' position and strand; mean = mu0 K(lambda, n) / f with
                    K = (1 - (1 + lambda / n)^-n) / lambda, the kept share averaged over the core's
                    gamma (shape n = the NB size); the size is moment-matched (`size_rule` "moment").
                    Records as in Max's trained arm (INTEGRATION.md section 3): N_d = the reads kept
                    by the library's deduplication (before any depth thinning), PCR factor 1, f = 1.
                    So N_d / T = 1 on a full library, 2 on a pseudoreplicate half, 1 / x on a depth
                    view thinned to x.
  otherwise         mean mu0, size n.

Config keys: `mm_track_table` (TSV with columns measurement_id, extsize, removal_reads; required),
`mm_ref_extsize` (float, default 150), `mm_dist` ("gamma" | "point", default "gamma"),
`mm_size_rule` ("moment" | "keep", default "moment"). A target missing from the table is rendered at
d_ref without deduplication.

Core output (t434, plan interface I1). Besides `mu` and `n` (unchanged, bit for bit) the forward
returns `core` [B, L, A] = mu0 G_BP / (T d), the predicted density of distinct fragments relative
to a uniform library (1 = background), with T = 2^log2_depth of the target's C' and G_BP = 2.7e9;
and `n_core`, the NB size before the deduplication render (the network's size, clamped). Neither
depends on deduplication, so one forward pass renders every processing (tools/t434/core.py
stores both). No parameter is added: a checkpoint of an older kit loads unchanged.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import torch

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi.contract import K_META, META_COLUMNS  # noqa: E402
from minicandi.rungs import unet as U  # noqa: E402

N_MIN, N_MAX = 1e-3, 1e4            # contract's NB clamps (Max's head uses the same)
MU_MIN, MU_MAX = 1e-4, 1e6
LAM_MIN = 1e-12
G_BP = 2.7e9                        # genome length of the core's unit (plan I1, t434)
COL = {c: i for i, c in enumerate(META_COLUMNS)}


def kept_share(lam: torch.Tensor, n: torch.Tensor | None = None) -> torch.Tensor:
    """Kept share of SE deduplication at lam distinct reads per position and strand: (1 - e^-lam)/lam,
    or averaged over a gamma rate of shape n and mean lam: (1 - (1 + lam/n)^-n)/lam."""
    lam = lam.clamp_min(LAM_MIN)
    z = lam if n is None else n * torch.log1p(lam / n)
    return -torch.expm1(-z) / lam


def _logexpm1(z: torch.Tensor) -> torch.Tensor:
    """log(e^z - 1) for z > 0, stable at both ends."""
    return z + torch.log(-torch.expm1(-z))


def render_nb(mu0, size, active, nd_per_tag, d, dist="gamma", size_rule="moment"):
    """Max's `render_nb` with one removal unit (share 1, f = 1), positions per bin 2 d (pileup).
    mu0, size [B, L, A]; active (bool), nd_per_tag, d [B, A]. Returns (mu, n) in float64."""
    m0 = mu0.double()
    n = size.double().clamp(N_MIN, N_MAX)
    pos = (2.0 * d.double())[:, None, :]                           # 5' positions x strands per read
    nd = nd_per_tag.double()[:, None, :]
    lam = (m0 * nd / pos).clamp_min(LAM_MIN)
    z = n * torch.log1p(lam / n) if dist == "gamma" else lam
    one_m = -torch.expm1(-z)                                       # 1 - Laplace transform
    mu_se = m0 * one_m / lam
    if dist == "gamma" and size_rule == "moment":
        log_a = torch.log(pos) - torch.log(nd)                     # h(g) = A (1 - exp(-lam g))
        log_mean = log_a + torch.log(one_m)
        x = lam / n
        c = n * torch.log1p(x * x / (1.0 + 2.0 * x))
        log_var = 2.0 * log_a - 2.0 * z + _logexpm1(c)
        n_se = torch.exp((2.0 * log_mean - log_var).clamp(math.log(N_MIN), math.log(N_MAX)))
    else:
        n_se = n
    act = active[:, None, :]
    mu = torch.where(act, mu_se, m0).clamp(MU_MIN, MU_MAX)
    n_out = torch.where(act, n_se, n).clamp(N_MIN, N_MAX)
    return mu, n_out


def load_track_table(path) -> dict:
    """measurement_id -> (extsize, removal_reads or None)."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rr = (r.get("removal_reads") or "").strip()
            out[r["measurement_id"]] = (float(r["extsize"]), float(rr) if rr else None)
    return out


class Model(U.Model):
    def __init__(self, config: dict):
        super().__init__(config)
        cfg = config or {}
        self.mm_table = load_track_table(cfg["mm_track_table"])
        self.mm_ref_extsize = float(cfg.get("mm_ref_extsize", 150.0))
        self.mm_dist = str(cfg.get("mm_dist", "gamma"))
        self.mm_size_rule = str(cfg.get("mm_size_rule", "moment"))
        if self.mm_dist not in ("gamma", "point") or self.mm_size_rule not in ("moment", "keep"):
            raise ValueError(f"mm_head: mm_dist {self.mm_dist!r} / mm_size_rule "
                             f"{self.mm_size_rule!r} not supported")
        if cfg.get("read_start") or cfg.get("control_branch", "shared") != "shared":
            raise ValueError("mm_head: read_start and a separate control branch are not ported")

    def track_params(self, batch: dict, device):
        """(d, active, nd_per_tag) [B, A] of the batch's target tracks."""
        c = batch["c_out"].double()
        assert c.shape[-1] == K_META
        log2_t = c[..., COL["log2_depth"]]
        B, A = log2_t.shape
        d = torch.full((B, A), self.mm_ref_extsize, dtype=torch.float64)
        removal = torch.full((B, A), float("nan"), dtype=torch.float64)
        for b, mt in enumerate(batch["meta"]):
            for a, mid in enumerate(mt.get("measurements_out", [""] * A)):
                rec = self.mm_table.get(mid) if mid else None
                if rec is not None:
                    d[b, a] = rec[0]
                    if rec[1] is not None:
                        removal[b, a] = rec[1]
        d, removal = d.to(device), removal.to(device)
        se_dedup = (c[..., COL["run_type_pe"]] < 0.5) & (c[..., COL["dedup_on"]] > 0.5)
        active = se_dedup.to(device) & torch.isfinite(removal)
        nd = torch.where(active, removal / torch.exp2(log2_t.to(device)), torch.ones_like(d))
        return d, active, nd

    def forward(self, batch: dict) -> dict:
        return self.render_out(batch, super().forward(batch))

    def render_out(self, batch: dict, out: dict) -> dict:
        """The measurement-model render of the network output `out` (its `mu`, `n`)."""
        mu_net, n = out["mu"], out["n"]
        d, active, nd = self.track_params(batch, mu_net.device)
        mu0 = mu_net.double() * (d / self.mm_ref_extsize)[:, None, :]
        mu, n_r = render_nb(mu0, n, active, nd, d, self.mm_dist, self.mm_size_rule)
        tags = torch.exp2(batch["c_out"][..., COL["log2_depth"]].double().to(mu_net.device))
        core = mu0 * G_BP / (tags * d)[:, None, :]
        return {**out, "mu": mu.to(mu_net.dtype), "n": n_r.to(n.dtype),
                "core": core.to(mu_net.dtype), "n_core": n.clamp(N_MIN, N_MAX)}
