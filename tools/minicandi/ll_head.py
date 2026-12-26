"""Latent regularisation and trunk regularisation arms on the measurement-model head, as a
`model_file` (t434 latent_loss; exploration on the Solar pilot, EXPLORE.md).

    "model_file": "tools/minicandi/ll_head.py"     (every key of mm_head.py still applies)

With none of the keys below the forward is the forward of mm_head.py, bit for bit, and no module
is built. Every new module is built after the base model, so the base parameters keep their draws.

Trunk regularisation
  ll_thin_prob (float, 0)   input-noise augmentation by binomial thinning, training only: each
                            available input track of each window is thinned with this probability
                            to a keep fraction f, log-uniform in [ll_thin_min, 1] (default 0.25):
                            x ~ Binomial(x, f), and the input depth covariate (C column 0) drops by
                            -log2 f. The targets and C' are untouched.
  ll_dropout (float, 0)     dropout on the decoder features that enter the per-track head.

Dispersion
  ll_size_link (bool)       log n = (the head's log n) + b_t log(fold), fold = the network mean
                            over the track's flat rate at the target depth, b_t one parameter per
                            track (zero at the start). With `head` = nb_shared_size the size is a
                            function of the track and the predicted mean only.

Variational bottleneck (`ll_vib` k > 0)
  The output of the bottleneck transformer h [B, L/16, d] is replaced by up(z), z ~ N(m, s^2) with
  (m, log s^2) = down(h), k channels per position; the mean m at evaluation. The KL divergence to
  N(0, I), summed over positions and channels and divided by the number of loss-mask bins, times
  `ll_vib_beta`, is returned as `out["aux_loss"]` (train.step_loss adds it). The encoder skips do
  not pass through z. `out["aux_parts"]`: `kl_vib` (nats per position), `vib_active` (channels
  whose mean KL is above 0.01 nats).

Window-level scale latent (`ll_level_beta` b, absent = off)
  One scalar l per (window, target track) scales the core: mu0 -> mu0 exp(l). Prior N(0, sigma_t^2)
  with a learned sigma_t per track. Training: l ~ q = N(m, s^2), (m, log s) from a small network on
  [log((sum y + 0.5) / (sum mu + 0.5)), log1p(sum mu), log sigma_t] over the loss-mask bins (no
  gradient into the statistics); the loss gains b x KL(q || prior) summed over (window, track) and
  divided by the number of loss-mask bins (b = 1 is the evidence lower bound). Evaluation: the
  latent is integrated out by moments: mu0 exp(sigma_t^2 / 2), and the squared coefficient of
  variation of the gamma rate becomes (1 + 1/n) exp(sigma_t^2) - 1. The scale sigma_t is learned
  in training; nothing is fitted on a scored experiment. `aux_parts`: `kl_level` (nats per
  (window, track)), `level_sigma` (mean sigma_t). `ll_level_ema` (bool): evaluation uses the running
  mean and variance of the sampled l per track over training (the aggregated posterior) in place
  of the prior N(0, sigma_t^2).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import torch
import torch.nn.functional as F
from torch import nn

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import mm_head as MM  # noqa: E402
from minicandi.contract import A, LOG2_DEPTH_COL  # noqa: E402
from minicandi.contract import loss_mask as C_loss_mask  # noqa: E402
from minicandi.rungs import unet as U  # noqa: E402

LEVEL_SIGMA0 = 0.3


class Model(MM.Model):
    def __init__(self, config: dict):
        super().__init__(config)
        cfg = config or {}
        self.ll_thin_prob = float(cfg.get("ll_thin_prob", 0.0))
        self.ll_thin_min = float(cfg.get("ll_thin_min", 0.25))
        self.ll_drop = float(cfg.get("ll_dropout", 0.0))
        if self.ll_drop > 0:
            self.to_head.register_forward_pre_hook(
                lambda m, inp: (F.dropout(inp[0], self.ll_drop, self.training),))
        self.ll_size_link = bool(cfg.get("ll_size_link", False))
        if self.ll_size_link:
            self.ll_size_b = nn.Parameter(torch.zeros(A))
        self.ll_vib = int(cfg.get("ll_vib", 0))
        self.ll_vib_beta = float(cfg.get("ll_vib_beta", 0.0))
        self._kl = None
        if self.ll_vib > 0:
            d = self.chans[-1]
            self.vib_down = nn.Linear(d, 2 * self.ll_vib)
            self.vib_up = nn.Linear(self.ll_vib, d)
            self.attn.register_forward_hook(self._vib_hook)
        lb = cfg.get("ll_level_beta")
        self.ll_level = lb is not None
        if self.ll_level:
            self.ll_level_beta = float(lb)
            self.ll_level_logsig = nn.Parameter(torch.full((A,), math.log(LEVEL_SIGMA0)))
            self.ll_level_q = nn.Sequential(nn.Linear(3, 16), nn.GELU(), nn.Linear(16, 2))
            nn.init.zeros_(self.ll_level_q[2].weight)      # q starts as the prior
            nn.init.zeros_(self.ll_level_q[2].bias)
            # `ll_level_ema`: evaluation integrates over the aggregated posterior of training
            # (running mean and second moment of l per track) in place of the prior
            self.ll_level_ema = bool(cfg.get("ll_level_ema", False))
            if self.ll_level_ema:
                self.register_buffer("ll_level_m1", torch.zeros(A))
                self.register_buffer("ll_level_m2", torch.full((A,), LEVEL_SIGMA0 ** 2))

    def _vib_hook(self, mod, inp, out):
        m, lv = self.vib_down(out).chunk(2, dim=-1)
        lv = lv.clamp(-12.0, 4.0)
        self._kl = 0.5 * (m * m + lv.exp() - lv - 1.0)                 # [B, Lb, k]
        z = m + torch.randn_like(m) * (0.5 * lv).exp() if self.training else m
        return self.vib_up(z)

    def _thin(self, batch: dict) -> dict:
        x = batch["x_counts"]
        B, _, A_ = x.shape
        on = (torch.rand(B, A_, device=x.device) < self.ll_thin_prob) & batch["x_avail"].bool()
        keep = torch.exp(torch.rand(B, A_, device=x.device) * math.log(self.ll_thin_min))
        keep = torch.where(on, keep, torch.ones_like(keep))
        xf = x.float().clamp_min(0).round()
        xt = torch.binomial(xf, keep[:, None, :].expand_as(xf).contiguous())
        xt = torch.where(on[:, None, :], xt, x.float())
        c_in = batch["c_in"].clone()
        c_in[..., LOG2_DEPTH_COL] = c_in[..., LOG2_DEPTH_COL] + torch.log2(keep).to(c_in.dtype)
        return {**batch, "x_counts": xt.to(x.dtype), "c_in": c_in}

    def forward(self, batch: dict) -> dict:
        if self.training and self.ll_thin_prob > 0:
            batch = self._thin(batch)
        out = U.Model.forward(self, batch)
        mu_net, n = out["mu"], out["n"]
        dev = mu_net.device
        d, active, nd = self.track_params(batch, dev)
        mu0 = mu_net.double() * (d / self.mm_ref_extsize)[:, None, :]
        aux, parts = None, {}
        train_y = self.training and "y_counts" in batch
        nbins = int(C_loss_mask(batch).sum()) if train_y else 0
        if self.ll_size_link:
            s = self.transform.size_factor(batch["c_out"].float()[..., LOG2_DEPTH_COL].to(dev))
            fold = (mu_net / (s * self.transform.lam).clamp_min(1e-8)).clamp_min(1e-4)
            n = (torch.log(n.clamp_min(MM.N_MIN)) + self.ll_size_b * torch.log(fold)).clamp(
                math.log(MM.N_MIN), math.log(MM.N_MAX)).exp()
        if self.ll_vib > 0 and train_y and self._kl is not None:
            kl = self._kl
            aux = self.ll_vib_beta * kl.sum() / max(nbins, 1)
            with torch.no_grad():
                per_dim = kl.mean((0, 1))
                parts["kl_vib"] = float(per_dim.sum())
                parts["vib_active"] = float((per_dim > 0.01).sum())
        if self.ll_level:
            logsig = self.ll_level_logsig.double().clamp(-5.0, 1.0)            # [A]
            if train_y:
                mask = C_loss_mask(batch).to(dev)
                with torch.no_grad():
                    mu_p, _ = MM.render_nb(mu0, n, active, nd, d, self.mm_dist, self.mm_size_rule)
                    md = mask.double()
                    s_y = (batch["y_counts"].double().to(dev) * md).sum(1)      # [B, A]
                    s_mu = (mu_p * md).sum(1)
                    feat = torch.stack([torch.log((s_y + 0.5) / (s_mu + 0.5)), torch.log1p(s_mu),
                                        logsig.expand_as(s_y)], dim=-1).float()
                q = self.ll_level_q(feat).double()
                qm = q[..., 0]
                qls = (q[..., 1] + logsig).clamp(-6.0, 2.0)
                ell = qm + qls.exp() * torch.randn_like(qm)
                kl = logsig - qls + (torch.exp(2 * qls) + qm * qm) / (2 * torch.exp(2 * logsig)) - 0.5
                has = mask.any(1)
                a2 = self.ll_level_beta * (kl * has).sum() / max(nbins, 1)
                aux = a2 if aux is None else aux + a2
                mu0 = mu0 * torch.exp(torch.where(has, ell, torch.zeros_like(ell)))[:, None, :]
                if self.ll_level_ema:
                    with torch.no_grad():
                        w = has.float()
                        cnt = w.sum(0)
                        upd = cnt > 0
                        m1 = (ell.float() * w).sum(0) / cnt.clamp_min(1)
                        m2 = (ell.float() ** 2 * w).sum(0) / cnt.clamp_min(1)
                        self.ll_level_m1[upd] = 0.99 * self.ll_level_m1[upd] + 0.01 * m1[upd]
                        self.ll_level_m2[upd] = 0.99 * self.ll_level_m2[upd] + 0.01 * m2[upd]
                with torch.no_grad():
                    parts["kl_level"] = float((kl * has).sum() / has.sum().clamp_min(1))
                    parts["level_sigma"] = float(logsig.exp().mean())
            else:
                v = torch.exp(2 * logsig)                                       # [A]
                shift = torch.zeros_like(v)
                if self.ll_level_ema:
                    shift = self.ll_level_m1.double()
                    v = (self.ll_level_m2.double() - shift * shift).clamp_min(0.0)
                mu0 = mu0 * torch.exp(shift + 0.5 * v)
                cv2 = (1.0 + 1.0 / n.double().clamp(MM.N_MIN, MM.N_MAX)) * torch.exp(v) - 1.0
                n = (1.0 / cv2).clamp(MM.N_MIN, MM.N_MAX).to(n.dtype)
        mu, n_r = MM.render_nb(mu0, n, active, nd, d, self.mm_dist, self.mm_size_rule)
        tags = torch.exp2(batch["c_out"][..., MM.COL["log2_depth"]].double().to(dev))
        core = mu0 * MM.G_BP / (tags * d)[:, None, :]
        res = {**out, "mu": mu.to(mu_net.dtype), "n": n_r.to(n.dtype),
               "core": core.to(mu_net.dtype), "n_core": n.clamp(MM.N_MIN, MM.N_MAX)}
        if aux is not None:
            res["aux_loss"] = aux.to(mu_net.dtype)
        if parts:
            res["aux_parts"] = parts
        return res
