"""Self-conditioning (recycling) on the measurement-model head, as a `model_file` (t434 iter,
family B): a miniCANDI trained to refine its own prediction over a few passes.

    "model_file": "tools/minicandi/selfcond_head.py"   (every key of mm_head.py still applies)

A pass may receive the previous pass's prediction of every REQUESTED track as three extra input
channels per bin and track (`batch["sc_prev"]`, [B, L, A, 3], zeros where nothing is fed):
    log1p(core)        the previous core (fold over a uniform library; depth-free)
    -0.5 log(n_core)   the log coefficient of variation of the previous gamma rate: the model's own
                       uncertainty (zero under `sc_uncertainty` = false)
    1                  the flag "a previous prediction is given"
They enter the per-track features through one linear map with no bias, zero at the start, added
after the mask handler (the place of the Average channel). With no previous prediction the map
adds exact zeros: one pass of this model is the plain forward of mm_head.py with the same weights.

Training (`self.training`): each batch draws r extra passes from `sc_recycle_probs` (probability
of r = 0, 1, 2, ...). The r passes run without gradient, each fed the one before; the last pass,
fed pass r, carries the loss. The draw comes from a step counter and a salt that are buffers of the
model (saved in ckpt.pt), so a resume continues the same sequence and no other random stream moves.
Evaluation: `sc_eval_iters` passes (config, default 1); `MINICANDI_ITER="k=<K>"` overrides it at
load (`iterative.wrap_from_env`). `wide=1` there sets `sc_wide`: every
evaluation pass also requests the other missing assays of the cell at their class-typical C', so
the recycled channels carry them (in training every requested track is recycled, and a window
requests several). `sc_ctl_plain` (set by `ctl_plain=1` there): a second call on the
same windows that requests the control track is answered by one plain pass.

Config keys: `sc_recycle_probs` (list, default [0.4, 0.3, 0.2, 0.1]), `sc_uncertainty` (bool,
default true), `sc_eval_iters` (int, default 1).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import torch
from torch import nn

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import mm_head as MM  # noqa: E402
from minicandi.contract import CONTROL_INDEX  # noqa: E402
from minicandi.rungs import unet as U  # noqa: E402

CORE_MAX = 1e4


class Model(MM.Model):
    def __init__(self, config: dict):
        super().__init__(config)
        cfg = config or {}
        probs = [float(p) for p in cfg.get("sc_recycle_probs", [0.4, 0.3, 0.2, 0.1])]
        if not probs or min(probs) < 0 or abs(sum(probs) - 1.0) > 1e-6:
            raise ValueError(f"sc_recycle_probs {probs} must be probabilities that sum to 1")
        self.sc_probs = probs
        self.sc_uncertainty = bool(cfg.get("sc_uncertainty", True))
        self.sc_eval_iters = int(cfg.get("sc_eval_iters", 1))
        if self.sc_eval_iters < 1:
            raise ValueError("sc_eval_iters must be >= 1")
        self.sc_ctl_plain = False
        self.sc_wide = None      # [A, K_META] class-typical C' (iterative.typical_cout), or None
        self._sc_last_meta = None
        # built last, so every module of the base model keeps its draws under the same seed
        self.sc_in = nn.Linear(3, U.D_TRACK, bias=False)
        nn.init.zeros_(self.sc_in.weight)
        self.register_buffer("sc_step", torch.zeros((), dtype=torch.long))
        self.register_buffer("sc_salt", torch.randint(0, 2 ** 31 - 1, ()))

    def _draw(self) -> int:
        rng = np.random.default_rng([int(self.sc_salt), int(self.sc_step)])
        self.sc_step += 1
        return int(rng.choice(len(self.sc_probs), p=self.sc_probs))

    def _features(self, out: dict, y_avail: torch.Tensor) -> torch.Tensor:
        core = out["core"].detach().float().clamp(0.0, CORE_MAX)
        f = [torch.log1p(core)]
        if self.sc_uncertainty:
            f.append((-0.5 * torch.log(out["n_core"].detach().float())).clamp(-5.0, 4.0))
        else:
            f.append(torch.zeros_like(core))
        f.append(torch.ones_like(core))
        return torch.stack(f, dim=-1) * y_avail[:, None, :, None].to(core.dtype)

    def _widen(self, batch: dict) -> dict:
        """The batch with every other missing assay requested at its class-typical C'."""
        typ = self.sc_wide.to(batch["c_out"].device)
        ok = torch.isfinite(typ).all(-1)
        ok[CONTROL_INDEX] = False
        y_avail = batch["y_avail"].bool()
        fill = ~batch["x_avail"].bool() & ~y_avail & ok[None]
        b = dict(batch)
        b["y_avail"] = y_avail | fill
        b["c_out"] = torch.where(fill[..., None], torch.nan_to_num(typ)[None].to(batch["c_out"].dtype),
                                 batch["c_out"])
        b["y_kind"] = torch.where(fill, torch.ones_like(batch["y_kind"]), batch["y_kind"])
        return b

    def forward(self, batch: dict) -> dict:
        if self.sc_wide is not None and not self.training:
            batch = self._widen(batch)
        y_avail = batch["y_avail"].bool()
        if self.training:
            extra = self._draw()
        else:
            extra = max(int(self.sc_eval_iters), 1) - 1
            if extra and self.sc_ctl_plain and batch.get("meta") is not None \
                    and batch.get("meta") is self._sc_last_meta \
                    and bool(y_avail[:, CONTROL_INDEX].all()):
                extra = 0
            self._sc_last_meta = batch.get("meta") if extra else self._sc_last_meta
        prev = None
        for _ in range(extra):
            with torch.no_grad():
                out = super().forward(batch if prev is None else {**batch, "sc_prev": prev})
            prev = self._features(out, y_avail)
        return super().forward(batch if prev is None else {**batch, "sc_prev": prev})
