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

Intermediate drafts (the chain-of-thought analogy; DESIGN.md). `sc_draft_pool` p > 1: the
recycled prediction and uncertainty are means over blocks of p bins (a coarse draft is read).
`sc_draft_sup` w > 0: in training the earlier passes run with gradient and their loss, times w,
is returned as `out["aux_loss"]` (train.step_loss adds it); with p > 1 that loss is the NB NLL of
the block sums (the draft is supervised at the coarse scale), else the per-bin NB NLL. The
recycled features stay detached. `sc_latent`: the decoder features of the previous pass also
enter, through a zero-initialised linear map after the stem.
Rounds as effort. `sc_draft_pool` may be a list: one block size per draft round (a chain such as
[64, 16], then 25 bp). `sc_bptt` b > 1: the gradient also flows through the recycled features of
the last b rounds. `sc_dial`: a fourth recycled channel gives the rounds left after the pass, over
4, on every pass (also the first), so one model knows its effort level. Evaluation only:
`sc_stop_tol` (iterative `stop=`) stops a window when its recycled prediction changes by less than
the tolerance between two rounds; `sc_rounds` accumulates [rounds used, windows].
Leads (t434 iter-leads; LEADS.md). Three arms that change what enters the loop; default off.
`sc_wide_tables` (path of the tables directory): the wide recycle in TRAINING. Every training pass
also requests the cell's other missing assays at their class-typical C' (as `wide=1` does at
evaluation), so the recycled channels carry imputed versions of assays the first pass did not
have. The loss is unchanged (the loss mask comes from the loader's batch).
`sc_wide_narrow` (true): only the draft passes are widened; the last pass requests the loader's
targets alone and reads the recycled predictions of every track the drafts wrote. (A widened last
pass changes the pooled output condition that steers the decoder; this form does not.) At
evaluation `wide=2` in the iterative spec selects it for any self-conditioning model.
`sc_order` (true; needs `sc_wide_tables`): ordered imputation, easy first. Three steps:
accessibility and the control, then narrow histone marks, then broad histone marks. Step g requests
the tracks of class g (targets and the cell's other missing assays) and reads the recycled
predictions of every earlier class. Each track's output is the one of its own step, so the usual
loss supervises every step where the track is observed. Every step runs with gradient (3 passes);
the recycled features are detached. Evaluation runs the same steps up to the last class requested.
`sc_code` c > 0: a low-dimensional draft. Pass 1 maps its decoder features to c channels per block
of `sc_code_pool` bins (8 = 200 bp). The code is supervised (`sc_code_w` times the mean squared
error on log1p of the block means) to reconstruct every observed track of the cell: the visible
inputs and the targets. Pass 2 reads the code after the stem through a zero-initialised linear
map, and writes the prediction. Both passes carry gradient; no prediction is recycled.
Config keys: `sc_wide_tables` (path), `sc_wide_narrow` (bool, false), `sc_order` (bool, false), `sc_code` (int, 0), `sc_code_pool` (int, 8), `sc_code_w` (float, 1), `sc_bptt` (int, 1), `sc_dial` (bool, false), `sc_draft_pool` (int or list, 1), `sc_draft_sup` (float, 0), `sc_latent` (bool, false), `sc_recycle_probs` (list, default [0.4, 0.3, 0.2, 0.1]), `sc_uncertainty` (bool,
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
from minicandi.contract import CONTROL_INDEX, TRACKS, assay_class  # noqa: E402
from minicandi.contract import loss_mask as C_loss_mask, nb_nll as C_nb_nll  # noqa: E402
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
        pool = cfg.get("sc_draft_pool", 1)       # an int, or one block size per draft round
        self.sc_pools = [int(x) for x in (pool if isinstance(pool, (list, tuple)) else [pool])]
        self.sc_pool = self.sc_pools[0]
        self.sc_bptt = int(cfg.get("sc_bptt", 1))
        self.sc_dial = bool(cfg.get("sc_dial", False))
        self.sc_stop_tol = 0.0          # evaluation: per-window stopping (iterative `stop=`)
        self.sc_rounds = [0.0, 0]       # evaluation: [sum of rounds used, windows]
        self.sc_sup = float(cfg.get("sc_draft_sup", 0.0))
        self.sc_latent = bool(cfg.get("sc_latent", False))
        self.sc_keep_z = self.sc_latent
        if min(self.sc_pools) < 1 or self.sc_sup < 0 or self.sc_bptt < 1:
            raise ValueError("sc_draft_pool and sc_bptt must be >= 1 and sc_draft_sup >= 0")
        self.sc_ctl_plain = False
        self.sc_wide = None      # [A, K_META] class-typical C' (iterative.typical_cout), or None
        self._sc_last_meta = None
        # built last, so every module of the base model keeps its draws under the same seed
        self.sc_in = nn.Linear(4 if self.sc_dial else 3, U.D_TRACK, bias=False)
        nn.init.zeros_(self.sc_in.weight)
        if self.sc_latent:
            self.sc_lat = nn.Linear(self.chans[0], self.chans[0], bias=False)
            nn.init.zeros_(self.sc_lat.weight)
        # leads (module docstring); none of them draws a parameter unless switched on
        self.sc_order = bool(cfg.get("sc_order", False))
        self.sc_code = int(cfg.get("sc_code", 0))
        self.sc_code_pool = int(cfg.get("sc_code_pool", 8))
        self.sc_code_w = float(cfg.get("sc_code_w", 1.0))
        wide_tables = cfg.get("sc_wide_tables")
        self.sc_wide_narrow = bool(cfg.get("sc_wide_narrow", False))
        if self.sc_order and not wide_tables:
            raise ValueError("sc_order needs sc_wide_tables")
        if self.sc_code and (self.sc_latent or self.sc_order or wide_tables):
            raise ValueError("sc_code is not combined with sc_latent, sc_order or sc_wide_tables")
        self.sc_wide_train = None
        if wide_tables:
            from minicandi.iterative import typical_cout
            self.sc_wide_train = typical_cout(wide_tables)
        grp = [0 if assay_class(t) in ("accessibility_dnase", "accessibility_atac", "control")
               else 2 if assay_class(t) == "broad_histone" else 1 for t in TRACKS]
        self.register_buffer("sc_group", torch.tensor(grp, dtype=torch.long), persistent=False)
        if self.sc_code:
            self.sc_keep_zg = True
            self.sc_code_out = nn.Linear(self.chans[0], self.sc_code)
            self.sc_code_rec = nn.Linear(self.sc_code, len(TRACKS))
            self.sc_lat = nn.Linear(self.sc_code, self.chans[0], bias=False)
            nn.init.zeros_(self.sc_lat.weight)
        self.register_buffer("sc_step", torch.zeros((), dtype=torch.long))
        self.register_buffer("sc_salt", torch.randint(0, 2 ** 31 - 1, ()))

    def _draw(self) -> int:
        rng = np.random.default_rng([int(self.sc_salt), int(self.sc_step)])
        self.sc_step += 1
        return int(rng.choice(len(self.sc_probs), p=self.sc_probs))

    def _features(self, out: dict, y_avail: torch.Tensor, pool: int = 1,
                  detach: bool = True) -> torch.Tensor:
        core, n_core = out["core"].float(), out["n_core"].float()
        if detach:
            core, n_core = core.detach(), n_core.detach()
        core = core.clamp(0.0, CORE_MAX)
        f = [torch.log1p(core)]
        if self.sc_uncertainty:
            f.append((-0.5 * torch.log(n_core)).clamp(-5.0, 4.0))
        else:
            f.append(torch.zeros_like(core))
        f.append(torch.ones_like(core))
        f = torch.stack(f, dim=-1) * y_avail[:, None, :, None].to(core.dtype)
        if pool > 1:       # block means over the genome axis: the coarse draft
            f = torch.cat([self._pool(f[..., :2], pool, mean=True), f[..., 2:]], dim=-1)
        return f

    @staticmethod
    def _pool(x: torch.Tensor, p: int, mean: bool, expand: bool = True) -> torch.Tensor:
        """Block means (or sums) of [B, L, ...] over blocks of `p` bins; L must divide."""
        B, L = x.shape[:2]
        if L % p:
            raise ValueError(f"sc_draft_pool {p} does not divide the window of {L} bins")
        y = x.reshape(B, L // p, p, *x.shape[2:])
        y = y.mean(2) if mean else y.sum(2)
        return y.repeat_interleave(p, dim=1) if expand else y

    def _draft_loss(self, out: dict, batch: dict, pool: int) -> torch.Tensor:
        mask = C_loss_mask(batch)
        y = batch["y_counts"]
        if pool == 1:
            return C_nb_nll(out["n"], out["mu"], y, mask)
        s = lambda t: self._pool(t.float(), pool, mean=False, expand=False)     # noqa: E731
        full = self._pool(mask.float(), pool, mean=True, expand=False) == 1.0
        return C_nb_nll(s(out["n"]), s(out["mu"]), s(y), full)

    def _with_dial(self, f, y_avail, shape, left: int):
        """The recycled features plus the effort dial: rounds left after this pass, over 4."""
        B, L, A = shape
        if f is None:
            f = torch.zeros(B, L, A, 3, device=y_avail.device)
        d = torch.full((B, L, A, 1), min(left, 4) / 4.0, device=f.device, dtype=f.dtype)
        return torch.cat([f, d * y_avail[:, None, :, None].to(f.dtype)], dim=-1)

    def _widen(self, batch: dict, typ=None) -> dict:
        """The batch with every other missing assay requested at its class-typical C'."""
        typ = (self.sc_wide if typ is None else typ).to(batch["c_out"].device)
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

    def _forward_order(self, batch: dict) -> dict:
        """Ordered imputation (module docstring): one step per assay class, easy first."""
        want = batch["y_avail"].bool()
        wide = self._widen(batch, self.sc_wide_train)
        req_all = wide["y_avail"].bool()
        grp = self.sc_group.to(req_all.device)
        last_g = 2 if self.training else int(grp[want.any(0)].max()) if bool(want.any()) else 0
        prev = final = None
        for g in range(last_g + 1):
            req = req_all & (grp == g)[None]
            if not bool(req.any()):
                continue
            b = {**wide, "y_avail": req}
            if prev is not None:
                b["sc_prev"] = prev
            out = MM.Model.forward(self, b)
            f = self._features(out, req)
            prev = f if prev is None else prev + f       # classes are disjoint: a sum is a merge
            if final is None:
                final = dict(out)
            else:
                mine = (grp == g)
                for k, v in out.items():
                    if torch.is_tensor(v) and v.dim() >= 3 and v.shape[2] == mine.shape[0]:
                        final[k] = torch.where(mine.view(1, 1, -1, *([1] * (v.dim() - 3))), v, final[k])
                    elif k not in final or not torch.is_tensor(v):
                        final[k] = v
        return final if final is not None else MM.Model.forward(self, batch)

    def _forward_code(self, batch: dict) -> dict:
        """The low-dimensional draft (module docstring): pass 1 writes a code, pass 2 reads it."""
        p = self.sc_code_pool
        MM.Model.forward(self, batch)
        code = self._pool(self.sc_code_out(self._sc_zg), p, mean=True, expand=False)   # [B, L/p, c]
        out = MM.Model.forward(self, {**batch, "sc_latent": code.repeat_interleave(p, dim=1)})
        if self.training and self.sc_code_w > 0:
            x_ok = batch["x_avail"].bool()[:, None, :] & ~batch["x_bin_mask"].bool()
            y_ok = C_loss_mask(batch)
            obs = torch.where(y_ok, batch["y_counts"], batch["x_counts"]).float()
            ok = self._pool((x_ok | y_ok).float(), p, mean=True, expand=False) == 1.0
            tgt = torch.log1p(self._pool(obs, p, mean=True, expand=False))
            err = (self.sc_code_rec(code).float() - tgt) ** 2
            out = {**out, "aux_loss": self.sc_code_w * (err * ok).sum() / ok.sum().clamp_min(1)}
        return out

    def forward(self, batch: dict) -> dict:
        if self.sc_order:
            return self._forward_order(batch)
        if self.sc_code:
            return self._forward_code(batch)
        draft_batch = None                    # sc_wide_narrow: the widened batch of the draft passes
        typ = self.sc_wide_train if self.training else self.sc_wide
        if typ is not None and self.sc_wide_narrow:
            draft_batch = self._widen(batch, typ)
        elif typ is not None:
            batch = self._widen(batch, typ)
        y_avail = batch["y_avail"].bool()
        y_draft = y_avail if draft_batch is None else draft_batch["y_avail"].bool()
        if self.training:
            extra = self._draw()
        else:
            extra = max(int(self.sc_eval_iters), 1) - 1
            if extra and self.sc_ctl_plain and batch.get("meta") is not None \
                    and batch.get("meta") is self._sc_last_meta \
                    and bool(y_avail[:, CONTROL_INDEX].all()):
                extra = 0
            self._sc_last_meta = batch.get("meta") if extra else self._sc_last_meta
        total = extra + 1
        prev = lat = aux = None
        sup = self.training and self.sc_sup > 0
        shape = batch["x_counts"].shape[:3]
        stop = (not self.training) and self.sc_stop_tol > 0 and total > 1
        done = final = None
        used = torch.full((shape[0],), float(total), device=y_avail.device)

        def call(r):
            b = batch if draft_batch is None or r == total - 1 else draft_batch
            p = self._with_dial(prev, y_avail, shape, total - 1 - r) if self.sc_dial else prev
            if p is not None:
                b = {**b, "sc_prev": p}
                if self.sc_latent and lat is not None:
                    b["sc_latent"] = lat
            return MM.Model.forward(self, b)

        for r in range(total):
            last = r == total - 1
            through = self.training and r >= total - self.sc_bptt      # gradient through this round
            if last or sup or through:
                out = call(r)
            else:
                with torch.no_grad():
                    out = call(r)
            if stop:
                if final is None:
                    final = dict(out)
                    done = torch.zeros(shape[0], dtype=torch.bool, device=y_avail.device)
                else:
                    for k, v in out.items():
                        if torch.is_tensor(v) and v.dim() >= 1 and v.shape[0] == shape[0]:
                            keep = done.view(-1, *([1] * (v.dim() - 1)))
                            final[k] = torch.where(keep, final[k], v)
            if last:
                break
            pool = self.sc_pools[min(r, len(self.sc_pools) - 1)]
            if sup:
                d = self._draft_loss(out, batch, pool)
                aux = d if aux is None else aux + d
            new = self._features(out, y_draft, pool, detach=not (through and not last))
            if stop:
                if prev is not None:
                    w = y_draft[:, None, :].to(new.dtype)
                    change = ((new[..., 0] - prev[..., 0]).abs() * w).sum((1, 2)) \
                        / (w.sum((1, 2)) * shape[1]).clamp_min(1.0)
                    now = (change < self.sc_stop_tol) & ~done
                    used = torch.where(now, torch.full_like(used, float(r + 1)), used)
                    done = done | now
                    if bool(done.all()):
                        break
            prev = new
            lat = self._sc_z if self.sc_latent else None
        if stop:
            out = final
        if not self.training:
            self.sc_rounds = [self.sc_rounds[0] + float(used.sum()), self.sc_rounds[1] + shape[0]]
        if aux is not None:
            out = {**out, "aux_loss": self.sc_sup * aux / extra}
        return out
