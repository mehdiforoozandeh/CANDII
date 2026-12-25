"""Iterative imputation at inference (t434 iter, family A): no training, any miniCANDI checkpoint.

The model imputes every missing assay of a cell in one pass. Here its own predictions of the OTHER
missing assays ("fills") are fed back as inputs, and the requested target is predicted again.
The wrapper lives around `model.forward`, so the core store, the board (4) store and predict.py
use it unchanged. `registry.load_run` applies it when the environment names a spec:

    MINICANDI_ITER="k=4,fill=mean,order=conf"     MINICANDI_ITER_TABLES=<tables dir>

Spec keys (comma separated; absent or k=1 = today's forward, the very same call):
  k      total forward passes per batch: k - 1 fill passes, then the final pass of the request
  fill   how a predicted track is presented as an input
           mean    its expected count mu, a float (no rounding), at the fill's request C'
           sample  one negative-binomial draw NB(n, mu): it looks like a real library of that depth
  order  all     pass 1 predicts every fill from the observed inputs. A later pass re-predicts one
                 half of the fills from the observed inputs and the other half (the halves
                 alternate), so a fill is never predicted with itself visible.
         conf    confidence-ordered filling (MaskGIT style; "one assay at a time" at k = fills + 1):
                 after each fill pass the most confident fills not yet committed are committed and
                 frozen, an equal share per pass; later passes predict the rest from the observed
                 inputs and the committed fills. Confidence of a track = mean over bins of log n
                 (n = the NB size: a large n is a tight gamma rate).
  frac   (conf) share of the fills committed by the last fill pass (default 1.0)
  self   1: the last fill pass also predicts the requested targets (still hidden), and the final
         pass sees that prediction of the target as an input at the target's own C'. Default 0.
  fdepth log2 of the depth (reads) at which the fills are requested and presented, in place of
         the class-typical 50 M reads (0 = off). A shallow fill is weak evidence for the model.
  wide   (self-conditioning models only) 1: every pass also requests the other missing assays
         of the cell at their class-typical C', so the recycled channels carry them too;
         2: the same on the draft passes only, the last pass requests the targets alone
  stop   (self-conditioning models only) tolerance > 0: a window stops as soon as its recycled
         prediction changes by less than this (mean absolute change of log1p) between two rounds
  seed   seed of the `sample` draws (default 0); the draw also depends on the batch position
  ctl_plain  1: a second call on the same windows (same `meta` object) that requests the control
         track is answered by the plain forward. tools/t434/core.py asks the predicted control that
         way; the control then equals the k = 1 control and costs one pass.

Fill request C' and input C: every fill is requested at the class-typical training covariates of
its assay class (`tools.t406.fair_protocol.typical_meta`: median of numeric columns, mode of
categorical ones, depth 50 M reads) over the in_eic == train rows of MINICANDI_ITER_TABLES, and
enters as an input with the same vector as its C (K = K_META only; `qc_on_input` is refused).
The control track is never a fill. Nothing is fitted; no scored experiment is read.
"""
from __future__ import annotations

import os
import sys
import zlib
from pathlib import Path

import numpy as np
import torch

_TOOLS = Path(__file__).resolve().parents[1]
for _p in (_TOOLS, _TOOLS.parent):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import contract as C  # noqa: E402

ENV, ENV_TABLES = "MINICANDI_ITER", "MINICANDI_ITER_TABLES"
DEFAULT = {"k": 1, "fill": "mean", "order": "all", "frac": 1.0, "self": 0, "seed": 0,
           "ctl_plain": 0, "fdepth": 0.0, "wide": 0, "stop": 0.0}
FILLS, ORDERS = ("mean", "sample"), ("all", "conf")


def parse_spec(text) -> dict:
    """The spec dict of "k=4,fill=mean,..."; None or "" gives the default (k = 1)."""
    spec = dict(DEFAULT)
    for part in (text or "").replace(";", ",").split(","):
        part = part.strip()
        if not part:
            continue
        key, _, val = part.partition("=")
        if key not in DEFAULT:
            raise ValueError(f"{ENV}: unknown key {key!r} in {text!r}")
        spec[key] = float(val) if key in ("frac", "fdepth", "stop") else val if key in ("fill", "order") else int(val)
    if spec["k"] < 1 or spec["fill"] not in FILLS or spec["order"] not in ORDERS \
            or not 0.0 < spec["frac"] <= 1.0:
        raise ValueError(f"{ENV}: bad spec {spec}")
    return spec


def typical_cout(tables) -> torch.Tensor:
    """[A, K_META] float32: the class-typical training C' of each track's class; NaN rows for the
    control and for a class with no training row."""
    from minicandi.covariates import NUMERIC, CovariateEncoder, load_covariates_json
    from tools.t406 import fair_protocol as FP
    enc = CovariateEncoder(load_covariates_json(Path(tables) / "covariates.json"))
    rows = FP.read_tsv(Path(tables) / "measurements.tsv")
    out = torch.full((C.A, C.K_META), float("nan"))
    typ = {}
    for a, track in enumerate(C.ASSAYS):
        cls = C.assay_class(track)
        if cls not in typ:
            tr = [r for r in rows if r.get("in_eic") == "train" and r.get("assay_class") == cls]
            typ[cls] = FP.typical_meta([enc.meta(r) for r in tr], C.META_COLUMNS,
                                       set(NUMERIC)) if tr else None
        if typ[cls] is not None:
            out[a] = torch.tensor(typ[cls], dtype=torch.float32)
    return out


def _batch_key(batch) -> int:
    m = (batch.get("meta") or [{}])[0]
    return zlib.crc32(f"{m.get('chrom')}:{m.get('start_bin')}:{m.get('cell')}".encode())


class FillIterator(torch.nn.Module):
    """`forward(batch)` of `model` with k - 1 fill passes before it (module docstring)."""

    def __init__(self, model: torch.nn.Module, spec: dict, typical: torch.Tensor):
        super().__init__()
        self.model = model
        self.spec = dict(spec)
        self.register_buffer("typical", typical.float(), persistent=False)
        self._last_meta = None
        self.passes = 0                      # forward passes of the inner model (for the tests)

    def __getattr__(self, name):
        try:
            return super().__getattr__(name)
        except AttributeError:
            return getattr(super().__getattr__("model"), name)

    def _present(self, out, batch) -> torch.Tensor:
        mu = out["mu"].detach().float().clamp(0.0, 1e6)
        if self.spec["fill"] == "mean":
            return mu
        n = out["n"].detach().float().clamp(1e-3, 1e4)
        rng = np.random.default_rng([int(self.spec["seed"]), _batch_key(batch), self.passes])
        p = (n / (n + mu)).cpu().numpy().astype(np.float64).clip(1e-12, 1.0)
        draw = rng.negative_binomial(n.cpu().numpy().astype(np.float64), p)
        return torch.as_tensor(draw, dtype=torch.float32, device=mu.device)

    def _call(self, batch):
        self.passes += 1
        return self.model(batch)

    def forward(self, batch: dict) -> dict:
        s = self.spec
        k = int(s["k"])
        y_avail = batch["y_avail"].bool()
        if k <= 1:
            return self._call(batch)
        if s["ctl_plain"] and batch.get("meta") is not None and batch.get("meta") is self._last_meta \
                and bool(y_avail[:, C.CONTROL_INDEX].all()):
            return self._call(batch)
        if batch["c_in"].shape[-1] != C.K_META:
            raise ValueError("iterative fills need c_in of K_META columns (qc_on_input = false)")
        x_avail = batch["x_avail"].bool()
        dev = x_avail.device
        typ = self.typical.to(dev).clone()
        if s["fdepth"]:
            typ[:, C.LOG2_DEPTH_COL] = float(s["fdepth"])
        ok = torch.isfinite(typ).all(-1)
        ok[C.CONTROL_INDEX] = False
        fill = ~x_avail & ~y_avail & ok[None]                       # [B, A] the other missing assays
        own = y_avail & ~x_avail if s["self"] else torch.zeros_like(fill)
        own[:, C.CONTROL_INDEX] = False
        typ0 = torch.nan_to_num(typ)[None].expand(fill.shape[0], -1, -1)
        c_fill = torch.where(fill[..., None], typ0.to(batch["c_out"].dtype), batch["c_out"])
        x = batch["x_counts"].float().clone()
        avail = x_avail.clone()
        c_in = batch["c_in"].clone()
        shown = torch.zeros_like(fill)                               # fills given as inputs now
        value = torch.zeros_like(x)                                  # the current fill values
        half = (torch.arange(fill.shape[1], device=dev) % 2 == 0)[None].expand_as(fill)
        n_fill = fill.sum(1)                                         # [B]

        def state(show):
            xs = torch.where(show[:, None, :], value, x)
            cs = torch.where(show[..., None], typ0.to(c_in.dtype), c_in)
            return xs, avail | show, cs

        def ask(req, show, with_own=False):
            r = req | (own if with_own else torch.zeros_like(req))
            xs, av, cs = state(show)
            b = dict(batch)
            b.update(x_counts=xs, x_avail=av, c_in=cs, y_avail=r,
                     c_out=torch.where(r[..., None], c_fill, torch.zeros_like(c_fill)),
                     y_kind=torch.where(r, torch.full_like(batch["y_kind"], C.KIND_IMPUTE),
                                        torch.zeros_like(batch["y_kind"])))
            return self._call(b)

        own_value = None
        for r in range(1, k):
            last = r == k - 1
            if s["order"] == "all":
                if r == 1:
                    req, show = fill, torch.zeros_like(fill)
                else:
                    grp = half if r % 2 == 0 else ~half
                    req, show = fill & grp, fill & ~grp
                out = ask(req, show, with_own=last)
                value = torch.where(req[:, None, :], self._present(out, batch), value)
                shown = fill
            else:
                req = fill & ~shown
                out = ask(req, shown, with_own=last)
                pres = self._present(out, batch)
                conf = torch.log(out["n"].detach().float().clamp_min(1e-3)).mean(1)   # [B, A]
                conf = torch.where(req, conf, torch.full_like(conf, -float("inf")))
                want = torch.ceil(n_fill.float() * float(s["frac"]) * r / (k - 1)).long()
                add = (want - shown.sum(1)).clamp_min(0)                              # [B]
                rank = conf.argsort(dim=1, descending=True).argsort(dim=1)
                commit = req & (rank < add[:, None])
                value = torch.where(commit[:, None, :], pres, value)
                shown = shown | commit
            if last and s["self"]:
                own_value = self._present(out, batch)
        xs, av, cs = state(shown)
        if own_value is not None:                    # the target's own prediction, at its own C'
            xs = torch.where(own[:, None, :], own_value, xs)
            av = av | own
            cs = torch.where(own[..., None], batch["c_out"].to(cs.dtype), cs)
        b = dict(batch)
        b.update(x_counts=xs, x_avail=av, c_in=cs)
        self._last_meta = batch.get("meta")
        return self._call(b)


def wrap_from_env(model: torch.nn.Module, config: dict) -> torch.nn.Module:
    """`registry.load_run`'s hook. Without MINICANDI_ITER (or with k = 1) it returns `model`
    itself. A self-conditioning model (selfcond_head.py) iterates by itself: its `sc_eval_iters`
    is set. Any other model is wrapped in `FillIterator`."""
    text = os.environ.get(ENV, "").strip()
    if not text:
        return model
    spec = parse_spec(text)
    if hasattr(model, "sc_in"):
        model.sc_eval_iters = int(spec["k"])
        model.sc_ctl_plain = bool(spec["ctl_plain"])
        model.sc_stop_tol = float(spec["stop"])
        if spec["wide"]:
            tables = os.environ.get(ENV_TABLES, "").strip()
            if not tables:
                raise ValueError(f"{ENV} wide=1: {ENV_TABLES} must name the tables directory")
            model.sc_wide = typical_cout(tables)
            model.sc_wide_narrow = model.sc_wide_narrow or spec["wide"] == 2
        print(f"iterative: self-conditioning model, {spec['k']} passes", flush=True)
        return model
    if spec["k"] <= 1:
        return model
    tables = os.environ.get(ENV_TABLES, "").strip()
    if not tables:
        raise ValueError(f"{ENV} is set: {ENV_TABLES} must name the tables directory")
    print(f"iterative: fill iteration {spec} (typical C' from {tables})", flush=True)
    return FillIterator(model, spec, typical_cout(tables))


__all__ = ["ENV", "ENV_TABLES", "FillIterator", "parse_spec", "typical_cout", "wrap_from_env"]
