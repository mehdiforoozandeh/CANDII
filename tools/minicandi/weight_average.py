"""Weight averages along one training run (t434 next/single): one model that stands in for a seed
ensemble at 1x inference cost.

Config key `weight_average` (default absent = off; without it the run is bit-identical):

    {"ema": [0.99, 0.999],      per-step decays of exponential moving averages of the weights
     "ema_start": 0.5,          the EMAs start (as a copy of the weights) at this fraction of the steps
     "swa_start": 0.75,         a uniform average of the weights over every step from this fraction on
     "snapshots": [0.8, 0.9]}   plain copies of the weights at these fractions of the steps

Every entry is optional. The averager only READS the model after each optimizer step: it draws no
random number and changes no weight, so `ckpt.pt`, `log.jsonl` and the batch stream of a run with
the key equal those of the run without it (apart from the config stored in the checkpoint).

Output, written when the run ends (and each snapshot when its step is reached):
`<out>/avg/<name>/ckpt.pt`, the pinned checkpoint dict with the averaged `state_dict`; names are
`ema_<decay>`, `swa`, `snap_<fraction>`. `registry.load_run(<out>/avg/<name>)` loads it. Float
tensors (parameters and float buffers) are averaged; every other buffer is copied from the live
model. The models here use GroupNorm and LayerNorm only, so an averaged model needs no pass over
data to refresh normalization statistics.

Resume: `state()` goes into train_state.pt and `load()` restores it, so k steps, a resume, then
n - k steps give the averages of n steps.
"""
from __future__ import annotations

import math

import torch

KEYS = ("ema", "ema_start", "swa_start", "snapshots")


def _name(prefix: str, v: float) -> str:
    return f"{prefix}_{v:g}"


class WeightAverager:
    def __init__(self, spec: dict, total_steps: int):
        bad = sorted(set(spec) - set(KEYS))
        if bad:
            raise ValueError(f"weight_average: unknown keys {bad}; known {KEYS}")
        self.total = int(total_steps)
        self.decays = [float(d) for d in spec.get("ema", [])]
        if any(not 0.0 < d < 1.0 for d in self.decays):
            raise ValueError(f"weight_average.ema: decays must be in (0, 1): {self.decays}")
        self.ema_start = self._step(spec.get("ema_start", 0.5))
        self.swa_start = self._step(spec["swa_start"]) if "swa_start" in spec else None
        self.snaps = {_name("snap", float(f)): self._step(f) for f in spec.get("snapshots", [])}
        self.ema: dict[str, dict] = {}          # name -> state dict of float tensors
        self.swa: dict | None = None
        self.swa_n = 0

    def _step(self, frac) -> int:
        frac = float(frac)
        if not 0.0 <= frac <= 1.0:
            raise ValueError(f"weight_average: fraction {frac} not in [0, 1]")
        return max(1, min(self.total, int(math.ceil(frac * self.total))))

    @staticmethod
    def _floats(model) -> dict:
        return {k: v.detach().to("cpu", torch.float64, copy=True)
                for k, v in model.state_dict().items() if v.is_floating_point()}

    def update(self, model, step: int) -> list[str]:
        """Call after optimizer step number `step` (1-based). Returns the snapshot names due now."""
        cur = None
        if self.decays and step >= self.ema_start:
            cur = self._floats(model)
            for d in self.decays:
                name = _name("ema", d)
                sh = self.ema.get(name)
                if sh is None:
                    self.ema[name] = {k: v.clone() for k, v in cur.items()}
                else:
                    for k, v in cur.items():
                        sh[k].mul_(d).add_(v, alpha=1.0 - d)
        if self.swa_start is not None and step >= self.swa_start:
            cur = self._floats(model) if cur is None else cur
            self.swa_n += 1
            if self.swa is None:
                self.swa = {k: v.clone() for k, v in cur.items()}
            else:
                for k, v in cur.items():
                    self.swa[k].add_((v - self.swa[k]) / self.swa_n)
        return [n for n, s in self.snaps.items() if s == step]

    def averaged(self) -> dict[str, dict]:
        out = dict(self.ema)
        if self.swa is not None:
            out["swa"] = self.swa
        return out

    @staticmethod
    def merged(model, floats: dict | None) -> dict:
        """The model's state_dict with its float tensors replaced by `floats` (None: a plain copy)."""
        sd = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        if floats is not None:
            if set(floats) != {k for k, v in sd.items() if v.is_floating_point()}:
                raise ValueError("weight_average: the averaged keys differ from the model's")
            for k, v in floats.items():
                sd[k] = v.to(sd[k].dtype)
        return sd

    def state(self) -> dict:
        return {"ema": self.ema, "swa": self.swa, "swa_n": self.swa_n}

    def load(self, st: dict) -> None:
        self.ema, self.swa, self.swa_n = dict(st["ema"]), st["swa"], int(st["swa_n"])


def soup(ckpt_paths: list, out_dir) -> dict:
    """The uniform average of several checkpoints of ONE architecture (a "soup"): float tensors are
    averaged, every other tensor must be equal in all members and is copied. Meant for runs that
    share most of their training (branches started with `init_from` from one checkpoint); weights
    of unrelated runs do not average to a useful model. Writes `<out_dir>/ckpt.pt` (the pinned
    dict; config, tables_sha256 and git_sha of the first member; windows_seen = the members' sum)
    and returns it."""
    from pathlib import Path
    cks = [torch.load(Path(p), map_location="cpu", weights_only=False) for p in ckpt_paths]
    if len(cks) < 2:
        raise ValueError("soup: want at least 2 checkpoints")
    first = cks[0]
    sd = {}
    for k, v in first["state_dict"].items():
        vs = [c["state_dict"][k] for c in cks]
        if any(x.shape != v.shape for x in vs):
            raise ValueError(f"soup: {k} differs in shape between the members")
        if v.is_floating_point():
            sd[k] = torch.stack([x.double() for x in vs]).mean(0).to(v.dtype)
        else:
            if any(not torch.equal(x, v) for x in vs):
                raise ValueError(f"soup: the non-float tensor {k} differs between the members")
            sd[k] = v.clone()
    if any(set(c["state_dict"]) != set(sd) or c["param_count"] != first["param_count"]
           or c["tables_sha256"] != first["tables_sha256"] for c in cks):
        raise ValueError("soup: the members differ in keys, parameter count or tables")
    ck = dict(first, state_dict=sd, windows_seen=int(sum(c["windows_seen"] for c in cks)))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / "ckpt.pt.tmp"
    torch.save(ck, tmp)
    tmp.replace(out / "ckpt.pt")
    return ck


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="uniform average of checkpoints (soup)")
    ap.add_argument("--out", required=True)
    ap.add_argument("ckpts", nargs="+")
    a = ap.parse_args()
    ck = soup(a.ckpts, a.out)
    print(f"soup of {len(a.ckpts)} checkpoints -> {a.out}/ckpt.pt ({ck['param_count']} parameters)")
