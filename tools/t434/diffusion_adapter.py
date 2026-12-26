"""t434 diffusion: the adapter of the shared scoring kit (explore/evalkit, README section 4).

    DF_SPEC="K=4,S=4,end=0.5" score.sh RUN OUT.json --code <this tree> --adapter t434.diffusion_adapter:sampler

`DF_SPEC` is the evaluation spec of tools/minicandi/diffusion_head.py ("" = one plain pass). The
random draws of the sampler are seeded per call (a counter), so a rerun gives the same numbers.
"""
import os

import torch

from pathlib import Path

from score import remap_cfg


def sampler(run, device):
    from minicandi.registry import build_model
    ck = torch.load(Path(run) / "ckpt.pt", map_location="cpu", weights_only=False)
    cfg = remap_cfg(dict(ck["config"]))
    with torch.random.fork_rng(devices=[]):
        model = build_model(cfg)
    model.load_state_dict(ck["state_dict"])
    model = model.to(device).eval()
    model.df_spec = os.environ.get("DF_SPEC", "")
    calls = [0]

    def predict(batch):
        torch.manual_seed(20261225 + calls[0])
        calls[0] += 1
        o = model(batch)
        return {"mu": o["mu"], "n": o["n"]}
    return predict, cfg
