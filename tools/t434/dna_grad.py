"""t434 dna-encoder investigation, step 1d: is the DNA path alive in training? (exploration only)

    python -m tools.t434.dna_grad --run RUN --out OUT.json [--batches 8]

On training batches of the run's own config (chr1 pilot slice), for the trained checkpoint and for the
same model at initialization (seed of the run; the Pearson statistics of the input transform are
copied from the checkpoint): the gradient norm and weight norm of each module group; the weight norm
of the DNA half against the count half of the bottleneck join (`fuse`) and of the first decoder
block of each level (`dec1[i]`, inputs: upsampled features, count skip, DNA skip); the root mean
square of the DNA skips against the count skips.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT / "tools", ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import train as T  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402
from minicandi.registry import build_model  # noqa: E402
from t434.iter_pilot_train import restrict  # noqa: E402

GROUPS = {"dna_encoder": ("dna.",), "dna_tower": ("dna_tower.",), "count_tower": ("count_tower.",),
          "stem_and_track_input": ("stem.", "track_in.", "avg_in.", "in_inj.", "mask.", "track_emb_in"),
          "fuse": ("fuse.",), "attention": ("attn.",), "decoder": ("up.", "dec1.", "dec2.", "steer."),
          "head": ("to_head.", "head_", "nb.", "out_inj.", "track_emb_out")}


def measure(model, batches, cfg, dev) -> dict:
    model.train()
    acts = {}

    def hook(name):
        def f(_m, _i, o):
            skips, bottom = o
            acts.setdefault(name, []).append([float(s.detach().pow(2).mean().sqrt()) for s in skips]
                                             + [float(bottom.detach().pow(2).mean().sqrt())])
        return f
    hs = [model.dna_tower.register_forward_hook(hook("dna")), model.count_tower.register_forward_hook(hook("count"))]
    g2 = {k: 0.0 for k in GROUPS}; losses = []
    for b in batches:
        model.zero_grad()
        loss = T.step_loss(model, T.to_device(b, dev), cfg)
        loss.backward(); losses.append(float(loss))
        for n, p in model.named_parameters():
            if p.grad is None:
                continue
            for k, pre in GROUPS.items():
                if n.startswith(pre):
                    g2[k] += float(p.grad.pow(2).sum()) / len(batches)
    for h in hs:
        h.remove()
    w2 = {k: 0.0 for k in GROUPS}; cnt = {k: 0 for k in GROUPS}
    for n, p in model.named_parameters():
        for k, pre in GROUPS.items():
            if n.startswith(pre):
                w2[k] += float(p.detach().pow(2).sum()); cnt[k] += p.numel()
    d = model.fuse.weight.shape[0]
    fw = model.fuse.weight.detach()
    join = {"fuse_count_half": float(fw[:, :d].norm()), "fuse_dna_half": float(fw[:, d:].norm())}
    for i, blk in enumerate(model.dec1):
        w = blk.conv.weight.detach(); c = w.shape[0]
        join[f"dec1_{i}"] = {"upsampled": float(w[:, :c].norm()), "count_skip": float(w[:, c:2 * c].norm()),
                             "dna_skip": float(w[:, 2 * c:].norm())}
    return {"loss": float(np.mean(losses)),
            "groups": {k: {"params": cnt[k], "grad_rms_per_param": (g2[k] / max(cnt[k], 1)) ** 0.5,
                           "weight_rms": (w2[k] / max(cnt[k], 1)) ** 0.5,
                           "grad_norm": g2[k] ** 0.5} for k in GROUPS},
            "join_weight_norms": join,
            "activation_rms_levels_then_bottom": {k: np.mean(v, 0).tolist() for k, v in acts.items()}}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--tables", default="/project/compbio-lab/mfa76/t434_iter/pt_tr/tables/eic")
    ap.add_argument("--batches", type=int, default=8)
    a = ap.parse_args(argv)
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    ck = torch.load(Path(a.run) / "ckpt.pt", map_location="cpu", weights_only=False)
    cfg = T.full_config(dict(ck["config"]))
    seed = int(json.loads((Path(a.run) / "run.json").read_text()).get("seed", 0))
    restrict()
    ds = OnionDataset(a.tables, "train", cfg, seed)
    rng = np.random.default_rng([seed, 99])
    batches = [ds.batch(int(cfg["batch_size"]), rng) for _ in range(a.batches)]
    out = {}
    trained = build_model(cfg); trained.load_state_dict(ck["state_dict"])
    out["trained"] = measure(trained.to(dev), batches, cfg, dev)
    torch.manual_seed(seed)
    init = build_model(cfg)
    sd = init.state_dict()
    for k, v in ck["state_dict"].items():       # buffers only (the input transform's statistics)
        if k not in dict(init.named_parameters()):
            sd[k] = v
    init.load_state_dict(sd)
    out["init"] = measure(init.to(dev), batches, cfg, dev)
    # one optimizer step from the initialization, then the gradients again (the head starts at zero)
    opt = torch.optim.AdamW(init.parameters(), lr=1e-3)
    for b in batches[:3]:
        opt.zero_grad(); T.step_loss(init, T.to_device(b, dev), cfg).backward(); opt.step()
    out["after_3_steps"] = measure(init, batches, cfg, dev)
    Path(a.out).write_text(json.dumps(out, indent=1))
    for k, v in out.items():
        print(k, "loss %.4f" % v["loss"])
        for g, r in v["groups"].items():
            print(f"  {g:22s} params {r['params']:7d} grad_rms {r['grad_rms_per_param']:.3e} weight_rms {r['weight_rms']:.3e} grad_norm {r['grad_norm']:.3e}")
        print("  join", json.dumps(v["join_weight_norms"]))
        print("  act", json.dumps(v["activation_rms_levels_then_bottom"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
