"""t434 evalkit: example adapters (the interface a variant must implement; see README.md).

An adapter is `function(run_dir, device) -> (predict, config)`:
  config   the dataset config of the run (at least what tools/minicandi/dataset.py reads:
           context_bins, average_input, control_input, dna, ...); the pilot's ckpt["config"] works.
  predict  callable(batch) -> dict, batch = one minicandi contract batch already on the device.
           Return "mu" [B, L, A] (mean count per 25 bp bin at the requested output covariates),
           and optionally "n" [B, L, A] (negative-binomial size) or "samples" [S, B, L, A] (count
           draws). With "samples" and no "mu", the mean of the samples is the mean.
Use:  score.sh RUN OUT.json --adapter adapters_example:mean_only   (the kit folder is on sys.path)
"""
import torch

from score import load_default


def mean_only(run, device):
    """The plain pilot with its size withheld: signal measures only, no nll and no crps."""
    model, cfg = load_default(run, device)
    return (lambda batch: {"mu": model(batch)["mu"]}), cfg


def nb_samples(run, device, draws: int = 32):
    """The plain pilot as a sampler: 32 negative-binomial draws per bin, no mu and no n returned.
    It shows the path of a diffusion variant: crps from the draws, no nll."""
    model, cfg = load_default(run, device)

    def predict(batch):
        o = model(batch)
        n, mu = o["n"].double().clamp(1e-3, 1e4), o["mu"].double().clamp(1e-4, 1e6)
        g = torch.Generator(device=mu.device).manual_seed(0)
        lam = torch._standard_gamma(n.expand(draws, *n.shape).contiguous(), generator=g) * (mu / n)
        return {"samples": torch.poisson(lam, generator=g)}
    return predict, cfg
