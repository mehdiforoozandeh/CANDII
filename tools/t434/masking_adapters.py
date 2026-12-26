"""t434 masking round 2: evalkit adapters that remove one information source at scoring time.

    score.sh RUN OUT.json --code <this tree> --adapter t434.masking_adapters:dna_n
An ablation of the input only; the model is the run's checkpoint, unchanged. No calibration.
  dna_n     every base of x_dna is N (code 4, the value the dataset writes past a chromosome end)
  avg_zero  the cross-cell average input is zero in every bin
  both      the two together
"""
import torch

from score import load_default


def _wrap(run, device, dna: bool, avg: bool):
    model, cfg = load_default(run, device)

    def predict(batch):
        b = dict(batch)
        if dna and "x_dna" in b:
            b["x_dna"] = torch.full_like(b["x_dna"], 4)
        if avg and "avg" in b:
            b["avg"] = torch.zeros_like(b["avg"])
        o = model(b)
        return {"mu": o["mu"], "n": o["n"]}
    return predict, cfg


def dna_n(run, device):
    return _wrap(run, device, True, False)


def avg_zero(run, device):
    return _wrap(run, device, False, True)


def both(run, device):
    return _wrap(run, device, True, True)
