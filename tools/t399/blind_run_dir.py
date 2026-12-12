#!/usr/bin/env python3
"""t399: a run dir for the blind pass: a copy of a trained run whose checkpoint config reads the
blind Average (as t390 made rcp_combo_w2x_unet/seed0_blindavg).

    python tools/t399/blind_run_dir.py --src <run dir> --average <blind average.h5> --out <run dir>

Copies run.json and DONE, rewrites ckpt.pt with config["average_h5"] replaced, checks every tensor
of the model state is unchanged, and writes SOURCE.md with both sha256 values.
"""
import argparse
import hashlib
import shutil
from pathlib import Path

import torch


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    for k in ("src", "average", "out"):
        ap.add_argument(f"--{k}", required=True)
    a = ap.parse_args()
    src, out = Path(a.src), Path(a.out)
    if out.exists():
        raise SystemExit(f"{out} exists")
    if not Path(a.average).is_file():
        raise SystemExit(f"no {a.average}")
    tmp = out.with_name(out.name + ".tmp")
    tmp.mkdir(parents=True)
    ck = torch.load(src / "ckpt.pt", map_location="cpu", weights_only=False)
    old = ck["config"].get("average_h5")
    ck["config"] = dict(ck["config"], average_h5=str(a.average))
    torch.save(ck, tmp / "ckpt.pt")
    new = torch.load(tmp / "ckpt.pt", map_location="cpu", weights_only=False)
    sk = "model" if "model" in ck else next(k for k, v in ck.items() if isinstance(v, dict) and
                                            all(torch.is_tensor(x) for x in v.values()))
    a0 = torch.load(src / "ckpt.pt", map_location="cpu", weights_only=False)[sk]
    same = list(a0) == list(new[sk]) and all(torch.equal(a0[k], new[sk][k]) for k in a0)
    if not same:
        raise SystemExit("weights differ after the rewrite")
    for f in ("run.json", "DONE"):
        shutil.copy2(src / f, tmp / f)
    (tmp / "SOURCE.md").write_text(
        f"Copy of {src} for the t399 blind pass.\nOnly change: checkpoint config average_h5 "
        f"{old} -> {a.average}.\nWeights unchanged, checked tensor by tensor ({sk}): [True].\n"
        f"Source ckpt sha256 {sha(src / 'ckpt.pt')}; this ckpt sha256 {sha(tmp / 'ckpt.pt')}.\n")
    tmp.rename(out)
    print((out / "SOURCE.md").read_text())


if __name__ == "__main__":
    main()
