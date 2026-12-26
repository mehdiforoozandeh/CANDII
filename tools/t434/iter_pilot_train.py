"""t434 iter: a short pilot training on a data subset (Solar; exploration only, never a result).

    python -m tools.t434.iter_pilot_train --config C.json --tables T --seed k --out RUN \
        [--remap OLD=NEW] [--set '{"chroms": ["chr1"], "windows_seen": 48000}'] [--drop key,key] \
        [--device cuda] [--workers 8]

The tables are the full tables; only some count files exist on this machine. The training sampler
is restricted to the measurements whose count file exists (and to the cells that keep one), then
tools/minicandi/train.py runs unchanged. The config written to RUN/pilot_config.json is the given
one with the path prefix remapped, `--drop` keys removed and `--set` keys replaced.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT / "tools", ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import dataset as DS  # noqa: E402
from minicandi import train as T  # noqa: E402


def restrict(holdout_from: float = 0.0, holdout_keys: str = "") -> None:
    held = {tuple(k.split(":", 1)) for k in holdout_keys.split(",") if k.strip()}
    orig = DS.OnionDataset.__init__

    def init(self, *a, **k):
        orig(self, *a, **k)
        if self.mode != "train":
            return
        tracks = {}
        for key, mids in self.train_tracks.items():
            keep = [m for m in mids if Path(self.rows[m]["counts_path"][3:]).is_file()]
            if keep and key not in held:       # a held-out (cell, assay) is no input and no target
                tracks[key] = keep
        print(f"pilot: {len(tracks)} of {len(self.train_tracks)} training tracks have files; "
              f"{len({c for c, _ in tracks})} cells", flush=True)
        self.train_tracks = tracks
        self.train_cells = sorted({c for c, _ in tracks})
        if holdout_from:        # the last part of every chromosome is never a training window
            self.exclude_windows([(c, int(holdout_from * n), n - int(holdout_from * n))
                                  for c, n in self.n_bins.items() if c in self.chroms])
            print(f"pilot: training windows end at {holdout_from} of each chromosome", flush=True)

    DS.OnionDataset.__init__ = init


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--remap", default="")
    ap.add_argument("--set", default="{}")
    ap.add_argument("--drop", default="")
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--holdout-from", type=float, default=0.0,
                    help="keep training windows off the part of each chromosome from this fraction on")
    ap.add_argument("--holdout-keys", default="",
                    help="cell:assay,cell:assay,...: training tracks left out of this pilot training "
                         "(every view), so they can be scored as held-out targets")
    a = ap.parse_args(argv)
    cfg = json.loads(Path(a.config).read_text())
    if a.remap:
        old, new = a.remap.split("=", 1)
        cfg = {k: (v.replace(old, new) if isinstance(v, str) else v) for k, v in cfg.items()}
    for k in a.drop.split(","):
        cfg.pop(k.strip(), None)
    cfg.update(json.loads(a.set))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "pilot_config.json").write_text(json.dumps(cfg, indent=1))
    restrict(a.holdout_from, a.holdout_keys)
    return T.main(["--config", str(out / "pilot_config.json"), "--tables", a.tables, "--seed",
                   str(a.seed), "--out", str(out), "--device", a.device, "--workers",
                   str(a.workers), "--log-every", "100"])


if __name__ == "__main__":
    sys.exit(main())
