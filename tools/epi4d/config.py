"""Cluster config of Epi4D: one JSON file per cluster (`configs/epi4d/<cluster>.json`, DESIGN.md
section 3). Every cluster path, account and node name lives there, never in the code.

    config.load(path) -> dict        # fails on a missing key or a wrong type
    python -m epi4d config-check <json> [<json> ...]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

KEYS = (
    "cluster", "root", "store", "work", "dl", "reads", "logs", "code",
    "runtime", "runtime_version", "sif", "sif_sha256", "image_ref",
    "chrsz", "umap_k36", "umap_k50", "conda_sh", "env_counts", "env_macs",
    "sbatch_flags", "threads", "download_streams",
)
LIST_KEYS = ("sbatch_flags",)
INT_KEYS = ("threads", "download_streams")
RUNTIMES = ("apptainer", "singularity")
PENDING = "PENDING"


def load(path) -> dict:
    path = Path(path)
    with open(path) as f:
        cfg = json.load(f)
    if not isinstance(cfg, dict):
        raise ValueError(f"{path}: top level is not an object")
    missing = [k for k in KEYS if k not in cfg]
    if missing:
        raise KeyError(f"{path}: missing keys {', '.join(missing)}")
    for k in LIST_KEYS:
        if not isinstance(cfg[k], list) or not all(isinstance(x, str) for x in cfg[k]):
            raise ValueError(f"{path}: {k} must be a list of strings")
    for k in INT_KEYS:
        if isinstance(cfg[k], bool) or not isinstance(cfg[k], int) or cfg[k] < 1:
            raise ValueError(f"{path}: {k} must be a positive integer")
    for k in KEYS:
        if k not in LIST_KEYS + INT_KEYS and not isinstance(cfg[k], str):
            raise ValueError(f"{path}: {k} must be a string")
    if cfg["runtime"] not in RUNTIMES:
        raise ValueError(f"{path}: runtime must be one of {RUNTIMES}, got {cfg['runtime']!r}")
    return cfg


def check_main(argv=None) -> int:
    """config-check: load every config, print one line per file, and note PENDING values and
    runtime differences. Exit 1 if any file fails to load."""
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        print("usage: python -m epi4d config-check <json> [<json> ...]", file=sys.stderr)
        return 2
    bad, runtimes = 0, {}
    for p in argv:
        try:
            cfg = load(p)
        except (OSError, ValueError, KeyError) as e:
            print(f"FAIL {p}: {e}")
            bad += 1
            continue
        pend = [k for k in KEYS if cfg[k] == PENDING]
        runtimes[p] = (cfg["runtime"], cfg["runtime_version"])
        print(f"ok {p} cluster {cfg['cluster']} runtime {cfg['runtime']} {cfg['runtime_version']}"
              + (f" pending {','.join(pend)}" if pend else ""))
    if len(set(runtimes.values())) > 1:
        print("note: runtime differs between configs: "
              + "; ".join(f"{p} {r} {v}" for p, (r, v) in runtimes.items()))
    return 1 if bad else 0


def main(argv=None) -> int:
    return check_main(argv)


if __name__ == "__main__":
    sys.exit(main())
