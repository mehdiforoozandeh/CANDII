"""t434 masking: what the training sampler hides, against the validation and blind tasks.

    python -m tools.t434.mask_stats --config RUN/pilot_config.json --tables T --evalset E \
        --out OUT.json [--plans 20000] [--set '{"mask_prob_range": [0.5, 0.95]}']

Draws `--plans` training plans (`OnionDataset.plan`; no count is read) from the pilot sampler
(restricted to measurements with a count file, as tools/t434/iter_pilot_train.py) and counts,
per window: the cell's tracks, the visible tracks, the entries of each kind; per imputation
target (kind 1, the control excluded): the number of visible non-control assays of the same cell.
Validation: the input assays of each evalset target. Blind: metadata only, the training assays
of the cell of each `in_eic = blind` row of measurements.tsv. No blind count is read.
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT / "tools", ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import contract as C  # noqa: E402
from minicandi import dataset as DS  # noqa: E402
from t434.iter_pilot_train import restrict  # noqa: E402


REGIME = "leave_one_assay_out"      # minicandi.predict.REGIME


def hist(v):
    return {str(k): int(n) for k, n in sorted(Counter(int(x) for x in v).items())}


def quart(v):
    return [float(x) for x in np.percentile(v, [0, 25, 50, 75, 100])] if len(v) else []


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--plans", type=int, default=20000)
    ap.add_argument("--set", default="{}")
    a = ap.parse_args(argv)
    cfg = json.loads(Path(a.config).read_text())
    cfg.update(json.loads(a.set))
    restrict()
    ds = DS.OnionDataset(a.tables, "train", cfg, seed=0)
    tracks, cells = ds._sampled()
    views = [len(v) for v in tracks.values()]
    cell_n = Counter(c for c, _ in tracks)
    kinds = Counter()
    n_tracks, n_vis, tgt_vis, masked_share = [], [], [], []
    by_class = Counter()
    for k in range(a.plans):
        plan = ds.plan(np.random.default_rng([20261225, k]))
        e = plan["entries"]
        vis = [x for x in e if x[1] is not None]
        vis_nc = sum(1 for x in vis if x[0] != C.CONTROL)
        n_tracks.append(len(e)); n_vis.append(len(vis))
        masked_share.append(1 - len(vis) / max(len(e), 1))
        for x in e:
            kinds[int(x[3])] += 1
            cls = C.assay_class(x[0])
            by_class[(cls, int(x[3]))] += 1
            if x[3] == C.KIND_IMPUTE and x[0] != C.CONTROL:
                tgt_vis.append(vis_nc)
    ev = json.loads(Path(a.evalset).read_text())
    val = [len({ds.rows[m]["assay"] for m in t["inputs"]} - {C.CONTROL})
           for t in ev["imputation_targets"]          # the 45 scored targets (predict.Predictor._jobs)
           if t["split"] == "val" and t.get("regime", REGIME) == REGIME]
    regimes = dict(Counter(t.get("regime", REGIME) for t in ev["imputation_targets"]))
    rows = DS.read_tsv(Path(a.tables) / "measurements.tsv")
    train_assays = {}
    for r in rows:
        if r["in_eic"] == "train" and r["assay"] != C.CONTROL:
            train_assays.setdefault(r["cell"], set()).add(r["assay"])
    blind_t = sorted({(r["cell"], r["assay"]) for r in rows if r["in_eic"] == "blind"})
    blind = [len(train_assays.get(c, set()) - {s}) for c, s in blind_t]
    tot = sum(kinds.values())
    out = {
        "config_keys": {k: cfg.get(k) for k in ("mask_scheme", "mask_prob_range", "same_view_prob",
                                                "bin_mask_frac", "bin_mask_shape", "train_halves")},
        "set": json.loads(a.set), "plans": a.plans,
        "training_tracks": len(tracks), "cells": len(cells),
        "views_per_track_hist": hist(views),
        "tracks_per_cell_quartiles": quart(list(cell_n.values())),
        "kind_share": {C_name: kinds[k] / tot for k, C_name in
                       ((C.KIND_IMPUTE, "impute"), (C.KIND_CORRECT, "correct"), (C.KIND_SAME, "same"))},
        "kind_by_class": {f"{c}|{k}": n for (c, k), n in sorted(by_class.items())},
        "window_tracks_quartiles": quart(n_tracks),
        "window_visible_quartiles": quart(n_vis),
        "window_masked_share_mean": float(np.mean(masked_share)),
        "train_targets": len(tgt_vis),
        "train_target_visible_assays_quartiles": quart(tgt_vis),
        "train_target_share_at_most_3": float(np.mean(np.asarray(tgt_vis) <= 3)),
        "train_target_share_0": float(np.mean(np.asarray(tgt_vis) == 0)),
        "train_target_share_1": float(np.mean(np.asarray(tgt_vis) == 1)),
        "train_target_share_10_or_more": float(np.mean(np.asarray(tgt_vis) >= 10)),
        "train_target_visible_hist": hist(tgt_vis),
        "val_regimes": regimes, "val_targets": len(val), "val_inputs_quartiles": quart(val),
        "val_share_at_most_3": float(np.mean(np.asarray(val) <= 3)),
        "val_share_10_or_more": float(np.mean(np.asarray(val) >= 10)),
        "val_inputs_hist": hist(val),
        "blind_targets": len(blind), "blind_inputs_quartiles": quart(blind),
        "blind_share_at_most_3": float(np.mean(np.asarray(blind) <= 3)) if blind else None,
        "blind_inputs_hist": hist(blind),
    }
    Path(a.out).write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
