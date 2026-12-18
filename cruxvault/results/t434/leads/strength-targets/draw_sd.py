#!/usr/bin/env python
"""Strength-targets lead (t434): the SD of the strength draw, from left-out training libraries.

    python draw_sd.py --gap D --base-config fold0.json --stats strength_stats.tsv --out X

Reads the oracle log strength (natural log of k) of every left-out (role `fold`) library under
the baseline fold model (gap.py, extra_*.json). The SD of a mark group is the sample SD of its
libraries, in log2 units (ln k / ln 2); a group with fewer than 8 left-out libraries takes the
SD pooled over all left-out libraries (deviations from each group's own mean). Validation
libraries are never read here. Writes X/draw_sd.tsv and X/strength_draw.json (the baseline
config plus `target_strength_draw`).
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

GROUPS = ("accessibility", "broad_active", "repressive", "sharp_active")
MIN_LIBS = 8


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gap", required=True)
    ap.add_argument("--base-config", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    recs = [json.loads(p.read_text()) for p in sorted(Path(a.gap).glob("extra_*.json"))]
    fold = [r for r in recs if r["role"] == "fold"]
    assert len(fold) >= 40, f"only {len(fold)} left-out libraries scored"
    by = {g: np.array([r["oracle_log_k"] / math.log(2) for r in fold if r["group"] == g])
          for g in GROUPS}
    dev = np.concatenate([v - v.mean() for v in by.values() if len(v) > 1])
    pooled = float(np.sqrt((dev ** 2).sum() / (len(dev) - sum(len(v) > 1 for v in by.values()))))
    sd, lines = {}, ["group\tlibraries\tmean_log2\tsd_log2\trms_log2\tsd_used\tat_grid_edge"]
    for g in GROUPS:
        v = by[g]
        own = float(v.std(ddof=1)) if len(v) > 1 else float("nan")
        sd[g] = own if len(v) >= MIN_LIBS else pooled
        edge = sum(r["oracle_log_k_at_grid_edge"] for r in fold if r["group"] == g)
        lines.append(f"{g}\t{len(v)}\t{v.mean():.4f}\t{own:.4f}\t{np.sqrt((v ** 2).mean()):.4f}"
                     f"\t{sd[g]:.4f}\t{edge}")
    allv = np.concatenate(list(by.values()))
    lines.append(f"all\t{len(allv)}\t{allv.mean():.4f}\t{allv.std(ddof=1):.4f}"
                 f"\t{np.sqrt((allv ** 2).mean()):.4f}\t{pooled:.4f}\t")
    out = Path(a.out)
    (out / "draw_sd.tsv").write_text("\n".join(lines) + "\n")
    cfg = json.loads(Path(a.base_config).read_text())
    cfg["target_strength_draw"] = {"sd_log2": {g: round(sd[g], 4) for g in GROUPS},
                                   "stats": a.stats, "limit_log2": 1.0}
    cfg["_t434_strength_targets"] = ("the calibration lead's fold 0 config plus "
                                     "target_strength_draw; SD from left-out training libraries")
    (out / "strength_draw.json").write_text(json.dumps(cfg, indent=1))
    # arm (b): the same draw with the six identity covariates removed from the output side
    cfg["covariate_drop_fields_output"] = ["pipeline_id", "pipeline_version_id", "lab_id",
                                           "platform_id", "antibody_id", "donor_id"]
    cfg["_t434_strength_targets"] += "; plus covariate_drop_fields_output (anonymous targets)"
    (out / "strength_draw_anon.json").write_text(json.dumps(cfg, indent=1))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
