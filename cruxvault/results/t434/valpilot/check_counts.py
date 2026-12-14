"""t434 C8 units check of the core store against a direct count prediction (run in the kit env).

    python cruxvault/results/t434/valpilot/check_counts.py --kit KIT --run RUN_DIR \
        --core STORE/<run>/seed<k>/<split>/<track>.h5 --counts COUNTS.h5 --chroms chr1,chr8,chr21 \
        --out check_counts.tsv

The core file (tools/t434/core.py) holds v = mu0 G_BP / (T d) and n_core. The direct count file
(tools/t434/proxy.py predict: groups mu/<chrom>, n/<chrom>, float16) holds the head's rendered
mean and size at the same request C'. This script rebuilds mu0 = v T d / G_BP with T = 2^log2_depth
of the stored request and d, the removal depth from the run's `mm_track_table`, renders it with the
head's own `render_nb` (tools/minicandi/mm_head.py) and compares. Where the deduplication render is
inactive this is mu == core * T * d / G_BP. float16 storage of the direct file bounds the relative
difference by 2^-11 (4.9e-4) over its normal range; bins outside [6.1e-5, 65504] are not compared.
Out: one row per chromosome and an `all` row: bins compared, max and median relative difference of
mu and n, and the share of bins whose float16 rounding equals the stored value exactly.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np

F16_MIN, F16_MAX = 6.104e-5, 65504.0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    for k in ("kit", "run", "core", "counts", "chroms", "out"):
        ap.add_argument(f"--{k}", required=True)
    a = ap.parse_args(argv)
    sys.path.insert(0, str(Path(a.kit) / "tools"))
    import torch
    from minicandi import mm_head as MM
    cfg = json.loads((Path(a.run) / "run.json").read_text())["config"]
    table = MM.load_track_table(cfg["mm_track_table"])
    d_ref = float(cfg.get("mm_ref_extsize", 150.0))
    dist, rule = str(cfg.get("mm_dist", "gamma")), str(cfg.get("mm_size_rule", "moment"))
    rows, agg = [], {"mu": [], "n": []}
    with h5py.File(a.core, "r") as fc, h5py.File(a.counts, "r") as fd:
        req = json.loads(fc.attrs["request_json"])
        c = req["c_out"]
        T = 2.0 ** float(c["log2_depth"])
        d, removal = table.get(req["measurement_id"], (d_ref, None))
        active = c["run_type_pe"] < 0.5 and c["dedup_on"] > 0.5 and removal is not None
        nd = removal / T if active else 1.0
        head = {"track": fc.attrs["track"], "measurement_id": req["measurement_id"], "T": T, "d": d,
                "dedup_active": active, "nd_per_tag": nd}
        for chrom in a.chroms.split(","):
            v = fc["v"][chrom][:].astype(np.float64)
            n = fc["n"][chrom][:].astype(np.float64)
            t = lambda x: torch.from_numpy(x)[None, :, None]  # noqa: E731
            mu, nr = MM.render_nb(t(v * T * d / MM.G_BP), t(n), torch.tensor([[active]]),
                                  torch.tensor([[nd]], dtype=torch.float64),
                                  torch.tensor([[d]], dtype=torch.float64), dist, rule)
            got = {"mu": mu[0, :, 0].numpy(), "n": nr[0, :, 0].numpy()}
            row = {"chrom": chrom}
            for k in ("mu", "n"):
                ref = fd[k][chrom][:]
                g = got[k]
                ok = (ref >= F16_MIN) & (ref < F16_MAX)
                r = np.abs(g[ok] - ref[ok].astype(np.float64)) / ref[ok].astype(np.float64)
                eq = np.mean(g[ok].astype(np.float16) == ref[ok])
                agg[k].append((r, eq, int(ok.sum())))
                row.update({f"{k}_bins": int(ok.sum()), f"{k}_max_rel": float(r.max()),
                            f"{k}_median_rel": float(np.median(r)), f"{k}_f16_equal": float(eq)})
            rows.append(row)
    tot = {"chrom": "all"}
    for k in ("mu", "n"):
        r = np.concatenate([x[0] for x in agg[k]])
        nb = sum(x[2] for x in agg[k])
        tot.update({f"{k}_bins": nb, f"{k}_max_rel": float(r.max()),
                    f"{k}_median_rel": float(np.median(r)),
                    f"{k}_f16_equal": float(sum(x[1] * x[2] for x in agg[k]) / nb)})
    rows.append(tot)
    with open(a.out, "w", newline="") as fh:
        fh.write("# " + json.dumps(head) + "\n")
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"check: {head['track']} mu max rel {tot['mu_max_rel']:.3g}, n max rel "
          f"{tot['n_max_rel']:.3g} over {tot['mu_bins']} bins", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
