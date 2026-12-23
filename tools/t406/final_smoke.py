"""t406 E6: pre-flight check of the final EIC model's training set (Fir, kit venv; read-only).

The final model is the t401 extended-counts recipe (combo_w2x_ext) with the validation tracks joined
to the training set (`train_on_validation`, `final_model`). This builds the training dataset of the
train-only config and of the final config from the same tables and checks:
  (1) the two configs differ only in the keys train_on_validation, final_model and average_h5 (the
      train+val Average of tools/t406/final_average.py build);
  (2) the tables hash equals the one in the train-only seed-0 run.json;
  (3) final training tracks = train-only training tracks + every in_eic == val track; no blind row;
  (4) two batches of the final config draw (this reads the average_h5 sources check);
  (5) every group of the config's average_h5 sums only base views of the final dataset, and each
      allow-listed track's summed id is its final base view.
Allow-list (MIXED_OK): a track that holds both train and val rows is in the train-only training set
already, so it is not "added" by train_on_validation. Exactly one such track is expected; any other
mixed-role track fails the check.


    python final_smoke.py --kit K --base-config A.json --final-config B.json --tables T
                          --base-run R/seed0 --out check.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


#: (cell, assay) -> expected base view under train_on_validation, with the reason
MIXED_OK = {("C02", "chipseq-control"): ("ENCSR815BDB.pooled.uniform.base",
            "C02 holds a train control (ENCSR828HXJ) and a val control (ENCSR815BDB); the final "
            "dataset takes ENCSR815BDB as base view, and the train+val Average "
            "(tools/t406/final_average.py build) sums it; role check Fir 9905260")}


def main(argv=None):
    ap = argparse.ArgumentParser()
    for k in ("kit", "base_config", "final_config", "tables", "base_run", "out"):
        ap.add_argument("--" + k.replace("_", "-"), dest=k, required=True)
    ap.add_argument("--expect-tables-sha256", default="",
                    help="tables hash the final run must use; default: the base run's (same tables)")
    a = ap.parse_args(argv)
    sys.path.insert(0, str(Path(a.kit) / "tools"))
    import numpy as np
    from minicandi.dataset import OnionDataset, tables_sha256

    base = json.loads(Path(a.base_config).read_text())
    final = json.loads(Path(a.final_config).read_text())
    diff = sorted(k for k in set(base) | set(final) if base.get(k) != final.get(k))
    want_sha = a.expect_tables_sha256 or json.loads((Path(a.base_run) / "run.json").read_text())["tables_sha256"]
    got_sha = tables_sha256(a.tables)
    b = OnionDataset(a.tables, "train", dict(base), 0)
    f = OnionDataset(a.tables, "train", dict(final), 0)
    roles = {k: sorted({f.rows[m]["in_eic"] for m in v}) for k, v in f.train_tracks.items()}
    val_all = {(r["cell"], r["assay"]) for m, r in f.rows.items() if r["in_eic"] == "val"}
    added = set(f.train_tracks) - set(b.train_tracks)
    blind_in = sorted(m for v in f.train_tracks.values() for m in v if f.rows[m]["in_eic"] == "blind")
    mixed = {k for k, v in roles.items() if len(v) > 1}
    import h5py
    avg_bad, mixed_avg = {}, {}
    with h5py.File(final["average_h5"], "r") as h:
        src = set(f.train_base.values())
        for t, g in h.items():
            ids = [str(x) for x in np.atleast_1d(g.attrs["measurement_ids"])]
            bad = sorted(set(ids) - src)
            if bad:
                avg_bad[t] = bad
            for (mc, ma) in MIXED_OK:
                if ma == t:
                    mixed_avg[f"{mc}|{ma}"] = {"summed": [m for m in ids if f.rows[m]["cell"] == mc],
                                               "final_base": f.train_base.get((mc, ma)),
                                               "train_rows": sorted({m.split(".")[0] for m in f.train_tracks.get((mc, ma), [])})}
    rng = np.random.default_rng([0, 1])
    shapes = [len(f.batch(int(final["batch_size"]), rng)["meta"]) for _ in range(2)]
    res = {
        "config_keys_changed": diff,
        "tables_sha256": got_sha, "tables_sha256_base_run": want_sha, "tables_match": got_sha == want_sha,
        "base_train_tracks": len(b.train_tracks), "base_train_cells": len(b.train_cells),
        "final_train_tracks": len(f.train_tracks), "final_train_cells": len(f.train_cells),
        "val_tracks_in_tables": len(val_all), "val_tracks_added": len(added & val_all),
        "added_not_val": sorted(map(str, added - val_all)), "base_dropped": sorted(map(str, set(b.train_tracks) - set(f.train_tracks))),
        "mixed_role_tracks": sorted(str(k) for k, v in roles.items() if len(v) > 1),
        "blind_rows_in_training": blind_in,
        "mixed_allowed": {f"{mc}|{ma}": r for (mc, ma), (_, r) in MIXED_OK.items()},
        "average_h5": final["average_h5"], "average_bad_ids": avg_bad, "mixed_in_average": mixed_avg, "final_train_roles": list(f.train_roles), "batches": shapes,
    }
    ok = (diff == ["average_h5", "final_model", "train_on_validation"] and res["tables_match"]
          and added == val_all - set(MIXED_OK) and mixed == set(MIXED_OK)
          and not res["base_dropped"] and not blind_in and not avg_bad
          and all(mixed_avg.get(f"{mc}|{ma}", {}).get("summed") == [mb] == [f.train_base.get((mc, ma))]
                  for (mc, ma), (mb, _) in MIXED_OK.items()))
    res["ok"] = bool(ok)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
