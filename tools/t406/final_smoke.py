"""t406 E6: pre-flight check of the final EIC model's training set (Fir, kit venv; read-only).

The final model is the t401 extended-counts recipe (combo_w2x_ext) with the validation tracks joined
to the training set (`train_on_validation`, `final_model`). This builds the training dataset of the
train-only config and of the final config from the same tables and checks:
  (1) the two configs differ only in the keys train_on_validation, final_model and average_h5 (the
      train+val Average of tools/t406/final_average.py build);
  (2) the tables hash equals the one in the train-only seed-0 run.json;
  (3) final training tracks = train-only training tracks + every in_eic == val track; no blind row;
  (4) two batches of the final config draw (this reads the average_h5 sources check).

    python final_smoke.py --kit K --base-config A.json --final-config B.json --tables T
                          --base-run R/seed0 --out check.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def main(argv=None):
    ap = argparse.ArgumentParser()
    for k in ("kit", "base_config", "final_config", "tables", "base_run", "out"):
        ap.add_argument("--" + k.replace("_", "-"), dest=k, required=True)
    a = ap.parse_args(argv)
    sys.path.insert(0, str(Path(a.kit) / "tools"))
    import numpy as np
    from minicandi.dataset import OnionDataset, tables_sha256

    base = json.loads(Path(a.base_config).read_text())
    final = json.loads(Path(a.final_config).read_text())
    diff = sorted(k for k in set(base) | set(final) if base.get(k) != final.get(k))
    want_sha = json.loads((Path(a.base_run) / "run.json").read_text())["tables_sha256"]
    got_sha = tables_sha256(a.tables)
    b = OnionDataset(a.tables, "train", dict(base), 0)
    f = OnionDataset(a.tables, "train", dict(final), 0)
    roles = {k: sorted({f.rows[m]["in_eic"] for m in v}) for k, v in f.train_tracks.items()}
    val_all = {(r["cell"], r["assay"]) for m, r in f.rows.items() if r["in_eic"] == "val"}
    added = set(f.train_tracks) - set(b.train_tracks)
    blind_in = sorted(m for v in f.train_tracks.values() for m in v if f.rows[m]["in_eic"] == "blind")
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
        "blind_rows_in_training": blind_in, "final_train_roles": list(f.train_roles), "batches": shapes,
    }
    ok = (diff == ["average_h5", "final_model", "train_on_validation"] and res["tables_match"]
          and added == val_all and not res["base_dropped"] and not blind_in)
    res["ok"] = bool(ok)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
