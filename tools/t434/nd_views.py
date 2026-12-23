"""t434 C7: the undeduplicated DNase-seq view rule of the base model, counted and checked.

The rule itself lives in `tools/minicandi/dataset.py` (config key `nodedup_base_view`): in the
run's training roles, every pooled unit of a listed assay that holds a base row and a `nodedup`
row gives the base role (target, Average member, base leg) to the `nodedup` row, and its
deduplicated base row is no longer a training target. Replicate units, and units without a
`nodedup` row, are unchanged.

    count  (stdlib) --tables T [--roles train|train,val] [--assay DNase-seq] [--out J.json]
           The rule's counts read from T/measurements.tsv: converted units, replicate base rows
           (with run type: the head's SE dedup formula is on only for single-end rows), and
           experiments with no `nodedup` view.
    smoke  (kit venv) --kit K --tables T --to-config A --tv-config B --base-run R
           --track-table TT --out DIR
           The probe of the base batch. (1) tools/t406/final_smoke.py with A as the base config
           and B as the final config (DIR/smoke.json). (2) DIR/ndcheck.json: the dataset's
           converted units equal `count` for both configs; each config's Average sums only its
           dataset's base views, and every converted `nodedup` id; the track table covers every
           training id; 200 training plans of A never target a converted deduplicated base row;
           two batches of A draw. Exit 0 only when both pass.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from pathlib import Path


def read_rows(tables) -> list[dict]:
    with open(Path(tables) / "measurements.tsv", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _knob(r: dict) -> str:
    k = (r.get("arm_knob") or "").strip()
    return "base" if k in ("", "base") else k


def count(rows: list[dict], roles=("train",), assay: str = "DNase-seq") -> dict:
    """The rule's counts (module docstring) over rows of `assay` whose in_eic is in `roles`."""
    rs = [r for r in rows if r["assay"] == assay and r["in_eic"] in roles]
    units: dict = {}
    for r in sorted(rs, key=lambda r: r["measurement_id"]):
        if (r.get("unit") or "").strip() != "pooled" or (r.get("arm_value") or "").strip():
            continue
        k = _knob(r)
        if k in ("base", "nodedup"):
            key = (r["cell"], r["assay"], r.get("experiment", ""), r.get("layer", ""))
            units.setdefault(key, {})[k] = r["measurement_id"]
    conv = sorted((u["base"], u["nodedup"]) for u in units.values()
                  if "base" in u and "nodedup" in u)
    reps = sorted((r["measurement_id"], r["unit"], r["run_type"], r["dedup"]) for r in rs
                  if (r.get("unit") or "").strip() != "pooled" and _knob(r) == "base")
    exps = sorted({r["experiment"] for r in rs})
    nd_exps = {r["experiment"] for r in rs if _knob(r) == "nodedup"}
    return {"assay": assay, "roles": list(roles), "experiments": len(exps),
            "converted_units": [{"dedup_base": b, "nodedup": n} for b, n in conv],
            "n_converted": len(conv),
            "replicate_base_rows": [{"id": m, "unit": u, "run_type": t, "dedup": d}
                                    for m, u, t, d in reps],
            "n_replicate_base_rows": len(reps),
            "n_replicate_se_dedup": sum(t == "single-ended" and d == "1" for _, _, t, d in reps),
            "experiments_without_nodedup": sorted(set(exps) - nd_exps),
            "n_experiments_without_nodedup": len(set(exps) - nd_exps)}


def cmd_count(a) -> int:
    res = count(read_rows(a.tables), tuple(a.roles.split(",")), a.assay)
    text = json.dumps(res, indent=1)
    if a.out:
        Path(a.out).write_text(text + "\n")
    print(text if not a.out else
          f"{a.assay} {a.roles}: {res['n_converted']} converted units, "
          f"{res['n_replicate_base_rows']} replicate base rows, "
          f"{res['n_experiments_without_nodedup']} experiments without nodedup -> {a.out}")
    return 0


def _summed(avg) -> dict:
    import h5py
    import numpy as np
    with h5py.File(avg, "r") as f:
        return {t: [str(x) for x in np.atleast_1d(g.attrs["measurement_ids"])]
                for t, g in f.items()}


def cmd_smoke(a) -> int:
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    spec = importlib.util.spec_from_file_location(
        "final_smoke", Path(a.kit) / "tools" / "t406" / "final_smoke.py")
    fs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fs)
    rc_fs = fs.main(["--kit", a.kit, "--base-config", a.to_config, "--final-config", a.tv_config,
                     "--tables", a.tables, "--base-run", a.base_run,
                     "--out", str(out / "smoke.json")]
                    + (["--expect-tables-sha256", a.expect_tables_sha256] if a.expect_tables_sha256 else []))

    sys.path.insert(0, str(Path(a.kit) / "tools"))
    import numpy as np
    from minicandi.dataset import OnionDataset
    rows = read_rows(a.tables)
    tt = {r["measurement_id"]: r for r in csv.DictReader(
        open(a.track_table, encoding="utf-8"), delimiter="\t")}
    res, ok = {"final_smoke_exit": rc_fs}, rc_fs == 0
    for tag, path, roles, want in (("trainonly", a.to_config, ("train",), a.want_to),
                                   ("trainval", a.tv_config, ("train", "val"), a.want_tv)):
        cfg = json.loads(Path(path).read_text())
        ds = OnionDataset(a.tables, "train", dict(cfg), 0)
        c = count(rows, roles, "DNase-seq")
        ref = {u["dedup_base"]: u["nodedup"] for u in c["converted_units"]}
        src = set(ds.train_base.values())
        summed = _summed(cfg["average_h5"])
        bad = {t: sorted(set(ids) - src) for t, ids in summed.items() if set(ids) - src}
        dn = set(summed.get("DNase-seq", []))
        nd_missing = sorted(n for n in ds.nd_base.values()
                            if ds.rows[n]["depth_reads"] and n not in dn)
        dedup_summed = sorted(set(ds.nd_base) & dn)
        ids = sorted({m for v in ds.train_tracks.values() for m in v})
        no_tt = [m for m in ids if m not in tt]
        rng = np.random.default_rng([0, 7])
        hit = sorted({e[2] for _ in range(200) for e in ds.plan(rng)["entries"]}
                     & ds.nd_not_target)
        r = {"n_converted": len(ds.nd_base), "want": want, "matches_count": ds.nd_base == ref,
             "average_h5": cfg["average_h5"], "average_bad_ids": bad,
             "nodedup_not_summed": nd_missing, "dedup_base_summed": dedup_summed,
             "train_ids": len(ids), "missing_in_track_table": no_tt[:20],
             "n_missing_in_track_table": len(no_tt), "dedup_base_targeted": hit,
             "replicates": c["n_replicate_base_rows"],
             "replicates_se_dedup": c["n_replicate_se_dedup"],
             "experiments_without_nodedup": c["n_experiments_without_nodedup"]}
        if tag == "trainonly":
            b = [len(ds.batch(int(cfg["batch_size"]), np.random.default_rng([0, 2]))["meta"])
                 for _ in range(2)]
            r["batches"] = b
        r["ok"] = bool(len(ds.nd_base) == want and r["matches_count"] and not bad
                       and not nd_missing and not dedup_summed and not no_tt and not hit)
        ok = ok and r["ok"]
        res[tag] = r
    res["ok"] = bool(ok)
    (out / "ndcheck.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: (v if not isinstance(v, dict) else v.get("ok")) for k, v in res.items()}))
    return 0 if ok else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("count")
    p.add_argument("--tables", required=True)
    p.add_argument("--roles", default="train")
    p.add_argument("--assay", default="DNase-seq")
    p.add_argument("--out", default="")
    p = sub.add_parser("smoke")
    for k in ("kit", "tables", "to_config", "tv_config", "base_run", "track_table", "out"):
        p.add_argument("--" + k.replace("_", "-"), dest=k, required=True)
    # Defaults are the eic_v1_3 values; a run on other tables states its own (counted with `count`).
    p.add_argument("--want-to", type=int, default=16, help="converted DNase-seq experiments, train roles")
    p.add_argument("--want-tv", type=int, default=17, help="converted DNase-seq experiments, train+val roles")
    p.add_argument("--expect-tables-sha256", default="", help="passed to final_smoke.py")
    a = ap.parse_args(argv)
    return {"count": cmd_count, "smoke": cmd_smoke}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
