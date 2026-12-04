"""`epi4d build`: one measurement, on any cluster (DESIGN.md sections 1 and 3).

    python -m epi4d build <measurement_id> --config <json> --catalogue <dir> \\
        [--stage prep|count|all] [--views a,b] [--gates] [--keep-inputs]

Stage `prep` runs `reads.prepare` (writes `<work>/<measurement_id>/meta.json`). Stage `count` reads
that meta.json, runs `store.write` (a view whose 3 h5 files match their manifest rows is skipped)
and writes `<store>/MANIFEST.d/<measurement_id>.tsv`. With `--gates`, after the count stage it runs
`gates.reproduction`, and `gates.filtered_count` when the measurement has both a released filtered
BAM and an unfiltered BAM among its inputs (decision A8, foreman ruling 11), or when its base source
is `our_filter` and its unfiltered inputs rows carry the `encode_filtered_reads` column (decision
A38; an empty value is recorded as `no_reference`); the results go to
`<work>/<measurement_id>/gates.json`, and a result with `"pass": false` gives exit 1, except an
`"advisory": true` result (the `our_filter` count check), which is printed as GATE MISMATCH.
A control's count stage needs the prep meta.json of its ChIP-seq users (`Catalogue.users`).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

try:
    from . import catalogue as _catalogue
    from . import config as _config
    from . import store as _store
except ImportError:  # run as a script
    import catalogue as _catalogue  # type: ignore
    import config as _config  # type: ignore
    import store as _store  # type: ignore

STAGES = ("prep", "count", "all")


def measurement(cat, mid: str) -> dict:
    """`Catalogue.measurement` plus `users` (for a control) and `view_versions` (views.tsv)."""
    m = cat.measurement(mid)
    m["users"] = cat.users(mid) if m.get("assay_class") == "control" else []
    m["view_versions"] = {v: int(r["version"]) for v, r in cat.registry().items()}
    return m


def has_both_bams(m: dict) -> bool:
    roles = {r.get("role") for r in m.get("inputs", [])}
    return m.get("base_source") == "released_filtered" and {"filtered", "unfiltered"} <= roles


def has_encode_count(m: dict) -> bool:
    """Base source `our_filter` and an unfiltered inputs row with the `encode_filtered_reads`
    column (decision A38); the value may be empty (no ENCODE count: `no_reference`)."""
    return m.get("base_source") == "our_filter" and any(
        r.get("role") == "unfiltered" and "encode_filtered_reads" in r for r in m.get("inputs", []))


def run_gates(m: dict, cfg: dict, meta: dict) -> dict:
    from . import gates  # lazy: the gate code needs pyBigWig on the cluster
    out = {"reproduction": gates.reproduction(m, cfg, meta)}
    if has_both_bams(m) or has_encode_count(m):
        out["filtered_count"] = gates.filtered_count(m, cfg, meta)
    return out


def failed_gates(res: dict) -> tuple[list[str], list[str]]:
    """(failed, advisory mismatches): gate names whose result has `"pass": false`."""
    bad = [k for k, v in res.items() if isinstance(v, dict) and v.get("pass") is False]
    adv = [k for k in bad if res[k].get("advisory")]
    return [k for k in bad if k not in adv], adv


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="epi4d build", description=__doc__.split("\n\n")[0])
    ap.add_argument("measurement_id")
    ap.add_argument("--config", required=True)
    ap.add_argument("--catalogue", required=True)
    ap.add_argument("--stage", choices=STAGES, default="all")
    ap.add_argument("--views", help="comma-separated view names (default: the catalogue's)")
    ap.add_argument("--gates", action="store_true")
    ap.add_argument("--keep-inputs", action="store_true")
    a = ap.parse_args(argv)
    cfg = _config.load(a.config)
    cat = _catalogue.load(a.catalogue)
    m = measurement(cat, a.measurement_id)
    views = [v for v in a.views.split(",") if v] if a.views else list(m["views"])
    unknown = [v for v in views if v not in m["view_versions"]]
    if unknown:
        print(f"unknown views: {', '.join(unknown)}", file=sys.stderr)
        return 2
    m["keep_inputs"] = bool(a.keep_inputs)
    mid = m["measurement_id"]
    work = Path(cfg["work"]) / mid
    if a.stage in ("prep", "all"):
        from . import reads  # lazy: the prep stage alone needs the image and the reads code
        reads.prepare(m, cfg, views)
    if a.stage in ("count", "all"):
        mp = work / "meta.json"
        if not mp.exists():
            print(f"{mid}: {mp} is missing; run --stage prep first", file=sys.stderr)
            return 1
        meta = json.loads(mp.read_text())
        rows = _store.write(m, cfg, meta, views)
        wrote = _store.write_manifest(cfg["store"], mid, rows)
        print(f"{mid}: {len(rows)} manifest rows" + (" (written)" if wrote else " (unchanged)"))
        if a.gates:
            res = run_gates(m, cfg, meta)
            _store.write_if_changed(work / "gates.json",
                                    json.dumps(res, indent=1, sort_keys=True, default=str) + "\n")
            failed, advisory = failed_gates(res)
            for k in failed:
                print(f"GATE FAIL {mid} {k}")
            for k in advisory:
                print(f"GATE MISMATCH {mid} {k} (advisory)")
            if failed:
                return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
