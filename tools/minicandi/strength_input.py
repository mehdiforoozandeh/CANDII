"""t434 C19: each library's read-based enrichment strength as a request input (fork 5 arm).

A `model_file` that subclasses Max's measurement-model head (tools/minicandi/mm_head.py `Model`).
The strength of a target track is z = (log nsc - mean) / sd, where nsc is the normalized strand
cross-correlation of the target's base row in the measurements table, and mean and sd are taken
over the training base rows (in_eic == train, no parent) that have an nsc. It is fed on the output
side only: z times a learned vector `strength_w` [D_COV] (zero at initialisation) is added to the
output covariate embedding (`out_inj.embed`, a forward hook), so it reaches every place the
target's C' reaches (the skip steering, the head FiLM, the trunk FiLM when on). The input side
(`in_inj`) is unchanged.

Rules (plan C19). A derived view (a row with `parent_measurement_id`) takes the value of its root
base row. A derived view whose parent row is not in the table (23 rows of eic_v1_3; stats key
`derived_without_parent_row`) has no value. A row with no value takes the training median of its
assay (median of log nsc over the training base rows of that assay). An assay with no training
nsc at all (chipseq-control, DNase-seq, ATAC-seq in eic_v1_3) takes z = 0, the training mean
(decision D1 of cruxvault/results/t434/arms/fork5_strength/DECISIONS.md). `frip` is not used. A track slot with
no measurement, or a measurement absent from the table, takes z = 0.

Config keys: `strength_table` (TSV written by `table` below; without this key the model is
mm_head's, bit for bit: no parameter, no hook), `strength_mode` ("own" | "assay_median", default
"own"). The environment variable T434_STRENGTH, when set, overrides `strength_mode` (prediction).

    python tools/minicandi/strength_input.py table --tables T --out X.tsv
    python tools/minicandi/strength_input.py smoke --kit K --tables T --config C.json
        --base-config B.json --table X.tsv --out DIR
    python -m tools.minicandi.strength_input predict --strength own|assay_median <core args>

`table` writes X.tsv (one row per measurement) and X.tsv.stats.json, and prints the imputed share
per split. `smoke` (a compute node, kit venv) builds the table if absent, else checks that it equals
a fresh build; checks the base-config build bit for bit; runs a forward and backward pass of the
strength config on real batches; writes DIR/smoke.json. `predict` sets T434_STRENGTH, records the
mode in STORE/strength_mode.json (refuses a store already written under the other mode), and runs
`tools.t434.core` with the remaining arguments.
"""
from __future__ import annotations

import csv
import json
import math
import os
import statistics
import sys
from pathlib import Path

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

ENV = "T434_STRENGTH"
MODES = ("own", "assay_median")
COLUMNS = ("measurement_id", "root_id", "assay", "in_eic", "is_base", "nsc", "own_z",
           "median_z", "imputed")


# ---------------------------------------------------------------------------- table (stdlib)
def _nsc(v) -> float | None:
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) and x > 0 else None


def build_table(tables) -> tuple[list[dict], dict]:
    """(rows, stats) of the strength table from `<tables>/measurements.tsv`."""
    path = Path(tables) / "measurements.tsv"
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_id = {r["measurement_id"]: r for r in rows}

    def root(mid):
        """The base row at the end of the parent chain; None when a parent is not in the table."""
        seen = []
        while by_id[mid].get("parent_measurement_id"):
            seen.append(mid)
            mid = by_id[mid]["parent_measurement_id"]
            if mid not in by_id:
                return None
            if mid in seen:
                raise ValueError(f"{path}: parent chain of {seen[0]} has a cycle at {mid}")
        return mid

    base = [r for r in rows if not r.get("parent_measurement_id")]
    train = [(r["assay"], math.log(_nsc(r["nsc"]))) for r in base
             if r["in_eic"] == "train" and _nsc(r["nsc"]) is not None]
    if len(train) < 2:
        raise ValueError(f"{path}: {len(train)} training base rows with nsc; need 2 or more")
    logs = [x for _, x in train]
    mean, sd = statistics.fmean(logs), statistics.stdev(logs)
    med = {a: statistics.median(x for b, x in train if b == a) for a in sorted({a for a, _ in train})}

    def z(x):
        return (x - mean) / sd

    out = []
    for r in rows:
        rid = root(r["measurement_id"])
        v = _nsc(by_id[rid]["nsc"]) if rid else None
        mz = z(med[r["assay"]]) if r["assay"] in med else 0.0
        out.append({"measurement_id": r["measurement_id"], "root_id": rid or "",
                    "assay": r["assay"], "in_eic": r["in_eic"],
                    "is_base": int(not r.get("parent_measurement_id")),
                    "nsc": "" if v is None else by_id[rid]["nsc"],
                    "own_z": repr(z(math.log(v)) if v is not None else mz),
                    "median_z": repr(mz), "imputed": int(v is None)})
    counts = {}
    for s in sorted({r["in_eic"] for r in base}):
        b = [o for o in out if o["is_base"] and o["in_eic"] == s]
        counts[s] = {"base_rows": len(b), "imputed": sum(o["imputed"] for o in b)}
    orphans = sorted(o["measurement_id"] for o in out if not o["root_id"])
    stats = {"tables": str(Path(tables)), "derived_without_parent_row": orphans, "n_train_with_nsc": len(train), "log_nsc_mean": mean,
             "log_nsc_sd": sd, "sd_rule": "sample (n - 1)",
             "assay_median_log_nsc": med,
             "assays_without_train_nsc": sorted({r["assay"] for r in base} - set(med)),
             "counts": counts}
    return out, stats


def write_table(rows, stats, out) -> None:
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    Path(str(out) + ".stats.json").write_text(json.dumps(stats, indent=1, sort_keys=True) + "\n")


def counts_line(stats) -> str:
    return "imputed: " + ", ".join(f"{s} {c['imputed']} of {c['base_rows']} base rows"
                                   for s, c in stats["counts"].items())


def load_strength(path, mode: str) -> dict:
    """measurement_id -> z under `mode`."""
    if mode not in MODES:
        raise ValueError(f"strength mode {mode!r} not in {MODES}")
    col = "own_z" if mode == "own" else "median_z"
    with open(path, encoding="utf-8") as fh:
        return {r["measurement_id"]: float(r[col]) for r in csv.DictReader(fh, delimiter="\t")}


# ---------------------------------------------------------------------------- model
# `table` run as a script needs the standard library only (a login node may lack a working torch)
_TABLE_ONLY = __name__ == "__main__" and sys.argv[1:2] == ["table"]
MM = None
if not _TABLE_ONLY:
    import torch
    from torch import nn

    from minicandi import mm_head as MM
    from minicandi.rungs import unet as U

if MM is not None:
    class Model(MM.Model):
        def __init__(self, config: dict):
            super().__init__(config)
            cfg = config or {}
            self.strength_on = bool(cfg.get("strength_table"))
            if not self.strength_on:
                return                                   # mm_head's model, bit for bit
            self.strength_mode = os.environ.get(ENV) or str(cfg.get("strength_mode", "own"))
            self.strength = load_strength(cfg["strength_table"], self.strength_mode)
            self.strength_w = nn.Parameter(torch.zeros(U.D_COV))   # no RNG draw
            self._s = None
            self.out_inj.embed.register_forward_hook(self._add_strength)

        def strength_values(self, batch: dict, device) -> torch.Tensor:
            """z [B, A] of the batch's target tracks (0 where a slot has no measurement)."""
            B, A = batch["c_out"].shape[:2]
            s = torch.zeros(B, A, dtype=torch.float32)
            for b, mt in enumerate(batch["meta"]):
                for a, mid in enumerate(mt.get("measurements_out", [""] * A)):
                    if mid:
                        s[b, a] = self.strength.get(mid, 0.0)
            return s.to(device)

        def _add_strength(self, module, inputs, out):
            s = self._s
            if s is None:
                raise RuntimeError("strength_input: out_inj.embed called outside forward")
            if out.dim() == 4:                            # c_out[:, None] -> [B, 1, A, D_COV]
                s = s[:, None]
            return out + s[..., None].to(out.dtype) * self.strength_w.to(out.dtype)

        def forward(self, batch: dict) -> dict:
            if not self.strength_on:
                return super().forward(batch)
            self._s = self.strength_values(batch, batch["c_out"].device)
            try:
                return super().forward(batch)
            finally:
                self._s = None


# ---------------------------------------------------------------------------- smoke
def cmd_smoke(a) -> int:
    import numpy as np
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows, stats = build_table(a.tables)
    tpath = Path(a.table)
    res = {"table": str(tpath), "counts": stats["counts"],
           "assays_without_train_nsc": stats["assays_without_train_nsc"]}
    if tpath.exists():
        tmp = out / "strength_fresh.tsv"
        write_table(rows, stats, tmp)
        res["table_equals_fresh_build"] = tmp.read_bytes() == tpath.read_bytes()
    else:
        write_table(rows, stats, tpath)
        res["table_equals_fresh_build"] = True
    print(counts_line(stats), flush=True)
    by = {r["measurement_id"]: r for r in rows}
    res["derived_take_root"] = all(r["own_z"] == by[r["root_id"]]["own_z"]
                                   for r in rows if r["root_id"])
    res["derived_without_parent_row"] = stats["derived_without_parent_row"]

    from minicandi import registry as R
    from minicandi import train as T
    from minicandi.dataset import OnionDataset
    cfg = json.loads(Path(a.config).read_text())
    base = json.loads(Path(a.base_config).read_text())
    diff = sorted(k for k in set(cfg) | set(base) if cfg.get(k) != base.get(k))
    res["config_diff_keys"] = diff
    T.check_config_keys(cfg)

    # (1) the base config, and the strength model_file without the key, build mm_head's model
    torch.manual_seed(0)
    m_base = R.build_model(dict(base))
    nokey = {k: v for k, v in cfg.items() if k not in ("strength_table", "strength_mode")}
    torch.manual_seed(0)
    m_nokey = R.build_model(dict(nokey))
    sb, sn = m_base.state_dict(), m_nokey.state_dict()
    res["nokey_state_dict_equal"] = sb.keys() == sn.keys() and all(
        torch.equal(sb[k], sn[k]) for k in sb)
    ds = OnionDataset(a.tables, "train", dict(cfg), 0)
    rng = np.random.default_rng([0, 19])
    batch = ds.batch(2, rng)
    m_base.eval(); m_nokey.eval()
    with torch.no_grad():
        ob, on = m_base(batch), m_nokey(batch)
    res["nokey_outputs_equal"] = all(torch.equal(ob[k], on[k]) for k in ("mu", "n", "core"))

    # (2) the strength model: same trunk weights, zero vector -> same outputs; then it learns
    torch.manual_seed(0)
    m = R.build_model(dict(cfg))
    sm = m.state_dict()
    res["extra_keys"] = sorted(set(sm) - set(sb))
    res["shared_weights_equal"] = all(torch.equal(sb[k], sm[k]) for k in sb)
    m.eval()
    with torch.no_grad():
        o0 = m(batch)
    res["zero_w_outputs_equal"] = all(torch.equal(ob[k], o0[k]) for k in ("mu", "n", "core"))
    ids = sorted({x for mt in batch["meta"] for x in mt["measurements_out"] if x})
    plan_ids = {e[2] for _ in range(200) for e in ds.plan(rng)["entries"]}
    res["targets_missing_in_table"] = sorted((set(ids) | plan_ids) - set(by))[:20]
    s = m.strength_values(batch, torch.device("cpu"))
    res["batch_strength"] = [round(float(x), 4) for x in s[s != 0]][:24]
    # the NB head and the FiLM generators start at zero (no gradient reaches the trunk at
    # initialisation, as in the base): perturb every other weight, then check w gets a gradient
    with torch.no_grad():
        gen = torch.Generator().manual_seed(1)
        for k, p in m.named_parameters():
            if k != "strength_w":
                p.add_(0.05 * torch.randn(p.shape, generator=gen))
        o0 = m(batch)
    m.train()
    b2 = ds.batch(2, rng)
    from minicandi import contract as K
    o = m(b2)
    loss = K.nb_nll(o["n"], o["mu"], b2["y_counts"], K.loss_mask(b2))
    loss.backward()
    g = m.strength_w.grad
    res["loss"] = float(loss)
    res["strength_w_grad_norm"] = float(g.norm()) if g is not None else None
    with torch.no_grad():
        m.strength_w.fill_(0.5)
        m.eval()
        o1 = m(batch)
    res["nonzero_w_changes_mu"] = not torch.equal(o1["mu"], o0["mu"])
    ok = (res["table_equals_fresh_build"] and res["derived_take_root"]
          and res["nokey_state_dict_equal"] and res["nokey_outputs_equal"]
          and res["extra_keys"] == ["strength_w"] and res["shared_weights_equal"]
          and res["zero_w_outputs_equal"] and not res["targets_missing_in_table"]
          and bool(res["strength_w_grad_norm"]) and math.isfinite(res["loss"])
          and res["nonzero_w_changes_mu"]
          and set(diff) <= {"model_file", "strength_table", "strength_mode"})
    res["ok"] = bool(ok)
    (out / "smoke.json").write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: res[k] for k in ("ok", "counts", "strength_w_grad_norm")}), flush=True)
    return 0 if ok else 1


# ---------------------------------------------------------------------------- predict
def cmd_predict(mode: str, rest: list) -> int:
    if mode not in MODES:
        raise SystemExit(f"--strength {mode!r} not in {MODES}")
    if "--out" not in rest:
        raise SystemExit("predict: the core arguments need --out STORE")
    store = Path(rest[rest.index("--out") + 1])
    rec = store / "strength_mode.json"
    if rec.exists() and json.loads(rec.read_text()).get("strength") != mode:
        raise SystemExit(f"{rec}: this store was written under another strength mode; use "
                         f"another --out")
    store.mkdir(parents=True, exist_ok=True)
    rec.write_text(json.dumps({"strength": mode}) + "\n")
    os.environ[ENV] = mode
    from tools.t434 import core
    return core.main(rest)


def main(argv=None) -> int:
    import argparse
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["predict"]:
        rest = argv[1:]
        if "--strength" not in rest:
            raise SystemExit("predict: --strength own|assay_median is required")
        i = rest.index("--strength")
        mode = rest[i + 1]
        rest = [x for j, x in enumerate(rest) if j not in (i, i + 1) and x != "--"]
        return cmd_predict(mode, rest)
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("table")
    p.add_argument("--tables", required=True)
    p.add_argument("--out", required=True)
    p = sp.add_parser("smoke")
    for k in ("kit", "tables", "config", "base_config", "table", "out"):
        p.add_argument("--" + k.replace("_", "-"), dest=k, required=True)
    a = ap.parse_args(argv)
    if a.cmd == "table":
        rows, stats = build_table(a.tables)
        write_table(rows, stats, a.out)
        print(counts_line(stats))
        return 0
    sys.path.insert(0, str(Path(a.kit) / "tools"))
    return cmd_smoke(a)


if __name__ == "__main__":
    sys.exit(main())
