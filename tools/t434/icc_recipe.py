"""t434 C27: the frozen recipe's steps that carry over to the imputation-correction-calibration
board, applied to a kept prediction store (the format of `onion_eval/predict_store.py`), so the
unchanged metric phase (`score.py --phase metrics`, slurm/onion_eval/score.sh) scores them.

The board scores a count distribution, i.e. a Negative Binomial (n, mu) per bin. The recipe
(cruxvault/results/t434/recipe/recipe_v1.json) was frozen against the EIC validation and blind
boards, which score a -log10 p signal track. Its five steps therefore do not all carry over. This
module implements the ones that do, and refuses the one that does not:

  seeds: arithmetic     carries over. It is `onion_eval/ensemble_store.py combine` with no
                        dispersion factors (moment matching), which already exists and is tested.
                        This module does not duplicate it.
  cap: ceiling          carries over, and is this module's `cap` command. The recipe clips the
                        core v at a per-assay ceiling before converting it to counts
                        (`recipe.counts`: mu0 = v T d / G_BP, then single-end deduplication), so
                        on this board the same step is a clip of mu at that ceiling's count value.
                        The conversion is `recipe.counts` itself, never a second copy of it.
  cross_cell: late      carries over in core space -- v = expm1(w log1p(v_model) +
                        (1 - w) log1p(v_ridge)) is a per-bin map of the core, and mu is
                        proportional to the core for a fixed track -- but it needs a ridge
                        prediction at this board's bins. `recipe_v1.json` leaves `cross_cell.store`
                        empty, which `recipe.cmd_materialize` reads as "take the store named on the
                        command line" (`--fused-store`), and the only genome-wide ridge in the
                        project is the validation board's, which is not built yet. The `blend`
                        command is therefore not written here; see ICC.md.
  height: rho           Moot since 2026-12-19: the recipe shrinks nothing, and version 2 sets
                        `height.rule` to "none". The refusal below stays for a version 1 recipe.
                        rho shrank the RENDERED track toward its mean, and `render`
                        returns -log10 p, not counts. Shrinking a -log10 p track toward its mean
                        is not a map of the count mean, so the recipe's rho values (fitted on the
                        validation grid in signal space) have no meaning for a count NB. The
                        count-space analogue already exists as a separate, measured arm
                        (`icc_dist.py`, arm `shrink_mu_keep_n`, fork 13).
  icc_distribution      is this board's own step and is `tools/t434/icc_dist.py write`.

    python -m tools.t434.icc_recipe cap --member STORE --recipe R.json --targets T.tsv --out NEW
        -> NEW (a store), NEW/ICC_RECIPE.json

Every `item/<target>/<regime>` request of a target with a ceiling is clipped, in both of the
board's imputation regimes (`leave_one_assay_out` and `accessibility_only`): the ceiling is a
property of the assay, and both regimes impute the same target track. Pair requests, control
items and any target with no ceiling are hard-linked unchanged, as `icc_dist.write_store` links.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from tools.t434 import recipe as R  # noqa: E402

DONE = "ICC_RECIPE.json"
IMPUTATION_REGIMES = ("leave_one_assay_out", "accessibility_only")


def log(msg):
    print(f"[icc_recipe] {msg}", flush=True)


def item_key(key: str):
    """(target, regime) of an `item/<target>/<regime>` imputation key, else None."""
    p = key.split("/")
    if p[0] == "item" and len(p) == 3 and p[2] in IMPUTATION_REGIMES:
        return p[1], p[2]
    return None


def read_targets(path) -> dict:
    """{measurement_id: row} of a valboard targets.tsv, tagged row_kind "validation" so that
    `recipe.processing_for` accepts it. Keyed by measurement_id: that is the eval set's target
    name (`evalset.json` imputation_targets), while `track` is the C<k>M<k> board name."""
    rows = {}
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            r["row_kind"] = "validation"
            rows[r["measurement_id"]] = r
    if not rows:
        raise ValueError(f"{path}: no target rows")
    return rows


def ceiling_counts(cap: float, n, proc) -> np.ndarray:
    """The ceiling's value in counts, per bin: `recipe.counts` of the constant core `cap` at this
    track's processing. Per bin because single-end deduplication depends on the bin's n."""
    v = np.full(np.shape(n), float(cap), np.float64)
    return R.counts(v, n, proc)


def cap_arrays(cap: float, n: np.ndarray, mu: np.ndarray, proc) -> np.ndarray:
    """mu clipped at the ceiling. n is kept: the recipe's ceiling is a ceiling on the predicted
    level, and the head's dispersion shape is not part of it."""
    return np.minimum(mu, ceiling_counts(cap, n, proc))


def _cap_of(recipe: dict, assay: str) -> float:
    if recipe["cap"]["rule"] == "none":
        return math.inf
    v = recipe["cap"]["values"].get(assay)
    return math.inf if v is None else float(v)


def check_transferable(recipe: dict) -> None:
    """Refuse a recipe whose steps this module cannot carry over to a count board (docstring)."""
    h = recipe.get("height", {})
    if h.get("rule") == "rho" and any(float(v) != 1.0 for v in h.get("rho", {}).values()):
        raise ValueError(
            "height.rule 'rho' shrinks the rendered -log10 p track toward its mean "
            "(recipe.cmd_materialize), not the count mean, so it does not carry over to a count "
            "board. The count-space analogue is the measured arm 'shrink_mu_keep_n' of "
            "tools/t434/icc_dist.py (fork 13). Score the rho step there, or have the PI rule.")
    x = recipe.get("cross_cell", {})
    if x.get("mode") == "late" and float(x.get("weight", 1.0)) != 1.0:
        raise ValueError(
            "cross_cell.mode 'late' needs a ridge prediction at this board's bins; "
            "recipe_v1.json leaves cross_cell.store empty and no genome-wide ridge exists yet. "
            "Use the no-ridge recipe (cross_cell.mode 'none') or wait for the valboard fusion.")


def write_store(member, recipe_path, targets_path, out, log=log) -> dict:
    """A new store: every imputation item of a target with a ceiling clipped, every other request
    hard-linked (else copied). Skips a finished out dir; refuses a non-empty one."""
    from onion_eval import predict_store as P
    member, out = Path(member), Path(out)
    recipe = json.loads(Path(recipe_path).read_text())
    errs = R.validate(recipe, Path(recipe_path).resolve().parent)
    if errs:
        raise ValueError(f"{recipe_path}: invalid recipe: {errs}")
    check_transferable(recipe)
    if (out / DONE).is_file():
        log(f"skip, {out / DONE} exists")
        return json.loads((out / DONE).read_text())
    if out.exists() and any(out.iterdir()):
        raise ValueError(f"{out}: exists and is not a finished store; give a new dir")
    targets = read_targets(targets_path)
    head = json.loads((member / "STORE.json").read_text())
    files = sorted(f.name for f in member.iterdir() if f.suffix == ".npz")
    if not files:
        raise ValueError(f"{member}: no request files")
    out.mkdir(parents=True, exist_ok=True)
    head = dict(head)
    head["n_shards"] = 1
    head["icc_recipe"] = {"recipe": str(Path(recipe_path).resolve()),
                          "recipe_sha256": R.sha256_file(recipe_path),
                          "member": str(member.resolve()),
                          "step": "cap", "cap_rule": recipe["cap"]["rule"],
                          "applies_to": f"item/<target>/{{{','.join(IMPUTATION_REGIMES)}}}"}
    (out / "STORE.json").write_text(json.dumps(head, indent=1, sort_keys=True) + "\n")
    n_cap = n_link = 0
    per_assay: dict[str, dict] = {}
    t0 = time.time()
    for f in files:
        with np.load(member / f) as z:
            key = str(z["key"])
            it = item_key(key)
            arrs = {x: z[x] for x in z.files} if it else None
        cap = math.inf
        if it:
            tgt, regime = it
            row = targets.get(tgt)
            if row is None:
                raise ValueError(f"{key}: target {tgt} has no row in {targets_path}")
            cap = _cap_of(recipe, row["assay"])
        if arrs is None or not math.isfinite(cap):
            try:
                os.link(member / f, out / f)
            except OSError:
                shutil.copyfile(member / f, out / f)
            n_link += 1
            continue
        proc = R.processing_for(row, recipe["processing"]["validation"])
        if proc.control != "none":
            import dataclasses
            proc = dataclasses.replace(proc, control=recipe["control"])
        n = arrs["n"].astype(np.float64)
        mu = arrs["mu"].astype(np.float64)
        mu2 = cap_arrays(cap, n, mu, proc)
        a = per_assay.setdefault(row["assay"], {"ceiling": cap, "n_items": 0, "n_bins": 0,
                                                "n_bins_clipped": 0})
        a["n_items"] += 1
        a["n_bins"] += int(mu.size)
        a["n_bins_clipped"] += int((mu2 < mu).sum())
        res = {"n": arrs["n"], "mu": mu2.astype(np.float32)}
        if "ctl_mu" in arrs:
            res["ctl_mu"] = arrs["ctl_mu"]
        P._atomic_write(out / f, lambda fh: np.savez(fh, key=np.array(key), **res))
        n_cap += 1
    if n_cap == 0:
        raise ValueError("no imputation item of a target with a ceiling: nothing to cap")
    g = member / P.GUARDRAIL_FILE
    if g.is_file():
        shutil.copyfile(g, out / P.GUARDRAIL_FILE)
    ident = {k: head.get(k) for k in P.IDENTITY_KEYS + P.SETTING_KEYS}
    P._write_json(out / "PREDICTED_0of1.json",
                  {**ident, "n_requests": len(files),
                   **({P.CKPT_KEY: head[P.CKPT_KEY]} if head.get(P.CKPT_KEY) else {})})
    info = {"store": str(out.resolve()), **head["icc_recipe"], "n_requests": len(files),
            "n_requests_capped": n_cap, "n_requests_linked": n_link, "per_assay": per_assay,
            "seconds": round(time.time() - t0, 1),
            "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    P._write_json(out / DONE, info)
    log(f"cap: {n_cap} items clipped, {n_link} requests linked -> {out}")
    return info


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="tools.t434.icc_recipe",
                                 description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("cap")
    p.add_argument("--member", required=True)
    p.add_argument("--recipe", required=True)
    p.add_argument("--targets", required=True)
    p.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "cap":
        try:
            write_store(a.member, a.recipe, a.targets, a.out)
        except ValueError as e:
            print(f"refused: {e}", file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
