"""t434 C21: the verdict of the enrichment-strength arm (fork 5 arm, label `5s`).

Run from the repository root; called by this folder's runall.sh:

    python cruxvault/results/t434/arms/fork5_strength_scores/report.py

It reads this folder's two grids and writes, in this folder only:

  pt_strength_own.tsv            default recipe on the own-strength 3-seed ensemble core
  pt_strength_own_seed0.tsv      the same on that run's seed 0
  pt_strength_median_seed0.tsv   the same on the assay-median run's seed 0
  ARM.tsv                        I7 rows, fork `5s`, two arms (see below)
  FORK5S.md                      the verdict in words, with the seed noise of the delta
  ICC_STRENGTH.md                the ICC board at seed 0 against the base's 3 seeds (when scored)

Two comparisons, both in ARM.tsv, told apart by the `set` column:
  1. `strength_own` against the default `../default/pt_default.tsv`, 3-seed arithmetic ensemble,
     the I7 set. This is the verdict that can replace the default.
  2. `strength_assay_median` against `strength_own_seed0` at seed 0 (DECISIONS.md D3). It says
     whether the two strength modes differ; it never replaces the default on its own. The reference
     side of that pair is named `strength_own_seed0`, never `default`, so that no row of this fork
     claims to be about the recipe default; `delta_vs_default` in those rows is median minus own.

Rule: ../RULES.md (plan interface I7). Nothing here reads the blind split.
"""
from __future__ import annotations

import json
import math
import statistics as st
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[4]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "src"))

from tools.t434.arms import (ARM_COLS, METRICS, PRIMARY, PT_COLS, SET_LABEL, arm_tables,  # noqa: E402
                             compare, floored_mean, load_grid, look_line, read_tsv, sd, write_tsv)

FORK = "5s"
SET_ENS = SET_LABEL
SET_S0 = "val43_pilot_chr1_8_21_trainonly_seed0"
ARM_OWN = "strength_own"
ARM_OWN_REF = "strength_own_seed0"   # the reference side of the mode pair
ARM_MED = "strength_assay_median"
ICC_PRIMARY = "pit_deviation_pooled"
ICC_GUARD = "count_crps"
BASE_RUN = "base_mm_nd_trainonly"
ARM_RUN = "strength_trainonly"


def _n(v, nd=4) -> str:
    v = float(v)
    return "NA" if math.isnan(v) else f"{v:.{nd}f}"


def pt_of(grid_dir: Path, source: str) -> list[dict]:
    """The default recipe's per-target entries of one source of one grid, with its own LOCO fits."""
    tabs, _ = arm_tables(load_grid(grid_dir), source)
    return tabs["default"]


def seed_noise(own_grid: Path, default_grid: Path) -> dict:
    """Per-seed (arm - default) of the primary: each seed with its own LOCO fits."""
    own, dflt = load_grid(own_grid), load_grid(default_grid)
    seeds = sorted({r["source"] for r in own if r["source"].startswith("seed")}
                   & {r["source"] for r in dflt if r["source"].startswith("seed")})
    out = {"seeds": seeds, "delta": [], "arm": [], "default": []}
    for s in seeds:
        a = floored_mean(r["r2_raw"] for r in arm_tables(own, s)[0]["default"])
        d = floored_mean(r["r2_raw"] for r in arm_tables(dflt, s)[0]["default"])
        out["arm"].append(a)
        out["default"].append(d)
        out["delta"].append(a - d)
    return out


# ---------------------------------------------------------------------------- ICC board
def macro(d: dict, k: str) -> float:
    """The scorer's macro of one metric, as cruxvault/results/t408/summarize.py reads it."""
    if k == "correction_crps_model_scale_error":
        return macro(d, "correction_crps_model") - macro(d, "correction_crps_model_oracle_scaled")
    v = d[k]
    if "counts_log1p" in v:
        v = v["counts_log1p"]
    return float(v["macro"])


def icc_md(arm_scores: Path, base_scores: list[Path], t408_summary: Path) -> str:
    metrics = json.loads(t408_summary.read_text())["metrics"]
    arm = json.loads(arm_scores.read_text())
    base = [json.loads(p.read_text()) for p in base_scores]
    shas = {arm["evalset_sha256"], *(d["evalset_sha256"] for d in base)}
    if len(shas) != 1:
        raise SystemExit(f"the arm and the base were scored on different eval sets: {shas}")
    rows, n_better, n_worse = [], 0, 0
    warrant = None
    for k, m in metrics.items():
        b = [macro(d, k) for d in base]
        bm, bs = st.mean(b), st.stdev(b)
        am = macro(arm, k)
        floor = 2 * bs                      # the arm has one seed; the base's SD is the larger
        delta = am - bm
        if m["direction"] == "ge1":
            same = (am >= 1) == (bm >= 1)
            verdict = ("both pass" if am >= 1 else "both fail") if same else (
                "better" if am >= 1 else "worse")
        elif abs(delta) <= floor:
            verdict = "tie"
        else:
            verdict = "better" if (delta > 0) == (m["direction"] == "up") else "worse"
        n_better += verdict == "better"
        n_worse += verdict == "worse"
        if k == ICC_PRIMARY:
            warrant = abs(delta) > bs
        rows.append(f"| {k} | {m['axis']} | {m['direction']} | {bm:.4g} ± {bs:.4g} | {am:.4g} | "
                    f"{delta:+.4g} ({verdict}; 2 SD {floor:.4g}) |")
    return "\n".join([
        "# Fork 5 strength arm on the ICC board (seed 0)",
        "",
        f"Run `O/runs_t434/{ARM_RUN}/seed0`, the enrichment-strength arm in its `own` mode, on the "
        "256-region confirmation set, same-view pass, scored with the job bodies and environment of "
        f"`slurm/t434/submit_icc.sh` from kit `T434C21` (DECISIONS.md D2). Eval set sha256 "
        f"`{shas.pop()}`. The base is `O/runs_t434/{BASE_RUN}/seed{{0,1,2}}` "
        "(`../../icc/scores/`); its column is the seed mean and the sample SD over 3 seeds. The arm "
        "has one seed, so the noise floor is twice the base's seed SD (`../RULES.md`, ICC arms).",
        "",
        f"Primary: `{ICC_PRIMARY}`. Guard: `{ICC_GUARD}`.",
        "",
        "| metric | axis | direction | base (3 seeds) | strength seed 0 | arm - base |",
        "|---|---|---|---|---|---|",
        *rows,
        "",
        f"Above the noise: the arm is better on {n_better} and worse on {n_worse} of {len(metrics)}.",
        "",
        f"Seeds 1 and 2 on this board are {'warranted' if warrant else 'not warranted'}: "
        f"`../RULES.md` asks for them only when the seed-0 gap on `{ICC_PRIMARY}` is above the "
        f"base's seed SD, and it is {'above' if warrant else 'not above'} it.",
        "",
        look_line(),
        "",
    ])


# ---------------------------------------------------------------------------- guards
NUMERIC = ("slope", "r2_raw", "gwcorr", "mse1obs", "s", "n", "ceiling")
MODE_TARGETS = "mode_targets.tsv"


def check_pair(a_pt: list[dict], b_pt: list[dict]) -> int:
    """Refuse a comparison of a table with itself, and refuse the strength-mode pair unless the two
    modes differ where they must. Returns the count of targets whose `r2_raw` differs.

    Two guards, both learned from the first try of this chunk, which predicted the assay-median mode
    from a copied `run.json` that `registry.load_run` never reads, so both tables held the same
    numbers and every delta was exactly zero:
      1. If the two tables agree on every numeric column of every target, there is no comparison to
         report. Stop; a thing compared with itself is not a result.
      2. `mode_targets.tsv` lists the targets whose library has a recorded strength (`modes_differ`
         1) and those that take the assay median in both modes (0). The two modes must differ on
         every target of the first group. Fewer is a wiring fault, not a finding.
    """
    a = {r["track"]: r for r in a_pt}
    b = {r["track"]: r for r in b_pt}
    tracks = sorted(set(a) & set(b))
    diff = [t for t in tracks
            if any(str(a[t][c]) != str(b[t][c]) for c in NUMERIC if c in a[t] and c in b[t])]
    if not diff:
        raise SystemExit(
            f"report.py refuses to write a verdict: the two per-target tables are equal on every "
            f"column of {NUMERIC} for all {len(tracks)} targets. A comparison of a thing with "
            f"itself is not a result. Check that the assay-median run's ckpt.pt carries "
            f"config.strength_mode = assay_median; registry.load_run reads the checkpoint, never "
            f"run.json.")
    want = [r["track"] for r in read_tsv(HERE / MODE_TARGETS) if r["modes_differ"] == "1"]
    r2 = [t for t in tracks if str(a[t]["r2_raw"]) != str(b[t]["r2_raw"])]
    missed = sorted(set(want) - set(r2))
    if missed:
        raise SystemExit(
            f"report.py refuses to write the mode pair: {len(missed)} of the {len(want)} targets "
            f"that have their own recorded strength ({MODE_TARGETS}, modes_differ 1) give the same "
            f"r2_raw under both modes: {missed}. The mode is not reaching the model.")
    return len(r2)


# ---------------------------------------------------------------------------- report
def main() -> int:
    own_grid, med_grid = HERE / "grid_own", HERE / "grid_median"
    default_pt_path = HERE / "../default/pt_default.tsv"
    wrote = []
    rows_all: list[dict] = []
    verdicts = {}
    n_diff = None

    if own_grid.is_dir() and any(own_grid.glob("*.tsv")):
        own_ens = pt_of(own_grid, "ens")
        own_s0 = pt_of(own_grid, "seed0")
        write_tsv(HERE / "pt_strength_own.tsv", PT_COLS, own_ens)
        write_tsv(HERE / "pt_strength_own_seed0.tsv", PT_COLS, own_s0)
        wrote += ["pt_strength_own.tsv", "pt_strength_own_seed0.tsv"]
        rows, v = compare(read_tsv(default_pt_path), own_ens, FORK, ARM_OWN, SET_ENS)
        rows_all += rows
        verdicts[ARM_OWN] = v
        if med_grid.is_dir() and any(med_grid.glob("*.tsv")):
            med_s0 = pt_of(med_grid, "seed0")
            write_tsv(HERE / "pt_strength_median_seed0.tsv", PT_COLS, med_s0)
            wrote.append("pt_strength_median_seed0.tsv")
            n_diff = check_pair(own_s0, med_s0)
            rows, v = compare(own_s0, med_s0, FORK, ARM_MED, SET_S0)
            # `compare` names the reference side "default", which it is not in this pair: the
            # reference is the arm's own-strength mode at seed 0. Rename it, so that the column a
            # later step reads says which model each row is, and no row of this fork claims to
            # carry a verdict about the recipe default.
            for r in rows:
                if r["arm"] == "default":
                    r["arm"] = ARM_OWN_REF
            rows_all += rows
            verdicts[ARM_MED] = v
        write_tsv(HERE / "ARM.tsv", ARM_COLS, rows_all)
        wrote.append("ARM.tsv")
        noise = seed_noise(own_grid, HERE / "../default/grid")
        (HERE / "FORK5S.md").write_text(fork_md(rows_all, verdicts, noise, len(own_ens), n_diff))
        wrote.append("FORK5S.md")

    arm_icc = HERE / f"scores/{ARM_RUN}_seed0.json"
    base_icc = sorted((HERE / "../../icc/scores").glob(f"{BASE_RUN}_seed*.json"))
    if arm_icc.is_file() and len(base_icc) == 3:
        (HERE / "ICC_STRENGTH.md").write_text(
            icc_md(arm_icc, base_icc, HERE / "../../../t408/summary.json"))
        wrote.append("ICC_STRENGTH.md")
    print("wrote " + ", ".join(wrote) if wrote else "report: nothing to write yet")
    return 0


def fork_md(rows: list[dict], verdicts: dict, noise: dict, n_targets: int,
            n_diff: int | None = None) -> str:
    by = {(r["set"], r["arm"], r["metric"]): r for r in rows}
    out = [
        "# Fork 5 arm: each library's enrichment strength as an output covariate",
        "",
        "Written by `report.py` of this folder (C21). The arm is the trained model of "
        "`../fork5_strength/` (`tools/minicandi/strength_input.py`): the target library's normalized "
        "strand cross-correlation, standardized on the training base rows, added to the output "
        "covariate embedding. The default is `../default/pt_default.tsv`, the same recipe on the base "
        f"train-only twin. Set: {n_targets} validation targets, chr1, chr8, chr21, 3-seed arithmetic "
        "ensemble core; ceiling and rho fitted leaving the target's cell type out, refitted for each "
        "arm on its own renders. Intervals: 95 % bootstrap over cell types (10,000 draws). Rule: "
        "`../RULES.md` (I7).",
        "",
        f"**Verdict on the default: {verdicts.get(ARM_OWN, 'not scored')}.**",
        "",
        "## The library's own strength against the default (3-seed ensemble)",
        "",
        "| metric | default | arm | arm - default [95 % CI] |",
        "|---|---|---|---|",
    ]
    for m in METRICS:
        d, a = by.get((SET_ENS, "default", m)), by.get((SET_ENS, ARM_OWN, m))
        if not (d and a):
            continue
        out.append(f"| {m} | {_n(d['value'])} [{_n(d['lo'])}, {_n(d['hi'])}] | {_n(a['value'])} "
                   f"[{_n(a['lo'])}, {_n(a['hi'])}] | {_n(a['delta_vs_default'])} "
                   f"[{_n(a['delta_lo'])}, {_n(a['delta_hi'])}] |")
    out.append("")
    if noise["seeds"]:
        s = sd(noise["delta"])
        dp = float(by[(SET_ENS, ARM_OWN, PRIMARY)]["delta_vs_default"])
        beyond = (not math.isnan(s)) and abs(dp) > 2 * s
        out.append(
            f"Seed noise: the per-seed delta of {PRIMARY} ({', '.join(noise['seeds'])}, each seed of "
            f"the arm against the same seed of the default, each with its own LOCO fits) is "
            f"{', '.join(_n(x) for x in noise['delta'])}; SD {_n(s)}. The ensemble delta {_n(dp)} is "
            f"{'above' if beyond else 'within'} 2 x that SD. The arm's per-seed {PRIMARY} is "
            f"{', '.join(_n(x) for x in noise['arm'])}, the default's "
            f"{', '.join(_n(x) for x in noise['default'])}.")
    else:
        out.append("Seed noise: not measured (no seed is in both grids).")
    if (SET_S0, ARM_MED, PRIMARY) in by:
        out += ["", "## The assay median against the library's own strength (seed 0)", "",
                "Both columns are one checkpoint, `strength_trainonly/seed0`; only the fed z differs "
                "(DECISIONS.md D1, D3). This pair says whether the mode matters. It is not an I7 "
                "verdict against the default.", "",
                "| metric | own strength | assay median | median - own [95 % CI] |", "|---|---|---|---|"]
        for m in METRICS:
            d, a = by.get((SET_S0, ARM_OWN_REF, m)), by.get((SET_S0, ARM_MED, m))
            if not (d and a):
                continue
            out.append(f"| {m} | {_n(d['value'])} [{_n(d['lo'])}, {_n(d['hi'])}] | {_n(a['value'])} "
                       f"[{_n(a['lo'])}, {_n(a['hi'])}] | {_n(a['delta_vs_default'])} "
                       f"[{_n(a['delta_lo'])}, {_n(a['delta_hi'])}] |")
        want = sum(1 for r in read_tsv(HERE / MODE_TARGETS) if r["modes_differ"] == "1")
        out += ["", f"The two modes give a different raw R\u00b2 on {n_diff} of {n_targets} targets. "
                    f"{want} targets have a recorded strength of their own (`{MODE_TARGETS}`, "
                    f"`modes_differ` 1); the other {n_targets - want} take their assay's training "
                    "median under both modes, so the two modes feed them the same z and must agree. "
                    "`report.py` refuses to write this table unless every one of those "
                    f"{want} differs.",
                "", f"Verdict of that pair under the same rule: {verdicts.get(ARM_MED, 'not scored')} "
                    "(it reads `keep` when the assay median does not beat the library's own value)."]
    icc = HERE / "ICC_STRENGTH.md"
    out += ["", "The ICC board at seed 0 is in `ICC_STRENGTH.md`."
            if icc.is_file() else "The ICC board at seed 0 is not scored yet.", "", look_line(), ""]
    return "\n".join(out)


if __name__ == "__main__":
    sys.exit(main())
