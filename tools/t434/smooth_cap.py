"""t434 C18: the smooth, cap-free alternative of fork 6 (plan chunk C18, rule `R/arms/RULES.md`, I7).

Arm: the geometric mean of the 3 seeds' cores (`tools.t434.core mean --rule geometric`, i.e. the mean
of log core, which damps a tower that one seed predicts) rendered with no ceiling (cap.rule "none").
Ablation: the arithmetic mean of the seeds' cores with no ceiling. Default: the arithmetic mean with
Max's ceiling (C15). Every row keeps the default's rho shrink, i.e. the leave-one-cell-type-out rho
of `R/arms/default/fit_loco.tsv` (mixed control), read and never refitted. This module fits no
constant.

    collect  (laptop) per-target rows of the arm (from the geometric grid of `tools.t434.arms score
             --ensemble geometric`) and of the ablation (from the C15 default grid), ARM.tsv
             (tools.t434.arms.compare, both against the default), FORK6S.md.

The arm changes the ensemble rule, which is the PI's fork 9 (arithmetic mean). If it wins under I7,
FORK6S.md says so; the recipe keeps the arithmetic mean until the PI rules.
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

from tools.t434 import arms as A

ARM = "geometric_no_ceiling"
ABLATION = "arithmetic_no_ceiling"
FORK = "6s"


def ensemble(arrs, rule: str):
    """The seed-mean rule of the core store (tools.t434.core._pool), so a test checks the rule that
    built the store."""
    from tools.t434 import core
    return core._pool(arrs, rule)


def read_loco(path) -> dict:
    """{cell: {"cap": {assay: c}, "rho": {group: r}}} of the mixed-control rows of fit_loco.tsv."""
    out: dict = {}
    for r in A.read_tsv(path):
        if r["control"] != "mixed":
            continue
        f = out.setdefault(r["cell"], {"cap": {}, "rho": {}})
        f[r["kind"]][r["key"]] = A.ceil_of(r["value"]) if r["kind"] == "cap" else float(r["value"])
    return out


def nocap_rows(grid: list[dict], loco: dict, source: str = "ens") -> list[dict]:
    """Per-target rows at no ceiling with the default's LOCO rho (recorded processing, mixed control
    for ChIP-seq, no control for DNase-seq and ATAC-seq)."""
    from tools.t434 import recipe as R
    idx = {(r["track"], r["source"], r["rendering"], r["ceiling"]): r for r in grid}
    out = []
    for t in sorted({r["track"] for r in grid if r["source"] == source}):
        g0 = next(r for r in grid if r["track"] == t and r["source"] == source)
        rho = R.rho_of(loco[g0["cell"]]["rho"], g0["assay"], g0["assay_class"])
        fam = A.family(A._chip(g0["assay_class"]), "mixed")
        out.append(A.entry(idx, t, source, fam, math.inf, rho))
    return out


def same_rows(a: list[dict], b: list[dict], cols=("r2_raw", "gwcorr", "mse1obs", "s")) -> bool:
    ka = {r["track"]: r for r in a}
    kb = {r["track"]: r for r in b}
    return set(ka) == set(kb) and all(
        math.isclose(float(ka[t][c]), float(kb[t][c]), rel_tol=1e-9, abs_tol=1e-12)
        for t in ka for c in cols)


def fork_md(rows: list[dict], verdicts: dict, noise: str, n_all: int, ablation_check: str) -> str:
    by = {(r["arm"], r["metric"]): r for r in rows}
    nt = rows[0]["n_targets"]
    win = verdicts[ARM] == "replace"
    L = ["# Fork 6, smooth arm: geometric seed mean with no ceiling against the default", "",
         f"Written by `tools.t434.smooth_cap collect` (C18). Set: {nt} validation targets (of {n_all} "
         "with a core), chr1, chr8, chr21, train-only twin `base_mm_nd_trainonly`, blacklist bins cut. "
         "Default: 3-seed arithmetic mean core, Max's ceiling fitted leaving the cell type out, rho "
         "shrink fitted leaving the cell type out (C15). Arm: 3-seed geometric mean core "
         "(`core mean --rule geometric`), no ceiling, the default's rho. Ablation: arithmetic mean "
         "core, no ceiling, the default's rho. No constant is fitted in C18. Intervals: 95 % "
         "bootstrap over cell types (10,000 draws). Rule: `R/arms/RULES.md` (I7).", "",
         f"**Verdict, arm ({ARM}): {verdicts[ARM]} ({A.decision_text(verdicts[ARM])}).**", "",
         f"**Verdict, ablation ({ABLATION}): {verdicts[ABLATION]} "
         f"({A.decision_text(verdicts[ABLATION])}).**", "",
         "| metric | default | arm (geometric, no ceiling) | arm - default [95 % CI] "
         "| ablation (arithmetic, no ceiling) | ablation - default [95 % CI] |",
         "|---|---|---|---|---|---|"]
    for m in A.METRICS:
        d, a, b = by[("default", m)], by[(ARM, m)], by[(ABLATION, m)]
        L.append(f"| {m} | {A._n(d['value'])} [{A._n(d['lo'])}, {A._n(d['hi'])}] "
                 f"| {A._n(a['value'])} [{A._n(a['lo'])}, {A._n(a['hi'])}] "
                 f"| {A._n(a['delta_vs_default'])} [{A._n(a['delta_lo'])}, {A._n(a['delta_hi'])}] "
                 f"| {A._n(b['value'])} [{A._n(b['lo'])}, {A._n(b['hi'])}] "
                 f"| {A._n(b['delta_vs_default'])} [{A._n(b['delta_lo'])}, {A._n(b['delta_hi'])}] |")
    L += ["", noise, "", ablation_check, "",
          "PI fork 9: the arm changes the ensemble rule (fork 9, the arithmetic mean of the 3 seeds, "
          "is the PI's choice). " + (
              "The arm wins under I7. This is reported to the PI; the recipe keeps the arithmetic "
              "mean until the PI rules, and no registration names the geometric mean. C18 stops here."
              if win else
              "The arm does not win under I7, so fork 9 is not in question and the default stays."),
          "", A.look_line(), ""]
    return "\n".join(L)


def noise_text(c15_fork6_md: Path) -> str:
    """The seed-noise sentence: C18 has no per-seed geometric render (the geometric mean of one seed
    is that seed), so the reference is the C15 per-seed SDs, quoted from fork6/FORK6.md."""
    line = next((x for x in Path(c15_fork6_md).read_text().splitlines()
                 if x.startswith("Seed noise:")), "Seed noise: C15 FORK6.md has no seed-noise line.")
    return ("Seed noise: the ensemble rule has no per-seed analog, so C18 measured no seed noise of "
            "its own. Reference, quoted from C15 `fork6/FORK6.md` (the arithmetic no-ceiling "
            "ablation, per seed): " + line[len("Seed noise: "):])


def cmd_collect(a) -> int:
    loco = read_loco(a.fit_loco)
    geo = A.load_grid(a.geo_grid)
    ari = A.load_grid(a.default_grid)
    default = A.read_tsv(a.default_pt)
    arm = nocap_rows(geo, loco)
    abl = nocap_rows(ari, loco)
    out = Path(a.out)
    A.write_tsv(out / f"pt_{ARM}.tsv", A.PT_COLS, arm)
    A.write_tsv(out / f"pt_{ABLATION}.tsv", A.PT_COLS, abl)
    rows_a, v_a = A.compare(default, arm, FORK, ARM, n_boot=a.n_boot)
    rows_b, v_b = A.compare(default, abl, FORK, ABLATION, n_boot=a.n_boot)
    rows = rows_a + [r for r in rows_b if r["arm"] != "default"]
    A.write_tsv(out / "ARM.tsv", A.ARM_COLS, rows)
    c15 = A.read_tsv(a.c15_ablation)
    chk = ("Ablation check: the arithmetic no-ceiling rows equal C15's `fork6/pt_fork6_no_ceiling.tsv` "
           f"({'yes' if same_rows(abl, c15) else 'NO: they differ'}).")
    (out / "FORK6S.md").write_text(fork_md(rows, {ARM: v_a, ABLATION: v_b},
                                           noise_text(a.c15_fork6_md), len(default), chk))
    print(f"fork 6 smooth: arm {ARM} {A.decision_text(v_a)}; ablation {ABLATION} {A.decision_text(v_b)}")
    return 0


def main(argv=None) -> int:
    R = "cruxvault/results/t434/arms"
    ap = argparse.ArgumentParser(prog="tools.t434.smooth_cap", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("collect")
    p.add_argument("--geo-grid", default=f"{R}/fork6_smooth/grid")
    p.add_argument("--default-grid", default=f"{R}/default/grid")
    p.add_argument("--default-pt", default=f"{R}/default/pt_default.tsv")
    p.add_argument("--fit-loco", default=f"{R}/default/fit_loco.tsv")
    p.add_argument("--c15-ablation", default=f"{R}/fork6/pt_fork6_no_ceiling.tsv")
    p.add_argument("--c15-fork6-md", default=f"{R}/fork6/FORK6.md")
    p.add_argument("--out", default=f"{R}/fork6_smooth")
    p.add_argument("--n-boot", type=int, default=A.N_BOOT)
    p.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
