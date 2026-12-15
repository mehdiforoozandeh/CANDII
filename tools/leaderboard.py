"""The rivals leaderboard compiler (plan/BENCHMARK_DESIGN.md, t58 → t82). Three verbs:

    python tools/leaderboard.py add <score.json> --board eic.19 --method Avocado \\
        --truth store --panel V_breadth --scope held-out \\
        --version 2026-09-05 --date 2026-09-05 --lineage rival \\
        --position-class transductive --cell-class retrained \\
        --scoring-sha <sha> --store-manifest-hash <hash>
    python tools/leaderboard.py build
    python tools/leaderboard.py check
    python tools/leaderboard.py position --board icc.p256 --method miniCANDI [--strict]

The fourth verb and the two `schema_boards` regimes (icc.p256, eic.challenge) are t434's; see the
"schema boards" section below.

`add` stamps one `candi.bench.external`-shaped score json into one row file under
`leaderboard/rows/<regime>/<truth>.<panel>.<scope>/<method>@<version>.json`. It computes nothing:
every number in a row is copied from the block the row's address names, gated on the way in — NaN
refused, provenance mandatory, the board's frozen eval-set hash enforced, and the companion rules
of the registry (count `crps` never without `crps_oracle_scaled` + `scale_error`; pval `crps`
never without `pit_ks` + `coverage_95`) applied as refusals rather than as conventions.

BENCHMARK_DESIGN §1 — a cell is addressed by method · regime · truth · panel · scope · metric, and
"if any field is unknown for a row, the row does not go in the ranked table". Here that is
structural rather than documented: the first five fields are the row's own path, `add` has no
default for any of them, and a row whose address does not resolve has nowhere on disk to live.

**The address is a lookup, never an aggregation.** `--scope` picks which aggregation of the one
scoring pass to read (the top level, or the `genome_wide` block `--held-out-chroms` produces) and
`--panel` picks one of the three numbers `harness.panel_macros` wrote inside it (§5.2). `--truth`
must agree with `provenance.truth.source`, so a store pass can never be relabelled as a challenge
one, and a challenge row carries the sha256 of the truth root's manifest.

Three kinds of row file, three directories:

  `leaderboard/rows/`   the ranked table — one directory per regime, one per address inside it
  `leaderboard/anchor/` the 2019 field (§6). No regime, because we never trained them, so these
                        rows are lifted out of the ranked table into a block underneath it
  `leaderboard/void/`   rows §3.3 retired. Read, shape-gated, and compiled **without their
                        numbers** — a void number under a new label would read as freshly
                        computed

`build` compiles registry + boards + rows into `_site/leaderboard.json` and copies the static site
beside it. It is a pure function of the repo tree: sorted keys, no timestamps, bit-identical reruns.

`check` re-runs every gate on the existing rows, rebuilds twice, and diffs the two builds bit-exact.
CI runs it before every deploy.

The composite (PRD §5.4): per in-composite metric, rows whose gap is under the metric's noise floor
are tied and share a rank interval; category sub-score = mean rank interval over the category's
ranked metrics; composite = unweighted mean of category intervals; the displayed rank is the spread
of best and worst achievable rank. A category is board-active when at least one row fully covers it
(every ranked metric present). A row missing any board-active composite category is incomplete, not
last: it gets no composite and is excluded from the headline ranking, and still ranks inside every
category it has numbers for (PI ruling 2026-08-27). The count arm ranks on its own sub-board.

Stdlib only, by rule.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

REPO = Path(__file__).resolve().parent.parent
DEFAULT_ROOT = REPO / "leaderboard"
DEFAULT_OUT = REPO / "_site"

SLUG = re.compile(r"^[A-Za-z0-9._-]+$")
DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
TODO_HASH = "TODO-"

#: the container id of the anchor block (§6). It is not a regime and never ranks beside one.
ANCHOR = "anchor"

#: the address the site opens on: the ranked number of §4 and §5.2 under store truth.
CANONICAL_VIEW = "store.V_breadth.held-out"

#: provenance keys `add` copies into the row's flags-of-record block when the score json has them.
FLAG_KEYS = ("crps_estimator", "crps_k", "crps_seed", "allow_missing", "msevar",
             "signal_target_transform", "pval_pred_space", "pred_inversion", "seed",
             "aggregation", "n_experiments", "contributor_mode", "clip")

LINEAGES = ("candi", "rival", "baseline", "entrant")
POSITION_CLASSES = {"transductive": "position-transductive", "generalizing": "position-generalizing",
                    "unrecorded": "position class unrecorded"}
CELL_CLASSES = {"zero-shot": "zero-shot cell types", "retrained": "retrained per setting",
                "unrecorded": "cell-type class unrecorded"}

#: The board's panel vocabulary → the key `harness.panel_macros` writes for it. The two spellings
#: of the test panel are deliberate and both are load-bearing: the score json says `B` (the panel
#: letter `harness.panel_of` returns) and the board says `B_` (the biosample prefix a reader sees
#: in `B_bb`), so the map is the one place the two meet.
PANEL_JSON_KEY = {"V_breadth": "V_breadth", "V_matched": "V_matched", "B_": "B"}

#: the `scopes` value whose numbers live in the score json's `genome_wide` block
SCOPE_GENOME_WIDE = "genome-wide"

#: §5.2's middle number, and the one panel a single scoring pass can fail to populate.
#: `harness.panel_macros` MEASURES the matched assay set from the `B_` rows of the pass it is given
#: (`matched_to`), so a pass that scored only `V_` targets writes a `V_matched` block with an empty
#: `matched_to` and no experiments in it. That is not an 8-assay number of zero — it is no number,
#: and `add` refuses it rather than printing an empty aggregation under a panel heading. The fix is
#: `python -m candi.bench.external fill-panels --v <store.V_.json> --b <store.B_.json>`, which
#: re-measures `panels` over the union of the two passes' `per_track` and records `panels_from`.
PANEL_MATCHED = "V_matched"
PANEL_BREADTH = "V_breadth"
PANEL_TEST = "B_"
FILL_PANELS_CMD = "python -m candi.bench.external fill-panels --v <store.V_.json> --b <store.B_.json>"

#: Which single-panel regime a row's panel implies (t80). `V_breadth` and `V_matched` are two
#: aggregations of ONE `V_` pass, so both read the `V_` regime; `B_` reads the `B_` one. Used by
#: `accepted_regime_names` to keep the regime gate tied to the row's OWN declared panel.
PANEL_REGIME_PREFIX = {PANEL_BREADTH: "V_", PANEL_MATCHED: "V_", PANEL_TEST: "B_"}

#: §4's blanking rule, as method slugs. A method whose transferable parameters were fit at every
#: position has no genome-wide cell: the number would be a memorisation score, and "a blanked cell
#: is not computed". `add` refuses one rather than letting a badge carry it. The prose these three
#: names come from is `boards.json` `scopes["genome-wide"]["blanking_rule"]`, which the refusal
#: quotes, and `tests/test_leaderboard.py` holds the two in step.
GENOME_WIDE_BLANKED = ("Avocado", "ChromImpute", "Lavawizard")

#: §7's mandatory spread badge, in the THREE states §7's spread device really has. Which one a row
#: is, is a fact about the score json, never a judgement:
#:
#:   `native`      the method emitted its own per-bin spread — CANDI's heteroscedastic heads, or any
#:                 rival whose npz carries `signal_sigma` (`sigma_source` says `track`).
#:   `fitted-flat` a flat per-assay Gaussian from a training-residual table was wrapped around a
#:                 point prediction (`provenance.sigma_table`). Legal, and disclosed.
#:   `none`        NO SPREAD AT ALL: a point-only pass scored without a σ table. `SIGMA` is optional
#:                 in `slurm/t81_score_external.sh`, and only five methods have a table (the four
#:                 rivals and `avg-arcsinh`), so `avg`, `marginal`, `knn1` and `knn5` land here. The
#:                 row then carries no distributional cell for that arm — the scorer withholds
#:                 every σ-derived key — and the site draws no spread badge. A two-state badge
#:                 called this `native`, which claims a per-bin spread the pass never had.
SIGMA_STATE_NATIVE = "native"
SIGMA_STATE_FITTED = "fitted-flat"
SIGMA_STATE_NONE = "none"
SIGMA_BADGE_NATIVE = "native heteroscedastic"
SIGMA_BADGE_FITTED = "fitted flat σ"
SIGMA_BADGE_NONE = "point-only — no spread"
SIGMA_BADGE = {SIGMA_STATE_NATIVE: SIGMA_BADGE_NATIVE,
               SIGMA_STATE_FITTED: SIGMA_BADGE_FITTED,
               SIGMA_STATE_NONE: SIGMA_BADGE_NONE}

#: `candi.bench.external.build_record`'s own spellings, in `provenance.sigma_source` (per track).
#: `n/a` is a track with no pval arm at all, which is an absent arm rather than an absent spread.
SIGMA_SOURCE_OWN = "track"
SIGMA_SOURCE_TABLE = "sigma_table"
SIGMA_SOURCE_NONE = "none"
SIGMA_SOURCE_NO_SIGNAL = "n/a"

#: §7 — σ is fit on training-set residuals ONLY, never on `V_`, never on `B_`.
#: `competitors/sigma_pass.py` writes this prefix into `fitted_on`; a table without it was fit on
#: eval positions, which is a Rule 1 leak, and a row built on one is refused rather than badged.
SIGMA_FITTED_ON_PREFIX = "training-residuals:"

#: §4 — where the per-cell in-sample fraction would be read from. NOTHING WRITES IT TODAY: no key
#: of `candi.bench`'s or `candi.bench.external`'s score json holds it (checked 2026-09-02 across
#: `harness.run_bench` and `score_external`). `add` copies it the moment a producer starts writing
#: `provenance.in_sample_fraction`, and records an explicit `null` until then — so the row says the
#: fraction is unknown instead of implying it by an absent key.
IN_SAMPLE_KEY = "in_sample_fraction"

#: t434 (plan I8) — the row schemas. `candi_bench` is every row of `boards`; the other two live
#: under `boards.json` `schema_boards` and have their own shape gates (`gate_schema_row`).
ROW_SCHEMA_BENCH = "candi_bench"
ROW_SCHEMA_ICC = "icc_v1"
ROW_SCHEMA_EIC = "eic_position_v1"
SCHEMA_ROWS_DIR = "schema_rows"
SCHEMA_BUILD_DIR = "build"


class GateError(SystemExit):
    """A refused row or a failed check. Message first, exit code 1."""

    def __init__(self, msg: str) -> None:
        super().__init__(f"leaderboard: {msg}")


def _refuse_nan(token: str) -> float:
    raise GateError(f"score json carries a non-finite literal ({token}); NaN never enters a row")


def load_json(path: Path) -> Any:
    try:
        return json.loads(path.read_text(encoding="utf-8"), parse_constant=_refuse_nan)
    except FileNotFoundError:
        raise GateError(f"{path} does not exist")
    except json.JSONDecodeError as e:
        raise GateError(f"{path} is not valid JSON: {e}")


def dump_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, indent=1, ensure_ascii=False, allow_nan=False) + "\n"


# ---------------------------------------------------------------- registry ---

def load_registry(root: Path) -> Dict[str, Any]:
    reg = load_json(root / "registry.json")
    for field in ("metrics", "categories", "candi_self_comparison_bar"):
        if field not in reg:
            raise GateError(f"registry.json is missing `{field}`")
    for m in reg["metrics"]:
        for field in ("key", "arm", "category", "direction", "role", "floor", "decimals"):
            if field not in m:
                raise GateError(f"registry metric {m.get('key')} is missing `{field}`")
        if m["category"] not in reg["categories"]:
            raise GateError(f"registry metric {m['key']} names unknown category {m['category']}")
        if m["role"] == "ranked" and m["direction"] not in ("higher", "lower"):
            raise GateError(f"ranked metric {m['arm']}/{m['key']} needs a direction")
    return reg


def load_boards(root: Path) -> Dict[str, Any]:
    """boards.json — the regimes, plus the vocabularies §1 addresses a row by."""
    boards = load_json(root / "boards.json")
    for field in ("boards", "truths", "panels", "scopes", "markers", "anchor", "void",
                  "address"):
        if field not in boards:
            raise GateError(f"boards.json is missing `{field}`")
    for bid, b in boards["boards"].items():
        for field in ("label", "regime_id", "eval_set", "frozen", "caveats", "truths",
                      "noise_floor"):
            if field not in b:
                raise GateError(f"board `{bid}` is missing `{field}`")
        if "protocol" in b:
            raise GateError(f"board `{bid}` still carries `protocol` — P1/P2/P3 are retired "
                            "(BENCHMARK_DESIGN §9); the regime id and the `scope` field "
                            "replace them")
        for t in b["truths"]:
            if t not in boards["truths"]:
                raise GateError(f"board `{bid}` names unknown truth `{t}`")
        if "measured" not in b["noise_floor"]:
            raise GateError(f"board `{bid}` noise_floor block is missing `measured`")
    for bid, b in list(boards["boards"].items()) + [(ANCHOR, boards["anchor"])]:
        for field in ("store_manifest_hash", "regime_sha256"):
            if field not in b.get("frozen", {}):
                raise GateError(f"board `{bid}` frozen block is missing `{field}`")
        # every caveat carries a one-line headline the page shows collapsed; the two
        # arrays are parallel, so a caveat without a headline (or a stale extra one) is a gate
        heads = b.get("caveat_heads")
        n_cav = len(b.get("caveats", []))
        if heads is None or len(heads) != n_cav:
            raise GateError(f"board `{bid}`: `caveat_heads` must carry one headline per caveat "
                            f"({n_cav} caveats, {0 if heads is None else len(heads)} headlines)")
        for i, hd in enumerate(heads):
            if not isinstance(hd, str) or not hd.strip() or len(hd.split()) > 24:
                raise GateError(f"board `{bid}` caveat_heads[{i}] must be one short line "
                                f"(1–24 words), got {hd!r}")
    if ANCHOR in boards["boards"]:
        raise GateError("`anchor` is not a regime; it is the block underneath the ranked table")
    for bid, b in boards["boards"].items():
        if b.get("row_schema", ROW_SCHEMA_BENCH) != ROW_SCHEMA_BENCH:
            raise GateError(f"board `{bid}` names row_schema `{b['row_schema']}`; a regime under "
                            f"`boards` takes `{ROW_SCHEMA_BENCH}` rows only — other schemas live "
                            "under `schema_boards`")
    load_schema_boards(boards)
    for method, marks in (boards.get("method_markers") or {}).items():
        for mk in marks:
            if mk not in boards["markers"]:
                raise GateError(f"method_markers[{method}] names unknown marker `{mk}`")
    return boards


def board_spec(boards: Mapping[str, Any], bid: str) -> Mapping[str, Any]:
    """The container `bid` names: a regime, or the anchor block."""
    if bid == ANCHOR:
        return boards["anchor"]
    if bid not in boards["boards"]:
        raise GateError(f"unknown board `{bid}`; boards.json has "
                        f"{sorted(boards['boards'])} plus `{ANCHOR}`")
    return boards["boards"][bid]


def view_key(truth: str, panel: str, scope: str) -> str:
    return f"{truth}.{panel}.{scope}"


def container_truths(spec: Mapping[str, Any], bid: str) -> List[str]:
    """Which truths a container offers.

    A regime lists `truths`. The anchor block names one `truth` — the 2019 measurement the field
    was ranked under — and may list `truths` instead when the same rescore is also read against
    store truth. Read rather than assumed, so a store-truth anchor row is refused while the
    committed anchor offers challenge truth alone, and lands the moment it offers both.
    """
    if bid != ANCHOR:
        return list(spec["truths"])
    listed = spec.get("truths")
    return list(listed) if listed else [spec["truth"]]


def view_keys(boards: Mapping[str, Any], bid: str) -> List[str]:
    """Every address a container offers — one view per (truth, panel, scope).

    Derived, never listed by hand: the site cannot show a number until the reader has picked
    all three, which is what makes §1's rule structural instead of documented.
    """
    spec = board_spec(boards, bid)
    truths = container_truths(spec, bid)
    panels = [spec["panel"]] if bid == ANCHOR else list(boards["panels"])
    scopes = [spec["scope"]] if bid == ANCHOR else list(boards["scopes"])
    return [view_key(t, p, s) for t in truths for p in panels for s in scopes]


def view_is_ranked(boards: Mapping[str, Any], bid: str, view: str) -> Tuple[bool, str]:
    """Does this address rank, and if not, why not?

    Three separate reasons, all from the design and none of them an error state:
    the anchor block carries no regime (§6), `V_ matched` and `genome-wide` are reported but
    never ranked (§5.2, §4), and no regime ranks at all until its noise floor is measured (§15).
    """
    _truth, panel, scope = view.split(".", 2)
    if bid == ANCHOR:
        return False, ("An anchor we did not run. These rows carry no regime, so they never "
                       "share a ranking denominator with ours (BENCHMARK_DESIGN §6).")
    if not boards["panels"][panel].get("ranked"):
        return False, boards["panels"][panel]["eli5"]
    if not boards["scopes"][scope].get("ranked"):
        return False, boards["scopes"][scope]["eli5"]
    floor = board_spec(boards, bid)["noise_floor"]
    if not floor.get("measured"):
        return False, floor.get("note", "the noise floor on this panel is not measured yet")
    return True, ""


def metric_slot(metric: Mapping[str, Any]) -> str:
    """Which sub-dict of row['metrics'] a registry metric lives in."""
    return metric["arm"] if metric["arm"] in ("pval", "count") else "diagnostics"


def metric_id(metric: Mapping[str, Any]) -> str:
    return f"{metric_slot(metric)}/{metric['key']}"


# ---------------------------------------------------------------- add ---

#: Registry diagnostic keys. `candi.bench.harness.c_block` writes nested dicts under these
#: names (and under the combined `depthblind_biokeep`); the stamper flattens to scalars.
DIAGNOSTIC_KEYS: Tuple[str, ...] = (
    "covuse", "covshare", "depthdir", "depthcounterfact", "covspec", "depthblind", "biokeep")

#: Nested C-block instrument → the field the instrument itself names as the headline.
#: `covariate.depthdir`: "`monotone_frac` … is the number to read".
#: `covariate.depthcounterfact` / EVAL.md §C: the quoted number is `frac_min_at_true`.
#: `covariate.covspec` already averages the per-aspect gaps into `mean_gap`.
#: Keys not in this map have no code-defined panel scalar (see flatten_c_block).
_C_HEADLINES: Dict[str, str] = {
    "depthdir": "monotone_frac",
    "depthcounterfact": "frac_min_at_true",
    "covspec": "mean_gap",
}


def _finite_scalar(val: Any) -> Optional[float]:
    """A real number, not a bool (bool is an int) and not NaN/Inf."""
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return None
    out = float(val)
    return out if math.isfinite(out) else None


def flatten_c_block(cblock: Mapping[str, Any]) -> Dict[str, float]:
    """Lift `harness.c_block`'s nested C json onto the seven registry diagnostic keys.

    Scalars already scalar pass through. Nested instruments take the headline the
    instrument names (`_C_HEADLINES`). `depthblind_biokeep` splits: `biokeep` is
    `covariate.biokeep`'s `bio_silhouette`; `depthblind` has no single headline and
    is omitted. `covuse` and `covshare` are per-covariate and have no code-defined
    panel aggregate, so a nested form is omitted rather than averaged.
    """
    out: Dict[str, float] = {}
    for key in DIAGNOSTIC_KEYS:
        raw = cblock.get(key)
        got = _finite_scalar(raw)
        if got is not None:
            out[key] = got
            continue
        headline = _C_HEADLINES.get(key)
        if headline and isinstance(raw, dict):
            got = _finite_scalar(raw.get(headline))
            if got is not None:
                out[key] = got
    combo = cblock.get("depthblind_biokeep")
    if isinstance(combo, dict) and "biokeep" not in out:
        got = _finite_scalar(combo.get("bio_silhouette"))
        if got is not None:
            out["biokeep"] = got
    return out


def address_macro(score: Mapping[str, Any], panel: str, scope: str) -> Dict[str, Any]:
    """The `macro`-shaped block ONE ADDRESS names (§1, §4, §5.2). A lookup, never an aggregation.

    The scope picks which aggregation of the single scoring pass to read — the top level, or the
    `genome_wide` block a pass given `--held-out-chroms` also wrote — and the panel picks one of
    the three numbers `harness.panel_macros` put inside it.

    A score json with no `panels` block is refused rather than read as though its `macro` were one
    panel: `macro` pools every scored track, so stamping it under `V_matched` or `B_` would print a
    22-assay number beneath an 8-assay label, which is the single mislabelling this board exists to
    prevent. Re-score it — `panels` costs no extra inference.
    """
    if panel not in PANEL_JSON_KEY:
        raise GateError(f"panel `{panel}` names no block in a score json; the addressable panels "
                        f"are {sorted(PANEL_JSON_KEY)}")
    block: Any = score
    if scope == SCOPE_GENOME_WIDE:
        block = score.get("genome_wide")
        if not isinstance(block, dict):
            raise GateError(
                "score json carries no `genome_wide` block, so it holds no genome-wide number to "
                "stamp. One pass yields two aggregations only when the scorer was given "
                "--held-out-chroms; without it §4's blanking rule means the genome-wide number was "
                "NOT COMPUTED, and `add` never computes one")
    panels = block.get("panels")
    if not isinstance(panels, dict):
        raise GateError(
            f"score json's {scope} block has no `panels` — it predates §5.2's three numbers. Its "
            "`macro` pools every scored track and is not any one panel, so there is nothing here "
            f"to stamp under `{panel}`. Re-score with a scorer that writes `panels`")
    key = PANEL_JSON_KEY[panel]
    macro: Dict[str, Any] = {}
    for arm in ("pval", "count"):
        arm_panels = panels.get(arm)
        if not isinstance(arm_panels, dict):
            raise GateError(f"score json's panels block has no `{arm}` arm")
        got = arm_panels.get(key)
        if not isinstance(got, dict):
            raise GateError(f"score json's panels[{arm}] has no `{key}` block; it carries "
                            f"{sorted(arm_panels)}")
        if panel == PANEL_MATCHED:
            refuse_an_unfilled_matched_panel(arm_panels, arm, scope)
        macro[arm] = got
    return macro


def refuse_an_unfilled_matched_panel(arm_panels: Mapping[str, Any], arm: str, scope: str) -> None:
    """`V_matched` from a pass that scored no `B_` targets is no number at all. See `PANEL_MATCHED`.

    The check is per arm and conditional on the same arm's `V_breadth`, because an arm the pass
    could not score at all (the count arm under challenge truth: no counts in the 2019 data) has an
    empty `V_breadth` too, and that is an absence the address already handles. What is refused is
    the one case where `V_` rows WERE scored and the matched subset came out empty anyway — which
    can only mean the `B_` rows the subset is measured from were in a different pass.
    """
    breadth = arm_panels.get(PANEL_BREADTH)
    if not isinstance(breadth, dict) or not int(breadth.get("n_experiments") or 0):
        # No `V_` rows in the pass at all. If it scored `B_` rows, this is the `B_` half of the
        # programme being addressed as the middle number: both `V_` blocks come out empty, every
        # metric goes missing, and `--allow-missing` would stamp a metric-less row under a panel
        # heading. Refused by name instead. (An arm with no `B_` rows either — the count arm under
        # challenge truth — is an absent ARM, which the address already handles.)
        b_rows = arm_panels.get(PANEL_JSON_KEY[PANEL_TEST]) or {}
        if int(b_rows.get("n_experiments") or 0):
            raise GateError(
                f"this json has no V_ rows ({scope} panels[{arm}][{PANEL_BREADTH}] scored "
                f"{breadth.get('n_experiments') if isinstance(breadth, dict) else None} "
                f"experiments) while it scored {b_rows.get('n_experiments')} on `B_`, so it is the "
                f"`B_` pass. `{PANEL_MATCHED}` is the `V_` predictions aggregated over `B_`'s "
                f"assays: it is filled into the V_ json by fill-panels, and there is no matched "
                f"number in a B_ json to stamp. {FILL_PANELS_CMD}")
        return
    matched = arm_panels.get(PANEL_MATCHED) or {}
    if int(matched.get("n_experiments") or 0) and list(matched.get("matched_to") or []):
        return
    raise GateError(
        f"score json's {scope} panels[{arm}][{PANEL_MATCHED}] has no scored experiments "
        f"(matched_to={list(matched.get('matched_to') or [])!r}, "
        f"n_experiments={matched.get('n_experiments')!r}) while V_breadth scored "
        f"{breadth.get('n_experiments')}. The matched assay set is MEASURED from the pass's own "
        f"`B_` rows, and this pass had none, so there is no 8-assay number here to stamp — an "
        f"empty aggregation under a panel heading is exactly the mislabelling §5.2 exists to stop. "
        f"Fill it from the sibling `B_` pass first: {FILL_PANELS_CMD}")


def extract_metrics(score: Mapping[str, Any], registry: Mapping[str, Any],
                    allow_missing: bool, *, panel: str, scope: str,
                    truth_arms: Sequence[str] = ()
                    ) -> Tuple[Dict[str, Dict[str, float]], List[str]]:
    """Copy registry metrics out of a bench-shaped score json, at one address.

    Returns (metrics, missing ids). Diagnostics come from the top-level `C` block on both scopes:
    `C` re-decodes perturbed prompts over the source's windows, so it is a property of the run and
    not of either aggregation — neither `harness.run_bench` nor `score_external` writes a
    genome-wide counterpart to divide it into.

    `truth_arms` is `boards.json` `truths[<truth>]["arms"]` — the arms this truth can be scored on
    at all. An arm it does not offer is ABSENT BY RULE, not a gap: the 2019 challenge data carries
    no counts and no peak calls, so under `--truth challenge` the count arm and every peak-category
    key are empty in every score json, on purpose, and `gate_row_address` refuses a row that
    carries them. They are still recorded in `missing_metrics`, so the row says what it lacks —
    they just do not demand `--allow-missing`, which is left meaning what it says: a pval key this
    pass genuinely failed to produce.
    """
    if not isinstance(score.get("macro"), dict):
        raise GateError("score json has no `macro` block — not a candi.bench-shaped file")
    macro = address_macro(score, panel, scope)
    cblock = score.get("C") if isinstance(score.get("C"), dict) else {}
    diagnostics = flatten_c_block(cblock)
    out: Dict[str, Dict[str, float]] = {}
    missing: List[str] = []
    needs_flag: List[str] = []
    for m in registry["metrics"]:
        slot = metric_slot(m)
        if slot == "diagnostics":
            src = diagnostics
        else:
            src = macro.get(m["arm"], {}) if isinstance(macro.get(m["arm"]), dict) else {}
        val = src.get(m["key"])
        if val is None:
            # diagnostics are CANDI-lineage instruments; rivals lack them by construction and
            # their absence never needs --allow-missing.
            if slot != "diagnostics":
                missing.append(metric_id(m))
                arm = "peak" if m["category"] == "peaks" else m["arm"]
                if not truth_arms or arm in truth_arms:
                    needs_flag.append(metric_id(m))
            continue
        if not isinstance(val, (int, float)) or isinstance(val, bool) or not math.isfinite(val):
            raise GateError(f"metric {metric_id(m)} is not a finite number: {val!r}")
        out.setdefault(slot, {})[m["key"]] = float(val)
    if needs_flag and not allow_missing:
        raise GateError("score json lacks registry metrics "
                        f"{', '.join(needs_flag)}; re-run with --allow-missing to record the gap")
    check_companions(out, registry)
    return out, sorted(missing)


def check_companions(metrics: Mapping[str, Mapping[str, float]],
                     registry: Mapping[str, Any]) -> None:
    """A metric never enters without the companions the registry declares for it."""
    for m in registry["metrics"]:
        comps = m.get("companions") or []
        if not comps:
            continue
        slot = metric_slot(m)
        have = metrics.get(slot, {})
        if m["key"] in have:
            lacked = [c for c in comps if c not in have]
            if lacked:
                raise GateError(f"{metric_id(m)} present without its companion(s) "
                                f"{', '.join(lacked)} — refused (registry companion rule)")


# The t54 `--placement-method` path is RETIRED (§6): anchor rows are per-entrant score jsons now.


def truth_manifest_hash(score: Mapping[str, Any], truth: str) -> Optional[str]:
    """Check the score json's own truth against the row's address, and pin the challenge one.

    `candi.bench.external` writes `provenance.truth` on BOTH paths, so an absent block can only be
    an older file, which had no `--truth-root` to read and therefore read the store. Returns the
    truth root's `manifest_sha256` for a challenge row and `None` for a store row: under challenge
    truth the store manifest pins the grid but not what the numbers were compared against, and a
    row that cannot say which build of the 2019 truth it read is not reproducible (§6).
    """
    prov = score.get("provenance") if isinstance(score.get("provenance"), dict) else {}
    block = prov.get("truth") if isinstance(prov.get("truth"), dict) else None
    source = "store" if block is None else block.get("source")
    if truth == "challenge":
        if source != "challenge":
            raise GateError(
                f"--truth challenge, but this score json was measured against `{source}` truth "
                "(provenance.truth.source). A challenge row comes from a pass run with "
                "--truth-root; relabelling a store pass would put two truths on one page (§6)")
        sha = (block or {}).get("manifest_sha256")
        if not sha:
            raise GateError("challenge-truth score json names no provenance.truth.manifest_sha256 "
                            "— without it the row cannot say WHICH build of the 2019 truth it was "
                            "measured against")
        return str(sha)
    if source != "store":
        raise GateError(
            f"--truth store, but this score json was measured against `{source}` truth "
            "(provenance.truth.source). Address it as that truth, or score it against the store")
    return None


def sigma_state(score: Mapping[str, Any]) -> Tuple[str, Optional[str]]:
    """§7's spread device as `(state, fitted_on)`, and the Rule 1 refusal that comes with it.

    Three states, read off two provenance keys and nothing else (see `SIGMA_BADGE`):

    * `provenance.sigma_table` present → `fitted-flat`, and the table must have been fitted on
      TRAINING residuals. A table fitted on `V_` or `B_` read the panel the row is scored on, so
      the row is refused instead of badged.
    * no table, and `provenance.sigma_source` says every scored track brought its own
      `signal_sigma` → `native`.
    * no table, and every scored track's spread source is `none` → `none`: a point-only pass. It
      has no spread, so it has no distributional cell either.

    A pass that mixes the devices across its own tracks gets no badge at all: one label would be
    false for half the rows it stands over. A score json with no σ bookkeeping is a `candi.bench`
    harness pass, whose heads are heteroscedastic by construction — `native`.
    """
    prov = score.get("provenance") if isinstance(score.get("provenance"), dict) else {}
    sigma = prov.get("sigma_table")
    if isinstance(sigma, dict):
        fitted_on = str(sigma.get("fitted_on") or "")
        if not fitted_on.startswith(SIGMA_FITTED_ON_PREFIX):
            raise GateError(
                f"σ table `fitted_on` is {fitted_on!r}, which does not start with "
                f"{SIGMA_FITTED_ON_PREFIX!r}. §7 fits σ on training-set residuals only — never on "
                "`V_`, never on `B_` — so this table read the panel the row is scored on and the "
                "row is refused rather than badged")
        return SIGMA_STATE_FITTED, fitted_on
    sources = prov.get("sigma_source")
    kinds = ({str(v) for v in sources.values()} - {SIGMA_SOURCE_NO_SIGNAL}
             if isinstance(sources, dict) else set())
    if not kinds:
        # No `sigma_source` at all. `point_only_tracks` is the older half of the same pair, so it
        # is read before falling back to the harness's native heads.
        point_only = prov.get("point_only_tracks")
        if isinstance(point_only, list) and point_only:
            return SIGMA_STATE_NONE, None
        return SIGMA_STATE_NATIVE, None
    if SIGMA_SOURCE_TABLE in kinds:
        raise GateError(
            f"provenance.sigma_source says a σ table filled the spread on {sorted(kinds)} tracks, "
            "but provenance.sigma_table is absent — the row cannot name the table its numbers "
            "came from, so §7's badge cannot be stamped")
    if kinds == {SIGMA_SOURCE_OWN}:
        return SIGMA_STATE_NATIVE, None
    if kinds == {SIGMA_SOURCE_NONE}:
        return SIGMA_STATE_NONE, None
    raise GateError(
        f"provenance.sigma_source mixes spread devices across this pass's tracks ({sorted(kinds)}) "
        "— §7's badge stands over every number in the row, and one badge cannot say two things. "
        "Score the tracks that have their own `signal_sigma` separately from the point-only ones")


def in_sample_fraction(score: Mapping[str, Any]) -> Optional[float]:
    """§4's per-cell in-sample fraction, copied when a producer writes one. See `IN_SAMPLE_KEY`."""
    prov = score.get("provenance") if isinstance(score.get("provenance"), dict) else {}
    val = prov.get(IN_SAMPLE_KEY)
    if val is None:
        return None
    got = _finite_scalar(val)
    if got is None:
        raise GateError(f"provenance.{IN_SAMPLE_KEY} is not a finite number: {val!r}")
    return got


def address_ranks(boards: Mapping[str, Any], bid: str, panel: str, scope: str) -> bool:
    """Does the row's own address rank at all (§4, §5.2, §6)?

    The address alone: `V_matched` and `genome-wide` are reported and never ranked, and the anchor
    block shares no ranking denominator with a regime. The board's noise floor is a property of the
    board rather than of the row, so §15's "nothing ranks until the floor lands" stays where it
    can be lifted by one edit — `view_is_ranked`, at compile time.
    """
    if bid == ANCHOR:
        return False
    return bool(boards["panels"][panel].get("ranked")) and bool(boards["scopes"][scope].get("ranked"))


def method_markers(boards: Mapping[str, Any], bid: str) -> Mapping[str, Any]:
    """The markers a container's rows carry, by method.

    Every marker in the registry says what a method did while we trained it — an embedding
    substitution, no checkpoint to select, a selection key that is not CANDI's. None of that is
    true of an anchor row: those are 2019 submissions we never trained, and a shared slug
    (`Lavawizard` is both a retrained rival and a frozen entrant) must not carry our marker into
    the anchor block. So the anchor block takes no method markers at all.
    """
    if bid == ANCHOR:
        return {}
    return boards.get("method_markers") or {}


def refuse_a_blanked_cell(boards: Mapping[str, Any], method: str, scope: str) -> None:
    """§4 — a blanked genome-wide cell is not computed, so it is not stamped either."""
    if scope != SCOPE_GENOME_WIDE or method not in GENOME_WIDE_BLANKED:
        return
    rule = boards["scopes"][SCOPE_GENOME_WIDE].get("blanking_rule", "")
    raise GateError(f"`{method}` has no genome-wide cell on this board. {rule}")


def sha256_file(path: Path) -> str:
    """What a board's `frozen` hashes digest: a regime json, or the truth root's manifest.json."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def score_has_peak_head(score: Mapping[str, Any]) -> bool:
    """True when the score's macro carries `bernoulli_nll` — the stamp `loss_block` emits
    only if the producer supplied a real `peak_score` (`TrackRecord.has_peak_head`)."""
    macro = score.get("macro") if isinstance(score.get("macro"), dict) else {}
    for arm in ("pval", "count"):
        block = macro.get(arm)
        if isinstance(block, dict) and "bernoulli_nll" in block:
            return True
    return False


def score_path_of_record(path: Path) -> str:
    """Store vault evidence paths repo-relative, so any checkout resolves them."""
    s = str(path.resolve())
    marker = "/cruxvault/results/"
    return "cruxvault/results/" + s.split(marker, 1)[1] if marker in s else str(path)


def build_provenance(score: Mapping[str, Any], args: argparse.Namespace,
                     score_path: Path) -> Dict[str, Any]:
    prov = score.get("provenance")
    if not isinstance(prov, dict):
        raise GateError("score json has no `provenance` block")
    if "suite" not in prov:
        raise GateError("score provenance names no `suite` (scorer)")
    fir_path = args.fir_path
    if fir_path is None:
        sibling = score_path.parent / "FIR_PATH.txt"
        if sibling.exists():
            fir_path = sibling.read_text(encoding="utf-8").strip().splitlines()[0]
    if not fir_path:
        raise GateError("no FIR path: pass --fir-path or keep FIR_PATH.txt beside the score json")
    sigma = prov.get("sigma_table")
    sigma_id = None
    if isinstance(sigma, dict):
        sigma_id = {"method": sigma.get("method"), "fitted_on": sigma.get("fitted_on")}
        if not sigma_id["method"] or not sigma_id["fitted_on"]:
            raise GateError("score provenance sigma_table lacks method/fitted_on — no σ-table id")
    flags = {k: prov[k] for k in FLAG_KEYS if k in prov}
    out = {
        "scoring_sha": args.scoring_sha,
        "score_json": score_path_of_record(score_path),
        "fir_path": fir_path,
        "store_manifest_hash": args.store_manifest_hash,
        "regime": prov.get("regime"),
        "sigma_table": sigma_id,
        "has_peak_head": score_has_peak_head(score),
        "scorer": prov["suite"],
        "flags": flags,
        "artifacts_resolved_at_add": score_path.exists(),
    }
    # §5.2 — a `panels` block re-measured from a sibling pass says so, and the row says so too:
    # `V_matched` on such a row was measured from `B_` rows the SAME method scored in a different
    # pass, which a reader checking the number back to one score json needs to be told. Copied
    # verbatim (whatever `fill-panels` recorded), never summarised.
    if prov.get("panels_from") is not None:
        out["panels_from"] = prov["panels_from"]
    # method-level caveats recorded by the producer travel on the row (e.g. eDICE's
    # transductive + masking-rate caveats in its prediction manifest)
    manifest = prov.get("manifest") if isinstance(prov.get("manifest"), dict) else {}
    notes = {k: manifest[k] for k in ("notes", "caveat", "masking_caveat") if manifest.get(k)}
    if notes:
        out["method_notes"] = notes
    return out


def gate_address(boards: Mapping[str, Any], bid: str, truth: str, panel: str, scope: str) -> str:
    """§1's three reader-picked fields, against boards.json's own vocabulary. Returns the view key.

    Checked BEFORE any number is read, so an unknown truth, panel or scope is refused as the typo
    it is rather than as a missing block in the score json. Shared with `gate_row_address` so the
    stamper and the reader cannot drift apart on what an address is.
    """
    for field, value, vocab in (("truth", truth, "truths"), ("panel", panel, "panels"),
                                ("scope", scope, "scopes")):
        if value not in boards[vocab]:
            raise GateError(f"unknown {field} `{value}`; boards.json has "
                            f"{sorted(boards[vocab])}")
    offered = container_truths(board_spec(boards, bid), bid)
    if truth not in offered:
        raise GateError(f"truth `{truth}` is not offered by `{bid}` (it offers {sorted(offered)})")
    if bid == ANCHOR:
        # The anchor block sits at ONE address (§6): the 2019 field's own panel and scope. A row
        # anywhere else would rank beside our rows by living in the same directory tree.
        for field, value in (("panel", panel), ("scope", scope)):
            if value != boards["anchor"][field]:
                raise GateError(f"an anchor row is addressed {field} `{value}`, but the anchor "
                                f"block is `{boards['anchor'][field]}` only (§6)")
    return view_key(truth, panel, scope)


def gate_row_address(row: Mapping[str, Any], boards: Mapping[str, Any], bid: str,
                     registry: Mapping[str, Any]) -> str:
    """BENCHMARK_DESIGN §1 — resolve the row's address, or refuse the row.

    Returns the view key. Every field is checked against boards.json's own vocabulary, so a
    typo cannot invent a truth, a panel or a scope.
    """
    addr = row.get("address")
    if not isinstance(addr, dict):
        raise GateError(f"row {row.get('method')}@{row.get('version')} has no `address` block; "
                        "§1 gives no row a home without one")
    for field in ("regime", "truth", "panel", "scope"):
        if field not in addr:
            raise GateError(f"row {row['method']}@{row['version']} address lacks `{field}` — "
                            "§1: if any field is unknown, the row does not go in the table")
    if bid == ANCHOR:
        if addr["regime"] is not None:
            raise GateError(f"anchor row {row['method']}@{row['version']} names regime "
                            f"`{addr['regime']}` — we never trained these, so they carry none")
    else:
        want = boards["boards"][bid]["regime_id"]
        if addr["regime"] != want:
            raise GateError(f"row {row['method']}@{row['version']} says regime "
                            f"`{addr['regime']}` but lives under `{bid}` (`{want}`)")
    gate_address(boards, bid, addr["truth"], addr["panel"], addr["scope"])
    # §7 — the 2019 data has no counts and no peak calls, so those arms cannot be scored
    # against it. A row that carries them under challenge truth has two truths in it.
    if addr["truth"] == "challenge":
        allowed = set(boards["truths"]["challenge"]["arms"])
        for m in registry["metrics"]:
            block = row["metrics"].get(metric_slot(m), {})
            if m["key"] not in block:
                continue
            arm = "peak" if m["category"] == "peaks" else m["arm"]
            if arm not in allowed:
                raise GateError(
                    f"row {row['method']}@{row['version']} carries {arm}-arm metric "
                    f"`{m['key']}` under challenge truth — the 2019 data has no counts and no "
                    "peak calls, and two truths never share a row (§7)")
    for mk in row.get("markers", []):
        if mk not in boards["markers"]:
            raise GateError(f"row {row['method']}@{row['version']} carries unknown marker "
                            f"`{mk}`; boards.json has {sorted(boards['markers'])}")
    return view_key(addr["truth"], addr["panel"], addr["scope"])


def accepted_regime_names(board_regime: str, panel: str) -> Tuple[str, ...]:
    """The regime file names a row at `panel` may have been scored under (t80's derived regimes).

    A real pass never reads the board's shipped regime. `tools/declare_eval_pairs.py split` cuts it
    down to ONE panel first — `regime.eic_19.V_.json` out of `configs/regime.eic_19.json` — because
    one file carrying both panels would put the held-out panel inside the selection loop and
    nothing downstream could get it back out. `harness.StoreSource.provenance` then records that
    derived path, so comparing the board's basename alone would refuse every real row.

    So the gate accepts the shipped name, or the derived sibling of THE ROW'S OWN PANEL. Not any
    suffix: a `B_` row that names the `V_` regime was scored on the selection panel and is still
    refused, and so is `regime.eic_19.sigma.json`, which is a σ-fitting regime and no panel at all.
    """
    shipped = Path(board_regime).name
    prefix = PANEL_REGIME_PREFIX.get(panel)
    if prefix is None or not shipped.endswith(".json"):
        return (shipped,)
    return (shipped, f"{shipped[:-len('.json')]}.{prefix}.json")


def gate_row_against_board(row: Mapping[str, Any], board: Mapping[str, Any], bid: str) -> None:
    frozen = board["frozen"]
    for field in ("store_manifest_hash", "regime_sha256"):
        if str(frozen[field]).startswith(TODO_HASH):
            raise GateError(f"board `{bid}` eval-set hashes are not frozen yet; "
                            "stamp boards.json `frozen` before adding rows")
    prov = row["provenance"]
    if prov["store_manifest_hash"] != frozen["store_manifest_hash"]:
        raise GateError(f"row store manifest hash {prov['store_manifest_hash']} does not match "
                        f"board `{bid}` frozen hash {frozen['store_manifest_hash']} — "
                        "nobody quietly scores on easier data")
    if bid == ANCHOR and row["address"]["truth"] == "challenge":
        # The anchor block has no regime — we never trained these rows — so its second frozen hash
        # pins the TRUTH the rescore read instead: the sha256 of the truth root's manifest.json,
        # which every challenge score json carries as `provenance.truth.manifest_sha256`. A row
        # rescored against a different build of the 2019 truth is a different measurement.
        got = prov.get("truth_manifest_hash")
        if got != frozen["regime_sha256"]:
            raise GateError(
                f"anchor row truth manifest hash {got} does not match the anchor block's frozen "
                f"hash {frozen['regime_sha256']} — the anchor freezes the sha256 of the challenge "
                "truth root's manifest.json, because it has no regime to freeze")
    board_regime = board["eval_set"].get("regime", "")
    if board_regime.endswith(".json"):
        row_regime = prov.get("regime") or ""
        allowed = accepted_regime_names(board_regime, row["address"]["panel"])
        if Path(row_regime).name not in allowed:
            raise GateError(f"row regime `{row_regime}` is not board `{bid}`'s regime "
                            f"`{board_regime}`: a row at panel `{row['address']['panel']}` reads "
                            f"either that file or its derived single-panel sibling, so this gate "
                            f"accepts {list(allowed)} and nothing else")
    if row["metrics"].get("pval") and prov["flags"].get("pval_pred_space") != "-log10p":
        raise GateError("pval metrics extracted but provenance lacks pval_pred_space=-log10p — "
                        "the row predates the spaces contract and is not quotable (EVAL.md)")


def gate_row_shape(row: Mapping[str, Any], registry: Mapping[str, Any]) -> None:
    for field in ("board", "method", "version", "date", "lineage", "badges", "metrics",
                  "missing_metrics", "provenance"):  # `address` is gated separately
        if field not in row:
            raise GateError(f"row {row.get('method')}@{row.get('version')} is missing `{field}`")
    if not SLUG.match(row["method"]) or not SLUG.match(row["version"]):
        raise GateError(f"row method/version must match {SLUG.pattern}")
    if not DATE.match(row["date"]):
        raise GateError(f"row date `{row['date']}` is not YYYY-MM-DD")
    if row["lineage"] not in LINEAGES:
        raise GateError(f"row lineage `{row['lineage']}` is not one of {LINEAGES}")
    prov = row["provenance"]
    for field in ("scoring_sha", "score_json", "fir_path", "store_manifest_hash",
                  "regime", "scorer", "flags"):
        if not prov.get(field) and prov.get(field) != {}:
            raise GateError(f"row {row['method']}@{row['version']} provenance lacks `{field}` — "
                            "no provenance, no row (PRD §7.2)")
    metrics = row["metrics"]
    for slot, block in metrics.items():
        for key, val in block.items():
            if not isinstance(val, (int, float)) or isinstance(val, bool) \
                    or not math.isfinite(val):
                raise GateError(f"row {row['method']}@{row['version']} metric {slot}/{key} "
                                f"is not finite: {val!r}")
    check_companions(metrics, registry)


#: `add`'s flags the candi_bench path requires. The parser makes none of them required, because the
#: two other row schemas carry these facts in the row json; the candi_bench path refuses their
#: absence exactly as argparse used to.
BENCH_REQUIRED = ("truth", "panel", "scope", "method", "version", "date", "lineage",
                  "position_class", "cell_class", "scoring_sha", "store_manifest_hash")


def cmd_add(args: argparse.Namespace) -> int:
    root = Path(args.root)
    registry = load_registry(root)
    boards = load_boards(root)
    if args.board in schema_boards(boards):
        return cmd_add_schema(args, root, registry, boards)
    lacking = [f for f in BENCH_REQUIRED if getattr(args, f, None) is None]
    if lacking:
        args.parser.error("the following arguments are required: "
                          + ", ".join("--" + f.replace("_", "-") for f in lacking))
    board = board_spec(boards, args.board)
    score_path = Path(args.score)
    # §1 first: the address is resolved against boards.json before a single number is read, so a
    # field that does not exist is refused as a typo and not as a hole in the score json.
    gate_address(boards, args.board, args.truth, args.panel, args.scope)
    refuse_a_blanked_cell(boards, args.method, args.scope)
    score = load_json(score_path)
    truth_hash = truth_manifest_hash(score, args.truth)
    metrics, missing = extract_metrics(score, registry, args.allow_missing,
                                       panel=args.panel, scope=args.scope,
                                       truth_arms=boards["truths"][args.truth].get("arms") or ())
    # §5.2 — how big the exam this address names actually was, per arm, straight off the block the
    # address read (`harness.panel_macros` writes `n_experiments` and `assays` into every panel).
    # `V_breadth` and `V_matched` come out of ONE pass, so the pass-level count in
    # `provenance.flags.n_experiments` cannot say what the matched number aggregated; this can.
    panel_counts = {
        arm: {"n_experiments": int(block.get("n_experiments") or 0),
              "n_assays": len(block.get("assays") or [])}
        for arm, block in address_macro(score, args.panel, args.scope).items()}
    provenance = build_provenance(score, args, score_path)
    sigma_st, sigma_fitted_on = sigma_state(score)
    if truth_hash is not None:
        provenance["truth_manifest_hash"] = truth_hash
    row: Dict[str, Any] = {
        "schema_version": 2,
        "board": args.board,
        "address": {
            # §1's four non-metric fields beyond the method. The anchor block carries no
            # regime, because we never trained those rows.
            "regime": None if args.board == ANCHOR else board["regime_id"],
            "truth": args.truth,
            "panel": args.panel,
            "scope": args.scope,
        },
        "markers": sorted(method_markers(boards, args.board).get(args.method, [])),
        "method": args.method,
        "version": args.version,
        "date": args.date,
        "lineage": args.lineage,
        "badges": {
            "position": POSITION_CLASSES[args.position_class],
            "cell_types": CELL_CLASSES[args.cell_class],
            # §7 — every distributional cell says which spread device produced it, in the three
            # states there are. `sigma` is the label a reader sees; `sigma_state` is what the site
            # switches on, so "no spread at all" cannot be read as "its own spread".
            "sigma": SIGMA_BADGE[sigma_st],
            "sigma_state": sigma_st,
            "sigma_fitted_on": sigma_fitted_on,
        },
        # §4, §5.2, §6 — whether this address ranks at all. The board's noise floor is applied on
        # top of it at compile time; this is the address's own answer.
        "ranked": address_ranks(boards, args.board, args.panel, args.scope),
        "panel_counts": panel_counts,
        "in_sample_fraction": in_sample_fraction(score),
        "metrics": metrics,
        "missing_metrics": missing,
        "provenance": provenance,
    }
    gate_row_shape(row, registry)
    view = gate_row_address(row, boards, args.board, registry)
    gate_row_against_board(row, board, args.board)
    where = root / (ANCHOR if args.board == ANCHOR else f"rows/{args.board}")
    out = where / view / f"{args.method}@{args.version}.json"
    if out.exists() and not args.force:
        raise GateError(f"{out} already exists; pass --force to restamp")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(dump_json(row), encoding="utf-8")
    print(f"stamped {out.relative_to(root)}")
    return 0


# ---------------------------------------------------------------- ranking ---

def rank_spreads(values: Mapping[str, float], direction: str,
                 floor: Optional[float]) -> Dict[str, Tuple[int, int]]:
    """PRD §5.4.1 — rank spread per row id. Two rows whose gap is under the floor are tied.

    best = 1 + #{j beats i by more than the floor}; worst = N − #{i beats j by more than it}.
    No floor → floor 0: only exact ties share a rank.
    """
    f = floor or 0.0
    sign = -1.0 if direction == "higher" else 1.0
    ids = sorted(values)
    n = len(ids)
    out: Dict[str, Tuple[int, int]] = {}
    for i in ids:
        vi = sign * values[i]
        beat_me = sum(1 for j in ids if j != i and vi - sign * values[j] > f)
        i_beat = sum(1 for j in ids if j != i and sign * values[j] - vi > f)
        out[i] = (1 + beat_me, n - i_beat)
    return out


def interval_rank_spreads(intervals: Mapping[str, Tuple[float, float]]) -> Dict[str, Tuple[int, int]]:
    """Rank spread over [lo, hi] score intervals, lower is better.

    j is certainly better than i when hi_j < lo_i; both spreads count only certainties.
    """
    ids = sorted(intervals)
    n = len(ids)
    out: Dict[str, Tuple[int, int]] = {}
    for i in ids:
        lo_i, hi_i = intervals[i]
        surely_above = sum(1 for j in ids if j != i and intervals[j][1] < lo_i)
        surely_below = sum(1 for j in ids if j != i and hi_i < intervals[j][0])
        out[i] = (1 + surely_above, n - surely_below)
    return out


def compile_view(rows: Sequence[Mapping[str, Any]], registry: Mapping[str, Any],
                 view: str, ranked_here: bool = True,
                 unranked_reason: str = "") -> Dict[str, Any]:
    """One address: ranks, category sub-scores, composite spreads, sub-boards.

    `ranked_here` is a first-class state, not an error (§15). An address that does not rank —
    a reported-only panel or scope, the anchor block, or any regime whose noise floor is still
    unmeasured — still carries every number it has. It just carries no order over them, and
    says why. Nothing is silently dropped and nothing is silently ordered.
    """
    metrics_field = "metrics"
    ranked = [r for r in rows if r.get(metrics_field)]
    unranked = [r for r in rows if not r.get(metrics_field)]
    by_id = {f"{r['method']}@{r['version']}": r for r in ranked}

    def val(rid: str, m: Mapping[str, Any]) -> Optional[float]:
        return by_id[rid][metrics_field].get(metric_slot(m), {}).get(m["key"])

    ranked_metrics = [m for m in registry["metrics"] if m["role"] == "ranked"]
    metric_ranks: Dict[str, Dict[str, Tuple[int, int]]] = {}
    for m in ranked_metrics:
        have = {rid: val(rid, m) for rid in by_id}
        have = {rid: v for rid, v in have.items() if v is not None}
        if have:
            metric_ranks[metric_id(m)] = rank_spreads(have, m["direction"], m["floor"])

    # §5.2 / PI 2026-08-27 — a category is board-active when at least one row fully
    # covers it. A row that misses any active composite category is incomplete, not
    # last: no composite, no headline rank; it still ranks inside categories it covers.
    cats = registry["categories"]
    in_composite = [cid for cid, cat in sorted(cats.items()) if cat.get("in_composite")]

    def covers(rid: str, cid: str) -> bool:
        cat_metrics = [m for m in ranked_metrics if m["category"] == cid]
        return bool(cat_metrics) and all(val(rid, m) is not None for m in cat_metrics)

    composite_cats = [cid for cid in in_composite
                      if any(covers(rid, cid) for rid in by_id)]
    eligible = {rid for rid in by_id
                if all(covers(rid, cid) for cid in composite_cats)}

    out_rows = []
    intervals: Dict[str, Tuple[float, float]] = {}
    for rid, r in by_id.items():
        subscores: Dict[str, Tuple[float, float]] = {}
        for cid in in_composite:
            if not covers(rid, cid):
                continue
            spreads = [metric_ranks[metric_id(m)][rid]
                       for m in ranked_metrics if m["category"] == cid]
            if spreads:
                subscores[cid] = (sum(s[0] for s in spreads) / len(spreads),
                                  sum(s[1] for s in spreads) / len(spreads))
        composite = None
        partial = rid not in eligible
        if not partial and composite_cats:
            used = [subscores[cid] for cid in composite_cats]
            composite = (sum(s[0] for s in used) / len(used),
                         sum(s[1] for s in used) / len(used))
            intervals[rid] = composite
        missing_cats = [cid for cid in composite_cats if not covers(rid, cid)]
        out_rows.append({
            "id": rid,
            "method": r["method"],
            "version": r["version"],
            "date": r["date"],
            "lineage": r["lineage"],
            "badges": r["badges"],
            "metrics": r[metrics_field],
            "missing_metrics": r.get("missing_metrics", []),
            "provenance": r["provenance"],
            "address": r.get("address"),
            "markers": r.get("markers", []),
            # §4, §5.2 — the row's own rankability, and the fraction §4 wants printed beside a
            # genome-wide number (`null` until a producer writes one — see `IN_SAMPLE_KEY`).
            "ranked": bool(r.get("ranked")),
            # §5.2 — the size of the exam this row's own address named, per arm. Absent on a row
            # stamped before it was recorded, which is why the site treats it as optional.
            "panel_counts": r.get("panel_counts") or {},
            "in_sample_fraction": r.get("in_sample_fraction"),
            "has_peak_head": bool((r.get("provenance") or {}).get("has_peak_head")),
            "verified": bool(r["provenance"].get("artifacts_resolved_at_add")),
            "metric_ranks": {mid: list(rk[rid]) for mid, rk in metric_ranks.items()
                             if rid in rk},
            "category_subscores": {c: list(s) for c, s in subscores.items()},
            "composite": list(composite) if composite else None,
            "partial_coverage": partial and bool(composite_cats),
            "missing_composite_categories": missing_cats,
        })
    overall = interval_rank_spreads(intervals) if intervals else {}
    for row in out_rows:
        row["rank"] = list(overall[row["id"]]) if row["id"] in overall else None
    out_rows.sort(key=lambda r: (r["composite"] is None,
                                 r["composite"] or [math.inf, math.inf],
                                 r["method"], r["version"]))

    # count-arm sub-board (§5.2): ranks only the methods that emit counts.
    count_m = next(m for m in registry["metrics"]
                   if m["arm"] == "count" and m["key"] == "crps")
    count_rows = [r for r in out_rows
                  if all(k in r["metrics"].get("count", {})
                         for k in ["crps", *count_m.get("companions", [])])]
    count_vals = {r["id"]: r["metrics"]["count"]["crps"] for r in count_rows}
    count_ranks = rank_spreads(count_vals, count_m["direction"], count_m["floor"]) \
        if count_vals else {}
    sub_count = {
        "note": cats["count_arm"]["note"],
        "rows": sorted(({"id": r["id"], "method": r["method"], "version": r["version"],
                         "metrics": {"count": r["metrics"]["count"]},
                         "rank": list(count_ranks[r["id"]])} for r in count_rows),
                       key=lambda r: (r["rank"], r["method"], r["version"])),
    }

    # CANDI-lineage sub-board (§5.3): covariate diagnostics, CANDI versions only.
    lineage_rows = [{"id": r["id"], "method": r["method"], "version": r["version"],
                     "date": r["date"], "metrics": {"diagnostics": r["metrics"]["diagnostics"]}}
                    for r in out_rows
                    if r["lineage"] == "candi" and r["metrics"].get("diagnostics")]
    sub_lineage = {"note": cats["covariate_diagnostics"]["note"],
                   "rows": sorted(lineage_rows, key=lambda r: (r["date"], r["id"]))}

    if not ranked_here:
        # Keep every number, drop every order. A rank computed without a resolution band
        # would be a claim we cannot make (§15); a hidden number would be evidence withheld.
        for row in out_rows:
            row["rank"] = None
            row["composite"] = None
            row["metric_ranks"] = {}
            row["category_subscores"] = {}
            row["partial_coverage"] = False
            row["missing_composite_categories"] = []
        out_rows.sort(key=lambda r: (r["method"], r["version"]))
        for r in sub_count["rows"]:
            r["rank"] = None
        sub_count["rows"].sort(key=lambda r: (r["method"], r["version"]))

    return {
        "categories_in_composite": composite_cats if ranked_here else [],
        "ranking": {"state": "ranked" if ranked_here else "unranked",
                    "reason": "" if ranked_here else unranked_reason},
        "rows": out_rows,
        "unscored": sorted(({"id": f"{r['method']}@{r['version']}", "method": r["method"],
                             "version": r["version"],
                             "note": f"no scores stamped at {view}"} for r in unranked),
                           key=lambda r: r["id"]),
        "sub_boards": {"count_arm": sub_count, "candi_lineage": sub_lineage},
    }


def read_rows(root: Path, boards: Mapping[str, Any], registry: Mapping[str, Any],
              bid: str) -> Dict[str, List[Dict[str, Any]]]:
    """Every stamped row of one container, bucketed by address."""
    board = board_spec(boards, bid)
    base = root / (ANCHOR if bid == ANCHOR else f"rows/{bid}")
    by_view: Dict[str, List[Dict[str, Any]]] = {v: [] for v in view_keys(boards, bid)}
    for path in sorted(base.glob("*/*.json")) if base.exists() else []:
        row = load_json(path)
        gate_row_shape(row, registry)
        view = gate_row_address(row, boards, bid, registry)
        gate_row_against_board(row, board, bid)
        if row["board"] != bid:
            raise GateError(f"{path} says board `{row['board']}` but lives under `{bid}`")
        if path.parent.name != view:
            raise GateError(f"{path} is addressed `{view}` but lives under "
                            f"`{path.parent.name}` — the path is the address")
        if view not in by_view:
            raise GateError(f"{path} is addressed `{view}`, which `{bid}` does not offer")
        by_view[view].append(row)
    return by_view


def compile_pending(board: Mapping[str, Any], bid: str, stamped: Sequence[str],
                    markers: Mapping[str, Any]) -> List[Dict[str, Any]]:
    out = []
    raw_pending = board.get("pending") or []
    if not isinstance(raw_pending, list):
        raise GateError(f"board `{bid}` pending must be a list")
    for item in raw_pending:
        if not isinstance(item, dict) or not item.get("method"):
            raise GateError(f"board `{bid}` pending entry needs a `method`")
        if not SLUG.match(item["method"]):
            raise GateError(f"board `{bid}` pending method `{item['method']}` is not a slug")
        if item["method"] in stamped:
            continue
        lineage = item.get("lineage") or "rival"
        if lineage not in LINEAGES:
            raise GateError(f"board `{bid}` pending `{item['method']}` lineage "
                            f"`{lineage}` is not one of {LINEAGES}")
        out.append({
            "method": item["method"],
            "version": item.get("version") or "",
            "lineage": lineage,
            "markers": sorted(markers.get(item["method"], [])),
            "note": item.get("note") or "results computing",
        })
    out.sort(key=lambda p: (p["method"], p["version"]))
    return out


def compile_void(root: Path, boards: Mapping[str, Any],
                 registry: Mapping[str, Any]) -> Dict[str, Any]:
    """§3.3 — what the board used to show, named but never numbered.

    The row files are read and shape-gated so they cannot rot, then everything except the
    identity is dropped. Printing a void score under a new label is the one failure this whole
    redesign exists to prevent, so the compiler removes the temptation rather than warning
    about it.
    """
    meta = boards["void"]
    rows = []
    base = root / "void"
    for path in sorted(base.glob("*/*.json")) if base.exists() else []:
        row = load_json(path)
        gate_row_shape(row, registry)
        former = path.parent.name
        if row["board"] != former:
            raise GateError(f"{path} says board `{row['board']}` but lives under `{former}`")
        rows.append({
            "method": row["method"],
            "version": row["version"],
            "date": row["date"],
            "lineage": row["lineage"],
            "former_board": former,
            "reason": meta.get("reason_by_board", {}).get(former, meta.get("eli5", "")),
        })
    rows.sort(key=lambda r: (r["former_board"], r["method"], r["version"]))
    return {"meta": meta, "rows": rows}


def compile_leaderboard(root: Path) -> Dict[str, Any]:
    registry = load_registry(root)
    boards = load_boards(root)
    out_boards: Dict[str, Any] = {}
    for bid in sorted(list(boards["boards"]) + [ANCHOR]):
        board = board_spec(boards, bid)
        by_view = read_rows(root, boards, registry, bid)
        views = {}
        for view, rows in sorted(by_view.items()):
            ranked_here, why = view_is_ranked(boards, bid, view)
            views[view] = compile_view(rows, registry, view, ranked_here, why)
        canonical = CANONICAL_VIEW if CANONICAL_VIEW in views else sorted(views)[0]
        climb: Dict[str, List[Dict[str, Any]]] = {}
        for r in views[canonical]["rows"]:
            climb.setdefault(r["method"], []).append(
                {"date": r["date"], "version": r["version"],
                 "composite": r["composite"], "lineage": r["lineage"]})
        for entries in climb.values():
            entries.sort(key=lambda e: (e["date"], e["version"]))
        stamped_methods = {r["method"] for rows in by_view.values() for r in rows}
        out_boards[bid] = {
            # `row_schema` is the dispatch key of `add`; the site never reads it, and leaving it
            # out keeps the compiled payload of the two candi_bench regimes byte-identical (t434).
            "meta": {k: v for k, v in board.items() if k != "row_schema"},
            "kind": "anchor" if bid == ANCHOR else "regime",
            "canonical_view": canonical,
            "views": views,
            "climb": climb,
            "pending": compile_pending(board, bid, sorted(stamped_methods),
                                       method_markers(boards, bid)),
        }
    n_diag, scorers, lineages = 0, set(), set()
    for board in out_boards.values():
        view = board["views"][board["canonical_view"]]
        n_diag += len(view["sub_boards"]["candi_lineage"]["rows"])
        for r in view["rows"]:
            if r.get("provenance", {}).get("scorer"):
                scorers.add(r["provenance"]["scorer"])
            if r.get("lineage"):
                lineages.add(r["lineage"])
    return {
        "schema_version": 2,
        # `schema_metrics` belongs to the schema boards; see `compile_schema_boards`
        "registry": {k: v for k, v in registry.items() if k != "schema_metrics"},
        "address": boards["address"],
        "truths": boards["truths"],
        "panels": boards["panels"],
        "panel_rules": boards.get("panel_rules", {}),
        "scopes": boards["scopes"],
        "markers": boards["markers"],
        "deferred_regimes": boards.get("deferred_regimes", []),
        "canonical_view": CANONICAL_VIEW,
        "boards": out_boards,
        "anchor_id": ANCHOR,
        "void": compile_void(root, boards, registry),
        "covariate_coverage": {
            "n_rows_with_diagnostics": n_diag,
            "scorers": sorted(scorers),
            "lineages": sorted(lineages),
        },
        "reproducibility": {
            "score_command": "python -m candi.bench.external --store <regime.json> "
                             "--pred <pred_root> --out <scores.json>",
            "stamp_command": "python tools/leaderboard.py add <scores.json> --board <b> "
                             "--method <m> --version <v> ...",
            "note": "Every row links its score json and FIR path; scoring stays a manual Fir "
                    "run and this build only compiles what was stamped (PRD §6, §9).",
        },
    }


SITE_FILES = ("index.html", "app.js", "style.css", "help.json")


def cmd_build(args: argparse.Namespace) -> int:
    root = Path(args.root)
    out = Path(args.out)
    compiled = compile_leaderboard(root)
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    (out / "leaderboard.json").write_text(dump_json(compiled), encoding="utf-8")
    schema_dir = root / SCHEMA_BUILD_DIR
    schema_dir.mkdir(parents=True, exist_ok=True)
    (schema_dir / "schema_boards.json").write_text(dump_json(compile_schema_boards(root)),
                                                   encoding="utf-8")
    for name in SITE_FILES:
        src = root / "site" / name
        if not src.exists():
            raise GateError(f"site source {src} is missing")
        (out / name).write_bytes(src.read_bytes())
    print(f"built {out} ({len(compiled['boards']) - 1 + len(schema_boards(load_boards(root)))} "
          "regimes + the anchor block, "
          f"{len(compiled['void']['rows'])} void rows)")
    return 0


def cmd_check(args: argparse.Namespace) -> int:
    root = Path(args.root)
    registry = load_registry(root)
    boards = load_boards(root)
    n_rows = 0
    for bid in sorted(list(boards["boards"]) + [ANCHOR]):
        board = board_spec(boards, bid)
        base = root / (ANCHOR if bid == ANCHOR else f"rows/{bid}")
        for path in sorted(base.glob("*/*.json")) if base.exists() else []:
            row = load_json(path)
            gate_row_shape(row, registry)
            gate_row_address(row, boards, bid, registry)
            gate_row_against_board(row, board, bid)
            # integrity: when the stamped score json is reachable here, its macro must still
            # say what the row says. Unreachable (CI has no cruxvault/results) is a skip.
            score_path = Path(row["provenance"]["score_json"])
            if not score_path.is_absolute():
                score_path = REPO / score_path
            if score_path.exists():
                # re-extracted at the ROW'S OWN ADDRESS: a row that silently started reading a
                # different panel or scope of the same file would still match otherwise.
                fresh, _ = extract_metrics(load_json(score_path), registry, allow_missing=True,
                                           panel=row["address"]["panel"],
                                           scope=row["address"]["scope"])
                stamped = {slot: block for slot, block in row["metrics"].items() if block}
                if fresh != stamped:
                    raise GateError(f"{path} no longer matches its score json {score_path}")
            n_rows += 1
    # t434 — rows of the two non-candi_bench schemas, every gate re-run (the look gate included)
    for bid in sorted(schema_boards(boards)):
        n_rows += sum(len(v) for v in read_schema_rows(root, boards, registry, bid).values())
    # void rows are never printed as numbers, but they are still gated so they cannot rot
    n_void = 0
    for path in sorted((root / "void").glob("*/*.json")) if (root / "void").exists() else []:
        gate_row_shape(load_json(path), registry)
        n_void += 1
    for name in SITE_FILES:
        src = root / "site" / name
        if not src.exists():
            raise GateError(f"site source {src} is missing")
        # the W3C namespace identifier (SVG createElementNS / favicon xmlns) is a name,
        # not a request; everything else that smells like a URL is refused.
        text = src.read_text(encoding="utf-8") \
            .replace("http://www.w3.org/", "").replace("http%3A%2F%2Fwww.w3.org%2F", "")
        if "http://" in text or "https://" in text:
            raise GateError(f"{src} references an external URL — the site makes no "
                            "external requests (PRD §8)")
    with tempfile.TemporaryDirectory() as tmp:
        a, b = Path(tmp) / "a", Path(tmp) / "b"
        for target in (a, b):
            ns = argparse.Namespace(root=root, out=target)
            cmd_build(ns)
        for name in ("leaderboard.json", *SITE_FILES):
            if (a / name).read_bytes() != (b / name).read_bytes():
                raise GateError(f"build is not deterministic: {name} differs between reruns")
    # the schema boards are not shipped with the site (`build` writes exactly what it wrote before
    # t434); their compiled payload is what `position` reads, and it must be deterministic too
    if dump_json(compile_schema_boards(root)) != dump_json(compile_schema_boards(root)):
        raise GateError("schema boards do not compile deterministically")
    n_regimes = len(boards["boards"]) + len(schema_boards(boards))
    print(f"check passed: {n_rows} rows, {n_void} void, {n_regimes} regimes "
          "+ the anchor block, deterministic rebuild bit-exact")
    return 0


# ---------------------------------------------------------------- schema boards (t434) ---
#
# Plan I8. Two regimes whose rows are not `candi.bench.external` score jsons:
#
#   icc.p256       row_schema icc_v1           one row = one method's seed means and seed SDs of the
#                                              15 ICC keys (cruxvault/results/t408/summarize.py):
#                                              11 headline metrics + 4 CRPS companions (the
#                                              oracle-scaled part and scale error of count_crps and
#                                              of correction_crps_model)
#   eic.challenge  row_schema eic_position_v1  one row = one entry's position on one 2019 board,
#                                              under the organizers' ranking statistic
#
# They sit under `boards.json` `schema_boards`, not under `boards`, with a board-local vocabulary
# and rows under `leaderboard/schema_rows/`, not `leaderboard/rows/`: tests/test_leaderboard.py
# runs the candi_bench gates on every `rows/*/*/*.json` and wants a help card for every method
# there. Their compiled payload (`compile_schema_boards`) is what `position` reads; `build` writes
# it to `<root>/build/schema_boards.json`, apart from its `--out` folder, so the two candi_bench
# regimes, their rows and every file of `--out` are byte-identical to what they were. The gates that apply, as I8 states them: the address (method, regime, truth,
# panel, scope, metric) is the row's path; both `frozen` hashes are enforced; no ranking until
# `noise_floor.measured`; the companion rule; and each schema has its own shape gate in place of
# the `candi.bench.external` one.

ICC_KINDS = ("model", "ablation", "rival")
EIC_ENTRANT = "entrant"
LOOK_STATUSES = ("registered", "reported")
HEX64 = re.compile(r"^[0-9a-f]{64}$")


def schema_boards(boards: Mapping[str, Any]) -> Dict[str, Any]:
    """The `schema_boards` regimes by id (the block's own `doc` string is not one)."""
    block = boards.get("schema_boards") or {}
    return {bid: spec for bid, spec in block.items() if bid != "doc"}


def _repo_path(p: str) -> Path:
    path = Path(p)
    return path if path.is_absolute() else REPO / path


def _schema_views(spec: Mapping[str, Any]) -> Dict[str, str]:
    """{view key: alias}. The view key is the address `truth.panel.scope`, as on the old boards;
    the alias is what `position --view` takes (`validation`, `moesm2`, `moesm4` on eic.challenge;
    the view key itself on icc.p256, which has one view)."""
    scope = sorted(spec["scopes"])
    if spec["row_schema"] == ROW_SCHEMA_EIC:
        return {view_key(v["truth"], v["panel"], scope[0]): alias
                for alias, v in spec["views"].items()}
    keys = [view_key(t, p, s) for t in spec["truths"] for p in spec["panels"] for s in scope]
    return {k: k for k in keys}


def load_schema_boards(boards: Mapping[str, Any]) -> None:
    """Gate every `schema_boards` regime the way `load_boards` gates the old ones."""
    for bid, b in schema_boards(boards).items():
        if bid in boards["boards"] or bid == ANCHOR:
            raise GateError(f"schema board `{bid}` collides with a regime of `boards`")
        for field in ("label", "regime_id", "row_schema", "truths", "panels", "scopes", "kinds",
                      "eval_set", "frozen", "noise_floor", "caveats", "caveat_heads"):
            if field not in b:
                raise GateError(f"schema board `{bid}` is missing `{field}`")
        if b["regime_id"] != bid:
            raise GateError(f"schema board `{bid}` regime_id is `{b['regime_id']}`")
        if b["row_schema"] not in (ROW_SCHEMA_ICC, ROW_SCHEMA_EIC):
            raise GateError(f"schema board `{bid}` names unknown row_schema `{b['row_schema']}`")
        known_truths = set(boards["truths"]) | set(b.get("truth_defs") or {})
        for t in b["truths"]:
            if t not in known_truths:
                raise GateError(f"schema board `{bid}` names unknown truth `{t}`")
        if len(b["scopes"]) != 1:
            raise GateError(f"schema board `{bid}` must name exactly one scope")
        floor_fields = ("measured", "rule") if b["row_schema"] == ROW_SCHEMA_ICC else ("rule",)
        if b["row_schema"] == ROW_SCHEMA_EIC and "measured" in b["noise_floor"]:
            raise GateError(f"schema board `{bid}`: `measured` is derived per view (every entrant "
                            "row carries position_range), never set by hand")
        for field in floor_fields:
            if field not in b["noise_floor"]:
                raise GateError(f"schema board `{bid}` noise_floor block is missing `{field}`")
        if len(b["caveat_heads"]) != len(b["caveats"]):
            raise GateError(f"schema board `{bid}`: `caveat_heads` must carry one headline per "
                            "caveat")
        frozen = b["frozen"]
        for field in ("store_manifest_hash", "regime_sha256"):
            if field not in frozen:
                raise GateError(f"schema board `{bid}` frozen block is missing `{field}`")
        hashes = [frozen["regime_sha256"]]
        if b["row_schema"] == ROW_SCHEMA_EIC:
            for field in ("views", "looks_tsv"):
                if field not in b:
                    raise GateError(f"schema board `{bid}` is missing `{field}`")
            for alias, v in b["views"].items():
                if v.get("truth") not in b["truths"] or v.get("panel") not in b["panels"]:
                    raise GateError(f"schema board `{bid}` view `{alias}` names a truth or panel "
                                    "the board does not offer")
                if not isinstance(v.get("blind"), bool):
                    raise GateError(f"schema board `{bid}` view `{alias}` must say `blind`")
            per_view = frozen["store_manifest_hash"]
            if not isinstance(per_view, dict) or set(per_view) != set(b["views"]):
                raise GateError(f"schema board `{bid}` frozen.store_manifest_hash must hold one "
                                "hash per view (the sha256 of the view's published table)")
            hashes += list(per_view.values())
        else:
            hashes.append(frozen["store_manifest_hash"])
        for h in hashes:
            if not HEX64.match(str(h)):
                raise GateError(f"schema board `{bid}` frozen hash `{h}` is not a sha256; a "
                                "board refuses rows until it is frozen")


def schema_metric_specs(registry: Mapping[str, Any], schema: str) -> List[Dict[str, Any]]:
    specs = (registry.get("schema_metrics") or {}).get(schema)
    if not specs:
        raise GateError(f"registry.json has no `schema_metrics.{schema}`")
    return specs


def _finite(val: Any) -> bool:
    return _finite_scalar(val) is not None


def _gate_icc_shape(row: Mapping[str, Any], spec: Mapping[str, Any], bid: str,
                    registry: Mapping[str, Any], rid: str) -> None:
    if row["kind"] not in ICC_KINDS:
        raise GateError(f"{rid}: kind `{row['kind']}` is not one of {ICC_KINDS}")
    fam = row.get("family")
    if row["kind"] == "ablation" and not fam:
        raise GateError(f"{rid}: an ablation names its `family` (the method it ablates); --strict "
                        "ranks a method against the best OTHER method")
    if fam is not None and (not isinstance(fam, str) or not SLUG.match(fam)):
        raise GateError(f"{rid}: family {fam!r} is not a slug")
    n = row.get("n_seeds")
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise GateError(f"{rid}: `n_seeds` must be a positive integer, got {n!r}")
    specs = schema_metric_specs(registry, ROW_SCHEMA_ICC)
    keys = [m["key"] for m in specs]
    caps = row.get("capabilities")
    if caps is not None:
        known = {m["counts_when"] for m in specs if m.get("counts_when")}
        if not isinstance(caps, dict) or not all(isinstance(v, bool) for v in caps.values()):
            raise GateError(f"{rid}: `capabilities` must be a dict of booleans, got {caps!r}")
        stray = sorted(set(caps) - known)
        if stray:
            raise GateError(f"{rid}: capabilities {stray} are named by no metric's `counts_when` "
                            f"({sorted(known)})")
    metrics = row.get("metrics")
    missing = row.get("missing_metrics")
    if not isinstance(metrics, dict) or not isinstance(missing, list):
        raise GateError(f"{rid}: an icc_v1 row carries `metrics` (dict) and `missing_metrics` "
                        "(list)")
    unknown = sorted(set(metrics) - set(keys))
    if unknown:
        raise GateError(f"{rid}: metrics {unknown} are not icc_v1 keys")
    lacked = [k for k in keys if k not in metrics and k not in missing]
    if lacked:
        raise GateError(f"{rid}: lacks icc_v1 metrics {lacked}; a metric is present or listed "
                        "in `missing_metrics`, never silently absent")
    for key, cell in metrics.items():
        if not isinstance(cell, dict) or not _finite(cell.get("mean")):
            raise GateError(f"{rid}: metric {key} needs a finite `mean`")
        vals = cell.get("values")
        if not isinstance(vals, list) or len(vals) != n or not all(_finite(v) for v in vals):
            raise GateError(f"{rid}: metric {key} `values` must be {n} finite seed values")
        sd = cell.get("sd")
        if n >= 2 and not _finite(sd):
            raise GateError(f"{rid}: metric {key} has {n} seeds and no finite `sd`; the noise "
                            "floor of this board is 2 x the larger seed SD")
        if n == 1 and sd is not None:
            raise GateError(f"{rid}: metric {key} is one seed, so its `sd` is null")
        mean = sum(vals) / n
        if abs(cell["mean"] - mean) > 1e-12:
            raise GateError(f"{rid}: metric {key} mean {cell['mean']!r} is not the mean of its "
                            f"values ({mean!r})")
        if n >= 2:
            ssd = math.sqrt(sum((v - mean) ** 2 for v in vals) / (n - 1))
            if abs(sd - ssd) > 1e-12:
                raise GateError(f"{rid}: metric {key} sd {sd!r} is not the sample SD of its "
                                f"values ({ssd!r})")
    for m in specs:
        if m["key"] in metrics:
            lack = [c for c in m.get("companions") or [] if c not in metrics]
            if lack:
                raise GateError(f"{rid}: {m['key']} present without its companion(s) "
                                f"{', '.join(lack)} — refused (registry companion rule)")
    prov = row["provenance"]
    jsons = prov.get("score_jsons")
    if not isinstance(jsons, list) or len(jsons) != n or not all(jsons):
        raise GateError(f"{rid}: provenance.score_jsons must name the {n} score json(s)")
    frozen = spec["frozen"]
    if prov.get("evalset_sha256") != frozen["regime_sha256"]:
        raise GateError(f"{rid}: eval-set hash {prov.get('evalset_sha256')} does not match board "
                        f"`{bid}` frozen hash {frozen['regime_sha256']} — nobody quietly scores "
                        "on easier data")
    if prov.get("tables_sha256") != frozen["store_manifest_hash"]:
        raise GateError(f"{rid}: tables hash {prov.get('tables_sha256')} does not match board "
                        f"`{bid}` frozen hash {frozen['store_manifest_hash']}")


def read_looks(path: Path) -> Dict[str, Dict[str, str]]:
    """LOOKS.tsv (plan I5) by look_id."""
    if not path.exists():
        return {}
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        return {}
    head = lines[0].split("\t")
    out = {}
    for line in lines[1:]:
        if line.strip():
            rec = dict(zip(head, line.split("\t")))
            out[rec.get("look_id", "")] = rec
    return out


def _gate_eic_shape(row: Mapping[str, Any], spec: Mapping[str, Any], bid: str,
                    registry: Mapping[str, Any], rid: str) -> None:
    if row["kind"] not in spec["kinds"]:
        raise GateError(f"{rid}: kind `{row['kind']}` is not one of {spec['kinds']}")
    alias = row.get("view")
    if alias not in spec["views"]:
        raise GateError(f"{rid}: view `{alias}` is not one of {sorted(spec['views'])}")
    for m in schema_metric_specs(registry, ROW_SCHEMA_EIC):
        if m["key"] not in row:
            raise GateError(f"{rid}: an eic_position_v1 row carries `{m['key']}` (null when "
                            "it has no value)")
        val = row[m["key"]]
        if val is None:
            if not m.get("nullable"):
                raise GateError(f"{rid}: `{m['key']}` may not be null")
            continue
        if not _finite(val) or (m.get("integer") and (not isinstance(val, int) or val < 1)):
            raise GateError(f"{rid}: `{m['key']}` is not a finite {'positive integer' if m.get('integer') else 'number'}: {val!r}")
    if row["position"] > row["n_entries"]:
        raise GateError(f"{rid}: position {row['position']} is beyond n_entries "
                        f"{row['n_entries']}")
    rng = row.get("position_range")
    if rng is not None:
        if (not isinstance(rng, list) or len(rng) != 2
                or not all(isinstance(x, int) and not isinstance(x, bool) for x in rng)
                or not 1 <= rng[0] <= row["position"] <= rng[1] <= row["n_entries"]):
            raise GateError(f"{rid}: position_range {rng!r} must be [best, worst] around the "
                            "position, within 1..n_entries")
    prov = row["provenance"]
    frozen = spec["frozen"]
    want = frozen["store_manifest_hash"][alias]
    if prov.get("published_sha256") != want:
        raise GateError(f"{rid}: published table hash {prov.get('published_sha256')} does not "
                        f"match board `{bid}` view `{alias}` frozen hash {want}")
    if prov.get("board_stats_py_sha256") != frozen["regime_sha256"]:
        raise GateError(f"{rid}: board_stats.py hash {prov.get('board_stats_py_sha256')} does "
                        f"not match board `{bid}` frozen hash {frozen['regime_sha256']}")
    look = row.get("look_id")
    if not spec["views"][alias]["blind"]:
        return
    if row["kind"] == EIC_ENTRANT:
        teams = (spec.get("published_entrants") or {}).get(want) or {}
        tid = row.get("team_id")
        if str(tid) not in teams:
            raise GateError(f"{rid}: an entrant row names a team_id of the view's published table "
                            f"(sha256 {want[:12]}...); {tid!r} is not one of its "
                            f"{len(teams)} entrants")
        return
    looks = read_looks(_repo_path(spec["looks_tsv"]))
    if not look or look not in looks:
        raise GateError(f"{rid}: a blind row needs a registered look; look_id {look!r} is "
                        f"not in {spec['looks_tsv']} (plan I5, I8)")
    if looks[look].get("board") != alias:
        raise GateError(f"{rid}: look `{look}` is registered for board "
                        f"`{looks[look].get('board')}`, not `{alias}`")
    if looks[look].get("status") not in LOOK_STATUSES:
        raise GateError(f"{rid}: look `{look}` has status `{looks[look].get('status')}`; a row "
                        f"needs one of {LOOK_STATUSES}")


def gate_schema_row(row: Mapping[str, Any], spec: Mapping[str, Any], bid: str,
                    registry: Mapping[str, Any]) -> str:
    """The shape, address and frozen-hash gates of one schema row. Returns its view key."""
    for field in ("row_schema", "board", "method", "version", "date", "kind", "address",
                  "provenance"):
        if field not in row:
            raise GateError(f"schema row {row.get('method')}@{row.get('version')} is missing "
                            f"`{field}`")
    rid = f"row {row['method']}@{row['version']}"
    if row["row_schema"] != spec["row_schema"]:
        raise GateError(f"{rid} is row_schema `{row['row_schema']}`, board `{bid}` takes "
                        f"`{spec['row_schema']}`")
    if row["board"] != bid:
        raise GateError(f"{rid} says board `{row['board']}` but is gated against `{bid}`")
    if not SLUG.match(row["method"]) or not SLUG.match(row["version"]):
        raise GateError(f"{rid}: method/version must match {SLUG.pattern}")
    if not DATE.match(row["date"]):
        raise GateError(f"{rid}: date `{row['date']}` is not YYYY-MM-DD")
    if not isinstance(row["provenance"], dict):
        raise GateError(f"{rid}: no provenance, no row")
    if spec["row_schema"] == ROW_SCHEMA_ICC:
        _gate_icc_shape(row, spec, bid, registry, rid)
    else:
        _gate_eic_shape(row, spec, bid, registry, rid)
    addr = row["address"]
    for field in ("regime", "truth", "panel", "scope"):
        if field not in addr:
            raise GateError(f"{rid} address lacks `{field}`")
    if addr["regime"] != spec["regime_id"]:
        raise GateError(f"{rid} says regime `{addr['regime']}` but lives under `{bid}`")
    view = view_key(addr["truth"], addr["panel"], addr["scope"])
    views = _schema_views(spec)
    if view not in views:
        raise GateError(f"{rid} is addressed `{view}`, which `{bid}` does not offer "
                        f"({sorted(views)})")
    if spec["row_schema"] == ROW_SCHEMA_EIC and views[view] != row["view"]:
        raise GateError(f"{rid} says view `{row['view']}` but is addressed `{view}`")
    return view


def read_schema_rows(root: Path, boards: Mapping[str, Any], registry: Mapping[str, Any],
                     bid: str) -> Dict[str, List[Dict[str, Any]]]:
    spec = schema_boards(boards)[bid]
    base = root / SCHEMA_ROWS_DIR / bid
    by_view: Dict[str, List[Dict[str, Any]]] = {v: [] for v in _schema_views(spec)}
    for path in sorted(base.glob("*/*.json")) if base.exists() else []:
        row = load_json(path)
        view = gate_schema_row(row, spec, bid, registry)
        if path.parent.name != view:
            raise GateError(f"{path} is addressed `{view}` but lives under "
                            f"`{path.parent.name}` — the path is the address")
        if path.name != f"{row['method']}@{row['version']}.json":
            raise GateError(f"{path} holds {row['method']}@{row['version']}")
        by_view[view].append(row)
    return by_view


def cmd_add_schema(args: argparse.Namespace, root: Path, registry: Mapping[str, Any],
                   boards: Mapping[str, Any]) -> int:
    """`add` for a schema board: the input is a row json (`tools.t434.board_rows`); `add` stamps
    board, version, date and the address on it, gates it, and writes it under its address."""
    spec = schema_boards(boards)[args.board]
    for f in ("method", "version", "date"):
        if getattr(args, f, None) is None:
            args.parser.error(f"the following arguments are required: --{f}")
    src = load_json(Path(args.score))
    if not isinstance(src, dict):
        raise GateError(f"{args.score} is not a row json")
    if src.get("method") not in (None, args.method):
        raise GateError(f"row json says method `{src['method']}`, --method says `{args.method}`")
    row = dict(src)
    row.update(board=args.board, method=args.method, version=args.version, date=args.date)
    row.setdefault("row_schema", None)
    scope = sorted(spec["scopes"])[0]
    if spec["row_schema"] == ROW_SCHEMA_EIC:
        alias = args.view or row.get("view")
        if args.view and row.get("view") not in (None, args.view):
            raise GateError(f"row json says view `{row['view']}`, --view says `{args.view}`")
        if alias not in spec["views"]:
            raise GateError(f"view `{alias}` is not one of {sorted(spec['views'])}; pass --view")
        v = spec["views"][alias]
        row["view"] = alias
        row["address"] = {"regime": spec["regime_id"], "truth": v["truth"], "panel": v["panel"],
                          "scope": scope}
    else:
        if len(spec["truths"]) != 1 or len(spec["panels"]) != 1:
            raise GateError(f"board `{args.board}` has more than one view; not supported")
        row["address"] = {"regime": spec["regime_id"], "truth": spec["truths"][0],
                          "panel": sorted(spec["panels"])[0], "scope": scope}
    view = gate_schema_row(row, spec, args.board, registry)
    out = root / SCHEMA_ROWS_DIR / args.board / view / f"{args.method}@{args.version}.json"
    if out.exists() and not args.force:
        raise GateError(f"{out} already exists; pass --force to restamp")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(dump_json(row), encoding="utf-8")
    print(f"stamped {out.relative_to(root)}")
    return 0


def _goodness(direction: str, x: float) -> float:
    """Higher is better on the returned scale. `ge1` is a lower-bound check: min(x, 1)."""
    if direction == "higher":
        return x
    if direction == "lower":
        return -x
    if direction == "ge1":
        return min(x, 1.0)
    raise GateError(f"unknown direction `{direction}`")


def pair_floor(sd_i: Optional[float], sd_j: Optional[float]) -> float:
    """icc.p256's noise floor between two rows: 2 x the larger seed SD. A one-seed row (sd None)
    takes the other row's SD; two one-seed rows have floor 0 and tie only when equal."""
    a = sd_i if sd_i is not None else sd_j
    b = sd_j if sd_j is not None else sd_i
    if a is None or b is None:
        return 0.0
    return 2.0 * max(a, b)


def _icc_beats(m: Mapping[str, Any], cj: Mapping[str, Any], ci: Mapping[str, Any]) -> bool:
    """Does the cell `cj` beat `ci` on metric `m` by more than the pairwise floor?"""
    gap = _goodness(m["direction"], cj["mean"]) - _goodness(m["direction"], ci["mean"])
    return gap > pair_floor(ci.get("sd"), cj.get("sd"))


def metric_counts_for(m: Mapping[str, Any], row: Mapping[str, Any]) -> bool:
    """Does headline metric `m` count for this row, or is it reported only?

    A metric may carry `counts_when`, the name of a capability (PI ruling 2026-12-15). A row that
    declares that capability false has the metric reported but left out of its metric ranks, its
    composite and the `--strict` guard, for that row only. A row that declares nothing keeps
    today's behaviour, and among rows that declare the capability true the metric gates as before.
    """
    cap = m.get("counts_when")
    if not cap:
        return True
    return (row.get("capabilities") or {}).get(cap) is not False


def compile_icc_view(rows: Sequence[Mapping[str, Any]], specs: Sequence[Mapping[str, Any]],
                     ranked_here: bool, reason: str) -> Dict[str, Any]:
    """Per headline metric a rank spread under the pairwise floor; per axis the mean spread; the
    composite is the mean over axes; the displayed rank is the spread of best and worst
    achievable composite rank (`interval_rank_spreads`), as on the old boards (PRD §5.4)."""
    by_id = {f"{r['method']}@{r['version']}": r for r in rows}
    heads = [m for m in specs if m["role"] == "headline"]
    metric_ranks: Dict[str, Dict[str, Tuple[int, int]]] = {}
    for m in heads:
        have = {rid: r["metrics"][m["key"]] for rid, r in by_id.items()
                if m["key"] in r["metrics"] and metric_counts_for(m, r)}
        out: Dict[str, Tuple[int, int]] = {}
        for i, ci in have.items():
            beat_me = sum(1 for j, cj in have.items() if j != i and _icc_beats(m, cj, ci))
            i_beat = sum(1 for j, cj in have.items() if j != i and _icc_beats(m, ci, cj))
            out[i] = (1 + beat_me, len(have) - i_beat)
        metric_ranks[m["key"]] = out
    axes = sorted({m["axis"] for m in heads})
    intervals: Dict[str, Tuple[float, float]] = {}
    out_rows = []
    for rid, r in sorted(by_id.items()):
        complete = all(m["key"] in r["metrics"] for m in heads if metric_counts_for(m, r))
        subs: Dict[str, Tuple[float, float]] = {}
        for ax in axes:
            spreads = [metric_ranks[m["key"]][rid] for m in heads
                       if m["axis"] == ax and rid in metric_ranks[m["key"]]]
            if spreads:
                subs[ax] = (sum(s[0] for s in spreads) / len(spreads),
                            sum(s[1] for s in spreads) / len(spreads))
        composite = None
        if complete and axes:
            composite = (sum(subs[a][0] for a in axes) / len(axes),
                         sum(subs[a][1] for a in axes) / len(axes))
            intervals[rid] = composite
        out_rows.append({"id": rid, "method": r["method"], "version": r["version"],
                         "kind": r["kind"], "family": r.get("family") or r["method"],
                         "date": r["date"], "n_seeds": r["n_seeds"],
                         "metrics": r["metrics"], "missing_metrics": r["missing_metrics"],
                         "provenance": r["provenance"],
                         # only a row that declares a capability carries the key, so every row
                         # stamped before this mechanism compiles byte-identically
                         **({"capabilities": r["capabilities"]} if r.get("capabilities") else {}),
                         "metric_ranks": {k: list(v[rid]) for k, v in metric_ranks.items()
                                          if rid in v},
                         "axis_subscores": {a: list(s) for a, s in subs.items()},
                         "composite": list(composite) if composite else None})
    overall = interval_rank_spreads(intervals) if intervals else {}
    for row in out_rows:
        row["rank"] = list(overall[row["id"]]) if row["id"] in overall else None
        if not ranked_here:
            row.update(rank=None, composite=None, metric_ranks={}, axis_subscores={})
    out_rows.sort(key=lambda r: (r["composite"] is None, r["composite"] or [math.inf, math.inf],
                                 r["method"], r["version"]))
    return {"ranking": {"state": "ranked" if ranked_here else "unranked",
                        "reason": "" if ranked_here else reason},
            "headline_metrics": [m["key"] for m in heads], "axes": axes, "rows": out_rows}


def eic_view_measured(rows: Sequence[Mapping[str, Any]]) -> bool:
    """eic.challenge's floor on one view is measured when the view has entrant rows and every one
    of them carries `position_range` (the position's range over the published bootstraps)."""
    entrants = [r for r in rows if r["kind"] == EIC_ENTRANT]
    return bool(entrants) and all(r.get("position_range") for r in entrants)


def _eic_best(row: Mapping[str, Any]) -> int:
    rng = row.get("position_range")
    return int(rng[0]) if rng else int(row["position"])


def compile_eic_view(rows: Sequence[Mapping[str, Any]], ranked_here: bool,
                     reason: str) -> Dict[str, Any]:
    out = [dict(r, id=f"{r['method']}@{r['version']}", best_position=_eic_best(r))
           for r in rows]
    out.sort(key=lambda r: (r["best_position"], r["position"], r["method"], r["version"]))
    if not ranked_here:
        for r in out:
            r["best_position"] = None
        out.sort(key=lambda r: (r["method"], r["version"]))
    return {"ranking": {"state": "ranked" if ranked_here else "unranked",
                        "reason": "" if ranked_here else reason},
            "rows": out}


def compile_schema_board(root: Path, boards: Mapping[str, Any], registry: Mapping[str, Any],
                         bid: str) -> Dict[str, Any]:
    spec = schema_boards(boards)[bid]
    by_view = read_schema_rows(root, boards, registry, bid)
    floor = spec["noise_floor"]
    reason = floor.get("note", "the noise floor of this board is not measured yet")
    views = {}
    for view, rows in sorted(by_view.items()):
        if spec["row_schema"] == ROW_SCHEMA_ICC:
            views[view] = compile_icc_view(rows, schema_metric_specs(registry, ROW_SCHEMA_ICC),
                                           bool(floor.get("measured")), reason)
        else:
            views[view] = compile_eic_view(rows, eic_view_measured(rows), reason)
        views[view]["alias"] = _schema_views(spec)[view]
    return {"meta": spec, "row_schema": spec["row_schema"], "views": views}


def compile_schema_boards(root: Path) -> Dict[str, Any]:
    registry = load_registry(root)
    boards = load_boards(root)
    return {"schema_version": 1,
            "schema_metrics": registry.get("schema_metrics") or {},
            "boards": {bid: compile_schema_board(root, boards, registry, bid)
                       for bid in sorted(schema_boards(boards))}}


def _resolve_view(spec: Mapping[str, Any], view: Optional[str]) -> str:
    """`--view` as an alias or a view key → the view key."""
    views = _schema_views(spec)
    if view is None:
        if len(views) == 1:
            return next(iter(views))
        raise GateError(f"board `{spec['regime_id']}` has views {sorted(views.values())}; "
                        "pass --view")
    for key, alias in views.items():
        if view in (key, alias):
            return key
    raise GateError(f"view `{view}` is not one of {sorted(views.values())}")


def cmd_position(args: argparse.Namespace) -> int:
    """Plan I8, A5–A8: the best achievable rank of one method on one board view.

    Prints one integer, or `skipped` for a view whose `skip_file` exists. With --strict (the A8
    rule, icc.p256 only) line 1 is 1 only when the best achievable composite rank is 1 AND on every
    headline metric the method is not worse than the next row by more than the pairwise floor. Under
    --strict the method's other versions and its own ablations (rows whose `family` is the method)
    leave the view first, so rank and next row are against the best OTHER method; otherwise line 1 is max(best rank, 2) and the exit code is
    1. Line 2 counts the headline metrics it leads the next row on by more than the floor. A
    headline metric that carries `counts_when` is compared only when it counts for both rows of
    the pair (see `metric_counts_for`), so line 2's denominator is the metrics actually compared.
    """
    root = Path(args.root)
    registry = load_registry(root)
    boards = load_boards(root)
    sboards = schema_boards(boards)
    if args.board not in sboards:
        raise GateError(f"`position` reads the schema boards {sorted(sboards)}; `{args.board}` "
                        "is not one")
    spec = sboards[args.board]
    view = _resolve_view(spec, args.view)
    alias = _schema_views(spec)[view]
    if spec["row_schema"] == ROW_SCHEMA_EIC:
        skip = spec["views"][alias].get("skip_file")
        if skip and _repo_path(skip).exists():
            print("skipped")
            return 0
        if args.strict:
            raise GateError("--strict is the icc.p256 rule of A8; eic.challenge has none")
    compiled = compile_schema_board(root, boards, registry, args.board)["views"][view]
    if compiled["ranking"]["state"] != "ranked":
        raise GateError(f"board `{args.board}` does not rank yet: {compiled['ranking']['reason']}")
    mine = [r for r in compiled["rows"] if r["method"] == args.method]
    if not mine:
        raise GateError(f"no `{args.method}` row at `{args.board}` view `{alias}`")
    if spec["row_schema"] == ROW_SCHEMA_EIC:
        print(min(r["best_position"] for r in mine))
        return 0
    ranked = [r for r in mine if r["rank"] is not None]
    if not ranked:
        raise GateError(f"`{args.method}` has no composite at `{args.board}`: a headline metric "
                        "is missing, so the row is incomplete, not last")
    me = min(ranked, key=lambda r: (r["rank"][0], r["rank"][1], r["version"]))
    best = me["rank"][0]
    if not args.strict:
        print(best)
        return 0
    # A8: rank and guard against the best OTHER method — the method's other versions and its own
    # ablations (rows whose family is the method) are left out, then the view is recompiled.
    by_view = read_schema_rows(root, boards, registry, args.board)
    pool = [r for r in by_view[view]
            if f"{r['method']}@{r['version']}" == me["id"]
            or (r.get("family") or r["method"]) != args.method]
    compiled = compile_icc_view(pool, schema_metric_specs(registry, ROW_SCHEMA_ICC), True, "")
    me = next(r for r in compiled["rows"] if r["id"] == me["id"])
    best = me["rank"][0]
    others = [r for r in compiled["rows"] if r["id"] != me["id"] and r["composite"] is not None]
    specs = [m for m in schema_metric_specs(registry, ROW_SCHEMA_ICC) if m["role"] == "headline"]
    worse, lead, n_cmp = [], 0, len(specs)
    nxt = min(others, key=lambda r: (r["composite"][0], r["composite"][1], r["id"])) \
        if others else None
    if nxt is not None:
        # a `counts_when` metric is compared only when it counts for BOTH rows of the pair
        specs = [m for m in specs if metric_counts_for(m, me) and metric_counts_for(m, nxt)]
        n_cmp = len(specs)
        for m in specs:
            mi, mn = me["metrics"][m["key"]], nxt["metrics"][m["key"]]
            if _icc_beats(m, mn, mi):
                worse.append(m["key"])
            elif _icc_beats(m, mi, mn):
                lead += 1
    strict = best if best == 1 and not worse else max(best, 2)
    print(strict)
    print(f"leads {lead} of {n_cmp} headline metrics by more than the floor"
          + (f" over {nxt['id']}" if nxt else " (no other complete row)"))
    if worse:
        print(f"leaderboard: --strict: worse than {nxt['id']} by more than the floor on "
              f"{', '.join(worse)}", file=sys.stderr)
    return 0 if strict == 1 else 1


# ---------------------------------------------------------------- CLI ---

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="leaderboard.py", description=__doc__.splitlines()[0])
    p.add_argument("--root", default=str(DEFAULT_ROOT),
                   help="leaderboard directory (registry, boards, rows, site)")
    sub = p.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("add", help="stamp one score json (or, on a schema board, one row json) "
                                   "into one row")
    a.add_argument("score", help="candi.bench(.external)-shaped score json; on a schema board "
                                 "(icc.p256, eic.challenge) the row json of tools.t434.board_rows")
    a.add_argument("--board", required=True,
                   help=f"a regime id, or `{ANCHOR}` for a 2019-field row")
    # §1's address. No default on any of the three: an unknown field is a refused row. Required
    # on the candi_bench path (`BENCH_REQUIRED`); a schema board takes them from its own spec.
    a.add_argument("--truth",
                   help="store | challenge — must agree with the score json's "
                        "provenance.truth.source")
    a.add_argument("--panel",
                   help="V_breadth | V_matched | B_ — read from the score json's `panels` block")
    a.add_argument("--scope",
                   help="held-out | genome-wide — genome-wide reads the `genome_wide` block")
    a.add_argument("--view", default=None,
                   help="eic.challenge only: validation | moesm2 | moesm4")
    a.add_argument("--method")
    a.add_argument("--version")
    a.add_argument("--date", help="YYYY-MM-DD the scores landed")
    a.add_argument("--lineage", choices=LINEAGES)
    a.add_argument("--position-class", choices=sorted(POSITION_CLASSES))
    a.add_argument("--cell-class", choices=sorted(CELL_CLASSES))
    a.add_argument("--scoring-sha", help="git SHA of the scoring code")
    a.add_argument("--store-manifest-hash",
                   help="hash of the store manifest the run scored against")
    a.add_argument("--fir-path", default=None,
                   help="run directory on Fir; default reads FIR_PATH.txt beside the score json")
    a.add_argument("--allow-missing", action="store_true",
                   help="record absent registry metrics instead of refusing")
    a.add_argument("--force", action="store_true", help="restamp an existing row")
    a.set_defaults(func=cmd_add, parser=a)

    b = sub.add_parser("build", help="compile rows into _site/")
    b.add_argument("--out", default=str(DEFAULT_OUT))
    b.set_defaults(func=cmd_build)

    c = sub.add_parser("check", help="re-run every gate and diff a double build bit-exact")
    c.set_defaults(func=cmd_check)

    q = sub.add_parser("position", help="best achievable rank of one method on a schema board")
    q.add_argument("--board", required=True, help="icc.p256 | eic.challenge")
    q.add_argument("--view", default=None, help="eic.challenge: validation | moesm2 | moesm4")
    q.add_argument("--method", required=True)
    q.add_argument("--strict", action="store_true",
                   help="icc.p256: 1 only if also not worse than the next row by more than the "
                        "floor on any headline metric (plan A8)")
    q.set_defaults(func=cmd_position)
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
