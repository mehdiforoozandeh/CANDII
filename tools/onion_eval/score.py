"""E6 -- the onion scorer: a miniCANDI run or a training-free baseline -> `scores.json` (pinned interface D).

    python tools/onion_eval/score.py (--run <run dir> | --baseline <name>) --evalset <json> --out <dir>
        [--split val|blind] [--allow-blind] [--repeat-blind-reason "<text>"] [--no-halves]
        [--dnase-route hotspot2_density|macs2_no_control] [--device cpu] [--n-boot 200]
        [--guardrail-windows 256] [--force] [--infer-batch N] [--no-region-cache] [--addon]
    -> <out>/scores.json, <out>/suffstats.npz, <out>/SCORED (SCORED last; an existing SCORED skips
       the job unless --force). The scorer never reads or writes DONE: training's DONE in a run dir
       means trained, not scored (finding 3). A pair-only predictor (`depth_only_scaling`,
       `pseudoreplicate_floor`) on an eval set with no correction or replicate pair on the split
       writes only <out>/SKIPPED (the reason) and exits 0 (F3, DEFECTS item 4).

Metric phase of the two-phase path (SP2b, plan Amendment 10, pinned interface M):

    python tools/onion_eval/score.py --run <run dir> --evalset <json> --out <dir> --phase metrics
        --pred-store <dir> --workers N --refs-from <baselines dir> [--stage-dir <dir>]
        [--dump-signal <dir>] [--pairs-only]
    reads the model's `n`, `mu` (and `ctl_mu`) per request from a complete prediction store
    (`predict_store.py`) where the legacy path calls the model, the copy-leak block from the store's
    `guardrail.json`, and the pair reference terms (depth-only scaling, the floor) from
    `<refs-from>/{depth_only_scaling,pseudoreplicate_floor}/seed0`; the rest is the legacy code, in
    forked CPU workers. No model is built. scores.json gets `scorer_version` 2, `scorer_settings`,
    `pair_regions_n` and `refs`. Without `--phase` the legacy single-job path runs (version 1).
    Every path that loads a model turns TF32 off for matmul and cuDNN.

Cost (F3). Each tile read inside the current evalset region is a slice of one whole-region read
per (measurement, file) and of one region of DNA (`--no-region-cache` restores tile reads; the
scores are identical). `--infer-batch` sets the windows per forward pass while scoring targets.
`timing_seconds` in scores.json splits the wall time by phase.

A baseline is scored into `eval/<tables>/baselines/<name>/seed0/` so `select_rule.py table` reads it
like a run. Baselines: `marginal_nb`, `position_average`, `depth_only_scaling` (E4, the three
training-free baselines of D14) and `pseudoreplicate_floor` (the half-against-half floor of headline
4; a reference, not a D14 baseline). By definition depth-only scores a correction gap closed of
exactly 0, the floor exactly 1, and marginal NB an uncertainty term of exactly 0.

What is scored (validation split by default):
  imputation targets  per regime (`leave_one_assay_out` is the headline; `accessibility_only`,
                      D11b.2, is the second table under the key `accessibility_only`). The ChIP-seq
                      control is never an imputation target; when the model predicts the control
                      (`predict_control`), the evalset's `control_targets` are scored in a separate
                      table under `predicted_control` (finding 16)
  correction pairs    source pr1 -> target pr2 (PI ruling 6); model, depth-only scaling and the
                      floor (target pr1 -> target pr2, one fitted NB size) all predict the same pr2
  replicate pairs     the evalset's replicate-ladder pairs of the scored split, same layout
  copy-leak           the guardrail (`guardrail.copy_leak`) on validation reconstruction
                      windows, over 3 mask seeds; each mask seed draws its own random sample of
                      the reconstruction items (`guardrail_items`, F3) with its own bin masks, so
                      the spread across mask seeds includes window sampling. `copy_leak_pass` (the hard gate, D13) is true only
                      when every mask seed passes part 1 of the PI's definition: perturbing hidden
                      bins or unavailable tracks moves no output (finding 2). Part 2 of the PI's
                      definition is this scorer's rule: same-view reconstruction is scored on
                      hidden bins only, denoising and correction against an independent draw.
                      The same-view copy gain (ours) is written beside it and does not gate:
                      `same_view_copy_gain`, `same_view_copy_gain_relative` (max over mask seeds),
                      `..._relative_by_mask_seed`, `..._relative_spread` (max - min over mask
                      seeds) and `same_view_copy_gain_flag` (relative gain above the threshold on
                      any mask seed). With `guardrail.GATE_ON_COPY_GAIN` True the gain gates too,
                      and `same_view_copy_gain_spread_ok` (spread at most SPREAD_MAX_FRACTION x
                      the threshold, addendum) must hold or select_rule escalates

Blind discipline (gate G4; finding 9 and 14). `--split blind` needs `--allow-blind`, an eval set
built with `--include-blind` (pinned name `evalset_blind.json`) and `--out` ending in `/blind`
(`<runs>/<arm>/seed<k>/blind`, `eval/<tables>/baselines/<name>/seed0/blind`). Blind rows are
accepted only when `split == blind`. Every blind pass is appended to the append-only ledger
`BLIND_PASSES.tsv` beside the eval set (time, run, evalset sha256, tables sha256, git sha, out,
status, repeat reason); a second pass for the same (run, eval set) is refused unless
`--repeat-blind-reason "<text>"` is given, and the reason is recorded.

Tables check (finding 9). The eval set's `tables_sha256` must equal `minicandi.dataset.tables_sha256`
of the tables on disk, and on validation the run checkpoint's `tables_sha256` too (the blind pass
reads eic_v2, a superset of the training tables, so there the checkpoint's value is recorded as
`run_tables_sha256`, not required equal).

Pseudoreplicate halves (finding 11). A target without halves (`has_pseudoreps` not 1, or a
`store:` path) gets noise floor N = Undefined with the reason, is kept out of headline 1 and counted
(`n_targets_without_halves`). Headline 1 is Undefined unless E_sp, V_sp and N are all defined on
every included target (finding 6). `--no-halves` (the pilot on `store:` tables): no half is ever
read; `specific_variance_recovered_above_noise` is null with the reason, and headline 1 without a
noise floor is written under `specific_variance_recovered_NO_NOISE_FLOOR_pilot_only`;
`noise_floor = "none_pilot"`, which select_rule refuses. The pilot also gets the uncertainty term
over every assay with a target under `uncertainty_gap_closed_all_assays_pilot_only` (never a
selection input; F3, DEFECTS item 3).

Noise floor N in counts_log1p (TVf). Each half is rescaled to the target's depth by 1 / its real
share of the reads (the `depth_reads` attributes of pr1.h5 and pr2.h5; 0.5 each without them), and N
uses the unequal-length Spearman-Brown form of `metrics.noise_floor(shares=...)`. The error budget
still takes the halves rescaled by 2.0. Headline 1's `per_target` also carries `depth_reads` (the
target's depth: a log1p layer of layers.tsv is comparable with it only at that depth) and
`N_log1p_bias_sim` (`metrics.noise_floor_log1p_bias` at the target's mean count: the simulated bias of
N; a diagnostic, never applied).

Headline 1 per assay (F3, DEFECTS item 5). `selection.headline1_per_assay_status` (also under
headline 1's `per_assay_status`) says per assay: the targets, those with a noise floor, whether
headline 1 is defined and why not, whether the assay is in the composite's imputation term, and
the fallback used. No fallback value exists: an assay outside the scorable set (PI ruling 4) never
enters the term; a scorable assay that is undefined makes the term undefined. The definition is
written beside the term (`selection.imputation_term_definition`).

Every metric is computed by the merged library (`metrics.py`, `error_budget.py`), once per target
track over all of its bins (addendum): the scorer streams the predictor region by region and tile by
tile, assembles each target's vectors over the evalset regions (whole 2^14-bin blocks, so the Haar
transform never mixes two regions), computes that target's scalars, and keeps the vectors only
while its assay group is open (headline 1 and the error budget split shared from specific across the
targets of one assay). `suffstats.npz` keeps the sufficient statistics: the Gram matrices per Haar
scale (shared and specific parts of V, P, C, E), the PIT curves (F_bar on the 21-point grid, with bin
counts, per target and stratum), and the CRPS sums per target and pair.
Memory (SM, PI 2026-11-13): a target's vectors fill buffers of their final length (no list of tile
pieces); the position-average fits of a region live only while the group (or the pair phase) is open
and keep only the per-cell means of the cells it predicts for; a training-average control rate is
dropped once no later group reads its cell; freed heap pages go back to the OS (glibc malloc_trim)
after each target, group and pair. Every value and every float operation order is unchanged.

Space of headline 1 and 2 for selection: always `counts_log1p` (ruling 13; there is no option).
`signal_arcsinh` is computed through `signal_from_counts.signal_from_nb` (X2), imported lazily, with
the dataset, the region list and the region length; a ChIP-seq target without an observed control
uses the model's predicted control (a second forward pass with the control channel asked for at
the target's own C'). `lambda_source` per target is written under `per_target`. `--dnase-route`
selects the DNase-seq route (default `macs2_no_control`, PI ruling 19: the EIC DNase-seq truth is a
MACS2 track; `hotspot2_density` is the native DNase-seq view). The headline signal is the expectation
of the MACS2 score under the predicted NB (`signal_arcsinh`); the plug-in variant, the score of the NB
mean (PI ruling 20), is written beside it under the same keys with the suffix `_plug_in`
(`signal_arcsinh_plug_in` in headline 1 and in r_spec). Without the module the signal space is NaN
with the reason.
`--signal-pileup box_d|inbin` (E2, PI ruling 2026-11-17 "Adopt the box spread"; default `box_d`):
the pileup form of every signal route (signal, plug-in, predicted control, the dumps' native and
peak-probability arrays): `box_d` spreads the predicted mean, size and control over a centred box
of the fragment length (`signal_from_counts.box_spread`); `inbin` is the bin's own count, the rule
before the ruling. Written as `signal_pileup` in scores.json and tracks.json; select_rule and
ag2_score refuse a mix (absent reads `inbin`). Count-space values do not depend on it.
`--signal-box-dependence comonotone|independent` (E2 review; default `comonotone`): the NB size of the
spread pileup in the expectation mode (`signal_from_counts._spread`): comonotone bins (upper variance
bound, larger expected scores) or independent bins (lower bound). Written as `signal_box_dependence`
(None unless box_d; None for an external entry, whose `signal_pileup` is None too). The reach bins
at both ends of every region (`box_reach(d)`) are masked from r_spec in the signal space
(`signal_edge_bins_masked` per target; `signal_edge_bins` in tracks.json); headline 1 (Haar
levels over whole regions) cannot drop bins and keeps them (at most 2 x 8 of 16,384 bins).

Options of chunk SC (each off by default; a default scores.json is unchanged):
  --lambda-source auto|observed_control|predicted_control. `auto` is the route above.
      `observed_control` never uses the predicted control (a ChIP-seq target without an observed
      control is undefined in the signal space, with the reason). `predicted_control` keeps the
      `auto` keys and also scores every ChIP-seq target with the model's predicted control, even
      where an observed control exists, under `signal_arcsinh_predicted_control` (headline 1 and
      r_spec; the expectation mode; the training average `a` is the `auto` one); per target it
      records `lambda_source`. The option is written as `lambda_source_option`.
  score(..., signal_override=f) (chunk XE): an external entry. f(target row, regions) gives the
      entry's signal per region; it replaces the derived signal in the `signal_arcsinh` path (the
      plug-in variant is undefined), and every count-space metric is undefined with the reason
      `external entry: signal only`. No pair is scored.
  A correction pair flagged `read_disjoint: 0` by evalset.py (two sides can share reads) is never
      scored; their count is `correction_pairs_not_read_disjoint`.
  A blind eval set may be `evalset_blind.json` or `evalset_blind_<tag>.json`; the scorer reads
      `include_blind` from the eval set, not its name.

Same-view pass (CM; off by default, so a default scores.json, suffstats.npz and
pairs_per_region.npz are unchanged). `--score-same-view` (or the environment variable
ONION_SCORE_SAME_VIEW=1, which slurm/minicandi/submit_arms.sh sets from SCORE_SAME_VIEW=1 on the
predict and metrics jobs) adds one pair job per distinct target of the headline correction pairs
(rung '', never_trained 1, subset_pair 0): source = target = that view, the target's pr1 half in,
its pr2 half scored (`same_view_jobs`, pair id `same_view/<target>`; in a prediction store the
request `pair/same_view/<target>`, after the replicate pairs, so the predict and the metrics job
must both have the switch). Outputs: `<out>/same_view_per_region.npz` (per same-view job: the
model's CRPS per pair region, bins, target, assay, cell) and scores.json `correction_only_
covariate_cost_closed` (`correction_only_block`: per headline pair d, m, s, f; per pair type
(`knob`) the pooled term and the means; the macro over pair types). Never inside the composite.

Composite versions (CM): computed at report time only (select_rule.py); the scorer writes no
version key, so without the same-view switch every output is the pre-CM one.

Close-out item E5 (scorer extensions, PI 2026-11-16). With every switch off, scores.json differs from
the pre-E5 one only by these additive keys (no existing key changes value or meaning):
`pit_deviation_per_stratum` and `predicted_over_replicate_variance_robust` in each imputation table
(top level, `accessibility_only`, `predicted_control`; PIT_STRATA_DESCRIPTION, H7_ROBUST_DESCRIPTION), and `selection.composite_status` (COMPOSITE_STATUS:
`selection.composite` is composite version 1, superseded; the current one is select_rule.py
arm-summary). suffstats.npz and pairs_per_region.npz are unchanged. `drop_e5_keys` removes exactly
these keys (the tests that pin pre-E5 outputs use it).
Foreign covariates (off by default): `--foreign-covariates MODE [--foreign-seed N]` (or
ONION_FOREIGN_COVARIATES / ONION_FOREIGN_SEED, which submit_arms.sh sets from FOREIGN_COVARIATES)
give the model's forward the covariates of another experiment of the same assay (FOREIGN_DEFINITION,
FOREIGN_MODES: side in | out | both, depth keep_depth | swap_depth). The predict and the metrics job
must both have the switch: the prediction store records the mode and seed in STORE.json, and the
metric phase refuses a store of another mode (or a normal store). Outputs: scores.json
`foreign_covariates` (mode, seed, definition, per measurement the donor and the columns it changed)
and `scorer_settings.foreign_covariates`, read by select_rule.scorer_keys, so a foreign score never
compares with a normal one. `--out` must name a directory that holds 'foreign'.
Per-column modes (close-out item A12; FOREIGN_COLUMNS_DEFINITION): `<side>_keep_depth.<col>[.<col>]`
replaces only the named columns by the donor's, and `<side>_neutral.<col>[.<col>]` sets only the named
columns to their neutral value (covariates.neutral_value), with no donor. The whole-row modes above
are unchanged. A per-column mode may be on together with ONION_SCORE_INPUT_DEPTH=native (it never
touches log2 depth); the `--out` name must then hold both 'foreign' and 'native_depth'.
Native input depth at scoring (close-out mix-and-match; off by default): ONION_SCORE_INPUT_DEPTH=native
scores a run trained with `input_depth = fixed` with its inputs at their native depth (no thinning;
C states the true depth), the deployment case in which no depth cap can be imposed on the input.
Refused for a run that is not `input_depth = fixed` and for a baseline. The predict and the metrics
job must both have it (STORE.json records it; the metric phase refuses a store made without it, and
the reverse). Outputs: scores.json `input_depth_at_scoring` and `scorer_settings.input_depth_at_scoring`
(both only with the switch). `--out` must name a directory that holds 'native_depth'.

Add-on scoring (OXe, Amendment 4, PI ruling 33). `--addon` scores an add-on eval set
(`evalset.py addon`, key `addon_of`) and is required for one; it is refused on any other eval set
and on the blind split. The form is `score.sh $K $EVX <seed dir>/ox run <seed dir> --addon`: the
add-on score goes to `<seed dir>/ox/scores.json` and never over a `scores.json` of another eval set
(an output dir whose `scores.json` has another `evalset_sha256` is refused). On validation the
run's `tables_sha256` must equal `build_info.json::addon_of_tables_sha256` of the add-on tables (the
tables the add-on extends). A target flagged `evaluation_only` (a second experiment) is predicted
with its EIC track's inputs and enters only `explained_fraction_per_layer` (the experiment row needs
both members of the pair predicted) and the `per_target` blocks of headline 1 and headline 7, with
`"evaluation_only": true`; no headline block, no `selection` term and no `n_targets` count reads it,
and it stays out of the shared/specific split, the error budget and the signal space of its assay.
The copy-leak draw leaves out every reconstruction item of a flagged target. The explained
fraction also reads the isogenic and anisogenic pairs of the scored split from `pairs.tsv` (they are
the term the experiment layer subtracts; the eval set lists only the other_experiment pair ids, so
they are never pair jobs). Headline 7 in an add-on score: `per_target` gives `per_rung_reason`
(the reason of every Undefined ratio, the upper-bound rung included when it is not populated) and
the block gains `n_undefined_upper_bound` (EIC targets whose upper bound is Undefined). Without
`--addon` every output is unchanged.

Per-metric aggregation. Each metric is {"macro", "per_assay", "ci", "non_scorable_per_assay",
"missing_scorable", "reason"}: per assay over that assay's targets (headline 1 and 4 as ratios of
means, the others as means), macro = mean over the scorable assays (evalset `scorable`), undefined
when any scorable assay is undefined, and in the leave-one-assay-out headline and the correction
metrics also when a scorable assay has no target (finding 10). `ci` is a 95% cluster bootstrap over
cells (targets resampled with their cell; the per-target components are held fixed, so headline 1's
shared estimate is not refitted per draw).

Selection denominators (finding 4). `selection.denominators` holds the marginal-NB PIT deviation
(uncertainty) and, per correction-scorable assay, (depth-only CRPS - floor CRPS) / depth-only CRPS,
with its minimum; select_rule escalates a term whose denominator is under its tolerance. The goal
terms and `composite` here are raw; select_rule clips each term to [0, 1] inside the composite (PI
ruling 18) and keeps the raw terms for the per-goal veto.

Baseline fitting (agent decisions, logged): marginal NB per assay and the NB size of depth-only
scaling and of the floor are fitted on the evalset's `fit_regions` (never a scored bin); the
position average's leave-one-cell-out table and its NB size are fitted per (assay, region) on the
training cells' base views of that region (the table must cover the scored bins and the genome-wide
table does not fit in memory), so its NB size is one per assay per region. The position average is
also the training average `a` of r_spec.

Training-average control (chunk F4, foreman call logged in the notepad): in the signal space, the
position average of a ChIP-seq target with no observed control takes its MACS2 lambda from the
average of the training controls, i.e. the position average of the `chipseq-control` track,
fitted like every position average (the training-track base views, `train_base`, so a model trained
on train+val uses its validation controls too; never a blind control), leave-one-cell-out, scaled
to the target's own C' depth. Such a record carries `lambda_source_training_average =
training_average_control` (and, under `per_target`, the same key); when the position average is the
main predictor its `lambda_source` is `training_average_control`. Targets with an observed control,
and ATAC-seq and DNase-seq targets, are unchanged.

Defective rows (crux t403). `jobs()` leaves out every job that reads a file listed in
`tools/onion_eval/defective_rows.tsv` (`defective.py`; a row is listed when its id and the sha256
that the eval set's tables record for it are listed, so a rebuilt row is scored): an imputation or control target whose
target or an input is listed, a correction or replicate pair with a listed member. When the list
touches the jobs, scores.json gets `dropped_defective` (the list path and sha256, the count dropped
per kind, the scorable assays left with no job); otherwise it is unchanged. A finished output
(SCORED or pairs_only.json) whose recorded list hash differs from the one this scoring would record
is refused (exit 2), not skipped; --force rescores it. The prediction store's requests keep every
job, so a store stays valid when the list changes.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
import sys
import time
import zlib
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import torch

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from onion_eval import defective as DF  # noqa: E402
from onion_eval import metrics as Mx  # noqa: E402

#: FL: estimate kinds in scores.json (the side table's `estimate_kind`, signal_provenance renamed)
FRAGLEN_KIND_NAMES = {"signal_provenance": "provenance"}
FRAGLEN_KINDS = ("provenance", "replicate_mean", "xcor")
SPACE = "counts_log1p"                               # ruling 13: the selection space, fixed
SCORER_VERSION = 1                                   # SF0: the legacy single-job path
SCORER_VERSION_TWO_PHASE = 2                         # SP2b: the metric phase of the two-phase path
#: SP2b: the reference directories of `--refs-from` (pinned interface M)
REFS_FROM_DIRS = {"depth_only_scaling": "depth_only_scaling/seed0",
                  "pseudoreplicate_floor": "pseudoreplicate_floor/seed0"}
REFS = ("marginal_nb", "position_average", "depth_only_scaling", "pseudoreplicate_floor")
TRAINING_FREE = ("marginal_nb", "position_average", "depth_only_scaling")
WEIGHTS = {"imputation": 0.5, "correction": 0.25, "uncertainty": 0.25}
REGIMES = ("leave_one_assay_out", "accessibility_only")
REPLICATE_RUNGS = ("pseudoreplicate", "sequencing", "technical", "isogenic", "anisogenic",
                   "other_experiment", "other_cell_type")
#: headline 7 upper bound (PI ruling 31): the rung whose pair shares only what the model knows. An
#: imputed target: another experiment of the same cell type. A reconstructed target (its own reads at
#: other bins are an input) and a covariate-corrected target (source pr1 -> target pr2 of one track) share
#: every layer down to the sampling term with their input, so their upper-bound rung is the
#: pseudoreplicate rung itself: both bounds meet and a calibrated model scores 1 there. score.py scores
#: headline 7 on imputed targets only.
H7_UPPER_RUNG = {"imputation": "other_experiment", "reconstruction": "pseudoreplicate",
                 "correction": "pseudoreplicate"}
#: explained fraction per layer (PI ruling 32): rungs whose members are predicted (outer) and rungs within one
#: experiment whose prediction difference is 0 for an imputed target (zero)
EXPLAINED_OUTER = ("other_experiment", "other_cell_type")
EXPLAINED_ZERO = ("isogenic", "anisogenic")
EXPLAINED_RUNGS = EXPLAINED_OUTER + EXPLAINED_ZERO
H7_DESCRIPTION = ("lower-bound check: mean predicted NB variance over the pair value of the target's own "
                  "pseudoreplicate halves (the sampling term); a calibrated model scores >= 1 here. "
                  "per_rung gives the ratio at every populated rung; pass = ratio >= 1 at "
                  "pseudoreplicate and <= 1 at upper_bound_rung (PI ruling 31). PIT stays the "
                  "selection metric.")
POOLED = "__pooled__"
#: CM: the same-view pass (module docstring); off unless --score-same-view or the env variable is 1
SAME_VIEW_ENV = "ONION_SCORE_SAME_VIEW"
SAME_VIEW_PREFIX = "same_view/"
CORRECTION_ONLY_KEY = "correction_only_covariate_cost_closed"
CORRECTION_ONLY_DEFINITION = (
    "per headline correction pair (rung '', never trained, not a subset pair): d = CRPS of "
    "depth-only scaling (source pr1 -> target pr2), m = the model's CRPS on the pair (cross-view), "
    "s = the model's CRPS on the same-view pair of the target (target pr1 -> target pr2, the "
    "target's covariates on both sides), f = the half-read floor (target pr1 as the mean). Per pair "
    "type (the pair's knob label), pooled as means over its pairs: term = 1 - (mean m - mean s) / "
    "(mean d - mean f), i.e. the share of a raw copy's covariate cost (d - f) that the model closes, "
    "its excess over its own same-view score (m - s) counting against it. 1 when m = s, 0 when the "
    "model is depth-only scaling (m = d, s = f). A pair type whose relative denominator "
    "(mean d - mean f) / mean d is below select_rule.CORRECTION_DENOM_REL_TOL is left out of the "
    "macro and named (`pair_types_excluded`). Value = the unweighted mean over the other pair types "
    "(all assays); undefined when one of them is undefined or none is left. Reported beside the "
    "composite, never inside it (PI ruling 2026-11-16, review item 9)")
#: E5: foreign covariates at scoring (module docstring); off unless --foreign-covariates or the env
FOREIGN_ENV = "ONION_FOREIGN_COVARIATES"
FOREIGN_SEED_ENV = "ONION_FOREIGN_SEED"
FOREIGN_SIDES = {"in": ("in",), "out": ("out",), "both": ("in", "out")}
FOREIGN_DEPTHS = ("keep_depth", "swap_depth")
FOREIGN_MODES = tuple(f"{s}_{d}" for s in FOREIGN_SIDES for d in FOREIGN_DEPTHS)
#: E5: a foreign-covariate scoring writes only into a directory whose name holds this text
FOREIGN_DIR_TAG = "foreign"
FOREIGN_KEY = "foreign_covariates"
FOREIGN_DEFINITION = (
    "E5 control for covariate use at scoring, with no new training. Each measurement that a model "
    "window reads (an input on side C, a target on side C') gets a donor: another experiment of the "
    "same assay, i.e. the base view of a measurement of the same assay in another cell (in_eic train "
    "or val), drawn once per measurement with numpy default_rng(SeedSequence([seed, crc32(id)])) from "
    "the candidates sorted by measurement id. Side `in` replaces the C rows of the inputs, side `out` "
    "the C' rows of the targets, `both` both. Depth: `keep_depth` keeps column 0 (log2 depth) true, so "
    "the count transform and the NB depth offset are unchanged and only the other covariates are "
    "foreign; `swap_depth` also takes the donor's depth (at the same half-read scale), so the depth "
    "offset moves with it. Only the model's forward reads the foreign rows: the reference predictors, "
    "the truth, the pair depth ratio (headline 5) and the copy-leak guardrail keep the true covariates. "
    "The two-step base leg (c_base) is not changed. A measurement whose assay has no base view in "
    "another cell has no donor and keeps its true rows; such assays are listed per side under "
    "`assays_without_donor` (and those whose donor changed no column under "
    "`assays_with_no_column_changed`) and stay in every table and macro, so a foreign macro covers "
    "the same assays as the normal one in every mode. Scores of this mode are never comparable with "
    "normal scores (select_rule.scorer_keys key `foreign_covariates`).")
#: A12: per-column modes `<side>_keep_depth.<col>...` (donor values) and `<side>_neutral.<col>...`
FOREIGN_COLUMN_KINDS = ("keep_depth", "neutral")
FOREIGN_COLUMNS_DEFINITION = (
    "A12 per-column screening at scoring. Mode `<side>_keep_depth.<col>[.<col>...]`: as the whole-row "
    "mode `<side>_keep_depth`, with the same donor draw, but only the named covariate columns take the "
    "donor's value; every other column, depth included, stays true. Mode `<side>_neutral.<col>[...]`: "
    "no donor; the named columns of every available row on that side take their neutral value (the "
    "fixed centre of a numeric or flag column, id 0 = unknown of a categorical column; "
    "minicandi.covariates.neutral_value). log2_depth is never a per-column target (it is also the "
    "count transform's and the NB offset's depth); QC columns exist on side `in` only, and only for a "
    "run with qc_on_input. A neutral id 0 may be a row that training never updated (a field filled in "
    "every training row): read neutral screens with that caveat; the foreign donor value is always a "
    "real value of the same assay.")
FOREIGN_TRUTH_NOTE = ("scored against the true target's counts: the truth, the reference predictors and "
                      "the noise floor never read foreign covariates; only the model's forward does")
#: mix-and-match: native input depth at scoring of a run trained with input_depth = fixed
INPUT_DEPTH_ENV = "ONION_SCORE_INPUT_DEPTH"
INPUT_DEPTH_KEY = "input_depth_at_scoring"
INPUT_DEPTH_MODES = ("native",)
#: a native-depth scoring writes only into a directory whose name holds this text
INPUT_DEPTH_DIR_TAG = "native_depth"
#: E5: headline 7 robust aggregates (beside the existing mean of per-target ratios, unchanged)
H7_ROBUST_KEY = "predicted_over_replicate_variance_robust"
H7_ROBUST_DESCRIPTION = (
    "E5: robust aggregates of headline 7 at the pseudoreplicate rung, beside the existing key "
    "predicted_over_replicate_variance (the mean of per-target ratios, unchanged). median_of_targets: "
    "per assay, the median of the per-target ratios. ratio_of_means: per assay, the sum over its "
    "targets of the mean predicted NB variance over the sum of the mean replicate variance (each "
    "target's two means as metrics.variance_ratio pools them; with equal bins per target this is the "
    "ratio of the means over all the assay's bins). Both: macro = mean over the scorable assays; "
    "undefined for an assay when a target's ratio is undefined.")
#: E5: PIT deviation in every region stratum (the existing key keeps only the worst stratum)
PIT_STRATA_KEY = "pit_deviation_per_stratum"
PIT_STRATA_DESCRIPTION = (
    "E5: PIT deviation per region stratum of the eval set (strata.py masks), one metric block per "
    "stratum, pooled over the assay's targets as pit_deviation_pooled is; pit_deviation_worst_stratum "
    "is the per-assay maximum over these strata. The same values follow at report time from "
    "suffstats.npz pit/<regime>/<target>/<stratum> (report_extras.py strata).")
#: E5: the label of the superseded composite in `selection` (the value is unchanged)
COMPOSITE_STATUS = (
    "superseded: selection.composite is composite version 1 (correction term = the half-read gap "
    "closed, selection.correction_gap_closed). The current composite (version 3) is computed at report "
    "time: select_rule.py arm-summary --runs <runs root> --sub <score sub-directory>.")
#: E5: the keys that the E5 scorer adds to every scores.json with its switches off: per imputation
#: table (top level, `accessibility_only`, `predicted_control` when it is a table) and in `selection`
E5_TABLE_KEYS = (PIT_STRATA_KEY, H7_ROBUST_KEY)
E5_SELECTION_KEYS = ("composite_status",)


def drop_e5_keys(scores: dict) -> dict:
    """E5: a copy of a scores.json dict without the E5 additive keys (E5_TABLE_KEYS in each
    imputation table, E5_SELECTION_KEYS in `selection`), for checks against outputs pinned before
    E5. Every other key and value is the pre-E5 one (module docstring)."""
    out = {k: v for k, v in scores.items() if k not in E5_TABLE_KEYS}
    for t in ("accessibility_only", "predicted_control"):
        if isinstance(out.get(t), dict):
            out[t] = {k: v for k, v in out[t].items() if k not in E5_TABLE_KEYS}
    if isinstance(out.get("selection"), dict):
        out["selection"] = {k: v for k, v in out["selection"].items()
                            if k not in E5_SELECTION_KEYS}
    return out


#: OXe: why an evaluation-only target (a second experiment) has no assay-level value
FLAGGED_REASON = ("evaluation-only target (a second experiment, PI ruling 33): outside the "
                  "shared/specific split, the error budget and every headline block")
BUDGET_KEYS = ("level", "shared", "specific", "explained", "unexplained", "noise", "added")
CONTROL = "chipseq-control"
NOISE_FLOOR_HALVES = "pseudoreplicate_halves"
NOISE_FLOOR_NONE = "none_pilot"
PILOT_H1_KEY = "specific_variance_recovered_NO_NOISE_FLOOR_pilot_only"
PILOT_UNC_KEY = "uncertainty_gap_closed_all_assays_pilot_only"
#: the composite's imputation term (D13, plan E6, PI ruling 4), written beside it in scores.json
IMPUTATION_TERM_DEFINITION = (
    "macro mean, over the eval set's imputation-scorable assays (>= 3 validation tracks with "
    "pseudoreplicate halves from >= 3 cells, evalset.py), of headline 1 per assay in counts_log1p "
    "(leave-one-assay-out, validation). It is undefined when any scorable assay is undefined or has "
    "no target. A non-scorable assay never enters it, so it needs no fallback; its headline 1 is "
    "reported apart, per assay, with its floor status. No floor and no value is ever invented.")
#: same-view copy gain: its relative spread across mask seeds must be at most this fraction of
#: the threshold ("well under", addendum), else `same_view_copy_gain_spread_ok` is false; it
#: matters only when guardrail.GATE_ON_COPY_GAIN is True
SPREAD_MAX_FRACTION = 0.5
BLIND_LEDGER = "BLIND_PASSES.tsv"
LEDGER_COLUMNS = ("time", "run", "evalset_sha256", "tables_sha256", "git_sha", "out", "status",
                  "repeat_reason")
SCORED = "SCORED"
#: a pair-only predictor with no pair to score writes this (the reason) instead of NaN rows
SKIPPED = "SKIPPED"
PAIR_ONLY = ("depth_only_scaling", "pseudoreplicate_floor")
#: NB -> signal modes (PI ruling 20): record-key prefix of each; the headline is `expectation`
SIGNAL_PREFIX = {"expectation": "sig_", "plug_in": "sig_pi_"}
#: suffix of the signal-space keys that hold the plug-in variant
PLUG_IN = "_plug_in"
#: --lambda-source (SC): `auto` is the behavior before SC and the default
LAMBDA_SOURCE_OPTIONS = ("auto", "observed_control", "predicted_control")
#: record prefix and key suffix of the `predicted_control` signal route (every ChIP target)
PC_PREFIX = "sig_pc_"
PREDICTED_CONTROL = "_predicted_control"
#: lambda source of the position average on a ChIP target with no observed control (F4)
TRAINING_AVERAGE_CONTROL = "training_average_control"
#: an external entry (chunk XE): the main predictor gives a signal only, through signal_override
EXTERNAL = "external"
EXTERNAL_REASON = "external entry: signal only"
EXTERNAL_PLUG_IN_REASON = ("external entry: signal only (no NB prediction, so no plug-in "
                           "variant)")


class ScoreRefused(Exception):
    """The scorer may not run on these inputs (blind discipline, tables mismatch, layout)."""


# ------------------------------------------------------------------------------------------ helpers

def _nan_if_none(x) -> float:
    """SP2b: a suffstats entry: the value, NaN only when it is undefined (a CRPS of exactly 0.0 is
    a value; `_j(x) or np.nan` turned it into NaN)."""
    v = _j(x)
    return np.nan if v is None else v


def _undef(x) -> bool:
    return x is None or not np.isfinite(float(x))


def _j(x):
    """JSON value: finite float, or None for an undefined one."""
    if x is None:
        return None
    x = float(x)
    return x if math.isfinite(x) else None


def _why(x) -> str:
    return getattr(x, "reason", "") if x is not None else "missing"


def composite(imp, cor, unc):
    """D13: 0.5 imputation + 0.25 correction + 0.25 uncertainty; Undefined if a term is."""
    terms = {"imputation": imp, "correction": cor, "uncertainty": unc}
    bad = [k for k, v in terms.items() if _undef(v)]
    if bad:
        return Mx.Undefined("undefined goal term: " + ", ".join(bad))
    return float(sum(WEIGHTS[k] * float(v) for k, v in terms.items()))


def _macro(per: dict):
    if not per:
        return Mx.Undefined("no scorable assay with a target")
    bad = [a for a, v in per.items() if _undef(v)]
    if bad:
        return Mx.Undefined("undefined for " + ", ".join(f"{a} ({_why(per[a])})" for a in bad))
    return float(np.mean([float(v) for v in per.values()]))


def _boot(records, agg, n_boot, seed):
    cells = sorted({r["cell"] for r in records})
    if len(cells) < 2 or n_boot <= 0:
        return [None, None]
    by = defaultdict(list)
    for r in records:
        by[r["cell"]].append(r)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        pick = rng.choice(len(cells), len(cells), replace=True)
        v = agg([r for i in pick for r in by[cells[i]]])
        if not _undef(v):
            vals.append(float(v))
    if len(vals) < max(10, n_boot // 2):
        return [None, None]
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


def metric(records, fn, scorable, n_boot=200, seed=0, undefined_reason=None,
           require_all=False) -> dict:
    """{"macro", "per_assay", "ci", "non_scorable_per_assay", "missing_scorable", "n", "reason"}
    from per-target records. `require_all`: the macro is Undefined when a scorable assay has no
    record (finding 10); `missing_scorable` lists such assays in every case."""
    if undefined_reason:
        return {"macro": None, "per_assay": {}, "ci": [None, None], "non_scorable_per_assay": {},
                "missing_scorable": [], "n": 0, "reason": undefined_reason}
    scorable = set(scorable)

    def per_assay(recs):
        by = defaultdict(list)
        for r in recs:
            by[r["assay"]].append(r)
        return {a: fn(rs) for a, rs in sorted(by.items())}

    def agg(recs):
        return _macro({a: v for a, v in per_assay(recs).items() if a in scorable})

    per = per_assay(records)
    sc = {a: v for a, v in per.items() if a in scorable}
    missing = sorted(scorable - set(per))
    macro = _macro(sc)
    if require_all and missing and not _undef(macro):
        macro = Mx.Undefined("scorable assay with no target in this split and regime: "
                             + ", ".join(missing))
    return {"macro": _j(macro), "per_assay": {a: _j(v) for a, v in sc.items()},
            "ci": _boot(records, agg, n_boot, seed) if not _undef(macro) else [None, None],
            "non_scorable_per_assay": {a: _j(v) for a, v in per.items() if a not in scorable},
            "per_assay_reason": {a: _why(v) for a, v in per.items() if _undef(v)},
            "missing_scorable": missing,
            "n": len(records), "reason": _why(macro) if _undef(macro) else ""}


def _mean_of(key):
    def fn(rs):
        v = [r[key] for r in rs if not _undef(r[key])]
        if len(v) < len(rs):
            bad = [r for r in rs if _undef(r[key])]
            return Mx.Undefined(f"{len(bad)} of {len(rs)} targets undefined: {_why(bad[0][key])}")
        return float(np.mean(v))
    return fn


def _median_of(key):
    """E5: the median of a per-target value over one assay's records; undefined as `_mean_of`."""
    def fn(rs):
        v = [r[key] for r in rs if not _undef(r[key])]
        if len(v) < len(rs):
            bad = [r for r in rs if _undef(r[key])]
            return Mx.Undefined(f"{len(bad)} of {len(rs)} targets undefined: {_why(bad[0][key])}")
        return float(np.median(v))
    return fn


def _ratio_of_means(rs):
    """E5: headline 7 at the pseudoreplicate rung as a ratio of means over one assay's targets:
    sum of the targets' mean predicted variances over the sum of their mean replicate variances."""
    bad = [r for r in rs if r.get("variance_ratio_means") is None]
    if bad:
        return Mx.Undefined(f"{len(bad)} of {len(rs)} targets undefined: "
                            f"{_why(bad[0].get('variance_ratio'))}")
    pv = float(sum(r["variance_ratio_means"][0] for r in rs))
    rv = float(sum(r["variance_ratio_means"][1] for r in rs))
    return pv / rv if rv > 0 else Mx.Undefined("replicate variance is zero")


def recovered_fn(prefix: str = "", no_floor: bool = False):
    """Headline 1 of one assay's records (findings 6 and 11). Targets without pseudoreplicate halves
    are left out; every included target needs E_sp, V_sp and N defined, else Undefined with the
    reasons. `no_floor`: the pilot form, N = 0 for every target."""
    kE, kV, kN = f"{prefix}E_sp", f"{prefix}V_sp", f"{prefix}N"

    def fn(rs):
        inc = rs if no_floor else [r for r in rs if r.get("has_halves", True)]
        if not inc:
            return Mx.Undefined(f"no target with pseudoreplicate halves ({len(rs)} without)")
        keys = (kE, kV) if no_floor else (kE, kV, kN)
        bad = sorted({f"{k}: {_why(r[k])}" for r in inc for k in keys if _undef(r[k])})
        if bad:
            return Mx.Undefined("; ".join(bad))
        N = [0.0] * len(inc) if no_floor else [r[kN] for r in inc]
        return Mx.specific_variance_recovered([r[kE] for r in inc], [r[kV] for r in inc], N)
    return fn


def pit_curve(n, mu, y):
    from candi.bench.distributional import p_from_mu
    from candi.metrics import PIT_GRID, calibration_pit_curve
    _, fbar = calibration_pit_curve(n, p_from_mu(n, mu), y, PIT_GRID)
    return np.asarray(fbar, np.float64)


def pooled_pit_deviation(curves):
    """Mean |F_bar(u) - u| of the bin-weighted mean of several F_bar curves [(fbar, count)].
    Exactly `metrics.pit_deviation(...)["pooled"]` on the concatenated bins (F_bar is a bin mean)."""
    from candi.metrics import PIT_GRID
    curves = [(f, c) for f, c in curves if c > 0]
    if not curves:
        return Mx.Undefined("no bins")
    w = np.array([c for _, c in curves], np.float64)
    f = np.stack([f for f, _ in curves]) * w[:, None]
    return float(np.mean(np.abs(f.sum(0) / w.sum() - np.asarray(PIT_GRID))))


def sha256_file(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git_sha() -> str:
    try:
        return subprocess.run(["git", "-C", str(_TOOLS), "rev-parse", "HEAD"], capture_output=True,
                              text=True, timeout=10).stdout.strip() or "unknown"
    except Exception:  # pragma: no cover - no git on the node
        return "unknown"


def _half_shares(row: dict) -> tuple:
    """(f1, f2): the real shares of the target's reads in pr1.h5 and pr2.h5 (their `depth_reads`
    attributes, via `layers.half_depths`); (0.5, 0.5) when the attributes are missing."""
    from onion_eval.layers import half_depths
    h = half_depths(row)
    if h is None:
        return (0.5, 0.5)
    d1, d2 = h[0][1], h[1][1]
    return (d1 / (d1 + d2), d2 / (d1 + d2))


def has_halves(row: dict) -> bool:
    """The row's pseudoreplicate halves exist on disk (a `store:` path never has them)."""
    return (str(row.get("has_pseudoreps", "")).strip() in ("1", "true", "True")
            and str(row.get("counts_path", "")).startswith("h5:"))


#: how the copy-leak diagnostic draws its windows per mask seed (F3, DEFECTS item 9)
GUARD_DRAW = ("per mask seed s: a seeded random sample (rng [s, 9]) of the validation "
              "reconstruction items, bin masks from rng [s, item, 3]")


def guardrail_items(ds, n: int, seed: int, exclude=()) -> tuple[list, int]:
    """(`n` validation reconstruction items drawn at random with mask seed `seed`, in item order;
    the pool size). The old draw took the first `n` items for every seed:
    the same windows of one target, with only the bin masks changing, so its spread across mask
    seeds (0.003-0.013 in the pilot) missed the window-sampling noise (0.045-0.12 across train-split
    seeds). Masks come from the dataset seed, so every seed also gets independent masks."""
    pool = [it for it in ds.evalset_items() if it["task"] == "reconstruction"]
    if exclude:              # OXe: never a second experiment in the copy-leak draw
        ex = set(exclude)
        pool = [it for it in pool if not (set(it["targets"]) | set(it["inputs"])) & ex]
    k = min(int(n), len(pool))
    pick = np.sort(np.random.default_rng([int(seed), 9]).choice(len(pool), k, replace=False))
    return [pool[i] for i in pick], len(pool)


def _signal_module():
    try:
        from onion_eval import signal_from_counts as S  # noqa: F401  (X2, lazy)
    except ImportError as e:
        return None, f"tools/onion_eval/signal_from_counts.py (X2) not importable: {e}"
    if not hasattr(S, "signal_from_nb"):
        return None, "signal_from_counts has no signal_from_nb(n, mu, row, *, ds, regions, rb)"
    return S, ""


# ------------------------------------------------------------------------------------------ predictors

#: SP2b: set once a model forward has run in this process (forked workers would hang after it)
_MODEL_RAN = False


class ModelPredictor:
    def __init__(self, model, device="cpu"):
        self.model, self.device = model.to(device).eval(), device

    def __call__(self, batch):
        global _MODEL_RAN
        _MODEL_RAN = True
        b = {k: (v.to(self.device) if torch.is_tensor(v) else v) for k, v in batch.items()}
        with torch.no_grad():
            o = self.model(b)
        return {k: o[k].detach().cpu().double().numpy() for k in ("n", "mu")}


class _StorePredictor:
    """SP2b: the model's place in the metric phase. Not None (so the jobs and the requests are the
    model's), but never called: every prediction is read from the prediction store."""

    def __call__(self, batch):
        raise RuntimeError("the metric phase reads predictions from the store; no model forward")


#: SP2b: marks the main predictor whose arrays come from the prediction store (in `_job_arrays`)
_FROM_STORE = object()


def tf32_off() -> None:
    """Foreman decision (Amendment 10): TF32 off for matmul and cuDNN wherever a model is scored."""
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False


class _VectorBuffer:
    """One vector filled piece by piece into a buffer of its final length (SM): the same values as
    `np.concatenate(pieces)` (dtype promoted as concatenate would), without holding the pieces and
    their concatenation at once."""

    def __init__(self, size: int):
        self.size, self.buf, self.n = int(size), None, 0

    def append(self, piece) -> None:
        a = np.asarray(piece).reshape(-1)
        if self.buf is None:
            self.buf = np.empty(max(self.size, a.size), dtype=a.dtype)
        elif a.dtype != self.buf.dtype:
            self.buf = self.buf.astype(np.result_type(self.buf, a))
        if self.n + a.size > self.buf.size:          # more bins than expected: grow
            grown = np.empty(self.n + a.size, self.buf.dtype)
            grown[:self.n] = self.buf[:self.n]
            self.buf = grown
        self.buf[self.n:self.n + a.size] = a
        self.n += a.size

    def array(self) -> np.ndarray:
        return self.buf if self.n == self.buf.size else self.buf[:self.n].copy()


class _Vectors:
    """`defaultdict(list)` of `_job_arrays`, each key a `_VectorBuffer` of `size` bins; `scalar`
    stores a non-vector value (log2r). `result()` keeps the keys' first-use order."""

    def __init__(self, size: int):
        self.size, self.d = int(size), {}

    def __getitem__(self, k):
        if k not in self.d:
            self.d[k] = _VectorBuffer(self.size)
        return self.d[k]

    def __contains__(self, k) -> bool:
        return k in self.d

    def scalar(self, k, v) -> None:
        self.d[k] = v

    def result(self) -> dict:
        return {k: (v.array() if isinstance(v, _VectorBuffer) else v) for k, v in self.d.items()}


def _trim_heap() -> None:
    """SM: hand freed heap pages back to the OS (glibc `malloc_trim`); a no-op elsewhere. The
    scorer frees vectors of many sizes in turn, and glibc keeps that memory mapped otherwise."""
    global _LIBC
    if _LIBC is None:
        try:
            import ctypes
            _LIBC = ctypes.CDLL("libc.so.6") if sys.platform.startswith("linux") else False
            if _LIBC and not hasattr(_LIBC, "malloc_trim"):
                _LIBC = False
        except OSError:
            _LIBC = False
    if _LIBC:
        _LIBC.malloc_trim(0)


_LIBC = None


def _np_out(o):
    return {k: (o[k].detach().cpu().double().numpy() if torch.is_tensor(o[k])
                else np.asarray(o[k], np.float64)) for k in ("n", "mu")}


# ------------------------------------------------------------------------------------------ scorer

def _drop_cache(path) -> None:
    """Ask the kernel to drop a file's cached pages (posix_fadvise DONTNEED; no-op elsewhere)."""
    if not hasattr(os, "posix_fadvise"):
        return
    try:
        fd = os.open(path, os.O_RDONLY)
        try:
            os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
        finally:
            os.close(fd)
    except OSError:
        pass


def _pair_key(job) -> str:
    """The key of a pair job in suffstats.npz (`pair/<key>`) and in pairs_per_region.npz."""
    return job.get("pair_id") or job["source"] + ">" + job["target"]


#: crux t403: scores.json key of the jobs dropped because they read a row of `defective_rows.tsv`
DEFECTIVE_KEY = "dropped_defective"


def _job_rows(j) -> list:
    return [j["target"]] + list(j.get("inputs", [])) + ([j["source"]] if "source" in j else [])


def evalset_touches_defective(ev: dict, ids: set, split: str) -> bool:
    """crux t403: whether an imputation or control target (target or input) or a correction pair
    of the split reads a listed row. Reads the eval set json only (no tables), so the skip check
    of `main` can use it. Replicate pairs are resolved from pairs.tsv and are not looked at."""
    if not ids:
        return False
    items = ev.get("imputation_targets", []) + ev.get("control_targets", []) + \
        ev.get("correction_pairs", [])
    return any(j.get("split") == split and ids.intersection(_job_rows(j)) for j in items)


def defective_drop_mismatch(out: Path, evalset, split: str, pairs_only: bool) -> str:
    """crux t403: why a finished output of `out` was made under another defective-rows list than
    this scoring would use, or ''. The recorded state is scores.json (pairs_only.json)
    `dropped_defective.sha256`, absent when that scoring dropped nothing; this scoring would record
    the list's sha256 when the list touches the eval set, else nothing."""
    f = Path(out) / ("pairs_only.json" if pairs_only else "scores.json")
    if not f.is_file():
        return ""
    old = (json.loads(f.read_text(encoding="utf-8")).get(DEFECTIVE_KEY) or {}).get("sha256")
    rows = DF.load()
    ev = json.loads(Path(evalset).read_text(encoding="utf-8"))
    ids = set()
    if rows:
        from onion_eval.evalset import tables_dir_of
        tdir = tables_dir_of(ev, evalset)
        if (tdir / "measurements.tsv").is_file():
            ids = DF.defective_ids(rows, DF.table_hashes(tdir))
    new = DF.sha256() if evalset_touches_defective(ev, ids, split) else None
    if old == new:
        return ""
    return (f"{f} was scored with defective-rows list sha256 {str(old)[:12]}, this scoring would "
            f"use {str(new)[:12]} ({DF.PATH}); rescore with --force")


DEVIANCE_ENV = "ONION_SCORE_DEVIANCE"


def deviance_from_env() -> bool:
    """t371: the deviance switch from the environment (ONION_SCORE_DEVIANCE=1)."""
    return os.environ.get(DEVIANCE_ENV, "").strip() == "1"


def _dev_recs(rs):
    """t371: the deviance terms of records, or an Undefined naming the first missing one."""
    bad = [r for r in rs if r.get("dev") is None]
    if bad:
        return Mx.Undefined(f"{len(bad)} of {len(rs)} records have no deviance terms")
    return [r["dev"] for r in rs]


def _dev_fn(agg):
    def fn(rs):
        d = _dev_recs(rs)
        if isinstance(d, Mx.Undefined):
            return d
        v = agg(d)
        return Mx.Undefined("not defined (denominator not positive)") if not np.isfinite(v) else float(v)
    return fn


def deviance_block(imp_recs, cor_recs, sc_imp, sc_cor, n_boot, seed) -> dict:
    """t371: the deviance-based metrics (tools/onion_eval/deviance.py), beside the headline set.
    Every value is a ratio of target means of deviances normalized by the track's own-mean deviance
    D0, per assay, then a macro over assays (`metric`)."""
    from onion_eval import deviance as DV
    nm = lambda k: (lambda d: float(np.mean([x[k] / x["D0"] for x in d])))
    head = [r for r in cor_recs if r.get("never_trained") == 1 and r.get("subset_pair") == 0]
    m = lambda recs, f, sc: metric(recs, _dev_fn(f), sc, n_boot, seed)
    return {
        "definition": DV.__doc__.split("\n\n")[0],
        "dev_imputation_skill": m(imp_recs, lambda d: DV.gap(d, "D_ref"), sc_imp),
        "dev_imputation_r2": m(imp_recs, lambda d: 1.0 - nm("D_model")(d), sc_imp),
        "dev_imputation_model": m(imp_recs, nm("D_model"), sc_imp),
        "dev_imputation_position_average": m(imp_recs, nm("D_ref"), sc_imp),
        "dev_imputation_floor": m(imp_recs, nm("floor"), sc_imp),
        "dev_imputation_scale_error": m(imp_recs, lambda d: nm("D_model")(d) - nm("D_scaled")(d), sc_imp),
        "dev_imputation_monotone_error": m(imp_recs, lambda d: nm("D_model")(d) - nm("D_iso")(d), sc_imp),
        "dev_correction_gap_closed": m(head, lambda d: DV.gap(d, "D_depth"), sc_cor),
        "dev_correction_gap_closed_vs_pseudoreplicate": m(
            head, lambda d: DV.gap(d, "D_depth", floor_key="D_floorpred"), sc_cor),
        "dev_correction_model": m(head, nm("D_model"), sc_cor),
        "dev_correction_depth_only": m(head, nm("D_depth"), sc_cor),
        "dev_correction_floor": m(head, nm("floor"), sc_cor),
        "dev_correction_pseudoreplicate": m(head, nm("D_floorpred"), sc_cor),
        "dev_calibration_ratio": m(imp_recs, DV.calibration_ratio, sc_imp),
        "dev_calibration_error": m(imp_recs, lambda d: abs(float(np.log2(DV.calibration_ratio(d)))),
                                   sc_imp),
        "nb_logscore_gain_vs_marginal": m(
            imp_recs, lambda d: float(np.mean([(x["nll_marg"] - x["nll_model"]) / x["bins"]
                                               for x in d])), sc_imp),
        "n_targets": len(imp_recs), "n_pairs": len(head)}


def same_view_from_env() -> bool:
    """CM: the same-view switch from the environment (ONION_SCORE_SAME_VIEW=1)."""
    return os.environ.get(SAME_VIEW_ENV, "").strip() == "1"


def foreign_from_env():
    """E5: (mode or None, seed) from ONION_FOREIGN_COVARIATES and ONION_FOREIGN_SEED. The seed is
    read only when a mode is set (a stray seed value never touches a normal scoring)."""
    m = os.environ.get(FOREIGN_ENV, "").strip() or None
    if m is None:
        return None, 0
    raw = os.environ.get(FOREIGN_SEED_ENV, "").strip() or "0"
    try:
        return m, int(raw)
    except ValueError:
        raise ValueError(f"{FOREIGN_SEED_ENV}={raw!r}: want an integer") from None


def input_depth_kwargs() -> dict:
    """Mix-and-match: {"input_depth_at_scoring": "native"} from ONION_SCORE_INPUT_DEPTH; {} when
    unset or empty (score.py and predict_store.py run)."""
    m = os.environ.get(INPUT_DEPTH_ENV, "").strip()
    if not m:
        return {}
    if m not in INPUT_DEPTH_MODES:
        raise ValueError(f"{INPUT_DEPTH_ENV}={m!r}: want one of {INPUT_DEPTH_MODES}")
    return {INPUT_DEPTH_KEY: m}


def foreign_spec(mode, seed=0):
    """E5: {"mode", "sides", "depth", "seed"} of a foreign-covariate mode, or None for None.
    A12: a per-column mode (FOREIGN_COLUMNS_DEFINITION) adds "columns" (names, in mode order) and
    "kind" ("keep_depth" = donor values, "neutral" = neutral values); its "depth" is keep_depth."""
    if mode is None:
        return None
    if "." in str(mode):
        from minicandi.contract import META_COLUMNS, QC_COLUMNS
        head, *cols = str(mode).split(".")
        side, _, kind = head.partition("_")
        if side not in FOREIGN_SIDES or kind not in FOREIGN_COLUMN_KINDS:
            raise ValueError(f"foreign covariates {mode!r}: a per-column mode is "
                             f"<in|out|both>_<{'|'.join(FOREIGN_COLUMN_KINDS)}>.<column>[.<column>]")
        known = set(META_COLUMNS) | set(QC_COLUMNS)
        bad = [c for c in cols if c not in known or c == "log2_depth"]
        if not cols or bad or len(set(cols)) != len(cols):
            raise ValueError(f"foreign covariates {mode!r}: columns {cols} must be distinct covariate "
                             f"columns other than log2_depth")
        if "out" in FOREIGN_SIDES[side] and any(c in QC_COLUMNS for c in cols):
            raise ValueError(f"foreign covariates {mode!r}: QC columns are on side `in` only")
        return {"mode": str(mode), "sides": list(FOREIGN_SIDES[side]), "depth": "keep_depth",
                "seed": int(seed), "columns": list(cols), "kind": kind}
    if mode not in FOREIGN_MODES:
        raise ValueError(f"foreign covariates {mode!r} not in {FOREIGN_MODES}")
    side, _, depth = mode.partition("_")
    return {"mode": mode, "sides": list(FOREIGN_SIDES[side]), "depth": depth, "seed": int(seed)}


def foreign_donors(rows: dict, mids, seed: int) -> dict:
    """E5: {measurement id: donor id or None} for `mids`. The donor is the base view of a measurement
    of the same assay in another cell (in_eic train or val), drawn with a seeded generator per
    measurement from the candidates sorted by id (FOREIGN_DEFINITION). Pure and order-free."""
    from minicandi.dataset import view_of
    pool = defaultdict(list)
    for m in sorted(rows):
        r = rows[m]
        if r.get("in_eic") in ("train", "val") and view_of(r)[0] == "base":
            pool[r["assay"]].append(m)
    out = {}
    for m in sorted(set(mids)):
        r = rows[m]
        cands = [c for c in pool[r["assay"]] if rows[c]["cell"] != r["cell"]]
        if not cands:
            out[m] = None
            continue
        rng = np.random.default_rng(np.random.SeedSequence([int(seed), zlib.crc32(m.encode())]))
        out[m] = cands[int(rng.integers(len(cands)))]
    return out


def _headline_pair(p) -> bool:
    return (str(p.get("rung") or "") == "" and int(p.get("never_trained") or 0) == 1
            and int(p.get("subset_pair") or 0) == 0)


def same_view_jobs(cor) -> list:
    """CM: one same-view pair job per distinct target of the headline correction pairs `cor`, in
    order of first appearance: source = target (pr1 in, pr2 scored, the target's covariates)."""
    out = {}
    for p in cor:
        if p.get("kind", "correction") == "correction" and _headline_pair(p) and p["target"] not in out:
            t = p["target"]
            out[t] = {"kind": "correction", "source": t, "target": t,
                      "pair_id": SAME_VIEW_PREFIX + t, "assay": p.get("assay"), "cell": p.get("cell"),
                      "rung": "", "knob": "same_view", "never_trained": 1, "subset_pair": 0,
                      "same_view": 1}
    return list(out.values())


def correction_only_block(cor_recs, sv_recs) -> dict:
    """CM: the correction-only term (CORRECTION_ONLY_DEFINITION) from the correction pair records
    (`crps_model`, `crps_depth_only`, `crps_floor`, `knob`, `target`) and the same-view records
    (`target`, `crps_model_same_view`). Pure; numbers are floats or None."""
    sv = {r["target"]: r.get("crps_model_same_view") for r in sv_recs}
    head = [r for r in cor_recs if _headline_pair(r)]
    rows, bad = [], []
    for r in head:
        v = {"m": r.get("crps_model"), "d": r.get("crps_depth_only"), "f": r.get("crps_floor"),
             "s": sv.get(r["target"])}
        if any(x is None or _undef(x) or not math.isfinite(float(x)) for x in v.values()):
            bad.append(_pair_key(r) if r.get("source") else str(r.get("pair_id")))
            continue
        rows.append(dict({k: float(x) for k, x in v.items()}, knob=r.get("knob") or ""))

    from onion_eval.select_rule import CORRECTION_DENOM_REL_TOL as tol

    def pooled(rs):
        mean = {k: float(np.mean([x[k] for x in rs])) for k in "dmsf"}
        den = mean["d"] - mean["f"]
        rel = den / mean["d"] if mean["d"] > 0 else None
        val = 1.0 - (mean["m"] - mean["s"]) / den if den > 0 else None
        return {"value": val, "n_pairs": len(rs), "d_mean": mean["d"], "m_mean": mean["m"],
                "s_mean": mean["s"], "f_mean": mean["f"], "denominator_relative": rel,
                "below_tolerance": rel is None or rel < tol,
                "reason": "" if val is not None else "depth-only is not above the floor"}
    knobs = defaultdict(list)
    for x in rows:
        knobs[x["knob"]].append(x)
    per = {k: pooled(rs) for k, rs in sorted(knobs.items())}
    excl = {k: f"relative denominator {v['denominator_relative']} below {tol}"
            for k, v in per.items() if v["below_tolerance"]}
    used = {k: v for k, v in per.items() if k not in excl}
    out = {"definition": CORRECTION_ONLY_DEFINITION, "value": None, "per_pair_type": per,
           "denominator_relative_tolerance": tol, "pair_types_excluded": excl,
           "pair_types_in_macro": sorted(used),
           "pooled_all_pairs": pooled(rows) if rows else None,
           "n_pairs": len(head), "n_pairs_defined": len(rows), "n_pairs_undefined": len(bad),
           "n_same_view_targets": len(sv), "n_pairs_by_type": {k: v["n_pairs"] for k, v in per.items()},
           "reason": ""}
    for k in ("d_mean", "m_mean", "s_mean", "f_mean"):
        out[k] = out["pooled_all_pairs"][k] if rows else None
    if bad:
        out["reason"] = f"{len(bad)} headline pairs with an undefined CRPS or no same-view score (first: {bad[0]})"
    elif not per:
        out["reason"] = "no headline correction pair"
    elif not used:
        out["reason"] = "every pair type is below the denominator tolerance: " + ", ".join(sorted(excl))
    elif any(v["value"] is None for v in used.values()):
        out["reason"] = "undefined for pair types " + ", ".join(
            k for k, v in used.items() if v["value"] is None)
    else:
        out["value"] = float(np.mean([v["value"] for v in used.values()]))
    return out


def pair_metrics_from_records(cor_recs, rep_recs, scorable, n_boot, seed, not_applicable=None) -> dict:
    """The pair metrics of scores.json from pair records (SF0, pinned interface L): headline 4 with
    its CRPS blocks and subset pairs, headline 5, and `replicate_pair_gap_closed_vs_depth_only`.
    `scorable` is the eval set's `scorable` dict. A pure move of the scorer's own aggregation; a rung
    whose every pair is no pair job (`not_applicable`, Amendment 8 section A) prints Undefined with
    the reason."""
    sc = scorable or {}
    sc_cor = sc.get("correction", [])
    out = _correction_metrics_of(cor_recs, sc_cor, n_boot, seed)
    per_rung = {rung: metric([r for r in rep_recs if r["rung"] == rung], _gap_fn, set(
        (sc.get("layers") or {}).get(rung, [])), n_boot, seed)
        for rung in sorted({r["rung"] for r in rep_recs})}
    na = not_applicable or {}
    for rung in sorted(k for k in na if k != "reasons"):
        if rung not in per_rung:
            per_rung[rung] = metric([], _gap_fn, set((sc.get("layers") or {}).get(rung, [])), n_boot,
                                    seed, undefined_reason="no pair job of this rung: "
                                    + (na.get("reasons") or {}).get(rung, "not applicable"))
    out["replicate_pair_gap_closed_vs_depth_only"] = {"per_rung": dict(sorted(per_rung.items()))}
    return out


ADDON_PAIR_CLASS_KEY = "other_experiment_gap_closed_by_pair_class"


def other_experiment_pair_class_block(rep_recs) -> dict:
    """Close-out D2 (add-on scores only): the other_experiment pair jobs (EIC track pr1 -> second
    experiment pr2, the model given the second experiment's own covariates) split by pair class
    (`experiment`, `experiment;lab`, `experiment;donor`, `experiment;lab;donor`, ... from
    `knobs_differing`; `layers.pair_class_of`), with the per-pair records. The value is
    `replicate_pair_gap_closed_vs_depth_only` restricted to a class: (depth-only - model) /
    (depth-only - floor) on mean CRPS, floor = the second experiment's pr1 -> pr2. The class
    `experiment;lab` is the cross-lab correction at the same donor; no aggregate reads this block."""
    from onion_eval.layers import FLAG_FEW, FLAG_OK, MIN_CELLS, MIN_PAIRS, pair_class_of
    recs = [r for r in rep_recs if r.get("rung") == "other_experiment"]
    by_class, per_pair = defaultdict(list), []
    for r in recs:
        cls = pair_class_of(r.get("knob") or "")[0]
        by_class[cls].append(r)
        one = _gap_fn([r])
        per_pair.append({**{k: r.get(k) for k in ("pair_id", "source", "target", "assay", "cell",
                                                   "knob")},
                         "pair_class": cls,
                         **{k: (None if _undef(r.get(k)) else _j(r.get(k)))
                            for k in ("crps_model", "crps_model_oracle_scaled", "crps_depth_only",
                                      "crps_floor", "pred_total", "source_total",
                                      "log2_depth_ratio")},
                         "gap_closed": None if isinstance(one, Mx.Undefined) else _j(one)})

    def blk(rs):                       # flag: the minimum of layers.py (MIN_PAIRS from MIN_CELLS)
        g = _gap_fn(rs)
        n_cells = len({r["cell"] for r in rs})
        return {"value": None if isinstance(g, Mx.Undefined) else _j(g),
                "reason": g.reason if isinstance(g, Mx.Undefined) else "", "n_pairs": len(rs),
                "n_cells": n_cells,
                "flag": FLAG_OK if len(rs) >= MIN_PAIRS and n_cells >= MIN_CELLS else FLAG_FEW,
                "assays": sorted({r["assay"] for r in rs})}
    return {"definition": other_experiment_pair_class_block.__doc__.split("\n\n")[0],
            "pooled": blk(recs) if recs else {"value": None, "reason": "no pair job",
                                              "n_pairs": 0, "n_cells": 0, "flag": FLAG_FEW,
                                              "assays": []},
            "per_pair_class": {c: blk(rs) for c, rs in sorted(by_class.items())},
            "per_pair": sorted(per_pair, key=lambda x: str(x["pair_id"]))}


def _correction_metrics_of(recs, scorable, n_boot, seed) -> dict:
    nb, sd = n_boot, seed
    head = [r for r in recs if r["never_trained"] == 1 and r["subset_pair"] == 0]
    sub = [r for r in recs if r["subset_pair"] == 1]        # pure depth thinning, any pair
    m = metric(head, _gap_fn, scorable, nb, sd, require_all=True)
    knobs = defaultdict(list)
    for r in head:
        knobs[r.get("knob") or ""].append(r)
    m["per_knob"] = {k: _j(_gap_fn(rs)) for k, rs in sorted(knobs.items())}
    m["n_pairs"] = len(head)
    den = {}
    for a in sorted(scorable):
        rs = [r for r in head if r["assay"] == a]
        b = [r["crps_depth_only"] for r in rs]
        f = [r["crps_floor"] for r in rs]
        if rs and not any(_undef(x) for x in b + f) and np.mean(b) > 0:
            den[a] = float((np.mean(b) - np.mean(f)) / np.mean(b))
        else:
            den[a] = None
    m["denominator_relative_by_assay"] = den

    def law(rs):
        bad = [r for r in rs if any(_undef(r[k]) for k in ("pred_total", "source_total",
                                                           "log2_depth_ratio"))]
        if bad:
            return Mx.Undefined(f"{len(bad)} of {len(rs)} pairs have an undefined total")
        return Mx.depth_law_error([r["pred_total"] for r in rs], [r["source_total"] for r in rs],
                                  [r["log2_depth_ratio"] for r in rs])
    return {
        "correction_gap_closed_vs_depth_only_never_trained": m,
        "correction_crps_model": metric(head, _mean_of("crps_model"), scorable, nb, sd),
        "correction_crps_model_oracle_scaled": metric(head, _mean_of("crps_model_oracle_scaled"),
                                                      scorable, nb, sd),
        "correction_crps_depth_only": metric(head, _mean_of("crps_depth_only"), scorable, nb, sd),
        "correction_crps_pseudoreplicate_floor": metric(head, _mean_of("crps_floor"), scorable, nb, sd),
        "subset_pairs_gap_closed": metric(sub, _gap_fn, scorable, nb, sd),
        "depth_law_abs_log2_error_never_trained": metric(head, law, scorable, nb, sd),
    }


#: SM: (scorer, tasks) of the parent, read by forked workers
_WORKER = None


def _worker_init() -> None:
    sc, _ = _WORKER
    # A worker keeps the parent's thread counts (torch and numpy's BLAS, which on the cluster share
    # one OpenMP pool): r_spec's Level fit (inv, gemv) sums in an order that depends on the BLAS
    # threads (2.3e-7 on a 32-region subset, 2 against 8 threads), so a worker equals the serial run
    # only with the same threads. score.sh pins them (2) and sets OMP_WAIT_POLICY=PASSIVE, so n
    # workers of 2 threads do not spin against each other (8 spinning threads in each of 8 workers
    # slowed the windows 70x).
    sc._cells_ahead = None                       # the parent counts; a worker clears per group
    sc._pa_cache.clear()
    sc._pa_keep_cells = None


def _worker_task(i: int):
    """One task in a forked worker: (records, suffstats items, timing, dump metadata)."""
    sc, tasks = _WORKER
    kind, regime, job = tasks[i]
    sc.suff, sc.timing, sc._dump_meta, sc.pair_regional = {}, defaultdict(float), {}, {}
    if kind == "group":
        out = sc._imputation_group(job, regime)
        sc._pa_ctl_rate.clear()                  # bounded memory; a later group refits (same values)
    else:
        if sc._pa_keep_cells is None:            # first pair after a group: the pair-phase cache
            sc._pa_cache.clear()
            sc._pa_keep_cells = sc._pair_keep
        out = sc._same_view_record(job) if kind == "same_view" else sc._pair_record(job)
    return out, list(sc.suff.items()), dict(sc.timing), sc._dump_meta, list(sc.pair_regional.items())


class Scorer:
    def __init__(self, evalset, *, main, model=None, config=None, split="val", allow_blind=False,
                 n_boot=200, seed=0, guardrail_windows=256, guardrail_seeds=(0, 1, 2),
                 device="cpu", no_halves=False, dnase_route=None, run_tables_sha256=None,
                 log=print, region_cache=True, infer_batch=None, lambda_source="auto",
                 signal_override=None, addon=False, dump_signal=None, dump_targets=None,
                 dump_method=None, workers=1, stage_dir=None, pred_store=None, store_run=None,
                 refs_from=None, fraglen_table=None, same_view=False, foreign_covariates=None,
                 foreign_seed=0, input_depth_at_scoring=None, signal_pileup=None,
                 signal_box_dependence=None, deviance=False):
        from minicandi import contract as C
        from minicandi.dataset import OnionDataset, tables_sha256
        from onion_eval.evalset import tables_dir_of
        if split not in ("val", "blind"):
            raise ValueError("split must be val or blind")
        if split == "blind" and not allow_blind:
            raise PermissionError("scoring blind targets needs --allow-blind (gate G4)")
        if lambda_source not in LAMBDA_SOURCE_OPTIONS:
            raise ValueError(f"lambda_source {lambda_source!r} not in {LAMBDA_SOURCE_OPTIONS}")
        if (signal_override is not None) != (main == EXTERNAL):
            raise ValueError(f"main {EXTERNAL!r} goes with a signal_override, and only it")
        if signal_override is not None and model is not None:
            raise ValueError("signal_override replaces the model: give no model")
        #: SP2b: the metric phase reads the model's predictions from a prediction store
        self.pred_store_dir = Path(pred_store) if pred_store is not None else None
        if self.pred_store_dir is not None and (model is not None or main != "model"):
            raise ValueError("pred_store replaces the model: give main='model' and no model")
        has_model = model is not None or self.pred_store_dir is not None
        if main not in REFS and not has_model and main != EXTERNAL:
            raise ValueError(f"main {main!r}: give a model or one of {REFS}")
        self.store_run = store_run
        self.store, self.store_info = None, None
        #: SP2b: directory of the pair reference terms (`--refs-from`), read in run()
        self.refs_from = Path(refs_from) if refs_from is not None else None
        if self.refs_from is not None and self.pred_store_dir is None:
            raise ValueError("refs_from goes with the metric phase (pred_store)")
        self.refs, self._ref_terms = None, None
        self.lambda_source = lambda_source
        self.signal_override = signal_override
        self.external = signal_override is not None
        self.n_pairs_not_read_disjoint = 0
        self.pairs_not_applicable = {}           # SF0: see _pair_not_applicable
        self.dropped_defective = {}              # crux t403: see _drop_defective
        self.pair_regional = {}                  # SF0: pair key -> per-region sums
        #: CM: the same-view pass (off by default) and its records (run() fills them)
        self.same_view = bool(same_view)
        self.deviance = bool(deviance)       # t371: deviance terms on targets and pairs
        if self.deviance:                    # build the lookup tables once, before any fork
            from onion_eval import deviance as DV
            DV._pois_table(); DV._nb_table()
        self.same_view_records = []
        #: E5: foreign covariates at scoring (None = off, the default); see FOREIGN_DEFINITION
        self.foreign = foreign_spec(foreign_covariates, foreign_seed)
        if self.foreign is not None and (main != "model" or not (model is not None
                                                                  or pred_store is not None)):
            raise ValueError("foreign covariates apply to a model's forward: give main='model' and "
                             "a model or a prediction store")
        self._foreign_donor, self._foreign_rows = None, {}
        #: mix-and-match: native input depth at scoring (None = off, the default)
        if input_depth_at_scoring is not None:
            if input_depth_at_scoring not in INPUT_DEPTH_MODES:
                raise ValueError(f"input_depth_at_scoring {input_depth_at_scoring!r} not in "
                                 f"{INPUT_DEPTH_MODES}")
            if main != "model" or not (model is not None or pred_store is not None):
                raise ValueError("input_depth_at_scoring applies to a model's inputs: give "
                                 "main='model' and a model or a prediction store")
            if (config or {}).get("input_depth") != "fixed":
                raise ValueError("input_depth_at_scoring = native needs a run trained with "
                                 "input_depth = fixed (any other run already reads native inputs)")
        self.input_depth_at_scoring = input_depth_at_scoring
        self.C, self.log = C, log
        self.evalset_path = Path(evalset).resolve()
        self.ev = json.loads(self.evalset_path.read_text(encoding="utf-8"))
        if split == "blind" and not self.ev.get("include_blind"):
            raise ScoreRefused(f"{self.evalset_path}: not a blind eval set (built without "
                               f"--include-blind)")
        self.tables = tables_dir_of(self.ev, self.evalset_path)
        self.tables_sha256 = tables_sha256(self.tables)
        if not self.ev.get("tables_sha256"):
            raise ScoreRefused(f"{self.evalset_path}: no tables_sha256 (rebuild the eval set)")
        if self.ev["tables_sha256"] != self.tables_sha256:
            raise ScoreRefused(f"tables {self.tables} changed since the eval set was built "
                               f"(sha256 {self.tables_sha256[:12]} vs {self.ev['tables_sha256'][:12]})")
        self.run_tables_sha256 = run_tables_sha256
        self.addon = bool(addon)
        self.addon_of_tables_sha256 = None
        if self.ev.get("addon_of") and not self.addon:
            raise ScoreRefused(f"{self.evalset_path}: an add-on eval set (addon_of); score it with "
                               f"--addon into <seed dir>/ox")
        if self.addon:
            if not self.ev.get("addon_of"):
                raise ScoreRefused(f"--addon: {self.evalset_path} is not an add-on eval set (no "
                                   f"addon_of; build it with evalset.py addon)")
            if split != "val":
                raise ScoreRefused("--addon scores the validation split only")
            from onion_eval.evalset import addon_info
            self.addon_of_tables_sha256 = addon_info(self.tables).get("addon_of_tables_sha256")
            if not self.addon_of_tables_sha256:
                raise ScoreRefused(f"{self.tables}/build_info.json: no addon_of_tables_sha256 (not "
                                   f"add-on tables)")
        #: second experiments flagged evaluation_only (add-on eval set; empty otherwise)
        self.flagged = {t["target"] for t in self.ev["imputation_targets"]
                        if t.get("evaluation_only")} if self.addon else set()
        want_run = self.addon_of_tables_sha256 if self.addon else self.tables_sha256
        if has_model and split == "val" and run_tables_sha256 != want_run:
            raise ScoreRefused(f"the run was trained on tables sha256 {str(run_tables_sha256)[:12]}, "
                               + (f"the add-on tables extend {want_run[:12]} "
                                  f"(build_info.json::addon_of_tables_sha256)" if self.addon else
                                  f"the eval set's tables are {self.tables_sha256[:12]}"))
        # finding 14: blind rows only on a blind pass
        self.split, self.allow_blind, self.n_boot, self.seed = split, split == "blind", n_boot, seed
        self.no_halves = bool(no_halves)
        self.main, self.model_pred = main, (ModelPredictor(model, device) if model is not None else
                                            _StorePredictor() if has_model else None)
        self.device = device
        self.guardrail_windows, self.guardrail_seeds = guardrail_windows, tuple(guardrail_seeds)
        self.model = model
        self.rb = int(self.ev.get("region_bins", 2 ** 14))
        cfg = dict(config or {})
        L = int(cfg.get("context_bins") or min(1024, self.rb))
        if self.rb % L:
            raise ValueError(f"region_bins {self.rb} is not a multiple of context_bins {L}")
        cfg.update({"context_bins": L, "evalset": str(self.evalset_path), "region_bins": self.rb,
                    "allow_blind": self.allow_blind})
        cfg.setdefault("batch_size", 8)
        if self.input_depth_at_scoring is not None:      # mix-and-match: no input thinning
            cfg["input_depth"] = self.input_depth_at_scoring
        self.cfg, self.L, self.bs = cfg, L, int(cfg["batch_size"])
        #: windows per forward pass while scoring targets (F3); the guardrail keeps batch_size
        self.tile_bs = int(infer_batch or self.bs)
        self._OnionDataset = OnionDataset
        self.ds = OnionDataset(self.tables, split, cfg, seed=0)
        if (self.foreign is not None and self.foreign["depth"] == "swap_depth"
                and "in" in self.foreign["sides"] and (config or {}).get("input_depth") == "fixed"):
            # the run's own config: a native-depth scoring (mix-and-match) changes self.ds.config
            raise ValueError("foreign covariates: swap_depth on side C is not defined for a run with "
                             "input_depth = fixed (its inputs are thinned by the true depth)")
        if self.foreign is not None and "columns" in self.foreign and not self.ds.qc_on_input:
            from minicandi.contract import QC_COLUMNS
            if any(c in QC_COLUMNS for c in self.foreign["columns"]):
                raise ValueError("foreign covariates: a QC column needs a run with qc_on_input")
        self.predict_control = bool(self.ds.config.get("predict_control")) and has_model
        self.regions = [(c, int(s)) for c, s in self.ev["regions"]]
        #: SF0 (Amendment 8, B.4): positions in `regions` that the pair jobs run on (all by default)
        pr = self.ev.get("pair_regions")
        self.pair_region_idx = (list(range(len(self.regions))) if pr is None
                                else sorted({int(i) for i in pr}))
        if not self.pair_region_idx or not all(0 <= i < len(self.regions)
                                               for i in self.pair_region_idx):
            raise ValueError(f"pair_regions {pr!r}: positions must lie in 0..{len(self.regions) - 1}")
        fr = [(c, int(s)) for c, s in self.ev.get("fit_regions", [])]
        self.fit_on = "fit_regions" if fr else "eval_regions (no fit_regions in the evalset)"
        self.fit_regions = fr or self.regions
        for c, s in self.regions + self.fit_regions:
            if s + self.rb > self.ds.n_bins.get(c, 0):
                raise ValueError(f"region {c}:{s} runs past the chromosome end")
        self.strata = self._strata()
        self.sig, self.sig_reason = _signal_module()
        if self.sig is not None:
            self.dnase_route = dnase_route or self.sig.DNASE_ROUTE_DEFAULT
            if self.dnase_route not in self.sig.DNASE_ROUTES:
                raise ValueError(f"dnase_route {self.dnase_route!r} not in {self.sig.DNASE_ROUTES}")
        else:
            self.dnase_route = dnase_route
        #: E2 (PI ruling 2026-11-17): the pileup form of the signal routes (`box_d` default, `inbin`
        #: the rule before the ruling); written to scores.json and tracks.json as `signal_pileup`
        self.signal_pileup = signal_pileup or (self.sig.PILEUP_DEFAULT if self.sig is not None
                                               else None)
        if self.sig is not None and self.signal_pileup not in self.sig.PILEUP_FORMS:
            raise ValueError(f"signal_pileup {self.signal_pileup!r} not in {self.sig.PILEUP_FORMS}")
        #: E2 review: the bin dependence of the box_d expectation (`comonotone` default, or
        #: `independent`); recorded as `signal_box_dependence` (None unless box_d)
        self.signal_box_dependence = signal_box_dependence or (
            self.sig.DEPENDENCE_DEFAULT if self.sig is not None else None)
        if self.sig is not None and self.signal_box_dependence not in self.sig.DEPENDENCE_FORMS:
            raise ValueError(f"signal_box_dependence {self.signal_box_dependence!r} not in "
                             f"{self.sig.DEPENDENCE_FORMS}")
        if self.external:      # an external entry's signal is its own: neither key applies
            self.signal_pileup_record = self.signal_dependence_record = None
        else:
            self.signal_pileup_record = self.signal_pileup
            self.signal_dependence_record = (self.signal_box_dependence
                                             if self.signal_pileup == "box_d" else None)
        # FL: estimated fragment lengths for tracks whose frag_len is empty (None: today's path)
        self.fraglen_path = str(Path(fraglen_table).resolve()) if fraglen_table else None
        self.fraglen = None
        if fraglen_table:
            if self.sig is None:
                raise ValueError(f"--fraglen-table needs the signal module: {self.sig_reason}")
            self.fraglen = self.sig.load_fraglen_table(fraglen_table)
            # FL review fix 2: the signal routes read frag_len from the FROZEN measurements.tsv
            # row; a run's config qc_table (dataset._apply_qc_table) overwrites the dataset row's
            # frag_len, which would hide the side table's estimate behind an xcor value
            import csv as _csv
            with open(Path(self.tables) / "measurements.tsv", newline="", encoding="utf-8") as fh:
                self._frozen_fraglen = {r["measurement_id"]: (r.get("frag_len") or "")
                                        for r in _csv.DictReader(fh, delimiter="\t")}
        self._pa_cache: dict = {}
        #: SM: cells whose own per-cell means a cached position-average fit keeps (None = all);
        #: set per imputation group to the group's target cells, the only cells it predicts for
        self._pa_keep_cells = None
        self._pa_ctl_rate: dict = {}               # (region index, cell) -> average control rate
        self._cells_ahead = None                   # SM: run()'s count of imputation jobs per cell to go
        self.suff: dict = {}
        self._rung_pair_index = None              # (assay, cell) -> rung -> pairs (headline 7)
        self.timing: dict = defaultdict(float)     # wall seconds per phase, in scores.json
        # F3 region cache: a tile read inside the current evalset region is a slice of one
        # whole-region read per (measurement, file); see _cached_read
        self.region_cache = bool(region_cache)
        self._region, self._rc = None, {}
        self._ds_read, self._ds_dna = self.ds.read, self.ds.dna
        if self.region_cache:
            self.ds.read, self.ds.dna = self._cached_read, self._cached_dna
        self._init_dump(dump_signal, dump_targets, dump_method)
        #: SM: worker processes over the imputation groups and the pairs (fork; results merged in
        #: the serial order, so every output is the serial one); 1 = the serial path
        self.workers = max(1, int(workers or 1))
        if self.workers > 1 and model is not None:     # (the metric phase has no model: workers)
            # a model's CPU kernels may sum in another order with another thread count, and CUDA
            # does not survive fork: a model is scored serially (its forward is the long part)
            log(f"score: --workers {self.workers} applies to training-free predictors only; "
                f"scoring the model serially")
            self.workers = 1
        #: SM: copy the files the scoring reads to local disk first (see _stage)
        self.stage_dir = Path(stage_dir) if stage_dir else None
        self.stage_info = None

    # -------------------------------------------------------------- AGd dump hook (interface F)
    def _init_dump(self, dump_signal, dump_targets, dump_method) -> None:
        """Method track files (plan Amendment 5, pinned interface F): with `dump_signal`, every
        scored imputation target of each regime writes its per-bin arrays under
        `<dump_signal>/<regime>/`. Nothing else in the scorer reads them, so scores.json is the same."""
        self.dump_dir = Path(dump_signal) if dump_signal else None
        self.dump_targets = set(dump_targets) if dump_targets is not None else None
        self._dump_ledgered = False        # set by score() after the blind ledger's `started` row
        self._dump_meta: dict = {}
        self._dump_ctl = None
        self.dump_kind = ("external" if self.external else "run" if self.main == "model"
                          else "baseline")
        self.dump_method = dump_method or self.main
        self.trained_on_roles = None
        if self.dump_dir is None:
            return
        if self.dump_kind in ("run", "baseline"):
            # the roles training read: the dataset built from the run's own config fills the
            # default (train_on_validation false -> ("train",)); a baseline fits on the same tracks
            self.trained_on_roles = list(self.ds.train_roles)

    def _dump_wants_avg_ctl(self, job) -> bool:
        """A baseline under --lambda-source predicted_control: its predicted-control substitute is
        the training-average control (F4), here for every ChIP target with signal tracks."""
        if (self.dump_dir is None or self.dump_kind != "baseline" or self.sig is None
                or self.lambda_source != "predicted_control" or job["kind"] != "imputation"
                or job.get("regime") == "control"):
            return False
        row = self.ds.rows[job["target"]]
        try:
            route = self.sig.route_of(row["assay_class"] or row["assay"])
        except ValueError:
            return False
        return route == "chip" and self._signal_files(row)[0] is not None

    def _dump_target(self, job, regime, n, mu, A, defined, sig) -> None:
        """Write one target's arrays of interface F; record why an array is missing."""
        from onion_eval import ag2_space as AS
        mid = job["target"]
        if regime == "control" or (self.dump_targets is not None and mid not in self.dump_targets):
            return
        m = self._dump_meta.setdefault(regime, {"targets": [], "left_out": {}, "lambda_sources": {},
                                                "signal_pc_left_out": {}, "native_left_out": {},
                                                "peakprob_left_out": {},
                                                "signal_pc_same_as_signal": [], "truth_only": [],
                                                "fraglen_sources": {}, "edge_bins": {}})
        if mid in self.flagged:
            m["left_out"][mid] = FLAGGED_REASON
            return
        rec = sig["record"]
        want = (len(self.regions) * self.rb,)
        if rec.get("fraglen_source") is not None:
            m["fraglen_sources"][mid] = rec["fraglen_source"]
            if rec.get("fraglen_kind"):
                m.setdefault("fraglen_kinds", {})[mid] = rec["fraglen_kind"]
        pred = sig.get(f"{SIGNAL_PREFIX['expectation']}pred")
        if pred is None:
            m["left_out"][mid] = rec.get("lambda_reason") or "no signal prediction for this target"
            # FL (review point c): the truth does not depend on the prediction's signal; a target
            # whose pipeline signal tracks exist gets its truth.npy, listed under `truth_only`
            truth = None if self.external else sig.get(f"{SIGNAL_PREFIX['expectation']}truth")
            if truth is not None:
                a = np.asarray(truth, np.float32)
                if a.shape != want:
                    raise ValueError(f"dump {mid}.truth: shape {a.shape}, want {want}")
                d = self.dump_dir / regime
                d.mkdir(parents=True, exist_ok=True)
                np.save(d / f"{mid}.truth.npy", a)
                m["truth_only"].append(mid)
            return
        row = self._sig_row(self._row(mid))[0]
        arrays = {"signal": pred}
        src = {"signal": rec.get("lambda_source")}
        if not self.external:
            arrays["truth"] = sig[f"{SIGNAL_PREFIX['expectation']}truth"]
            kw = dict(ds=self.ds, regions=self.regions, rb=self.rb, pileup=self.signal_pileup)
            if self.lambda_source == "predicted_control":
                pc = sig.get(f"{PC_PREFIX}pred")
                pc_src = rec.get("lambda_source" + PREDICTED_CONTROL)
                why = rec.get("lambda_reason" + PREDICTED_CONTROL) or ""
                if pc is None and defined and A.get("dump.avg_ctl_mu") is not None:
                    try:
                        sp, _ = self.sig.signal_from_nb(
                            n, mu, dict(row, control_measurement_id=""), mode="expectation",
                            predicted_control=A["dump.avg_ctl_mu"], dnase_route=self.dnase_route,
                            dependence=self.signal_box_dependence, **kw)
                        pc = Mx.to_space(np.asarray(sp, np.float64), "signal_arcsinh")
                        pc_src = TRAINING_AVERAGE_CONTROL
                    except (ValueError, KeyError) as e:
                        why = f"no signal from the training-average control: {e}"
                if pc is None and self.sig.route_of(row["assay_class"] or row["assay"]) != "chip":
                    # DNase-seq / ATAC-seq read no control on either route: signal_pc is signal
                    pc, pc_src = pred, src["signal"]
                    m["signal_pc_same_as_signal"].append(mid)
                if pc is not None:
                    arrays["signal_pc"] = pc
                    src["signal_pc"] = pc_src
                else:
                    m["signal_pc_left_out"][mid] = why or "no predicted control for this target"
                if A.get("main.ctl_mu") is not None:
                    # E2: the model's control mean at the target's C' (counts), read only by the
                    # predicted-control lambda diagnostic (nb_signal_checks.py lambda)
                    arrays["ctl_pred"] = A["main.ctl_mu"]
            if defined:
                ctl = self._dump_ctl
                try:
                    arrays["native"], src["native"] = AS.native_from_nb(
                        n, mu, row, predicted_control=ctl, **kw)
                    arrays["native_truth"], _ = AS.native_from_nb(
                        np.ones_like(A["y"]), A["y"], row, predicted_control=ctl, **kw)
                except (ValueError, KeyError) as e:
                    arrays.pop("native", None)
                    m["native_left_out"][mid] = f"no native-space track: {e}"
                try:
                    arrays["peakprob"] = AS.peak_probability_from_nb(
                        n, mu, row, predicted_control=ctl, dnase_route=self.dnase_route,
                        dependence=self.signal_box_dependence, **kw)
                except (ValueError, KeyError) as e:
                    m["peakprob_left_out"][mid] = f"no peak probability: {e}"
            else:
                m["native_left_out"][mid] = m["peakprob_left_out"][mid] = (
                    "the predictor is undefined on this target")
        d = self.dump_dir / regime
        d.mkdir(parents=True, exist_ok=True)
        for name, a in arrays.items():
            a = np.asarray(a, np.float32)
            if a.shape != want:
                raise ValueError(f"dump {mid}.{name}: shape {a.shape}, want {want}")
            np.save(d / f"{mid}.{name}.npy", a)
        m["targets"].append(mid)
        m["lambda_sources"][mid] = src
        if rec.get("signal_edge_bins") is not None:
            m.setdefault("edge_bins", {})[mid] = rec["signal_edge_bins"]

    def _dump_finish(self) -> None:
        """tracks.json of each regime directory (interface F keys first)."""
        from onion_eval.ag2_baselines import regions_sha256
        esha, rsha = sha256_file(self.evalset_path), regions_sha256(self.regions, self.rb)
        for regime, m in sorted(self._dump_meta.items()):
            meta = {"method": self.dump_method, "kind": self.dump_kind, "evalset_sha256": esha,
                    "regions_sha256": rsha, "split": self.split, "regime": regime,
                    "region_bins": self.rb, "n_regions": len(self.regions),
                    "lambda_source_mode": self.lambda_source, "targets": m["targets"],
                    "space": "signal_arcsinh", "dnase_route": self.dnase_route,
                    "signal_pileup": self.signal_pileup_record,
                    "signal_box_dependence": self.signal_dependence_record,
                    # E2 review: per target, the bins at each region end that the box spread
                    # leaves without outside neighbours; ag2_score masks the largest of them
                    "signal_edge_bins_per_target": dict(sorted(m.get("edge_bins", {}).items())),
                    "signal_edge_bins": max(m.get("edge_bins", {}).values(), default=0),
                    "left_out": m["left_out"],
                    "dump_targets_given": self.dump_targets is not None,
                    "evalset": str(self.evalset_path),
                    # FL: targets with a truth.npy but no signal.npy (not in `targets`)
                    "truth_only": m.get("truth_only", [])}
            if self.fraglen is not None:
                meta["fraglen_table"] = self.fraglen_path
                meta["fraglen_source"] = dict(sorted(m.get("fraglen_sources", {}).items()))
                meta["fraglen_kind"] = dict(sorted(m.get("fraglen_kinds", {}).items()))
            # per track, the lambda source actually used, as signal_from_nb (or the scorer) reports
            # it: `lambda_source` for signal.npy, `lambda_source_predicted_control` for signal_pc.npy
            def by(arr):
                return {t: v[arr] for t, v in m["lambda_sources"].items() if arr in v}
            meta["lambda_source"] = by("signal")
            if self.lambda_source == "predicted_control" and not self.external:
                meta["lambda_source_predicted_control"] = by("signal_pc")
            if not self.external:
                meta["lambda_source_native"] = by("native")
            if self.trained_on_roles is not None:
                meta["trained_on_roles"] = self.trained_on_roles
                meta["trained_on_roles_source"] = "dataset_train_roles"
            if not self.external:
                meta["native_left_out"] = m["native_left_out"]
                meta["peakprob_left_out"] = m["peakprob_left_out"]
                if self.lambda_source == "predicted_control":
                    meta["signal_pc_left_out"] = m["signal_pc_left_out"]
                    meta["signal_pc_same_as_signal"] = m["signal_pc_same_as_signal"]
                else:
                    meta["signal_pc_reason"] = ("no signal_pc: the scorer ran with --lambda-source "
                                                f"{self.lambda_source}, not predicted_control")
            d = self.dump_dir / regime
            d.mkdir(parents=True, exist_ok=True)
            tmp = d / "tracks.json.tmp"
            tmp.write_text(json.dumps(meta, indent=1, sort_keys=True) + "\n", encoding="utf-8")
            tmp.replace(d / "tracks.json")

    # -------------------------------------------------------------- data
    def _set_region(self, chrom, start) -> None:
        """Make (chrom, start) the cached region; the previous region's arrays are dropped."""
        if self._region != (chrom, int(start)):
            self._region, self._rc = (chrom, int(start)), {}

    def _in_region(self, chrom, start, L) -> bool:
        r = self._region
        return r is not None and chrom == r[0] and r[1] <= start and start + L <= r[1] + self.rb

    def _cacheable(self, mid) -> bool:
        """A slice of a whole-region read equals a direct read: true for h5: paths and for store:
        views that are not depth-thinned (those thin with a seed that depends on the start bin)."""
        from minicandi.dataset import view_of
        row = self.ds.check_row(mid)
        p = row["counts_path"]
        return p.startswith("h5:") or (p.startswith("store:") and view_of(row)[0] != "depth")

    def _cached_read(self, mid, chrom, start, L=None, which="counts"):
        L = self.ds.L if L is None else int(L)
        start = int(start)
        if not (self._in_region(chrom, start, L) and self._cacheable(mid)):
            return self._ds_read(mid, chrom, start, L, which)
        key = (mid, which)
        arr = self._rc.get(key)
        if arr is None:
            arr = self._rc[key] = self._ds_read(mid, chrom, self._region[1], self.rb, which)
        o = start - self._region[1]
        return arr[o:o + L].copy()

    def _cached_dna(self, chrom, start, L=None):
        L = self.ds.L if L is None else int(L)
        start = int(start)
        if not self._in_region(chrom, start, L):
            return self._ds_dna(chrom, start, L)
        arr = self._rc.get(("__dna__",))
        if arr is None:
            arr = self._rc[("__dna__",)] = self._ds_dna(chrom, self._region[1], self.rb)
        o = (start - self._region[1]) * self.C.RES
        return arr[o:o + L * self.C.RES].copy()

    def _strata(self) -> dict:
        names = self.ev.get("strata") or []
        path = self.ev.get("strata_path") or None
        if not names or not path:
            return {}
        from onion_eval.layers import load_strata_regions
        m = load_strata_regions(path, names, self.regions, self.rb)
        return {k: v.reshape(-1) for k, v in m.items()}

    def _tiles(self, regions):
        for ri, (c, s) in enumerate(regions):
            yield ri, [(c, s + k * self.L) for k in range(self.rb // self.L)]

    def _row(self, mid):
        return self.ds.check_row(mid)

    def _sig_row(self, row):
        """FL: (row for the signal routes, fraglen source or None, reason). Without
        --fraglen-table the row is returned unchanged and nothing is recorded. With it, a ChIP-seq
        row with an empty frag_len takes the side table's plausible estimate (`with_fraglen`); a
        row with a frag_len is never changed. Non-ChIP rows read no frag_len: source None."""
        if self.fraglen is None:
            return row, None, ""
        try:
            route = self.sig.route_of(row["assay_class"] or row["assay"])
        except ValueError:
            return row, None, ""
        if route != "chip":
            return row, None, ""
        frozen = self._frozen_fraglen.get(row["measurement_id"], row.get("frag_len") or "")
        if frozen != (row.get("frag_len") or ""):
            row = dict(row, frag_len=frozen)
        return self.sig.with_fraglen(row, self.fraglen)

    def _fraglen_kind(self, mid, source) -> str:
        """FL: the kind of an estimate (FRAGLEN_KINDS), '' unless the source is `estimated`."""
        if source != "estimated":
            return ""
        k = self.fraglen[mid].get("estimate_kind") or "xcor"
        return FRAGLEN_KIND_NAMES.get(k, k)

    def _encoder_depth(self, row, scale=1.0):
        return self.ds.encoder.c_out(row, scale)

    def _halves_ok(self, row) -> bool:
        return (not self.no_halves) and has_halves(row)

    def _signal_files(self, row):
        """Paths of signal.h5, pr1_signal.h5, pr2_signal.h5, or (None, reason)."""
        if not row["counts_path"].startswith("h5:"):
            return None, f"{row['measurement_id']}: a store: path has no pipeline signal tracks"
        d = Path(row["counts_path"][3:]).parent
        ps = {nm: d / f"{nm}.h5" for nm in ("signal", "pr1_signal", "pr2_signal")}
        miss = [p.name for p in ps.values() if not p.is_file()]
        if miss:
            return None, f"{', '.join(miss)} missing for {row['measurement_id']}"
        return ps, ""

    def _needs_predicted_control(self, job) -> bool:
        if self.sig is None or job["kind"] != "imputation" or job.get("regime") == "control":
            return False
        if self.lambda_source == "observed_control":
            return False
        row = self.ds.rows[job["target"]]
        try:
            route = self.sig.route_of(row["assay_class"] or row["assay"])
        except ValueError:
            return False
        observed = bool((row.get("control_measurement_id") or "").strip())
        if self.lambda_source == "predicted_control":
            observed = False          # the predicted-control route runs on every ChIP target
        return (route == "chip" and not observed
                and self.predict_control and self._signal_files(row)[0] is not None)

    def _needs_average_control(self, job) -> bool:
        """F4: a ChIP-seq imputation target with no observed control and pipeline signal tracks;
        its position average takes lambda from the training-average control."""
        if self.sig is None or job["kind"] != "imputation" or job.get("regime") == "control":
            return False
        row = self.ds.rows[job["target"]]
        try:
            route = self.sig.route_of(row["assay_class"] or row["assay"])
        except ValueError:
            return False
        return (route == "chip" and not (row.get("control_measurement_id") or "").strip()
                and self._signal_files(row)[0] is not None)

    def _average_control_rate(self, ri, cell) -> np.ndarray:
        """Leave-one-cell-out mean rate (count / depth) of the training controls over region ri,
        fitted like the position average (`train_base`); NaN where undefined."""
        key = (ri, cell)
        if key not in self._pa_ctl_rate:
            from onion_eval.baselines import PositionAverage
            c, s = self.regions[ri]
            mids = [m for (_, a), m in sorted(self.ds.train_base.items()) if a == CONTROL]
            ci = self.C.TRACK_INDEX[CONTROL]
            bins = int(s) + np.arange(self.rb, dtype=np.int64)
            if mids:
                self._set_region(c, s)
                pa = PositionAverage().fit([self._region_batch(mids, c, s)])
                rate = pa.loo_rate(c, ci, cell, bins)
            else:
                rate = np.full(self.rb, np.nan)
            self._pa_ctl_rate[key] = rate
        return self._pa_ctl_rate[key]

    def _sig_prefixes(self) -> list:
        """Record prefixes of the signal variants: the two modes, plus the predicted-control route."""
        return list(SIGNAL_PREFIX.values()) + (
            [PC_PREFIX] if self.lambda_source == "predicted_control" else [])

    # -------------------------------------------------------------- reference predictors
    def _region_batch(self, mids, chrom, start, which="counts"):
        """A compact batch of whole-region target vectors (one window per measurement)."""
        C = self.C
        Lr = self.rb
        y = np.stack([self.ds.read(m, chrom, start, Lr, which) for m in mids])
        a_idx = [C.TRACK_INDEX[self.ds.rows[m]["assay"]] for m in mids]
        avail = np.zeros((len(mids), C.A), bool)
        c_out = np.zeros((len(mids), C.A, C.K_META), np.float32)
        ycols = np.zeros((len(mids), Lr, C.A), np.int32)
        for b, (m, a) in enumerate(zip(mids, a_idx)):
            avail[b, a] = True
            c_out[b, a] = self._encoder_depth(self.ds.rows[m])
            ycols[b, :, a] = y[b]
        meta = [{"cell": self.ds.rows[m]["cell"], "chrom": chrom, "start_bin": start} for m in mids]
        return {"y_counts": ycols, "y_avail": avail, "c_out": c_out, "meta": meta}

    def _fit_marginal(self, assays):
        from onion_eval.baselines import MarginalNB
        mnb = MarginalNB()
        for a in sorted(assays):
            mids = [m for (c, aa), m in sorted(self.ds.train_base.items()) if aa == a]
            if not mids:
                continue
            batches = [self._region_batch(mids, c, s) for c, s in self.fit_regions]
            part = MarginalNB().fit(batches)
            mnb.params.update(part.params)
        return mnb

    def _pa(self, assay, ri):
        key = (assay, ri)
        if key not in self._pa_cache:
            from onion_eval.baselines import PositionAverage
            if self._pa_cache and next(iter(self._pa_cache))[0] != assay:
                self._pa_cache.clear()
            mids = [m for (c, a), m in sorted(self.ds.train_base.items()) if a == assay]
            pa = PositionAverage()
            if mids:
                c, s = self.regions[ri]
                self._set_region(c, s)
                pa.fit([self._region_batch(mids, c, s)])
                if self._pa_keep_cells is not None:
                    # SM: `loo_rate` reads a cell's own per-region mean only for the cell it
                    # predicts for; the other training cells enter only through S and N, so
                    # dropping their means keeps every prediction and frees ~a vector per cell
                    for t in pa.table.values():
                        t["cells"] = {cl: v for cl, v in t["cells"].items()
                                      if cl in self._pa_keep_cells}
            self._pa_cache[key] = pa
        return self._pa_cache[key]

    def _pair_window(self, job, c, s):
        return self.ds.window(c, s, [job["source"]], [job["target"]], input_file="pr1",
                              target_file="pr2")

    def _fit_pair_refs(self, job):
        """Depth-only scaling and the floor of one pair, NB sizes fitted on the fit regions."""
        from onion_eval.baselines import PRED_FLOOR, DepthOnlyScaling, _fit_size
        wins = [self._pair_window(job, c, s) for _, tl in self._tiles(self.fit_regions) for c, s in tl]
        batches = [self.C.collate(wins[i:i + self.bs]) for i in range(0, len(wins), self.bs)]
        dos = DepthOnlyScaling().fit(batches)
        pr1 = np.concatenate([self.ds.read(job["target"], c, s, self.rb, "pr1")
                              for c, s in self.fit_regions]).astype(np.float64)
        pr2 = np.concatenate([self.ds.read(job["target"], c, s, self.rb, "pr2")
                              for c, s in self.fit_regions]).astype(np.float64)
        return dos, _fit_size(np.maximum(pr1, PRED_FLOOR), pr2)

    # -------------------------------------------------------------- E5 foreign covariates
    def _donor(self, mid):
        """E5: the donor of one measurement (foreign_donors), cached."""
        if self._foreign_donor is None:
            self._foreign_donor = {}
        if mid not in self._foreign_donor:
            self._foreign_donor[mid] = foreign_donors(self.ds.rows, [mid], self.foreign["seed"])[mid]
        return self._foreign_donor[mid]

    def _foreign_row(self, mid, side, scale):
        """E5: the donor's raw covariate row for side `in` (C, with QC columns when the run reads
        them) or `out` (C'), at the window's depth scale; None without a donor."""
        key = (mid, side, float(scale))
        if key not in self._foreign_rows:
            d = self._donor(mid)
            if d is None:
                v = None
            else:
                dr = self.ds.rows[d]
                v = (self.ds.encoder.c_in(dr, self.ds.qc_on_input, scale) if side == "in"
                     else self.ds.encoder.c_out(dr, scale))
            self._foreign_rows[key] = v
        return self._foreign_rows[key]

    def _model_batch(self, batch, job):
        """E5: the batch the model reads. Without foreign covariates the batch itself (the same
        object). With them, a copy whose C rows of the job's inputs (side `in`) and C' row of its
        target (side `out`) are the donors' rows (column 0 kept true under keep_depth); a track that
        is not available in the window (e.g. a control dropped by control_input) is left as it is.
        A pair window reads pr1 / pr2 halves, so its rows are at depth scale 0.5, else 1."""
        if self.foreign is None:
            return batch
        pair = job["kind"] in ("correction", "replicate")
        scale = 0.5 if pair else 1.0
        sides = {"in": ("c_in", "x_avail", [job["source"]] if pair else list(job["inputs"])),
                 "out": ("c_out", "y_avail", [job["target"]])}
        keep = self.foreign["depth"] == "keep_depth"
        b = dict(batch)
        for side in self.foreign["sides"]:
            key, avail, mids = sides[side]
            c = batch[key].clone()
            idx = self._foreign_col_idx(side)
            for m in mids:
                t = self.C.TRACK_INDEX[self.ds.rows[m]["assay"]]
                av = batch[avail][:, t].bool()
                if idx is not None and self.foreign["kind"] == "neutral":     # A12: no donor
                    if bool(av.any()):
                        sub = c[av, t]
                        sub[:, idx] = self._neutral_vec(idx).to(c.dtype)
                        c[av, t] = sub
                    continue
                v = self._foreign_row(m, side, scale)
                if v is None or not bool(av.any()):
                    continue
                v = torch.as_tensor(np.asarray(v), dtype=c.dtype)
                if idx is not None:                                           # A12: named columns
                    sub = c[av, t]
                    sub[:, idx] = v[idx]
                    c[av, t] = sub
                    continue
                lo = 1 if keep else 0
                c[av, t, lo:] = v[lo:]
            b[key] = c
        return b

    def _foreign_col_idx(self, side):
        """A12: the indices of a per-column mode's columns in C (side `in`, with QC columns when the
        run reads them) or C' (side `out`); None for a whole-row mode."""
        if "columns" not in self.foreign:
            return None
        from minicandi.contract import META_COLUMNS, QC_COLUMNS
        cols = list(META_COLUMNS) + (list(QC_COLUMNS) if side == "in" and self.ds.qc_on_input
                                     else [])
        return [cols.index(c) for c in self.foreign["columns"]]

    def _neutral_vec(self, idx):
        """A12: the neutral raw values of columns `idx` (C order) as a float tensor."""
        from minicandi.contract import META_COLUMNS, QC_COLUMNS
        from minicandi.covariates import neutral_value
        cols = list(META_COLUMNS) + list(QC_COLUMNS)
        return torch.tensor([neutral_value(cols[i]) for i in idx], dtype=torch.float32)

    def foreign_block(self, by_side: dict) -> dict:
        """E5: scores.json `foreign_covariates`: the mode, the definition and, per swapped side
        (`in` = the inputs' C, `out` = the targets' C') and measurement, its donor and the covariate
        columns whose raw value the swap changed (C with its QC columns when the run reads them;
        column 0, log2 depth, only under swap_depth). `by_side`: {side: measurement ids}; a side
        that the mode does not swap is left out."""
        from minicandi.contract import META_COLUMNS, QC_COLUMNS
        rows = self.ds.rows
        assign, n_ch, n_same, no_donor, no_change = {}, {}, {}, {}, {}
        n_none = 0
        for side in self.foreign["sides"]:
            cols = list(META_COLUMNS) + (list(QC_COLUMNS) if side == "in" and self.ds.qc_on_input
                                         else [])
            enc = ((lambda r: self.ds.encoder.c_in(r, self.ds.qc_on_input)) if side == "in"
                   else self.ds.encoder.c_out)
            per, cnt = {}, defaultdict(int)
            idx = self._foreign_col_idx(side)
            for m in sorted(set(by_side.get(side, ()))):
                if idx is not None and self.foreign["kind"] == "neutral":     # A12: no donor
                    a = np.asarray(enc(rows[m]), dtype=np.float32)
                    b = a.copy()
                    b[idx] = self._neutral_vec(idx).numpy()
                    ch = [cols[i] for i in idx if a[i] != b[i]]
                    per[m] = {"donor": None, "neutral": True, "columns_changed": ch}
                    if not ch:
                        a_ = rows[m]["assay"]
                        no_change.setdefault(side, {})[a_] = no_change.get(side, {}).get(a_, 0) + 1
                    for k in ch:
                        cnt[k] += 1
                    continue
                d = self._donor(m)
                if d is None:
                    n_none += 1
                    per[m] = {"donor": None, "columns_changed": []}
                    no_donor.setdefault(side, {}).setdefault(rows[m]["assay"], []).append(m)
                    continue
                a, b = enc(rows[m]), enc(rows[d])
                ch = [cols[i] for i in (range(len(cols)) if idx is None else idx) if a[i] != b[i]
                      and (i > 0 or self.foreign["depth"] == "swap_depth")]
                per[m] = {"donor": d, "donor_cell": rows[d]["cell"], "columns_changed": ch}
                if not ch:
                    a_ = rows[m]["assay"]
                    no_change.setdefault(side, {})[a_] = no_change.get(side, {}).get(a_, 0) + 1
                for k in ch:
                    cnt[k] += 1
            assign[side], n_ch[side] = per, dict(sorted(cnt.items()))
            n_same[side] = sum(1 for e in per.values() if (e["donor"] is not None or e.get("neutral"))
                               and not e["columns_changed"])
        extra = ({} if "columns" not in self.foreign
                 else {"columns_definition": FOREIGN_COLUMNS_DEFINITION})          # A12
        return dict(self.foreign, definition=FOREIGN_DEFINITION, truth=FOREIGN_TRUTH_NOTE, **extra,
                    n_measurements={k: len(v) for k, v in assign.items()},
                    n_without_donor=n_none, n_with_no_column_changed=n_same,
                    assays_without_donor={k: {a: sorted(v) for a, v in sorted(d.items())}
                                          for k, d in no_donor.items()},
                    assays_with_no_column_changed={k: dict(sorted(d.items()))
                                                   for k, d in no_change.items()},
                    n_changed_by_column=n_ch, assignment=assign)

    def _predicted_control(self, batch, t):
        """The model's control mean [B, L] with the control channel asked for at track t's C'
        (a separate forward pass, so the target's own prediction is untouched)."""
        ci = self.C.TRACK_INDEX[CONTROL]
        b2 = {k: (v.clone() if torch.is_tensor(v) else v) for k, v in batch.items()}
        b2["c_out"][:, ci] = b2["c_out"][:, t]
        b2["y_avail"][:, ci] = True
        b2["y_kind"][:, ci] = 1
        return self.model_pred(b2)["mu"][:, :, ci]

    # -------------------------------------------------------------- one job
    def _job_arrays(self, job, refs):
        """Vectors of one job's target track over every evalset region, in region then tile order."""
        from onion_eval.baselines import PRED_FLOOR
        tgt = self._row(job["target"])
        t = self.C.TRACK_INDEX[tgt["assay"]]
        pair = job["kind"] in ("correction", "replicate")
        halves = (not pair) and self._halves_ok(tgt)
        want_ctl = (not pair) and self.model_pred is not None and self._needs_predicted_control(job)
        names = tuple(refs) + ((self.main,) if self.main in REFS and self.main not in refs else ())
        if pair and set(names) & set(PAIR_ONLY):    # SP2b: none when the terms come from refs_from
            dos, floor_n = self._fit_pair_refs(job)
        # SP2b: the metric phase reads the model's arrays of this job from the prediction store
        st = srow = None
        if self.store is not None and self.main == "model":
            skey = f"pair/{_pair_key(job)}" if pair else f"item/{job['target']}/{job['regime']}"
            st, srow = self.store.read(skey), self._store_regions[skey]
        want_avg_ctl = ((not pair) and "position_average" in names
                        and self._needs_average_control(job))
        want_dump_ctl = (not pair) and self._dump_wants_avg_ctl(job)    # AGd; read by the dump only
        keep = set(self.pair_region_idx) if pair else None    # SF0: pair jobs on pair_regions
        out = _Vectors((len(keep) if pair else len(self.regions)) * self.rb)
        for ri, tiles in self._tiles(self.regions):
            if keep is not None and ri not in keep:
                continue
            self._set_region(*self.regions[ri])
            for b0 in range(0, len(tiles), self.tile_bs):
                tl = tiles[b0:b0 + self.tile_bs]
                t0 = time.perf_counter()
                if pair:
                    wins = [self._pair_window(job, c, s) for c, s in tl]
                else:
                    wins = [self.ds.window(c, s, job["inputs"], [job["target"]]) for c, s in tl]
                batch = self.C.collate(wins)
                t1 = time.perf_counter()
                self.timing["windows"] += t1 - t0
                preds = {}
                if self.external:      # signal only: the count-space prediction is undefined
                    nanv = np.full(batch["y_counts"].shape, np.nan)
                    preds[EXTERNAL] = {"n": nanv, "mu": nanv}
                for name in names:
                    if name in ("depth_only_scaling", "pseudoreplicate_floor") and not pair:
                        nanv = np.full(batch["y_counts"].shape, np.nan)
                        preds[name] = {"n": nanv, "mu": nanv}   # defined on pairs only
                    elif name == "marginal_nb":
                        preds[name] = _np_out(self.marg.predict(batch))
                    elif name == "position_average":
                        preds[name] = _np_out(self._pa(tgt["assay"], ri).predict(batch))
                        if want_avg_ctl:   # F4: the training-average control at the target's C'
                            r0 = self.regions[ri][1]
                            depth = 2.0 ** np.asarray(batch["c_out"][:, t, 0], np.float64)
                            rate = self._average_control_rate(ri, tgt["cell"])
                            out["position_average.ctl_mu"].append(np.concatenate([
                                np.maximum(rate[s - r0:s - r0 + self.L] * depth[b], PRED_FLOOR)
                                for b, (_, s) in enumerate(tl)]))
                    elif name == "depth_only_scaling":
                        preds[name] = _np_out(dos.predict(batch))
                    elif name == "pseudoreplicate_floor":
                        p1 = np.stack([self.ds.read(job["target"], c, s, self.L, "pr1") for c, s in tl])
                        mu = np.zeros(batch["y_counts"].shape, np.float64)
                        n = np.full(mu.shape, np.nan)
                        mu[:, :, t] = np.maximum(p1, PRED_FLOOR)
                        n[:, :, t] = floor_n
                        preds[name] = {"n": n, "mu": mu}
                t2 = time.perf_counter()
                self.timing["reference_predictors"] += t2 - t1
                if st is not None:     # SP2b: this batch's bins of the stored request, as float64
                    k, a0 = srow[ri], b0 * self.L
                    sl = slice(a0, a0 + len(tl) * self.L)
                    preds["main"] = _FROM_STORE
                    if want_ctl:
                        out["main.ctl_mu"].append(st["ctl_mu"][k, sl].astype(np.float64))
                    self.timing["store_read"] += time.perf_counter() - t2
                else:
                    mb = self._model_batch(batch, job) if self.main not in preds else batch
                    preds["main"] = preds[self.main] if self.main in preds else self.model_pred(mb)
                    if want_ctl:
                        out["main.ctl_mu"].append(self._predicted_control(mb, t).reshape(-1))
                    self.timing["model_forward"] += time.perf_counter() - t2
                for name, p in preds.items():
                    if p is _FROM_STORE:
                        out["main.n"].append(st["n"][k, sl].astype(np.float64))
                        out["main.mu"].append(st["mu"][k, sl].astype(np.float64))
                        continue
                    out[f"{name}.n"].append(p["n"][:, :, t].reshape(-1))
                    out[f"{name}.mu"].append(p["mu"][:, :, t].reshape(-1))
                if want_dump_ctl:      # AGd: the training-average control at the target's C'
                    r0 = self.regions[ri][1]
                    depth = 2.0 ** np.asarray(batch["c_out"][:, t, 0], np.float64)
                    rate = self._average_control_rate(ri, tgt["cell"])
                    out["dump.avg_ctl_mu"].append(np.concatenate([
                        np.maximum(rate[s - r0:s - r0 + self.L] * depth[b], PRED_FLOOR)
                        for b, (_, s) in enumerate(tl)]))
                out["y"].append(batch["y_counts"][:, :, t].numpy().reshape(-1).astype(np.float64))
                if pair:
                    out["x"].append(batch["x_counts"][:, :, t].numpy().reshape(-1).astype(np.float64))
                    if "log2r" not in out:
                        out.scalar("log2r", float(batch["c_out"][0, t, 0] - batch["c_in"][0, t, 0]))
                elif halves:
                    for h in ("pr1", "pr2"):
                        out[h].append(np.concatenate([self.ds.read(job["target"], c, s, self.L, h)
                                                      for c, s in tl]).astype(np.float64))
        res = out.result()
        del out
        if "position_average.ctl_mu" in res and not np.isfinite(res["position_average.ctl_mu"]).all():
            del res["position_average.ctl_mu"]     # no training control covers a bin: as before F4
        if "dump.avg_ctl_mu" in res and not np.isfinite(res["dump.avg_ctl_mu"]).all():
            del res["dump.avg_ctl_mu"]
        return res

    # -------------------------------------------------------------- headline 7 per rung
    def _rung_pairs(self, assay, cell):
        """{rung: [(a, b)]}: the replicate-ladder pairs of pairs.tsv (other than pseudoreplicate rows)
        of this assay with a side in this cell, of the scored split, restricted to the eval set's
        `replicate_pairs` when it lists any."""
        if self._rung_pair_index is None:
            from onion_eval.evalset import read_tsv
            idx = defaultdict(lambda: defaultdict(list))
            want = set(self.ev.get("replicate_pairs") or [])
            path = self.tables / "pairs.tsv"
            meas = self.ds.rows
            # OXe: an add-on score also reads the zero rungs of the explained fraction (isogenic,
            # anisogenic) of its split; the add-on eval set lists only other_experiment pair ids
            free = EXPLAINED_ZERO if self.addon else ()
            for p in (read_tsv(path) if path.exists() else []):
                if (p["rung"] not in REPLICATE_RUNGS[1:] or p["a"] == p["b"] or p.get("split") != self.split
                        or (want and p["pair_id"] not in want and p["rung"] not in free)
                        or p["a"] not in meas or p["b"] not in meas):
                    continue
                for c in {meas[p["a"]]["cell"], meas[p["b"]]["cell"]}:
                    idx[(p["assay"], c)][p["rung"]].append((p["a"], p["b"]))
            self._rung_pair_index = idx
        return self._rung_pair_index.get((assay, cell), {})

    def _h7_per_rung(self, job, row, n, mu, defined, vr_pr, size):
        """Headline 7 at every populated rung of the target's cell and assay, and the two-bound pass
        flag (PI ruling 31). The prediction NB(n, mu) is for the target's depth D; against a pair (a, b)
        it is thinned to a's depth (mu x D_a / D) and b is depth-matched to a by `variance_ratio`. A
        rung's ratio is the harmonic mean of its pairs' pooled ratios."""
        per = {"pseudoreplicate": vr_pr}
        why_rung = {}
        if defined and not self.external:
            D = float(row.get("depth_reads") or row.get("depth_fragments") or "nan")
            for rung, pairs in sorted(self._rung_pairs(job["assay"], job["cell"]).items()):
                vals, why = [], []
                for a, b in pairs:
                    ra, rb = self._row(a), self._row(b)
                    Da = float(ra.get("depth_reads") or ra.get("depth_fragments") or "nan")
                    Db = float(rb.get("depth_reads") or rb.get("depth_fragments") or "nan")
                    if not (np.isfinite(D) and Da > 0 and Db > 0):
                        why.append(f"{a}:{b}: a depth is missing")
                        continue
                    xa, xb = (np.concatenate([self._ds_read(m, c, s, self.rb) for c, s in self.regions])
                              .astype(np.float64) for m in (a, b))
                    if xa.size != size:
                        why.append(f"{a}:{b}: the pair covers other bins than the target")
                        continue
                    v = Mx.variance_ratio(n, mu * Da / D, xa, xb, depth_ratio_b=Da / Db,
                                          seed=zlib.crc32(f"h7:{a}:{b}".encode()))["pooled"]
                    if not _undef(v) and v > 0:
                        vals.append(float(v))
                    else:
                        why.append(f"{a}:{b}: " + (_why(v) if _undef(v) else f"ratio {v}"))
                per[rung] = (float(1.0 / np.mean(1.0 / np.array(vals))) if vals else
                             Mx.Undefined(f"no pair of rung {rung} gave a defined ratio"))
                if not vals:
                    why_rung[rung] = f"no pair of rung {rung} gave a defined ratio: " + "; ".join(why)
        lo, hi = per.get("pseudoreplicate"), per.get(H7_UPPER_RUNG["imputation"])
        if _undef(lo) or _undef(hi):
            why = ("no pseudoreplicate ratio" if _undef(lo) else
                   f"rung {H7_UPPER_RUNG['imputation']} not populated for this cell and assay")
            ok = Mx.Undefined(why)
        else:
            ok = float(lo >= 1.0 and hi <= 1.0)
        out = {"variance_ratio_per_rung": per, "variance_ratio_pass": ok}
        if getattr(self, "addon", False):          # OXe: the reason text of every Undefined ratio
            reasons = {g: why_rung.get(g) or _why(v) for g, v in per.items() if _undef(v)}
            up = H7_UPPER_RUNG["imputation"]
            if up not in per:
                reasons[up] = (f"rung {up} not populated for this cell and assay" if defined
                               else "the predictor is undefined on this target")
            out["variance_ratio_per_rung_reason"] = reasons
        return out

    def _h7_metric(self, recs, scorable, require_all=False):
        """Headline 7 block: the old scalar (the pseudoreplicate ratio, now read as the lower-bound
        check), plus `per_rung` (one metric block per rung), `pass_rate` (share of targets that pass
        both bounds) and `per_target`."""
        nb, sd = self.n_boot, self.seed
        out = metric(recs, _mean_of("variance_ratio"), scorable, nb, sd, require_all=require_all)
        out["description"] = H7_DESCRIPTION
        rungs = sorted({k for r in recs for k in (r.get("variance_ratio_per_rung") or {})},
                       key=REPLICATE_RUNGS.index)

        def rung_fn(rung):
            def fn(rs):
                return _mean_of("_v")([{"_v": (r.get("variance_ratio_per_rung") or {}).get(
                    rung, Mx.Undefined(f"rung {rung} not populated"))} for r in rs])
            return fn
        out["per_rung"] = {g: metric(recs, rung_fn(g), scorable, nb, sd) for g in rungs}
        out["pass_rate"] = metric(recs, _mean_of("variance_ratio_pass"), scorable, nb, sd)
        out["upper_bound_rung"] = dict(H7_UPPER_RUNG)
        out["per_target"] = {r["target"]: Scorer._h7_target(self, r) for r in recs}  # duck-typed callers (tests)
        if getattr(self, "addon", False):
            up = H7_UPPER_RUNG["imputation"]
            out["n_undefined_upper_bound"] = sum(
                1 for r in recs if _undef((r.get("variance_ratio_per_rung") or {}).get(up)))
        return out

    def _h7_target(self, r) -> dict:
        """Headline 7's per_target entry of one record."""
        e = {"per_rung": {g: _j(v) for g, v in (r.get("variance_ratio_per_rung") or {}).items()},
             "pass": _j(r.get("variance_ratio_pass")), "reason": _why(r.get("variance_ratio_pass"))
             if _undef(r.get("variance_ratio_pass")) else ""}
        if getattr(self, "addon", False):
            e["per_rung_reason"] = dict(r.get("variance_ratio_per_rung_reason") or {})
        return e

    @staticmethod
    def _h1_target(r) -> dict:
        """Headline 1's (counts_log1p) per_target entry of one record."""
        return {"assay": r["assay"], "cell": r["cell"], "level": _j(r["level"]),
                "E_sp": _j(r["E_sp"]), "V_sp": _j(r["V_sp"]), "N": _j(r["N"]),
                "N_log1p_bias_sim": _j(r.get("N_log1p_bias_sim")),
                "depth_reads": r.get("depth_reads"), "has_halves": r["has_halves"],
                "recovered": _j(r["recovered"])}

    # -------------------------------------------------------------- imputation
    def _imputation_group(self, jobs, regime):
        """Per-target records of one (regime, assay) group, and the assay-level shared/specific."""
        # SM: the position-average fits of this group keep only its target cells' own means, and
        # live only while the group is open (they were held for every region of the assay)
        cells = {self.ds.rows[j["target"]]["cell"] for j in jobs}   # the window's meta cell
        self._pa_cache.clear()
        self._pa_keep_cells = cells
        try:
            return self._imputation_group_body(jobs, regime)
        finally:
            self._pa_cache.clear()
            self._pa_keep_cells = None
            if self._cells_ahead is not None:   # run(): drop control rates no later group reads
                for j in jobs:
                    self._cells_ahead[self.ds.rows[j["target"]]["cell"]] -= 1
                self._pa_ctl_rate = {k: v for k, v in self._pa_ctl_rate.items()
                                     if self._cells_ahead[k[1]] > 0}
            _trim_heap()

    def _imputation_group_body(self, jobs, regime):
        from onion_eval import error_budget as EB
        recs, arrays = [], []
        for job in jobs:
            A = self._job_arrays(job, ("marginal_nb", "position_average"))
            n, mu, y = A["main.n"], A["main.mu"], A["y"]
            row = self._row(job["target"])
            halves = self._halves_ok(row)
            r = {"target": job["target"], "assay": job["assay"], "cell": job["cell"],
                 "has_halves": halves}
            no_halves = Mx.Undefined("no pseudoreplicate halves for this target ("
                                     + ("--no-halves mode" if self.no_halves else
                                        "has_pseudoreps != 1 or a store: path") + ")")
            defined = bool(np.isfinite(n).all() and np.isfinite(mu).all() and (mu > 0).all()
                           and (n > 0).all())
            pa_ok = bool(np.isfinite(A["position_average.mu"]).all()
                         and np.isfinite(A["position_average.n"]).all())
            nan = Mx.Undefined(EXTERNAL_REASON if self.external else
                               "the predictor is undefined on this target (NaN prediction)")
            if self.main == "position_average":
                pa_c = Mx.crps_split(A["position_average.n"], A["position_average.mu"], y)
            elif pa_ok:                # the skill needs only the reference's CRPS (same estimator)
                from candi.bench.distributional import nb_crps_mean
                pa_c = {"crps": nb_crps_mean(A["position_average.n"], A["position_average.mu"], y),
                        "oracle_scaled": float("nan")}
            else:
                pa_c = {k: Mx.Undefined("position average undefined") for k in ("crps", "oracle_scaled")}
            m_c = (pa_c if self.main == "position_average" else Mx.crps_split(n, mu, y)) if defined else {k: nan for k in ("crps", "oracle_scaled", "scale_error")}
            r.update({"crps": m_c["crps"], "oracle_scaled": m_c["oracle_scaled"],
                      "scale_error": m_c["scale_error"], "crps_pa": pa_c["crps"],
                      "skill": (float(pa_c["crps"] - m_c["crps"]) if not (_undef(pa_c["crps"]) or _undef(m_c["crps"]))
                                else Mx.Undefined("CRPS undefined for the model or the position average"))})
            strata = {POOLED: np.ones(y.size, bool), **self.strata}
            r["pit"] = {k: ((pit_curve(n[m], mu[m], y[m]), int(m.sum())) if defined else None)
                        for k, m in strata.items() if m.any()}
            mn, mm = A["marginal_nb.n"], A["marginal_nb.mu"]
            r["pit_marginal"] = ((pit_curve(mn, mm, y), y.size)
                                 if np.isfinite(mn).all() and np.isfinite(mm).all() else None)
            if self.deviance:              # t371
                from onion_eval import deviance as DV
                r["dev"] = (DV.target_terms(y, mu, n, mu_ref=A["position_average.mu"],
                                            n_marg=mn, mu_marg=mm)
                            if defined and pa_ok and np.isfinite(mn).all() and np.isfinite(mm).all()
                            else None)
            f = _half_shares(row) if halves else (0.5, 0.5)
            vrd = None
            if not halves:
                vr = no_halves
            else:                  # the prediction thinned to pr1's share; pr2 matched to pr1's depth
                vrd = (Mx.variance_ratio(n, f[0] * mu, A["pr1"], A["pr2"], self.strata or None,
                                         depth_ratio_b=f[0] / f[1]) if defined else None)
                vr = vrd["pooled"] if defined else nan
            r["variance_ratio"] = vr
            # E5: the pooled numerator and denominator (H7_ROBUST_KEY's ratio of means)
            r["variance_ratio_means"] = ((vrd["pred_var_mean"], vrd["rep_var_mean"])
                                         if vrd is not None and not _undef(vr) else None)
            r.update(self._h7_per_rung(job, row, n, mu, defined, vr, y.size))
            # headline 1 / 2 in counts_log1p: prediction is the NB mean at the target's own C'
            ts = Mx.to_space(y, SPACE)
            h1 = h2 = None
            dr = row.get("depth_reads") or row.get("depth_fragments")
            r["depth_reads"] = float(dr) if dr else None
            if halves:             # each half rescaled to the target's depth by 1 / its read share
                h1, h2 = (Mx.to_space(A[h], SPACE, rescale=1.0 / fh) for h, fh in zip(("pr1", "pr2"), f))
                r["N"] = Mx.noise_floor(h1, h2, ts, shares=f)
                r["N_log1p_bias_sim"] = Mx.noise_floor_log1p_bias(
                    y, f, seed=zlib.crc32(f"nfb:{job['target']}".encode()))
            else:
                r["N"] = no_halves
                r["N_log1p_bias_sim"] = no_halves
            ps = Mx.to_space(mu, SPACE) if defined else None
            a_s = Mx.to_space(A["position_average.mu"], SPACE) if pa_ok else None
            r["r_spec"] = (Mx.r_spec(ts, ps, a_s) if (defined and pa_ok)
                           else Mx.Undefined("prediction or training average undefined"))
            sig = self._signal_target(job, n, mu, A, defined, pa_ok)
            if self.dump_dir is not None:
                self._dump_target(job, regime, n, mu, A, defined, sig)
            r.update(sig.pop("record"))
            arrays.append({"defined": defined, "truth": ts, "pred": ps, "h1": h1, "h2": h2, "shares": f,
                           "n": n, "mu": mu, "y": y, "target": job["target"], **sig})
            recs.append(r)
            self.suff[f"crps/{regime}/{job['target']}"] = np.array(
                [_nan_if_none(m_c["crps"]), _nan_if_none(m_c["oracle_scaled"]),
                 _nan_if_none(pa_c["crps"]), y.size], np.float64)
            # SM: drop this target's other vectors before the next target's are built
            del A, a_s, sig
            _trim_heap()
        # assay-level shared / specific split (headline 1) and error budget, over defined targets;
        # a target without halves joins the shared estimate (it needs no N) but not headline 1
        # OXe: a flagged (evaluation-only) target stays out of the assay-level split, the error
        # budget and the signal space, so its EIC targets keep their values
        ok = [i for i, a in enumerate(arrays) if a["defined"] and recs[i]["target"] not in self.flagged]
        assay = jobs[0]["assay"]
        for i, r in enumerate(recs):
            for k in ("E_sp", "V_sp", "level"):
                r[k] = Mx.Undefined(FLAGGED_REASON if r["target"] in self.flagged else
                                    "the predictor is undefined on this target")
            r["budget"] = None
        if ok:
            T = np.stack([arrays[i]["truth"] for i in ok])
            P = np.stack([arrays[i]["pred"] for i in ok])
            cells = np.array([recs[i]["cell"] for i in ok])
            N = None if self.no_halves else np.array([recs[i]["N"] for i in ok], np.float64)
            ss = Mx.shared_specific(T, P, cells, N)
            for j, i in enumerate(ok):
                reason = ss["reason"][j]
                for k in ("E_sp", "V_sp", "level"):
                    v = ss[k][j]
                    recs[i][k] = Mx.Undefined(reason) if (reason and k != "level") else float(v)
            for nm in ("V", "P", "C", "E"):
                for part in ("sh", "sp"):
                    self.suff[f"gram/{regime}/{assay}/{nm}_{part}_by_level"] = ss["by_level"][f"{nm}_{part}"]
            eb = ok if self.no_halves else [i for i in ok if recs[i]["has_halves"]]
            if eb:
                nbl = (None if self.no_halves else
                       EB.noise_share_from_halves(np.stack([arrays[i]["h1"] for i in eb]),
                                                  np.stack([arrays[i]["h2"] for i in eb]),
                                                  shares=np.array([arrays[i]["shares"] for i in eb])))
                bud = EB.error_budget(np.stack([arrays[i]["truth"] for i in eb]),
                                      np.stack([arrays[i]["pred"] for i in eb]),
                                      np.array([recs[i]["cell"] for i in eb]), noise_by_level=nbl)
                for i in eb:
                    recs[i]["budget"] = {k: bud[k] for k in BUDGET_KEYS}
            self._signal_group(recs, arrays, ok, regime, assay)
        elif self.external:            # no count prediction; the signal comes from the override
            self._signal_group(recs, arrays, list(range(len(recs))), regime, assay)
        elif self.flagged:
            for r in recs:
                for pre in self._sig_prefixes():
                    r[f"{pre}E_sp"] = r[f"{pre}V_sp"] = r[f"{pre}level"] = Mx.Undefined(
                        FLAGGED_REASON if r["target"] in self.flagged else
                        "the predictor is undefined on this target")
        else:
            for r in recs:
                for pre in self._sig_prefixes():
                    r[f"{pre}E_sp"] = r[f"{pre}V_sp"] = r[f"{pre}level"] = Mx.Undefined(
                        "the predictor is undefined on this target")
        ef = self._explained_per_layer(jobs[0]["assay"], arrays)
        for r in recs:
            r["recovered"] = recovered_fn(no_floor=self.no_halves)([r])
            r["_explained_per_layer"] = ef
            for k, v in r["pit"].items():
                if v is not None:
                    self.suff[f"pit/{regime}/{r['target']}/{k}"] = np.append(v[0], v[1])
        return recs

    # -------------------------------------------------------------- explained fraction per layer
    def _explained_per_layer(self, assay, arrays) -> dict:
        """Explained fraction per layer of one assay (PI ruling 32; reported only, never a selection
        input; `layers.explained_table`, `onion total variance.md` explained-per-layer).

        Filled where the two members of a pair both have a prediction: an other_experiment or
        other_cell_type pair of `pairs.tsv` whose two sides are both imputation targets of this regime.
        The members of a pair within one experiment (isogenic, anisogenic) are never predicted; for an
        imputed target they get the same inputs (the cell's other assays) and covariates up to depth, so
        their prediction difference is 0 at the common depth and their captured part is 0
        (`zero_by_shared_inputs`); their pair value comes from their reads. Layers reported: experiment
        (other_experiment over isogenic) and cell type (over anisogenic + other_experiment - isogenic, or
        the fallback that `layers.lower_terms` names)."""
        from onion_eval import layers as LY
        if self.external:
            return {"rows": [], "reason": EXTERNAL_REASON}
        pred = {a["target"]: a for a in arrays if a["defined"]}
        self._rung_pairs(assay, "")                                 # builds the index
        seen, pairs = set(), []
        for (ass, _), by in self._rung_pair_index.items():
            if ass != assay:
                continue
            for rung, lst in by.items():
                if rung not in EXPLAINED_RUNGS:
                    continue
                for a, b in lst:
                    if (rung, a, b) not in seen:
                        seen.add((rung, a, b))
                        pairs.append((rung, a, b))
        outer = [p for p in pairs if p[0] in EXPLAINED_OUTER and p[1] in pred and p[2] in pred]
        if not outer:
            return {"rows": [], "zero_by_shared_inputs": list(EXPLAINED_ZERO), "reason":
                    "no other_experiment or other_cell_type pair with a prediction for both members"}
        cells = {self._row(m)["cell"] for _, a, b in outer for m in (a, b)}
        inner = [p for p in pairs if p[0] in EXPLAINED_ZERO and self._row(p[1])["cell"] in cells]

        def depth(m):
            row = self._row(m)
            return float(row.get("depth_reads") or row.get("depth_fragments") or "nan")

        used = outer + inner
        D = min(min(depth(a), depth(b)) for _, a, b in used)

        def counts(m):
            if m in pred:
                return pred[m]["y"]
            return np.concatenate([self._ds_read(m, c, s_, self.rb) for c, s_ in self.regions]).astype(np.float64)

        recs = []
        for rung, a, b in used:
            xa, xb = counts(a), counts(b)
            if rung in EXPLAINED_OUTER:
                ea, eb = (LY.predicted_layer_mean(pred[m]["n"], pred[m]["mu"], D / depth(m)) for m in (a, b))
            else:
                ea = eb = np.zeros(xa.size)
            got = LY.pair_explained(xa, xb, ea, eb, depth(a), depth(b), depth=D,
                                    seed=zlib.crc32(f"ef:{rung}:{a}:{b}".encode()))
            recs.append(dict(rung=rung, cell=self._row(a)["cell"], captured=got["captured"],
                             pair_value=got["pair_value"]))
        rows = [r for r in LY.explained_table(recs, n_boot=self.n_boot, seed=self.seed)
                if r["rung"] in EXPLAINED_OUTER]
        return {"rows": [{k: (_j(v) if isinstance(v, float) else v) for k, v in r.items()} for r in rows],
                "depth": D, "zero_by_shared_inputs": list(EXPLAINED_ZERO), "reason": ""}

    # -------------------------------------------------------------- signal space (X2)
    def _signal_target(self, job, n, mu, A, defined, pa_ok):
        """Signal-space records of one target, once per NB-to-signal mode (SIGNAL_PREFIX): the
        headline `expectation` under `sig_*`, the `plug_in` variant under `sig_pi_*` (ruling 20)."""
        pc = self.lambda_source == "predicted_control"
        self._dump_ctl = None        # AGd: the control of the headline signal, for the dump only

        def undef(reason):
            u = Mx.Undefined(reason)
            rec = {"lambda_source": None, "lambda_reason": reason}
            for pre in self._sig_prefixes():
                rec.update({f"{pre}N": u, f"{pre}r_spec": u})
            if pc:
                rec.update({"lambda_source" + PREDICTED_CONTROL: None,
                            "lambda_reason" + PREDICTED_CONTROL: reason})
            return {"record": rec}
        if self.sig is None:
            return undef(self.sig_reason)
        row, fl_src, fl_why = self._sig_row(self._row(job["target"]))
        ps_files, why = self._signal_files(row)
        if ps_files is None:
            return undef(why)
        import h5py
        files = {}
        for nm, p in ps_files.items():
            with h5py.File(p, "r") as f:
                files[nm] = np.concatenate([np.asarray(f[c][s:s + self.rb], np.float64)
                                            for c, s in self.regions])
        ts = Mx.to_space(files["signal"], "signal_arcsinh")
        h1 = Mx.to_space(files["pr1_signal"], "signal_arcsinh")
        h2 = Mx.to_space(files["pr2_signal"], "signal_arcsinh")
        N = Mx.noise_floor(h1, h2, ts, 2.0)
        kw = dict(ds=self.ds, regions=self.regions, rb=self.rb, dnase_route=self.dnase_route,
                  pileup=self.signal_pileup, dependence=self.signal_box_dependence)
        # E2 review: the box spread is zero-padded past each region end; the reach bins at both
        # ends of every region are masked from the vector metrics (r_spec) of the signal space
        reach = 0
        if not self.external and self.signal_pileup == "box_d":
            try:
                bd = self.sig.box_d_of(row)
            except ValueError:
                bd = None
            reach = self.sig.box_reach(bd) if bd else 0
        edge_keep = (self.sig.edge_keep(len(self.regions), self.rb, reach) if reach else None)
        rec = {"lambda_source": None, "lambda_reason": ""}
        if self.signal_pileup == "box_d" and not self.external:    # inbin records stay as before
            rec.update(signal_edge_bins=reach,
                       signal_edge_bins_masked=0 if edge_keep is None else int((~edge_keep).sum()))
        if fl_src is not None:
            rec.update(fraglen_source=fl_src, fraglen_reason=fl_why,
                       fraglen_bp=row.get("frag_len") or "",
                       fraglen_kind=self._fraglen_kind(row["measurement_id"], fl_src))
        out = {}
        variants = [(mode, pre, row) for mode, pre in SIGNAL_PREFIX.items()]
        if pc:    # the predicted-control route: the observed control is ignored (SC)
            variants.append(("expectation", PC_PREFIX, dict(row, control_measurement_id="")))
        a_by_mode = {}
        for mode, pre, row_v in variants:
            src, lam_reason, ps, pa_reason = None, "", None, ""
            if self.external and pre == SIGNAL_PREFIX["expectation"]:
                ps = self._override_signal(row)
                src = "external_entry"
            elif self.external:
                lam_reason = EXTERNAL_PLUG_IN_REASON
            elif pre == PC_PREFIX and A.get("main.ctl_mu") is None:
                lam_reason = ("the predictor gives no control prediction (predict_control off, or "
                              "a training-free baseline)")
            elif defined:
                ctl, avg = A.get("main.ctl_mu"), False
                if (ctl is None and pre != PC_PREFIX and self.main == "position_average"
                        and self.lambda_source != "observed_control"
                        and A.get("position_average.ctl_mu") is not None):
                    ctl, avg = A["position_average.ctl_mu"], True     # F4
                if pre == SIGNAL_PREFIX["expectation"]:
                    self._dump_ctl = ctl
                try:
                    sp, src = self.sig.signal_from_nb(n, mu, row_v, predicted_control=ctl,
                                                      mode=mode, **kw)
                    src = TRAINING_AVERAGE_CONTROL if avg else src
                    ps = Mx.to_space(np.asarray(sp, np.float64), "signal_arcsinh")
                except (ValueError, KeyError) as e:
                    lam_reason = f"no signal from the prediction: {e}"
            else:
                lam_reason = "the predictor is undefined on this target"
            if mode in a_by_mode:         # the predicted-control route reuses the training average
                a_s, pa_reason = a_by_mode[mode]
            else:
                a_s = None
                if pa_ok:
                    actl = A.get("position_average.ctl_mu")     # F4: None unless no observed control
                    try:
                        sa, _ = self.sig.signal_from_nb(A["position_average.n"], A["position_average.mu"],
                                                        row, predicted_control=actl, mode=mode, **kw)
                        a_s = Mx.to_space(np.asarray(sa, np.float64), "signal_arcsinh")
                        if actl is not None:
                            rec["lambda_source_training_average"] = TRAINING_AVERAGE_CONTROL
                    except (ValueError, KeyError) as e:
                        a_s, pa_reason = None, f"no signal from the position average: {e}"
                a_by_mode[mode] = (a_s, pa_reason)
            if ps is not None and a_s is not None:
                rs = Mx.r_spec(ts, ps, a_s, mask=edge_keep)
            else:
                rs = Mx.Undefined(lam_reason or (pa_reason if pa_ok else "position average undefined"))
            rec.update({f"{pre}N": N, f"{pre}r_spec": rs})
            if pre == SIGNAL_PREFIX["expectation"]:
                rec.update(lambda_source=src, lambda_reason=lam_reason)
            elif pre == PC_PREFIX:
                rec.update({"lambda_source" + PREDICTED_CONTROL: src,
                            "lambda_reason" + PREDICTED_CONTROL: lam_reason})
            out.update({f"{pre}truth": ts, f"{pre}pred": ps})
        return {"record": rec, **out}

    def _override_signal(self, row) -> np.ndarray:
        """The external entry's signal (raw units, like signal.h5) of one target over the eval
        regions, in the scorer's order, mapped to signal_arcsinh."""
        got = self.signal_override(row, list(self.regions))
        if isinstance(got, (list, tuple)):        # one array per region
            sig = np.concatenate([np.asarray(p, np.float32).reshape(-1) for p in got])
        else:                                     # the regions end to end
            sig = np.asarray(got, np.float32).reshape(-1)
        want = len(self.regions) * self.rb
        if sig.shape != (want,):
            raise ValueError(f"signal_override for {row['measurement_id']}: {sig.shape[0]} bins, "
                             f"want {len(self.regions)} regions x {self.rb}")
        if not np.isfinite(sig).all():
            raise ValueError(f"signal_override for {row['measurement_id']}: non-finite values")
        return Mx.to_space(sig.astype(np.float64), "signal_arcsinh")

    def _signal_group(self, recs, arrays, ok, regime, assay):
        for pre in self._sig_prefixes():
            for r in recs:
                r[f"{pre}E_sp"] = r[f"{pre}V_sp"] = r[f"{pre}level"] = Mx.Undefined(
                    "the predictor is undefined on this target")
            if self.sig is None or any(arrays[i].get(f"{pre}pred") is None for i in ok):
                rkey = "lambda_reason" + (PREDICTED_CONTROL if pre == PC_PREFIX else "")
                reasons = sorted({recs[i].get(rkey) or "" for i in ok} - {""})
                if self.external and pre != SIGNAL_PREFIX["expectation"]:
                    reasons = [EXTERNAL_PLUG_IN_REASON]
                reason = self.sig_reason or ("; ".join(reasons) if reasons
                                             else "signal prediction or truth missing")
                for r in recs:
                    r[f"{pre}E_sp"] = r[f"{pre}V_sp"] = r[f"{pre}level"] = Mx.Undefined(reason)
                continue
            T = np.stack([arrays[i][f"{pre}truth"] for i in ok])
            P = np.stack([arrays[i][f"{pre}pred"] for i in ok])
            ss = Mx.shared_specific(T, P, np.array([recs[i]["cell"] for i in ok]),
                                    np.array([recs[i][f"{pre}N"] for i in ok], np.float64))
            for j, i in enumerate(ok):
                for k in ("E_sp", "V_sp"):
                    recs[i][f"{pre}{k}"] = (Mx.Undefined(ss["reason"][j]) if ss["reason"][j]
                                            else float(ss[k][j]))
                recs[i][f"{pre}level"] = float(ss["level"][j])  # finding 15: signal-space level

    # -------------------------------------------------------------- pairs
    def _pair_record(self, job):
        ext = self._ref_terms[_pair_key(job)] if self._ref_terms is not None else {}
        A = self._job_arrays(job, () if (ext and not self.deviance)
                             else ("depth_only_scaling", "pseudoreplicate_floor"))
        y = A["y"]
        out = {k: job.get(k) for k in ("pair_id", "assay", "cell", "knob", "never_trained",
                                       "subset_pair", "rung", "source", "target")}
        from candi.bench.distributional import crps_eval, oracle_scale, p_from_mu
        Rp = len(self.pair_region_idx)
        nan_rows = np.full(Rp, np.nan)
        reg = {"bins": np.full(Rp, float(self.rb))}
        for nm, key, rk in (("main", "crps_model", "crps_sum_model"),
                            ("depth_only_scaling", "crps_depth_only", "crps_sum_depth_only"),
                            ("pseudoreplicate_floor", "crps_floor", "crps_sum_floor")):
            if nm in ext:              # SP2b: the reference's own CRPS and per-region sums
                crps, size, sums = ext[nm]
                if size != y.size:
                    raise ScoreRefused(f"--refs-from: pair {_pair_key(job)} has {size} bins in the "
                                       f"{nm} reference, {y.size} here")
                reg[rk] = sums
                if np.isnan(crps):
                    out[key] = out[key + "_oracle_scaled"] = Mx.Undefined(
                        f"{nm} undefined on this pair")
                else:
                    out[key], out[key + "_oracle_scaled"] = crps, None
                continue
            n, mu = A[f"{nm}.n"], A[f"{nm}.mu"]
            reg[rk] = nan_rows
            if np.isfinite(n).all() and np.isfinite(mu).all():
                # SF0: the per-bin CRPS once, then its mean and its per-region sums. These are the
                # calls of Mx.crps_split (model: _clean, nb_crps_mean, oracle_scale) and of
                # nb_crps_mean (references), so every value is the one they return.
                if nm == "main":       # the oracle split is quoted for the model's CRPS only
                    d, _, _ = Mx._clean({"n": n, "mu": mu, "y": y}, ("y",), None)
                    v = crps_eval(None, 0)(d["n"], p_from_mu(d["n"], d["mu"]), d["y"])
                    out[key] = float(np.mean(v))
                    out[key + "_oracle_scaled"] = float(oracle_scale(
                        d["mu"], d["n"], d["y"], crps_approx=None, crps_seed=0)["crps_oracle_scaled"])
                else:                  # same estimator as crps_split's crps (closed form)
                    v = crps_eval(None, 0)(n, p_from_mu(n, mu), y)
                    out[key] = float(np.mean(v))
                    out[key + "_oracle_scaled"] = None
                if np.size(v) == Rp * self.rb:
                    reg[rk] = np.asarray(v, np.float64).reshape(Rp, self.rb).sum(axis=1)
                del v
            else:
                out[key] = out[key + "_oracle_scaled"] = Mx.Undefined(f"{nm} undefined on this pair")
        mu = A["main.mu"]
        if self.deviance:                  # t371: model, depth-only and pr1 -> pr2 on pr2
            from onion_eval import deviance as DV
            dm, fm = A["depth_only_scaling.mu"], A["pseudoreplicate_floor.mu"]
            out["dev"] = (DV.pair_terms(y, mu, dm, fm)
                          if all(np.isfinite(v).all() for v in (mu, dm, fm)) else None)
        out["pred_total"] = float(mu.sum()) if np.isfinite(mu).all() else float("nan")
        out["source_total"] = float(A["x"].sum())
        out["log2_depth_ratio"] = A["log2r"]
        reg["pred_total"] = (mu.reshape(Rp, self.rb).sum(axis=1) if np.isfinite(mu).all()
                             else nan_rows)
        reg["source_total"] = np.asarray(A["x"], np.float64).reshape(Rp, self.rb).sum(axis=1)
        # the pair's metadata, so that a reader (pair_regions_check) can rebuild the pair records
        reg["log2_depth_ratio"] = float(out["log2_depth_ratio"])
        for k in PAIR_META_STR:
            reg[k] = "" if out.get(k) is None else str(out.get(k))
        for k in PAIR_META_INT:
            reg[k] = int(out.get(k) or 0)
        self.pair_regional[_pair_key(job)] = reg
        self.suff[f"pair/{job.get('pair_id') or job['source'] + '>' + job['target']}"] = np.array(
            [_nan_if_none(out["crps_model"]), _nan_if_none(out["crps_depth_only"]),
             _nan_if_none(out["crps_floor"]), y.size], np.float64)
        del A, y, mu
        _trim_heap()
        return out

    def _same_view_record(self, job):
        """CM: the main predictor's CRPS on one same-view job (`same_view_jobs`), with its sums per
        pair region (`crps_sum_model`, [Rp]); the estimator of `_pair_record`'s main branch. Writes
        nothing to suffstats or pairs_per_region (default outputs unchanged)."""
        A = self._job_arrays(job, ())
        y, n, mu = A["y"], A["main.n"], A["main.mu"]
        from candi.bench.distributional import crps_eval, p_from_mu
        Rp = len(self.pair_region_idx)
        out = {k: job.get(k) for k in ("pair_id", "assay", "cell", "target")}
        out["bins"] = int(y.size)
        out["crps_sum_model"] = np.full(Rp, np.nan)
        if np.isfinite(n).all() and np.isfinite(mu).all():
            d, _, _ = Mx._clean({"n": n, "mu": mu, "y": y}, ("y",), None)
            v = crps_eval(None, 0)(d["n"], p_from_mu(d["n"], d["mu"]), d["y"])
            out["crps_model_same_view"] = float(np.mean(v))
            if np.size(v) == Rp * self.rb:
                out["crps_sum_model"] = np.asarray(v, np.float64).reshape(Rp, self.rb).sum(axis=1)
            del v
        else:
            out["crps_model_same_view"] = Mx.Undefined("main undefined on this same-view pair")
        del A, y, n, mu
        _trim_heap()
        return out

    # -------------------------------------------------------------- guardrail
    def _guard_model(self):
        """The model as the guardrail calls it: CPU batches in, on the scoring device inside."""
        m, dev = self.model_pred.model, self.device
        if str(dev) == "cpu":
            return m
        return lambda b: m({k: (v.to(dev) if torch.is_tensor(v) else v) for k, v in b.items()})

    def _copy_leak(self):
        if self.store is not None:     # SP2b: the predict phase ran the guardrail with the model
            return self.store.guardrail()
        if self.model is None:
            return {"hidden_input_max_abs_change": None, "unavailable_input_max_abs_change": None,
                    "same_view_copy_gain": None, "same_view_copy_gain_flag": None,
                    "copy_leak_pass": None, "same_view_copy_gain_spread_ok": None,
                    "part1_wiring_pass": None,
                    "reason": "not applicable: a training-free baseline reads no hidden input"}
        from onion_eval import guardrail as G
        global _MODEL_RAN
        _MODEL_RAN = True                        # SP2b: the guardrail runs the model
        GAIN_THRESHOLD, gate_on = G.GAIN_THRESHOLD, bool(G.GATE_ON_COPY_GAIN)
        per_seed, n_win, n_pool, n_targets = [], 0, 0, []
        for s in self.guardrail_seeds:
            ds = self._OnionDataset(self.tables, self.split, self.cfg, seed=s)
            items, n_pool = guardrail_items(ds, self.guardrail_windows, s, self.flagged)
            n_targets.append(len({it["targets"][0] for it in items}))
            wins = [ds.item_window(it) for it in items]
            n_win = len(wins)
            batches = [self.C.collate(wins[i:i + self.bs]) for i in range(0, len(wins), self.bs)]
            per_seed.append(G.copy_leak(self._guard_model(), batches, seed=s))
        if not per_seed:
            return {"copy_leak_pass": None, "same_view_copy_gain_spread_ok": None,
                    "part1_wiring_pass": None, "same_view_copy_gain_flag": None,
                    "gate_on_copy_gain": gate_on, "reason": "no mask seed"}
        rel = [_j(r["same_view_copy_gain_relative"]) for r in per_seed]
        fin = [v for v in rel if v is not None]
        spread = (max(fin) - min(fin)) if len(fin) >= 2 else None
        lim = SPREAD_MAX_FRACTION * GAIN_THRESHOLD
        spread_ok = bool(spread is not None and len(fin) == len(rel) and spread <= lim)
        flags = [bool(v is not None and v > GAIN_THRESHOLD) for v in rel]
        part1 = all(r["part1_wiring_pass"] is True for r in per_seed)
        why = [] if part1 else ["part 1 failed on a mask seed: perturbing hidden bins or "
                                "unavailable tracks moved an output, or no hidden bin was checked"]
        if gate_on and not spread_ok:
            why.append(f"the relative gain moved {spread} across mask seeds (limit {lim:g}); score "
                       f"with more --guardrail-windows" if spread is not None else
                       "the relative gain is undefined on a mask seed, or fewer than 2 mask seeds")

        def mx(k):
            v = [_j(r[k]) for r in per_seed]
            return None if any(x is None for x in v) else max(v)
        return {
            "hidden_input_max_abs_change": mx("hidden_input_max_abs_change"),
            "unavailable_input_max_abs_change": mx("unavailable_input_max_abs_change"),
            "same_view_copy_gain": mx("same_view_copy_gain"),
            "same_view_copy_gain_relative": mx("same_view_copy_gain_relative"),
            "copy_leak_pass": all(r["copy_leak_pass"] is True for r in per_seed),
            "part1_wiring_pass": part1,
            "gate_on_copy_gain": gate_on,
            "copy_leak_pass_by_mask_seed": [bool(r["copy_leak_pass"]) for r in per_seed],
            "hidden_input_max_abs_change_by_mask_seed": [_j(r["hidden_input_max_abs_change"])
                                                         for r in per_seed],
            "unavailable_input_max_abs_change_by_mask_seed": [
                _j(r["unavailable_input_max_abs_change"]) for r in per_seed],
            "same_view_copy_gain_relative_by_mask_seed": rel,
            "same_view_copy_gain_relative_spread": spread,
            "same_view_copy_gain_flag": any(flags),
            "same_view_copy_gain_flag_by_mask_seed": flags,
            "same_view_copy_gain_spread_ok": spread_ok,
            "same_view_copy_gain_spread_limit_relative": lim,
            "same_view_copy_gain_threshold_relative": GAIN_THRESHOLD,
            "mask_seeds": list(self.guardrail_seeds), "n_windows_per_seed": n_win,
            "window_draw": GUARD_DRAW, "n_reconstruction_items": n_pool,
            "n_targets_by_mask_seed": n_targets,
            "reason": "; ".join(why),
        }

    # -------------------------------------------------------------- run
    # -------------------------------------------------------------- SM: staging to local disk
    def _stage(self, imp, cor, rep, ctl, threads: int = 8) -> dict:
        """Copy the h5 files this scoring reads to `self.stage_dir` and point the rows at the copies
        (as `minicandi/train.py --stage-dir`; Nibi NFS: 0.21 s per open, ~9 ms per region read).
        counts.h5 of every measurement read (training tracks of the scored assays and controls,
        targets, inputs, pair sides, observed controls, replicate-ladder pair members); pr1.h5 and
        pr2.h5 of targets and pair sides; the three signal files of imputation targets. Every other
        file of a staged directory is a symlink to the original, so any read still works. The
        copies are byte copies (size-checked), so every value read is the same."""
        from concurrent.futures import ThreadPoolExecutor
        import shutil
        t0 = time.time()
        rows = self.ds.rows
        want = defaultdict(set)                  # measurement -> file names to copy
        assays = {j["assay"] for j in imp + ctl}
        for (_, a), m in sorted(self.ds.train_base.items()):
            if a in assays or a == CONTROL:
                want[m].add("counts.h5")
        for j in imp + ctl:
            want[j["target"]] |= {"counts.h5", "pr1.h5", "pr2.h5", "signal.h5", "pr1_signal.h5",
                                  "pr2_signal.h5"}
            for m in j.get("inputs", []):
                want[m].add("counts.h5")
        for j in cor + rep:
            for m in (j["source"], j["target"]):
                want[m] |= {"counts.h5", "pr1.h5", "pr2.h5"}
        for j in imp + ctl + cor + rep:
            c = (rows[j["target"]].get("control_measurement_id") or "").strip()
            if c in rows:
                want[c].add("counts.h5")
        self._rung_pairs("", "")
        for by in self._rung_pair_index.values():
            for lst in by.values():
                for a, b in lst:
                    want[a].add("counts.h5")
                    want[b].add("counts.h5")
        root = Path(self.stage_dir)
        dirs = {}                                # source dir -> staged dir
        copies = {}
        for m in sorted(want):
            path = rows[m]["counts_path"]
            if not path.startswith("h5:"):
                continue
            src = Path(path[3:]).parent
            dst = root / src.name
            if dirs.setdefault(src, dst) != dst or sum(1 for v in dirs.values() if v == dst) > 1:
                raise ValueError(f"--stage-dir: two source directories map to {dst}")
            for nm in want[m]:
                if (src / nm).is_file():
                    copies[dst / nm] = src / nm

        def copy(item):
            dst, src = item
            st = src.stat()
            size = st.st_size
            # SP2b (review of SF0): a staged copy is reused only when its size AND its modification
            # time equal the source's (each copy takes the source's mtime); else it is copied fresh
            if not (dst.is_file() and dst.stat().st_size == size
                    and dst.stat().st_mtime_ns == st.st_mtime_ns):
                dst.parent.mkdir(parents=True, exist_ok=True)
                tmp = dst.with_name(dst.name + ".part")
                shutil.copyfile(src, tmp)
                if tmp.stat().st_size != size:
                    raise OSError(f"--stage-dir: short copy of {src}")
                os.utime(tmp, ns=(st.st_atime_ns, st.st_mtime_ns))
                os.replace(tmp, dst)
            for f in (src, dst):     # the copy's page cache counts against the job's memory
                _drop_cache(f)
            return size

        with ThreadPoolExecutor(max_workers=max(1, int(threads))) as pool:
            nbytes = sum(pool.map(copy, sorted(copies.items())))
        for src, dst in dirs.items():               # every other file: a link to the original
            dst.mkdir(parents=True, exist_ok=True)
            for f in src.iterdir():
                d = dst / f.name
                if not d.exists() and not d.is_symlink():
                    d.symlink_to(f)
        for row in rows.values():
            path = row["counts_path"]
            if path.startswith("h5:") and Path(path[3:]).parent in dirs:
                row["counts_path"] = "h5:" + str(dirs[Path(path[3:]).parent] / Path(path[3:]).name)
        self.ds._close_all()
        self._region, self._rc = None, {}
        info = {"files": len(copies), "directories": len(dirs), "bytes": int(nbytes),
                "seconds": round(time.time() - t0, 1)}
        self.log(f"score: staged {info['files']} files ({info['bytes'] / 1e9:.1f} GB) of "
                 f"{info['directories']} measurements to {root} in {info['seconds']} s")
        return info

    # -------------------------------------------------------------- SP2b: the metric phase's inputs
    def _open_store(self) -> None:
        """Open the prediction store for this scoring (pinned interface M): the requests are built
        as the predict command builds them; the store must have been made for the same run, eval
        set, tables and request list (`PredictionStore.complete` refuses otherwise; `git_sha` is
        never compared) and must be complete."""
        from onion_eval import predict_store as P
        reqs = P.requests(self)
        st = P.PredictionStore.for_scorer(self.pred_store_dir, self, run=self.store_run)
        if not st.complete(reqs):
            raise ScoreRefused(f"{self.pred_store_dir}: the prediction store is not complete (a "
                               f"shard or a request is missing); run the predict jobs first")
        info = st.info
        if int(info.get("region_bins", -1)) != self.rb:
            raise ScoreRefused(f"{self.pred_store_dir}: region_bins {info.get('region_bins')} != "
                               f"{self.rb}")
        # SP2b: the checkpoint the store was predicted from. A store of an older kit has no hash:
        # accepted with a warning (recorded as null); a hash that differs from the run's is refused
        have = info.get(P.CKPT_KEY)
        want = P.ckpt_sha256(self.store_run)
        if have is None:
            self.log(f"score: WARNING: {self.pred_store_dir} records no checkpoint hash (a store of "
                     f"an older kit); not checked against the run's checkpoint")
        elif want is not None and have != want:
            raise ScoreRefused(f"{self.pred_store_dir}: the prediction store was made from another "
                               f"checkpoint (ckpt_sha256 {have[:12]} != {want[:12]} of "
                               f"{self.store_run}); predict again")
        self.store_ckpt_sha256 = have
        # E5: a store of foreign-covariate forwards is read only by the same foreign mode and seed,
        # and a normal store only without the switch (the request lists are the same)
        st_fc = info.get(FOREIGN_KEY)
        want_fc = None if self.foreign is None else {"mode": self.foreign["mode"],
                                                     "seed": self.foreign["seed"]}
        if st_fc != want_fc:
            raise ScoreRefused(f"{self.pred_store_dir}: the prediction store holds forwards with "
                               f"foreign covariates {st_fc}, this scoring wants {want_fc}")
        # mix-and-match: a store of native-depth forwards only for a native-depth scoring
        st_id, want_id = info.get(INPUT_DEPTH_KEY), self.input_depth_at_scoring
        if st_id != want_id:
            raise ScoreRefused(f"{self.pred_store_dir}: the prediction store holds forwards with "
                               f"input depth at scoring {st_id}, this scoring wants {want_id}")
        self.store, self.store_info = st, info
        self._store_regions = {r["key"]: {ri: k for k, ri in enumerate(r["region_indices"])}
                               for r in reqs}
        self.log(f"score: prediction store {self.pred_store_dir}: {len(reqs)} requests, device "
                 f"{info.get('device')}, infer_batch {info.get('infer_batch')}")

    def _load_refs(self) -> None:
        """Read the pair reference terms from `refs_from` (pinned interface M): per pair the CRPS of
        depth-only scaling (from its own baseline scoring) and of the floor (from its), with their
        per-region sums. Refused unless each baseline was scored on the same eval set (hash), the
        same tables, the same lambda source and the same pair regions, and holds every pair. A
        baseline of scorer version 1 is a valid reference (a baseline has no forward)."""
        ev_sha = sha256_file(self.evalset_path)
        _, cor, rep, _ = self.jobs()
        keys = [_pair_key(j) for j in cor + rep]
        terms = {k: {} for k in keys}
        refs = {"dir": str(self.refs_from.resolve())}
        for name, sub in REFS_FROM_DIRS.items():
            d = self.refs_from / sub
            short = "depth_only" if name == "depth_only_scaling" else "floor"
            need = ("scores.json", "suffstats.npz") + (("pairs_per_region.npz",) if keys else ())
            for f in need:
                if not (d / f).is_file():
                    raise ScoreRefused(f"--refs-from: {d / f} missing")
            s = json.loads((d / "scores.json").read_text(encoding="utf-8"))
            bad = []
            if s.get("predictor") != name:
                bad.append(f"predictor {s.get('predictor')!r}")
            if s.get("evalset_sha256") != ev_sha:
                bad.append("evalset_sha256")
            if s.get("tables_sha256") != self.tables_sha256:
                bad.append("tables_sha256")
            ls = s.get("lambda_source_option", "auto")
            if ls != self.lambda_source:
                bad.append(f"lambda source {ls!r} != {self.lambda_source!r}")
            if s.get("split", "val") != self.split:
                bad.append("split")
            n_pr = s.get("pair_regions_n", s.get("n_regions"))
            if n_pr != len(self.pair_region_idx):
                bad.append(f"pair_regions_n {n_pr} != {len(self.pair_region_idx)}")
            sums, row = None, {}
            if keys:
                with np.load(d / "pairs_per_region.npz", allow_pickle=False) as z:
                    if [int(i) for i in z["region_indices"]] != list(self.pair_region_idx):
                        bad.append("pair regions (region_indices of pairs_per_region.npz)")
                    row = {str(k): i for i, k in enumerate(z["pair_ids"])}
                    sums = np.asarray(z[f"crps_sum_{short}"], np.float64)
            if bad:
                raise ScoreRefused(f"--refs-from {d}: a reference of another scoring ("
                                   + "; ".join(bad) + ")")
            refs[f"sha256_{short}"] = sha256_file(d / "suffstats.npz")
            if not keys:
                continue
            col = 1 if name == "depth_only_scaling" else 2      # suffstats pair/<key> columns
            with np.load(d / "suffstats.npz", allow_pickle=False) as z:
                missing = [k for k in keys if f"pair/{k}" not in z.files or k not in row]
                if missing:
                    raise ScoreRefused(f"--refs-from {d}: {len(missing)} pairs of this scoring are "
                                       f"not in the reference (first: {missing[0]})")
                for k in keys:
                    v = np.asarray(z[f"pair/{k}"], np.float64)
                    terms[k][name] = (float(v[col]), int(v[3]), sums[row[k]].copy())
        self.refs, self._ref_terms = refs, terms
        self.log(f"score: reference terms of {len(keys)} pairs from {self.refs_from}")

    def _pair_not_applicable(self, a, b) -> str:
        """SF0 (Amendment 8, section A): why a replicate pair (a, b) can be no model-side pair job,
        or ''. The model reads a's half and predicts b's half in one window, and a window holds one
        cell (`OnionDataset.window`); an evaluation-only row is never a model input (RoleError).
        Metric 7 per rung, the explained fraction and the layers still read such a pair from the
        counts."""
        from minicandi.dataset import EVALONLY
        ra, rb = self.ds.rows[a], self.ds.rows[b]
        if ra["cell"] != rb["cell"]:
            return ("the two members are in different cells (a model window holds one cell; the "
                    "pair is the cell-type layer, read from the counts by metric 7 and the layers)")
        if ra.get("in_eic") == EVALONLY:
            return "the source is an evaluation-only track, never a model input"
        return ""

    def jobs(self, drop_defective=True):
        """(imputation, correction, replicate, control) jobs of this scoring. `drop_defective`
        (crux t403): leave out every job that reads a row of `defective_rows.tsv` and set
        `self.dropped_defective`; the prediction store builds its requests with False, so a store
        holds the forwards of every job and one made before a list change stays valid."""
        meas = self.ds.rows
        imp = [dict(t, kind="imputation") for t in self.ev["imputation_targets"]
               if t["split"] == self.split]
        ctl = [dict(t, kind="imputation", regime="control")
               for t in self.ev.get("control_targets", []) if t["split"] == self.split]
        for t in imp + ctl:
            t.setdefault("assay", meas[t["target"]]["assay"])
            t.setdefault("cell", meas[t["target"]]["cell"])
        bad_ctl = [t["target"] for t in imp if t["assay"] == CONTROL]
        if bad_ctl:
            raise ValueError(f"control tracks listed as imputation targets: {bad_ctl[:3]} "
                             f"(rebuild the eval set)")
        cor = [dict(p, kind="correction") for p in self.ev["correction_pairs"]
               if p["split"] == self.split]
        for p in cor:
            p.setdefault("assay", meas[p["target"]]["assay"])
            p.setdefault("cell", meas[p["target"]]["cell"])
        rep = []
        na, na_why = {}, {}
        want = set(self.ev.get("replicate_pairs") or [])
        if want:
            from onion_eval.evalset import read_tsv
            for p in read_tsv(self.tables / "pairs.tsv"):
                if (p["pair_id"] in want and p["split"] == self.split and p["rung"] in REPLICATE_RUNGS
                        and p["a"] != p["b"]
                        and all(has_halves(meas.get(m, {})) for m in (p["a"], p["b"]))):
                    why = self._pair_not_applicable(p["a"], p["b"])
                    if why:                    # SF0, Amendment 8 section A: no model-side pair job
                        na[p["rung"]] = na.get(p["rung"], 0) + 1
                        na_why.setdefault(p["rung"], set()).add(why)
                        continue
                    rep.append({"kind": "replicate", "source": p["a"], "target": p["b"],
                                "pair_id": p["pair_id"], "rung": p["rung"], "assay": p["assay"],
                                "cell": p["cell"], "never_trained": int(p["never_trained"] or 0),
                                "subset_pair": int(p["subset_pair"] or 0),
                                "knob": p.get("knobs_differing", "")})
        if self.no_halves or self.external:   # every pair reads halves; a pair is count-space
            cor, rep = [], []
            na, na_why = {}, {}
        #: SF0: replicate pairs that are no model task, per rung, with the reasons
        self.pairs_not_applicable = (dict(sorted(na.items()), reasons={
            g: "; ".join(sorted(w)) for g, w in sorted(na_why.items())}) if na else {})
        # DT, Log "FOR E7a": a pair whose two sides can share reads is never scored
        self.n_pairs_not_read_disjoint = sum(1 for p in cor if p.get("read_disjoint", 1) == 0)
        cor = [p for p in cor if p.get("read_disjoint", 1) != 0]
        for j in imp + ctl + cor + rep:
            for m in [j["target"]] + j.get("inputs", []) + ([j["source"]] if "source" in j else []):
                if m not in meas:
                    raise KeyError(f"measurement {m!r} not in measurements.tsv")
                if meas[m]["in_eic"] == "blind" and self.split != "blind":
                    raise PermissionError(f"{m} is a blind track; blind rows are scored only on "
                                          f"--split blind --allow-blind")
                self.ds.check_row(m)
        if not self.predict_control:
            ctl = []
        if drop_defective:
            imp, cor, rep, ctl = self._drop_defective(imp, cor, rep, ctl)
        return imp, cor, rep, ctl

    def _drop_defective(self, imp, cor, rep, ctl):
        """crux t403: the jobs without those that read a listed row, and `self.dropped_defective`
        (the scores.json block; empty when the list touches none of this scoring's jobs). A row is
        dropped only when the file these tables record for it (measurements.tsv `sha256`) is a
        listed one: a rebuilt row keeps its id but not its hash."""
        rows = DF.load()
        ids = DF.defective_ids(rows, {m: (r.get("sha256") or "").strip()
                                      for m, r in self.ds.rows.items()}) if rows else set()
        self.dropped_defective = {}
        if not ids:
            return imp, cor, rep, ctl
        n, kept = {}, []
        for kind, js in (("imputation", imp), ("correction", cor), ("replicate", rep),
                         ("control", ctl)):
            k = [j for j in js if not ids.intersection(_job_rows(j))]
            n[kind] = len(js) - len(k)
            kept.append(k)
        if not any(n.values()) and not evalset_touches_defective(self.ev, ids, self.split):
            return imp, cor, rep, ctl
        sc = self.ev.get("scorable", {})
        emptied = {}
        for kind, before, after in (("imputation", imp, kept[0]), ("correction", cor, kept[1])):
            had = {j["assay"] for j in before if kind == "correction" or
                   j.get("regime", "leave_one_assay_out") == "leave_one_assay_out"}
            has = {j["assay"] for j in after if kind == "correction" or
                   j.get("regime", "leave_one_assay_out") == "leave_one_assay_out"}
            lost = sorted(a for a in had - has if a in set(sc.get(kind, [])))
            if lost:
                emptied[kind] = lost
        self.dropped_defective = {
            "path": str(DF.PATH), "sha256": DF.sha256(), "n_dropped": n,
            "defective_ids": sorted(ids),
            "rule": ("jobs that read a listed file are not scored (a row whose id and counts.h5 "
                     "sha256 in these tables are listed): an imputation or control target whose "
                     "target or an input is listed, a correction or replicate pair with a listed "
                     "member (crux t403)"),
            "scorable_assays_without_jobs": emptied}
        if any(n.values()):
            self.log(f"score: dropped jobs that read a defective row ({DF.PATH.name}): "
                     + ", ".join(f"{k} {v}" for k, v in n.items())
                     + (f"; scorable assays left with no job: {emptied}" if emptied else ""))
        return tuple(kept)

    # -------------------------------------------------------------- SM: worker processes
    def _parallel(self, group_list, pairs, same_view=()) -> dict:
        """Run every imputation group and every pair in `self.workers` forked processes. Each task
        returns its records and the suffstats, timing and dump-metadata entries it wrote; run()
        merges them in the serial order, so scores.json, suffstats.npz and tracks.json are the
        serial ones. Each task is the serial code on the same inputs (numpy only for a baseline;
        only training-free predictors run here), so every float is the serial one. Call it from a
        process that has not run multi-threaded torch work before (score.py's command line): forked
        workers inherit a started GNU OpenMP pool and can hang in it."""
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        global _WORKER
        if _MODEL_RAN:     # SP2b: GNU OpenMP state from a model forward hangs forked workers
            raise RuntimeError("--workers > 1 after a model forward ran in this process: forked "
                               "workers would hang (OpenMP); run the scoring in a fresh process "
                               "(score.py, as score.sh does) or with workers=1")
        self._rung_pairs("", "")                 # build the index once, before the fork
        self.ds._close_all()                     # no h5 handle crosses the fork
        self._region, self._rc = None, {}
        tasks = [("group", regime, jobs) for regime, _, jobs in group_list] + [
            ("pair", None, j) for j in pairs] + [("same_view", None, j) for j in same_view]
        _WORKER = (self, tasks)
        try:
            ctx = mp.get_context("fork")
            # SP2b (review of SF0): a pool executor, so a killed worker raises BrokenProcessPool
            # (multiprocessing.Pool waited for it until the walltime); results in task order
            with ProcessPoolExecutor(self.workers, mp_context=ctx, initializer=_worker_init) as pool:
                res, t0, ng = [], time.time(), len(group_list)
                for i, r in enumerate(pool.map(_worker_task, range(len(tasks)), chunksize=1)):
                    res.append(r)                # progress: arrivals are in task order
                    if i + 1 == ng or (i + 1 > ng and (i + 1 - ng) % 200 == 0) or i + 1 == len(tasks):
                        self.log(f"score: workers done {min(i + 1, ng)}/{ng} groups, "
                                 f"{max(0, i + 1 - ng)}/{len(tasks) - ng} pairs, "
                                 f"{time.time() - t0:.0f} s")
        finally:
            _WORKER = None
        try:                                     # resident peaks (Linux ru_maxrss is in KiB)
            import resource
            kib = 2 ** 20 if sys.platform.startswith("linux") else 2 ** 30
            self.log(f"score: peak resident memory: parent "
                     f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / kib:.2f} GiB, largest "
                     f"worker {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / kib:.2f} GiB")
        except (ImportError, OSError):
            pass
        ng, npr = len(group_list), len(pairs)
        return {"groups": res[:ng], "pairs": res[ng:ng + npr], "same_view": res[ng + npr:]}

    def _merge_result(self, r):
        """Fold one worker result into this scorer, in the serial order; returns its records."""
        out, suff, timing, dump_meta, regional = r
        self.suff.update(suff)
        self.pair_regional.update(regional)
        for k, v in timing.items():
            self.timing[k] += v
        for regime, m in dump_meta.items():
            mine = self._dump_meta.setdefault(regime, {k: type(v)() for k, v in m.items()})
            for k, v in m.items():
                if isinstance(v, list):
                    mine.setdefault(k, []).extend(v)
                else:
                    mine.setdefault(k, {}).update(v)
        return out

    def run_pairs_only(self) -> dict:
        """SF0 `--pairs-only`: the pair jobs of a full scoring (the same marginal fit, staging, pair
        regions, workers and pair records), their metrics, and the records; no item is scored."""
        t0 = time.time()
        imp, cor, rep, ctl = self.jobs()
        sc = self.ev.get("scorable", {})
        self._open_inputs()
        if self.stage_dir is not None:
            self.stage_info = self._stage(imp, cor, rep, ctl)
        self.marg = self._fit_marginal({j["assay"] for j in imp + ctl})
        _trim_heap()
        self._pair_keep = {self.ds.rows[j["target"]]["cell"] for j in cor + rep}
        self.pair_order = [_pair_key(j) for j in cor + rep]
        if self.workers > 1:
            par = self._parallel([], cor + rep)
            self._pa_cache.clear()
            self._pa_keep_cells = self._pair_keep
            try:
                outs = [self._merge_result(r) for r in par["pairs"]]
            finally:
                self._pa_cache.clear()
                self._pa_keep_cells = None
        else:
            self._pa_cache.clear()
            self._pa_keep_cells = self._pair_keep
            try:
                outs = [self._pair_record(j) for j in cor + rep]
            finally:
                self._pa_cache.clear()
                self._pa_keep_cells = None
        cor_recs, rep_recs = outs[:len(cor)], outs[len(cor):]

        def jrec(r):
            return {k: (_j(v) if isinstance(v, float) else v) for k, v in r.items()}
        res = pair_metrics_from_records(cor_recs, rep_recs, sc, self.n_boot, self.seed,
                                        not_applicable=self.pairs_not_applicable)
        res.update({"scorer_version": SCORER_VERSION, "pairs_only": True, "predictor": self.main,
                    "split": self.split, "evalset": str(self.evalset_path),
                    "evalset_sha256": sha256_file(self.evalset_path),
                    "tables_sha256": self.tables_sha256, "n_pairs": len(cor_recs),
                    "n_replicate_pairs": len(rep_recs), "pair_regions_n": len(self.pair_region_idx),
                    "pair_jobs_not_applicable": self.pairs_not_applicable,
                    "correction_pair_records": [jrec(r) for r in cor_recs],
                    "replicate_pair_records": [jrec(r) for r in rep_recs],
                    "wall_seconds": round(time.time() - t0, 1)})
        if self.dropped_defective:                # crux t403: only when the list touches the jobs
            res[DEFECTIVE_KEY] = self.dropped_defective
        if self.foreign is not None:              # E5: keys only with the switch
            res[FOREIGN_KEY] = self.foreign_block(
                {"in": [j["source"] for j in cor + rep], "out": [j["target"] for j in cor + rep]})
        self._two_phase_keys(res)
        return res

    def _open_inputs(self) -> None:
        """SP2b: the metric phase's store and reference terms (no-op on the legacy path)."""
        if self.pred_store_dir is not None and self.store is None:
            self._open_store()
        if self.refs_from is not None and self._ref_terms is None:
            self._load_refs()

    def _two_phase_keys(self, scores: dict) -> None:
        """SP2b (pinned interface M): the keys of a metric-phase output; the predictions' device
        and inference batch are the store's. On the legacy model path: `scorer_settings` only (the
        device and batch of the forwards; TF32 off), so the comparability keys see the device. A
        baseline (no model) writes neither."""
        fc = {} if self.foreign is None else {FOREIGN_KEY: self.foreign["mode"],
                                              "foreign_seed": self.foreign["seed"]}
        if self.input_depth_at_scoring is not None:   # mix-and-match: keys only with the switch
            fc[INPUT_DEPTH_KEY] = self.input_depth_at_scoring
            scores[INPUT_DEPTH_KEY] = self.input_depth_at_scoring
        if self.store is None:
            if isinstance(self.model_pred, ModelPredictor):
                scores["scorer_settings"] = {"device": str(self.device), "infer_batch": self.tile_bs,
                                             "tf32": False, "amp": False, "phase": "legacy", **fc}
            return
        info = self.store_info
        scores["scorer_version"] = SCORER_VERSION_TWO_PHASE
        scores["scorer_settings"] = {"device": info.get("device"), "infer_batch": info.get(
            "infer_batch"), "tf32": info.get("tf32"), "amp": info.get("amp"), "phase": "metrics", **fc}
        scores["pair_regions_n"] = len(self.pair_region_idx)
        scores["refs"] = (dict(self.refs) if self.refs is not None else
                          {"dir": None, "computed_in_run": True})
        scores["pred_store"] = {"dir": str(self.pred_store_dir.resolve()),
                                "ckpt_sha256": self.store_ckpt_sha256}
        if "device" in scores:
            scores["device"] = info.get("device")
        if "infer_batch" in scores:
            scores["infer_batch"] = info.get("infer_batch")

    def run(self) -> dict:
        t0 = time.time()
        if self.dump_dir is not None and self.split == "blind" and not self._dump_ledgered:
            raise ScoreRefused("--dump-signal on the blind split: only inside a blind pass that "
                               "the ledger records (score())")
        imp, cor, rep, ctl = self.jobs()
        sc = self.ev.get("scorable", {})
        sc_imp, sc_cor = sc.get("imputation", []), sc.get("correction", [])
        self._open_inputs()
        if self.stage_dir is not None:
            ts = time.perf_counter()
            self.stage_info = self._stage(imp, cor, rep, ctl)
            self.timing["stage"] += time.perf_counter() - ts
        tq = time.perf_counter()
        self.marg = self._fit_marginal({j["assay"] for j in imp + ctl})
        self.timing["fit_marginal"] += time.perf_counter() - tq
        _trim_heap()
        from collections import Counter
        self._cells_ahead = Counter(self.ds.rows[j["target"]]["cell"] for j in imp + ctl)
        group_list = []                          # (regime, assay, jobs) in the serial order
        for regime in REGIMES + ("control",):
            groups = defaultdict(list)
            for j in (ctl if regime == "control" else imp):
                if j["regime"] == regime:
                    groups[j["assay"]].append(j)
            group_list += [(regime, a, groups[a]) for a in sorted(groups)]
        self._pair_keep = {self.ds.rows[j["target"]]["cell"] for j in cor + rep}
        self.pair_order = [_pair_key(j) for j in cor + rep]
        sv = same_view_jobs(cor) if self.same_view else []      # CM: empty by default
        par = None
        if self.workers > 1:
            tp = time.perf_counter()
            self.log(f"score: {len(group_list)} groups and {len(cor) + len(rep)} pairs on "
                     f"{self.workers} worker processes"
                     + (f" (+ {len(sv)} same-view pairs)" if sv else ""))
            par = self._parallel(group_list, cor + rep, sv)
            self.timing["workers_wall"] += time.perf_counter() - tp
        scores = {}
        recs_by_regime, flagged_by_regime = {}, {}
        for regime in REGIMES + ("control",):
            recs = []
            for gi, (rg, a, gjobs) in enumerate(group_list):
                if rg != regime:
                    continue
                self.log(f"score: {regime} {a}: {len(gjobs)} targets")
                tq = time.perf_counter()
                if par is None:
                    recs += self._imputation_group(gjobs, regime)
                else:
                    recs += self._merge_result(par["groups"][gi])
                self.timing["targets_total"] += time.perf_counter() - tq
            self._pa_cache.clear()
            flagged_by_regime[regime] = [r for r in recs if r["target"] in self.flagged]
            recs_by_regime[regime] = [r for r in recs if r["target"] not in self.flagged]
        if self.dump_dir is not None:
            self._dump_finish()
        main_recs = recs_by_regime["leave_one_assay_out"]
        ta = time.perf_counter()
        scores.update(self._imputation_metrics(main_recs, sc_imp, require_all=True))
        if self.addon:
            self._add_flagged(scores, flagged_by_regime["leave_one_assay_out"])
        scores["accessibility_only"] = self._imputation_metrics(
            recs_by_regime["accessibility_only"], sc_imp)
        scores["accessibility_only"]["regime"] = "accessibility_only"
        if ctl:
            pc = self._imputation_metrics(recs_by_regime["control"], [CONTROL])
            pc["regime"] = "control"
            pc["n_targets"] = len(recs_by_regime["control"])
            scores["predicted_control"] = pc
        else:
            scores["predicted_control"] = {"n_targets": 0, "reason": (
                "predict_control is off or the predictor is a training-free baseline"
                if not self.predict_control else "no control target in this split")}
        self.timing["assembly"] += time.perf_counter() - ta
        self.log(f"score: {len(cor)} correction pairs, {len(rep)} replicate pairs")
        tq = time.perf_counter()
        # SM: with main position_average, pair windows read the position-average fits too; they
        # keep only the pair cells' own means and are dropped after the pair phase
        self._pa_cache.clear()
        self._pa_keep_cells = self._pair_keep
        try:
            if par is None:
                cor_recs = [self._pair_record(j) for j in cor]
                rep_recs = [self._pair_record(j) for j in rep]
                sv_recs = [self._same_view_record(j) for j in sv]
            else:
                outs = [self._merge_result(r) for r in par["pairs"]]
                cor_recs, rep_recs = outs[:len(cor)], outs[len(cor):]
                sv_recs = [self._merge_result(r) for r in par["same_view"]]
        finally:
            self._pa_cache.clear()
            self._pa_keep_cells = None
        self.timing["pairs_total"] += time.perf_counter() - tq
        ta = time.perf_counter()
        scores.update(pair_metrics_from_records(cor_recs, rep_recs, sc, self.n_boot, self.seed,
                                                not_applicable=self.pairs_not_applicable))
        if self.addon:                           # close-out D2: key only on an add-on score
            scores[ADDON_PAIR_CLASS_KEY] = other_experiment_pair_class_block(rep_recs)
        if self.deviance:                        # t371: key only with the switch
            scores["deviance"] = deviance_block(main_recs, cor_recs, sc_imp, sc_cor,
                                                self.n_boot, self.seed)
        if self.same_view:                       # CM: keys only with the switch
            self.same_view_records = sv_recs
            scores[CORRECTION_ONLY_KEY] = correction_only_block(cor_recs, sv_recs)
        self.timing["assembly"] += time.perf_counter() - ta
        tg = time.perf_counter()
        scores["copy_leak"] = self._copy_leak()
        self.timing["guardrail"] += time.perf_counter() - tg
        if self.external:
            for k in list(scores):
                if k.startswith(("correction_", "subset_pairs_", "depth_law_")):
                    scores[k] = metric([], None, sc_cor, undefined_reason=EXTERNAL_REASON)
            scores["correction_gap_closed_vs_depth_only_never_trained"].update(
                per_knob={}, n_pairs=0, denominator_relative_by_assay={})
            scores["replicate_pair_gap_closed_vs_depth_only"] = {"per_rung": {},
                                                                 "reason": EXTERNAL_REASON}
        if self.no_halves:
            imp_t = Mx.Undefined("--no-halves mode: headline 1 has no noise floor and is not a "
                                 "selection term")
        elif self.external:
            imp_t = Mx.Undefined(EXTERNAL_REASON)
        else:
            imp_t = scores["specific_variance_recovered_above_noise"][SPACE]["macro"]
        cor_m = scores["correction_gap_closed_vs_depth_only_never_trained"]
        cor_t = Mx.Undefined(EXTERNAL_REASON) if self.external else cor_m["macro"]
        h1_status = scores["specific_variance_recovered_above_noise"][SPACE]["per_assay_status"]
        if self.external:
            unc, unc_den = Mx.Undefined(EXTERNAL_REASON), None
        else:
            unc, unc_den = self._uncertainty(main_recs, sc_imp)
        comp = composite(imp_t, cor_t, unc)
        den_rel = [v for v in cor_m["denominator_relative_by_assay"].values() if v is not None]
        scores["selection"] = {
            "space": SPACE, "imputation_gap_closed": _j(imp_t),
            "correction_gap_closed": _j(cor_t), "uncertainty_gap_closed": _j(unc),
            "composite": _j(comp), "reason": _why(comp) if _undef(comp) else "",
            "composite_status": COMPOSITE_STATUS,          # E5: additive label; the value is unchanged
            "imputation_reason": _why(imp_t) if _undef(imp_t) else "",
            "uncertainty_reason": _why(unc) if _undef(unc) else "",
            "correction_reason": cor_m.get("reason", "") if _undef(cor_t) else "",
            "imputation_term_definition": IMPUTATION_TERM_DEFINITION,
            "imputation_assays_in_term": sorted(
                a for a, v in h1_status.items() if v["in_imputation_term"]),
            "headline1_per_assay_status": h1_status,
            "denominators": {
                "uncertainty_marginal_pit_deviation": _j(unc_den),
                "correction_baseline_minus_floor_relative_min": (min(den_rel) if den_rel and len(
                    den_rel) == len(cor_m["denominator_relative_by_assay"]) else None),
                "correction_baseline_minus_floor_relative_by_assay":
                    cor_m["denominator_relative_by_assay"]}}
        n_wo = sum(1 for r in main_recs if not r["has_halves"])
        scores.update({"n_targets": len(main_recs), "n_pairs": len(cor_recs),
                       "n_targets_without_halves": n_wo,
                       "n_replicate_pairs": len(rep_recs), "regime": "leave_one_assay_out",
                       "split": self.split, "scorable": sc, "predictor": self.main,
                       "noise_floor": NOISE_FLOOR_NONE if self.no_halves else NOISE_FLOOR_HALVES,
                       "evalset": str(self.evalset_path), "evalset_sha256": sha256_file(self.evalset_path),
                       "tables": str(self.tables), "tables_sha256": self.tables_sha256,
                       "run_tables_sha256": self.run_tables_sha256,
                       "dnase_route": self.dnase_route, "signal_pileup": self.signal_pileup_record,
                       "signal_box_dependence": self.signal_dependence_record,
                       "baseline_fit_on": self.fit_on,
                       "n_regions": len(self.regions), "region_bins": self.rb,
                       "context_bins": self.L, "wall_seconds": round(time.time() - t0, 1),
                       "infer_batch": self.tile_bs, "region_cache": self.region_cache,
                       "timing_seconds": {k: round(v, 1) for k, v in sorted(self.timing.items())},
                       "torch_threads": torch.get_num_threads(), "device": str(self.device)})
        # SF0 (Amendment 8): the legacy path is scorer version 1; the other keys only when they apply
        scores["scorer_version"] = SCORER_VERSION
        if self.pairs_not_applicable:
            scores["pair_jobs_not_applicable"] = self.pairs_not_applicable
        if self.ev.get("pair_regions") is not None:
            scores["pair_regions_n"] = len(self.pair_region_idx)
        # FL: keys only with --fraglen-table, so a default scores.json is unchanged
        if self.fraglen is not None:
            lo, hi = self.sig.FRAGLEN_PLAUSIBLE_BP
            scores["fraglen_table"] = {
                "path": self.fraglen_path, "sha256": sha256_file(self.fraglen_path),
                "n_rows": len(self.fraglen),
                "n_dropped": sum(1 for e in self.fraglen.values() if e["drop_reason"]),
                "rule": (f"a ChIP-seq target with an empty frag_len uses the table's estimate "
                         f"when {lo} <= estimate <= {hi} bp (and, for an xcor estimate, its quality "
                         f"tag is not {self.sig.FRAGLEN_BAD_QUALITY_TAG}); a filled frag_len is "
                         f"never replaced"),
                "per_target_key": "fraglen_source under specific_variance_recovered_above_noise."
                                  "signal_arcsinh.per_target (table | estimated | none)"}
        # SC: keys only off the default, so a default scores.json is unchanged
        if self.lambda_source != "auto":
            scores["lambda_source_option"] = self.lambda_source
        if self.external:
            scores["signal_source"] = "external entry (signal_override)"
            scores["count_space_reason"] = EXTERNAL_REASON
        if self.n_pairs_not_read_disjoint:
            scores["correction_pairs_not_read_disjoint"] = self.n_pairs_not_read_disjoint
        if self.dropped_defective:                # crux t403: only when the list touches the jobs
            scores[DEFECTIVE_KEY] = self.dropped_defective
        if self.addon:
            fl = sorted(self.flagged)
            scores["addon"] = {
                "addon_of": self.ev["addon_of"], "addon_of_path": self.ev.get("addon_of_path", ""),
                "addon_of_tables_sha256": self.addon_of_tables_sha256,
                "evaluation_only_targets": fl, "n_evaluation_only_targets": len(fl),
                "note": "add-on score (Amendment 4): reported only; evaluation-only targets enter "
                        "explained_fraction_per_layer and per_target only, never a headline block, "
                        "a selection term or n_targets"}
        if self.foreign is not None:              # E5: keys only with the switch
            pj = cor + rep + sv
            scores[FOREIGN_KEY] = self.foreign_block({
                "in": [m for j in imp + ctl for m in j["inputs"]] + [j["source"] for j in pj],
                "out": [j["target"] for j in imp + ctl + pj]})
        self._two_phase_keys(scores)
        return scores

    def _add_flagged(self, scores, recs) -> None:
        """OXe: the evaluation-only targets' per_target entries (headline 1 in counts_log1p and
        headline 7), each marked `evaluation_only`; no aggregate reads them."""
        h1 = scores["specific_variance_recovered_above_noise"][SPACE]
        h7 = scores["predicted_over_replicate_variance"]
        for r in recs:
            h1.setdefault("per_target", {})[r["target"]] = dict(self._h1_target(r), evaluation_only=True)
            h7.setdefault("per_target", {})[r["target"]] = dict(self._h7_target(r), evaluation_only=True)

    # -------------------------------------------------------------- metric assembly
    def _imputation_metrics(self, recs, scorable, require_all=False) -> dict:
        nb, sd = self.n_boot, self.seed
        ra = require_all
        wo = sorted(r["target"] for r in recs if not r["has_halves"])
        if self.no_halves:
            h1 = metric(recs, None, scorable, undefined_reason=(
                f"--no-halves mode: no pseudoreplicate noise floor; headline 1 without a floor is "
                f"under {PILOT_H1_KEY} and is never a selection input"))
            pilot = metric(recs, recovered_fn(no_floor=True), scorable, nb, sd, require_all=ra)
        else:
            h1 = metric(recs, recovered_fn(), scorable, nb, sd, require_all=ra)
        h1["n_targets_without_halves"] = len(wo)
        h1["targets_without_halves"] = wo
        h1["per_target"] = {r["target"]: self._h1_target(r) for r in recs}
        h1s = metric(recs, recovered_fn("sig_"), scorable, nb, sd, require_all=ra)
        h1s["per_target"] = {r["target"]: {"assay": r["assay"], "cell": r["cell"],
                                           "level": _j(r["sig_level"]), "N": _j(r["sig_N"]),
                                           "lambda_source": r.get("lambda_source"),
                                           "lambda_reason": r.get("lambda_reason", ""),
                                           **({"lambda_source_training_average":
                                               r["lambda_source_training_average"]}
                                              if "lambda_source_training_average" in r else {}),
                                           **({k: r[k] for k in ("fraglen_source", "fraglen_bp",
                                                                 "fraglen_reason", "fraglen_kind")}
                                              if "fraglen_source" in r else {}),
                                           # E2 review: box_d only (inbin records unchanged)
                                           **({k: r[k] for k in ("signal_edge_bins",
                                                                 "signal_edge_bins_masked")}
                                              if "signal_edge_bins" in r else {})}
                             for r in recs}
        if self.fraglen is not None:      # FL: only with --fraglen-table
            srcs = {r["target"]: r["fraglen_source"] for r in recs if "fraglen_source" in r}
            h1s["fraglen_source_counts"] = {k: sum(v == k for v in srcs.values())
                                            for k in self.sig.FRAGLEN_SOURCES}
            h1s["fraglen_estimated_targets"] = sorted(t for t, v in srcs.items() if v == "estimated")
            kinds = [r.get("fraglen_kind") for r in recs if r.get("fraglen_source") == "estimated"]
            h1s["fraglen_kind_counts"] = {k: kinds.count(k) for k in FRAGLEN_KINDS}
        h1s["dnase_route"] = self.dnase_route
        h1s["signal_mode"] = "expectation"
        h1p = metric(recs, recovered_fn(SIGNAL_PREFIX["plug_in"]), scorable, nb, sd, require_all=ra)
        h1p["per_target"] = {r["target"]: {"assay": r["assay"], "cell": r["cell"],
                                           "level": _j(r["sig_pi_level"]), "N": _j(r["sig_pi_N"]),
                                           "lambda_source": r.get("lambda_source"),
                                           **({"lambda_source_training_average":
                                               r["lambda_source_training_average"]}
                                              if "lambda_source_training_average" in r else {})}
                             for r in recs}
        h1p["dnase_route"] = self.dnase_route
        h1p["signal_mode"] = "plug_in"

        def pit_fn(key):
            def fn(rs):
                cur = [r["pit"].get(key) for r in rs]
                if any(c is None for c in cur) and key == POOLED:
                    return Mx.Undefined("the predictor is undefined on a target")
                return pooled_pit_deviation([c for c in cur if c is not None])
            return fn

        def worst_fn(rs):
            if not self.strata:
                return Mx.Undefined("no region strata in the evalset")
            vals = [pit_fn(k)(rs) for k in self.strata]
            vals = [v for v in vals if not _undef(v)]
            return max(vals) if vals else Mx.Undefined("no stratum with bins")

        budget = {}
        per_assay_budget = {}
        by = defaultdict(list)
        for r in recs:
            if r.get("budget") is not None:
                by[r["assay"]].append(r["budget"])
        for a, bs in by.items():
            per_assay_budget[a] = {k: _j(bs[0][k]) for k in BUDGET_KEYS}
        for k in BUDGET_KEYS:
            vals = [per_assay_budget[a][k] for a in scorable if a in per_assay_budget]
            budget[k] = (float(np.mean(vals)) if vals and all(v is not None for v in vals)
                         and len(vals) == len([a for a in scorable if a in {r["assay"] for r in recs}])
                         else None)
        budget["per_assay"] = per_assay_budget
        out = {
            "specific_variance_recovered_above_noise": {SPACE: h1, "signal_arcsinh": h1s,
                                                        "signal_arcsinh" + PLUG_IN: h1p},
            "r_spec": {SPACE: metric(recs, _mean_of("r_spec"), scorable, nb, sd, require_all=ra),
                       "signal_arcsinh": metric(recs, _mean_of("sig_r_spec"), scorable, nb, sd,
                                                require_all=ra),
                       "signal_arcsinh" + PLUG_IN: metric(recs, _mean_of("sig_pi_r_spec"), scorable,
                                                          nb, sd, require_all=ra)},
            "count_crps_skill_vs_position_average": metric(recs, _mean_of("skill"), scorable, nb, sd,
                                                           require_all=ra),
            "count_crps": metric(recs, _mean_of("crps"), scorable, nb, sd, require_all=ra),
            "count_crps_oracle_scaled": metric(recs, _mean_of("oracle_scaled"), scorable, nb, sd,
                                               require_all=ra),
            "count_crps_scale_error": metric(recs, _mean_of("scale_error"), scorable, nb, sd,
                                             require_all=ra),
            "pit_deviation_pooled": metric(recs, pit_fn(POOLED), scorable, nb, sd, require_all=ra),
            "pit_deviation_worst_stratum": metric(recs, worst_fn, scorable, nb, sd, require_all=ra),
            "predicted_over_replicate_variance": self._h7_metric(recs, scorable, require_all=ra),
            # E5 (additive keys): every stratum's PIT deviation, and headline 7's robust aggregates
            PIT_STRATA_KEY: dict(
                {"description": PIT_STRATA_DESCRIPTION, "strata": list(self.strata),
                 "per_stratum": {k: metric(recs, pit_fn(k), scorable, nb, sd, require_all=ra)
                                 for k in self.strata}},
                **({} if self.strata else {"reason": "no region strata in the evalset"})),
            H7_ROBUST_KEY: {
                "description": H7_ROBUST_DESCRIPTION, "rung": "pseudoreplicate",
                "median_of_targets": metric(recs, _median_of("variance_ratio"), scorable, nb, sd,
                                            require_all=ra),
                "ratio_of_means": metric(recs, _ratio_of_means, scorable, nb, sd, require_all=ra)},
            "explained_fraction_per_layer": {
                "description": "reported only, never a selection input (PI ruling 32): per layer, the share of "
                               "the layer term that the prediction difference of the pair captures, "
                               "layers.explained_table",
                "per_assay": {r["assay"]: r["_explained_per_layer"] for r in recs
                              if r.get("_explained_per_layer") is not None}},
            "error_budget": budget,
        }
        if self.lambda_source == "predicted_control":
            sk = "signal_arcsinh" + PREDICTED_CONTROL
            h1pc = metric(recs, recovered_fn(PC_PREFIX), scorable, nb, sd, require_all=ra)
            h1pc["per_target"] = {r["target"]: {
                "assay": r["assay"], "cell": r["cell"], "level": _j(r[f"{PC_PREFIX}level"]),
                "N": _j(r[f"{PC_PREFIX}N"]),
                "lambda_source": r.get("lambda_source" + PREDICTED_CONTROL),
                "lambda_reason": r.get("lambda_reason" + PREDICTED_CONTROL, "")} for r in recs}
            h1pc["dnase_route"] = self.dnase_route
            h1pc["signal_mode"] = "expectation"
            h1pc["lambda_source_option"] = self.lambda_source
            out["specific_variance_recovered_above_noise"][sk] = h1pc
            out["r_spec"][sk] = metric(recs, _mean_of(f"{PC_PREFIX}r_spec"), scorable, nb, sd,
                                       require_all=ra)
        if self.no_halves:
            pilot["per_target"] = h1["per_target"]
            out[PILOT_H1_KEY] = pilot
        h1["per_assay_status"] = headline1_status(recs, scorable, pilot if self.no_halves else h1,
                                                  self.no_halves, in_composite=ra)
        if self.no_halves:
            pilot["per_assay_status"] = h1["per_assay_status"]
            unc, den = self._uncertainty_all(recs)
            out[PILOT_UNC_KEY] = {"value": _j(unc), "marginal_pit_deviation": _j(den),
                                  "assays": sorted({r["assay"] for r in recs}),
                                  "reason": _why(unc) if _undef(unc) else "",
                                  "note": "pilot only: the uncertainty term over every assay with a "
                                          "target (no scorable assay exists without halves); never "
                                          "a selection input"}
        if self.external:
            self._blank_count_space(out, recs, scorable)
        return out

    #: the count-space metrics of an imputation table (an external entry writes each undefined)
    COUNT_SPACE_KEYS = ("count_crps_skill_vs_position_average", "count_crps",
                        "count_crps_oracle_scaled", "count_crps_scale_error", "pit_deviation_pooled",
                        "pit_deviation_worst_stratum", "predicted_over_replicate_variance",
                        PIT_STRATA_KEY, H7_ROBUST_KEY)

    def _blank_count_space(self, out, recs, scorable) -> None:
        """External entry (XE): every count-space metric undefined with EXTERNAL_REASON."""
        def u():
            return metric(recs, None, scorable, undefined_reason=EXTERNAL_REASON)
        for k in self.COUNT_SPACE_KEYS:
            out[k] = u()
        h1 = u()
        h1.update(per_assay_status={}, per_target={}, n_targets_without_halves=0,
                  targets_without_halves=[])
        out["specific_variance_recovered_above_noise"][SPACE] = h1
        out["r_spec"][SPACE] = u()
        out["error_budget"] = {**{k: None for k in BUDGET_KEYS}, "per_assay": {},
                               "reason": EXTERNAL_REASON}
        for k in (PILOT_H1_KEY, PILOT_UNC_KEY):
            out.pop(k, None)

    def _uncertainty_all(self, recs):
        """The uncertainty term over every assay with a target (the pilot form, DEFECTS item 3)."""
        return self._uncertainty(recs, sorted({r["assay"] for r in recs}))

    def _uncertainty(self, recs, scorable):
        """(uncertainty term, its denominator = mean marginal-NB PIT deviation over the assays)."""
        by = defaultdict(list)
        for r in recs:
            if r["assay"] in scorable:
                by[r["assay"]].append(r)
        if not by:
            return Mx.Undefined("no scorable assay with a target"), None
        missing = sorted(set(scorable) - set(by))
        if missing:
            return Mx.Undefined("scorable assay with no target: " + ", ".join(missing)), None
        arm, marg = [], []
        for a, rs in sorted(by.items()):
            if any(r["pit"].get(POOLED) is None for r in rs):
                return Mx.Undefined(f"PIT undefined for the arm on {a}"), None
            if any(r["pit_marginal"] is None for r in rs):
                return Mx.Undefined(f"marginal NB undefined on {a}"), None
            arm.append(pooled_pit_deviation([r["pit"][POOLED] for r in rs]))
            marg.append(pooled_pit_deviation([r["pit_marginal"] for r in rs]))
        return Mx.uncertainty_gap_closed(arm, marg), float(np.mean(marg))

    def _correction_metrics(self, recs, scorable) -> dict:
        return _correction_metrics_of(recs, scorable, self.n_boot, self.seed)


FALLBACK_NONE_NEEDED = "none needed: defined, in the imputation term"
FALLBACK_NON_SCORABLE = ("none: non-scorable (PI ruling 4), so outside the macro and the composite; "
                         "reported apart")
FALLBACK_UNDEFINED = ("none: a scorable assay is undefined, so the macro and the composite's "
                      "imputation term are undefined (select_rule escalates)")
FALLBACK_PILOT = (f"pilot --no-halves: headline 1 with N = 0 under {PILOT_H1_KEY}; never a "
                  f"selection input")


def headline1_status(recs, scorable, h1m: dict, no_halves: bool, in_composite: bool) -> dict:
    """Per assay of one regime (DEFECTS item 5): whether the pseudoreplicate noise floor exists,
    whether headline 1 is defined (and why not), whether the assay is in the composite's imputation
    term, and the fallback used. `h1m` is the headline-1 metric dict the values come from (the
    pilot form in --no-halves mode). No fallback value is ever computed: there is none."""
    by = defaultdict(list)
    for r in recs:
        by[r["assay"]].append(r)
    vals = dict(h1m.get("per_assay") or {}, **(h1m.get("non_scorable_per_assay") or {}))
    reasons = h1m.get("per_assay_reason") or {}
    out = {}
    for a, rs in sorted(by.items()):
        n_floor = sum(1 for r in rs if r["has_halves"] and not _undef(r["N"]))
        defined = vals.get(a) is not None
        sc = a in set(scorable)
        if no_halves:
            fb = FALLBACK_PILOT
        elif not sc:
            fb = FALLBACK_NON_SCORABLE
        else:
            fb = FALLBACK_NONE_NEEDED if defined else FALLBACK_UNDEFINED
        why = "" if defined else reasons.get(a, "")
        if not defined and len(rs) < 2:
            why = (f"{len(rs)} validation target: the shared/specific split needs >= 2 targets of "
                   f"the assay" + (f" ({why})" if why else ""))
        out[a] = {"n_targets": len(rs), "n_targets_with_floor": n_floor,
                  "floor_exists": n_floor > 0 and not no_halves, "headline1_defined": defined,
                  "value": vals.get(a), "reason": why, "scorable": sc,
                  "in_imputation_term": bool(in_composite and sc and not no_halves),
                  "fallback": fb}
    return out


def _gap_fn(rs):
    keys = ("crps_model", "crps_depth_only", "crps_floor")
    bad = [r for r in rs if any(_undef(r[k]) for k in keys)]
    if bad:
        k = next(k for k in keys if _undef(bad[0][k]))
        return Mx.Undefined(f"{len(bad)} of {len(rs)} pairs undefined: {_why(bad[0][k])}")
    return Mx.gap_closed([r["crps_model"] for r in rs], [r["crps_depth_only"] for r in rs],
                         [r["crps_floor"] for r in rs])


# ------------------------------------------------------------------------------------------ blind ledger

def _utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def ledger_rows(path) -> list[dict]:
    if not Path(path).is_file():
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return [dict(r) for r in csv.DictReader(fh, delimiter="\t")]


def ledger_append(path, row: dict) -> None:
    """Append-only: one line per event, never rewritten."""
    path = Path(path)
    new = not path.is_file()
    with open(path, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(LEDGER_COLUMNS), delimiter="\t",
                           lineterminator="\n")
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in LEDGER_COLUMNS})
        fh.flush()
        os.fsync(fh.fileno())


# ------------------------------------------------------------------------------------------ entry

def write_outputs(scores: dict, suff: dict, out) -> Path:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / "scores.json.tmp"
    tmp.write_text(json.dumps(scores, indent=1, sort_keys=True, allow_nan=False) + "\n",
                   encoding="utf-8")
    np.savez_compressed(out / "suffstats.npz", **{k: np.asarray(v) for k, v in suff.items()})
    tmp.replace(out / "scores.json")
    (out / SCORED).write_text(time.strftime("%Y-%m-%dT%H:%M:%S") + "\n", encoding="utf-8")
    return out / "scores.json"


PAIR_REGION_FIELDS = ("crps_sum_model", "crps_sum_depth_only", "crps_sum_floor", "bins",
                      "pred_total", "source_total")
#: per-pair metadata of pairs_per_region.npz (the names `pair_regions_check.py` reads)
PAIR_META_STR = ("assay", "cell", "rung", "knob", "source", "target")
PAIR_META_INT = ("never_trained", "subset_pair")


def write_pairs_per_region(sc, out):
    """`<out>/pairs_per_region.npz` (SF0, pinned interface L): `pair_ids` [P] in the scorer's pair
    order (correction pairs, then replicate pairs), `region_indices` [Rp] (positions in the eval
    set's region order), and float64 [P, Rp] per-region sums: the CRPS of the model, of depth-only
    scaling and of the floor, the bins, the predicted total and the source total. A pair's sums add
    up to its totals (its CRPS times its bins). Per pair also `log2_depth_ratio` [P] (float64; headline
    5 needs it), the strings `assay`, `cell`, `rung` ('' for a correction pair), `knob`, `source`,
    `target` and the ints `never_trained`, `subset_pair` [P]. Not written when the scoring has no pair
    job."""
    keys = [k for k in getattr(sc, "pair_order", []) if k in sc.pair_regional]
    if not keys:
        return None
    p = Path(out) / "pairs_per_region.npz"
    np.savez_compressed(p, pair_ids=np.array(keys), region_indices=np.asarray(sc.pair_region_idx,
                                                                                  np.int64),
                        log2_depth_ratio=np.array([sc.pair_regional[k]["log2_depth_ratio"]
                                                   for k in keys], np.float64),
                        **{f: np.array([sc.pair_regional[k][f] for k in keys]) for f in PAIR_META_STR},
                        **{f: np.array([sc.pair_regional[k][f] for k in keys], np.int64)
                           for f in PAIR_META_INT},
                        **{f: np.stack([np.asarray(sc.pair_regional[k][f], np.float64) for k in keys])
                           for f in PAIR_REGION_FIELDS})
    return p


def write_same_view_per_region(sc, out):
    """CM: `<out>/same_view_per_region.npz` beside pairs_per_region.npz, only with the same-view
    pass: `pair_ids` [T] (`same_view/<target>`), `region_indices` [Rp], `crps_sum_model` and `bins`
    float64 [T, Rp], `crps_model_same_view` [T] (NaN when undefined), strings `target`, `assay`,
    `cell` [T]. Not written without the switch or without a same-view job."""
    recs = getattr(sc, "same_view_records", None) or []
    if not getattr(sc, "same_view", False) or not recs:
        return None
    p = Path(out) / "same_view_per_region.npz"
    Rp = len(sc.pair_region_idx)
    np.savez_compressed(p, pair_ids=np.array([r["pair_id"] for r in recs]),
                        region_indices=np.asarray(sc.pair_region_idx, np.int64),
                        crps_sum_model=np.stack([np.asarray(r["crps_sum_model"], np.float64)
                                                 for r in recs]),
                        bins=np.full((len(recs), Rp), float(sc.rb)),
                        crps_model_same_view=np.array([_nan_if_none(r["crps_model_same_view"])
                                                       for r in recs], np.float64),
                        **{k: np.array([str(r.get(k) or "") for r in recs])
                           for k in ("target", "assay", "cell")})
    return p


def _write_all(scores: dict, sc, out) -> None:
    """The output files of one scoring, in the pre-CM order (scores.json + suffstats.npz + SCORED,
    then pairs_per_region.npz), then the same-view records (only with the switch, CM)."""
    write_outputs(scores, sc.suff, out)
    write_pairs_per_region(sc, out)
    write_same_view_per_region(sc, out)


def write_skipped(out, reason: str) -> Path:
    """`<out>/SKIPPED` (the reason): the job had nothing to score; no scores.json is written."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / SKIPPED).write_text(reason + "\n", encoding="utf-8")
    return out / SKIPPED


def run_tables_sha256(run) -> str:
    """tables_sha256 recorded in the run's checkpoint (ckpt.pt; T1's pinned dict)."""
    p = Path(run) / "ckpt.pt"
    if not p.is_file():
        raise ScoreRefused(f"{p}: no checkpoint; cannot check the run's tables")
    ck = torch.load(p, map_location="cpu", weights_only=False)
    if not ck.get("tables_sha256"):
        raise ScoreRefused(f"{p}: no tables_sha256 in the checkpoint")
    return str(ck["tables_sha256"])


def run_config(run) -> dict:
    """SP2b: the run's training config from its checkpoint, with no model built (the metric
    phase; the same checks as `registry.load_run` on the checkpoint)."""
    from minicandi import contract as C
    from minicandi.registry import CKPT_NAME
    path = Path(run) / CKPT_NAME
    ck = torch.load(path, map_location="cpu", weights_only=False)
    C.check_ckpt(ck)
    config = dict(ck["config"])
    if config.get("res_bp", C.RES) > C.RES:
        raise ValueError(f"{path}: res_bp {config['res_bp']} > 25; score it with res_score.py")
    return config


def score(evalset, out, *, run=None, baseline=None, model=None, config=None,
          repeat_blind_reason=None, signal_override=None, pairs_only=False, phase=None,
          pred_store=None, refs_from=None, **kw) -> dict:
    """`phase` (SP2b): None, the legacy single-job path (default), or "metrics": the metric phase
    of the two-phase path, which reads the model's predictions from `pred_store` (made for `run`,
    or for an in-memory scoring when `config` and `run_tables_sha256` are given with no run) and
    the pair reference terms from `refs_from` (None: computed in the run, for tests). TF32 is off
    for matmul and cuDNN on every path that loads a model (foreman decision, Amendment 10).
    `workers` > 1 forks: call it from a process that has run no multi-threaded torch work (as
    score.sh does; the metric phase builds no model). On Linux a GNU OpenMP pool started before
    the fork hangs the workers (seen on Nibi when a model had run in the same process)."""
    if (run is not None or model is not None) and phase is None:
        tf32_off()
    _guard_foreign_out(Path(out), kw)
    _guard_input_depth_out(Path(out), kw)
    if phase not in (None, "metrics"):
        raise ValueError(f"phase {phase!r}: None (legacy) or 'metrics'")
    if (phase == "metrics") != (pred_store is not None):
        raise ValueError("phase 'metrics' goes with pred_store, and only it")
    if refs_from is not None and phase != "metrics":
        raise ValueError("refs_from goes with phase 'metrics'")
    if phase == "metrics":
        if model is not None or baseline is not None or signal_override is not None:
            raise ValueError("the metric phase scores a run's prediction store: give run (or "
                             "config and run_tables_sha256), no model or baseline")
        if (Path(out) / SCORED).is_file() and pairs_only:
            raise ScoreRefused(f"--pairs-only: {out} holds a full scoring ({SCORED})")
        bad = [k for k in ("infer_batch", "guardrail_windows") if kw.get(k) is not None]
        if bad:
            raise ValueError(f"the metric phase reads its forwards and the guardrail from the store: "
                             f"{', '.join(bad)} belong(s) to the predict phase (predict_store.py run)")
        kw.pop("infer_batch", None)
        kw.pop("guardrail_windows", None)
        _guard_previous_evalset(Path(out), evalset, kw)
        tf32_off()
        sha = kw.pop("run_tables_sha256", None)
        if run is not None:
            sha, config = run_tables_sha256(run), run_config(run)
            if kw.get("dump_signal"):
                kw.setdefault("dump_method", str(Path(run).resolve()))
        sc = Scorer(evalset, main="model", config=config, run_tables_sha256=sha,
                    pred_store=pred_store, store_run=run, refs_from=refs_from, **kw)
        return _score_with(sc, Path(out), run=run, pairs_only=pairs_only)
    return _score_legacy(evalset, out, run=run, baseline=baseline, model=model, config=config,
                         repeat_blind_reason=repeat_blind_reason, signal_override=signal_override,
                         pairs_only=pairs_only, **kw)


def _guard_previous_evalset(out: Path, evalset, kw) -> None:
    """OXe: an add-on score never goes over a scores.json of another eval set (both paths)."""
    if kw.get("addon"):
        prev = Path(out) / "scores.json"
        if prev.is_file():
            old = json.loads(prev.read_text(encoding="utf-8")).get("evalset_sha256")
            if old != sha256_file(evalset):
                raise ScoreRefused(f"{prev} holds a score of another eval set (evalset_sha256 "
                                   f"{str(old)[:12]}); an add-on score goes to <seed dir>/ox")


def _guard_foreign_out(out: Path, kw) -> None:
    """E5: a foreign-covariate score goes only to a directory whose name holds FOREIGN_DIR_TAG,
    and never over a scores.json of another foreign mode (or of a normal scoring)."""
    mode = kw.get("foreign_covariates")
    prev = out / "scores.json"
    old = (json.loads(prev.read_text(encoding="utf-8")).get(FOREIGN_KEY) or {}
           if prev.is_file() else {})
    if mode is None:
        if old:
            raise ScoreRefused(f"{prev} holds a score with foreign covariates {old.get('mode')!r}; "
                               f"a normal score never goes over it")
        return
    if FOREIGN_DIR_TAG not in out.name:
        raise ScoreRefused(f"--out {out}: a foreign-covariate score goes to a directory whose name "
                           f"holds '{FOREIGN_DIR_TAG}' (e.g. <seed dir>/p16_{FOREIGN_DIR_TAG}_"
                           f"{mode}), never beside normal scores")
    seed = int(kw.get("foreign_seed") or 0)
    if prev.is_file() and (old.get("mode"), old.get("seed")) != (mode, seed):
        raise ScoreRefused(f"{prev} holds a score with foreign covariates {old.get('mode')!r} seed "
                           f"{old.get('seed')!r}, not {mode!r} seed {seed}")


def _guard_input_depth_out(out: Path, kw) -> None:
    """Mix-and-match: a native-depth score goes only to a directory whose name holds
    INPUT_DEPTH_DIR_TAG, and never over a scores.json made without the switch (or the reverse)."""
    mode = kw.get(INPUT_DEPTH_KEY)
    prev = out / "scores.json"
    old = (json.loads(prev.read_text(encoding="utf-8")).get(INPUT_DEPTH_KEY)
           if prev.is_file() else None)
    if mode is None:
        if old:
            raise ScoreRefused(f"{prev} holds a score with input depth at scoring {old!r}; a "
                               f"normal score never goes over it")
        if INPUT_DEPTH_DIR_TAG in out.name:
            raise ScoreRefused(f"--out {out}: a directory whose name holds '{INPUT_DEPTH_DIR_TAG}' "
                               f"takes only native-depth scores ({INPUT_DEPTH_ENV}=native)")
        return
    if INPUT_DEPTH_DIR_TAG not in out.name:
        raise ScoreRefused(f"--out {out}: a native-depth score goes to a directory whose name holds "
                           f"'{INPUT_DEPTH_DIR_TAG}' (e.g. <seed dir>/p256_sv_{INPUT_DEPTH_DIR_TAG}), "
                           f"never beside normal scores")
    if prev.is_file() and old != mode:
        raise ScoreRefused(f"{prev} holds a score with input depth at scoring {old!r}, not {mode!r}")


def _score_with(sc, out: Path, *, run, pairs_only) -> dict:
    """SP2b: write the outputs of a metric-phase scoring (validation split; no blind ledger)."""
    if sc.split == "blind":
        raise ScoreRefused("the metric phase scores the validation split only; a blind pass runs "
                           "on the legacy path, which keeps the blind ledger")
    if pairs_only:
        res = sc.run_pairs_only()
        if run is not None:
            res["run"] = str(Path(run).resolve())
        out.mkdir(parents=True, exist_ok=True)
        write_pairs_per_region(sc, out)
        tmp = out / "pairs_only.json.tmp"
        tmp.write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n",
                       encoding="utf-8")
        tmp.replace(out / "pairs_only.json")
        return res
    scores = sc.run()
    if run is not None:
        scores["run"] = str(Path(run).resolve())
    _write_all(scores, sc, out)
    return scores


def _score_legacy(evalset, out, *, run=None, baseline=None, model=None, config=None,
                  repeat_blind_reason=None, signal_override=None, pairs_only=False, **kw) -> dict:
    """`pairs_only` (SF0): score the pair jobs only and write `pairs_only.json` and
    `pairs_per_region.npz`, no scores.json. Score a run dir, an in-memory model, a baseline name, or an external entry; writes the
    output files. `signal_override` (chunk XE): a callable (target row, regions) -> the entry's
    float32 signal (raw units, like the pipeline's signal.h5) per region, either a list of one
    array per region or the regions end to end; it replaces the model's derived signal in the
    `signal_arcsinh` path, and every count-space metric is written undefined with the reason
    `external entry: signal only`."""
    if sum(x is not None for x in (run, baseline, model, signal_override)) != 1:
        raise ValueError("give exactly one of run, baseline, model, signal_override")
    split = kw.get("split", "val")
    out = Path(out)
    if (split == "blind") != (out.name == "blind"):
        raise ScoreRefused(f"--out {out}: a blind pass writes into a dir named 'blind' "
                           f"(<seed dir>/blind), and only a blind pass does")
    _guard_previous_evalset(out, evalset, kw)
    run_sha = kw.pop("run_tables_sha256", None)
    if run is not None:
        run_sha = run_tables_sha256(run)
        from minicandi.registry import load_run          # lazy: chunk T1 owns it
        model, config = load_run(run)
    main = (baseline if baseline is not None else EXTERNAL if signal_override is not None
            else "model")
    if baseline is not None and baseline not in REFS:
        raise ValueError(f"unknown baseline {baseline!r}; one of {REFS}")
    if signal_override is not None:
        kw["signal_override"] = signal_override
    if run is not None and kw.get("dump_signal"):
        kw.setdefault("dump_method", str(Path(run).resolve()))
    sc = Scorer(evalset, main=main, model=model, config=config, run_tables_sha256=run_sha, **kw)
    if pairs_only:
        if split == "blind":
            raise ScoreRefused("--pairs-only scores the validation split only")
        if (out / SCORED).is_file():   # SP2b (review of SF0): never over a full scoring's pair file
            raise ScoreRefused(f"--pairs-only: {out} holds a full scoring ({SCORED})")
        res = sc.run_pairs_only()
        if run is not None:
            res["run"] = str(Path(run).resolve())
        out.mkdir(parents=True, exist_ok=True)
        write_pairs_per_region(sc, out)
        tmp = out / "pairs_only.json.tmp"
        tmp.write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n",
                       encoding="utf-8")
        tmp.replace(out / "pairs_only.json")
        return res
    if main in PAIR_ONLY:
        _, cor, rep, _ = sc.jobs()
        if not cor and not rep:
            reason = (f"{main} is defined on pairs only and this eval set has 0 correction and 0 "
                      f"replicate pairs on split {split}"
                      + (" (--no-halves drops every pair)" if sc.no_halves else ""))
            write_skipped(out, reason)
            sc.log(f"skip: {reason}; wrote {out / SKIPPED}")
            return {"skipped": reason}
    ledger, entry = None, None
    if split == "blind":
        ledger = sc.evalset_path.parent / BLIND_LEDGER
        key = (str(Path(run).resolve()) if run is not None else
               f"baseline:{baseline}" if baseline is not None else
               f"external:{out.resolve()}" if signal_override is not None else
               f"model:{out.resolve()}")
        esha = sha256_file(sc.evalset_path)
        prior = [r for r in ledger_rows(ledger) if r["run"] == key and r["evalset_sha256"] == esha]
        reason = (repeat_blind_reason or "").strip()
        if prior and not reason:
            raise ScoreRefused(f"{key} already had {len(prior)} blind-pass ledger rows for this eval "
                               f"set ({ledger}); a repeat needs --repeat-blind-reason \"<text>\"")
        entry = {"run": key, "evalset_sha256": esha, "tables_sha256": sc.tables_sha256,
                 "git_sha": git_sha(), "out": str(out.resolve()),
                 "repeat_reason": reason if prior else ""}
        ledger_append(ledger, dict(entry, time=_utc(), status="started"))
        sc._dump_ledgered = True
    scores = sc.run()
    if run is not None:
        scores["run"] = str(Path(run).resolve())
    if ledger is not None:
        scores["blind_ledger"] = str(ledger)
    _write_all(scores, sc, out)
    if ledger is not None:
        ledger_append(ledger, dict(entry, time=_utc(), status="scored"))
    return scores


def allocated_cpus() -> int:
    """CPUs this process may run on (the Slurm allocation, not the node's core count)."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except AttributeError:                       # pragma: no cover - macOS
        return max(1, os.cpu_count() or 1)


def set_threads() -> int:
    """Torch threads = OMP_NUM_THREADS if set, else the allocated CPUs. Without it torch took the
    node's 192 cores inside a 4-CPU job on Fir (F3: run.sh sets no OMP_NUM_THREADS)."""
    n = int(os.environ.get("OMP_NUM_THREADS") or allocated_cpus())
    torch.set_num_threads(max(1, n))
    return torch.get_num_threads()


def add_dump_arguments(ap) -> None:
    """AGd: --dump-signal <dir> [--dump-targets <file>] (score.py, external_signal.py score,
    baseline_retrieval.py run)."""
    ap.add_argument("--dump-signal", default=None, metavar="DIR",
                    help="also write method track files (plan Amendment 5, interface F) under "
                         "DIR/<regime>/; scores.json is unchanged")
    ap.add_argument("--dump-targets", default=None, metavar="FILE",
                    help="with --dump-signal: dump only these measurement ids (one per line)")


def dump_kwargs(a) -> dict:
    """The Scorer arguments of add_dump_arguments; {} without --dump-signal."""
    if a.dump_targets and not a.dump_signal:
        raise SystemExit("--dump-targets needs --dump-signal")
    if not a.dump_signal:
        return {}
    ids = None
    if a.dump_targets:
        ids = {ln.strip() for ln in Path(a.dump_targets).read_text(encoding="utf-8").splitlines()
               if ln.strip() and not ln.startswith("#")}
    return {"dump_signal": a.dump_signal, "dump_targets": ids}


def _foreign_mode_arg(m: str) -> str:
    """argparse type of --foreign-covariates: a whole-row mode (FOREIGN_MODES) or an A12
    per-column mode (foreign_spec)."""
    try:
        foreign_spec(m)
    except ValueError as e:
        raise argparse.ArgumentTypeError(str(e)) from None
    return m


def add_foreign_arguments(ap) -> None:
    """E5: --foreign-covariates MODE [--foreign-seed N] (score.py and predict_store.py run)."""
    ap.add_argument("--foreign-covariates", default=None, type=_foreign_mode_arg,
                    help=f"E5: give the model the covariates of another experiment of the same assay "
                         f"(side in = C, out = C', both; keep_depth or swap_depth); A12: or one of "
                         f"<side>_keep_depth.<col>[.<col>] / <side>_neutral.<col>[.<col>] (named "
                         f"columns only); default off (also "
                         f"{FOREIGN_ENV}=<mode>); the out dir name must hold '{FOREIGN_DIR_TAG}'")
    ap.add_argument("--foreign-seed", type=int, default=None,
                    help=f"E5: seed of the donor draw (default 0, or {FOREIGN_SEED_ENV})")


def foreign_kwargs(a) -> dict:
    """E5: the Scorer arguments of add_foreign_arguments and the environment; {} when off."""
    env_mode, env_seed = foreign_from_env()
    mode = a.foreign_covariates or env_mode
    if mode is None:
        if a.foreign_seed is not None:
            raise SystemExit("--foreign-seed goes with --foreign-covariates")
        return {}
    foreign_spec(mode)                                  # a ValueError for an unknown mode
    return {"foreign_covariates": mode,
            "foreign_seed": a.foreign_seed if a.foreign_seed is not None else env_seed}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--run")
    g.add_argument("--baseline", choices=REFS)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--split", default="val", choices=("val", "blind"))
    ap.add_argument("--allow-blind", action="store_true")
    ap.add_argument("--repeat-blind-reason", default=None)
    ap.add_argument("--no-halves", action="store_true",
                    help="pilot tables without pseudoreplicate halves: headline 1 without a noise "
                         "floor, under a key the selection rule refuses")
    ap.add_argument("--dnase-route", default=None,
                    choices=("hotspot2_density", "macs2_no_control"))
    ap.add_argument("--signal-pileup", default=None, choices=("box_d", "inbin"),
                    help="pileup form of the signal routes (default box_d, PI ruling 2026-11-17; "
                         "inbin = the bin's own count, the rule before the ruling); recorded as "
                         "signal_pileup in scores.json and tracks.json")
    ap.add_argument("--signal-box-dependence", default=None, choices=("comonotone", "independent"),
                    help="box_d expectation: the dependence of the bins under one box (default "
                         "comonotone, the upper variance bound; independent, the lower); recorded "
                         "as signal_box_dependence")
    ap.add_argument("--lambda-source", default="auto", choices=LAMBDA_SOURCE_OPTIONS,
                    help="auto (default): the observed control where it exists, else the model's "
                         "predicted control; observed_control: never the predicted control; "
                         "predicted_control: also score every ChIP target with the predicted "
                         "control, under keys with the suffix _predicted_control")
    ap.add_argument("--device", default="auto",
                    help="auto (default: cuda when a GPU is visible, else cpu), cpu or cuda")
    ap.add_argument("--n-boot", type=int, default=200)
    ap.add_argument("--guardrail-windows", type=int, default=None,
                    help="default 256; the legacy path only (the predict phase runs the guardrail)")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--infer-batch", type=int, default=None,
                    help="windows per forward pass while scoring targets (default: the run's "
                         "batch_size); the guardrail keeps batch_size")
    ap.add_argument("--no-region-cache", action="store_true",
                    help="read every tile from disk (the pre-F3 path; for equality checks)")
    ap.add_argument("--addon", action="store_true",
                    help="score an add-on eval set (evalset.py addon; required for one) into "
                         "<seed dir>/ox; the run must be trained on the tables the add-on extends")
    ap.add_argument("--workers", type=int, default=1,
                    help="SM: worker processes over the imputation groups and the pairs (forked; "
                         "outputs identical to 1 worker; CPU device only); default 1")
    ap.add_argument("--stage-dir", default=None,
                    help="SM: copy the h5 files the scoring reads to this local directory first "
                         "(e.g. $SLURM_TMPDIR/stage); outputs identical; default off")
    ap.add_argument("--pairs-only", action="store_true",
                    help="SF0: score the pair jobs only; writes pairs_only.json and "
                         "pairs_per_region.npz, no scores.json")
    ap.add_argument("--phase", default=None, choices=("metrics",),
                    help="SP2b: 'metrics' scores the run from its prediction store (--pred-store) "
                         "in CPU workers, with the pair reference terms from --refs-from; default: "
                         "the legacy single-job path")
    ap.add_argument("--pred-store", default=None, help="SP2b: the run's prediction store")
    ap.add_argument("--refs-from", default=None,
                    help="SP2b: directory with depth_only_scaling/seed0 and "
                         "pseudoreplicate_floor/seed0 scored on the same eval set")
    add_dump_arguments(ap)
    ap.add_argument("--fraglen-table", default=None, metavar="TSV",
                    help="FL: estimated fragment lengths (qc_fill.py collect --fraglen-out) for "
                         "ChIP-seq tracks whose frag_len is empty; default none (today's path)")
    ap.add_argument("--score-same-view", action="store_true",
                    help="CM: also score the model's same-view pair (target pr1 -> target pr2) of "
                         "every headline correction target and write the correction-only term; "
                         f"default off (also on with {SAME_VIEW_ENV}=1)")
    ap.add_argument("--score-deviance", action="store_true",
                    help="t371: also write the deviance-based metrics (tools/onion_eval/deviance.py) "
                         f"under the key 'deviance'; default off (also on with {DEVIANCE_ENV}=1)")
    add_foreign_arguments(ap)
    a = ap.parse_args(argv)
    if a.phase == "metrics" and not (a.run and a.pred_store and a.refs_from):
        ap.error("--phase metrics needs --run, --pred-store and --refs-from")
    if a.phase is None and (a.pred_store or a.refs_from):
        ap.error("--pred-store and --refs-from go with --phase metrics")
    if a.phase == "metrics" and (a.guardrail_windows is not None or a.infer_batch is not None):
        ap.error("--guardrail-windows and --infer-batch belong to the predict phase "
                 "(predict_store.py run); the metric phase reads both from the store")
    for k in ("pred_store", "refs_from", "stage_dir"):     # "$SLURM_TMPDIR/..." works
        if getattr(a, k):
            setattr(a, k, os.path.expandvars(getattr(a, k)))
    done = Path(a.out) / ("pairs_only.json" if a.pairs_only else SCORED)
    if done.is_file() and not a.force:
        # crux t403: never keep, silently, a score made under another defective-rows list
        why = defective_drop_mismatch(Path(a.out), a.evalset, a.split, a.pairs_only)
        if why:
            print(f"refused: {why}", file=sys.stderr)
            return 2
        print(f"skip: {done} exists")
        return 0
    set_threads()
    device = a.device
    if device == "auto":
        device = "cuda" if (a.run and torch.cuda.is_available() and not a.phase) else "cpu"
    phase_kw = ({"phase": a.phase, "pred_store": a.pred_store, "refs_from": a.refs_from}
                if a.phase else {})
    try:
        s = score(a.evalset, a.out, run=a.run, baseline=a.baseline, split=a.split,
                  allow_blind=a.allow_blind, device=device, n_boot=a.n_boot,
                  **({} if a.phase else {"guardrail_windows": 256 if a.guardrail_windows is None
                                          else a.guardrail_windows}), no_halves=a.no_halves,
                  dnase_route=a.dnase_route, repeat_blind_reason=a.repeat_blind_reason,
                  **({"signal_pileup": a.signal_pileup} if a.signal_pileup else {}),
                  **({"signal_box_dependence": a.signal_box_dependence}
                     if a.signal_box_dependence else {}),
                  infer_batch=a.infer_batch, region_cache=not a.no_region_cache,
                  lambda_source=a.lambda_source, **({"addon": True} if a.addon else {}),
                  **({"workers": a.workers} if a.workers > 1 else {}),
                  **({"stage_dir": a.stage_dir} if a.stage_dir else {}),
                  **({"pairs_only": True} if a.pairs_only else {}),
                  **phase_kw, **dump_kwargs(a),
                  **({"fraglen_table": a.fraglen_table} if a.fraglen_table else {}),
                  **({"same_view": True} if (a.score_same_view or same_view_from_env()) else {}),
                  **({"deviance": True} if (a.score_deviance or deviance_from_env()) else {}),
                  **foreign_kwargs(a), **input_depth_kwargs())
    except (PermissionError, ScoreRefused) as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    if s.get("pairs_only"):
        print(f"pairs only -> {a.out}/pairs_only.json: {s['n_pairs']} correction pairs, "
              f"{s['n_replicate_pairs']} replicate pairs, pair regions {s['pair_regions_n']}")
        return 0
    if "skipped" in s:
        print(f"skipped: {s['skipped']} ({a.out}/{SKIPPED})")
        return 0
    sel = s["selection"]
    print(f"scores -> {a.out}/scores.json; composite {sel['composite']} (imputation "
          f"{sel['imputation_gap_closed']}, correction {sel['correction_gap_closed']}, uncertainty "
          f"{sel['uncertainty_gap_closed']}); copy_leak_pass {s['copy_leak'].get('copy_leak_pass')}; "
          f"same_view_copy_gain_flag {s['copy_leak'].get('same_view_copy_gain_flag')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
