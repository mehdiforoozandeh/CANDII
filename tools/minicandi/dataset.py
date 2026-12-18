"""miniCANDI table-driven dataset (plan pinned interfaces B and C).

`OnionDataset(tables_dir, mode, config, seed)` reads a tables directory
(`measurements.tsv`, `withheld.tsv`, `covariates.json`; `pairs.tsv` is not needed to sample).
Iterating it yields collated contract batches of `config["batch_size"]` windows (default 8; in
val and blind modes the last batch may be partial). `window(...)` builds one single window (no B
axis) and is the explicit route for any other layout; `contract.collate` stacks windows. Use it
in a DataLoader with `batch_size=None`.

Roles. EIC splits per TRACK, so one cell holds training, validation and blind tracks. Each mode
may read only some `in_eic` roles; any other row raises `RoleError`:
  train  train                  (a validation or blind row is never read, even by request)
  val    train, val
  blind  train, val, blind      (and only when `config["allow_blind"]` is true)
A fourth value, `in_eic = evalonly`, marks a second experiment of an EIC track in add-on tables
(Amendment 4). Modes val and blind read such a row as a target only: it is in no role set, so
never in `group_tracks`, `train_tracks`, `train_base` or the average; it is never an input (the
window raises RoleError; `evalset_items` gives it no reconstruction item); it is never the base
view of another row, and it is its own base view. Mode train raises RoleError in the
constructor when the tables hold such a row or `build_info.json` has the key `addon_of`.
`evaluation_only.tsv` is not read.

Training mode, per window: one cell; the candidate tracks are that cell's TRAINING tracks only;
a window of `context_bins` bins on one chromosome (the genome mask must mark at least half the
bins valid, 8 tries); a random set of tracks is masked whole (kind 1: no input, its C hidden); for
every other track one input view and one target view are drawn among the views of that track
(same view -> kind 3 with a random `x_bin_mask`; another view -> kind 2). A (source view, target
view) combination listed in `withheld.tsv` is never sampled: every candidate is checked against
the input and target views already accepted in the window, on the same track and across tracks,
and is skipped when it completes a withheld combination. A track with no acceptable candidate
becomes an imputation target alone, or is dropped.

Validation and blind modes are deterministic from `evalset.json` (pinned interface D), over every
region tiled into windows of `context_bins`, for the items of the mode's split:
  imputation      inputs = the evalset's inputs (the same cell's training tracks), target kind 1
  correction      PI ruling 6 floor layout: the source is read from its `pr1` half and the target
                  from its `pr2` half, both at C with the depth halved. Ruling (foreman, item 12
                  of the M1 review): for SCORED correction pairs the source view is built from
                  the pr1 half of the reads and the target is the pr2 half of the target arm, so
                  the two share no reads; the tables builders must make the halves that way.
  reconstruction  every imputation target is also its own input, kind 3, with a bin mask at
                  `bin_mask_frac` seeded by the item index, plus the same cell's training tracks
                  as context (so the copy-leak guardrail has same-view entries on validation)

C and C' follow the file read: a `pr1`/`pr2` half is described at half depth (`input_depth_scale`
and `target_depth_scale` default to 0.5 for a half, 1 otherwise). An imputed target is decoded
with the target's own C'. `meta` holds `cell, chrom, start_bin, inputs, targets` and
`measurements_in`, `measurements_out` (lists of length A, "" where a track has none).

Config keys read here: context_bins, batch_size, qc_on_input, average_input, average_h5,
control_input, predict_control, two_step, base_depth, allow_blind, dna, evalset, genome_dir and
the sampler's own keys in `DEFAULTS`.
  control_input = false    the control (track 35) is never an input (x_avail, c_in stay 0);
                           a control target then becomes kind 1
  predict_control = false  the control is never a target (y_avail, c_out stay 0)
  two_step = true          adds the optional keys `c_base` float32 [B, A, K_META] and `y_base`
                           int32 [B, L, A] (an addition to pinned interface C, decision D15): for
                           every track with a target, C_base of the track's base view (uniform
                           layer preferred, pooled unit preferred) and its counts. Under
                           `base_depth = fixed`, a base deeper than the class reference depth
                           `FIXED_BASE_LOG2_DEPTH` is binomially thinned to it and C_base states
                           the thinned depth. A track without a base view has c_base = 0 (column
                           0, log2 depth, is never 0 for a real view, so it is the mask).
  base_ref_log2_depth      optional {assay_class: log2 reads} for every class of
                           `contract.ASSAY_CLASSES`; under `base_depth = fixed` it replaces
                           `FIXED_BASE_LOG2_DEPTH` for the base leg only (PI ruling 2026-11-16:
                           one reference depth per class). `input_depth` still reads the
                           constant. Absent or null: the constant, as before.
  scramble_covariates      NOT applied here: the train loop must call
                           `covariates.scramble_covariates` on c_in and c_out of each batch.

Dataset arms (pinned interface E, chunk A2). Each is off at its default, and the defaults give
byte-identical batches to the code before the arms (tested on the synthetic tables).
  input_depth = fixed      every input (C side only) deeper than `FIXED_BASE_LOG2_DEPTH` of its
                           class is binomially thinned to it, seeded by (measurement, file,
                           chromosome, start bin); c_in column 0 states the thinned depth. An
                           input is never made deeper. Targets, C' and kind are unchanged (a
                           same-view target keeps its native counts; its loss is on hidden bins
                           only, where the input holds nothing). Applies in every mode.
  mask_scheme              which tracks of a training window are masked whole (train mode only):
                           uniform    (default) p ~ U(mask_prob_range), each track masked with p
                           dirichlet  the visible share s ~ Dirichlet(alpha, alpha)[0]
                                      (`mask_dirichlet_alpha`, default 1), round(s * n) visible
                           panel      the masked set is the set of this cell's training assays
                                      that another training cell (drawn uniformly) lacks
                           profile    (crux t407) with probability `mask_profile_prob` the
                                      visible set follows a draw from `mask_profile`, a list of
                                      {"n_inputs": n, "n_same": k, "weight": w}: the anchor (the
                                      first non-control track of the window's order) is masked,
                                      and n tracks stay visible, k of the anchor's class
                                      (accessibility = DNase-seq + ATAC-seq; the control is in
                                      no class). The draw is by weight among the cells this
                                      window can fill. Visible tracks are picked in the t406 S1
                                      thinning order: the control first when n >= 2; same class
                                      H3K4me3, H3K27ac, DNase-seq, ATAC-seq; other class
                                      DNase-seq, ATAC-seq, H3K4me3, H3K27ac; then the window's
                                      random order. No feasible cell, or the other branch of the
                                      coin: the uniform scheme runs
                           Each keeps at least one input when the cell has two or more tracks.
  bin_mask_shape = span    the same-view bin mask of a training window is a union of spans of
                           `bin_mask_span_bins` bins (default 32) covering about `bin_mask_frac`
                           of the window; validation and blind items keep the random mask, so
                           the copy-leak gain stays comparable across arms.
  train_on_validation      mode train also reads `in_eic = val` rows (the EIC model, PI ruling
                           21); refused with RoleError unless `config["final_model"]` is true.
                           Blind rows stay unreadable in train mode. The leave-one-cell-out
                           average then also sums the other cells' validation tracks.
  dna_embedding_h5         adds `x_dna_emb` float32 [B, L, d_emb]: a directory of
                           `<chrom>.h5` files with dataset `emb` (the chunk A5 layout), or one
                           h5 file with a dataset (or a group with `emb`) per chromosome
  dna_shift_bp             int, default 0: x_dna (and x_dna_emb, by dna_shift_bp // 25 bins) is
                           read from the same chromosome shifted by this many bases, wrapping at
                           the chromosome end (the wrong-locus control)
  qc_table                 a TSV `measurement_id` + the 7 QC columns that overrides the QC
                           columns of the rows it lists (chunk QCb writes it). It reaches C only
                           through `qc_on_input`, never C'.
  qc_table_pr1             (A4) a TSV of the same columns, measured on the `pr1` half of each
                           listed measurement (`qc_fill.py run --half pr1`). With it, an input read
                           from its `pr1` file (a scored correction source) takes its QC from this
                           table only; a row the table does not list has every QC cell absent. So
                           no QC value of a `pr1` input comes from reads outside that half (the
                           `pr2` half may share reads with the target). Absent (default): a half
                           uses its parent measurement's QC row (today's approximation).
  A4 leak guard (always on with `qc_on_input`): the NRF, PBC1 and PBC2 of a measurement other than
  a nodedup view are computed from reads before duplicate removal, which the input does not hold.
  When any nodedup target of the same window has the same `experiment` (the pooled nodedup holds
  every replicate's pre-dedup reads), those three cells of the input are written absent.
  `qc_table` values reach C only (inputs); the dataset rows, and so every target's `frag_len`,
  keep the frozen values.

Extra inputs (pinned interface E, chunk XI). Each key is emitted only when its config key is set,
so a default batch is unchanged; every mode emits them (they are inputs, never targets).
  rna_track      x_rna float32 [B, L, 2], x_rna_avail bool [B], from `rna_h5_dir/<cell>.h5`
                 (`extra_data.RnaTracks`: log1p of the 25 bp mean, plus and minus strand)
  cell_vector    x_cell_vec float32 [B, n_genes], x_cell_vec_avail bool [B], from
                 `expression_tsv` and the `genes.tsv` beside it (`extra_data.Expression`,
                 z-scored over the training cells); `n_genes` (default 2000) must equal the
                 number of genes in genes.tsv
  cell_embedding cell_id int64 [B]: `extra_data.cell_index(tables)` (sorted training cells from
                 1, 0 = unknown). The config key `n_cells` (not pinned by interface E; pinned here)
                 must equal the number of those cells, since the model sizes its table from it.
                 `cell_id_eval` (close-out A6): "own" (default; absent = the same) or "unknown".
                 Under "unknown", modes val and blind give every window cell_id 0 (the unknown
                 row), the zero-shot control: the model scored as it would serve a new cell type.
                 Refused in mode train and without `cell_embedding`.
  aug_revcomp    train mode only: each training window is read on the other strand with
                 probability REVCOMP_PROB (`extra_data.revcomp_window`; meta `revcomp` = True),
                 drawn from the window's generator after the window is built. Refused with a
                 frozen DNA embedding (dna = precomputed or dna_embedding_h5).

Training regions (pinned interface I, chunk TR; plan Amendment 7). Two optional keys, read in
train mode only. Without them the sampler, every batch, `meta` and the loss are bit-identical to
the code before them, and `plan()` draws no extra random number. The two may not be given together.
  exclude_regions  the path of a JSON with `regions`, `fit_regions`, `region_bins` (an eval set or
                   a regions file). The sampler is today's, with one change: a drawn start whose
                   window overlaps any listed region (evaluation or fit) is rejected and drawn
                   again, inside the loop of tries, which rises from 8 to EXCLUDE_TRIES (64). A
                   window that overlaps is never returned: if no try is free of the regions, the
                   draw raises. Every draw comes from the window's generator, so the stream stays
                   deterministic per seed. `plan()` then also returns `exclude_rejections` (the
                   starts of this window rejected for overlap), and `meta` holds it.
  train_regions    the path of a TSV; the text `{seed}` in it is replaced by the dataset seed (the
                   training seed). Header comment lines `# roles_read=train` (required: a file
                   without it is refused), `# universe=...`, `# sha256_inputs=...`, then the columns
                   `chrom, start_bin, n_bins, stratum, sample_weight, loss_weight`
                   (`onion_data/train_strata.write_list`). A row is drawn with probability in
                   proportion to `sample_weight`, then a start uniform in
                   [start_bin, start_bin + n_bins - L] (`n_bins >= L`, else refused). On a failed
                   mask test a new start is drawn in the same row (8 tries, then the best try), so
                   the realized share of each row equals its sample weight. `plan()` then also
                   returns `loss_weight` and `stratum`, `meta` holds `stratum`, and the batch
                   carries `w_window` float32 [B] (the loss weight of each window; `losses` scales
                   every per-bin loss of window b by it).
`region_record()` gives the path and sha256 of the file read ({} without the keys); the train loop
stores it in run.json and logs the window count per stratum.

Training views (chunk CF, the counterfactual-data ablation). Two train-mode-only controls; each
is off at its default, and the defaults give bit-identical batches.
  train_views      a list of view kinds that TRAIN mode may read as input or target. A view kind
                   is the knob that `view_of` returns: `base` (no arm), `depth` (depth0.50,
                   depth0.25, depth0.125), `se`, `crop` (crop36, crop50), `nodedup`, `mapq`
                   (mapq0), and `abproxy` (testbed tables only); the names are `VIEW_KINDS`. Absent
                   or null = every view (today's sampler). A view whose kind is not listed is
                   removed from the training candidates of its track before any draw; a track left
                   with no listed view is a missing track of its cell (no input, no target), and a
                   cell left with no track is not drawn. An empty list or an unknown name raises
                   ValueError, and so does a list that leaves no training track. Pseudoreplicate
                   halves (`pr1.h5`, `pr2.h5`) are files of a view, not views: the training sampler
                   reads them only under `train_halves` (else `counts` only), so this key does not touch
                   them. The key never changes validation or blind items, the leave-one-cell-out
                   average (`train_base` keeps the base view of every training track), `train_cells`
                   (the expression z-score set) or `withheld.tsv` checks.
  same_view_prob   at 1.0 (or above) the sampler draws same-view pairs only: the fallback list of
                   `_candidates` (tried when the first pair completes a withheld combination
                   across tracks) then holds only same-view pairs, so no cross-view (kind 2)
                   entry is ever drawn. Below 1.0 the fallback list is today's (every ordered
                   pair of views), so the default 0.5 is unchanged.

Read-disjoint training pairs (t370 chunk C29, decision D29). Train mode only; off by default.
  train_halves     absent or null = today's sampler, bit for bit. `pairs`: in a training window
                   every correction (kind 2) and same-view (kind 3) pair reads its source from the
                   source view's `pr1` file and its target from the target view's `pr2` file, each
                   described at half depth (C and C' at depth scale 0.5, as the scored correction
                   items), so source and target share no reads. A pair keeps the kind the sampler
                   drew: a same-view pair stays kind 3 with today's bin mask. Imputation targets
                   (kind 1) and unhalved inputs read `counts`. A store: row has no halves and
                   raises on read. With the key set, `meta["halves_tracks"]` lists the halved
                   tracks.
  train_halves_prob  default 1.0. Under `pairs`, each kind 2 / kind 3 pair of a window is halved
                   with this probability: one draw per pair, after the bin masks, none at 1.0.

Held-out controls (t370 chunk C15, decision D9). Train mode only; off by default.
  control_holdout_cells  absent or null = today's sampler, bit for bit. A list of cell ids: in
                   train mode the control track (`chipseq-control`) of each listed cell is
                   removed from the sampler's candidates, so it is never an input and never a
                   target of a training window (the cell keeps its other tracks). Val and blind
                   modes, `train_cells`, `train_base` and the leave-one-cell-out average are
                   unchanged (the average of a window already leaves its own cell out). A string,
                   or a listed cell with no row in `measurements.tsv`, raises ValueError.

Undeduplicated DNase-seq base view (t434 chunk C7). Off by default.
  nodedup_base_view  absent or null = today's dataset, bit for bit. A list of assays (e.g.
                   ["DNase-seq"]): every pooled unit of a listed assay (same cell, assay,
                   experiment, layer; `unit` = pooled) of the run's training
                   roles (`train_roles`) that holds both a base row and a `nodedup` row gives the
                   base role to the `nodedup` row: it is the track's `train_base` (so the Average
                   member) and the base view of the track's targets (`_base_view`, the base leg).
                   The unit's deduplicated base row stays an input but is never a training target
                   (`nd_not_target`; the sampler skips every candidate pair whose target it is).
                   Knobs are unchanged, so `withheld.tsv` refuses the same combinations as before
                   (nodedup <-> mapq0 stays never trained). Replicate units and units without a
                   `nodedup` row, and every assay not listed, are unchanged. Validation and
                   blind items are unchanged. A string, an empty list or an assay outside the
                   panel raises ValueError.

Strength-randomised imputation targets (t434 strength-targets lead). Train mode only; off by
default.
  target_strength_draw  absent or null = today's dataset, bit for bit, and no extra random draw. A
                   dict: `sd_log2` {mark group: SD} for the groups of `STRENGTH_GROUPS` plus
                   `sharp_active`, `stats` (the path of the TSV that
                   `tools/t434/strength_stats.py` writes), and optionally `limit_log2` (1.0),
                   `share_per_log2` (0.5), `exponent_per_log2` (0.3), `smooth_bins` (40). For every
                   imputation target (kind 1; never the control) of a training window one shift
                   u ~ Normal(0, SD of the assay's mark group), clipped to +-limit, is drawn from
                   the window's generator after the `train_halves` draws. u < 0 (weaker library):
                   a share min(share_per_log2 x |u|, 0.95) of the target's reads is removed by a
                   binomial draw and replaced by Poisson background reads with the shape of the
                   leave-one-cell-out control average of the window and the library's own mean
                   count; C' is unchanged (the total is kept in expectation). u > 0 (stronger):
                   the target is the `pr2` half, thinned with the keep probability
                   min(1, (s / q99)^e), e = exponent_per_log2 x u, where s is the `pr1` half
                   smoothed over `smooth_bins` bins (floored at a quarter of its genome mean) and
                   q99 its 99th percentile over 1 kb blocks (from `stats`); the two halves share
                   no reads, so the thinning is independent of the target's noise. C' then states
                   the depth 0.5 x the kept share (from `stats`, interpolated in e). The six
                   identity covariates stay those of the real library. Correction and same-view
                   pairs are never changed (their input shows the library's true strength).
                   `meta["strength_draw"]` holds {assay: u}. Val and blind modes ignore the key
                   and do not open `stats`. A training target without a `stats` row raises.

Leave-one-cell-out average (`average_input`): with `config["average_h5"]` (built once by
`build_average_h5`) it reads one per-track sum of training-cell rates and subtracts the window's
own cell; without it, it reads every other training cell directly (small tables only). The
window's own cell, and so every target track of the window, never enters its average. An
`average_h5` records the measurements it summed (`measurement_ids`); a file that summed a row
this dataset may not average over (a validation row without `train_on_validation`) raises
RoleError.

`counts_path` forms:
  h5:<abs path to counts.h5>           pr1.h5 / pr2.h5 are its siblings; writers should chunk
                                       datasets at <= 4096 bins (whole-chromosome gzip chunks
                                       would make every window decompress a chromosome)
  store:<corpus root>:<biosample>:<assay>
      read through `candi.store.reader.CorpusStore`; a row with `arm_knob = depth` is thinned
      read-free from the store track by `candi.store.dataset.thin_counts` with a generator fixed
      by (measurement id, chrom, start bin). For the pilot only: overlapping windows are thinned
      independently, so it is not one consistent thinned genome.

Open h5 handles are LRU-bounded (`config["max_open_files"]`, default 256).

Reused by import: `CorpusStore`, `GenomeView`, `_HandlePool` (`candi.store.reader`),
`thin_counts`, `stable_hash` (`candi.store.dataset`).
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
from collections import OrderedDict
from pathlib import Path

import h5py
import numpy as np
import torch
from torch.utils.data import IterableDataset, get_worker_info

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from candi.store.dataset import stable_hash, thin_counts  # noqa: E402
from candi.store.reader import CorpusStore, GenomeView, _HandlePool  # noqa: E402
from minicandi import contract as C  # noqa: E402
from minicandi.covariates import CovariateEncoder, load_covariates_json  # noqa: E402
from minicandi import cross_cell as XC  # noqa: E402
from minicandi.extra_data import Expression, RnaTracks, cell_index, revcomp_window  # noqa: E402
from minicandi.extra_inputs import N_GENES  # noqa: E402

MEASUREMENT_COLUMNS = (
    "measurement_id", "experiment", "assay", "assay_class", "cell", "eic_track", "in_eic", "unit",
    "bio_rep", "tech_rep", "library", "layer", "arm_knob", "arm_value", "parent_measurement_id",
    "reads_subset_of", "depth_reads", "depth_fragments", "run_type", "read_length", "platform",
    "lab", "pipeline", "pipeline_version", "image_digest", "dedup", "mapq_threshold", "antibody",
    "donor", "control_measurement_id", "has_pseudoreps", "has_signal", "nsc", "rsc", "nrf",
    "pbc1", "pbc2", "frip", "frag_len", "counts_path", "sha256")
PAIR_COLUMNS = ("pair_id", "a", "b", "rung", "assay", "cell", "knobs_differing", "subset_pair",
                "split", "never_trained")
WITHHELD_COLUMNS = ("source_knob", "source_value", "target_knob", "target_value", "assay_class")
TABLE_FILES = ("measurements.tsv", "pairs.tsv", "withheld.tsv", "covariates.json",
               "scorable.tsv", "missing.tsv")
MODES = ("train", "val", "blind")
ROLES = {"train": ("train",), "val": ("train", "val"), "blind": ("train", "val", "blind")}
#: the `in_eic` value of a second experiment in add-on tables (Amendment 4, decision 2): read
#: in modes val and blind as a target only; never in a role set, never an input or a base leg
EVALONLY = "evalonly"
IN_EIC_VALUES = ("train", "val", "blind", EVALONLY)
FILES = ("counts", "pr1", "pr2")
HALVES = ("pr1", "pr2")
DEFAULTS = {"context_bins": 1024, "batch_size": 8, "mask_prob_range": (0.2, 0.8),
            "same_view_prob": 0.5, "bin_mask_frac": 0.25, "region_bins": 16384,
            "min_valid_frac": 0.5, "exclude_chroms": ("chrY", "chrM"), "max_open_files": 256,
            "control_input": True, "predict_control": True, "two_step": False,
            "base_depth": "native",
            # dataset arms (chunk A2); every default leaves the batches unchanged
            "input_depth": "native", "mask_scheme": "uniform", "mask_dirichlet_alpha": 1.0,
            "bin_mask_shape": "random", "bin_mask_span_bins": 32, "train_on_validation": False,
            "final_model": False, "dna_shift_bp": 0}
MASK_SCHEMES = ("uniform", "dirichlet", "panel", "profile")
#: mask_scheme profile (crux t407): the t406 S1 thinning priority of kept inputs
PROFILE_SAME_PRIORITY = ("H3K4me3", "H3K27ac", "DNase-seq", "ATAC-seq")
PROFILE_OTHER_PRIORITY = ("DNase-seq", "ATAC-seq", "H3K4me3", "H3K27ac")
BIN_MASK_SHAPES = ("random", "span")
INPUT_DEPTHS = ("native", "fixed")
QC_TABLE_COLUMNS = ("measurement_id",) + C.QC_COLUMNS
#: A4: the QC cells computed from the reads before duplicate removal (qc_fill.py pbc)
PBC_COLUMNS = ("nrf", "pbc1", "pbc2")
#: D15 arm "fixed reference depth": log2 reads of the base per assay class (agent decision)
FIXED_BASE_LOG2_DEPTH = {"accessibility_dnase": 23.0, "accessibility_atac": 23.0,
                         "broad_histone": 23.0, "narrow_histone": 23.0, "control": 23.0}
LAYER_PREF = {"uniform": 0, "native": 1, "testbed": 2}
#: aug_revcomp: probability that a training window is read on the other strand
REVCOMP_PROB = 0.5
#: interface I: tries of the locus draw under `exclude_regions` (8 without it)
EXCLUDE_TRIES = 64
REGION_LIST_COLUMNS = ("chrom", "start_bin", "n_bins", "stratum", "sample_weight", "loss_weight")
#: `train_views`: the view kinds (the knob of `view_of`) a training config may name
VIEW_KINDS = ("base", "depth", "se", "crop", "nodedup", "mapq", "abproxy")


#: `target_strength_draw`: the mark groups of an SD (every other non-control assay is
#: `sharp_active`); the same groups as tools/t434/calib_fold.py of the calibration lead
STRENGTH_GROUPS = {"repressive": ("H3K27me3", "H3K9me3"),
                   "broad_active": ("H3K36me3", "H3K79me2", "H3K79me1", "H4K20me1", "H3K4me1"),
                   "accessibility": ("DNase-seq", "ATAC-seq")}
STRENGTH_DEFAULTS = {"limit_log2": 1.0, "share_per_log2": 0.5, "exponent_per_log2": 0.3,
                     "smooth_bins": 40}
#: the exponents at which the stats table holds the kept share of the upward transform
STRENGTH_E_GRID = (0.1, 0.2, 0.3)
STRENGTH_STATS_COLUMNS = ("measurement_id", "mean_counts", "mean_pr1", "q99_pr1") + tuple(
    f"kept_e{e:g}" for e in STRENGTH_E_GRID)


def strength_group(assay: str) -> str:
    for g, names in STRENGTH_GROUPS.items():
        if assay in names:
            return g
    return "sharp_active"


def boxcar_mean(x: np.ndarray, width: int) -> np.ndarray:
    """Centred moving mean over `width` bins, float64; at the ends the mean of the bins present."""
    x = np.asarray(x, np.float64)
    n = x.shape[0]
    width = max(1, min(int(width), n))
    c = np.concatenate([[0.0], np.cumsum(x)])
    lo = np.clip(np.arange(n) - width // 2, 0, n)
    hi = np.clip(lo + width, 0, n)
    return (c[hi] - c[lo]) / np.maximum(hi - lo, 1)


def strength_keep_prob(pr1: np.ndarray, q99: float, mean_pr1: float, e: float,
                       smooth_bins: int) -> np.ndarray:
    """Keep probability of the upward strength transform: min(1, (s / q99)^e), with s the
    smoothed first read half, floored at a quarter of its genome mean."""
    floor = max(0.25 * float(mean_pr1), 1e-9)
    s = np.maximum(boxcar_mean(pr1, smooth_bins), floor)
    return np.minimum(1.0, (s / max(float(q99), floor)) ** float(e))


def strength_stronger(pr2: np.ndarray, keep: np.ndarray, rng) -> np.ndarray:
    return rng.binomial(np.asarray(pr2, np.int64), keep).astype(np.int32)


def strength_weaker(y: np.ndarray, share: float, background: np.ndarray, rng) -> np.ndarray:
    """A share of the reads removed by a binomial draw, and Poisson reads at `share` x
    `background` (the expected background count per bin at the library's depth) added."""
    kept = rng.binomial(np.asarray(y, np.int64), 1.0 - float(share))
    return (kept + rng.poisson(float(share) * np.asarray(background, np.float64))).astype(np.int32)


def strength_kept_share(row: dict, e: float) -> float:
    """Genome-wide kept share of the upward transform at exponent e, linear between the grid
    points of the stats row (1 at e = 0; the last slope continues past the grid)."""
    xs = (0.0,) + STRENGTH_E_GRID
    ys = (1.0,) + tuple(float(row[f"kept_e{g:g}"]) for g in STRENGTH_E_GRID)
    if e >= xs[-1]:
        slope = (ys[-1] - ys[-2]) / (xs[-1] - xs[-2])
        return float(min(1.0, max(ys[-1] + slope * (e - xs[-1]), 0.01)))
    return float(np.interp(e, xs, ys))


def read_strength_stats(path) -> tuple[dict, dict]:
    """(header {key: value}, {measurement_id: row of floats}) of a strength stats TSV."""
    head, cols, rows = {}, None, {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            k, _, v = line.lstrip("#").strip().partition("=")
            head[k.strip()] = v.strip()
        elif cols is None:
            cols = tuple(line.split("\t"))
            if cols != STRENGTH_STATS_COLUMNS:
                raise ValueError(f"{path}: columns {cols}, want {STRENGTH_STATS_COLUMNS}")
        elif line.strip():
            f = line.split("\t")
            rows[f[0]] = {c: float(v) for c, v in zip(cols[1:], f[1:])}
    return head, rows


class RoleError(PermissionError):
    """A row whose `in_eic` role the dataset's mode may not read."""


class WithheldError(PermissionError):
    """A training window asked for a combination listed in `withheld.tsv`."""


def read_tsv(path, columns: tuple | None = None) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        if columns is not None and tuple(rd.fieldnames or ()) != columns:
            raise ValueError(f"{path}: columns {rd.fieldnames}, want {list(columns)}")
        return [dict(r) for r in rd]


def tables_sha256(tables_dir) -> str:
    """sha256 over the name and bytes of every table file present, in `TABLE_FILES` order."""
    h = hashlib.sha256()
    for name in TABLE_FILES:
        p = Path(tables_dir) / name
        if p.is_file():
            h.update(name.encode() + b"\0" + p.read_bytes() + b"\0")
    return h.hexdigest()


def view_of(row: dict) -> tuple[str, str]:
    """(knob, value) of a measurement; a base measurement is ("base", "")."""
    knob = (row.get("arm_knob") or "").strip()
    if knob in ("", "base"):
        return ("base", "")
    return (knob, (row.get("arm_value") or "").strip())


def _same_value(a: str, b: str) -> bool:
    if a == b:
        return True
    try:
        return float(a) == float(b)
    except ValueError:
        return False


def _base_rank(row: dict) -> tuple:
    return (LAYER_PREF.get(row.get("layer", ""), 9), 0 if row.get("unit") == "pooled" else 1,
            row["measurement_id"])


class Withheld:
    """`withheld.tsv`: (source knob and value, target knob and value, assay class) rows.

    An empty or `*` assay_class applies to every class. A row applies to a (source, target)
    pair when its class is the source's or the target's class.
    """

    def __init__(self, rows: list[dict]):
        self.rows = [{k: (r.get(k) or "").strip() for k in WITHHELD_COLUMNS} for r in rows]
        for r in self.rows:
            if r["source_knob"] == "":
                r["source_knob"] = "base"
            if r["target_knob"] == "":
                r["target_knob"] = "base"

    def __len__(self) -> int:
        return len(self.rows)

    def blocks(self, src: dict, tgt: dict) -> bool:
        if not self.rows:
            return False
        sk, sv = view_of(src)
        tk, tv = view_of(tgt)
        classes = {src.get("assay_class", ""), tgt.get("assay_class", "")}
        for w in self.rows:
            if (w["source_knob"] == sk and _same_value(w["source_value"], sv)
                    and w["target_knob"] == tk and _same_value(w["target_value"], tv)
                    and (w["assay_class"] in ("", "*") or w["assay_class"] in classes)):
                return True
        return False


class OnionDataset(IterableDataset):
    """See the module docstring. `mode` in train | val | blind."""

    def __init__(self, tables_dir, mode: str, config: dict | None = None, seed: int = 0):
        super().__init__()
        if mode not in MODES:
            raise ValueError(f"mode {mode!r} not in {MODES}")
        self.config = dict(DEFAULTS)
        self.config.update({k: v for k, v in (config or {}).items() if v is not None})
        if mode == "blind" and not self.config.get("allow_blind"):
            raise RoleError("mode = blind needs config['allow_blind'] = true (gate G4)")
        if self.config["base_depth"] not in ("native", "fixed"):
            raise ValueError(f"base_depth {self.config['base_depth']!r} not in (native, fixed)")
        ref_map = self.config.get("base_ref_log2_depth")
        if ref_map is not None and (not isinstance(ref_map, dict)
                                    or set(ref_map) != set(C.ASSAY_CLASSES)):
            raise ValueError(f"base_ref_log2_depth needs one value per class {C.ASSAY_CLASSES}")
        for key, allowed in (("input_depth", INPUT_DEPTHS), ("mask_scheme", MASK_SCHEMES),
                             ("bin_mask_shape", BIN_MASK_SHAPES)):
            if self.config[key] not in allowed:
                raise ValueError(f"{key} {self.config[key]!r} not in {allowed}")
        if self.config["mask_scheme"] == "profile":
            self._init_mask_profile()
        self.train_halves = self.config.get("train_halves")
        if self.train_halves not in (None, "pairs"):
            raise ValueError(f"train_halves {self.train_halves!r} not in (None, 'pairs')")
        self.train_halves_prob = float(self.config.get("train_halves_prob", 1.0))
        if not 0.0 <= self.train_halves_prob <= 1.0:
            raise ValueError(f"train_halves_prob {self.train_halves_prob} not in [0, 1]")
        self.train_on_validation = bool(self.config["train_on_validation"])
        if self.train_on_validation and not self.config["final_model"]:
            raise RoleError("train_on_validation needs config['final_model'] = true (PI ruling "
                            "21: only the EIC model trains on validation tracks)")
        #: the roles that training reads (and that the average sums over)
        self.train_roles = ("train", "val") if self.train_on_validation else ("train",)
        self.dna_shift_bp = int(self.config["dna_shift_bp"])
        self.mode, self.seed = mode, int(seed)
        self.tables_dir = Path(tables_dir)
        self.L = int(self.config["context_bins"])
        self.qc_on_input = bool(self.config.get("qc_on_input"))
        self.K = C.k_input(self.config)

        rows = read_tsv(self.tables_dir / "measurements.tsv", MEASUREMENT_COLUMNS)
        self.rows = {}
        for r in rows:
            if r["measurement_id"] in self.rows:
                raise ValueError(f"duplicate measurement_id {r['measurement_id']!r}")
            if r["assay"] not in C.TRACK_INDEX:
                raise ValueError(f"{r['measurement_id']}: assay {r['assay']!r} not in the panel")
            if r["in_eic"] not in IN_EIC_VALUES:
                raise ValueError(f"{r['measurement_id']}: in_eic {r['in_eic']!r}")
            if not r["assay_class"]:
                r["assay_class"] = C.assay_class(r["assay"])
            self.rows[r["measurement_id"]] = r
        if mode == "train":
            self._refuse_addon_tables()
        #: t403: mode train never reads a listed defective file (tools/onion_eval/defective_rows.tsv,
        #: matched by id and counts sha256, so a rebuilt row is read); other modes leave the drop to
        #: score.py
        #: t434: `defective` is read in every mode, because `train_base` (the Average's source
        #: set) must name the same views the Average was built from, which is a train-mode build.
        from onion_eval import defective as D
        self.defective = frozenset(D.defective_ids(
            D.load(), {m: (r.get("sha256") or "").strip() for m, r in self.rows.items()}))
        self.dropped_defective = []
        if mode == "train":
            self.dropped_defective = sorted(self.defective)
            for m in self.defective:
                del self.rows[m]
        #: A4: measurement id -> QC cells of the `qc_table` side table (inputs only)
        self.qc_override: dict = {}
        if self.config.get("qc_table"):
            self._apply_qc_table(self.config["qc_table"])
        #: A4: measurement id -> QC cells measured on its pr1 half (None: no pr1 table)
        self.qc_pr1 = (self._read_qc_pr1(self.config["qc_table_pr1"])
                       if self.config.get("qc_table_pr1") else None)
        wp = self.tables_dir / "withheld.tsv"
        self.withheld = Withheld(read_tsv(wp, WITHHELD_COLUMNS) if wp.is_file() else [])
        self.encoder = CovariateEncoder(load_covariates_json(self.tables_dir / "covariates.json"))

        roles = self.train_roles if mode == "train" else ROLES[mode]
        self.allowed = {m for m, r in self.rows.items() if r["in_eic"] in roles}
        if mode != "train":                     # readable as a target; in no role set
            self.allowed |= {m for m, r in self.rows.items() if r["in_eic"] == EVALONLY}
        #: training tracks: (cell, assay) -> sorted measurement ids (train rows, plus val rows
        #: under train_on_validation)
        self.train_tracks = self.group_tracks(self.train_roles)
        self.train_cells = sorted({c for c, _ in self.train_tracks})
        #: the training-track base view of each (cell, assay), for the average. t434: a listed
        #: defective row is never a base view, in any mode. In mode train it is already out of
        #: `rows`; in the other modes `rows` keeps it (score.py drops it), so it is filtered here.
        #: A track whose every row is defective holds no base view, as in mode train.
        base_pool = {k: [m for m in v if m not in self.defective]
                     for k, v in self.train_tracks.items()}
        base_pool = {k: v for k, v in base_pool.items() if v}
        self._init_nodedup_base_view()
        if self.nd_base:
            nd_ids = set(self.nd_base.values())
            self.train_base = {k: min(v, key=lambda m: (m not in nd_ids,
                                                         view_of(self.rows[m])[0] != "base",
                                                         _base_rank(self.rows[m])))
                               for k, v in base_pool.items()}
        else:
            self.train_base = {k: min(v, key=lambda m: (view_of(self.rows[m])[0] != "base",
                                                         _base_rank(self.rows[m])))
                               for k, v in base_pool.items()}
        self._init_control_holdout()
        self._init_train_views()
        self._init_strength_draw()

        gdir = self.config.get("genome_dir") or (self.tables_dir.parent.parent / "genome")
        self._pool = _HandlePool()
        self.genome = GenomeView(Path(gdir), self._pool)
        if self.config.get("dna", "own") != "off" and not self.genome.has_dna:
            raise FileNotFoundError(f"{self.genome.dna_path}: missing (set dna = off to run "
                                    f"without sequence)")
        sizes = self.genome.chrom_sizes
        chroms = self.config.get("chroms") or [c for c in sizes
                                               if c not in self.config["exclude_chroms"]]
        self.n_bins = {c: int(sizes[c]) // C.RES for c in chroms}
        self.chroms = [c for c in chroms if self.n_bins[c] >= self.L]
        if not self.chroms:
            raise ValueError(f"no chromosome holds a {self.L}-bin window")
        self._h5: OrderedDict = OrderedDict()
        self._stores: dict = {}
        self._pid = os.getpid()
        self._rng = np.random.default_rng([self.seed, 0])
        emb = self.config.get("dna_embedding_h5")
        self.dna_emb_path = Path(emb) if emb else None
        if self.dna_emb_path is not None and not self.dna_emb_path.exists():
            raise FileNotFoundError(f"dna_embedding_h5 {self.dna_emb_path}: missing")
        self._init_extras()
        self._init_regions()

    def _init_strength_draw(self) -> None:
        """`target_strength_draw` (module docstring); read in train mode only."""
        cfg = self.config.get("target_strength_draw")
        self.strength = None
        if cfg is None or self.mode != "train":
            return
        if not isinstance(cfg, dict) or "sd_log2" not in cfg or "stats" not in cfg:
            raise ValueError("target_strength_draw: want a dict with `sd_log2` and `stats`")
        groups = set(STRENGTH_GROUPS) | {"sharp_active"}
        sd = {str(k): float(v) for k, v in dict(cfg["sd_log2"]).items()}
        if set(sd) != groups or min(sd.values()) < 0:
            raise ValueError(f"target_strength_draw.sd_log2 needs one SD >= 0 per group "
                             f"{sorted(groups)}; got {sd}")
        unknown = sorted(set(cfg) - set(STRENGTH_DEFAULTS) - {"sd_log2", "stats"})
        if unknown:
            raise ValueError(f"target_strength_draw: unknown keys {unknown}")
        st = {k: float(cfg.get(k, v)) for k, v in STRENGTH_DEFAULTS.items()}
        if not (st["limit_log2"] > 0 and st["share_per_log2"] > 0 and st["exponent_per_log2"] > 0
                and st["smooth_bins"] >= 1):
            raise ValueError(f"target_strength_draw: values out of range: {st}")
        head, rows = read_strength_stats(cfg["stats"])
        tracks, _ = self._sampled()
        miss = sorted(m for (_, a), ms in tracks.items() if a != C.CONTROL for m in ms
                      if m not in rows)
        if miss:
            raise ValueError(f"target_strength_draw: {cfg['stats']} lacks {len(miss)} training "
                             f"targets, e.g. {miss[:3]}")
        self.strength = {"sd": sd, "rows": rows, **st, "smooth_bins": int(st["smooth_bins"]),
                         "control_rate_mean": float(head.get("control_rate_mean") or 0.0)}

    def _strength_target(self, m: str, chrom: str, start: int, L: int, target_file: str,
                         depth_scale: float, draw: tuple, avg) -> tuple:
        """(counts int32 [L], depth scale of C') of an imputation target under the shift
        `draw` = (u, seed); see the module docstring."""
        st, (u, seed) = self.strength, draw
        row = st["rows"][m]
        rng = np.random.default_rng(int(seed))
        if u < 0:
            share = min(st["share_per_log2"] * -u, 0.95)
            shape = np.ones(L, np.float64)
            if avg is not None and st["control_rate_mean"] > 0:
                ctl = np.asarray(avg[:, C.TRACK_INDEX[C.CONTROL]], np.float64)
                if ctl.sum() > 0:
                    shape = ctl / st["control_rate_mean"]
            y = self.read(m, chrom, start, L, target_file)
            return strength_weaker(y, share, row["mean_counts"] * depth_scale * shape, rng), \
                depth_scale
        e = st["exponent_per_log2"] * u
        keep = strength_keep_prob(self.read(m, chrom, start, L, "pr1"), row["q99_pr1"],
                                  row["mean_pr1"], e, st["smooth_bins"])
        y = strength_stronger(self.read(m, chrom, start, L, "pr2"), keep, rng)
        return y, 0.5 * strength_kept_share(row, e)

    def _init_train_views(self) -> None:
        """`train_views` (module docstring, Training views); applied in train mode only."""
        tv = self.config.get("train_views")
        self.train_views = None
        self._sampled_cache = None
        if tv is None:
            return
        if isinstance(tv, str) or not list(tv):
            raise ValueError(f"train_views {tv!r}: want a non-empty list of view kinds")
        bad = sorted({str(k) for k in tv} - set(VIEW_KINDS))
        if bad:
            raise ValueError(f"train_views names {bad}; the view kinds are {VIEW_KINDS}")
        if self.mode != "train":
            return
        self.train_views = frozenset(str(k) for k in tv)
        if not self._sampled()[0]:
            raise ValueError(f"train_views {sorted(self.train_views)}: no training track "
                             f"keeps a view of these kinds")

    def _init_nodedup_base_view(self) -> None:
        """`nodedup_base_view` (module docstring): `nd_base` maps the deduplicated pooled base id
        of each converted unit to its `nodedup` id; `nd_not_target` holds the former ids;
        `nd_track_base` maps (cell, assay) to the sorted converted `nodedup` ids."""
        self.nd_base: dict = {}
        self.nd_not_target = frozenset()
        self.nd_track_base: dict = {}
        assays = self.config.get("nodedup_base_view")
        if assays is None:
            return
        if isinstance(assays, str) or not list(assays):
            raise ValueError(f"nodedup_base_view {assays!r}: want a non-empty list of assays")
        bad = sorted({str(a) for a in assays} - set(C.TRACK_INDEX))
        if bad:
            raise ValueError(f"nodedup_base_view names {bad}, which are not panel assays")
        assays = {str(a) for a in assays}
        units: dict = {}
        for m in sorted(self.rows):
            r = self.rows[m]
            if (r["in_eic"] not in self.train_roles or r["assay"] not in assays
                    or (r.get("unit") or "").strip() != "pooled"):
                continue
            v = view_of(r)
            if v not in (("base", ""), ("nodedup", "")):
                continue
            key = (r["cell"], r["assay"], (r.get("experiment") or "").strip(), r.get("layer", ""))
            slot = units.setdefault(key, {})
            if v[0] in slot:
                raise ValueError(f"nodedup_base_view: unit {key} holds two {v[0]} rows "
                                 f"({slot[v[0]]}, {m})")
            slot[v[0]] = m
        for (cell, assay, _, _), u in sorted(units.items()):
            if "base" in u and "nodedup" in u:
                self.nd_base[u["base"]] = u["nodedup"]
                self.nd_track_base.setdefault((cell, assay), []).append(u["nodedup"])
        self.nd_not_target = frozenset(self.nd_base)
        for k in self.nd_track_base:
            self.nd_track_base[k] = sorted(self.nd_track_base[k],
                                           key=lambda m: _base_rank(self.rows[m]))

    def _init_control_holdout(self) -> None:
        """`control_holdout_cells` (module docstring, Held-out controls); train mode only."""
        cells = self.config.get("control_holdout_cells")
        self.control_holdout = frozenset()
        if cells is None:
            return
        if isinstance(cells, str):
            raise ValueError(f"control_holdout_cells {cells!r}: want a list of cell ids")
        cells = {str(c) for c in cells}
        unknown = sorted(cells - {r["cell"] for r in self.rows.values()})
        if unknown:
            raise ValueError(f"control_holdout_cells names cells with no row: {unknown}")
        if self.mode == "train":
            self.control_holdout = frozenset(cells)

    def _sampled(self) -> tuple[dict, list]:
        """(tracks, cells) the training sampler draws from: `train_tracks` and `train_cells`
        without `train_views` and `control_holdout_cells`; else each track's views of the listed
        kinds, minus the control track of each held-out cell, tracks with none dropped, and the
        cells that keep a track."""
        if self.train_views is None and not self.control_holdout:
            return self.train_tracks, self.train_cells
        cache = self._sampled_cache
        if cache is None or cache[0] is not self.train_tracks:
            tracks = {}
            for k, mids in self.train_tracks.items():
                if k[1] == C.CONTROL and k[0] in self.control_holdout:
                    continue
                keep = [m for m in mids if self.train_views is None
                        or view_of(self.rows[m])[0] in self.train_views]
                if keep:
                    tracks[k] = keep
            cache = self._sampled_cache = (self.train_tracks, tracks,
                                           sorted({c for c, _ in tracks}))
        return cache[1], cache[2]

    def _init_regions(self) -> None:
        """`exclude_regions` / `train_regions` (pinned interface I); train mode only."""
        cfg = self.config
        self.excluded = self.regions = None
        self._exclude_rejections = 0
        self._region_record: dict = {}
        ex, tr = cfg.get("exclude_regions"), cfg.get("train_regions")
        if ex and tr:
            raise ValueError("exclude_regions and train_regions may not be given together")
        if self.mode != "train" or not (ex or tr):
            return
        path = Path(str(tr).replace("{seed}", str(self.seed))) if tr else Path(ex)
        raw = path.read_bytes()
        key = "train_regions" if tr else "exclude_regions"
        self._region_record = {key: str(path), f"{key}_sha256": hashlib.sha256(raw).hexdigest()}
        if ex:
            spec = json.loads(raw.decode("utf-8"))
            miss = [k for k in ("regions", "fit_regions", "region_bins") if k not in spec]
            if miss:
                raise ValueError(f"exclude_regions {path}: lacks {miss}")
            rb = int(spec["region_bins"])
            per: dict[str, list] = {}
            for chrom, start in list(spec["regions"]) + list(spec["fit_regions"]):
                per.setdefault(str(chrom), []).append(int(start))
            self.excluded = {}
            for chrom, starts in per.items():
                s = np.sort(np.asarray(starts, np.int64))
                self.excluded[chrom] = (s, np.maximum.accumulate(s + rb))
            return
        head, cols, rows = {}, None, []
        for line in raw.decode("utf-8").splitlines():
            if line.startswith("#"):
                k, _, v = line.lstrip("#").strip().partition("=")
                head[k.strip()] = v.strip()
            elif cols is None:
                cols = tuple(line.split("\t"))
            elif line.strip():
                rows.append(dict(zip(cols, line.split("\t"))))
        if head.get("roles_read") != "train":
            raise RoleError(f"train_regions {path}: no '# roles_read=train' header line; a region "
                            f"list must be built from training data only")
        if cols != REGION_LIST_COLUMNS:
            raise ValueError(f"train_regions {path}: columns {cols}, want {REGION_LIST_COLUMNS}")
        if not rows:
            raise ValueError(f"train_regions {path}: no rows")
        for r in rows:
            c, s, n = r["chrom"], int(r["start_bin"]), int(r["n_bins"])
            if c not in self.chroms:
                raise ValueError(f"train_regions {path}: chrom {c!r} is not a sampled chromosome")
            if n < self.L:
                raise ValueError(f"train_regions {path}: row {c}:{s} has n_bins {n} < the window "
                                 f"length {self.L}")
            if s < 0 or s + n > self.n_bins[c]:
                raise ValueError(f"train_regions {path}: row {c}:{s}+{n} leaves the chromosome")
        sw = np.asarray([float(r["sample_weight"]) for r in rows], np.float64)
        if (sw < 0).any() or not sw.sum() > 0:
            raise ValueError(f"train_regions {path}: sample weights must be >= 0 with a positive sum")
        self.regions = {"chrom": [r["chrom"] for r in rows],
                        "start": np.asarray([int(r["start_bin"]) for r in rows], np.int64),
                        "n_bins": np.asarray([int(r["n_bins"]) for r in rows], np.int64),
                        "stratum": [r["stratum"] for r in rows], "p": sw / sw.sum(),
                        "loss_weight": np.asarray([float(r["loss_weight"]) for r in rows],
                                                  np.float64)}

    def region_record(self) -> dict:
        """The path and sha256 of the region file read ({} without interface I's keys)."""
        return dict(self._region_record)

    def _refuse_addon_tables(self) -> None:
        """Mode train never reads add-on (evaluation-only) tables: RoleError when a row has
        `in_eic = evalonly` or `build_info.json` has the key `addon_of` (Amendment 4)."""
        x = sorted(m for m, r in self.rows.items() if r["in_eic"] == EVALONLY)
        if x:
            raise RoleError(f"{self.tables_dir}: {len(x)} row(s) with in_eic = {EVALONLY} "
                            f"(first {x[0]}); add-on tables are evaluation tables only and mode "
                            f"train may not read them")
        info = self.tables_dir / "build_info.json"
        if info.is_file():
            data = json.loads(info.read_text(encoding="utf-8"))
            if isinstance(data, dict) and "addon_of" in data:
                raise RoleError(f"{info}: has addon_of; add-on tables are evaluation tables "
                                f"only and mode train may not read them")

    def _init_extras(self) -> None:
        """Readers of the extra inputs (chunk XI); each only when its config key is set."""
        cfg = self.config
        self.rna = self.expression = self.cell_ids = None
        # t409 cross-cell context; absent = None and no batch key
        self.xcell = XC.NeighbourPool(self, cfg) if XC.enabled(cfg) else None
        self.aug_revcomp = bool(cfg.get("aug_revcomp"))
        if self.aug_revcomp and (cfg.get("dna") == "precomputed" or self.dna_emb_path is not None):
            raise ValueError("aug_revcomp with a frozen DNA embedding (dna = precomputed or "
                             "dna_embedding_h5): a flipped embedding is not the embedding of the "
                             "reverse strand; use dna = own")
        if cfg.get("rna_track"):
            d = cfg.get("rna_h5_dir")
            if not d or not Path(d).is_dir():
                raise FileNotFoundError(f"rna_track needs the directory rna_h5_dir, got {d!r}")
            self.rna = RnaTracks(d)
        if cfg.get("cell_vector"):
            tsv = cfg.get("expression_tsv")
            if not tsv or not Path(tsv).is_file():
                raise FileNotFoundError(f"cell_vector needs the file expression_tsv, got {tsv!r}")
            self.expression = Expression(tsv, Path(tsv).parent / "genes.tsv",
                                         train_cells=self.train_cells)
            n_genes = int(cfg.get("n_genes", N_GENES))
            if self.expression.n_genes != n_genes:
                raise ValueError(f"{tsv}: genes.tsv lists {self.expression.n_genes} genes; the "
                                 f"config's n_genes is {n_genes}")
        cid_eval = cfg.get("cell_id_eval", "own")
        if cid_eval not in ("own", "unknown"):
            raise ValueError(f"cell_id_eval {cid_eval!r}: want 'own' or 'unknown'")
        if cid_eval == "unknown" and (self.mode == "train" or not cfg.get("cell_embedding")):
            raise ValueError("cell_id_eval = unknown applies to modes val and blind of a "
                             "cell_embedding run only")
        self.cell_id_unknown = cid_eval == "unknown"
        if cfg.get("cell_embedding"):
            self.cell_ids = cell_index(self.tables_dir)
            n = cfg.get("n_cells")
            if n != len(self.cell_ids):
                raise ValueError(f"cell_embedding: config n_cells = {n!r}, but measurements.tsv "
                                 f"has {len(self.cell_ids)} training cells (set n_cells to it)")

    def _extra_keys(self, cell: str, chrom: str, start: int, L: int) -> dict:
        """The keys of pinned interface E for one window; {} with no extra key set."""
        out = {}
        if self.rna is not None:
            self._fresh()
            x, ok = self.rna.window(cell, chrom, start, L)
            out["x_rna"] = torch.from_numpy(x)
            out["x_rna_avail"] = torch.tensor(bool(ok))
        if self.expression is not None:
            v, ok = self.expression.vector(cell)
            out["x_cell_vec"] = torch.from_numpy(v)
            out["x_cell_vec_avail"] = torch.tensor(bool(ok))
        if self.cell_ids is not None:
            cid = 0 if self.cell_id_unknown else int(self.cell_ids.get(cell, 0))
            out["cell_id"] = torch.tensor(cid, dtype=torch.int64)
        return out

    def _apply_qc_table(self, path) -> None:
        """Read the side table: the 7 QC columns of every row it lists (empty cells too: the side
        table is the source for the rows it holds) replace those of measurements.tsv IN C ONLY
        (`qc_input_row`). The dataset rows keep the frozen values, so a target's `frag_len`, which
        the signal-space scoring reads, is the same with and without the table (A4). Rows it does
        not list keep the values of measurements.tsv. Ids that measurements.tsv lacks are ignored
        and counted."""
        self.qc_table_rows, self.qc_table_unknown = 0, 0
        for r in read_tsv(path, QC_TABLE_COLUMNS):
            if r["measurement_id"] not in self.rows:
                self.qc_table_unknown += 1
                continue
            self.qc_override[r["measurement_id"]] = {c: (r.get(c) or "").strip()
                                                     for c in C.QC_COLUMNS}
            self.qc_table_rows += 1

    def _read_qc_pr1(self, path) -> dict:
        """A4: the pr1-half QC side table, measurement id -> {QC column: cell}."""
        out = {}
        for r in read_tsv(path, QC_TABLE_COLUMNS):
            if r["measurement_id"] in out:
                raise ValueError(f"{path}: duplicate measurement_id {r['measurement_id']!r}")
            out[r["measurement_id"]] = {c: (r.get(c) or "").strip() for c in C.QC_COLUMNS}
        return out

    def qc_input_row(self, m: str, r: dict, input_file: str, targets: list) -> dict:
        """A4: the row whose QC cells describe input `m` read from `input_file`, given the
        window's `targets`. Returns `r` itself when nothing changes (so a default batch is
        untouched), else a copy with the QC cells replaced."""
        out = r
        if m in self.qc_override:
            out = {**r, **self.qc_override[m]}
        if input_file == "pr1" and self.qc_pr1 is not None:
            out = {**r, **self.qc_pr1.get(m, {c: "" for c in C.QC_COLUMNS})}
        # NRF/PBC of an input other than a nodedup view come from reads it does not hold (the
        # reads before duplicate removal of its library); a nodedup target of the same experiment
        # (any unit: a replicate's pre-dedup reads are a subset of the pooled nodedup's) holds them
        exp = (r.get("experiment") or "").strip()
        if view_of(r)[0] != "nodedup" and any(
                view_of(self.rows[t])[0] == "nodedup"
                and (self.rows[t].get("experiment") or "").strip() == exp
                for t in targets):
            out = {**out, **{c: "" for c in PBC_COLUMNS}}
        return out

    def group_tracks(self, roles: tuple) -> dict:
        """(cell, assay) -> sorted measurement ids of the rows whose `in_eic` is in `roles`.
        An `evalonly` row is never grouped, even when `roles` names it."""
        out: dict[tuple, list] = {}
        for m in sorted(self.rows):
            r = self.rows[m]
            if r["in_eic"] in roles and r["in_eic"] != EVALONLY:
                out.setdefault((r["cell"], r["assay"]), []).append(m)
        return out

    # ---------------------------------------------------------------- reading

    def check_row(self, mid: str) -> dict:
        """The row of `mid`, or RoleError when this mode may not read it."""
        if mid not in self.rows:
            raise KeyError(f"measurement {mid!r} not in measurements.tsv")
        if mid not in self.allowed:
            raise RoleError(f"{mid}: in_eic = {self.rows[mid]['in_eic']} is not readable in "
                            f"mode {self.mode!r}")
        return self.rows[mid]

    def _close_all(self) -> None:
        for f in self._h5.values():
            try:
                f.close()
            except Exception:  # pragma: no cover - best effort
                pass
        self._h5 = OrderedDict()

    def _fresh(self) -> None:
        if os.getpid() != self._pid:            # forked DataLoader worker: drop parent handles
            self._h5, self._stores, self._pid = OrderedDict(), {}, os.getpid()
            self._pool = _HandlePool()
            self.genome = GenomeView(self.genome.dir, self._pool)
            if getattr(self, "rna", None) is not None:
                self.rna = RnaTracks(self.rna.dir)

    def __getstate__(self) -> dict:
        """Pickle without open handles (DataLoader workers under spawn)."""
        state = dict(self.__dict__)
        state["_h5"], state["_stores"], state["_pid"] = OrderedDict(), {}, -1
        state["_pool"] = _HandlePool()
        state["genome"] = GenomeView(self.genome.dir, state["_pool"])
        return state

    def _h5file(self, path: Path):
        f = self._h5.get(path)
        if f is not None:
            self._h5.move_to_end(path)
            return f
        while len(self._h5) >= int(self.config["max_open_files"]):
            _, old = self._h5.popitem(last=False)
            old.close()
        f = self._h5[path] = h5py.File(path, "r")
        return f

    def read(self, mid: str, chrom: str, start: int, L: int | None = None,
             which: str = "counts") -> np.ndarray:
        """int32 [L] counts of one measurement; bins past the chromosome end are 0."""
        row = self.check_row(mid)
        if which not in FILES:
            raise ValueError(f"which {which!r} not in {FILES}")
        self._fresh()
        L = self.L if L is None else int(L)
        path = row["counts_path"]
        out = np.zeros(L, dtype=np.int32)
        if path.startswith("h5:"):
            p = Path(path[3:])
            if which != "counts":
                p = p.parent / f"{which}.h5"
            ds = self._h5file(p)[chrom]
            end = min(start + L, ds.shape[0])
            if end > start:
                out[: end - start] = ds[start:end]
            return out
        if path.startswith("store:"):
            if which != "counts":
                raise ValueError(f"{mid}: a store: path has no pseudoreplicate halves")
            root, bios, assay = path[len("store:"):].rsplit(":", 2)
            corpus = self._stores.get(root)
            if corpus is None:
                corpus = self._stores[root] = CorpusStore(root)
            bs = corpus[bios]
            end = min(start + L, bs.n_bins(chrom))
            if end > start:
                if assay == C.CONTROL:
                    v = bs.control(chrom, start, end)[:, 0]
                else:
                    v = bs[assay].counts(chrom, start, end)
                out[: end - start] = v
            knob, value = view_of(row)
            if knob == "depth":
                rng = np.random.default_rng(np.random.SeedSequence(
                    [stable_hash(mid), stable_hash(chrom), int(start)]))
                out = thin_counts(out, 1.0 / float(value), rng).astype(np.int32)
            return out
        raise ValueError(f"{mid}: counts_path {path!r} is neither h5: nor store:")

    def dna(self, chrom: str, start: int, L: int | None = None) -> np.ndarray:
        L = self.L if L is None else int(L)
        if self.dna_shift_bp:
            return self._dna_shifted(chrom, start, L)
        out = np.full(L * C.RES, 4, dtype=np.uint8)
        end_bp = min((start + L) * C.RES, self.genome.chrom_sizes[chrom]) \
            if self.genome.has_dna else 0
        if end_bp > start * C.RES:
            self._fresh()
            v = self.genome.dna(chrom, start * C.RES, end_bp)
            out[: v.shape[0]] = v
        return out

    def _dna_shifted(self, chrom: str, start: int, L: int) -> np.ndarray:
        """The wrong-locus control: base i of the window is base (start*25 + i + shift) mod the
        chromosome length of the same chromosome."""
        out = np.full(L * C.RES, 4, dtype=np.uint8)
        if not self.genome.has_dna:
            return out
        self._fresh()
        size = int(self.genome.chrom_sizes[chrom])
        pos = (start * C.RES + self.dna_shift_bp) % size
        k = 0
        while k < out.shape[0]:
            n = min(out.shape[0] - k, size - pos)
            out[k:k + n] = self.genome.dna(chrom, pos, pos + n)
            k += n
            pos = 0
        return out

    def _emb_dataset(self, chrom: str):
        p = self.dna_emb_path
        if p.is_dir():
            return self._h5file(p / f"{chrom}.h5")["emb"]
        obj = self._h5file(p)[chrom]
        return obj["emb"] if isinstance(obj, h5py.Group) else obj

    def dna_emb(self, chrom: str, start: int, L: int | None = None) -> np.ndarray:
        """float32 [L, d_emb] of the precomputed DNA embedding; 0 past the chromosome end.
        Under `dna_shift_bp` the rows come from start + dna_shift_bp // 25, wrapping."""
        L = self.L if L is None else int(L)
        self._fresh()
        ds = self._emb_dataset(chrom)
        n, d = int(ds.shape[0]), int(ds.shape[1])
        out = np.zeros((L, d), np.float32)
        if not self.dna_shift_bp:
            end = min(start + L, n)
            if end > start:
                out[: end - start] = ds[start:end]
            return out
        pos, k = (start + self.dna_shift_bp // C.RES) % n, 0
        while k < L:
            m = min(L - k, n - pos)
            out[k:k + m] = ds[pos:pos + m]
            k += m
            pos = 0
        return out

    # ---------------------------------------------------------------- withheld

    def _compatible(self, cand_in, cand_out, accepted) -> bool:
        rows = self.rows
        ri = rows[cand_in] if cand_in else None
        ro = rows[cand_out]
        if ri is not None and self.withheld.blocks(ri, ro):
            return False
        for a_in, a_out in accepted:
            if ri is not None and self.withheld.blocks(ri, rows[a_out]):
                return False
            if a_in is not None and self.withheld.blocks(rows[a_in], ro):
                return False
        return True

    def window_violations(self, inputs: list, targets: list) -> list:
        """Every (input, target) pair of a window that `withheld.tsv` lists."""
        return [(i, t) for i in inputs for t in targets
                if self.withheld.blocks(self.rows[i], self.rows[t])]

    # ---------------------------------------------------------------- training plan

    def _overlaps_excluded(self, chrom: str, start: int) -> bool:
        """True when [start, start + L) overlaps a region of `exclude_regions`."""
        hit = self.excluded.get(chrom)
        if hit is None:
            return False
        starts, end_max = hit
        i = int(np.searchsorted(starts, start + self.L, side="left")) - 1
        return i >= 0 and int(end_max[i]) > start

    def window_span(self, meta: dict) -> tuple:
        """(chrom, start bin, n bins) of a window's `meta` in the unit of `exclude_windows` (25 bp
        bins). `ResDataset` overrides it (item A7)."""
        return meta["chrom"], meta["start_bin"], self.L

    def exclude_windows(self, intervals) -> None:
        """Reject every training start whose window overlaps one of `intervals` ((chrom, start
        bin, n bins) triples), through the `exclude_regions` draw above. Used by the train loop's
        `heldout_loss` (its held-out windows) and to keep those windows off the evaluation regions.
        Train mode only, and not with `exclude_regions` or `train_regions`."""
        if self.mode != "train" or self.excluded is not None or self.regions is not None:
            raise ValueError("exclude_windows: train mode without exclude_/train_regions only")
        per: dict[str, list] = {}
        for chrom, start, n in intervals:
            per.setdefault(str(chrom), []).append((int(start), int(start) + int(n)))
        self.excluded = {}
        for chrom, iv in per.items():
            iv.sort()
            self.excluded[chrom] = (np.asarray([s for s, _ in iv], np.int64),
                                    np.maximum.accumulate(np.asarray([e for _, e in iv], np.int64)))

    def _draw_region(self, rng) -> tuple[str, int, int]:
        """`train_regions`: (chrom, start, row index). A row by sample weight, then a start uniform
        in the row; a failed mask test redraws the start in the same row (8 tries, then the best)."""
        self._fresh()
        reg = self.regions
        i = int(rng.choice(len(reg["p"]), p=reg["p"]))
        chrom, s0 = reg["chrom"][i], int(reg["start"][i])
        span = int(reg["n_bins"][i]) - self.L + 1
        best = None
        for _ in range(8):
            start = s0 + int(rng.integers(0, span))
            if not self.genome.has_mask:
                return chrom, start, i
            frac = float(self.genome.mask(chrom, start, start + self.L).mean())
            if frac >= self.config["min_valid_frac"]:
                return chrom, start, i
            if best is None or frac > best[0]:
                best = (frac, start)
        return chrom, best[1], i

    def _draw_locus(self, rng) -> tuple[str, int]:
        self._fresh()
        w = np.asarray([self.n_bins[c] - self.L + 1 for c in self.chroms], dtype=np.float64)
        best = None
        excl = self.excluded is not None
        for _ in range(EXCLUDE_TRIES if excl else 8):
            chrom = self.chroms[int(rng.choice(len(self.chroms), p=w / w.sum()))]
            start = int(rng.integers(0, self.n_bins[chrom] - self.L + 1))
            if excl and self._overlaps_excluded(chrom, start):
                self._exclude_rejections += 1  # interface I: rejected, drawn again
                continue
            if not self.genome.has_mask:
                return chrom, start
            frac = float(self.genome.mask(chrom, start, start + self.L).mean())
            if frac >= self.config["min_valid_frac"]:
                return chrom, start
            if best is None or frac > best[0]:
                best = (frac, chrom, start)
        if best is None:
            raise RuntimeError(f"exclude_regions: no start of {EXCLUDE_TRIES} tries is free of the "
                               f"listed regions")
        return best[1], best[2]

    def plan(self, rng: np.random.Generator) -> dict:
        """One training window's choices, without reading counts."""
        if self.mode != "train":
            raise RuntimeError("plan() is the training sampler; use window() or iterate")
        tracks, cells = self._sampled()
        cell = cells[int(rng.integers(len(cells)))]
        row = None
        if self.regions is not None:
            chrom, start, row = self._draw_region(rng)
        else:
            self._exclude_rejections = 0
            chrom, start = self._draw_locus(rng)
        assays = sorted(a for c, a in tracks if c == cell)
        order = [assays[i] for i in rng.permutation(len(assays))]
        masked = self._masked_set(cell, order, rng)
        if len(assays) > 1 and len(masked) == len(assays):
            masked.discard(order[0])
        if len(assays) == 1:
            masked = set()
        accepted, entries = [], []
        for a in order:
            views = tracks[(cell, a)]
            for v_in, v_out in self._candidates(a in masked, views, rng):
                if v_out in getattr(self, "nd_not_target", ()):
                    continue
                if self._compatible(v_in, v_out, accepted):
                    accepted.append((v_in, v_out))
                    kind = (C.KIND_IMPUTE if v_in is None
                            else C.KIND_SAME if v_in == v_out else C.KIND_CORRECT)
                    entries.append((a, v_in, v_out, kind))
                    break
        out = {"cell": cell, "chrom": chrom, "start_bin": start, "entries": entries}
        if row is not None:
            out["loss_weight"] = float(self.regions["loss_weight"][row])
            out["stratum"] = self.regions["stratum"][row]
        if self.excluded is not None:
            out["exclude_rejections"] = self._exclude_rejections
        return out

    def _masked_set(self, cell: str, order: list, rng) -> set:
        """The tracks masked whole in one training window (`mask_scheme`). Only which of the
        cell's training tracks are inputs changes; the candidate views stay training views."""
        scheme = self.config["mask_scheme"]
        if scheme == "profile":
            if rng.random() < self.mask_profile_prob:
                masked = self._profile_masked(order, rng)
                if masked is not None:
                    return masked
            scheme = "uniform"
        if scheme == "uniform":
            lo, hi = self.config["mask_prob_range"]
            p_mask = float(rng.uniform(lo, hi))
            return {a for a in order if rng.random() < p_mask}
        if scheme == "dirichlet":
            alpha = float(self.config["mask_dirichlet_alpha"])
            share = float(rng.dirichlet([alpha, alpha])[0])
            n_vis = int(round(share * len(order)))
            return set(order[n_vis:])
        # panel: copy the missing-assay pattern of another training cell
        tracks, cells = self._sampled()
        others = [c for c in cells if c != cell]
        if not others:
            return set()
        donor = others[int(rng.integers(len(others)))]
        return {a for a in order if (donor, a) not in tracks}

    def _init_mask_profile(self) -> None:
        """`mask_scheme: profile` (module docstring): check and freeze the profile."""
        prof, prob = self.config.get("mask_profile"), self.config.get("mask_profile_prob")
        if not isinstance(prof, list) or not prof:
            raise ValueError("mask_scheme profile needs a non-empty list mask_profile")
        if prob is None or not 0.0 <= float(prob) <= 1.0:
            raise ValueError(f"mask_profile_prob {prob!r} not in [0, 1]")
        cells, weights = [], []
        for e in prof:
            n, k, w = int(e["n_inputs"]), int(e["n_same"]), float(e["weight"])
            if n < 1 or not 0 <= k <= n or not w > 0:
                raise ValueError(f"mask_profile entry {e!r}: want n_inputs >= 1, "
                                 f"0 <= n_same <= n_inputs, weight > 0")
            cells.append((n, k))
            weights.append(w)
        self.mask_profile_prob = float(prob)
        self.mask_profile_cells = cells
        self.mask_profile_weights = np.asarray(weights, dtype=np.float64)

    @staticmethod
    def _profile_class(track: str):
        c = C.assay_class(track)
        return "accessibility" if c.startswith("accessibility") else (
            None if c == "control" else c)

    def _profile_masked(self, order: list, rng):
        """One profile draw for a window (module docstring, `profile`); None when the window's
        tracks fill no cell of the profile."""
        anchor = next((a for a in order if a != C.CONTROL), None)
        if anchor is None:
            return None
        g = self._profile_class(anchor)
        rest = [a for a in order if a != anchor]
        same = [a for a in rest if self._profile_class(a) == g]
        other = [a for a in rest if self._profile_class(a) != g]
        ok = [i for i, (n, k) in enumerate(self.mask_profile_cells)
              if k <= len(same) and n - k <= len(other)]
        if not ok:
            return None
        w = self.mask_profile_weights[ok]
        n, k = self.mask_profile_cells[ok[int(rng.choice(len(ok), p=w / w.sum()))]]

        def ranked(pool, priority):
            return ([a for a in priority if a in pool]
                    + [a for a in pool if a not in priority])

        visible = ranked(same, PROFILE_SAME_PRIORITY)[:k]
        others = [a for a in ranked(other, PROFILE_OTHER_PRIORITY) if a != C.CONTROL]
        if C.CONTROL in other:
            others = [C.CONTROL] + others if n >= 2 else others + [C.CONTROL]
        visible += others[:n - k]
        return set(order) - set(visible)

    def _candidates(self, masked: bool, views: list, rng) -> list:
        vs = [views[i] for i in rng.permutation(len(views))]
        impute = [(None, v) for v in vs]
        if masked:
            return impute
        first_in = vs[0]
        others = [v for v in vs if v != first_in]
        p_same = self.config["same_view_prob"]
        same = rng.random() < p_same or not others
        first = (first_in, first_in) if same else (first_in, others[0])
        if p_same >= 1.0:              # same-view pairs only, also in the fallback list
            rest = [(v, v) for v in vs if (v, v) != first]
        else:
            rest = [(i, o) for i in vs for o in vs if (i, o) != first]
        rest = [rest[j] for j in rng.permutation(len(rest))] if rest else []
        return [first] + rest + impute

    # ---------------------------------------------------------------- materialise

    def _base_view(self, row: dict) -> str | None:
        """The base view of a target's track among the rows this mode may read. An `evalonly`
        row is never a candidate; an `evalonly` target is its own base view."""
        if row["in_eic"] == EVALONLY:
            return row["measurement_id"]
        nd = [m for m in getattr(self, "nd_track_base", {}).get((row["cell"], row["assay"]), ())
              if m in self.allowed]
        if nd:
            return nd[0]
        cands = [m for m in self.allowed
                 if self.rows[m]["cell"] == row["cell"] and self.rows[m]["assay"] == row["assay"]
                 and view_of(self.rows[m])[0] == "base" and self.rows[m]["in_eic"] != EVALONLY]
        return min(cands, key=lambda m: _base_rank(self.rows[m])) if cands else None

    def _base_leg(self, mid: str, chrom: str, start: int, L: int) -> tuple:
        """(c_base float32[K_META], y_base int32[L]) for a target's track (D15)."""
        r = self.rows[mid]
        base = self._base_view(r)
        if base is None:
            return np.zeros(C.K_META, np.float32), np.zeros(L, np.int32)
        br = self.rows[base]
        c = self.encoder.c_out(br)
        y = self.read(base, chrom, start, L)
        if self.config["base_depth"] == "fixed":
            ref = float((self.config.get("base_ref_log2_depth")
                         or FIXED_BASE_LOG2_DEPTH)[br["assay_class"]])
            if c[C.LOG2_DEPTH_COL] > ref:
                q = 2.0 ** (ref - float(c[C.LOG2_DEPTH_COL]))
                rng = np.random.default_rng(np.random.SeedSequence(
                    [stable_hash(base), stable_hash(chrom), int(start), 15]))
                y = thin_counts(y, 1.0 / q, rng).astype(np.int32)
                c = c.copy()
                c[C.LOG2_DEPTH_COL] = ref
        return c, y

    def window(self, chrom: str, start_bin: int, inputs: list, targets: list, *,
               target_file: str = "counts", target_depth_scale: float | None = None,
               input_file: str = "counts", input_depth_scale: float | None = None,
               x_bin_mask: np.ndarray | None = None, avg: bool | None = None,
               extra_meta: dict | None = None, halves_tracks=None,
               strength_draws: dict | None = None) -> dict:
        """One explicit window (no B axis). Kind per target: 1 when its track is not an input,
        3 when the input is the same measurement read from the same file, else 2. In training
        mode a withheld combination raises WithheldError. `x_bin_mask` [L, A] is applied to
        available tracks. A depth scale left None is 0.5 for a pr1/pr2 half and 1 otherwise.
        `control_input` / `predict_control` false drop the control from inputs / targets.
        `halves_tracks` (assay names; `train_halves`): on these tracks the input reads `pr1` and
        the target `pr2`, both at depth scale 0.5, and the kind is 3 when the input and target
        are one measurement, else 2. None: no track is halved and meta is unchanged.
        `strength_draws` {assay: (u, seed)} (`target_strength_draw`): the imputation targets of
        these tracks are read under the strength shift u. None: nothing changes.
        """
        halved = frozenset(halves_tracks or ())
        L = self.L
        if input_depth_scale is None:
            input_depth_scale = 0.5 if input_file in HALVES else 1.0
        if target_depth_scale is None:
            target_depth_scale = 0.5 if target_file in HALVES else 1.0
        rows_in = [self.check_row(m) for m in inputs]
        rows_out = [self.check_row(m) for m in targets]
        x_in = [m for m, r in zip(inputs, rows_in) if r["in_eic"] == EVALONLY]
        if x_in:
            raise RoleError(f"{x_in}: in_eic = {EVALONLY} is a target only, never an input")
        cells = {r["cell"] for r in rows_in + rows_out}
        if len(cells) != 1:
            raise ValueError(f"a window holds one cell; got {sorted(cells)}")
        cell = cells.pop()
        if self.mode == "train":
            bad = self.window_violations(inputs, targets)
            if bad:
                raise WithheldError(f"withheld combinations requested in training: {bad}")
        if not self.config["control_input"]:
            keep = [i for i, r in enumerate(rows_in) if r["assay"] != C.CONTROL]
            inputs, rows_in = [inputs[i] for i in keep], [rows_in[i] for i in keep]
        if not self.config["predict_control"]:
            keep = [i for i, r in enumerate(rows_out) if r["assay"] != C.CONTROL]
            targets, rows_out = [targets[i] for i in keep], [rows_out[i] for i in keep]
        x_counts = np.zeros((L, C.A), np.int32)
        y_counts = np.zeros((L, C.A), np.int32)
        x_avail = np.zeros(C.A, bool)
        y_avail = np.zeros(C.A, bool)
        y_kind = np.zeros(C.A, np.uint8)
        c_in = np.zeros((C.A, self.K), np.float32)
        c_out = np.zeros((C.A, C.K_META), np.float32)
        m_in, m_out = [""] * C.A, [""] * C.A
        fixed_in = self.config["input_depth"] == "fixed"
        native_x: dict[int, np.ndarray] = {}
        avg_arr = None                    # the window's average, when a strength draw read it
        two = bool(self.config.get("two_step"))
        if two:
            c_base = np.zeros((C.A, C.K_META), np.float32)
            y_base = np.zeros((L, C.A), np.int32)
        for m, r in zip(inputs, rows_in):
            t = C.TRACK_INDEX[r["assay"]]
            if x_avail[t]:
                raise ValueError(f"two inputs for track {r['assay']}")
            x_avail[t] = True
            m_in[t] = m
            f_in, s_in = (("pr1", 0.5) if r["assay"] in halved
                          else (input_file, input_depth_scale))
            x_counts[:, t] = self.read(m, chrom, start_bin, L, f_in)
            c_in[t] = self.encoder.c_in(
                self.qc_input_row(m, r, f_in, targets) if self.qc_on_input else r,
                self.qc_on_input, s_in)
            if fixed_in:
                ref = FIXED_BASE_LOG2_DEPTH[r["assay_class"]]
                if c_in[t, C.LOG2_DEPTH_COL] > ref:
                    native_x[t] = x_counts[:, t].copy()
                    q = 2.0 ** (ref - float(c_in[t, C.LOG2_DEPTH_COL]))
                    rng = np.random.default_rng(np.random.SeedSequence(
                        [stable_hash(m), stable_hash(f_in), stable_hash(chrom),
                         int(start_bin), 16]))
                    x_counts[:, t] = thin_counts(x_counts[:, t], 1.0 / q, rng)
                    c_in[t, C.LOG2_DEPTH_COL] = ref
        for m, r in zip(targets, rows_out):
            t = C.TRACK_INDEX[r["assay"]]
            if y_avail[t]:
                raise ValueError(f"two targets for track {r['assay']}")
            y_avail[t] = True
            m_out[t] = m
            if m_in[t] and r["assay"] in halved:   # read-disjoint pair: pr1 -> pr2
                y_kind[t] = C.KIND_SAME if m_in[t] == m else C.KIND_CORRECT
                y_counts[:, t] = self.read(m, chrom, start_bin, L, "pr2")
                c_out[t] = self.encoder.c_out(r, 0.5)
                if two:
                    c_base[t], y_base[:, t] = self._base_leg(m, chrom, start_bin, L)
                continue
            same = m_in[t] == m and target_file == input_file
            y_kind[t] = (C.KIND_IMPUTE if not m_in[t]
                         else C.KIND_SAME if same else C.KIND_CORRECT)
            draw = strength_draws.get(r["assay"]) if strength_draws else None
            if draw is not None and not m_in[t] and draw[0] != 0.0:
                if draw[0] < 0 and avg_arr is None:
                    avg_arr = self.average(cell, chrom, start_bin, L)
                y_counts[:, t], scale = self._strength_target(
                    m, chrom, start_bin, L, target_file, target_depth_scale, draw, avg_arr)
                c_out[t] = self.encoder.c_out(r, scale)
                if two:
                    c_base[t], y_base[:, t] = self._base_leg(m, chrom, start_bin, L)
                continue
            if same:                       # a thinned input keeps its native target
                y_counts[:, t] = native_x[t] if t in native_x else x_counts[:, t]
            else:
                y_counts[:, t] = self.read(m, chrom, start_bin, L, target_file)
            c_out[t] = self.encoder.c_out(r, target_depth_scale)
            if two:
                c_base[t], y_base[:, t] = self._base_leg(m, chrom, start_bin, L)
        bmask = np.zeros((L, C.A), bool)
        if x_bin_mask is not None:
            bmask = np.asarray(x_bin_mask, bool) & x_avail[None, :]
        x_counts[bmask] = 0
        win = {
            "x_counts": torch.from_numpy(x_counts), "x_avail": torch.from_numpy(x_avail),
            "x_bin_mask": torch.from_numpy(bmask),
            "x_dna": torch.from_numpy(self.dna(chrom, start_bin, L)),
            "c_in": torch.from_numpy(c_in), "c_out": torch.from_numpy(c_out),
            "y_counts": torch.from_numpy(y_counts), "y_avail": torch.from_numpy(y_avail),
            "y_kind": torch.from_numpy(y_kind),
        }
        if two:
            win["c_base"] = torch.from_numpy(c_base)
            win["y_base"] = torch.from_numpy(y_base)
        if self.dna_emb_path is not None:
            win["x_dna_emb"] = torch.from_numpy(self.dna_emb(chrom, start_bin, L))
        if avg if avg is not None else self.config.get("average_input"):
            win["avg"] = torch.from_numpy(avg_arr if avg_arr is not None
                                          else self.average(cell, chrom, start_bin, L))
        if self.xcell is not None:
            win.update(self.xcell.window(cell, list(inputs), chrom, start_bin, L,
                                         C.TRACK_INDEX, C.A))
        win.update(self._extra_keys(cell, chrom, start_bin, L))
        meta = {"cell": cell, "chrom": chrom, "start_bin": int(start_bin),
                "inputs": list(inputs), "targets": list(targets),
                "measurements_in": m_in, "measurements_out": m_out,
                "input_file": input_file, "target_file": target_file}
        if halves_tracks is not None:
            meta["halves_tracks"] = sorted(halved)
        meta.update(extra_meta or {})
        win["meta"] = meta
        return win

    def materialize(self, plan: dict, rng: np.random.Generator) -> dict:
        inputs = [e[1] for e in plan["entries"] if e[1] is not None]
        targets = [e[2] for e in plan["entries"]]
        bm = np.zeros((self.L, C.A), bool)
        for a, v_in, v_out, kind in plan["entries"]:
            if kind == C.KIND_SAME:
                bm[:, C.TRACK_INDEX[a]] = self._bin_mask(rng, self.config["bin_mask_shape"])
        halves = None
        if self.train_halves == "pairs":            # read-disjoint pairs (C29); else no draw
            p = self.train_halves_prob
            halves = [a for a, v_in, v_out, kind in plan["entries"]
                      if kind in (C.KIND_SAME, C.KIND_CORRECT)
                      and (p >= 1.0 or rng.random() < p)]
        draws = None
        if self.strength is not None:               # `target_strength_draw`; else no draw
            st, draws = self.strength, {}
            for a, v_in, v_out, kind in plan["entries"]:
                if kind == C.KIND_IMPUTE and a != C.CONTROL:
                    u = float(np.clip(rng.normal(0.0, st["sd"][strength_group(a)]),
                                      -st["limit_log2"], st["limit_log2"]))
                    draws[a] = (u, int(rng.integers(2 ** 62)))
        win = self.window(plan["chrom"], plan["start_bin"], inputs, targets, x_bin_mask=bm,
                          extra_meta={"kinds": {e[0]: int(e[3]) for e in plan["entries"]}},
                          halves_tracks=halves, strength_draws=draws)
        if draws is not None:
            win["meta"] = dict(win["meta"], strength_draw={a: d[0] for a, d in draws.items()})
        if self.aug_revcomp and rng.random() < REVCOMP_PROB:   # training windows only
            win = revcomp_window(win)
            win["meta"] = dict(win["meta"], revcomp=True)
        if "loss_weight" in plan:                               # interface I: train_regions
            win["w_window"] = torch.tensor(plan["loss_weight"], dtype=torch.float32)
            win["meta"] = dict(win["meta"], stratum=plan["stratum"])
        if "exclude_rejections" in plan:                        # interface I: exclude_regions
            win["meta"] = dict(win["meta"], exclude_rejections=plan["exclude_rejections"])
        return win

    def _bin_mask(self, rng, shape: str = "random") -> np.ndarray:
        if shape == "span":
            return self._span_mask(rng)
        col = rng.random(self.L) < float(self.config["bin_mask_frac"])
        if not col.any():
            col[int(rng.integers(self.L))] = True
        return col

    def _span_mask(self, rng) -> np.ndarray:
        """Union of spans of `bin_mask_span_bins` bins at uniform starts; the span count is
        round(bin_mask_frac * L / span), at least 1, so about that fraction is hidden. At least
        one bin stays visible."""
        span = max(1, min(int(self.config["bin_mask_span_bins"]), self.L - 1))
        k = max(1, int(round(float(self.config["bin_mask_frac"]) * self.L / span)))
        col = np.zeros(self.L, bool)
        for s in rng.integers(0, self.L - span + 1, size=k):
            col[int(s):int(s) + span] = True
        if col.all():
            col[int(rng.integers(self.L))] = False
        return col

    # ---------------------------------------------------------------- average

    def _rate(self, mid: str, chrom: str, start: int, L: int) -> np.ndarray | None:
        r = self.rows[mid]
        depth = float(r["depth_reads"]) if r["depth_reads"] else 0.0
        if depth <= 0:
            return None
        return self.read(mid, chrom, start, L).astype(np.float64) * (1e6 / depth)

    def average(self, cell: str, chrom: str, start: int, L: int | None = None) -> np.ndarray:
        """Leave-one-cell-out per-position average rate, float32 [L, A]: over the training cells
        other than `cell` that hold the track as a TRAINING track, the mean of counts x 1e6 /
        depth_reads of each cell's base view. 0 where no other training cell holds the track.
        With `config["average_h5"]` the sum over all training cells is read once and the
        window's own cell is subtracted."""
        L = self.L if L is None else int(L)
        out = np.zeros((L, C.A), np.float32)
        path = self.config.get("average_h5")
        if path:
            f = self._h5file(Path(path))
            sources = set(self.train_base.values())
            for track, g in f.items():
                t = C.TRACK_INDEX[track]
                n = int(g.attrs["n_cells"])
                own = self.train_base.get((cell, track))
                if "measurement_ids" in g.attrs:
                    summed = [str(x) for x in np.atleast_1d(g.attrs["measurement_ids"])]
                    bad = sorted(set(summed) - sources)
                    if bad:
                        raise RoleError(f"{path}: track {track} sums {bad}, which this dataset "
                                        f"may not average over (roles {self.train_roles})")
                    mine = [m for m in summed if self.rows[m]["cell"] == cell]
                    own = mine[0] if mine else None
                if chrom not in g:
                    continue
                ds = g[chrom]
                s = np.zeros(L, np.float64)
                end = min(start + L, ds.shape[0])
                if end > start:
                    s[: end - start] = ds[start:end]
                if own is not None:
                    rate = self._rate(own, chrom, start, L)
                    if rate is not None:
                        s -= rate
                        n -= 1
                if n > 0:
                    out[:, t] = np.maximum(s, 0.0) / n
            return out
        n = np.zeros(C.A, np.int64)
        acc = np.zeros((L, C.A), np.float64)
        for (c, a), m in self.train_base.items():
            if c == cell:
                continue
            rate = self._rate(m, chrom, start, L)
            if rate is None:
                continue
            t = C.TRACK_INDEX[a]
            acc[:, t] += rate
            n[t] += 1
        nz = n > 0
        out[:, nz] = (acc[:, nz] / n[nz]).astype(np.float32)
        return out

    # ---------------------------------------------------------------- validation items

    def evalset_items(self) -> list[dict]:
        """Deterministic list of explicit windows for val / blind mode, from evalset.json."""
        if self.mode == "train":
            raise RuntimeError("evalset_items() is for val and blind modes")
        path = self.config.get("evalset")
        if path is None:
            path = (self.tables_dir.parent.parent / "eval" / self.tables_dir.name
                    / "evalset.json")
        ev = json.loads(Path(path).read_text(encoding="utf-8"))
        split = self.mode
        jobs = []
        for t in ev.get("imputation_targets", []):
            if t.get("split") == split:
                jobs.append({"inputs": list(t["inputs"]), "targets": [t["target"]],
                             "task": "imputation", "regime": t.get("regime")})
        for p in ev.get("correction_pairs", []):
            if p.get("split") == split:
                jobs.append({"inputs": [p["source"]], "targets": [p["target"]],
                             "task": "correction", "input_file": "pr1", "target_file": "pr2",
                             "never_trained": p.get("never_trained"),
                             "subset_pair": p.get("subset_pair")})
        seen = set()
        for t in ev.get("imputation_targets", []):
            if t.get("split") == split and t["target"] not in seen:
                seen.add(t["target"])
                row = self.rows.get(t["target"])
                if row is not None and row["in_eic"] == EVALONLY:
                    continue                    # reconstruction feeds the target as an input
                ctx = [m for m in t["inputs"] if m != t["target"]]
                jobs.append({"inputs": [t["target"]] + ctx, "targets": [t["target"]],
                             "task": "reconstruction"})
        rb = int(self.config["region_bins"])
        per_task: dict[str, list] = {}
        for j in jobs:
            for chrom, start in ev.get("regions", []):
                for k in range(max(rb // self.L, 1)):
                    s0 = int(start) + k * self.L
                    if s0 + self.L > self.n_bins.get(chrom, 0):
                        break                       # tiles stop at the chromosome end
                    per_task.setdefault(j["task"], []).append(dict(j, chrom=chrom,
                                                                   start_bin=s0))
        # round-robin over tasks, so the first batches already hold every task (the guardrail
        # reads only the first few batches and needs same-view entries)
        lists = [per_task[t] for t in ("imputation", "correction", "reconstruction")
                 if t in per_task]
        items = [lst[i] for i in range(max((len(x) for x in lists), default=0))
                 for lst in lists if i < len(lst)]
        for i, it in enumerate(items):
            it["item"] = i
        return items

    def item_window(self, it: dict) -> dict:
        """The window of one evalset item (deterministic)."""
        bm = None
        if it["task"] == "reconstruction":
            rng = np.random.default_rng([self.seed, int(it["item"]), 3])
            bm = np.zeros((self.L, C.A), bool)
            bm[:, C.TRACK_INDEX[self.rows[it["targets"][0]]["assay"]]] = self._bin_mask(rng)
        meta = {k: v for k, v in it.items()
                if k not in ("inputs", "targets", "chrom", "start_bin", "input_file",
                             "target_file")}
        return self.window(it["chrom"], it["start_bin"], it["inputs"], it["targets"],
                           input_file=it.get("input_file", "counts"),
                           target_file=it.get("target_file", "counts"),
                           x_bin_mask=bm, extra_meta=meta)

    # ---------------------------------------------------------------- iteration

    def __iter__(self):
        """Collated batches of `config["batch_size"]` windows (pinned interface C layout)."""
        info = get_worker_info()
        wid = 0 if info is None else info.id
        nw = 1 if info is None else info.num_workers
        bs = int(self.config["batch_size"])
        if self.mode == "train":
            rng = np.random.default_rng([self.seed, wid + 1])
            while True:
                yield self.batch(bs, rng)
        else:
            items = self.evalset_items()
            buf = []
            for b0 in range(0, len(items), bs):
                if (b0 // bs) % nw != wid:
                    continue
                buf = [self.item_window(it) for it in items[b0:b0 + bs]]
                yield C.collate(buf)

    def batch(self, batch_size: int, rng: np.random.Generator | None = None) -> dict:
        """A collated training batch from the dataset's own generator (or `rng`)."""
        rng = self._rng if rng is None else rng
        return C.collate([self.materialize(self.plan(rng), rng) for _ in range(batch_size)])


def build_average_h5(tables_dir, out_path, config: dict | None = None) -> Path:
    """Write the per-track sum of training-cell rates (counts x 1e6 / depth_reads of each
    training cell's base view) per chromosome, float32, chunks of 4096 bins, with the number of
    cells as the group attr `n_cells` and the summed measurements as `measurement_ids`.
    `OnionDataset` subtracts the window's own cell. The roles summed are those of
    `config` (training tracks; also validation tracks under `train_on_validation`)."""
    cfg = dict(config or {})
    cfg.setdefault("context_bins", 1)
    ds = OnionDataset(tables_dir, "train", cfg)
    per_track: dict[str, list] = {}
    for (c, a), m in sorted(ds.train_base.items()):
        if ds.rows[m]["depth_reads"]:
            per_track.setdefault(a, []).append(m)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out_path, "w") as f:
        for a, mids in per_track.items():
            g = f.create_group(a)
            g.attrs["n_cells"] = len(mids)
            g.attrs["measurement_ids"] = np.asarray(mids, dtype=h5py.string_dtype())
            for chrom, nb in ds.n_bins.items():
                s = np.zeros(nb, np.float64)
                for k in range(0, nb, 1 << 20):
                    L = min(1 << 20, nb - k)
                    for m in mids:
                        s[k:k + L] += ds._rate(m, chrom, k, L)
                g.create_dataset(chrom, data=s.astype(np.float32),
                                 chunks=(min(4096, nb),), compression="gzip")
    return out_path
