# Cross-cell-type information programme (PI direction, 2026-12-18)

Three agents work on this. `COMMON.md` in this folder holds the rules that all lead agents share;
read it first and obey it. This file holds the PI's goal and the facts that the three share.

## The PI's goal, in the PI's words (condensed, order kept)

- "One important difference between our model architecture in miniCANDI and other models like
  ChromImpute or eDICE or even Avocado is that in the miniCANDI U-Net architecture, we don't have
  any cross cell type information." Avocado and eDICE have per-cell-type and per-assay
  representations. ChromImpute has regression trees learned from similar cell types and assays.
- miniCANDI was kept without a cell-type representation so that it works on a cell type that was
  never in training (zero-shot). Known ways around a missing representation: a short fine-tuning
  step that learns one representation for the new cell type with everything else frozen (Avocado,
  AlphaGenome 2).
- "First we want to establish and make sure if the current gap between Avocado and miniCANDI on
  the validation board is coming from the lack of cross-cell type information in miniCANDI."
  The regression blend supports this, but the blend depends on the single-end against paired-end
  nature of the training data.
- "Come up with an alternative approach to incorporate cross-cell type information into our model
  architecture while not being harmed by the single end versus pair end disparity between the
  training and test data."
- "We prefer CANDI to remain cell type agnostic, such that on a new cell type, it can perform well
  zero shot. But if that's impossible, we don't want to go fully dependent on cell type first. We
  want to do a binary search of where we can land between ... fully cell type agnostic or ...
  fully cell type dependent, and then find the sweet spot between being a good zero shot cell type
  model and still ranking number 1 on both EIC validation and EIC blind set."

## Facts to verify before you rely on them

- A correction to the PI's premise, which each report must state plainly and test: miniCANDI is
  not without cross-cell information. It receives, as an input, the mean of the target assay over
  the other training cell types ("the cross-cell average input"). It has no per-cell-type
  representation and no learned similarity between cell types. Check this in the run record
  (`run.json`) and the dataset code.
- Validation board (45 experiments, 11 entries, lower is better, noise about 0.005): model alone
  0.2926; blend with the neighbor-cell ridge regression at model share 0.625: 0.2683; at 0.25:
  0.2539; ridge alone 0.2604; Avocado 0.2687. Boards: `cruxvault/results/t434/capsweep/boards_w/`,
  per-experiment tables in `cruxvault/results/t434/room_diag/`.
- Earlier results on the same question: `cruxvault/results/t434/xcell_attn/RIDGE_SPLIT.md` (the
  ridge's gain comes from same-cell assays fitted together with the cross-cell mean; nearest cell
  types add 0.002), `cruxvault/results/t434/xcell_attn/RESULT.md` (a quick attention step after
  prediction lost to the ridge), branch `origin/exp/t434-lead-attn-inmodel` (attention inside the
  model: code, no run), `origin/exp/t434-lead-headroom` (broad and repressive marks are not
  noise-limited; the model is at the level of the plain average there), `origin/exp/t434-lead-masking`
  (accuracy stops rising once half of the same-cell assays are visible), `origin/exp/t434-lead-bigger-model`
  (a model four times larger tied).
- The processing problem: `cruxvault/results/t434/MAX_RECIPE_COMPARISON.md` and
  `cruxvault/results/t434/BLIND_RISK_CHECKS.md`. 41 of 43 validation experiments with a model
  prediction are single-end with deduplication. The blind experiments are paired-end, about 60
  million tags, no single-end deduplication. The ridge is fitted on training tracks that are
  mostly single-end. On the one paired-end validation experiment (H3K9ac), the model alone ranked
  first and the blend at share 0.25 ranked sixth; the blend lowered both the correlation and the
  track height. The model renders a core value (read density relative to the genome mean, free of
  processing) into a signal track at a stated processing; the ridge predicts a core value too
  (`ridge_core` in the recipe code), so check exactly where processing enters the ridge.
- Training-side paired-end material: 13 paired-end or mixed histone training experiments, three
  paired-end or mixed DNase-seq training libraries, four paired-end ATAC-seq training libraries
  (table: Fir `/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv`). The three-seed
  model fitted all of them. A fold model that left out 47 training libraries exists
  (Fir `/scratch/mforooz/t434/leads/calibration/fold/run_fold0/seed0`; left-out list
  `.../fold/libs_fold0.tsv`); check how many of the 47 are paired-end.
- Fairness rule of the challenge entry: training data of the challenge only. A cell-type
  representation may be learned from training cell types. For a validation or blind cell type, the
  cell's own training-set assays (the inputs the challenge gives) may be used, as every rival does.
- Seed spread of the model alone on the pilot board is about 0.03: one seed cannot resolve a
  pilot-board gain below about 0.03 to 0.04. Prefer paired per-experiment comparisons and direct
  measures (correlation, squared error over variance) to a board mean from one seed.
- Opus 5.5 is blocked on this project. If you spawn helpers, use Sonnet for read-only work.

## The scale the PI wants explored (name each proposal's place on it)

0. Fully cell-type agnostic: the model sees only the cell's own assays (today, plus the
   cross-cell average input).
1. Agnostic with richer cross-cell inputs: tracks or summaries of other training cell types
   enter as inputs chosen at prediction time; no stored per-cell parameter; zero-shot holds.
2. Agnostic model plus a separate cross-cell step after prediction (today's ridge blend).
3. Learned cell-type representation that can be inferred for a new cell type from its own assays
   without gradient steps (an encoder).
4. Learned representation fitted by a short fine-tuning step for a new cell type (Avocado style).
5. Fully cell-type dependent: a lookup table of training cell types; no zero-shot.

## Reports
PI-facing prose: plain full sentences, US spelling, no em-dashes, no internal ids. Gloss each
term above undergraduate level in at most ten words. End with a one-paragraph TL;DR.
