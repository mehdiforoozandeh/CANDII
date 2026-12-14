# t434 C19 decisions (fork 5 arm: enrichment strength as a request input)

D1, 2026-12-14. An assay with no training nsc at all takes z = 0. Options: z = 0 (the training
mean of log nsc), drop the strength input for that assay, or the median over all training rows.
Reason: in eic_v1_3 chipseq-control (87 training base rows), DNase-seq (32) and ATAC-seq (4) have no
nsc, so the plan's "training median of its assay" is undefined for them; z = 0 is a constant per
assay, so the input carries no information for them, which is the intended null.

D2, 2026-12-14. A derived view whose parent row is not in the table takes the assay median. Options:
the assay median, or the derived row's own nsc. Reason: the plan says a derived view takes its
parent's value; with no parent row there is no value, and the plan's rule for a missing value is
the assay median. eic_v1_3 has 23 such rows (stats key `derived_without_parent_row`).

D3, 2026-12-14. Wiring: z times a learned vector `strength_w` [32] is added to the output covariate
embedding (`out_inj.embed`, a forward hook). Options: this, or a new head input layer. Reason: it
reaches every place the target's C' reaches, adds 32 parameters, starts at zero (no RNG draw, so
the trunk initialises as the base's) and leaves the state_dict keys of the base unchanged.

D4, 2026-12-14. Standardization uses the sample SD (n - 1) of log nsc over the 359 training base
rows with an nsc. Derived views' own nsc values (17 crop and 1 se training rows) are not used.

D5, 2026-12-14. Prediction mode: config key `strength_mode` (default own), overridden by the
environment variable T434_STRENGTH; `python -m tools.minicandi.strength_input predict --strength
own|assay_median <tools.t434.core args>` sets it and records the mode in STORE/strength_mode.json,
refusing a store written under the other mode. Reason: tools/t434/core.py is not owned by C19.
