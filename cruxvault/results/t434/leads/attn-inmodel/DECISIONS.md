# Decisions of the lead "cross-cell-type attention inside the model"

Each entry: the choice, the options, the reason, the date.

1. **Kept the unfinished work of the earlier agent on this lead** (2026-12-17). Options: (a) keep
   the module, test, configuration and job body that it left uncommitted, after a full read;
   (b) write anew. Reason: the read found the design sound (query from the predicted cell type's own
   visible assays, keys from the reference cell types, no parameter indexed by a cell type, own cell
   type removed from the panel, flag off by default) and its 5 tests pass. No job had been submitted.
2. **Attention by learned distance, not by a dot product of learned embeddings** (2026-12-17,
   inherited). Options: (a) the attention logit is minus a learned, weighted squared distance between
   the two cell types' log signals on the assays they share, at a local scale (9 bins) and at the
   window scale (25.6 kb); (b) a learned embedding per cell type, as eDICE has. Reason: (b) cannot
   serve a cell type outside the training set; (a) can, and it adds 928 parameters (864 in the attention, 64 in the input projection).
3. **The attended signal joins at the model input, beside the cross-cell mean** (2026-12-17,
   inherited). Options: (a) add it to the per-assay input features, where the mean of the other
   training cell types enters; (b) cross-attention at the bottleneck of the U-Net. Reason: the
   reference signal is per assay and per 25 bp bin, and the input stage is the only stage that keeps
   that resolution. The earlier bottleneck variant in this repository did not train.
4. **The panel is every training cell type that holds the assay** (2026-12-17, inherited). Options:
   (a) all of them; (b) the nearest 5 or 8 by a precomputed correlation. Reason: the attention then
   chooses the neighbours itself, per bin, and no correlation table must ship.
5. **One smoke run before the full run** (2026-12-17). Options: (a) 300 training steps on the real
   data to measure time per step and memory, then set the time limit; (b) submit the full run with a
   generous limit. Reason: reserved time counts against the 220 CPU-h cap, and the panel reads about
   270 tracks per window, so the cost was unknown.
6. **Baseline on the pilot board from the stored predictions of the unchanged model, seed 0**
   (2026-12-17). Options: (a) reuse the stored cores and check one target bit for bit against a new
   prediction with this lead's code; (b) predict all 43 targets again. Reason: (b) costs about 65
   reserved CPU-h, which the cap does not hold beside the training run.
7. **Open-file bound raised to 512 for this configuration** (2026-12-18). Options: (a) the
   configuration key `max_open_files` = 512; (b) a separate handle cache inside the panel reader;
   (c) one precomputed panel file. Reason: the first smoke run wrote no training step in 10 minutes.
   The panel reads about 305 count files per window and the dataset keeps at most 256 open, so every
   window reopened every file. (a) is one configuration line and changes no code.
8. **Panel stored per track, attention as matrix products** (2026-12-18). Options: (a) keep the
   dense table of 36 assays by 52 cell types per bin; (b) store the measured tracks only (about 305)
   with their assay and cell-type indices, and write each sum as a product with a one-hot matrix.
   Reason: with (a) the smoke run took 1.09 s per training step against 0.66 s for the unchanged
   model, and one validation target did not finish chromosome 1 in 1 hour against 15 minutes. About
   1 in 6 table cells is measured. (b) gives the same numbers (test
   `test_per_track_attention_equals_the_dense_table_form`) and its forward pass took 0.106 s
   against 0.270 s on the laptop.
9. **Seed spread on the same board** (2026-12-18). Options: (a) also score the unchanged model's
   seeds 1 and 2 on the pilot board; (b) seed 0 only. Reason: scoring one arm costs about 20 s per
   experiment, and the spread of three seeds is the yardstick for a one-seed difference.
10. **Training run held** (2026-12-18). Options: (a) submit; (b) hold and return. Reason: the
   coordinator relayed a new measurement (`../../xcell_attn/RIDGE_SPLIT.md` on the programme
   branch): the ridge regression's gain comes from same-cell assays fitted with the cross-cell
   mean, and the 5 nearest cell types add 0.002 on the board. The coordinator asked every lead that
   had not yet submitted its training run to hold it for a PI ruling.
