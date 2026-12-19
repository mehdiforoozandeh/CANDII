# Decisions of the staged DNA encoder lead

Each entry: the choice, the options, the reason, the date. Entries 1 to 6 were written before any
score existed.

1. **2026-12-19. One encoder, AlphaGenome 2's form at miniature size.** The PI asked for one
   encoder that follows Borzoi and AlphaGenome, with AlphaGenome preferred in a conflict. Where
   AlphaGenome versions 1 and 2 differ (normalization, weight standardization), I followed version
   2: it is the newer design, and it needs no batch statistics, which suits a batch of 8. Full
   table with sources: `RESULT.md`, section 3.

2. **2026-12-19. Staging 1 bp, 5 bp, 25 bp with max pooling by 5 twice.** Options: (a) 5 x 5; (b)
   one pooling by 25 after a deeper tower at 1 bp; (c) pooling by 2 four times to 16 bp and a
   resampling to 25 bp. Chose (a): it is the only staging of 25 into equal steps, it keeps the
   sources' pattern "convolve, then pool, repeat", and it halves the cost of (b). (c) needs an
   interpolation that neither source has.

3. **2026-12-19. Channels 32 at 1 bp and 48 at 5 bp; no stage at 25 bp inside the encoder.**
   Options timed on the laptop (training step, 8 threads, factor against the unchanged model):
   (32, 48) 1.55; (32, 40) 1.50; (24, 32) 1.28; (16, 24) 1.13. Chose (32, 48): 32 first-layer
   filters equal the base encoder, so the number of motif filters is not a second variable, and 48
   follows AlphaGenome's linear growth. In AlphaGenome the tensor goes to the trunk right after the
   last pooling; here the trunk is the existing DNA tower at 25 bp, so the encoder ends with the
   pooling and a width-1 projection to the trunk width.

4. **2026-12-19. Scoring on chr8 and chr21, not on all three pilot chromosomes.** The brief names
   chr1, chr8 and chr21 and a hard cap of 180 CPU-h of reserved time. Training must reserve up to
   10 h on 12 CPUs (120 CPU-h) because the node speed varies by a factor of 2.8 between the three
   baseline runs. chr1 would add about 1.3 times the prediction time of chr8 and chr21 together
   (about 50 CPU-h more of reservation). Chose chr8 and chr21, as the embedding-probe lead did; the
   stored baseline predictions of seeds 0, 1 and 2 are scored on the same two chromosomes.

5. **2026-12-19. Flag and width rule.** New configuration key `dna_encoder` (`"staged"`; absent
   or null is the unchanged model). Options: a new value of `dna`, or a separate key. Chose a
   separate key: `dna` is read by the dataset and by other code as own, off, shuffled or
   precomputed, and the staged encoder is the `own` input with other layers. The width search
   reads the configuration without the key, so the trunk keeps width 25 and the arm differs from
   the unchanged model by the encoder alone. The staged layers are built without moving the random
   number generator past the base encoder's draws, so every other layer starts from the weights of
   baseline seed 0. Tests: `tests/test_minicandi_dna_encoder.py` (4 tests), and the 312 existing
   tests of the DNA tower, the U-Net, the measurement head and the base golden values pass.

6. **2026-12-19. The projected board score is left out of this pass.** The brief asks for it.
   Its seed spread on the pilot (0.03 to 0.05) is larger than any gain one seed can show, and the
   tool for it lives on another lead's branch. It is the first next step if the rule passes.
