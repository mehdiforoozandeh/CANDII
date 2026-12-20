# Decisions of the height-shift diagnosis

1. **2026-12-19. One scorer for every stored core, not a comparison of the leads' scorers.**
   Options: read each lead's scorer line by line; or score all runs with one script. Chose one
   script (`fam.py`, the calls of the embedding lead's scorer): it removes scorer differences by
   construction. 4 CPU-h reserved.
2. **2026-12-19. Chromosomes 8 and 21 only.** The embedding and DNA cores exist for these two
   only. Chromosome 21 is read whole.
3. **2026-12-19. Second method: swap of the value distribution between cores (`swap.py`).**
   Options: a sweep of one height multiplier; or a rank-preserving swap of sorted values. Chose
   the swap: it needs no fitted number and it tests both directions. 4 CPU-h reserved.
4. **2026-12-19. The control retrain of the unchanged configuration was not run.** It costs about
   80 CPU-h used; the cap is 15. It is stated for the PI.
5. **2026-12-19. The first analysis used 40 of 43 files because the job was still running.** The
   committed tables were rebuilt after both jobs had state COMPLETED (43 files each).
6. **2026-12-19. The control retrain was run, on the principal investigator's approval.** Section 3
   of the diagnosis. Reservation 127.33 CPU-h of the 128 approved: training 96.00, prediction
   28.00, scoring 3.33.
7. **2026-12-19. Kit T434C30 for the control.** Options: the baseline kit; one of this week's arm
   kits; a fresh kit pushed from the branch. Chose T434C30, the newest kit with no arm change. Its
   training code differs from the baseline kit only in `tools/minicandi/dataset.py` and
   `tools/minicandi/mm_head.py`, the two files section 1.2 examined, and it is identical to the
   arm kits outside their own arm files. Its copy of the configuration file is byte-identical to
   the baseline kit's (md5 80986e0e...), and the configuration parses equal to the `config` block
   of the stored baseline seed 0 `run.json`.
8. **2026-12-19. Prediction in 8 slices, not 43 single-target tasks.** Options: one array task per
   target, as every earlier core job; or a few tasks that each loop over several targets. Chose 8
   tasks: the model and the kit environment then load once per task instead of once per target, so
   the same work fits in 28.00 CPU-h reserved with a time limit of 1:45:00, which is about twice
   the expected run time. One task per target would have needed a 21-minute limit to stay inside
   the budget, and the measured time of one target is 11 minutes.
9. **2026-12-19. No resume job.** A resume would push the reservation past the approved 128 CPU-h.
   If the training reaches its time limit, that is reported, not resubmitted.
