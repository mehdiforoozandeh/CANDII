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
