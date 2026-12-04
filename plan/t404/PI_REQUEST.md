# PI request, 2026-12-04 (issue 72): fix the EIC blind reprocessing

Find and fix why our own reprocessing of the 51 EIC blind experiments does not match the challenge's 2019 truth tracks.

The test is the floor: our observed reads, run through our count-to-p-value conversion and scored as an entry. On the original-truth blind board (MOESM2), the floor places only 17 of 26, with median nMSE 3.06; 48 of 51 tracks are above 1. On the normalized board (MOESM4), the same floor places 2 of 26. On validation, the floor places 1 of 11.

Done means the blind floor on MOESM2 reaches the validation level (top positions of 26), using a reprocessing that follows public sources.

PI's words: "we definitely need to solve the processing recipe for the blind. if the likely cause is the control, we must fix that ... like validation data where observed reads place 1st of 11, we must be able to achieve this for the observed data of the blind set as well"

Test the control, read filtering and dedup, single-end vs paired-end handling, fragment length, depth, the blacklist, and the genome or assembly version. First find out why validation matches and blind does not; compare their processing provenance side by side.

Fairness (decision D2, binding): the reprocessing may use only public ENCODE metadata, the challenge's published processing description, and the standard ENCODE-DCC pipelines. Blind truth may be used only to measure how well a reprocessing matches, never to search or fit among options. Write down each processing choice with its public source before scoring it. Never pick the best-scoring of many unjustified variants. Log each choice in the decision log.

Rules: heavy compute on Nibi or Fir, light probes first, ask the PI before large compute or bulk download; never resubmit another session's jobs; Fir /scratch file limit (use /project or node-local disk); never delete or overwrite without asking; never merge to main; plain English to the PI with a "What I need from you" block.
