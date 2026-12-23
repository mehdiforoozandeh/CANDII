# Requirements ledger (t434 final EIC recipe)

Source: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md (RD) and the PI's chat of 2026-12-13. Tiers set by the agent, PI may correct (DECISIONS D2).

| id | requirement (verbatim or RD fork) | source | tier | status | evidence |
|---|---|---|---|---|---|
| G1 | "#1 on EIC validation" | chat | P0 | open | recipe v2 in code, UNSCORED; headline is all 45 tracks (D177); scored after the complete dataset (G39) |
| G2 | "#1 on ... MOESM2" | chat | P0 | open | blind entry waits; hold lifted (D172) |
| G3 | "#1 on ... MOESM4 (if ... doesn't make sense with our architecture, we can skip that)" | chat | P1 | open | blind entry waits; hold lifted (D172) |
| G4 | "#1 on ... ICC board" | chat | P0 | open | |
| G5 | "finalizing the recipe" (one frozen recipe, documented) | chat | P0 | open | [RECIPE.md](cruxvault/results/t434/recipe/RECIPE.md) |
| G6 | fork 1: register each line before its score; amendments; disclose every look; post-hoc results labelled | RD 1 | P0 | open | [PREREG.md](cruxvault/results/t434/prereg/PREREG.md) |
| G7 | fork 2: Max's formula head, our U-Net, extended counts, train+val, 3 seeds | RD 2, 9 | P0 | open | [BASE.md](cruxvault/results/t434/base/BASE.md) |
| G8 | fork 3: render at each blind experiment's recorded processing | RD 3 | P0 | open | |
| G9 | fork 4 default: MOESM4 at corrected processing, raw | RD 4 | P1 | open | [FORK4.md](cruxvault/results/t434/arms/fork4/FORK4.md) |
| G10 | fork 4 arm: MOESM4 + organizers' QN | RD 4 | P1 | open | [FORK4.md](cruxvault/results/t434/arms/fork4/FORK4.md) |
| G11 | fork 5 default: rho shrink | RD 5 | P0 | superseded | [FORK5.md](cruxvault/results/t434/arms/fork5/FORK5.md); D144: PI dropped shrinkage 2026-12-19 |
| G12 | fork 5 arm: per-library enrichment-strength input (retrain) | RD 5 | P1 | stopped (D42, PI) | |
| G13 | fork 6 default: Max's ceiling rule refit on our cores | RD 6 | P0 | superseded | [FORK6.md](cruxvault/results/t434/arms/fork6/FORK6.md); D158: no ceiling; rendering prototype 2026-12-22: a ceiling does nothing |
| G14 | fork 6 arm: smooth, cap-free alternative | RD 6 | P1 | open | [FORK6S.md](cruxvault/results/t434/arms/fork6_smooth/FORK6S.md) |
| G15 | fork 7: mixed vs predicted control, chosen on validation | RD 7 | P1 | open | [FORK7.md](cruxvault/results/t434/arms/fork7/FORK7.md) |
| G16 | fork 8 default: late fusion genome-wide, weight 0.625 | RD 8 | P1 | open | [FORK8.md](cruxvault/results/t434/arms/fork8/FORK8.md) |
| G17 | fork 8 arm: eDICE-like cross-cell attention (retrain) | RD 8 | P2 | open | |
| G18 | fork 10: undeduplicated DNase-seq core, capped | RD 10 | P1 | open | |
| G19 | fork 13: ICC distribution arms; the calibrated distribution step is forbidden (D97), the row is the 3-seed ensemble alone (D89) | RD 13, D97 | P0 | open | [ICC_DIST.md](cruxvault/results/t434/arms/fork13/ICC_DIST.md) |
| G20 | fork 14: ICC regime in tools/leaderboard.py, ablations + t408 + eDICE, ChromImpute, Avocado, Average; 2x seed SD noise floor; each rival covers imputation fully, correction as "no correction", and calibration with a validation-fitted NB dispersion | RD 14 | P0 | open | |
| G21 | fork 14: EIC regime (validation, MOESM2, MOESM4 positions) | RD 14 | P0 | open | |
| G22 | constraint: EIC data only, plus augmentation and synthetic data; choose on validation; blind metadata allowed | RD | P0 | in force | |
| G23 | constraint: compute limit, raised by the PI 9,000 -> 11,000 -> 17,000 -> 28,000 (2026-12-20) -> 34,000 (2026-12-22, D292) -> 100,000 (2026-12-22, D301) -> 130,000 (D312) -> 200,000, GPUs allowed (D313) -> 260,000 (2026-12-22, D319); Solar closed by its 7-day ceiling (D199) | RD, D106, PI 2026-12-20 | P0 | in force | tools/t434/budget.py LIMIT_CPU_H |
| G24 | fork 11 heterochromatin fix | RD 11 | P3 | deferred | |
| G25 | synthetic or augmented training libraries against the seen-against-unseen library gap: anonymous targets, strength-randomised targets, measurement layer without training (one seed each) | RD 12, D104, D105 | P1 | open | exp/t434-lead-synthetic-libraries DESIGN.md |
| G26 | "our goal must be to get better calibrated and higher quality predictions out of the model"; no calibration fitted on the scored experiment | chat 2026-12-18, D97 | P0 | open | leads/calibration RESULT.md (branch) |
| G27 | shrinkage fitted on training data, not validation data ("target data is not available in real world") | chat 2026-12-18, D105 | P1 | open | exp/t434-lead-shrink-train |
| G28 | lead programme (D100, D103): rendering done, headroom done, attention dropped; masking, DNase-seq targets, coarse-scale loss, bigger model running | chat, D100 | P1 | open | 2026-12-19: coarse-scale loss, paired-end fold, sequence encoder final; see G32 |
| G29 | blind registration, entry and collect wait for the leads; one recipe for the PI to register | D91, D101 | P0 | open | hold lifted (D172); candidate recipe in STATE.md; 10 looks registered 2026-12-22 on the PI's instruction (D320). SUPERSEDED 2026-12-22 by D302 (the PI registers every entry for the outage; cruxvault/results/t434/final/REGISTER_HOLIDAY.sh). Before: D293 then D297: the validation rank decides; first on validation -> the PI registers recipe v2 at once, else wait for the improved model |
| G30 | "please keep this as the main architecture deck that we come back to. keep it updated and then finally use it as reference when we are writing the paper" | chat 2026-12-19, D137 | P1 | open | cruxvault/presentations/t434-minicandi-architecture/ |
| G31 | "cruxvault/INSTRUCTIONS/miniCANDI please put here the minicandi architecture deck and all other information" | chat 2026-12-19, D137 | P1 | open | cruxvault/INSTRUCTIONS/miniCANDI/README.md |
| G32 | tests before finalizing: paired-end fold, cross-cell statistics as inputs (hope: replace the ridge blend), redesigned sequence encoder, hyperparameter search | chat 2026-12-19 | P1 | open | fold and encoder final; statistics interim (ridge stays); search in round 2 |
| G33 | "alacarte all remaining options that we have until finalizing the minicandi formula and get the final EIC leaderboard results" | chat 2026-12-19 | P0 | open | waits for the PI and for G32 |
| G34 | Fable for write/run subagents, Sonnet for the search | chat 2026-12-19, D137 | P1 | superseded | D140: every subagent Opus (PI 2026-12-19); PI 2026-12-21/22 allowed Fable subagents for the scoring chain, the improvement and prototype work (D295, D298); default stays Opus |
| G35 | "do this for all remaining tracks that we need in order to finalize EIC dataset" (fill from published alignments rather than build) | chat 2026-12-20 | P0 | done | D240; D240; D249 adrenal row from the named experiment's 2018 alignment, after its read-count mismatch is explained; D270: eic_v1_7_acc34of34 complete |
| G36 | "check the format (fragment extended pile-ups) to be correct ... we have correctly used the metadata ... for fragment extension, we have used the published fragment size per experiment" | chat 2026-12-20 | P0 | done |; D244 audit; D246 PI ruling: each row uses its own alignment's published fragment length; 280-row recount (D247); D260, D270 |
| G37 | "after the full EIC data is built, do a full pass and check over it ... matches the published EIC data (e.g. we can reproduce the exact published tracks)" | chat 2026-12-20 | P0 | done |; D245 pilot: exact reproduction impossible (organizers' subsample, older software), shape median 0.88; challenge used the named experiments; D270: verified 312/312 |
| G38 | "a short /prezit deck of the EIC dataset that we built, how we processed it, how it differs from the published EIC tracks ... why didn't we just use the published data (we need count space for candi), how are we sure that we have done a good and fair job" | chat 2026-12-20 | P1 | open | waits G35-G37 |
| G39 | "after this, we can start the minicandi training and scoring on all 4 leaderboards as initially planned" | chat 2026-12-20 | P0 | open | waits G35-G38; supersedes the provisional retrain (D231); D240a: provisional retrain dropped; training submitted D271 (train-only seeds done); boards scoring (D272-D291); blind boards wait on registration (D297) |
| G40 | "we want to keep trying until we get what we want" | RECIPE_DECISIONS.md line 3 | P1 | in force | standing intent |
| G41 | "possible reasons for miniCANDI not to get ranked #1 on all 4 and possible ways to make it #1 on all 4 ... come back to me with a few options"; dislikes: "blending with 5 neighbor celltypes" and "a 3-seed average" | chat 2026-12-21 | P0 | open | next/EVIDENCE.md, next/gaze/GAZE.md, single-model study; D295 |
| G42 | "don't touch these 6 training runs ongoing right now" | chat 2026-12-21 | P0 | in force | standing |
| G43 | "test them in prototype mode ... come back with a more and better understanding of which ones are worth trying" | chat 2026-12-22 | P0 | open | D295; rendering-side done (D298); three running |
| G44 | "we must think about a fix for this [accessibility peaks far too low; paired-end histone tracks too tall] ... try them out in /tight-loop and then if promising, apply the fix to next trained version of minicandi" | chat 2026-12-22 | P0 | open | D298, exp/t434-proto-height |
| G45 | "i like your Paths, highest value first. let's follow that direction": four boards with recipe v2 first; one combined single-seed candidate after the prototypes | chat 2026-12-22 | P0 | open | D297 |
| G46 | "we must plan ahead and submit all of the jobs that we want by EOD"; jobs "must be sure that they are healthy and will run until the end" | chat 2026-12-22 | P0 | open | D300, D310; smokes pending |
| G47 | "you can also score everything (final model and all variants) on all 4 boards"; variants: peak weighting, cross-assay path, extra baseline seeds, coarse loss + multi-scale | chat 2026-12-22 | P0 | open | D302; blind chains wait on the PI registration and the limit |
| G48 | "please coordinate with the other session submitting jobs ... to avoid collisions and to avoid sabotaging each others' work" | chat 2026-12-22 | P0 | in force | D309, D308 |
| G49 | "think about every single minicandi variant that we want to try out in scale during the holidays and submit them"; "do another /gazing session ... for more leads and ideas on what other model variants are worth trying in full training scale" | chat 2026-12-22 | P0 | open | D312; second gazing session dispatched |
| G50 | "use the mini CANDII to iteratively impute ... instead of imputing all of the assays in one shot, we can do a few iterations and gradually fill in the missing values"; forms named: diffusion, feeding predictions back, one assay at a time, feeding uncertain predictions back; "I want an Opus or Fable subagent to start experimenting ... if there are any promising avenues ... add them to the list of runs ... during the time that DRAC is not reachable" | chat 2026-12-22 | P0 | open | D314; Fable subagent, branch exp/t434-iter |
| G51 | "make sure that solar has the complete version of EIC that we are gonna use. also please retire the older versions of EIC that we now should not use ... (compressing/tarring them and naming them as archive) ... all of our analysis (exploratory, gazing, full-scale) use the most up to date and best version of the EIC dataset" | chat 2026-12-22 | P0 | open | D316; plan file cruxvault/results/t434/final/EIC_RETIREMENT_PLAN.md |
