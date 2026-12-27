# Solar state for the January merge (read 2026-12-26)

This note is for the session that runs the Epi4D merge after the DRAC holiday block. It records what the Solar build folder `/project/compbio-lab/mfa76/epi4d_build` held on 2026-12-26, read from Solar and from the build branch `data-acquisition/t405-epi4d-build` (worktree `t405-build`, head `3e22246d`). Fir and Nibi were unreachable, so nothing on them was checked.

## What Solar did

- ENCODE and EpiATLAS counting: 77 units are marked done in `encode/status/units`. No unit is marked failed. 593 measurements are marked done in `encode/status`.
- The build record `configs/epi4d_build/encode/store_locations.tsv` says that all Solar-built measurements (7,680 files, 284,414,077,872 bytes) were copied to `nibi:/scratch/mforooz/epi4d_build/from_solar/encode_store` by Globus on 2026-12-21, with checksums verified, and that the Solar copy was removed.
- No Epi4D job runs or waits on Solar. The last one ended on 2026-12-21.

## The 39 measurement failure markers need no rerun on Solar

- `encode/status` holds 39 files `*.fail`. All are dated 2026-12-20 12:38 to 12:49 UTC, on the nodes cs-gpu3 and cs-venus-18. Both nodes are in the exclusion list of `tools/epi4d_build/retry_encode.sh`.
- The 39 measurements belong to 8 units: E0023, E0048, E0053, E0058, E0063, E0065, E0068, E0070.
- These 8 units have no unit marker on Solar, so the retry script could not see them. The build moved them to Fir: all 8 are in `units_fir_from_solar3.txt` (commit `eb517d39`, "move the 33 pending Solar units to Fir").
- A rerun on Solar would build them twice. It was not done.

## To check at the merge

1. Confirm on Fir that the 8 units above are done. This was not verified.
2. `encode/store` on Solar still holds 14 measurement folders (15 GB) and `MANIFEST.d`, last written 2026-12-22. That is after the Globus copy to Nibi. The folders belong to units of `units_solar3.txt` (for example E0479, E0481, E0482, E0697), whose 30 jobs completed on 2026-12-21. Three folders hold one file each, and two of those measurements are in `pending.tsv`. Decide whether these 14 folders are leftovers or outputs that still need to go to Nibi or Fir. They are not in `store_locations.tsv`.
3. `mirror/` on Solar is empty, although 112 mirror jobs completed on 2026-12-20. Confirm where the Solar share of the ChIP-Atlas mirror went.
4. Ruling 55 speaks of the merge "of both clusters". Solar's outputs reach the merge through Nibi (`from_solar/encode_store`), plus item 2.

Nothing on Solar was changed, deleted or resubmitted for this note.
