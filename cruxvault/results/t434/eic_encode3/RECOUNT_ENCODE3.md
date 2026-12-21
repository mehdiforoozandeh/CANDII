# Histone tracks re-extended with the ENCODE3 fragment length (PI ruling D260)

Date: 2026-12-21. Tables: `eic_v1_6_acc30of34` (Fir `/scratch/mforooz/t434_rebuild/tables/`).

## What changed

The rule selects each uniform-layer histone experiment whose pooled ENCODE4 fragment length differs from the ENCODE3 value by more than 5 bp. Source: `../eic_audit/fraglen_vs_encode.tsv`. The rule selected 92 experiments. Each experiment has one challenge track, so 92 tracks (81 train, 11 validation).

Rows re-extended: 870 (`side_encode3.tsv`).
- Pooled views (base, depth0.125, depth0.25, depth0.50, mapq0, nodedup): 552 rows. Each takes the ENCODE3 pooled value.
- Replicate base views: 114 rows. Each takes its replicate's ENCODE3 value. ENCSR347DAG replicate 1 has a published value of 0, which is a failed estimate. That row takes the ENCODE3 pooled value (95) instead.
- Controls: 204 rows. They follow the documented rule: the rounded mean of the pooled base values of the treatments that cite the control, with the new values substituted.
- The crop36, crop50 and se arms keep their own estimate. They are separate pipeline runs on different reads, and no published value describes them.
- 33 selected rows already had the ENCODE3 value and are not recounted.

Code: `slurm/t434/eic_rebuild/encode3_ext.py` writes the side table and `ext_encode3.tsv` (the table ext.tsv with only these rows rewritten). The recount used `tools/onion_data/extended_counts.py run` from the kit `T434LHPO`. Jobs:
- `slurm/t434/eic_recount_encode3.sh`: Fir array 12169818, 6 tasks.
- `slurm/t434/eic_recount_encode3_finish.sh`: Fir 12174491 and 12180219. These jobs reran the leftover rows and ran `e3_check.py`.
- `slurm/t434/eic_recount_encode3_nibi.sh`: Nibi 30887690.

Six ENCSR539TKY pooled views ran on Nibi. Their replicate tagAligns are on Nibi only, because the experiment was rebuilt from both replicates on 2026-12-20. Globus task 2f64a64c-fd0e-11f1-9b08-0effe8d0743d copied the outputs to Fir. A first try on Fir read the older pooled tagAligns there. The overlap gate refused that try (44 M differing bins), and the Nibi run replaced it.

## Where it lives

| item | path (Fir) |
|---|---|
| new store (ENCODE3-extended) | `/scratch/mforooz/onion/measurements_ext_e3/<measurement_id>/` |
| side table | `/scratch/mforooz/t434_rebuild/encode3/side_encode3.tsv` (copy here) |
| ext table for `run` and `tables` | `/scratch/mforooz/t434_rebuild/encode3/ext_encode3.tsv` |
| ENCODE4-extended counts | unchanged, where the tables point (`measurements_ext`, `_audit`, `_t403`) |
| verification-only overlay tables | `/scratch/mforooz/t434_rebuild/encode3/tables_overlay/` (not a release) |

## Checks

- Overlap gate: all 870 rows passed, with 0 differing bins on counts.h5, pr1.h5 and pr2.h5. So each recount read the same read set as the store's measurement. I read the 870 `provenance.json` files a second time: `gate_passed` is true on 870 of 870.
- Total count against the implied ratio (`check.tsv`, from `e3_check.py`, Fir 12180219). On 864 of 870 rows, new total / old total matched new length / old length. The maximum relative difference was 0.00023 and the median was 0.000009. I recomputed the implied ratio from `side_encode3.tsv` a second way and got the same maximum (0.000230). The `run` provenance shows that every row used its side-table length (870 of 870).
- The 6 rows that fail the ratio test are the ENCSR539TKY pooled views (measured 1.35, implied 0.954). The old counts that the tables point at (`measurements_ext_t403`) were built from replicate 1 only. The new counts come from the two-replicate rebuild, which the store's measurement now holds. Against two-replicate counts at the ENCODE4 length (260 bp, Nibi 30889353), the base view gives 254,715,510 / 267,038,368 = 0.953854. The implied ratio is 248 / 260 = 0.953846, a relative difference of 0.000008.

## Reproduction of the published tracks, chr1 + chr8 + chr21 (`verify_e3_vs_e4.tsv`)

The same tool, route and mask were used as in the full pass (`../eic_verify/pilot.masked3.tsv`, ENCODE4 counts). The new run is `../eic_verify/pilot.e3.tsv`, Fir array 12178936. The table has one row per track, with Pearson against the published track.

| | ENCODE4 length | ENCODE3 length |
|---|---|---|
| tracks under 0.8 (of 92) | 33 (35.9%) | 21 (22.8%) |
| median Pearson | 0.867 | 0.885 |
| median Pearson, blacklist v2 masked | 0.867 | 0.887 |
| median Spearman | 0.565 | 0.613 |
| median mean ratio (ours / published) | 1.193 | 1.167 |

- 12 tracks crossed 0.8. All 12 went up.
- Pearson rose on 71 tracks and fell on 20. The median change is +0.002 and the mean change is +0.029. 24 tracks rose by more than 0.05.
- Over the 92 tracks, the size of the Pearson change correlates with the size of the length change (r = 0.81). The largest gains are where ENCODE4 and ENCODE3 differ most, for example C17M21 (435 to 108 bp, 0.832 to 0.975) and C18M23 (282 to 90 bp, 0.533 to 0.807).
- One track fell by more than 0.05: C25M22 (ENCSR539TKY), from 0.967 to 0.842. The fragment length did not cause the drop. The two runs read different reads. The full pass scored the replicate-1-only counts (18.1 M reads, measurements_ext_t403). The new run scored the two-replicate rebuild (25.7 M reads). A control run on the two-replicate reads at the ENCODE4 length (260 bp) gave 0.843 (Fir 12183718). So the published C25M22 track matches replicate 1 alone much better than both replicates.
- Without C25M22, 19 of 91 tracks fell, and only 1 fell by more than 0.02.

## The control ENCSR720GSE: its length now (2026-12-21)
- `check.tsv` and `side_encode3.tsv` are the D260 record. Their 8 ENCSR720GSE rows show 208 bp. D263 set 204 bp, and D265 set 209 bp (2087/10 = 208.7). The current record is `side_encode3_d265.tsv`.
- The counts in Fir `measurements_ext_e3/ENCSR720GSE.*` were made at 209 bp by Fir 12195752 (02:26-02:29 MST). The tables use them.
- Three reads of the counts agreed on 209 bp. First, the h5 attribute `ext_extsize` is 209 in all 8 files. Second, the counts' sha256 values equal the final table's. Third, the summed counts give the length directly: pooled base sum 984,888,155 / 117,808,925 fragments x 25 bp = 209.001. The superseded 208 bp counts (`measurements_superseded/ext_e3_replaced_by_D263`) give 980,175,354 / 117,808,925 x 25 = 208.001.
- A scan of `eic_v1_7_acc34of34` found that all 2,771 rows of `ext.tsv` agree with the `ext_shift` and `ext_extsize` attributes of the counts.h5 each row points to.
