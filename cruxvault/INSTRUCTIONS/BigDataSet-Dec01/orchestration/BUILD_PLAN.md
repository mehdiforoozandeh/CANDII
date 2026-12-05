# Plan: Epi4D build, day 1 and canary readiness (crux task t405)

Worktree (call it WT): `/Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t405-build`.
Branch `data-acquisition/t405-epi4d-build`, draft PR 81. Contract: `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/`
(`DECISIONS.md`, `PLAN.md`, `DESIGN.md`, `SPEC.md`). Planned 2026-12-04.

## Goal

Make the Epi4D build ready for its canary. Epi4D has 330 cell types, 15 assays + control, and 5,421
measurements. This plan covers `PLAN.md` section 2 (catalogue, similarity groups and frozen split, cluster
setup, code) and the definition of the canary of `PLAN.md` section 3. It also covers the EpiATLAS p-value
scale diagnosis of decision row 19. The plan ends when (1) the catalogue and the frozen split are committed
with sha256 files, (2) `epi4d build` and `epi4d verify` pass their tests and a parity smoke on Solar and
Nibi, (3) the canary list, the job scripts and the cost estimate exist, and (4) the EpiATLAS verdict is
written. The plan does not submit the canary. Fir refuses new SSH sessions (2026-12-04), so Nibi and Solar
carry all work here, and Fir's share is a later add-on that changes one assignment file only.
The known download is already 44.09 TB for ENCODE alone (22.51 TB filtered + 21.58 TB unfiltered), above
the rough 30 to 40 TB bound of `PLAN.md` section 1. The stop rule is a total above 60 TB (1.5 x 40 TB,
the same factor as the PI's 1.5x cost rule). Amended once on 2026-12-04 after the plan review and 19
foreman rulings.

### Ground truth verified by the planner (2026-12-04)

- `git log --oneline -3`: `85290ece` (t405 task and branch), `f9cd1c70`, `6b273d31`. Branches with `epi4d` in
  the name: `data-acquisition/t399-epi4d-spec` and `data-acquisition/t405-epi4d-build`, local and on origin.
- No `epi4d` code exists under `src/` or `tools/` on any remote branch (`git grep -il epi4d <all remote refs>
  -- 'src/*' 'tools/*'` printed nothing). The only Epi4D code is the pilot code under
  `cruxvault/results/t399/` (`pilot/`, `recount/`, `scripts/`).
- The branch is 7 commits behind `origin/main`. It lacks `tools/onion_data/extended_counts.py` and the
  `ext=` argument of `tools/onion_data/read_starts.py::scan`, which the pilot used from a copy on Solar.
  `git merge-tree HEAD origin/main` reports conflicts in 2 files: `DECISIONS.md` (repo root) and
  `cruxvault/TASKHUB.md`.
- `pytest tests/ -q -x --co` collected 7,446 tests. All 4 tests of `tests/test_results_folders.py` fail
  before any change (t370 and t371 folders). Every Test command below excludes that file by naming its own
  test files.
- The Test command form ran once against the existing suite:
  `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_onion_data_build_list.py tests/test_docs.py -q`
  gave `30 passed`. The interpreter has pandas 2.2.3 and h5py 3.12.0.
- Unit-table inputs on the laptop (call this path SURVEY):
  `/private/tmp/claude-501/-Users-mforooz-Desktop-research-libbrechteam-sfu-CANDII/1d1d966a-da53-41f7-b888-7697186a53ae/scratchpad/units`.
  sha256: `work/units.tsv` `baad81abc9d4b21b983c78fa4fda766616222f3d98c1290a50d37cfd02c8e245` (56 MB);
  `scope_capped.tsv` `bb10b2b232dcd48b4fa2ccf02d5276c59bc5816fb5c99a2f80db77d066a00adf` (5,420 rows);
  `dl/encode_bam_sizes.json` `7de7613c6f92473dcf96a2dda8259e32511802c65386550131fcf44fca36d5ec`.
  The Nibi copy is `/project/def-maxwl/mforooz/epi4d/survey_inputs/` (copy in flight).
- The survey tables do not hold what the catalogue needs per file: `work/encode_files.tsv` has no md5, no
  file size and no pipeline version, and the EpiATLAS inputs have no file sizes (`recount/recount.log`:
  "no sizes in inputs"). The file resolution step must query the ENCODE REST API and the IHEC listing
  again. `pilot/resolve_picks.py` does this for 20 experiments.
- Capped set, from `recount/recount.log`: 3,895 ENCODE and 1,525 EpiATLAS measurements (521 EpiATLAS
  paired-end); ENCODE released filtered BAMs 22.51 TB; ENCODE unfiltered BAMs for the 1,510 paired-end or
  accessibility measurements 21.58 TB. Sum 44.09 TB before EpiATLAS, before the 10% sample and before
  controls outside the capped set. `PLAN.md` section 1 gives a rough bound of 30 to 40 TB.

### Rules for every chunk

1. Interpreter and test form: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest <test files> -q`,
   run from the worktree root. Tests add `tools/` to `sys.path` and import `epi4d` (the pattern of
   `tests/test_onion_data_build_list.py`). Tests use no network and no cluster.
2. Code location (planner's decision): the package is `tools/epi4d/`. Reason: the build is a torch-free
   data tool like `tools/onion_data/`, and `src/candi` imports torch at import time and is pinned to
   python 3.10, while the cluster build environment is python 3.11 without torch. The command
   `epi4d <verb>` is `PYTHONPATH=tools python -m epi4d <verb>`.
3. Catalogue location (planner's decision): `configs/epi4d_v1/`. Reason: `DESIGN.md` section 1 wants the
   tables under version control, and `tests/test_results_folders.py` caps every file under
   `cruxvault/results/` at 1 MB, which a 5,421-row table with its input files exceeds. Evidence (reports,
   job ledgers, small TSVs under 1 MB) goes under `cruxvault/results/t405/<chunk folder>/`.
4. No cluster path, account name or node name appears in `tools/epi4d/`. They live in
   `configs/epi4d/nibi.json` and `configs/epi4d/solar.json` (`DESIGN.md` section 3).
5. No new dependency. Catalogue-side code may use pandas, numpy and the standard library. Code that runs on
   a cluster uses the standard library, numpy, pandas and h5py only (plus pyBigWig in the gate code, which
   the pilot environment `epi4d` holds). Code must run on python 3.10 and 3.11.
6. `cruxvault/results/t399/` is read-only. Copy code out of it; never edit it.
7. A chunk that makes a choice the plan leaves open writes it in its return slip (choice, options, reason).
   The foreman logs it in `BigDataSet-Dec01/DECISIONS.md` (rows A14 onward). Chunks never edit
   `DECISIONS.md`, `run_state/` or `cruxvault/TASKHUB.md`.
8. A cluster chunk submits its jobs through `hpc run <cluster> "sbatch ..."`, writes every job id to its own
   `jobs.tsv` (columns `jobid, cluster, purpose, submitted_utc, cpus, mem, time`), and returns. It does not
   wait and does not poll. On Solar every job uses `-A compbio-lab -w cs-venus-03` and writes only under
   `/localscratch/mfa76/`. On Nibi every job writes only under `/scratch/mforooz/epi4d`. On Nibi nothing runs on a
   login node except `sbatch`, `squeue`, `sacct`, `mkdir` and file listing. On Solar the head node
   (cs-star2) runs only `sbatch`, `srun`, `squeue` and `sacct`; every read of a Solar file (listing,
   collect, digest, `cat`) runs as a job on cs-venus-03 (`srun -A compbio-lab -w cs-venus-03 ...`). Never resubmit a pilot job
   (`cruxvault/results/t399/pilot/jobids.txt`). Exit 69 means the tunnel is down: stop and report.
9. No dataset passes through the laptop. Metadata queries (ENCODE REST, IHEC listing, ontology files) from
   the laptop are allowed. Use the client name `generic-client`, as the pilot did.
10. Cost guard: every estimate gives gate cost and production cost on separate lines. Pilot figures
    (`cruxvault/results/t399/PILOT.md` section 4): gates 3.89 job-h per unit; production 1.49 to 1.56 job-h
    per measurement on the capped set (halves of the base view only). One job-h is one wall hour of a
    4-CPU job.
11. Cross-cluster comparison: each cluster writes a small digest file (per h5: file sha256, and a content
    sha256 over its datasets in sorted name order). The laptop pulls and compares digest files only.
12. Terms. A read-set component is the unit table's `component` value: source records that share reads
    form one component, and one component is one measurement. A stratum is defined where it is used.

### Pinned interfaces shared by the chunks

**Identifiers** (`tools/epi4d/ids.py`):
- `measurement_id(uid: str) -> str`: the unit table's `uid` with `|` replaced by `.`, plus `.pooled`
  (example `ENCODE|ENCSR141UTI` gives `ENCODE.ENCSR141UTI.pooled`). It must match `^[A-Za-z0-9._-]+$`; any
  other character is replaced by `_`, and the scope step asserts that the ids stay unique.
- `view_id(measurement_id, view, version) -> str`: `<measurement_id>.<view>.v<version>`.
- `seed(view_id) -> int`: `int.from_bytes(hashlib.sha256(view_id.encode()).digest()[:4], "big")`.
- `view_path(store_root, view_id, half=None) -> Path`: `<store_root>/<measurement_id>/<view>.v<version>.h5`,
  or `<view>.v<version>.pr1.h5` / `.pr2.h5` for a half.
- `sha256_file(path) -> str`.

**Catalogue tables** in `configs/epi4d_v1/` (tab-separated, `\n` line ends, rows sorted by key):
- `measurements.tsv` (scope chunk): `measurement_id, uid, source, accession, cell_key, assay, assay_class,
  lab, project, donor, run_type, read_length, rl_bin, component`. `assay` is one of the 15 panel names or
  `control`. `run_type` is `SE`, `PE`, `mixed` or `unknown` (the unit table's `layout`).
- `assays.tsv` (scope chunk): `assay, assay_class, pipeline, mapq, multimapping, filter_chrs, tn5_shift,
  ext_shift, ext_extsize`. `ext_extsize` is `fraglen` or `150`. Values come from the docstring of
  `cruxvault/results/t399/pilot/pilot_run.py` and `SPEC.md` section 4.
- `cell_types.tsv` (groups chunk): `cell_key, name, ontology_id, ontology_source, group_id,
  n_assays, n_measurements`. `cell_key` is the unit table's `cell_key` (planner's decision: the ontology id
  is a column, and the key stays the normalized name that the 330 count rests on).
- `groups.tsv` (groups chunk): `group_id, group_name, n_cell_types, members`.
- `views.tsv` (core chunk): `view, version, applies_to, needs, parameters, established_operation, gate`.
  The 11 views: `base, depth50, depth25, depth10, ctlmix25, ctlmix50, nodedup, mapq0, crop36, crop50,
  pe2se`. `needs` lists `base`, `unfiltered`, `noseq`, `control`, `umap`. All versions start at 1.
  Halves (foreman ruling 1, `DESIGN.md` section 1): every view has the halves `pr1` and `pr2`, made by
  `encode_task_spr.py` on the view's own tagAlign with the seed `ids.seed(view_id)`. The pilot supports
  this: `closeout/collect/steps.tsv` gives a mean of 167.66 s (0.047 job-h) for the split of a base
  tagAlign and a mean of 0.014 job-h for the scan of one half, i.e. at most 0.047 + 2 x 0.014 = 0.075
  job-h per view, under the ruling's 0.1 job-h limit. No view is cut to base-only halves. Planner's
  estimate of the sum over the non-base views: about 0.3 to 0.4 job-h per measurement on top of the pilot's
  1.49 to 1.56, and about twice the store bytes. The canary measures both (PI checkpoint item).
- `inputs.tsv` (inputs chunk): `unit_id, in_scope, file, role, url, md5, bytes, replicate, run_type,
  read_length, pipeline_version`. `role` is `filtered`, `unfiltered` or `noseq`. `unit_id` is a
  `measurement_id`, or the same form of id for a control experiment outside the 5,421 (`in_scope` = 0).
- `build_spec.tsv` (inputs chunk): `measurement_id, pipeline, pipeline_version, base_source,
  control_unit, aligner, centre, platform, depth_reads, sample10, pe2se_source, views`. `depth_reads` is
  the filtered read count that the source reports (ENCODE: the flagstat total of the released filtered
  BAM; EpiATLAS: the source metadata), or `unknown`. `pe2se_source` is `unfiltered`, `filtered` or empty. `base_source` is `released_filtered`, `our_filter` or `noseq_filter`.
  `views` is a comma-separated list of view names.
- `split.tsv` (split chunk): `measurement_id, split, group_id, rule`. `split` is `train`, `val_groups`,
  `val_tracks`, `test_a` or `test_b`. It is frozen and never rewritten.
- `split_changes.tsv` (split chunk; header only at the freeze; append-only): `date, measurement_id,
  old_split, new_split, reason`. `new_split` may be `set_aside`. `catalogue.load` applies it after
  `split.tsv`.
- `canary.tsv` and `assignment.tsv` (canary chunk): `measurement_id, stratum, split, reason,
  filtered_count_check, expected_production_job_h` and `measurement_id, cluster, input_bytes`.

**Cluster config** (`configs/epi4d/<cluster>.json`), keys: `cluster, root, store, work, dl, reads, logs,
code, runtime, runtime_version, sif, sif_sha256, image_ref, chrsz, umap_k36, umap_k50, conda_sh, env_counts, env_macs, sbatch_flags,
threads, download_streams`. `sbatch_flags` is a list (Solar: `["-A", "compbio-lab", "-w", "cs-venus-03"]`).

**Cluster layout** under `root`: `dl/<file name>` and `<file name>.md5ok`; `work/<measurement_id>/`;
`reads/<measurement_id>/<arm>.tagAlign.gz` (the kept filtered reads, decision A3);
`store/<measurement_id>/<view>.v<version>.h5` with its 2 half files, `meta.json` and `steps_<stage>.tsv`;
`store/MANIFEST.d/<measurement_id>.tsv` with columns `path, bytes, sha256, view_id` (one file per
measurement, so that parallel jobs never write one file); `store/MANIFEST.tsv` is their sorted
concatenation, written by `epi4d verify --merge`. Each view h5 has `starts/<chrom>` of shape [n, 2] and
`extended/<chrom>` of shape [n], as `pilot_run.py::write_view` writes them, plus the attrs `view_id`,
`recipe_version`, `seed`, `image_sha256`, `code_commit`, `input_md5` and the attrs of
`pilot_run.py::scan_view`, except that no attr holds an absolute path or a time (the `tagalign` attr is
the file name only), so that 2 clusters can write the same bytes.

**Python functions** (each module also has `main(argv) -> int`):
- `config.load(path) -> dict` (fails on a missing key).
- `catalogue.load(dir) -> Catalogue`; `Catalogue.measurement(measurement_id) -> dict` with the keys of
  `measurements.tsv` and `build_spec.tsv` plus `inputs` (list of `inputs.tsv` rows), `control_inputs`,
  `views` (list), `split`, `assay_row`; `Catalogue.registry() -> dict[view, row]`;
  `Catalogue.users(control_unit) -> list[measurement_id]`.
- `reads.prepare(m: dict, cfg: dict, views: list[str]) -> dict`: downloads with md5 check, filters, pools,
  estimates fraglen, and writes one tagAlign per requested view. Returns the `meta` dict:
  `{"measurement_id", "paired_end", "fraglen", "lines": {arm: n}, "views": {view: tagalign path},
  "halves": {view: [pr1 path, pr2 path]}, "seeds": {view: int}, "inputs_md5": {...}}`, also written to
  `work/<measurement_id>/meta.json`.
- `emulate.crop(ta_in, ta_out, k: int, umap_bed, paired_end: bool) -> dict` with `n_in`, `n_kept`.
- `store.write(m: dict, cfg: dict, meta: dict) -> list[dict]`: scans every view into its h5 and returns
  the manifest rows.
- `verify.check_measurement(store_root, measurement_id) -> dict` and `verify.merge(store_root) -> Path`.
- `gates.filtered_count(m, cfg, meta) -> dict` (our filtered read count against the released filtered
  BAM's, per replicate; decision A8).
- `gates.reproduction(m, cfg, meta) -> dict`; `gates.emulation_pass(r_emulated, r_halves, lfc_emulated,
  lfc_halves) -> bool`; `gates.compare_views(h5_a, h5_b, top_bins_of) -> dict` with `pearson_r` and
  `peak_log2_ratio`.

**Command line.** Wave-1 chunks run their module directly (`python -m epi4d.scope`, `python -m
epi4d.groups`), so they do not need `__main__.py`; `tools/epi4d/` works as a namespace package until C3's
`__init__.py` lands. From wave 2 on (`tools/epi4d/__main__.py`, lazy import, one module per verb):
`scope`, `groups`, `inputs`, `split`, `split-check`, `canary`, `canary-check` (catalogue side);
`catalogue-check`, `config-check` (core); `build <measurement_id> --config <json> --catalogue <dir>
[--stage prep|count|all] [--views a,b] [--gates] [--keep-inputs]`; `verify --config <json> [--ids <file>]
[--merge]`; `gate reproduction|emulation ...`; `collect --config <json> --out <dir>`.
`build` skips a view whose h5 exists and whose sha256 matches its manifest row.

**Two stages.** `--stage prep` runs `reads.prepare`. `--stage count` runs `store.write`. The count stage of
a ChIP-seq measurement needs the prep stage of its control (control mixing). The count stage of a control
needs the fraglen of its ChIP-seq users, by the fraglen rules of `tools/onion_data/extended_counts.py`
(rule 4, then rule 5 for a control with no user in scope). The job scripts order the stages with
`--dependency=afterok` on live jobs only: when the needed `work/<measurement_id>/meta.json` already
exists, the edge is left out (same rule on every cluster; Fir refuses `afterok` on a finished job).

## Acceptance criteria

- `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_ids_config.py tests/test_epi4d_catalogue.py tests/test_epi4d_scope.py tests/test_epi4d_groups.py tests/test_epi4d_inputs.py tests/test_epi4d_split.py tests/test_epi4d_reads.py tests/test_epi4d_emulate.py tests/test_epi4d_store_verify.py tests/test_epi4d_gates.py tests/test_epi4d_submit_collect.py tests/test_epi4d_canary.py tests/test_docs.py -q` : 0 failed, 0 errors.
- `PYTHONPATH=tools /Users/mforooz/miniforge3/envs/candii/bin/python -m epi4d catalogue-check --dir configs/epi4d_v1` : exit 0; the last line is `cell_types 330 assays 16 measurements 5421`.
- `(cd configs/epi4d_v1 && shasum -a 256 -c MANIFEST.sha256)` : every line `OK`.
- `(cd configs/epi4d_v1 && shasum -a 256 -c SPLIT_FROZEN.sha256)` : every line `OK`.
- `PYTHONPATH=tools /Users/mforooz/miniforge3/envs/candii/bin/python -m epi4d split-check --dir configs/epi4d_v1` : exit 0; prints `group_leak 0`, `donor_leak 0`, `component_leak 0`.
- `PYTHONPATH=tools /Users/mforooz/miniforge3/envs/candii/bin/python -m epi4d canary-check --dir configs/epi4d_v1` : exit 0; prints `n` between 90 and 120 and `strata_below_2 0` (the number of canary strata that have 2 or more buildable measurements in `build_spec.tsv` but fewer than 2 in `canary.tsv`).
- `PYTHONPATH=tools /Users/mforooz/miniforge3/envs/candii/bin/python -m epi4d config-check configs/epi4d/nibi.json configs/epi4d/solar.json` : exit 0.
- `awk -F'\t' 'NR>1 && $2!=$3' cruxvault/results/t405/setup/task_script_hashes.tsv | wc -l` : `0` (the ENCODE task scripts in the Nibi image equal those in the Solar image).
- `awk -F'\t' 'NR>1 && $NF!="pass"' cruxvault/results/t405/smoke/result.tsv | wc -l` : `0`.
- `awk -F'\t' 'NR>1 && $2!=$3' cruxvault/results/t405/setup/runtime.tsv | wc -l` : `0`, or `SETUP.md` has a line `runtime difference:` with the reason (foreman ruling 17).
- `grep -c '^verdict: \(keep\|drop\)$' cruxvault/results/t405/epiatlas_diag/DIAG.md` : `1`.
- `git grep -nE 'localscratch|/scratch/mforooz|compbio-lab|def-maxwl' -- tools/epi4d` : no output.
- `bash cruxvault/results/t405/runall.sh` : exit 0; no `MISMATCH` line.
- `git status --short cruxvault/results/t399` : no output.

## Chunks

### C0 Branch prerequisites   wave 0
Goal: Bring the count builder of `origin/main` onto the branch and open the results folder for tracking.
Owns: `.gitignore`; `DECISIONS.md` (repo root, merge resolution only); `cruxvault/TASKHUB.md` (merge
resolution only); `cruxvault/results/t405/README.md`.
Interfaces: After this chunk, `tools/onion_data/extended_counts.py` exists and
`tools/onion_data/read_starts.py::scan` accepts `ext=(shift, extsize)`. `.gitignore` has the line
`!cruxvault/results/t405/`. Merge with `git merge origin/main` (no rebase). In the 2 conflicted files keep
both sides' rows; for `cruxvault/TASKHUB.md` regenerate it with the crux refresh command if the crux skill
gives one, else keep both sides.
Depends on: none
Serves: `CLAUDE.md` global rule "Merge origin/main into your branch as you go"; `SPEC.md` section 4 (the
builder of task t400); AGENTS.md section 4.11.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_t400_extended_counts.py tests/test_t392_read_starts.py tests/test_docs.py -q`

### C1 Scope tables   wave 1
Goal: Move the unit-table selection and the greedy cap of 3 into the repo and write the measurement and
assay tables, reproducible from inputs pinned by sha256.
Owns: `tools/epi4d/scope.py`; `configs/epi4d_v1/measurements.tsv`; `configs/epi4d_v1/assays.tsv`;
`configs/epi4d_v1/inputs_pin.tsv`; `cruxvault/results/t405/scope/SCOPE.md`;
`cruxvault/results/t405/scope/stage_counts.tsv`; `tests/test_epi4d_scope.py`.
Interfaces: `PYTHONPATH=tools python -m epi4d.scope --survey-root <SURVEY> --out configs/epi4d_v1`. `scope.select(units_df)
-> df` and `scope.greedy_cap(df, cap=3) -> df` hold the logic of `cruxvault/results/t399/recount/recount.py`
unchanged (keys lab, layout, rl_bin, donor, source; ties by uid; decision A6). The command refuses to run
when the sha256 of `work/units.tsv` differs from `inputs_pin.tsv` (columns `path, bytes, sha256, authority`,
authority = the Nibi path). It asserts the stage counts 13,355 / 13,214 / 12,141 / 5,421, 330 cell types,
2,829 cell type x assay pairs, and reports the kept `uid` diff against `scope_capped.tsv` of SURVEY (55 in, 54 out; decision A22). It writes
`measurements.tsv` and `assays.tsv` with the pinned columns. It does not import `ids.py` (same wave); it
implements the pinned `measurement_id` rule inline, and C6's test checks that every tracked
`measurement_id` equals `ids.measurement_id(uid)`.
`stage_counts.tsv` also gives the capped counts per source, run type and assay class. The module also
keeps the unit-table builder's functions that the cap needs (`cell_key`, `rl_bin`, `assay_group` from
`cruxvault/results/t399/scripts/build_units.py`); it does not rebuild `units.tsv` from the portals.
Depends on: C0
Serves: `PLAN.md` section 2 step 1; `DESIGN.md` section 1; decision rows 1, 2, A6, A12, 16.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_scope.py -q`
(the test covers the cap on a synthetic unit table with planted ties, and checks the tracked
`measurements.tsv`: 5,421 unique ids, 330 cell keys, 16 assays, at most 3 rows per cell key x assay).

### C2 Similarity groups   wave 1
Goal: Map the 330 cell types to CL or Uberon ids and form the similarity groups.
Owns: `tools/epi4d/groups.py`; `configs/epi4d_v1/cell_types.tsv`; `configs/epi4d_v1/groups.tsv`;
`configs/epi4d_v1/ontology_pin.tsv`; `cruxvault/results/t405/groups/GROUPS.md`;
`cruxvault/results/t405/groups/unmapped.tsv`; `tests/test_epi4d_groups.py`.
Interfaces: `PYTHONPATH=tools python -m epi4d.groups --survey-root <SURVEY> --ontology-dir <dir> --out configs/epi4d_v1`.
Input cell types: the 330 `cell_key` values of `scope_capped.tsv` (sha256 pinned above), with the ENCODE
`biosample_ontology.term_id` of `work/encode_experiments.tsv` and the EpiATLAS ontology columns of
`dl/epiatlas/IHEC_sample_metadata_harmonization.v2.0_extended.csv`. The CL and Uberon OBO files are
downloaded once to the scratchpad and pinned in `ontology_pin.tsv` (`file, url, version, bytes, sha256`);
the parser is standard-library code in `groups.py`. Group rule (`DESIGN.md` section 6): cell types that
share an ancestor at a fixed depth form one group; the depth and the maximum group size are the chunk's
choice, fixed in code and reported in `GROUPS.md` with the group size distribution. A cell line with an
EFO id maps through the ENCODE slims or stays a group of one; the chunk states the rule. `group_id` is the
ontology id of the defining node. Every one of the 330 cell keys gets exactly one group; a cell type with
no ontology id goes to `unmapped.tsv` and becomes a group of one.
Depends on: C0
Serves: `PLAN.md` section 2 step 2; `DESIGN.md` section 6; decision row 13.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_groups.py -q`
(OBO parser and depth rule on a small synthetic ontology; the tracked `cell_types.tsv` has 330 unique keys,
each with one `group_id` present in `groups.tsv`).

### C3 Core library, view registry and command line   wave 1
Goal: Write the shared identifiers, the config and catalogue loaders, the view registry and the command
dispatcher that every other chunk imports.
Owns: `tools/epi4d/__init__.py`; `tools/epi4d/__main__.py`; `tools/epi4d/ids.py`; `tools/epi4d/config.py`;
`tools/epi4d/catalogue.py`; `tools/epi4d/registry.py`; `configs/epi4d_v1/views.tsv`;
`tests/test_epi4d_ids_config.py`; `tests/test_epi4d_catalogue.py`;
`tests/fixtures/epi4d/catalogue/measurements.tsv`; `tests/fixtures/epi4d/catalogue/assays.tsv`;
`tests/fixtures/epi4d/catalogue/cell_types.tsv`; `tests/fixtures/epi4d/catalogue/groups.tsv`;
`tests/fixtures/epi4d/catalogue/views.tsv`; `tests/fixtures/epi4d/catalogue/inputs.tsv`;
`tests/fixtures/epi4d/catalogue/build_spec.tsv`; `tests/fixtures/epi4d/catalogue/split.tsv`;
`tests/fixtures/epi4d/catalogue/split_changes.tsv`;
`tests/fixtures/epi4d/cluster.json`.
Interfaces: Everything under "Pinned interfaces" for `ids`, `config`, `catalogue` and the command line.
`registry.py` holds the 11 view recipes of `DESIGN.md` section 4 as data (halves belong to every view) and writes `views.tsv`
(`python -m epi4d registry --out configs/epi4d_v1/views.tsv`); `registry.views_for(m_row, sample10: bool)
-> list[str]` applies the rules of decision rows 3, 4, 5: every measurement gets `base, depth50,
depth25, depth10, crop36, crop50`; ChIP-seq (not control) adds `ctlmix25, ctlmix50`; `run_type` PE adds
`pe2se`; accessibility adds `nodedup`; `sample10` adds `nodedup, mapq0` (on any assay class). `mixed` and `unknown` run types
get no `pe2se` until the inputs chunk resolves the run type per file. `catalogue-check` validates key
uniqueness and foreign keys (tables that do not exist yet are skipped with a printed note) and prints
`cell_types <n> assays <n> measurements <n>` as its last line. The fixture catalogue has 6 measurements:
ENCODE ChIP-seq single-end and paired-end, their control, ATAC-seq, DNase-seq, and EpiATLAS paired-end
ChIP-seq.
`__main__` maps each verb to a module by name with `importlib`, so a verb whose module is not written yet
fails only when it is called.
Depends on: C0
Serves: `DESIGN.md` sections 1, 3, 4; decision rows 3, 4, 5, 16.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_ids_config.py tests/test_epi4d_catalogue.py -q`

### C4 Cluster setup on Nibi and Solar   wave 1
Goal: Port the pilot environment to Nibi, record the Solar environment, and write one config per cluster.
Owns: `slurm/epi4d/env_setup.sh`; `slurm/epi4d/probe.sh`; `configs/epi4d/nibi.json`;
`configs/epi4d/solar.json`; `cruxvault/results/t405/setup/SETUP.md`;
`cruxvault/results/t405/setup/jobs.tsv`; `cruxvault/results/t405/setup/collect_setup.sh`.
Interfaces: Config keys as pinned. Container runtime (foreman ruling 17): the probe jobs print
`apptainer --version` and `singularity --version` on a Nibi compute node and on cs-venus-03. The 2 configs
use the same runtime and version when both nodes offer it (also through a module on Nibi). If they cannot
match, `SETUP.md` gets the line `runtime difference: <both versions, reason>`, and the smoke check
`nibi_equals_solar` decides whether the difference matters. Nibi root `/scratch/mforooz/epi4d`. Solar root `/localscratch/mfa76/epi4d`
(new folder; the pilot folder `/localscratch/mfa76/epi4d_pilot` stays untouched, and `solar.json` points at
its `env/miniforge`, its image and its chromosome sizes file). `env_setup.sh` is the pilot's
`cruxvault/results/t399/pilot/env_setup.sh` with the root as an argument and `apptainer` in place of
`singularity` where the cluster has it. Jobs to submit and record (no waiting):
(1) Nibi probe job (1 CPU, 10 min): `curl` to `www.encodeproject.org` and `ihec-epigenomes.org` from a
compute node, and the download rate at 1, 4 and 8 streams on 3 distinct pilot files. If the compute node
has no internet, the chunk stops and reports this as a cluster issue.
(2) Nibi env job: miniforge and the 2 environments of the pilot, the chip-seq-pipeline2 v2.2.2 image pulled
by its registry digest (`image_ref`, read from the registry in the job), the GRCh38_EBV chromosome sizes
(md5 `c95303fb77cc3e11d50e3c3a4b93b3fb`), and the Umap single-read mappability tracks for k = 36 and k = 50
on GRCh38. It writes `env/versions.txt` and the sha256 of every `encode_task_*.py` in the image.
(3) Solar job on cs-venus-03: the same sha256 list from the pilot image, the 2 Umap tracks, the runtime
version, and `mkdir` of the new root.
`collect_setup.sh` (run later by C11) reads both clusters once (Solar through `srun` on cs-venus-03) and
writes `cruxvault/results/t405/setup/runtime.tsv` (`item, nibi, solar`),
`cruxvault/results/t405/setup/task_script_hashes.tsv` (`script, nibi_sha256, solar_sha256`),
`versions_nibi.txt`, `versions_solar.txt` and `download_rate_nibi.tsv`, and fills `sif_sha256` in the 2
configs. C4 leaves `sif_sha256` for Nibi as `PENDING`.
Depends on: C0
Serves: `PLAN.md` section 2 step 3; `DESIGN.md` section 3; decision rows 11 (Nibi and Solar share), 20.
Test: `bash -n slurm/epi4d/env_setup.sh && bash -n slurm/epi4d/probe.sh && bash -n cruxvault/results/t405/setup/collect_setup.sh && /Users/mforooz/miniforge3/envs/candii/bin/python -c "import json,csv;[json.load(open(f'configs/epi4d/{c}.json')) for c in ('nibi','solar')];assert len(list(csv.DictReader(open('cruxvault/results/t405/setup/jobs.tsv'),delimiter='\t')))>=3"`

### C5 EpiATLAS p-value scale diagnosis, submission   wave 1
Goal: Submit the jobs that isolate why our p-value track and the released EpiATLAS track differ in scale
on the 2 pilot EpiATLAS experiments.
Owns: `cruxvault/results/t405/epiatlas_diag/diag.py`; `cruxvault/results/t405/epiatlas_diag/submit.sh`;
`cruxvault/results/t405/epiatlas_diag/PLAN.md`; `cruxvault/results/t405/epiatlas_diag/jobs.tsv`.
Interfaces: Experiments: `IHECRE00000004.H3K27ac` (ratio of means of the p-value track 1.205) and
`IHECRE00001002.H3K4me3` (0.656), with their pilot outputs under `/localscratch/mfa76/epi4d_pilot/`
(read-only; new files go to `/localscratch/mfa76/epi4d/diag/`). `PLAN.md` is written before any job runs
and fixes: (1) the arms, at most 6 per experiment, each one change against the pilot's p-value track:
the scale factor of the MACS2 `bdgcmp -m ppois` step (`min(ChIP reads, control reads) / 1e6`) recomputed
from the read counts that IHEC reports; the control subsampling rule; the control file choice; the
fragment length that IHEC reports; the treatment tagAlign without our filter pass; the MACS2 version and
signal options of the IHEC container v1.1.4. (2) the measure: Pearson r and ratio of means at 25 bp, by
the pilot's `compare_bw.py`. (3) the verdict rule of decision row 19: `drop` only when an arm that removes
an error in our procedure (a step that departs from the documented ENCODE or IHEC procedure) brings r to
0.99 or more on both experiments and no documented IHEC difference explains the gap; else `keep`, with
the arm that explains the gap, or "not isolated". Budget: 20 job-h at most (decision row 19), 64 GB per signal job, all on
cs-venus-03. `submit.sh` stops submitting when the planned arms x the pilot's mean signal-track time
(4,927.81 s = 1.37 job-h) pass 20 job-h; 2 experiments x 6 arms x 1.37 = 16.4 job-h. Each arm writes `arm.json` (`experiment, arm, pearson_r, ratio_of_means, wall_s`).
Depends on: C0
Serves: decision row 19; `PILOT.md` section 2 (EpiATLAS misses).
Test: `bash -n cruxvault/results/t405/epiatlas_diag/submit.sh && /Users/mforooz/miniforge3/envs/candii/bin/python -m py_compile cruxvault/results/t405/epiatlas_diag/diag.py && grep -c '^verdict rule' cruxvault/results/t405/epiatlas_diag/PLAN.md && awk -F'\t' 'NR>1' cruxvault/results/t405/epiatlas_diag/jobs.tsv | wc -l`
(expected: no syntax error, `1`, and at least 2 job rows).

### C6 Input files, base source, views and download bytes   wave 2
Goal: Resolve every file of every measurement, choose the base source per pipeline version, draw the 10%
sample, and compute the exact download in bytes.
Owns: `tools/epi4d/inputs.py`; `configs/epi4d_v1/inputs.tsv`; `configs/epi4d_v1/build_spec.tsv`;
`cruxvault/results/t405/inputs/INPUTS.md`; `cruxvault/results/t405/inputs/bytes_summary.tsv`;
`cruxvault/results/t405/inputs/unresolved.tsv`; `tests/test_epi4d_inputs.py`.
Interfaces: `python -m epi4d inputs --catalogue configs/epi4d_v1 --cache <scratchpad dir>` (network; the raw
API answers are cached, and their sha256 list goes in `INPUTS.md`). It generalizes
`cruxvault/results/t399/pilot/resolve_picks.py` (ENCODE: the newest ENCODE4 analysis, filtered and
unfiltered BAM per replicate, md5, size, pipeline version, `possible_controls`; EpiATLAS: the `noseq.bam`
and its md5 from the IHEC listing, the size by an HTTP HEAD request, the Input of the same EpiRR as the
control, aligner and centre as covariates). Rules:
(1) base source (decision A8): `released_filtered` for ChIP-seq and ATAC-seq pipeline versions v1.4.0,
v1.5.1, v1.6.0, v1.6.1, v1.8.0, v1.8.1 and v1.9.1; `our_filter` for DNase-seq and for every other version;
`noseq_filter` for EpiATLAS.
(2) files per measurement (`DESIGN.md` section 5): the filtered BAM when `base_source` is
`released_filtered`; the unfiltered BAM when the measurement is paired-end, accessibility, in the 10%
sample or `our_filter`; the `noseq.bam` for EpiATLAS.
(3) the 10% sample (decision row 4, foreman ruling 2): 10% of all 5,421 measurements, about 540.
Stratify by assay x source x run type; in each stratum take the `round(0.1 n)` rows with the smallest
`ids.seed(measurement_id)`, then add or remove rows in seed order over all strata until the total is 542.
A sampled accessibility measurement already has `nodedup` and gains `mapq0`.
(4) `views` = `registry.views_for(...)`, with the run type resolved per file for `mixed` and `unknown`.
`pe2se_source` is `unfiltered` for ENCODE paired-end measurements and `filtered` for the 521 EpiATLAS
paired-end measurements (the method is in C8).
(6) `platform`, `depth_reads` and `pipeline` are filled for the split balance (foreman ruling 12).
(5) control: each ChIP-seq measurement gets a `control_unit`. A control outside the 5,421 enters
`inputs.tsv` with `in_scope` = 0 and its filtered BAM only.
`bytes_summary.tsv` gives bytes by source x role x in_scope, and the total. A measurement whose files do
not resolve goes to `unresolved.tsv` with the reason and stays in `measurements.tsv`. After the run the chunk copies the API
cache (metadata only) to Nibi `/project/def-maxwl/mforooz/epi4d/survey_inputs/api_cache/` with
`rsync -a --no-g --no-p -e 'ssh -o BatchMode=yes'`, and `INPUTS.md` gives the path and the file count. `INPUTS.md` states
the total against the stop rule: a total above 60 TB (1.5 x the 40 TB bound of `PLAN.md` section 1) is
reported to the foreman as a PI item.
Depends on: C1, C3
Serves: `PLAN.md` section 2 steps 1 and 4; `DESIGN.md` section 5; decision rows 4, 7, 8, A8.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_inputs.py -q`
(rules 1 to 5 on recorded API answers for the 6 fixture measurements; the tracked tables: every
`measurement_id` of `measurements.tsv` is in `build_spec.tsv` or `unresolved.tsv`, every `measurement_id` equals `ids.measurement_id(uid)`, every md5 is 32 hex
characters, every `bytes` is a positive integer, and `sample10` marks 542 of the 5,421 rows, minus any unresolved row).

### C7 Frozen split with Test A and Test B   wave 3
Goal: Draw the split from catalogue metadata, with both test sets and a validation set that mirrors both,
and freeze it.
Owns: `tools/epi4d/split.py`; `configs/epi4d_v1/split.tsv`; `configs/epi4d_v1/split_changes.tsv`;
`configs/epi4d_v1/SPLIT_FROZEN.sha256`;
`cruxvault/results/t405/split/SPLIT.md`; `cruxvault/results/t405/split/balance.tsv`;
`tests/test_epi4d_split.py`.
Interfaces: `python -m epi4d split --dir configs/epi4d_v1 --ag2 cruxvault/results/t399/alphagenome_outside_estimate.tsv`
and `python -m epi4d split-check --dir configs/epi4d_v1`. Rules (`SPEC.md` section 6, `DESIGN.md` sections 2
and 6, decision rows 13, 14, 15, A1):
(1) Test A and `val_groups` hold whole similarity groups. The group draw is a function of `group_id` only
(`ids.seed(group_id)` against the target fractions), so a later group gets its split without a redraw.
(2) Test B and `val_tracks` hold whole cell type x assay cells inside training cell types. A cell type keeps
at least 2 training assays.
(3) No leakage: a similarity group, a donor and a read-set component each sit in one side of the
train / held-out boundary. A donor shared between a training group and a held-out group moves the smaller
side's tracks out of training, and `SPLIT.md` counts them.
(4) Per-covariate balance (`SPEC.md` section 6, foreman ruling 12). Covariates: run type, read length
bin, lab, source, assay class, platform, pipeline with its version, and depth (log10 of `depth_reads`).
Dedup is constant on the base view and is not a balance covariate. The imbalance metric is the
standardized mean difference between a held-out arm (`test_a`, `test_b`, `val_groups`, `val_tracks`) and
`train`. For a numeric covariate it is `abs(mean_arm - mean_train) / pooled sd`. For each level of a
categorical covariate with 20 or more training measurements it is `abs(p_arm - p_train) /
sqrt((p_arm (1 - p_arm) + p_train (1 - p_train)) / 2)`. The imbalance of a draw is the maximum over
covariates, levels and arms. The chunk tries at most 20 salt values for the hash and keeps the draw with
the smallest imbalance; the salt is a constant in code. `balance.tsv` has one row per covariate x level x
arm with its value, and `SPLIT.md` names every value above 0.25.
(5) The test sets hold tracks outside AlphaGenome 2's training set, counted in `SPLIT.md`.
(6) Target fractions are the chunk's choice, logged; the default is 10% of groups each for Test A and
`val_groups`, and 10% of the remaining cells each for Test B and `val_tracks`.
(7) Refill rule (`SPEC.md` section 6, foreman ruling 13), `python -m epi4d split --refill <ids file>
--reason <text>`: a test or validation measurement that fails its gate becomes `set_aside` and never
moves to `train`. For `test_b` and `val_tracks`, the replacement is the training cell type x assay cell of
the same stratum (assay x source x run type) with the smallest `ids.seed(measurement_id + ":refill")`
whose move keeps rules 2 and 3; all its measurements move. For `test_a` and `val_groups` there is no
replacement, because whole groups are held out. Every change is one appended row of `split_changes.tsv`;
`split.tsv` and its sha256 do not change.
`SPLIT_FROZEN.sha256` is `shasum -a 256` of `split.tsv`, `groups.tsv` and `cell_types.tsv`. `split-check`
recomputes rules 1 to 3 and prints `group_leak <n>`, `donor_leak <n>`, `component_leak <n>`. `SPLIT.md`
holds the group table and the split balance for the PI (`PLAN.md` section 2 step 2). No signal is read.
Depends on: C1, C2, C3, C6
Serves: `PLAN.md` section 2 step 2; `DESIGN.md` section 6; `SPEC.md` section 6; decision rows 13, 14, 15, A1.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_split.py -q`
(planted leaks on a synthetic catalogue are caught; the draw is a pure function of the ids; the tracked
`split.tsv` covers all 5,421 ids and passes `split-check`; `SPLIT_FROZEN.sha256` matches; the imbalance
metric on a hand-computed case; a refill on the synthetic catalogue appends one row and keeps rules 2 and 3).

### C8 Reads stage: from BAMs to one tagAlign per view   wave 2
Goal: Generalize the `prep` stage of the pilot into `reads.prepare`, driven by the catalogue and the
cluster config.
Owns: `tools/epi4d/reads.py`; `tools/epi4d/download.py`; `tests/test_epi4d_reads.py`.
Interfaces: `reads.prepare` as pinned; `download.fetch(row, dl_dir) -> dict` (md5-checked, from
`cruxvault/results/t399/pilot/download.py`). The code is `cruxvault/results/t399/pilot/pilot_run.py`
(`filter_args`, `filter_done`, `raw_index_only_failure`, `prep`, the control-mixing block of `build`, and
the `filter_se` and `bam2ta_se` steps of `pe2se`) with these changes only:
(1) paths and thread counts come from `cfg`; experiments come from `Catalogue.measurement`.
(2) `base_source`: `released_filtered` converts the released filtered BAM with `encode_task_bam2ta.py`
and runs no filter pass; `our_filter` and `noseq_filter` run the assay's ENCODE filter as the pilot did.
(3) The `nodedup` and `mapq0` filter passes run only when the view is requested. The fragment length
(xcor) still needs the no-dedup filtered reads of a ChIP-seq measurement: when the unfiltered BAM is not
an input, xcor runs on the released filtered BAM, and `meta` records `fraglen_source`. The canary measures
the difference this makes against the pilot's fraglen.
(4) `pe2se` (`DESIGN.md` section 4): both mates of the unfiltered paired-end BAM as single-end reads, the
single-end filter, single-end Picard dedup, and single-end xcor; no realignment (`pe2se_source` =
`unfiltered`). For EpiATLAS paired-end measurements (`pe2se_source` = `filtered`, foreman ruling 10) the
`noseq.bam` is already pair-filtered, so the method is: keep read 1 of each pair (`samtools view -f 64`,
the operation chip.wdl uses for paired-end xcor), clear the pair flags, then the same single-end ENCODE
filter, Picard dedup and xcor. The h5 attr `pe2se_source` records which method made the view. The
`filtered` method is its own stratum of the emulation gate (C11); until it passes, the 521 views are
built only in the canary.
(8) Halves: after each view's tagAlign exists, `encode_task_spr.py` splits it with the seed
`ids.seed(view_id)`; `meta["halves"]` lists the 2 files.
(5) Every random step takes its seed from `ids.seed(view_id)` and runs inside the pinned image: the
`--pseudoreplication-random-seed` of `encode_task_spr.py` (for every view's halves), and the `srand` of the depth and control-mixing
`awk` steps. The depth ladder stays nested (one draw per fragment).
(6) `crop36` and `crop50` call `emulate.crop` (C9) on the base tagAlign.
(7) The base tagAlign, and each filter arm that was built, are copied to `reads/<measurement_id>/`.
Input BAMs are deleted after the stage unless `--keep-inputs` is set.
Depends on: C3
Serves: `PLAN.md` section 2 step 5; `DESIGN.md` sections 3 and 4; decision rows 3, 4, 5, 7, 8, A3, A8.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_reads.py -q`
(the filter argument strings equal the pilot's for chip, control, atac and dnase x single-end and
paired-end x base, nodedup and mapq0, written as literals in the test; the command plan of each of the 6
fixture measurements, with a recording stub in place of the shell runner, holds the expected steps and no
filter step for `released_filtered`; seeds differ per view and are stable; a skip when outputs exist).

### C9 Read-length crop emulation   wave 2
Goal: Write the `crop36` and `crop50` recipe.
Owns: `tools/epi4d/emulate.py`; `tests/test_epi4d_emulate.py`.
Interfaces: `emulate.crop` as pinned. A read is kept when the k-mer that starts at its 5' end lies inside a
uniquely mappable interval of the Umap single-read track for that k: plus strand `[start, start + k)`,
minus strand `[end - k, end)`. For paired-end tagAligns a fragment is kept when both mates are kept (2
lines per fragment, as the pilot's thinning assumes). A read shorter than k is dropped. The function
streams the tagAlign and holds only the intervals of one chromosome set in memory (numpy `searchsorted`).
It returns `n_in`, `n_kept`. The re-estimated fragment length is not this function's work: `reads.prepare`
runs xcor on the kept reads. The docstring states the known gap of `DESIGN.md` section 4.
Depends on: C3
Serves: `DESIGN.md` section 4 (crop row); decision rows 5, 6.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_emulate.py -q`

### C10 Count stage, store layout, manifest and verify   wave 2
Goal: Generalize the `build` stage of the pilot into `store.write`, and write `epi4d build` and
`epi4d verify`.
Owns: `tools/epi4d/store.py`; `tools/epi4d/build.py`; `tools/epi4d/verify.py`;
`tests/test_epi4d_store_verify.py`.
Interfaces: `store.write`, `verify.check_measurement`, `verify.merge` and the cluster layout as pinned.
`store.py` holds `write_view`, `scan_view` and the extension rule of `pilot_run.py::build` (accessibility
`(-75, 150)`; ChIP-seq `(0, fraglen)`; control by the fraglen rules of
`tools/onion_data/extended_counts.py`), and calls `tools/onion_data/read_starts.py::scan(..., ext=...)`.
`build.py` is the `build` verb: stage `prep` calls `reads.prepare`; stage `count` calls `store.write`, then
writes `MANIFEST.d/<measurement_id>.tsv`; a view whose h5 exists with a matching sha256 is skipped; with
`--gates` it calls `gates.reproduction` after the count stage, and `gates.filtered_count` when the
measurement has both a released filtered BAM and an unfiltered BAM. `verify.check_measurement` is
`pilot_run.py::view_checks` read back from the files: `pr1 + pr2 ==` the view on every bin, for every
view; the depth ladder
nests, start totals equal the main-chromosome line counts of `meta.json`, every manifest row's sha256
matches, and every h5 path equals `ids.view_path`. `verify` exits 1 on any failure and prints one line per
failed check.
Depends on: C3
Serves: `PLAN.md` section 2 step 5; `DESIGN.md` sections 1 and 3; `SPEC.md` section 4; decision row 16.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_store_verify.py -q`
(small synthetic tagAligns on a 2-chromosome genome: h5 layout and attrs; halves sum; nesting; a planted
bad half, a changed byte and a wrong path each fail `verify`; a second `build --stage count` writes nothing).

### C11 Gates and setup collection   wave 2
Goal: Write the reproduction gates and the emulation gate, and collect the setup job outputs of C4.
Owns: `tools/epi4d/gates.py`; `tools/epi4d/compare_bw.py`; `tests/test_epi4d_gates.py`;
`cruxvault/results/t405/gates/emulation_refs.tsv`; `cruxvault/results/t405/gates/GATES.md`;
`cruxvault/results/t405/setup/task_script_hashes.tsv`; `cruxvault/results/t405/setup/versions_nibi.txt`;
`cruxvault/results/t405/setup/versions_solar.txt`; `cruxvault/results/t405/setup/download_rate_nibi.tsv`;
`cruxvault/results/t405/setup/runtime.tsv`; `configs/epi4d/nibi.json`; `configs/epi4d/solar.json`.
Interfaces: `gates.reproduction`, `gates.emulation_pass`, `gates.compare_views` as pinned.
Reproduction gates are the pilot's, unchanged in rule (`PILOT.md` section 0): gate (a) Pearson r >= 0.99 on
the p-value and the fold-change track at 25 bp (`compare_bw.py` copied from the pilot); gate (b) 0 bins
differing from MACS2 `treat_pileup` (`extended_counts.macs2gate`). The emulation gate rule is
`DESIGN.md` section 4, fixed here: `emulation_pass` is true when `1 - r_emulated <= 1 - r_halves` and
`abs(lfc_emulated) <= abs(lfc_halves)`, where r is the genome-wide Pearson r of 25 bp extended counts and
lfc is the peak-height log2 ratio over the base view's top 1% bins. `gates.filtered_count` is the pilot's
comparison of `PILOT.md` section 3, per replicate; a pipeline version passes when every replicate checked
is exact. The emulation gates are marked "pending Fir or restore" and do not block the base views or the
canary build (foreman ruling 8). `emulation_refs.tsv` lists the 83 crop rows and 49 single-end rows of
`eic_v1_3` and the 2 pilot realignments (`row, kind, experiment, real_view_fir, real_view_nibi,
base_reads_nibi, base_reads_state, path`), where `base_reads_state` is `present`, `nearline`, `missing` or
`fir_unreachable`, read with one listing on Nibi and one `srun` listing on cs-venus-03. `GATES.md` plans
both paths: (path A) Fir reconnects, and the gate jobs run on Fir against the crop and single-end
reference views of the t400 read-start store; (path B) the foreman restores the EIC_REPRO BAMs of the
gate experiments from Nibi `/nearline` on a login node with `cp` or `tar -x` only (`/nearline` is not
mounted on compute nodes; this is the one allowed login-node data step, and it is logged), and the gate
jobs run on Nibi. `GATES.md` lists the tar files and bytes of path B. Gate strata: `crop36`, `crop50`,
`pe2se` from the unfiltered BAM, and `pe2se` from a filtered paired-end BAM (the EpiATLAS method of C8,
tested on the ENCODE experiments that have a real single-end reference, starting from their released
filtered BAM). If no reference supports the filtered method, or it fails, the 521 EpiATLAS `pe2se` views
are set aside with the reason in `GATES.md`, as a PI checkpoint item. The chunk then runs `bash cruxvault/results/t405/setup/collect_setup.sh`
once and fills `sif_sha256` in the 2 configs. If a setup job is still running, it writes the rows it has,
marks the rest `PENDING`, and says so in its slip.
Depends on: C3, C4
Serves: decision rows 6, 10; `DESIGN.md` section 4 (emulation gates); `PLAN.md` section 2 step 3.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_gates.py -q`
(the pass rule at and around its boundary; `compare_views` on synthetic h5 pairs; gate (b) on a small
synthetic bedGraph; `filtered_count` on recorded samstats text; `emulation_refs.tsv` has 83 + 49 + 2 = 134 rows).

### C12 Job scripts and cost collection   wave 2
Goal: Generalize the pilot's `submit.sh` and `collect.py` for both clusters.
Owns: `slurm/epi4d/job.sh`; `slurm/epi4d/submit.py`; `slurm/epi4d/push_kit.sh`; `tools/epi4d/collect.py`;
`tests/test_epi4d_submit_collect.py`.
Interfaces: `push_kit.sh <cluster>` sends `git archive <HEAD sha> tools/epi4d tools/onion_data tools/t112
configs/epi4d configs/epi4d_v1 slurm/epi4d` to `<code>/<sha>/` on the cluster
(`rsync -e 'ssh -o BatchMode=yes'` or `hpc push`); it refuses a dirty tree. `submit.py --config <json>
--ids <file> [--gates] [--dry-run]` prints or runs one `sbatch` per measurement and stage, with
`--dependency=afterok` from each count job to the prep jobs it needs (its own, its control's, and for a
control its users'), and appends the ids to the `jobs.tsv` given by `--ledger`. `--done <file>` lists the
measurement ids whose `work/<measurement_id>/meta.json` exists (one listing job per cluster writes it);
an edge to a listed measurement is left out, and its prep job is not submitted (foreman ruling 14). Job
sizes, from `PILOT.md` section 4 and foreman ruling 4: prep 4 CPUs, 16 GB, 12 h; a prep with `pe2se`
8 CPUs, 48 GB (the pilot's 32 GB job reached its limit); count 4 CPUs, 16 GB, 12 h (the scan peaked at
3.91 GB); count with `--gates` 4 CPUs, 64 GB, 36 h. One-time requeue on out-of-memory: when the prep
command dies of memory (exit 137 or an `oom_kill` event) and `SLURM_RESTART_COUNT` is 0, `job.sh` raises
its own request to 32 GB (48 GB to 64 GB for a `pe2se` prep) and requeues itself with `scontrol`, which
keeps the job id and the `afterok` edges. If the cluster refuses that, `submit.py retry-oom --ledger
<jobs.tsv> --sacct <file>` resubmits each OUT_OF_MEMORY prep once at the higher size, with its count jobs.
`job.sh digest` writes the digest file of rule 11 for a list of measurements. Solar flags come from `sbatch_flags`; Nibi jobs pass `--gres=none` only if the cluster
needs it (read `slurm-hpc`). No value with a comma goes inside `--export`. `collect.py --config <json> --out
<dir>` runs as a job on the cluster (on Solar on cs-venus-03) and is the pilot's `collect.py` with these
outputs per measurement and per cluster, each row also split by view: job-h split into
gate steps and production steps, peak memory, download rate, and output bytes
(`cost_by_measurement.tsv`, `cost_summary.tsv`).
Depends on: C3
Serves: `PLAN.md` section 3 (what the canary measures); handoff section 6 traps (cost estimates, MACS2
gate memory, sbatch).
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_submit_collect.py -q && bash -n slurm/epi4d/job.sh && bash -n slurm/epi4d/push_kit.sh`
(`--dry-run` on the fixture catalogue gives the expected sbatch lines, dependencies and memory, no edge and no prep job for a `--done` id, and one retry per job in `retry-oom`; `collect`
on recorded `steps_*.tsv` and sacct text separates gate job-h from production job-h).

### C13 Canary definition, cluster assignment and cost estimate   wave 4
Goal: Pick the canary measurements, assign them to Nibi and Solar, and write the canary cost estimate.
Owns: `tools/epi4d/canary.py`; `configs/epi4d_v1/canary.tsv`; `configs/epi4d_v1/assignment.tsv`;
`configs/epi4d_v1/MANIFEST.sha256`; `cruxvault/results/t405/canary/CANARY_PLAN.md`;
`cruxvault/results/t405/canary/strata.tsv`; `tests/test_epi4d_canary.py`.
Interfaces: `python -m epi4d canary --dir configs/epi4d_v1` and `canary-check`. Rules (`PLAN.md` section 3,
decision rows 10, 12, 14): a stratum is assay x source x pipeline version, and for EpiATLAS also x aligner x centre (decision row
8, foreman ruling 9); take 2 measurements per stratum
(1 when the stratum has 1); inside a stratum the order is Test A, Test B, validation, training, then
`ids.seed(measurement_id)`; add each chosen ChIP-seq measurement's control unit; the list has about 100
measurements (90 to 120); if the strata give more than 120, the chunk keeps 2 per assay x source and 1 per
further pipeline version, aligner or centre, and states it. The canary must hold at least 2 measurements with each view
(`pe2se` with each `pe2se_source`, `nodedup`, `mapq0`, `ctlmix25`) and at least 2 EpiATLAS measurements
per EpiATLAS assay. Filtered-count check (decision A8, foreman ruling 11): for every ENCODE ChIP-seq or
ATAC-seq pipeline version that is absent from the pilot's 7 exact versions, the canary holds 2
measurements that have both BAMs, marked `filtered_count_check` = 1; `CANARY_PLAN.md` states the rule
that a version whose replicates are all exact moves to `released_filtered` by a logged `build_spec.tsv`
change before the wave.
Assignment: Solar gets at most 20% of the canary and at most 1 TB of input bytes (Solar has 6.5 TB in
all); Nibi gets the rest; `assignment.tsv` covers the canary only, and a
note says how Fir's share is added later by appending rows. `MANIFEST.sha256` is `shasum -a 256` of every
`*.tsv` in `configs/epi4d_v1/`. `CANARY_PLAN.md` gives, with gate cost and production cost on separate
lines: (1) production, computed from the canary's own view mix (foreman ruling 5):
`expected_production_job_h` per measurement = 0.73 (download, tagAlign, view scans) + 0.653 for an
`our_filter` or `noseq_filter` base pass + 0.84 for `pe2se` + 0.806 for `nodedup` + 0.987 for `mapq0` +
0.075 per non-base view for its halves; all unit costs from `PILOT.md` section 4 and the halves figure
above. (2) the same formula summed over the 5,421 rows of `build_spec.tsv`, which replaces the 8,080 to
8,450 job-h figure as the wave estimate. (3) reproduction gates = n x 3.89 job-h. (4) emulation gates at
most 150 job-h, pending Fir or the restore, outside the 2-day canary clock. (5) input bytes per cluster
and the expected wall time. (6) the checkpoint rule: every gate passes or its stratum is set aside with a
reason, and the measured production job-h of the canary is within 1.5x of line (1), like with like.
(7) the exact commands that launch the canary (`push_kit.sh`, `submit.py`).
Depends on: C6, C7, C11, C12
Serves: `PLAN.md` section 3; decision rows 8, 10, 11, 12, 14, A8.
Test: `PYTHONPATH=$PWD/src /Users/mforooz/miniforge3/envs/candii/bin/python -m pytest tests/test_epi4d_canary.py -q`

### C14 Parity smoke on Solar and Nibi, submission   wave 3
Goal: Submit a small end-to-end run of `epi4d build` and `epi4d verify` that checks the new code against
the pilot's outputs.
Owns: `cruxvault/results/t405/smoke/SMOKE.md`; `cruxvault/results/t405/smoke/smoke_ids.tsv`;
`cruxvault/results/t405/smoke/compare.py`; `cruxvault/results/t405/smoke/jobs.tsv`.
Interfaces: Uses `push_kit.sh` and `submit.py` of C12 with the real catalogue. Measurements, all from the
pilot's pick list (`cruxvault/results/t399/pilot/picks.tsv`) and present in `build_spec.tsv` (if a pick is
not in the capped set, take the pilot pick of the same class that is):
Solar: (1) one single-end ChIP-seq experiment with its control, built through `released_filtered`;
(2) one paired-end ChIP-seq experiment with its control (`pe2se` included); (3) one DNase-seq experiment
(`our_filter`); (4) the paired-end EpiATLAS experiment `IHECRE00001002.H3K4me3` with its Input
(`pe2se` from the filtered BAM). Nibi: (5) one ATAC-seq experiment; (6) the experiment of (1) again, with
its control. That is 6 measurements and 4 control builds, 10 units.
`compare.py` writes `result.tsv` (`check, measurement_id, cluster, value, expected, status`), with checks:
`base_starts_equal_pilot` and `base_extended_equal_pilot` (every bin of the new base h5 equals the pilot's
`out/<experiment>/views/base.h5`; this also tests decision A8 at the read level), `fraglen_equal_pilot`,
`verify_exit_0`, `halves_sum_every_view`, `nibi_equals_solar` (the content sha256 of every view h5 of
measurement (6) equals that of (1); whether the file sha256 values also agree is a note in `SMOKE.md`),
`oom_requeue` (one prep job submitted with 1 GB on purpose reruns once at the higher size), and
`rebuild_skips` (a second `build` writes nothing). Comparisons that stay on one cluster run in that
cluster's compare job (Solar: the pilot parity, on cs-venus-03). Each cluster's compare job also writes
`digests_<cluster>.tsv` (rule 11, including the pilot base h5 on Solar); `compare.py --digests` on the
laptop reads only the 2 digest files for `nibi_equals_solar` and for the pilot parity of measurement (6). Submit the prep and count jobs with dependencies,
then one compare job per cluster after them; record every id; return. Expected cost, controls
counted (foreman ruling 5): 10 units x 1.56 job-h = about 15 job-h production, no gate cost. The pilot folder is read-only.
Depends on: C6, C8, C9, C10, C11, C12
Serves: `PLAN.md` section 3 (store checks before the canary); `DESIGN.md` section 3 (same bytes on any
cluster); decision A8.
Test: `/Users/mforooz/miniforge3/envs/candii/bin/python -m py_compile cruxvault/results/t405/smoke/compare.py && awk -F'\t' 'NR>1' cruxvault/results/t405/smoke/smoke_ids.tsv | wc -l && awk -F'\t' 'NR>1' cruxvault/results/t405/smoke/jobs.tsv | wc -l`
(expected: `6` smoke rows and at least 22 job rows: 10 prep, 10 count, 2 compare).

### C15 Readiness close-out   wave 5
Goal: Collect the smoke and diagnosis results, write the EpiATLAS verdict, and put the results folder
under the runall contract.
Owns: `cruxvault/results/t405/runall.sh`; `cruxvault/results/t405/MANIFEST.tsv`;
`cruxvault/results/t405/READINESS.md`; `cruxvault/results/t405/smoke/result.tsv`;
`cruxvault/results/t405/epiatlas_diag/DIAG.md`; `cruxvault/results/t405/epiatlas_diag/arms.tsv`;
`cruxvault/results/t405/README.md`.
Interfaces: One status check per cluster (`sacct -X -j <ids>` on the ids of C5 and C14), then one pull of
the small result and digest files (on Solar the files are first gathered by one `srun` job on
cs-venus-03). `smoke/result.tsv` is the 2 cluster result files plus the rows of `compare.py --digests`. `DIAG.md` applies the verdict rule that `epiatlas_diag/PLAN.md` fixed, and has
exactly one line `verdict: keep` or `verdict: drop`. `runall.sh` follows AGENTS.md section 4.11 and
`cruxvault/results/t399/runall.sh`: each tracked output is rebuilt by its recorded command or marked
EXTERNAL (network) or CLUSTER with the command; the last step re-hashes `MANIFEST.tsv`. No tracked file is
over 1 MB. `READINESS.md` has one table: each acceptance criterion of this plan, its command, the result.
If a job is still running, the chunk writes what it has, lists the pending job ids, and returns "partial".
Depends on: C5, C13, C14
Serves: decision row 19; AGENTS.md section 4.11; handoff section 8 items 2 and 5.
Test: `bash cruxvault/results/t405/runall.sh && grep -c '^verdict: \(keep\|drop\)$' cruxvault/results/t405/epiatlas_diag/DIAG.md && awk -F'\t' 'NR>1 && $NF!="pass"' cruxvault/results/t405/smoke/result.tsv | wc -l`
(expected: exit 0 with no `MISMATCH`, then `1`, then `0`).

## Cost of this plan (cluster work only)

| item | gate job-h | production job-h | where |
|---|---|---|---|
| setup jobs (C4) | 0 | under 5 | Nibi, Solar |
| EpiATLAS diagnosis (C5) | at most 20 | 0 | Solar |
| parity smoke (C14) | 0 | about 15 (10 units x 1.56, controls counted) | Solar, Nibi |
| **this plan** | **at most 20** | **about 20** | |
| the canary, not submitted here (n = 100) | 389 (100 x 3.89); emulation gates at most 150, pending Fir or the restore | computed by C13 from the canary's own view mix; the pilot's capped-set average would give 149 to 156 before halves on every view | Nibi about 80%, Solar about 20% |

Stop rules for the foreman: (1) a Nibi compute node without internet (C4); (2) a total download above
60 TB (C6); (3) a smoke check that fails `base_starts_equal_pilot` on the `released_filtered` path, which
sends decision A8 back to "our filter everywhere" and adds one filter pass (0.653 job-h) per ENCODE
measurement; (4) an EpiATLAS verdict of `drop` (decision row 19, 1,525 measurements).

## Decisions needed

- None blocks wave 1.
- PI checkpoint item, from foreman ruling 1: halves on every view pass the 0.1 job-h per view test (at
  most 0.075 job-h per view), so no view is cut. The sum is an estimated 0.3 to 0.4 job-h per measurement
  above the pilot's 1.49 to 1.56, and about twice the store bytes (the plan had about 5 TB). The canary
  measures both; the PI sees them at the canary checkpoint.
- PI checkpoint item, from foreman ruling 10: the 521 EpiATLAS paired-end `pe2se` views use read 1 of the
  filtered pairs and wait for their own emulation gate stratum; if it fails or has no reference, they are
  set aside.
- Emulation gates are pending Fir or a Nibi nearline restore (foreman ruling 8). They do not block the
  canary build. Path B needs the foreman's logged login-node copy from `/nearline`. All open choices in this plan are implementation choices; the planner or the chunks
  make them and the foreman logs them.
- PI review, not a fork: `PLAN.md` section 2 step 2 says the group table and the split balance are reported
  to the PI. The foreman shows `cruxvault/results/t405/split/SPLIT.md` before the canary is submitted. The
  split fractions are the agent's choice by `SPEC.md` section 6.
- PI action, not a fork: Fir still refuses new sessions (`hpc down fir; hpc up fir`). The plan does not
  need Fir.
- PI action at the canary, not in this plan: the Solar-to-Nibi transfer check needs one Duo push for the
  SSH master inside a cs-venus-03 job (decision row 20).
- Becomes a PI fork only if it happens: stop rules 1 to 4 above.

### C17 Control dependencies and the Solar submit path   wave 3b
Goal: Fix the four parity-smoke defects so every ChIP count sees its control prep and Solar jobs submit.
Owns: `slurm/epi4d/submit.py`; `slurm/epi4d/job.sh`; `tools/epi4d/store.py`; `tests/test_epi4d_submit.py`;
`tests/test_epi4d_store.py` (add tests only).
Interfaces: decision A42. (1) submit.py adds an afterok edge from the prep job of every ChIP measurement to
the count job of its control, and from the control prep to each user's count. (2) A control unit outside the
scope gets a prep-only job (no store output of its own). (3) On Solar (config `submit_wrap: true` or
cluster == solar) sbatch gets `--wrap 'bash <kit>/slurm/epi4d/job.sh ...'` with `-w cs-venus-03`, because
the submit host cannot read node-local /localscratch. (4) `store.ext_for` reads the prep meta.json of every
user of a control and fails loudly when one is missing. The t400 control fragment-length rule stays.
Test: `pytest tests/test_epi4d_*.py -q` green; `golden.py` not applicable (no model code).
Depends on: C12, C10, C14 (findings).

### C18 noseq read repair and crop applicability   wave 3b
Goal: Make EpiATLAS reads carry their true extent, build crops only where they mean something, and rerun the EpiATLAS gate (a).
Owns: `tools/epi4d/reads.py`; `tools/epi4d/emulate.py`; `tools/epi4d/registry.py`; `tools/epi4d/inputs.py`;
`configs/epi4d_v1/build_spec.tsv`; `configs/epi4d_v1/views.tsv`; `tests/test_epi4d_reads.py`; `tests/test_epi4d_registry.py`;
`tests/test_epi4d_inputs.py`; `cruxvault/results/t405/epiatlas_diag/` (new arm `noseq_repair` and its verdict).
Interfaces: decisions A43, A44. Test: pytest green; the new diag arm on both pilot EpiATLAS experiments.
Depends on: C5, C6, C8.

## Log


- 2026-12-04T11:50Z wave 0 (C0) merged by foreman inline (merge + 2 conflict files): a3acc1b3; test 32 passed. Wave 1 worktrees C1-C5 cut from a3acc1b3.
- 2026-12-04T11:51Z wave 1 spawned: C1-C5, 5 opus builders, background; common brief in session scratchpad brief_common.md.
- 2026-12-04T11:54Z C1 slip done (9 passed, 5,420 reproduced); SEND BACK retry 1: deterministic component tie-break (A22).
- 2026-12-04T11:56Z AMENDMENT: counts 5,420/12,140/2,828 -> 5,421/12,141/2,829 throughout (A22); C1 retry slip done, 10 passed; code diff ~430 lines -> reviewer.
- 2026-12-04T11:56Z C2? pending. C3 slip done (57 passed); reviewer spawned (C1 vocabulary compatibility included).
- 2026-12-04T11:57Z C5 ACCEPT (verdict rule checked; foreman read PLAN.md and job flags), merged. C1 review: accept with 3 small fixes -> send back retry 2.
- 2026-12-04T11:58Z C3 review: accept with 4 fixes -> send back retry 1 (A25 nested depth, A26).
- 2026-12-04T11:58Z C4 partial (jobs pending), ACCEPT and merged (A27). Wave 1 left: C1 retry 2, C2, C3 retry 1.
- 2026-12-04T11:58Z C1 retry 2 done (14 passed, counts unchanged): ACCEPT, merged.
- 2026-12-04T11:59Z C3 retry 1 done (64 passed): ACCEPT, merged; combined C1+C3 tests and catalogue-check on the branch run by foreman.
- 2026-12-04T12:00Z C2 slip done (106 groups); retry 1: retarget to merged measurements.tsv (5,421), ontology to Nibi. Wave 2 worktrees C6,C8-C12 cut from faf49b27.
- 2026-12-04T12:00Z wave 2 spawned: C6 C8 C9 C10 C11 C12 (6 opus, background), base faf49b27.
- 2026-12-04T12:01Z C2 retry 1 done (groups unchanged, 5,421): ACCEPT without code review (A30), merged; combined tests run by foreman.
- 2026-12-04T12:02Z C2 retry 2 (groups.tsv sorted; catalogue-check clean): merged.
- 2026-12-04T12:03Z C9 done (11 passed): ACCEPT, merged (diff read by stat only; module self-contained, test covers rule).
- 2026-12-04T12:06Z C10 done (15 passed); retry 1: deterministic control fallback fraglen (A32). C8 told the meta.json keys C10 reads.
- 2026-12-04T12:09Z C10 review: accept with 5 fixes -> retry 2 (ctl_fraglen override dropped per A32).
- 2026-12-04T12:10Z C8 done (45 passed); reviewer spawned (interfaces with C9 emulate and C10 store).
- 2026-12-04T12:10Z C12 done (14 passed); retry 1: drop self-requeue helper (scheduler polling), A34. C3 dispatcher test conflicts with C12 collect module: foreman fixes inline after merge (<20 lines).
- 2026-12-04T12:11Z C10 retry 2 (20 passed): ACCEPT, merged. Note for C15/canary readiness: no PENDING sif_sha256 or runtime in any config before a build job.
- 2026-12-04T12:11Z C12 retry 1 (14 passed): ACCEPT, merged. Foreman inline fix (<20 lines): C3 dispatcher test uses a fake verb. All epi4d tests pass.
- 2026-12-04T12:13Z C8 review: SEND BACK (xcor outputs break Shell on every ChIP; seeds; mixed SE/PE; pe2se partial; tests) -> retry 1, A36.
- 2026-12-04T12:18Z C8 retry 1 (51 passed; Shell end-to-end test caught and fixed a half-name collision): ACCEPT, merged.
- 2026-12-04T12:19Z C11 partial (25 passed; Nibi setup values PENDING until env jobs end): ACCEPT, merged. Inline fix: collect_setup.sh srun -n 1. A37 (emulation refs), A38 (filtered-count for unverified versions: build.py condition to fix in a later chunk).
- 2026-12-04T12:19Z Added to plan: chunk C16 (wave 3) build.py filtered_count for our_filter bases using inputs.tsv encode_filtered_reads (A38); C6 told to add that column.
- 2026-12-04T12:20Z C6 done (19 passed; 5,392 in build spec; 30.13 TB). Waiting for its notification re encode_filtered_reads (A38) before merge.
- 2026-12-04T12:21Z C6 (A38 column added; 21 passed): ACCEPT, merged. Wave 2 complete. Wave 3: C7, C14, C16.
- 2026-12-04T12:21Z wave 3 spawned: C7 split, C14 smoke (submits Solar; Nibi when config not PENDING), C16 filtered-count gate (build.py, gates.filtered_count). Note: smoke runs build.py at 10138be1, before C16.
- 2026-12-04T12:24Z C16 (54 passed): ACCEPT, merged (A41).
- 2026-12-04T15:10Z PI rows 21-23 logged (donor merge, diverse 10% Test A, Fir references). C7 sent back (retry 1) for the new rules. C17 spawned for the C14 defects (A42).
- 2026-12-04T15:40Z Solar smoke: 497337/497338 failed (crop50 of 36 bp reads empty), 497339 failed (noseq 1 bp reads, crops empty), 497340 OOM (expected probe). EpiATLAS diag arms done: fraglen_ihec r 0.976/0.985, others no gain. Root cause A43. C18 spawned.
- 2026-12-04T16:20Z C17 ACCEPT (253 passed), merged. Deviation: edited test_epi4d_submit_collect.py assertions (old behavior); ctlprep entry in submit.py. Open: batches must hold whole control families. C7 retry 1 returned: donor union makes one unit of 4,637 of 5,392 measurements; Test A only from 44 small units (mostly cancer lines). Strategic: PI fork.
- 2026-12-04T17:00Z C18 ACCEPT (277 passed after merge with C17), merged; A46. Deviation: fixtures regenerated. Gate arm 498516/498517 running on Solar. PI row 24: track-level donor set-aside; C7 retry 2 sent.
- 2026-12-04T18:10Z C7 retry 2 ACCEPT, merged (A47). SPLIT.md and the two-matrix schematic shown to the PI.
