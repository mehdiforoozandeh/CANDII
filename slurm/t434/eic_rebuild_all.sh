#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=t434_eic_rebuild_all
#SBATCH --output=/scratch/mforooz/t434_rebuild/logs/%x_%j.out
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=12
#SBATCH --mem=48000M
#SBATCH --gres=none
#
# One job, no hand steps: the whole EIC table chain, from the verified measurement directories
# to the tables, the genome-wide average file and the VALIDATION evaluation set.
#
#   rsync -a -e 'ssh -o BatchMode=yes' slurm/t434/eic_rebuild_all.sh slurm/t434/eic_rebuild/ \
#         fir:/scratch/mforooz/t434_rebuild/
#   hpc run fir 'cd /scratch/mforooz/t434_rebuild && sbatch eic_rebuild_all.sh'
#
# The helper scripts it calls live in slurm/t434/eic_rebuild/ and are expected beside it in $R.
#
# Every stage is skip-if-exists, so a rerun after a failure resumes where it stopped, and a
# rerun after new experiments are built only redoes the stages that depend on them. Delete the
# output of a stage to force it.
#
# THE VERSION LABEL IS COMPUTED FROM THE DATA, NOT TYPED. The tables are named
# eic_v1_5_acc<N>of34, where N is the number of accessibility (digestion assay) TRAINING
# experiments that have a primary view. Anyone who picks the directory up sees at once whether
# the dataset is complete. At N = 34 it is.
#
# NOTHING BLIND IS READ OR WRITTEN. The evaluation set is built without --include-blind and is
# never named evalset_blind. The blind tables, the blind evaluation set and the freeze file are
# frozen and this script does not touch them.
#
# WHAT RERUNS WHEN ONE EXPERIMENT IS ADDED OR REPLACED: every stage below, because the tables
# are rebuilt whole. Only stage 4 is per-measurement, and it skips any measurement that already
# has extension counts, so the added experiment is the only one recounted. Measured cost of a
# full pass on 2,760 rows is in cruxvault/results/t434/dnase_recovery/.
set -uo pipefail
KIT=${KIT:-/project/def-maxwl/mforooz/onion_kit/T434LHPO}
R=${R:-/scratch/mforooz/t434_rebuild}
O=${O:-/project/def-maxwl/mforooz/ONION}
MEAS=${MEAS:-/scratch/mforooz/onion/measurements}
EXT=${EXT:-/scratch/mforooz/onion/measurements_ext}
EXTNEW=${EXTNEW:-/scratch/mforooz/onion/measurements_ext_audit}
AUDITDIR=${AUDITDIR:-$KIT/cruxvault/results/t434/eic_audit}
ALLOWED=${ALLOWED:-$KIT/cruxvault/results/t434/eic_complete/ALLOWED_CHANGES.tsv}
WORK=${WORK:-/scratch/mforooz/t400/work/onion/work}
XCOR=${XCOR:-/scratch/mforooz/t400/work}
AUX=${AUX:-/scratch/mforooz/onion/aux}
HEAD=${HEAD:-$O/tables/eic_v1_3_2}
HEADAVG=${HEADAVG:-$AUX/eic_v1_3_2_average.h5}
E3=${E3:-/scratch/mforooz/t434_rebuild/encode3_d265}  # D260 tables; C25M22 keeps the head (D265)
E3STORE=${E3STORE:-/scratch/mforooz/onion/measurements_ext_e3}
echo "=== t434 EIC rebuild, job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
mkdir -p "$R/logs" "$R/tables" "$R/eval" "$R/aux"

set +u; module load python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/venv" >/dev/null &&
  source "$SLURM_TMPDIR/venv/bin/activate" &&
  pip install -q --no-index --upgrade pip &&
  pip install -q --no-index -r "$KIT/requirements-fir.txt" &&
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt" ||
  { echo "venv setup failed"; exit 3; }
cd "$KIT"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
source "$KIT/slurm/_kit_pin.sh" || true
step(){ echo; echo "=== STAGE $1  $(date -u +%H:%M:%S)"; }

step "0 build_tables: the tables, from the verified measurement directories"
[ -d $R/tables/eic_v1_4 ] || python tools/onion_data/build_tables.py build \
  --build-list $R/eic/build_list.tsv --priorities 1,2,3 --measurements $MEAS --work $WORK \
  --testbed-rows $R/eic/testbed_rows.tsv --withheld $O/tables/eic_v1/withheld.tsv \
  --ledger $R/eic/accession_ledger.tsv --recount-chrom none --workers 12 \
  --work-snapshot $R/work_snapshot_2026-11-17.json.gz --out $R/tables/eic_v1_4 || exit 1

step "1 fill_covariates: laboratory, antibody, donor, and one platform vocabulary"
[ -f $R/tables/side_v1_4.tsv ] || python tools/onion_data/fill_covariates.py join \
  --tables $R/tables/eic_v1_4 --catalog $R/catalog/encode --out $R/tables/side_v1_4.tsv || exit 1
[ -d $R/tables/eic_v1_4f ] || python tools/onion_data/fill_covariates.py apply \
  --base $R/tables/eic_v1_4 --side $R/tables/side_v1_4.tsv --out $R/tables/eic_v1_4f || exit 1

step "2 drop any row whose pseudoreplicate read halves are on no cluster"
python3 $R/drop_list.py $R/tables/eic_v1_4f/measurements.tsv $MEAS $EXT > $R/drop_arms.txt || exit 1
: > $R/none.txt
[ -d $R/tables/eic_v1_4fd ] || python tools/onion_data/patch_tables.py \
  --base $R/tables/eic_v1_4f --measurements $MEAS --work $WORK \
  --ids $R/none.txt --drop $R/drop_arms.txt --out $R/tables/eic_v1_4fd \
  --note "Rows whose pseudoreplicate read halves are on no cluster and in no archive are dropped: no extension counts can be made for them. Their base views are kept. See drop_arms.txt." || exit 1

step "3a merge the published native fragment lengths into the side table"
# The processing audit of 2026-12-20 found the native histone layer took an assay median
# instead of a published fragment length. The published values reach the rule through the
# --side-table option the tool already has; they win on a key collision, which is the only
# merge rule the audit states.
[ -f $R/tables/side_merged.tsv ] || python3 $R/side_merge.py $O/e2/eic_v1_fraglen.tsv \
  $AUDITDIR/native_published_fraglen.tsv $R/tables/side_merged.tsv || exit 1

step "3b fragment lengths: regenerate, then apply the audit rule"
[ -f $R/tables/ext_v1_5_regen.tsv ] || python tools/onion_data/extended_counts.py fraglen \
  --tables $R/tables/eic_v1_4fd --xcor-root $XCOR \
  --side-table $R/tables/side_merged.tsv --out $R/tables/ext_v1_5_regen.tsv || exit 1
python3 $R/frag_merge2.py $O/tables/eic_v1_3_2/ext.tsv $R/tables/ext_v1_5_regen.tsv \
  $R/tables/eic_v1_4fd/measurements.tsv $AUDITDIR/affected_measurements.tsv \
  $R/tables/ext_v1_5.tsv $R/tables/ext_changes.tsv || exit 1
python3 $R/ratio_report.py $O/tables/eic_v1_3_2/ext.tsv $R/tables/ext_v1_5.tsv \
  $AUDITDIR/affected_measurements.tsv || exit 1

step "3c the ENCODE3 fragment length for the rows PI ruling D260 re-extended"
[ -f $R/tables/ext_v1_5e3.tsv ] || python3 $R/e3_apply.py merge $R/tables/ext_v1_5.tsv \
  $E3/ext_encode3.tsv $E3/recount.txt $R/tables/ext_v1_5e3.tsv || exit 1

step "4 extension counts: new measurements, plus every row the audit invalidated"
python3 $R/need_ext.py $R/tables/eic_v1_4fd/measurements.tsv $EXT > $R/need_ext.txt || exit 1
python3 $R/audit_recount_list.py $AUDITDIR/affected_measurements.tsv \
  $R/tables/eic_v1_4fd/measurements.tsv >> $R/need_ext.txt || exit 1
sort -u -o $R/need_ext.txt $R/need_ext.txt
# The corrected store reuses the frozen one by symlink, so the head's files are never written
# over and nothing is copied. Measurements on the recount list are left empty on purpose.
python3 $R/link_store.py $R/tables/eic_v1_4fd/measurements.tsv $EXT $EXTNEW \
  $R/need_ext.txt || exit 1
# D260 rows point at their ENCODE3 directories when those still match the measurement; any
# that do not are recounted here with the merged table.
python3 $R/e3_apply.py link $R/tables/ext_v1_5e3.tsv $E3/recount.txt $E3STORE $MEAS $EXTNEW \
  $R/need_ext.txt || exit 1
echo "measurements to recount: $(wc -l < $R/need_ext.txt)"
xargs -a $R/need_ext.txt -P 4 -I{} python tools/onion_data/extended_counts.py run \
  --measurement {} --measurements $MEAS --ext-table $R/tables/ext_v1_5e3.tsv \
  --work-root $XCOR --out $EXTNEW || { echo "RECOUNT FAILED"; exit 1; }

step "5 point the tables at the extension store"
[ -d $R/tables/eic_v1_5 ] || python tools/onion_data/extended_counts.py tables \
  --tables $R/tables/eic_v1_4fd --store $EXTNEW --ext-table $R/tables/ext_v1_5e3.tsv \
  --out $R/tables/eic_v1_5 || exit 1

step "5b keep the head's own line for any row this rebuild was not asked to change"
# A whole rebuild reverts measurements an earlier correction rebuilt into their own stores.
# The superset check is what caught it; this stage makes the property exact.
[ -d $R/tables/eic_v1_5r ] || python3 $R/restore_head_rows.py $HEAD $R/tables/eic_v1_5 \
  $R/tables/eic_v1_5r $AUDITDIR/affected_measurements.tsv \
  $ALLOWED || exit 1

step "6 drop the control experiments no experiment cites, and name the version from the data"
NAME=$(python3 $R/version_label.py $R/tables/eic_v1_5r ${VPREFIX:-eic_v1_5}) || exit 1
echo "version label computed from the data: $NAME"
NEW=$R/tables/$NAME
[ -d $NEW ] || python -m tools.t406.filter_controls build --base $R/tables/eic_v1_5r \
  --out $NEW --dropped-tsv $R/tables/dropped_controls.tsv || exit 1
python -m tools.t406.filter_controls verify --base $R/tables/eic_v1_5r --out $NEW || exit 1
python3 $R/row_provenance.py $NEW > $NEW/row_provenance.tsv || exit 1
# every ext.tsv row must name the shift and extsize its counts.h5 was counted at (h5 attributes)
python3 $R/e3_apply.py verify $NEW || { echo "EXT CHECK FAILED"; exit 1; }

step "7 check_dataset, against the current production head"
[ -e $R/genome ] || ln -s $O/genome $R/genome
python tools/onion_data/check_dataset.py --tables $NEW --superset-of $HEAD \
  --ledger $R/eic/accession_ledger.tsv --genome-dir $O/genome --workers 12
echo "check_dataset exit=$?"

step "8 gate: this configuration must reproduce the head's own average bit for bit"
printf '{"genome_dir": "%s/genome"}\n' "$O" > $R/aux/cfg_train.json
[ -f $R/aux/gate_head_average.h5 ] || python tools/t406/final_average.py build \
  --kit $KIT --tables $HEAD --config $R/aux/cfg_train.json \
  --out $R/aux/gate_head_average.h5 || exit 1
python tools/minicandi/rebuild_average.py compare $R/aux/gate_head_average.h5 $HEADAVG \
  || { echo "GATE FAILED: this configuration does not reproduce the head's average"; exit 1; }
echo "GATE PASSED"

step "9 the average file of the rebuilt tables"
[ -f $AUX/${NAME}_average.h5 ] || python tools/t406/final_average.py build \
  --kit $KIT --tables $NEW --config $R/aux/cfg_train.json \
  --out $AUX/${NAME}_average.h5 || exit 1

step "10 the VALIDATION evaluation set"
mkdir -p $R/eval/$NAME
[ -f $R/eval/$NAME/evalset.json ] || python tools/onion_eval/evalset.py build --tables $NEW \
  --strata $O/eval/strata/masks.h5 --n-regions 256 --n-fit-regions 16 --seed 0 \
  --out $R/eval/$NAME/evalset.json || exit 1
python tools/onion_eval/evalset.py check --evalset $R/eval/$NAME/evalset.json --tables $NEW || exit 1

step "11 what changed against the head"
python3 $R/report_delta.py $NEW $R/eval/$NAME/evalset.json $AUX/${NAME}_average.h5 || exit 1
echo "REBUILD_DONE $NAME $(date -u +%FT%TZ)"
