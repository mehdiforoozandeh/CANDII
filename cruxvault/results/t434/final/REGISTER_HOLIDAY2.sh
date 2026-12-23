#!/bin/bash
# THE COORDINATOR RUNS THIS UNDER THE PI'S DELEGATION, NO OTHER AGENT DOES. It registers the 11
# second-wave blind entries (7 data and context variants, 4 iterative variants; 2 blind boards each),
# opens their gates, writes the gate stamps to Fir, and names the run copies in the freeze file.
#   bash cruxvault/results/t434/final/REGISTER_HOLIDAY2.sh --dry-run     prints every action
#   bash cruxvault/results/t434/final/REGISTER_HOLIDAY2.sh               does them (safe to rerun)
# Entries (ENTRIES below: name, seeds). Each is recipe v2 unchanged (recipe_v2.json): the entry's
# train-plus-validation model, arithmetic mean of its seeds, the neighbour-cell ridge at model
# share 0.25, mean-matched. Runs that do not exist yet are named by their fixed future paths.
# Blind tables, evaluation set and freeze file are the new versions (BLIND_TABLES_CHECK.md).
set -euo pipefail
cd "$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"
DRY=0; [ "${1:-}" = --dry-run ] && DRY=1
P=/Users/mforooz/miniforge3/envs/candii/bin/python; export PYTHONPATH=$PWD/src:$PWD
R=cruxvault/results/t434/recipe/recipe_v2.json
# name:seeds:look prefix:source runs folder:note
G=/scratch/mforooz/t434/gz2/runs; I=/scratch/mforooz/t434/iter/runs
ENTRIES="longctx:0,1,2:hol:$G/longctx_trainval:- coreassay:0,1,2:hol:$G/coreassay_trainval:- blindtask:0,1,2:hol:$G/blindtask_trainval:- longctx_coarse:0,1,2:hol:$G/longctx_coarse_trainval:- avgdrop:0,1:hol:$G/avgdrop_trainval:- reqdrop:0,1:hol:$G/reqdrop_trainval:- longctx2048:0:hol:$G/longctx2048_trainval:- sc_k2:0,1:iter:$I/sc_trainval:K=2 scnu_k2:0,1:iter:$I/scnu_trainval:K=2 sc4x_k2:0,1:iter:$I/sc4x_trainval:K=2 base4x_k1:0:iter:$I/base4x_trainval:K=1"
HB=/scratch/mforooz/t434/holiday_blind            # Fir: everything the blind chain reads or writes
FREEZE=$HB/eval_v17/FREEZE.md; GATE=/scratch/mforooz/t434/gate
MEAS="position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp"
have() { awk -F'\t' -v k="$1" '$1==k{f=1} END{exit !f}' cruxvault/results/t434/prereg/LOOKS.tsv; }
run()  { echo "+ $*"; [ "$DRY" = 1 ] || "$@"; }
LOOKS=()
for e in $ENTRIES; do
  IFS=: read -r v seeds pre srcdir note <<< "$e"
  K=""; [ "$note" = - ] || K=" $note model passes at inference (MINICANDI_ITER),"
  ENTRY="miniCANDI recipe v2 on the train+val model of entry '$v' (Fir $srcdir, seeds $seeds;$K complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies $HB/runs/${v}_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355"
  RULE="One score of this entry, never rescored with changed settings; reported either way. Measures: $MEAS."
  l=${pre}_${v}_moesm2; LOOKS+=("$l")
  have "$l" || run $P -m tools.t434.prereg register --look "$l" --board "eic.challenge moesm2 (MOESM2, 2019 truth)" \
    --entry "$ENTRY; processing recorded (PIPELINE_2019 constants)" --recipe $R \
    --reference "our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)" \
    --rule "$RULE Better than the reference means a position above 11 of 26."
  l=${pre}_${v}_moesm4; LOOKS+=("$l")
  have "$l" || run $P -m tools.t434.prereg register --look "$l" --board "eic.challenge moesm4 (MOESM4, normalized truth)" \
    --entry "$ENTRY; processing corrected, raw track, no quantile normalization (moesm4_qn false)" --recipe $R \
    --reference "our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)" \
    --rule "$RULE Better than the reference means a position above 9 of 26."
done
run git push origin HEAD:exp/t434-final-recipe
for l in "${LOOKS[@]}"; do run $P -m tools.t434.prereg gate --look "$l"; done       # the first gate writes gate_open_utc
run git commit -q -m "t434 second-wave blind: gates open" -- cruxvault/results/t434/prereg/LOOKS.tsv || true
run git push origin HEAD:exp/t434-final-recipe
mkdir -p cruxvault/results/t434/final/stamps
for l in "${LOOKS[@]}"; do
  run $P -m tools.t434.core stamp --look "$l" --out "cruxvault/results/t434/final/stamps/$l.json"
done
run ssh -o BatchMode=yes fir "mkdir -p $GATE"
run rsync -a -e 'ssh -o BatchMode=yes' cruxvault/results/t434/final/stamps/ "fir:$GATE/"
# freeze file on Fir: one dated section that names every run copy (appended once)
TXT="
## Added $(date -u +%Y-%m-%d): t434 second-wave blind entries (recipe v2; looks ${LOOKS[*]})

One blind prediction pass per seed. Frozen runs (may read blind data from this eval set):"
for e in $ENTRIES; do IFS=: read -r v seeds pre srcdir note <<< "$e"; for s in ${seeds//,/ }; do TXT="$TXT
- $HB/runs/${v}_blindavg/seed$s"; done; done
if ssh -o BatchMode=yes fir "test -s $FREEZE && ! grep -q 'second-wave blind entries' $FREEZE"; then
  echo "+ append to fir:$FREEZE:$TXT"
  [ "$DRY" = 1 ] || printf '%s\n' "$TXT" | ssh -o BatchMode=yes fir "cat >> $FREEZE"
else echo "freeze: fir:$FREEZE is missing (transfer not finished: rerun) or already holds the section"; fi
echo "done. Next: tell the agent; it submits the 11 chains"
