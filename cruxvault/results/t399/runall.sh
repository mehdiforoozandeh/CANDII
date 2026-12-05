#!/bin/bash
# t399 results (Epi4D availability survey, scope recount, Solar Phase 0 pilot). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its outputs exist, so a rerun of
# the finished folder only checks MANIFEST.tsv. AVAILABILITY.md and PILOT.md are hand-written
# prose (not outputs). The code under scripts/, recount/ and pilot/ is input, not output.
#
# Where the inputs live (a deviation from AGENTS.md 4.11 rule 4, recorded here):
#   - The survey's raw metadata (dl/, 568 MB) and unit table (work/, 112 MB) were built in a
#     Claude session scratchpad on the laptop ($SURVEY below), not under /project/<task-id>.
#     inputs_manifest.tsv gives the size and sha256 of every dl/ file. /private/tmp is purged on
#     reboot; once it is gone, a rebuild needs a fresh download (EXTERNAL, network) and the
#     upstream portals will have moved on, so the tables will not match.
#   - The recount read a second, rebuilt units.tsv in another scratchpad ($UNITS). It differs
#     from $SURVEY/work/units.tsv from line 227 on.
#   - The pilot ran on Solar (cs-venus-03, /localscratch/mfa76/epi4d_pilot). Its evidence was
#     pulled by hand. This script never calls Solar; a missing pilot file stops with the command.
#
# Steps:
#   1. survey     the 16 summary TSVs missing -> LOCAL if $SURVEY exists: summarize.py and
#                 reconcile_t157.py on a temporary copy of $SURVEY/work (they write into work/)
#                 else EXTERNAL (network): encode_fetch.py, ena_fetch.py bulk, chipatlas_filter.py,
#                 epiatlas_dirs.py, build_units.py, encode_archived.py, then this step.
#   2. inputs     inputs_manifest.tsv missing -> LOCAL if $SURVEY exists: manifest.py on $SURVEY/dl
#   3. checks     epiatlas_bam_check.json, spot_check_chipatlas_vs_encode.tsv -> EXTERNAL (network:
#                 epiatlas_bam_check.py, spot_check.py query live portals); stop if missing
#   4. recount    recount/recount.log missing -> LOCAL if $UNITS exists: recount.py (its scope
#                 TSVs go to a temporary folder; only the log is kept)
#   5. pilot      pilot/{picks,files,encode_filtered_counts}.tsv -> EXTERNAL (network, ENCODE REST):
#                 resolve_picks.py, encode_filtered_counts.py; pilot/jobids.txt is the job ledger
#                 written at submission; pilot/closeout/* -> CLUSTER (Solar cs-venus-03):
#                 collect.py, samstats dumps; filtered_counts_vs_encode.tsv and cost_summary.txt
#                 were computed by hand from those files (no recorded command). Stop if missing.
#   6. manifest   MANIFEST.tsv missing -> hash every output
#   7. check      always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY=/Users/mforooz/miniforge3/envs/candii/bin/python
SP=/private/tmp/claude-501/-Users-mforooz-Desktop-research-libbrechteam-sfu-CANDII
SURVEY=$SP/2152d5f9-5bf6-40b8-8755-7ceb65f6c062/scratchpad/availability   # dl/ + work/
UNITS=$SP/1d1d966a-da53-41f7-b888-7697186a53ae/scratchpad/units            # work/ + dl/encode_bam_sizes.json

SURVEY_OUTS=(alphagenome_outside_epiatlas_by_centre.tsv alphagenome_outside_estimate.tsv
  celltype_coverage_dedup.tsv celltype_coverage_k.tsv chipatlas_suspected_reuploads.tsv
  cross_assay_link_conflicts.tsv dedup_summary.tsv layout_readlength_by_assay.tsv
  layout_readlength_by_group.tsv per_assay_celltypes.tsv per_assay_experiments.tsv
  per_group_celltypes.tsv per_group_experiments.tsv replicate_ladder_by_assay.tsv
  replicate_ladder_by_group.tsv t157_reconciliation.tsv)
NET_OUTS=(epiatlas_bam_check.json spot_check_chipatlas_vs_encode.tsv
  pilot/picks.tsv pilot/files.tsv pilot/encode_filtered_counts.tsv)
PILOT_OUTS=(pilot/jobids.txt pilot/closeout/collect/disk.tsv pilot/closeout/collect/experiments.tsv
  pilot/closeout/collect/gate_a.tsv pilot/closeout/collect/jobs.tsv
  pilot/closeout/collect/replicates.tsv pilot/closeout/collect/steps.tsv
  pilot/closeout/collect/views.tsv pilot/closeout/samstats_base.tsv
  pilot/closeout/pe2se_samstats.txt pilot/closeout/filtered_counts_vs_encode.tsv
  pilot/closeout/cost_summary.txt pilot/closeout/verify_gate.sorted.tsv)
ALL_OUTS=("${SURVEY_OUTS[@]}" inputs_manifest.tsv recount/recount.log "${NET_OUTS[@]}" "${PILOT_OUTS[@]}")

sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
        else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
any_missing() { local f; for f in "$@"; do [ -e "$f" ] || return 0; done; return 1; }

if any_missing "${SURVEY_OUTS[@]}"; then
  [ -s "$SURVEY/work/units.tsv" ] || { echo "1 survey: $SURVEY is gone; EXTERNAL rebuild needed (see header)"; exit 1; }
  TMP=$(mktemp -d); cp -R "$SURVEY/work" "$TMP/work"; ln -s "$SURVEY/dl" "$TMP/dl"
  "$PY" -I scripts/summarize.py "$TMP" . > /dev/null
  "$PY" -I scripts/reconcile_t157.py "$TMP" . > /dev/null
  rm -rf "$TMP"; echo "1 survey: wrote ${#SURVEY_OUTS[@]} tables"
else echo "1 survey: present"; fi

if [ ! -e inputs_manifest.tsv ]; then
  [ -d "$SURVEY/dl" ] || { echo "2 inputs: $SURVEY/dl is gone; EXTERNAL rebuild needed"; exit 1; }
  "$PY" -I scripts/manifest.py "$SURVEY/dl" inputs_manifest.tsv; echo "2 inputs: wrote inputs_manifest.tsv"
else echo "2 inputs: present"; fi

for f in "${NET_OUTS[@]}"; do
  [ -e "$f" ] || { echo "3/5 $f missing: EXTERNAL (network); rerun its script by hand (see header)"; exit 1; }
done
echo "3 checks + 5 pilot metadata: present"

if [ ! -e recount/recount.log ]; then
  [ -s "$UNITS/work/units.tsv" ] || { echo "4 recount: $UNITS is gone; cannot rerun"; exit 1; }
  TMP=$(mktemp -d)
  "$PY" -I recount/recount.py "$UNITS/work" "$UNITS/dl/encode_bam_sizes.json" "$TMP" > recount/recount.log
  rm -rf "$TMP"; echo "4 recount: wrote recount/recount.log"
else echo "4 recount: present"; fi

for f in "${PILOT_OUTS[@]}"; do
  [ -e "$f" ] || { echo "5 $f missing: CLUSTER (Solar cs-venus-03) or hand-computed; see PILOT.md"; exit 1; }
done
echo "5 pilot closeout: present"

if [ ! -s MANIFEST.tsv ]; then
  printf 'path\tbytes\tsha256\twhere\n' > MANIFEST.tsv
  for f in "${ALL_OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")" >> MANIFEST.tsv; done
  echo "6 manifest: wrote MANIFEST.tsv"
fi

bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "7 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
