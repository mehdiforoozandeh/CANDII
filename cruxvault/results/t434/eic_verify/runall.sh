#!/bin/bash
# EIC reproduction test (t434 G37). Rebuilds this folder: bash runall.sh (no arguments; skip-if-exists).
# The tables come from tools/t434/eic_verify.py run on Fir (code + job: slurm/t434/eic_verify_pilot.sh):
#   pilot.fir_pilot.tsv  Fir job 12094813: eic_verify.py pilot, tables eic_v1_3_2, chr21, 27 tracks
#   screen.fir_all.tsv   eic_verify.py screen --candidates screen_candidates.tsv (Fir login)
#   screen.fraglen.tsv   eic_verify.py screen --candidates fraglen_candidates.tsv (Fir login)
#   identity.fir.tsv     eic_verify.py identity --candidates identity_fir.tsv (Fir login)
# The candidate lists are inputs, built from ENCODE portal metadata and the census
# (../eic_complete/DEFECTIVE_CANDIDATES.tsv, ../eic_audit/fraglen_vs_encode.tsv).
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
for f in pilot.fir_pilot.tsv screen.fir_all.tsv screen.fraglen.tsv identity.fir.tsv; do
  [ -e "$f" ] && continue
  rsync -a -e 'ssh -o BatchMode=yes' "fir:/scratch/mforooz/t434/eic_verify/out/$f" .
done
