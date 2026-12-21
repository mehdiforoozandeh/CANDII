#!/bin/bash
# EIC reproduction test (t434 G37). Rebuilds this folder: bash runall.sh (no arguments; skip-if-exists).
# The tables come from tools/t434/eic_verify.py run on Fir (code + job: slurm/t434/eic_verify_pilot.sh):
#   pilot.fir_pilot.tsv  Fir job 12094813: eic_verify.py pilot, tables eic_v1_3_2, chr21, 27 tracks
#   screen.fir_all.tsv   eic_verify.py screen --candidates screen_candidates.tsv (Fir login)
#   screen.fraglen.tsv   eic_verify.py screen --candidates fraglen_candidates.tsv (Fir login)
#   identity.fir.tsv     eic_verify.py identity --candidates identity_fir.tsv (Fir login)
# Full pass (FULL_PASS.md), tables eic_v1_6_acc30of34, chr1+chr8+chr21, job slurm/t434/eic_verify_full.sh:
#   pilot.masked3.tsv    Fir array 12123429 (8 shards, --splits train,val --mask blacklist v2), concatenated
#   pilot.genome.tsv     Fir array 12123428 (16 shards, the 75 flagged tracks, all autosomes + chrX), concatenated
#   pilot.decoy.tsv      Fir job 12132324 (--pairs: other cell types of the same mark, 10 lowest tracks)
#   pilot.nibi_blind_se.tsv  Nibi job 30862618 (out/pilot.nibi_blind_se3.tsv; testbed rows vs single-end truth)
#   full_pass.tsv        eic_verify.py summarize (below), built locally from the four tables
# Final tables eic_v1_7_acc34of34 (FULL_PASS.md section 9), same job and flags:
#   pilot.e3.tsv         Fir array 12178936 (92 histone tracks, ENCODE3 overlay tables; ../eic_encode3)
#   pilot.v17five.tsv    Fir array 12260294 (--tracks C02M02,C15M02,C18M02,C24M02,C50M02)
#   pilot.v17e3.tsv      Fir array 12260295 (--experiments the 92 re-extended histone experiments)
#   full_pass_final.tsv  summarize pilot.masked3 + v17five + v17e3 (below)
# The candidate lists are inputs, built from ENCODE portal metadata and the census
# (../eic_complete/DEFECTIVE_CANDIDATES.tsv, ../eic_audit/fraglen_vs_encode.tsv).
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
for f in pilot.fir_pilot.tsv screen.fir_all.tsv screen.fraglen.tsv identity.fir.tsv; do
  [ -e "$f" ] && continue
  rsync -a -e 'ssh -o BatchMode=yes' "fir:/scratch/mforooz/t434/eic_verify/out/$f" .
done
FULL=/scratch/mforooz/t434/eic_verify/out/full
for tag in masked3 genome e3 v17five v17e3; do
  [ -e "pilot.$tag.tsv" ] && continue
  tmp=$(mktemp -d); rsync -a -e 'ssh -o BatchMode=yes' "fir:$FULL/pilot.$tag.*.tsv" "$tmp/"
  python -c "import pandas as pd,glob,sys; pd.concat([pd.read_csv(f,sep='\t',dtype=str) for f in sorted(glob.glob(sys.argv[1]+'/*.tsv'))]).to_csv(sys.argv[2],sep='\t',index=False)" "$tmp" "pilot.$tag.tsv"
done
[ -e pilot.decoy.tsv ] || rsync -a -e 'ssh -o BatchMode=yes' "fir:$FULL/pilot.decoy.0.tsv" pilot.decoy.tsv
[ -e pilot.nibi_blind_se.tsv ] || rsync -a -e 'ssh -o BatchMode=yes' nibi:/scratch/mforooz/t434/eic_verify/out/pilot.nibi_blind_se3.tsv pilot.nibi_blind_se.tsv
[ -e full_pass.tsv ] || python ../../../../tools/t434/eic_verify.py summarize pilot.masked3.tsv --genome pilot.genome.tsv \
  --fraglen ../eic_audit/fraglen_vs_encode.tsv ../eic_audit/native_published_fraglen.tsv --out full_pass.tsv
[ -e full_pass_final.tsv ] || python ../../../../tools/t434/eic_verify.py summarize pilot.masked3.tsv pilot.v17five.tsv pilot.v17e3.tsv \
  --genome pilot.genome.tsv --fraglen ../eic_audit/fraglen_vs_encode.tsv ../eic_audit/native_published_fraglen.tsv --out full_pass_final.tsv
