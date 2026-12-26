#!/bin/bash
# t434 masking round 2: one extra score of an existing run (a lane body: BODY=masking_eval_solar.sh).
#   masking_eval_solar.sh <tag> <seed> "<mode> <arm>"     mode: cov | dnaN | avg0 | both | whole
# cov: iter_pilot full pass (coverage). dnaN, avg0, both: the kit with an input removed
# (tools/t434/masking_adapters.py). whole: the kit on every region of chr21.
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
E=/project/compbio-lab/mfa76/explore/masking
KIT=/project/compbio-lab/mfa76/explore/evalkit
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
TAG=${1:?tag}; SEED=${2:?seed}; set -- $3; MODE=${1:?mode}; ARM=${2:?arm}
RUN=$E/runs/$ARM/seed$SEED
CODE=$E/code; case "$ARM" in crps*) CODE=$E/code_crps;; esac
echo "=== $(hostname) $(date) eval $MODE of $RUN"
case $MODE in
  cov)
    cd $CODE; export PYTHONPATH=$CODE/src:$CODE/tools:$CODE PYTHONUNBUFFERED=1 OMP_NUM_THREADS=6
    old=$(grep -o '/localscratch/[^"]*/root_tr' $RUN/pilot_config.json | head -1); rm=""
    [ -z "$old" ] || [ -d "$old" ] || rm="--remap $old=$D/root_tr"
    $PY -m tools.t434.iter_pilot $rm --runs $RUN --tables $D/pt_tr/tables/eic \
      --evalset $D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json \
      --out $E/out/${ARM}_s${SEED}_full.json --specs "k=1" --windows 96 --chroms chr21 ;;
  dnaN|avg0|both)
    fn=$MODE; [ $MODE = dnaN ] && fn=dna_n; [ $MODE = avg0 ] && fn=avg_zero
    mkdir -p $E/out/kit_$MODE
    bash $KIT/score.sh $RUN $E/out/kit_$MODE/${ARM}_s${SEED}.json --name ${ARM}_s${SEED}_$MODE --code $CODE --adapter t434.masking_adapters:$fn ;;
  whole)
    mkdir -p $E/out/kit_whole
    bash $KIT/score.sh $RUN $E/out/kit_whole/${ARM}_s${SEED}.json --name ${ARM}_s${SEED}_whole --code $CODE --whole-chrom ;;
esac
touch $E/out/${TAG}_s${SEED}.ok
