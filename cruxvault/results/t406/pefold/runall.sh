#!/bin/bash
# t406 PF1a: the PE fold tables, their count-space Averages and eval sets (tools/t406/pe_fold.py;
# rules in PASS_RULES.md; record in FOLD.md).
#
#   bash runall.sh
#
# No arguments. Fir only. Skip-if-exists at every step; never resubmits a job named in JOBS.txt.
#   0. code     frozen per-chunk code copy $D/code (tools/, src/, the job body), copied once;
#               HOLDOUT_EXPERIMENTS.txt beside it; $P/genome -> the ONION genome (the fold tables
#               sit at $P/tables, and the dataset and the eval-set builder read <tables>/../../genome)
#   1. login    (standard library) fold_members.tsv, kfold_assignment.tsv, the five fold tables
#               $P/tables/eic_v1_3_2_pf<j> (built when absent, else `pe_fold verify`: a byte-exact
#               rebuild from eic_v1_3_2), sparse_pf0_changes.tsv. The three TSVs come back here;
#               a committed copy must equal the rebuilt one.
#   2. smoke    no `smoke` line in JOBS.txt: fold 0 (average, rolecheck, evalsets), 4 CPUs, 16000M,
#               6 h, plus a progress job that fails unless the log passed `env ready` within 30 min
#   3. rest     no `rest` line and the smoke COMPLETED: folds 1-4 (--array=1-4%12, 8 h), only when
#               4 x the smoke's CPU-h plus the smoke's stays under the 50 CPU-h cap
#   4. pending  a fold without $P/done/pf<j>.DONE -> `PENDING <ids>`
#   5. done     every fold DONE and the job's sparse changes equal the login ones -> `PULLED 3 files`
# ssh exit 69 or 255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
H=fir
P=/scratch/mforooz/t406/pefold
D=$P/PF1a
C=$D/code
KIT=/project/def-maxwl/mforooz/onion_kit/RCP9
BASE=/project/6014832/mforooz/ONION/tables/eic_v1_3_2
DENSE=/project/def-maxwl/mforooz/ONION/eval/eic_v1_3_2/evalset.json
STORED_SPARSE=/scratch/mforooz/t406/sparse_v132/evalset_sparse.json
GENOME=/project/def-maxwl/mforooz/ONION/genome
EXCL=fc10713,fc10715,fc30238
CAP_CPUH=50
FORM=(--account=def-maxwl --gres=none --exclude=$EXCL --cpus-per-task=4 --mem=16000M
      --output=$D/logs/%x_%A_%a.out --job-name=t406_PF1a_build)
BODY=($C/slurm/t406/submit_pefold_build.sh average,rolecheck,evalsets $C $KIT)

remote() {  # remote <command>; exit 69 on a dead tunnel
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then echo "ssh exit $rc: run hpc up fir" >&2; exit 69; fi
  return $rc
}
job() { awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt 2>/dev/null || true; }

# 0. code copy, hold-out list, genome link
if ! remote "test -d $C/tools"; then
  remote "mkdir -p $C/slurm/t406 $D/logs $P/tables $P/aux $P/eval $P/done"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools" "$REPO/src" "$H:$C/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/submit_pefold_build.sh" "$H:$C/slurm/t406/"
fi
rsync -a -e 'ssh -o BatchMode=yes' HOLDOUT_EXPERIMENTS.txt "$H:$D/"
remote "[ -e $P/genome ] || ln -s $GENOME $P/genome"

# 1. login steps (standard library)
remote "exec 2>&1; set -euo pipefail; cd $C; export PYTHONPATH=\$PWD
  PF='python3 -m tools.t406.pe_fold'
  \$PF members --tables $BASE --holdout $D/HOLDOUT_EXPERIMENTS.txt --dense-evalset $DENSE \
    --out $D/fold_members.tsv
  \$PF kfold --tables $BASE --holdout $D/HOLDOUT_EXPERIMENTS.txt --out $D/kfold_assignment.tsv
  for j in 0 1 2 3 4; do
    A=\"--base $BASE --out $P/tables/eic_v1_3_2_pf\$j --holdout $D/HOLDOUT_EXPERIMENTS.txt --kfold $D/kfold_assignment.tsv --fold \$j\"
    if [ -d $P/tables/eic_v1_3_2_pf\$j ]; then \$PF verify \$A; else \$PF tables \$A; fi
  done
  \$PF sparse-pf0 --stored $STORED_SPARSE --tables $P/tables/eic_v1_3_2_pf0 \
    --holdout $D/HOLDOUT_EXPERIMENTS.txt --changes $D/sparse_pf0_changes.tsv" >&2
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
for f in fold_members.tsv kfold_assignment.tsv sparse_pf0_changes.tsv; do
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$D/$f" "$TMP/$f"
  if [ -f "$f" ]; then cmp "$f" "$TMP/$f" || { echo "$f differs from the rebuild" >&2; exit 1; }
  else cp "$TMP/$f" "$f"; fi
done

# 2. smoke (fold 0)
if [ -z "$(job smoke)" ]; then
  S=$(remote "sbatch --parsable ${FORM[*]} --time=06:00:00 --array=0 ${BODY[*]}")
  S=${S%%;*}
  remote "cat > $D/progress.sh <<'EOF'
#!/bin/bash
sleep 1800
L=\$(ls $D/logs/t406_PF1a_build_${S}_0.out 2>/dev/null)
echo \"PROGRESS \$(grep '^\[pefold\]' \$L 2>/dev/null | tail -1)\"
grep -q 'env ready' \$L
EOF
chmod +x $D/progress.sh"
  G=$(remote "sbatch --parsable --account=def-maxwl --gres=none --exclude=$EXCL --time=00:40:00 \
    --cpus-per-task=1 --mem=1000M --dependency=after:$S --job-name=t406_PF1a_progress \
    --output=$D/logs/%x_%j.out $D/progress.sh")
  printf 'smoke\t%s\nprogress\t%s\n' "$S" "${G%%;*}" >> JOBS.txt
fi

# 3. rest (folds 1-4), after the smoke COMPLETED and within the cap
S=$(job smoke)
if [ -z "$(job rest)" ]; then
  read -r ST SEC NC <<< "$(remote "sacct -X -n -P -j ${S}_0 -o State,ElapsedRaw,NCPUS | head -1 | tr '|' ' '")"
  if [ "$ST" = COMPLETED ]; then
    CPUH=$(awk -v s="$SEC" -v n="$NC" 'BEGIN{printf "%.2f", s*n/3600}')
    if awk -v c="$CPUH" -v cap=$CAP_CPUH 'BEGIN{exit !(5*c > cap)}'; then
      echo "smoke used $CPUH CPU-h; 5 folds would pass the $CAP_CPUH CPU-h cap: not submitted" >&2
      echo "BLOCKED cap"; exit 0
    fi
    R=$(remote "sbatch --parsable ${FORM[*]} --time=08:00:00 --array=1-4%12 ${BODY[*]}")
    printf 'smoke_cpuh\t%s\nrest\t%s\n' "$CPUH" "${R%%;*}" >> JOBS.txt
  elif [ -n "$ST" ] && [ "$ST" != PENDING ] && [ "$ST" != RUNNING ]; then
    echo "smoke $S ended $ST: read $D/logs/t406_PF1a_build_${S}_0.out" >&2; echo "FAILED smoke $S"
    exit 1
  fi
fi

# 4-5. pending or done
N=$(remote "ls $P/done/pf{0,1,2,3,4}.DONE 2>/dev/null | wc -l")
if [ "$N" != 5 ]; then
  echo "PENDING $(awk -F'\t' '$1=="smoke"||$1=="rest"{printf "%s ", $2}' JOBS.txt)"; exit 0
fi
remote "cmp $D/sparse_pf0_changes_job.tsv $D/sparse_pf0_changes.tsv"
echo "PULLED 3 files"
