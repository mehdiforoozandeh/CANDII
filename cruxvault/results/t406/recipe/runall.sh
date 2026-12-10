#!/bin/bash
# t406 E2: Max's sprint-27 recipe (cap, requested processing, shrink) ported to miniCANDI and tested on
# validation data only. Rebuilds this folder:   bash runall.sh   (no arguments; Fir only; every step
# skips when its output or its JOBS.txt line exists; no job listed in JOBS.txt is ever resubmitted)
# Tool: tools/t406/recipe.py; job body: job.sh (this folder). Steps:
#   0. code     $CODE absent: frozen copy of tools/t406, job.sh and targets_*.tsv (never refreshed)
#   1. cov      the requested covariates TSVs on Fir (recipe.py cov, login node, stdlib python3)
#   2. smoke    own-covariate count pass of C02M22 on chr21 against the stored sparse entry
#   3. grid     sparse set: 43-task array (fair and requested renderings, 10 ceilings each)
#   4. predict  after a smoke that passes (max relative |diff| <= 2e-3): the PE fold own-covariate
#               count pass (14 tasks, fold-0 model) and its grid array (aftercorr)
#   4b. k4      added after the first slip (DECISIONS.md 2026-12-10, "Broad-mark conversion scale joins
#               the recipe round as a combined arm"): a second frozen code copy $R/code_k4 and two
#               grid arrays on the broad histone targets with conversion scale k = 4 (re-scoring only)
#   5. pull     the grid rows and the sparse requested covariates; recipe.py collect writes the
#               tables and RECIPE.md; `PENDING <ids>` while a job lives
#   6. cost, MANIFEST.tsv (written when absent, then every row re-hashed)
# Cluster outputs: /scratch/mforooz/t406/recipe/. ssh exit 69/255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=/Users/mforooz/miniforge3/envs/candii/bin/python
H=fir
R=/scratch/mforooz/t406/recipe
CODE=$R/code
NS=43; NP=14; NSB=19; NPB=6; K=4; CODE_K=$R/code_k4
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --exclude=$EXCL"
remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
record() { printf '%s\t%s\n' "$1" "$2" >> JOBS.txt; }
sb() { local j; j=$(remote "sbatch --parsable $SB $1"); echo "${j%%;*}"; }
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-10 -j $1 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }

# 0. code
if ! remote "test -f $CODE/tools/t406/recipe.py"; then
  remote "mkdir -p $CODE/tools/t406 $R/logs $R/grid"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/__init__.py" "$H:$CODE/tools/" 2>/dev/null || true
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$CODE/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' job.sh targets_sparse.tsv targets_pefold.tsv "$H:$CODE/"
  echo "0 code: frozen copy at $CODE" >&2
fi
# 1. requested covariates
if ! remote "test -s $R/cov_sparse_requested.tsv && test -s $R/cov_pefold_requested.tsv"; then
  remote "python3 $CODE/tools/t406/recipe.py cov --fair-cov /scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/covariates.tsv \
    --tables /project/def-maxwl/mforooz/ONION/tables/eic_v1_3 --out $R/cov_sparse_requested.tsv && \
    python3 $CODE/tools/t406/recipe.py cov --fair-cov /scratch/mforooz/t406/entry/pefold_pf0_seed0/covariates.tsv \
    --tables /scratch/mforooz/t406/pefold/tables/eic_v1_3_2_pf0 --out $R/cov_pefold_requested.tsv"
fi
# 2. smoke, 3. sparse grid (independent of the smoke)
if [ -z "$(jobline smoke)" ]; then
  record smoke "$(sb "--job-name=t406_e2_smoke --time=1:00:00 --cpus-per-task=4 --mem=16000M \
    --output=$R/logs/%x_%j.out $CODE/job.sh smoke $CODE")"
fi
if [ -z "$(jobline grid_sparse)" ]; then
  G=$(sb "--job-name=t406_e2_grid_sparse --time=3:00:00 --cpus-per-task=4 --mem=16000M \
    --array=0-$((NS - 1))%12 --output=$R/logs/%x_%A_%a.out $CODE/job.sh grid $CODE sparse")
  record grid_sparse "$G"
  record progress_grid_sparse "$(sb "--job-name=t406_e2_progress --time=0:40:00 --cpus-per-task=1 \
    --mem=1000M --dependency=after:${G}_0 --output=$R/logs/%x_%j.out \
    $CODE/job.sh progress $R/logs/t406_e2_grid_sparse_${G}_0.out requested 1")"
fi
# 4. PE fold count pass and grid, after the smoke passes
if [ -z "$(jobline predict)" ]; then
  S=$(jobline smoke); s="$(states "$S")"
  if live "$s"; then echo "PENDING $S $(jobline grid_sparse)"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "smoke $S failed: $s ($R/logs/t406_e2_smoke_$S.out)" >&2; exit 1 ;; esac
  REL=$(remote "grep '^COMPARE_MAXREL' $R/logs/t406_e2_smoke_$S.out" | awk '{print $2}')
  SEC=$(remote "grep -o 'chr21: [0-9]* bins, 1 pass in [0-9.]* s' $R/logs/t406_e2_smoke_$S.out" | awk '{print $7}')
  echo "smoke: own-covariate chr21 counts vs stored sparse entry, max relative diff $REL; chr21 1 pass $SEC s" >&2
  awk -v r="$REL" 'BEGIN{exit !(r != "" && r <= 2e-3)}' || { echo "smoke gate failed: max relative diff $REL > 2e-3" >&2; exit 1; }
  printf 'smoke_maxrel\t%s\nsmoke_chr21_seconds\t%s\n' "$REL" "$SEC" >> JOBS.txt
  A=$(sb "--job-name=t406_e2_pred --time=5:00:00 --cpus-per-task=4 --mem=16000M --array=0-$((NP - 1))%12 \
    --output=$R/logs/%x_%A_%a.out $CODE/job.sh predict $CODE")
  record predict "$A"
  record progress_predict "$(sb "--job-name=t406_e2_progress --time=0:40:00 --cpus-per-task=1 --mem=1000M \
    --dependency=after:${A}_0 --output=$R/logs/%x_%j.out \
    $CODE/job.sh progress $R/logs/t406_e2_pred_${A}_0.out '1 pass in' 1")"
  record grid_pefold "$(sb "--job-name=t406_e2_grid_pefold --time=3:00:00 --cpus-per-task=4 --mem=16000M \
    --array=0-$((NP - 1))%12 --dependency=aftercorr:$A --output=$R/logs/%x_%A_%a.out \
    $CODE/job.sh grid $CODE pefold")"
fi
# 4b. the broad-mark scale arm
if ! remote "test -f $CODE_K/tools/t406/recipe.py"; then
  remote "mkdir -p $CODE_K/tools/t406"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$CODE_K/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' job.sh targets_sparse_broad.tsv targets_pefold_broad.tsv "$H:$CODE_K/"
  echo "4b code: frozen copy at $CODE_K" >&2
fi
for S in sparse pefold; do
  if [ -z "$(jobline grid_k${K}_$S)" ]; then
    N=$NSB; [ "$S" = pefold ] && N=$NPB
    record grid_k${K}_$S "$(sb "--job-name=t406_e2_grid_k${K}_$S --time=1:30:00 --cpus-per-task=4 \
      --mem=16000M --array=0-$((N - 1))%12 --output=$R/logs/%x_%A_%a.out $CODE_K/job.sh grid $CODE_K $S $K")"
  fi
done
# 5. pull and collect
IDS="$(jobline grid_sparse),$(jobline predict),$(jobline grid_pefold),$(jobline grid_k${K}_sparse),$(jobline grid_k${K}_pefold)"
NG=$(remote "ls $R/grid 2>/dev/null | grep -c '\.tsv$'" || true)
if [ "${NG:-0}" -lt $((NS + NP + NSB + NPB)) ] && live "$(states "$IDS")"; then
  PEND=1
else
  PEND=0
fi
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/grid/" "$TMP/grid/"
NS_GOT=$(ls "$TMP/grid" | grep -c '^sparse_' || true)
if [ "$NS_GOT" -lt "$NS" ]; then
  [ "$PEND" = 1 ] && { echo "PENDING ${IDS//,/ }"; exit 0; }
  echo "no live job and $NS_GOT of $NS sparse grid rows; see $R/logs" >&2; exit 1
fi
rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/cov_sparse_requested.tsv" "$H:$R/cov_pefold_requested.tsv" .
# corrfix's committed scale-4 rows (the correlation re-scoring round), read from the working branch
# commit that holds them; used only for the k4 cross-check
git -C "$REPO" show 84df7186:cruxvault/results/t406/corrfix/corrfix_rows.tsv > "$TMP/corrfix_rows.tsv" 2>/dev/null || : > "$TMP/corrfix_rows.tsv"
PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t406.recipe collect --grid-dir "$TMP/grid" \
  --members ../pefold/fold_members.tsv --sparse-tracks ../sparse/tracks_sparse.tsv \
  --sparse-fair-ref ../fair/fair_val_per_target.tsv --pefold-ref ../pefold_run/proxy_per_target.tsv \
  --req-cov-sparse cov_sparse_requested.tsv --corrfix-rows "$TMP/corrfix_rows.tsv" \
  --out . --expected-pefold $NP
NP_GOT=$(ls "$TMP/grid" | grep -c '^pefold_' || true)
if [ "$NP_GOT" -lt $((NP + NPB)) ] || [ "$(ls "$TMP/grid" | grep -c '^sparse_k')" -lt "$NSB" ]; then
  [ "$PEND" = 1 ] && { echo "PENDING ${IDS//,/ }"; exit 0; }
  echo "no live job and $NP_GOT of $NP PE fold grid rows; see $R/logs" >&2; exit 1
fi
# 6. cost and manifest
if ! grep -q '^cost_cpu_h' JOBS.txt; then
  ALL=$(awk -F'\t' '$1 !~ /^smoke_|^cost_/ && $2 ~ /^[0-9]+$/{printf "%s%s", s, $2; s=","}' JOBS.txt)
  COST=$(remote "sacct -S 2026-12-10 -j $ALL -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
  printf 'cost_cpu_h\t%s\n' "$COST" >> JOBS.txt
  echo "measured cost $COST CPU-h (sacct ElapsedRaw x AllocCPUS over every JOBS.txt id)" >&2
fi
OUTS=(RECIPE.md recipe_summary.tsv recipe_effects.tsv recipe_arms.tsv recipe_per_target.tsv
      fit_ceilings.tsv fit_rho.tsv loco_fits.tsv grid_sparse.tsv grid_pefold.tsv
      cov_sparse_requested.tsv cov_pefold_requested.tsv targets_sparse.tsv targets_pefold.tsv
      targets_sparse_broad.tsv targets_pefold_broad.tsv fit_rho_k4.tsv JOBS.txt)
if [ ! -s MANIFEST.tsv ]; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'pred_pefold\t\t\tfir:%s/pred_pefold\n' "$R"
    printf 'grid\t\t\tfir:%s/grid\n' "$R"; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
