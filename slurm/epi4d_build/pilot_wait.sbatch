#!/bin/bash
#SBATCH --job-name=epi4d_pilot_wait
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
#SBATCH --time=10:00:00
# Pilot step P launcher on this cluster: every 15 min, count the pilot experiments (configs/epi4d_build/
# pilot_stream_priority.txt: the 90 pilot SRX, a control replaced by its ChIP SRX) with a d in the local copy of the
# d table. When all have one, or at DEADLINE (default 2026-12-20 21:25 UTC), run pilot_prep.py (route C only for the
# experiments still without d) and submit this cluster's pilot array. Reads files only; never polls the scheduler.
# env: CL (fir|solar), CODE, W, DTABLE, BUILD_LIST, PY, [DEADLINE]; Fir adds --account=def-maxwl --gres=none,
# Solar adds -A compbio-lab -p compbio-lab-long.
exec 2>&1
set -uo pipefail
DEADLINE=${DEADLINE:-2026-12-20T21:25:00Z}
dl=$(date -u -d "$DEADLINE" +%s)
need=$CODE/configs/epi4d_build/pilot_stream_priority.txt
while true; do
  have=$($PY - "$DTABLE" "$need" <<'PYEOF'
import os, sys
import pandas as pd
t, n = sys.argv[1:3]
need = {l.strip() for l in open(n) if l.strip()}
if not os.path.exists(t):
    print(0); sys.exit()
D = pd.read_csv(t, sep="\t", dtype=str)
col = "d" if "d" in D.columns else "d_recipe"
print(len(need & set(D.loc[D[col].fillna("").str.len() > 0, "srx"])))
PYEOF
)
  tot=$(grep -c . $need); now=$(date -u +%s)
  echo "$(date -u +%FT%TZ) pilot experiments with d: $have of $tot"
  if [ "$have" -ge "$tot" ] || [ "$now" -ge "$dl" ]; then break; fi
  sleep 900
done
echo "launch: $have of $tot with d; deadline reached: $([ $(date -u +%s) -ge $dl ] && echo yes || echo no)"
cd $W
$PY $CODE/tools/epi4d_build/pilot_prep.py $CODE/configs/epi4d_build/pilot_draw.tsv $BUILD_LIST pilot --d-table $DTABLE
unset SLURM_JOB_ID SLURM_ARRAY_JOB_ID
echo "pilot array: $(bash $CODE/tools/epi4d_build/pilot_submit.sh $CL $CODE 45)"
