#!/bin/bash
# Step E control counts that wait for their ChIP-seq users (units_p3.tsv, catalogue_p3):
#   phase B  pending controls whose users were built in the first pass  -> Fir p2 config, main store
#   phase R  recounts of controls whose user set changed under the full build list (foreman ruling
#            2026-12-20: control extension = rounded mean fraglen of all its users) -> Fir p3 config,
#            store_p3 (the old outputs stay; superseded.tsv lists them)
# It collects the `fraglen` of every store meta.json on Fir (store_p3, store), Nibi and Solar into
# configs/epi4d_build/encode/p2_fraglens.tsv (a small table, through the laptop), copies it to Fir,
# and submits one Fir array per phase over the units whose users all have a fraglen and that are not
# done or already submitted (a failed unit is submitted again).
#   tools/epi4d_build/phaseb_encode.sh [throttle]
set -euo pipefail
T=${1:-20}
REPO=$(git rev-parse --show-toplevel)
E=$REPO/configs/epi4d_build/encode
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
PYC='import json,glob,os,sys
for p in glob.glob(sys.argv[1]+"/*/meta.json"):
    try: f=json.load(open(p)).get("fraglen")
    except Exception: continue
    if f is not None: print(os.path.basename(os.path.dirname(p))+"\t"+str(f)+"\t"+sys.argv[2])'
ssh -o BatchMode=yes fir "python3 -c '$PYC' /scratch/mforooz/epi4d_build/encode/store_p3 fir_p3; python3 -c '$PYC' /scratch/mforooz/epi4d_build/encode/store fir" > "$TMP/fir.tsv"
# Nibi also holds the Solar store (Globus copy, 2026-12-21; Solar copy removed) and the Fir
# stores moved off Fir /scratch (encode_from_fir); see configs/epi4d_build/encode/store_locations.tsv
ssh -o BatchMode=yes nibi "python3 -c '$PYC' /scratch/mforooz/epi4d_build/encode/store nibi; python3 -c '$PYC' /scratch/mforooz/epi4d_build/from_solar/encode_store solar_on_nibi; python3 -c '$PYC' /scratch/mforooz/epi4d_build/encode_from_fir/store fir_on_nibi" > "$TMP/nibi.tsv"
: > "$TMP/solar.tsv"
# one row per measurement, store_p3 first
{ printf 'measurement_id\tfraglen\tcluster\n'; cat "$TMP"/fir.tsv "$TMP"/nibi.tsv "$TMP"/solar.tsv | awk -F'\t' '!s[$1]++'; } > "$TMP/fraglens.tsv"
R=/scratch/mforooz/epi4d_build/encode
for PH in B R; do
  if [ $PH = B ]; then P=$R/p2; CFG=encode_fir_p2.json; else P=$R/p3; CFG=encode_fir_p3.json; fi
  ssh -o BatchMode=yes fir "ls $P/status/units 2>/dev/null; ls $P/status 2>/dev/null; true" > "$TMP/state_$PH.txt"
  ssh -o BatchMode=yes fir "cat $P/p3${PH}_submitted.txt 2>/dev/null; true" > "$TMP/sub_$PH.txt"
  python3 - "$E" "$TMP" "$PH" <<'PY'
import csv, sys
E, T, PH = sys.argv[1], sys.argv[2], sys.argv[3]
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
fl = {r["measurement_id"] for r in rd(f"{T}/fraglens.tsv")}
users = {}
for r in rd(f"{E}/catalogue_p3/build_spec.tsv"):
    if r["control_unit"]:
        users.setdefault(r["control_unit"], []).append(r["measurement_id"])
state = set(open(f"{T}/state_{PH}.txt").read().split())
sub = set(open(f"{T}/sub_{PH}.txt").read().split())
ready, wait = [], 0
for u in rd(f"{E}/units_p3.tsv"):
    if u["phase"] != PH or f"{u['unit_id']}.done" in state:
        continue
    if u["unit_id"] in sub and f"{u['unit_id']}.fail" not in state:
        continue
    if all(x in fl for x in users.get(u["control"], [])):
        ready.append(u["unit_id"])
    else:
        wait += 1
open(f"{T}/ready_{PH}.txt", "w").write("".join(x + "\n" for x in ready))
print(f"phase {PH}: {len(ready)} ready, {wait} waiting for users")
PY
  N=$(wc -l < "$TMP/ready_$PH.txt" | tr -d ' ')
  [ "$N" -gt 0 ] || continue
  STAMP=$(date -u +%Y%m%dT%H%M)
  ssh -o BatchMode=yes fir "mkdir -p $P/logs/slurm"
  rsync -q -e 'ssh -o BatchMode=yes' "$TMP/fraglens.tsv" fir:$P/fraglens_$STAMP.tsv
  rsync -q -e 'ssh -o BatchMode=yes' "$TMP/ready_$PH.txt" fir:$P/units_p3${PH}_$STAMP.txt
  ssh -o BatchMode=yes fir "set -e; cd $P; K=\$(ls -td $R/code/*/ | head -1); K=\${K%/}
    test -f \$K/configs/epi4d_build/encode/units_p3.tsv
    export EPI4D_UNITS=configs/epi4d_build/encode/units_p3.tsv EPI4D_CATALOGUE=configs/epi4d_build/encode/catalogue_p3 EPI4D_FRAGLENS=$P/fraglens_$STAMP.tsv
    sbatch --export=ALL --account=def-maxwl --mem-per-cpu=3900M --array=0-$((N-1))%$T -c 4 -t 12:00:00 -J epi4d_enc_p3$PH \
      -o logs/slurm/%x_%A_%a.out \$K/slurm/epi4d_build/encode_job.sh \$K \$K/configs/epi4d_build/$CFG $P/units_p3${PH}_$STAMP.txt 1
    cat $P/units_p3${PH}_$STAMP.txt >> $P/p3${PH}_submitted.txt"
  echo "phase $PH: submitted $N units (list $P/units_p3${PH}_$STAMP.txt)"
done
cp "$TMP/fraglens.tsv" "$E/p2_fraglens.tsv"
# the Fir pool: queue again any unit whose fetch or count failed (new key), then its status
ssh -o BatchMode=yes fir "R=$R; K=\$(ls -td \$R/code/*/ | head -1); K=\${K%/}; module load python/3.10 >/dev/null 2>&1
  python3 \$K/tools/epi4d_build/pool_queue.py --kit \$K --root \$R --out \$R/pool/queue.tsv
  python3 \$K/tools/epi4d_build/encode_pool.py status --queue \$R/pool/queue.tsv --pool \$R/pool"
# Fir /scratch space (stop rule: no new download below 1.5 TB free): finish the Globus moves of
# done store directories to Nibi, then pause the fetch pool below 1.5 TB free and resume above 1.8 (the pool itself keeps 1.5 TB free after every staged byte)
# TB free (lfs quota of the group, decimal TB; the quota is 19 TiB = 20.89 TB)
python3 "$REPO/tools/epi4d_build/move_store.py" || true
ssh -o BatchMode=yes fir "R=$R; used=\$(lfs quota -g \$USER /scratch | tail -1 | awk '{print \$2}')
  free=\$(python3 -c \"print(round(20.89 - \$used * 1024 / 1e12, 2))\")
  if python3 -c \"import sys; sys.exit(0 if \$free < 1.5 else 1)\"; then touch \$R/pool/PAUSE_FETCH; echo \"fir free \$free TB: fetch paused\";
  elif python3 -c \"import sys; sys.exit(0 if \$free > 1.8 else 1)\"; then rm -f \$R/pool/PAUSE_FETCH; echo \"fir free \$free TB: fetch running\";
  else echo \"fir free \$free TB: fetch state unchanged\"; fi"
# count pool throttle follows the fetched units that wait for a count (10 to 150 tasks)
ssh -o BatchMode=yes fir "R=$R; cd \$R/pool; ok=\$(ls fetch | grep -c '\.ok\$'); dn=\$(ls count 2>/dev/null | grep -c -E '\.(done|fail)\$'); n=\$((ok - dn)); t=\$(( n < 10 ? 10 : (n > 150 ? 150 : n) ))
  for j in \$(squeue -u \$USER -h -n epi4d_enc_count -o %F | sort -u); do scontrol update JobId=\$j ArrayTaskThrottle=\$t; [ \$n -gt 0 ] && scontrol release \$j 2>/dev/null; done; echo \"count pool: \$n units wait, throttle \$t\""
# keep the Fir download pool at 150 short tasks (--time 08:00:00, backfill; foreman 2026-12-21)
# plus 10 long ones (2 days, for units whose largest file cannot land in 8 h) while units remain
ssh -o BatchMode=yes fir "R=$R; K=\$(ls -td \$R/code/*/ | head -1); K=\${K%/}; cd \$R/pool
  left=\$(python3 -c \"import csv,os;q=list(csv.DictReader(open('queue.tsv'),delimiter='\t'));print(sum(not os.path.exists('fetch/'+r['key']+'.claim') for r in q))\")
  [ \"\$left\" -gt 0 ] || { echo 'fetch pool: no unit left to claim'; exit 0; }
  export EPI4D_POOL=fetch EPI4D_STREAMS=8 EPI4D_BUFFER_TB=4.5
  ns=\$(squeue -u \$USER -h -r -n epi4d_enc_fetch3,epi4d_enc_fetchS | wc -l); nl=\$(squeue -u \$USER -h -r -n epi4d_enc_fetchL | wc -l)
  if [ \$ns -lt 150 ]; then EPI4D_POOL_HOURS=8 sbatch --export=ALL --account=def-maxwl --mem-per-cpu=3900M -c 1 -t 08:00:00 --array=0-\$((149-ns)) -J epi4d_enc_fetchS -o logs/%x_%A_%a.out \$K/slurm/epi4d_build/encode_job.sh \$K \$K/configs/epi4d_build/encode_fir.json \$R/pool/queue.tsv 3; fi
  if [ \$nl -lt 10 ]; then EPI4D_POOL_HOURS=48 sbatch --export=ALL --account=def-maxwl --mem-per-cpu=3900M -c 1 -t 2-00:00:00 --array=0-\$((9-nl)) -J epi4d_enc_fetchL -o logs/%x_%A_%a.out \$K/slurm/epi4d_build/encode_job.sh \$K \$K/configs/epi4d_build/encode_fir.json \$R/pool/queue.tsv 3; fi
  echo \"fetch pool: \$left units unclaimed; short tasks \$ns, long tasks \$nl before this run\""
