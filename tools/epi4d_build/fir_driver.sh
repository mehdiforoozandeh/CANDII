#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_enc_driver
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/mforooz/epi4d_build/encode/pool/logs/driver_%j.out
# Fir-side copy of the laptop loop phaseb_encode.sh, for the weeks the laptop cannot reach the clusters
# (DRAC access ends 2026-12-22 EOD). Each run does the Fir parts of that loop, then submits itself again
# 2 h later, until $R/pool/STOP_DRIVER exists or the date passes END.
#   phase B/R  control counts whose users all have a fraglen. Fraglens = Fir stores (live) + the
#              Nibi and Solar rows of the last laptop table (static: no ENCODE count runs there now)
#   pool       queue failed units again, set the count throttle, keep fetch tasks while units are unclaimed
# Store moves to Nibi (Globus from the laptop) and the Nibi cap do not run here.
#   sbatch tools/epi4d_build/fir_driver.sh        (from $R; copy at $R/fir_driver.sh)
set -u
R=/scratch/mforooz/epi4d_build/encode
END=${END:-2027-01-05}
cd $R
[ -e pool/STOP_DRIVER ] && { echo "STOP_DRIVER present: not resubmitting"; exit 0; }
# a 7-day loop job (loop_job.sh) took over: the short self-resubmitting chain ends here
if [ -z "${LOOP:-}" ] && squeue -u $USER -h -t RUNNING -n epi4d_enc_driver -o %l | grep -q "^7-"; then echo "loop job running: chain ends"; exit 0; fi
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
K=$(ls -td $R/code/*/ | head -1); K=${K%/}
echo "== $(date -u +%FT%TZ) kit $K"
STAMP=$(date -u +%Y%m%dT%H%M)
FL=$R/p2/fraglens_$STAMP.tsv
# fraglens: Fir live scan, then the static non-Fir rows of the last laptop table
python3 - "$R" "$FL" <<'PY'
import csv, glob, json, os, sys
R, out = sys.argv[1], sys.argv[2]
rows, seen = [], set()
for store, tag in ((f"{R}/store_p3", "fir_p3"), (f"{R}/store", "fir")):
    for p in glob.glob(store + "/*/meta.json"):
        try: f = json.load(open(p)).get("fraglen")
        except Exception: continue
        m = os.path.basename(os.path.dirname(p))
        if f is not None and m not in seen:
            seen.add(m); rows.append((m, str(f), tag))
static = f"{R}/p2/fraglens_static_nonfir.tsv"
if os.path.exists(static):
    for r in csv.DictReader(open(static), delimiter="\t"):
        if r["measurement_id"] not in seen:
            seen.add(r["measurement_id"]); rows.append((r["measurement_id"], r["fraglen"], r["cluster"]))
with open(out, "w") as f:
    f.write("measurement_id\tfraglen\tcluster\n")
    for r in rows: f.write("\t".join(r) + "\n")
print(f"fraglens: {len(rows)} rows")
PY
export EPI4D_UNITS=configs/epi4d_build/encode/units_p3.tsv EPI4D_CATALOGUE=configs/epi4d_build/encode/catalogue_p3
for PH in B R; do
  if [ $PH = B ]; then P=$R/p2; CFG=encode_fir_p2.json; else P=$R/p3; CFG=encode_fir_p3.json; fi
  READY=$P/units_p3${PH}_$STAMP.txt
  python3 - "$K/configs/epi4d_build/encode" "$FL" "$P" "$PH" "$READY" <<'PY'
import csv, os, sys
E, FL, P, PH, out = sys.argv[1:]
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
fl = {r["measurement_id"] for r in rd(FL)}
users = {}
for r in rd(f"{E}/catalogue_p3/build_spec.tsv"):
    if r["control_unit"]:
        users.setdefault(r["control_unit"], []).append(r["measurement_id"])
state = set()
for d in (f"{P}/status/units", f"{P}/status"):
    if os.path.isdir(d): state |= set(os.listdir(d))
sp = f"{P}/p3{PH}_submitted.txt"
sub = set(open(sp).read().split()) if os.path.exists(sp) else set()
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
open(out, "w").write("".join(x + "\n" for x in ready))
print(f"phase {PH}: {len(ready)} ready, {wait} waiting for users")
PY
  N=$(wc -l < $READY)
  if [ "$N" -gt 0 ]; then
    mkdir -p $P/logs/slurm
    (cd $P && EPI4D_FRAGLENS=$FL sbatch --export=ALL --account=def-maxwl --mem-per-cpu=3900M --array=0-$((N-1))%20 -c 4 -t 12:00:00 \
      -J epi4d_enc_p3$PH -o logs/slurm/%x_%A_%a.out $K/slurm/epi4d_build/encode_job.sh $K $K/configs/epi4d_build/$CFG $READY 1) \
      && cat $READY >> $P/p3${PH}_submitted.txt && echo "phase $PH: submitted $N units"
  else
    rm -f $READY
  fi
done
module load python/3.10 >/dev/null 2>&1
python3 $K/tools/epi4d_build/pool_queue.py --kit $K --root $R --out $R/pool/queue.tsv
python3 $K/tools/epi4d_build/encode_pool.py status --queue $R/pool/queue.tsv --pool $R/pool
# fetch pause rule (1.5 TB free / 1.8 TB resume), as in the laptop loop
used=$(lfs quota -g $USER /scratch | tail -1 | awk '{print $2}')
free=$(python3 -c "print(round(20.89 - $used * 1024 / 1e12, 2))")
if python3 -c "import sys; sys.exit(0 if $free < 1.5 else 1)"; then touch $R/pool/PAUSE_FETCH; echo "fir free $free TB: fetch paused"
elif python3 -c "import sys; sys.exit(0 if $free > 1.8 else 1)"; then rm -f $R/pool/PAUSE_FETCH; echo "fir free $free TB: fetch running"; fi
# count throttle follows the fetched units that wait for a count
cd $R/pool; ok=$(ls fetch | grep -c '\.ok$'); dn=$(ls count 2>/dev/null | grep -c -E '\.(done|fail)$'); n=$((ok - dn)); t=$(( n < 10 ? 10 : (n > 150 ? 150 : n) ))
for j in $(squeue -u $USER -h -n epi4d_enc_count -o %F | sort -u); do scontrol update JobId=$j ArrayTaskThrottle=$t; [ $n -gt 0 ] && [ ! -e /scratch/mforooz/epi4d_build/GUARD_OVER ] && scontrol release $j 2>/dev/null; done
echo "count pool: $n units wait, throttle $t"
# fetch tasks while units are unclaimed: at most 5 short and 5 long
left=$(python3 -c "import csv,os;q=list(csv.DictReader(open('queue.tsv'),delimiter='\t'));print(sum(not os.path.exists('fetch/'+r['key']+'.claim') for r in q))")
# no internet during the DRAC block (2026-12-23 to 2027-01-05): no new fetch tasks then
if [ "$left" -gt 0 ] && { [ "$(date -u +%Y%m%d%H)" \< 2026122305 ] || [ ! "$(date -u +%Y%m%d)" \< 20270106 ]; }; then
  export EPI4D_POOL=fetch EPI4D_STREAMS=8 EPI4D_BUFFER_TB=4.5
  ns=$(squeue -u $USER -h -r -n epi4d_enc_fetch3,epi4d_enc_fetchS | wc -l); nl=$(squeue -u $USER -h -r -n epi4d_enc_fetchL | wc -l)
  [ $ns -lt 5 ] && EPI4D_POOL_HOURS=8 sbatch --export=ALL --account=def-maxwl --mem-per-cpu=3900M -c 2 -t 08:00:00 --array=0-$((4-ns)) -J epi4d_enc_fetchS -o logs/%x_%A_%a.out $K/slurm/epi4d_build/encode_job.sh $K $K/configs/epi4d_build/encode_fir.json $R/pool/queue.tsv 3
  [ $nl -lt 5 ] && EPI4D_POOL_HOURS=48 sbatch --export=ALL --account=def-maxwl --mem-per-cpu=3900M -c 1 -t 2-00:00:00 --array=0-$((4-nl)) -J epi4d_enc_fetchL -o logs/%x_%A_%a.out $K/slurm/epi4d_build/encode_job.sh $K $K/configs/epi4d_build/encode_fir.json $R/pool/queue.tsv 3
  echo "fetch pool: $left units unclaimed; short $ns, long $nl before this run"
fi
cd $R
if [ -z "${LOOP:-}" ] && [ "$(date -u +%F)" \< "$END" ]; then
  sbatch --begin=now+2hours $R/fir_driver.sh
else
  echo "past $END: not resubmitting"
fi
