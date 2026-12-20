#!/bin/bash
# Status of step F2 (fragment-length streams) on Nibi: final counts, queue, workers, throttle, last controller line.
ssh -o BatchMode=yes nibi 'W=/scratch/mforooz/epi4d_build/fraglen
n=$(($(wc -l < $W/tables/mine_nibi.tsv) - 1))
awk -F"\t" -v n=$n "NR>1{c[\$3]++} END{printf \"units %d  final %d  route B %d  route C %d  not final %d\n\", n, c[\"B\"]+c[\"C\"], c[\"B\"], c[\"C\"], n-c[\"B\"]-c[\"C\"]}" $W/tables/d_table_nibi.tsv
echo "attempt records: ok $(grep -l "\"status\":\"ok\"" $W/out/*.a[0-9].json 2>/dev/null | wc -l)  failed $(grep -l "\"status\":\"fail\"" $W/out/*.a[0-9].json 2>/dev/null | wc -l)  no-max $(grep -l "\"status\":\"nomax\"" $W/out/*.a[0-9].json 2>/dev/null | wc -l)"
echo "queue $(wc -l < $W/state/queue.tsv) (due now $(awk -F"\t" -v t=$(date +%s) "\$3<=t" $W/state/queue.tsv | wc -l))  throttle $(cat $W/state/throttle 2>/dev/null || echo 18)"
squeue -h -u $USER -n epi4d_fraglen_w,epi4d_fraglen_ctl,epi4d_fraglen_timebox -o "%F %j %t" | awk "{c[\$2\" \"\$3]++} END{for(k in c) print \"jobs\", k, c[k]}"
echo "pilot: $(awk -F"\t" "NR==FNR{p[\$1]=1;next} FNR>1 && (\$1 in p)" $W/lists/pilot.txt $W/tables/d_table_nibi.tsv | wc -l) of $(wc -l < $W/lists/pilot.txt) final"
[ -e $W/state/PAUSED ] && echo "PAUSED: $(cat $W/state/PAUSED)"
tail -1 $W/state/ctl.log 2>/dev/null'
