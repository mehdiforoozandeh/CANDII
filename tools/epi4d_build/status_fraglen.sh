#!/bin/bash
# Status of step F2 (fragment-length streams): per cluster pool (Nibi, and Fir since 2026-12-20, split_fir.py) final
# counts, queue, workers, throttle, last controller line; then the total. Read-only.
for C in nibi fir; do
ssh -o BatchMode=yes $C "C=$C"'; W=/scratch/mforooz/epi4d_build/fraglen
[ -e $W/tables/mine_$C.tsv ] || { echo "$C: no pool"; exit 0; }
n=$(($(wc -l < $W/tables/mine_$C.tsv) - 1))
echo "== $C"
[ -e $W/tables/d_table_$C.tsv ] && awk -F"\t" -v n=$n "NR>1{c[\$3]++} END{printf \"units %d  final %d  route B %d  route C %d  not final %d\n\", n, c[\"B\"]+c[\"C\"], c[\"B\"], c[\"C\"], n-c[\"B\"]-c[\"C\"]}" $W/tables/d_table_$C.tsv
cat $W/out/*.a[0-9].json 2>/dev/null | awk -v t=$(date -u -d "-1 hour" +%FT%TZ) "{s=\$0; sub(/.*\"status\":\"/,\"\",s); sub(/\".*/,\"\",s); a[s]++; f=\$0; sub(/.*\"finished_utc\":\"/,\"\",f); sub(/\".*/,\"\",f); if (f >= t) h[s]++} END{printf \"attempt records:\"; for (k in a) printf \" %s %d\", k, a[k]; printf \"   last hour:\"; for (k in h) printf \" %s %d\", k, h[k]; print \"\"}"
echo "queue $(wc -l < $W/state/queue.tsv) (due now $(awk -F"\t" -v t=$(date +%s) "\$3<=t" $W/state/queue.tsv | wc -l))  download throttle $(cat $W/state/throttle 2>/dev/null || echo 18)"
echo "reads on disk $(ls $W/reads 2>/dev/null | grep -c "fq.gz$") ($(du -sh $W/reads 2>/dev/null | cut -f1))  alignment queue $(cat $W/state/aq.tsv 2>/dev/null | wc -l)  alignment throttle $(cat $W/state/athrottle 2>/dev/null || echo 100)"
squeue -h -u $USER -n epi4d_fraglen_w,epi4d_fraglen_a,epi4d_fraglen_ctl,epi4d_fraglen_timebox -o "%F %j %t" | awk "{c[\$2\" \"\$3]++} END{for(k in c) print \"jobs\", k, c[k]}"
[ -e $W/state/PAUSED ] && echo "PAUSED: $(cat $W/state/PAUSED)"
tail -1 $W/state/ctl.log 2>/dev/null' 2>&1 | grep -v -E "^-+$|nodejs|deprecated|recommend|risk|There are messages|^$"
done
