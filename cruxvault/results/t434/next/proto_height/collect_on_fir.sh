R=/scratch/mforooz/t434/proto/height; module load StdEnv/2023 python/3.11 >/dev/null 2>&1
dirs() { o=""; for d in $1/*; do [ -n "$(ls $d 2>/dev/null)" ] && o="$o,$(basename $d)=$d"; done; echo ${o#,}; }
python3 $R/code/proto_height.py collect --dirs $(dirs $R/cs_arm) --out $R/arms.tsv
python3 $R/code/proto_height.py collect --dirs $(dirs $R/cs_guard) --out $R/guard.tsv
python3 $R/code/proto_height.py collect --dirs $(dirs $R/cs_guard21) --out $R/guard21.tsv
python3 $R/code/proto_height.py collect --dirs $(dirs $R/cs_sweep) --out $R/sweep.tsv
python3 $R/code/proto_height.py collect --dirs ref=$R/cs_ref21 --out $R/ref21.tsv
[ -d $R/cs_widen ] && python3 $R/code/proto_height.py collect --dirs val=$R/cs_val,expo=$R/cs2_train,widen=$R/cs_widen --out $R/final.tsv
[ -d $R/cs_ref21D ] && python3 $R/code/proto_height.py collect --dirs ref=$R/cs_ref21D --out $R/ref21D.tsv
[ -d $R/cs_valown ] && python3 $R/code/proto_height.py collect --dirs own=$R/cs_valown --out $R/valown.tsv
