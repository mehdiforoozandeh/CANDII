#!/bin/bash
# Per-track ledger of the ENCODE-DCC redo (225 G_ units): unit assay layout state input_state output_path note.
# DNase states come from the holiday leader (encode_redo/ledger.d/); ATAC-seq units wait for January (L59).
# Rerun any time: bash redo_ledger.sh > encode_redo/LEDGER.tsv
R=/scratch/mforooz/epi4d_build/encode_redo
printf 'unit\tassay\tlayout\tstate\tinput_state\toutput_path\tnote\n'
while IFS=$'\t' read -r u route srx assay band lay rest; do
  if [ -f $R/in/$u/fetch.ok ]; then inp=fetched; elif [ -f $R/in/$u/fetch.failed ] || grep -qx $u $R/meta/need_download.txt; then inp=missing; else inp=linked_sra; fi
  [ "$inp" = linked_sra ] && ! ls $R/in/$u/*.sra >/dev/null 2>&1 && inp=missing
  out=""; note=""
  if [ "$assay" = DNase-seq ]; then
    if [ -f $R/dnase/final/$u/done.ok ]; then st=done; out=$R/dnase/final/$u
    elif [ -f $R/ledger.d/$u.tsv ]; then st=$(cut -f2 $R/ledger.d/$u.tsv); out=$(cut -f4 $R/ledger.d/$u.tsv); note=$(cut -f5 $R/ledger.d/$u.tsv)
    elif grep -q "^$u"$'\t' $R/dnase/not_runnable.tsv; then st=not_runnable; note=$(grep "^$u"$'\t' $R/dnase/not_runnable.tsv | cut -f2)
    else st=queued_holiday; fi
  else st=january_atac; note="no ATAC pilot before the block (L59)"; fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$u" "$assay" "$lay" "$st" "$inp" "$out" "$note"
done < $R/meta/g_units.tsv
