#!/bin/bash
# gaze3: public annotation downloads, straight to Solar, from primary sources. Logs url, date, bytes, sha256.
set -uo pipefail
D=/project/compbio-lab/mfa76/gaze3/annot/dl
UA="gaze3-research-script/1.0 (academic epigenome analysis; curl)"
L=/project/compbio-lab/mfa76/gaze3/annot/downloads.tsv
[ -f $L ] || printf 'file\turl\tdate_utc\tbytes\tsha256\thttp\n' > $L
get() { # name url
  local f=$D/$1
  if [ -s "$f" ]; then return; fi
  code=$(curl -sS -L -A "$UA" -o "$f.part" -w '%{http_code}' "$2") || code="curl_fail_$?"
  if [ "$code" = 200 ]; then mv "$f.part" "$f"; else rm -f "$f.part"; fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$(date -u +%FT%TZ)" "$(stat -c %s "$f" 2>/dev/null)" "$(sha256sum "$f" 2>/dev/null | cut -d' ' -f1)" "$code" >> $L
}
U=https://hgdownload.soe.ucsc.edu/goldenPath/hg38
get rmsk.txt.gz $U/database/rmsk.txt.gz
get cpgIslandExt.txt.gz $U/database/cpgIslandExt.txt.gz
get genomicSuperDups.txt.gz $U/database/genomicSuperDups.txt.gz
get wgEncodeGencodeBasicV44.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeBasicV44.txt.gz
get wgEncodeGencodeAttrsV44.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeAttrsV44.txt.gz
get JASPAR2024_CORE_vertebrates_nr_pfms_jaspar.txt https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt
get k36.umap.bed.gz https://bismap.hoffmanlab.org/raw/hg38/k36.umap.bed.gz
get GRCh38-cCREs.bed https://downloads.wenglab.org/V3/GRCh38-cCREs.bed
for c in chr21 chr19 chr8 chr10 chr1; do
  get $c.phastCons100way.wigFix.gz $U/phastCons100way/hg38.100way.phastCons/$c.phastCons100way.wigFix.gz
done
echo DONE >> $D/../download.done
