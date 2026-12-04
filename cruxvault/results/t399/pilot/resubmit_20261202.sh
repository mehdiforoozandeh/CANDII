#!/bin/zsh
# Resubmit the 12 failed preps (paired-end bam2ta bug; raw-BAM index on 2 DNase-seq BAMs), the
# builds that waited on them, the 2 PE-to-SE probes, and the ENCSR000AMH build (control-subsample
# OOM at 16G). Appends to jobids.txt. Run once.
set -euo pipefail
cd ${0:A:h}
typeset -A P
echo "# resubmit 2026-12-02 after prep fixes" >> jobids.txt
for e in ENCSR185OHN ENCSR409FGC ENCSR457NQR IHECRE00001002.Input ENCSR011CSR ENCSR975GZA \
         ENCSR558HTE ENCSR632VDU ENCSR946MAI ENCSR175OHT ENCSR006XED IHECRE00001002.H3K4me3; do
  P[$e]=$(./submit.sh prep $e 4 16G 1-00:00 | tail -1)
  echo "prep $e ${P[$e]}" >> jobids.txt
done
b() { local e=$1 m=$2 d=$3; local id=$(./submit.sh build $e 4 $m 1-00:00 "$d" | tail -1); echo "build $e $id $d" >> jobids.txt; }
b ENCSR011CSR 48G ${P[ENCSR011CSR]}:${P[ENCSR409FGC]}
b ENCSR975GZA 48G ${P[ENCSR975GZA]}:${P[ENCSR185OHN]}
b ENCSR558HTE 48G ${P[ENCSR558HTE]}:${P[ENCSR457NQR]}
b ENCSR632VDU 48G ${P[ENCSR632VDU]}
b ENCSR946MAI 48G ${P[ENCSR946MAI]}
b ENCSR175OHT 48G ${P[ENCSR175OHT]}
b ENCSR006XED 48G ${P[ENCSR006XED]}
b IHECRE00001002.H3K4me3 48G ${P[IHECRE00001002.H3K4me3]}:${P[IHECRE00001002.Input]}
b ENCSR185OHN 48G ${P[ENCSR185OHN]}:${P[ENCSR975GZA]}
b ENCSR409FGC 48G ${P[ENCSR409FGC]}:${P[ENCSR011CSR]}
b ENCSR457NQR 48G ${P[ENCSR457NQR]}:${P[ENCSR558HTE]}
b IHECRE00001002.Input 48G ${P[IHECRE00001002.Input]}:${P[IHECRE00001002.H3K4me3]}
b ENCSR000AMH 64G ""
for e in ENCSR011CSR ENCSR975GZA; do
  id=$(./submit.sh pe2se $e 8 32G 1-00:00 ${P[$e]} | tail -1); echo "pe2se $e $id ${P[$e]}" >> jobids.txt
done
sed -n '/# resubmit 2026-12-02/,$p' jobids.txt
