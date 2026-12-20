#!/bin/bash
# Step E status: done / failed / running counts of measurements and units on Nibi and Solar.
#   tools/epi4d_build/status_encode.sh
for spec in "fir:/scratch/mforooz/epi4d_build/encode:mforooz" "fir_p2:/scratch/mforooz/epi4d_build/encode/p2:mforooz" "nibi:/scratch/mforooz/epi4d_build/encode:mforooz" "solar:/project/compbio-lab/mfa76/epi4d_build/encode:mfa76"; do
  IFS=: read -r CL ROOT USR <<<"$spec"
  ssh -o BatchMode=yes -o ConnectTimeout=20 "${CL%_p2}" 2>/dev/null "
    S=$ROOT/status
    md=\$(ls \$S 2>/dev/null | grep -v '\.prep\.' | grep -c '\.done$'); mf=\$(ls \$S 2>/dev/null | grep -v '\.prep\.' | grep -c '\.fail$')
    ud=\$(ls \$S/units 2>/dev/null | grep -c '\.done$'); uf=\$(ls \$S/units 2>/dev/null | grep -c '\.fail$')
    run=\$(squeue -u $USR -h -t R -o %j | grep -c '^epi4d_enc'); pen=\$(squeue -u $USR -h -t PD -r -o %j | grep -c '^epi4d_enc')
    echo \"$CL measurements done \$md failed \$mf | units done \$ud failed \$uf | tasks running \$run pending \$pen | store \$(du -sh $ROOT/store 2>/dev/null | cut -f1)\"
  " || echo "$CL unreachable (exit $?)"
done
echo "second pass (fir_p2): $(($(wc -l < "$(git rev-parse --show-toplevel)/configs/epi4d_build/encode/units_p2.tsv")-1)) units; phase B controls wait for their users: tools/epi4d_build/phaseb_encode.sh"
echo "build list: $(($(wc -l < "$(git rev-parse --show-toplevel)/configs/epi4d_build/encode/catalogue/measurements.tsv")-1)) buildable measurements, $(($(wc -l < "$(git rev-parse --show-toplevel)/configs/epi4d_build/encode/units.tsv")-1)) units"
