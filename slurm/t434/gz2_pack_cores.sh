#!/bin/bash
# t434 gz2 file-count relief, the LAST job of the gz2 chain: every core store of one source
# (<cores root>/<run>/<source>, 92 files) becomes ONE tar beside it, <source>.tar. A folder is
# removed only after its tar lists exactly the folder's files. Links (the 3-seed store) are skipped.
#   gz2_pack_cores.sh <cores root> [<cores root> ...]     roots under /scratch/mforooz/t434/gz2 only
# Unpack in January: cd <cores root>/<run> && tar -xf <source>.tar
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -u
echo "=== t434 gz2 pack cores job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
bad=0
for ROOT in "$@"; do
  case "$ROOT" in /scratch/mforooz/t434/gz2/cores|/scratch/mforooz/t434/gz2/cores3) ;; *) echo "refused: $ROOT" >&2; exit 2 ;; esac
  [ -d "$ROOT" ] || continue
  for D in "$ROOT"/*/*/; do
    D=${D%/}
    [ -d "$D" ] && [ ! -L "$D" ] || continue
    n=$(find "$D" -type f | wc -l)
    [ "$n" -gt 0 ] || continue
    T=$D.tar
    if tar -cf "$T.tmp" -C "$(dirname "$D")" "$(basename "$D")" && m=$(tar -tf "$T.tmp" | grep -vc '/$') && [ "$m" -eq "$n" ]; then
      mv "$T.tmp" "$T" && rm -rf -- "$D" && echo "packed $D: $n files -> $T"
    else
      rm -f "$T.tmp"; bad=$((bad + 1)); echo "KEPT $D: the tar did not verify" >&2
    fi
  done
done
echo "=== done $(date -u), $bad folders kept"
[ "$bad" = 0 ]
