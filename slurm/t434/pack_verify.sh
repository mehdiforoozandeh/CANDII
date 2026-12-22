#!/bin/bash
# t434 file-count relief: pack one folder of /scratch/mforooz/t434 into ONE tar and verify it.
# Removes nothing. Usage: pack2.sh <mode> <relative folder> <tar name>
#   pack    create the tar, then verify        verify   verify an existing tar
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
#SBATCH --time=8:00:00
set -u
MODE=$1; D=$2; NAME=$3
ROOT=/scratch/mforooz/t434
T=$ROOT/_packed/$NAME.tar
RES=$ROOT/_packed/verify/$NAME.result
W=${SLURM_TMPDIR:-/tmp}/v_$NAME
mkdir -p $ROOT/_packed/verify "$W"
cd $ROOT || exit 1
fail() { echo "FAIL $D $*" | tee "$RES"; exit 1; }
find "$D" | LC_ALL=C sort > "$W/dir.txt"
n=$(wc -l < "$W/dir.txt")
if [ "$MODE" = pack ]; then
  [ -e "$T" ] && fail "tar exists"
  tar -cf "$T" "$D" || fail "tar create"
fi
tar -tf "$T" > "$W/tar_raw.txt" || fail "tar -tf did not read to the end"
sed 's#/$##' "$W/tar_raw.txt" | LC_ALL=C sort > "$W/tar.txt"
m=$(wc -l < "$W/tar.txt")
[ "$m" -eq "$n" ] || fail "count dir=$n tar=$m"
cmp -s "$W/dir.txt" "$W/tar.txt" || fail "name lists differ"
find "$D" -type f | shuf -n 50 > "$W/sample.txt"
s=$(wc -l < "$W/sample.txt")
mkdir -p "$W/x"
tar -xf "$T" -C "$W/x" --verbatim-files-from -T "$W/sample.txt" || fail "sample extract"
bad=0
while IFS= read -r f; do
  a=$(md5sum < "$ROOT/$f" | cut -d" " -f1); b=$(md5sum < "$W/x/$f" | cut -d" " -f1)
  [ "$a" = "$b" ] || { bad=$((bad+1)); echo "MD5DIFF $f"; }
done < "$W/sample.txt"
[ "$bad" -eq 0 ] || fail "md5 mismatches=$bad of $s"
echo "VERIFIED $D entries=$n tar_entries=$m md5_sample=$s/$s tar=$T bytes=$(stat -c %s "$T") $(date '+%F %T')" | tee "$RES"
