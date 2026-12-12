#!/bin/bash
# Generator version 6, round 6 (t412 plan v6, builder C24r6): the round-5 default plus the fitted
# library field on DNase-seq and H3K4me1 (make_priors.py -> tools/t412/priors_v6_r6.json), at
# seeds 1, 6 and 11, each scored by QC v2; plus the measurement behind the repairs: the libvar fit
# on chr21 (libvar_job.sh) next to the chr8 fit of C16, summarized by enrich_summary.py.
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   0. measure libvar_chr21/{tracks.tsv,libvar_params.json} missing -> rsync from
#             v6_work/C24r6/libvar_chr21 (made by `sbatch libvar_job.sh` from
#             /project/compbio-lab/mfa76/t412/code_v6_C24r6); libvar_chr8/* from v6_work/C16/out
#             (the C16 fit); enrich.json missing -> `python3 enrich_summary.py > enrich.json`
#   1. sets   <set>/qc2.json, QC2.md, qc2_tracks.tsv, countmodel.json, effects.json
#             missing -> rsync from v6_work/C24r6b/<set> (the set made by
#             `export SETNAME=<set> LIBVAR=fitted SEED=<s>; sbatch arm_job.sh` from code_v6_C24r6;
#             its QC rerun with the v1 effects scorer by `export SETNAME=<set>; sbatch qc_job.sh`
#             from code_v6_C24r6b; Slurm jobs in QC2.md; the sets stay on Solar under
#             /project/compbio-lab/mfa76/t412/synth/<set>)
#   2. summary  qc2.json (the seed-1 default set's, with an "arms" block) and QC2.md: written by
#             `python3 summarize.py` (the Analysis section by hand); only checked here.
#   3. manifest MANIFEST.tsv      missing -> hash every output
#   4. check  always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C24r6
C16=/project/compbio-lab/mfa76/t412/v6_work/C16/out
QC=/project/compbio-lab/mfa76/t412/v6_work/C24r6b
SETS=(v6_r6 v6_r6_s6 v6_r6_s11)
OUTS=(arm_job.sh qc_job.sh libvar_job.sh make_priors.py enrich_summary.py summarize.py
      libvar_chr21/tracks.tsv libvar_chr21/libvar_params.json libvar_chr8/tracks.tsv
      libvar_chr8/libvar_params.json enrich.json QC2.md qc2.json)
for s in "${SETS[@]}"; do
  OUTS+=("$s/qc2.json" "$s/QC2.md" "$s/qc2_tracks.tsv" "$s/countmodel.json" "$s/effects.json")
done

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

pull() {  # pull <remote path> <local path>
  [ -s "$2" ] && return 0
  mkdir -p "$(dirname "$2")"
  local rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$1" "$2" || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $1 failed ($rc)" >&2; exit 1; }
  echo "  pulled $2"
}

# 0. measure
for f in tracks.tsv libvar_params.json; do
  pull "$SRC/libvar_chr21/$f" "libvar_chr21/$f"
  pull "$C16/$f" "libvar_chr8/$f"
done
[ -s enrich.json ] || python3 enrich_summary.py > enrich.json
echo "0 measure: have libvar_chr21, libvar_chr8, enrich.json"

# 1. sets
for s in "${SETS[@]}"; do
  for f in qc2.json QC2.md qc2_tracks.tsv; do pull "$QC/$s/qc2/$f" "$s/$f"; done
  pull "$QC/$s/countmodel.json" "$s/countmodel.json"
  pull "$QC/$s/effects/effects.json" "$s/effects.json"
done
echo "1 sets: have ${SETS[*]}"

# 2. summary
for f in QC2.md qc2.json; do
  [ -s "$f" ] || { echo "$f missing (python3 summarize.py writes it; or restore it from git)" >&2; exit 1; }
done
echo "2 summary: have QC2.md qc2.json"

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  got=$(sha "$path")
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
