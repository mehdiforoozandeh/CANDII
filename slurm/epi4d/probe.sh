#!/bin/bash
# Epi4D cluster probes. Run as a job on a compute node, never on a login node.
#
#   probe.sh net <root> <cluster>   compute-node internet, runtime versions, download rate
#   probe.sh env <root> <cluster>   the environment that env_setup.sh made works
#
# net writes <root>/setup/probe_net.txt and <root>/setup/download_rate.tsv
#   (cluster, file, host, streams, bytes, seconds, MBps, http_codes). It exits 3 and prints
#   NO_INTERNET when neither www.encodeproject.org nor ihec-epigenomes.org answers.
#   The rate test: 3 distinct pilot files x 1, 4 and 8 parallel streams, each stream a curl of its own
#   byte range (offset 200 MB per stream) capped at SECS seconds; MBps = all bytes / wall seconds.
# env writes <root>/setup/probe_env.tsv (check, result, detail) and exits 1 when a check fails.
set -uo pipefail
MODE=${1:?usage: probe.sh net|env <root> <cluster>}
R=${2:?root}
CL=${3:?cluster}
mkdir -p "$R/setup"
echo "== probe $MODE cluster=$CL host=$(hostname) job=${SLURM_JOB_ID:-none} $(date -u +%FT%TZ)"

if [ "$MODE" = net ]; then
  SECS=25
  OFF=200000000
  FILES="ENCFF027HTR https://www.encodeproject.org/files/ENCFF027HTR/@@download/ENCFF027HTR.bam
ENCFF457VRT https://www.encodeproject.org/files/ENCFF457VRT/@@download/ENCFF457VRT.bam
IHECRE00001002.H3K4me3.noseq https://ihec-epigenomes.org/epiatlas/index/base_data/IHECRE00001002/H3K4me3/ihec.chipseq.ihec-chipseq-containerv1.1.4.IHECRE00001002.4.47bafce5-cf92-4589-82d6-1f8a597d67d2.noseq.bam"
  OUT="$R/setup/probe_net.txt"
  {
    echo "host	$(hostname)"
    echo "date	$(date -u +%FT%TZ)"
    echo "apptainer --version	$(apptainer --version 2>&1 | head -1)"
    echo "singularity --version	$(singularity --version 2>&1 | head -1)"
    if type module >/dev/null 2>&1; then
      echo "module avail	$(module -t avail apptainer singularity 2>&1 | grep -E '^(apptainer|singularity)/' | tr '\n' ' ')"
    fi
    ok=0
    for u in https://www.encodeproject.org/ https://ihec-epigenomes.org/; do
      r=$(curl -sS -o /dev/null -L --max-time 30 -w '%{http_code} %{time_total}s' "$u" 2>&1)
      echo "curl $u	$r"
      [[ "$r" == 2* || "$r" == 3* ]] && ok=$((ok + 1))
    done
    echo "sites_reachable	$ok/2"
  } | tee "$OUT"
  if ! grep -q $'^sites_reachable\t[12]/2' "$OUT"; then
    echo "NO_INTERNET on $(hostname)" | tee -a "$OUT"
    exit 3
  fi
  RATE="$R/setup/download_rate.tsv"
  printf 'cluster\tfile\thost\tstreams\tbytes\tseconds\tMBps\thttp_codes\n' > "$RATE.part"
  T=$(mktemp -d)
  while read -r name url; do
    host=$(echo "$url" | awk -F/ '{print $3}')
    for n in 1 4 8; do
      rm -f "$T"/s.*
      t0=$(date +%s.%N)
      for i in $(seq 0 $((n - 1))); do
        curl -sL --max-time "$SECS" -r "$((i * OFF))-" -o /dev/null \
          -w '%{size_download} %{http_code}\n' "$url" > "$T/s.$i" 2>/dev/null &
      done
      wait
      t1=$(date +%s.%N)
      cat "$T"/s.* | awk -v cl="$CL" -v f="$name" -v h="$host" -v n="$n" -v t0="$t0" -v t1="$t1" \
        '{b += $1; c = c (c ? "," : "") $2} END {dt = t1 - t0; printf "%s\t%s\t%s\t%d\t%d\t%.1f\t%.2f\t%s\n", cl, f, h, n, b, dt, b / dt / 1e6, c}' \
        | tee -a "$RATE.part"
    done
  done <<< "$FILES"
  rm -rf "$T"
  mv "$RATE.part" "$RATE"
  echo "== probe net done $(date -u +%FT%TZ)"
  exit 0
fi

if [ "$MODE" = env ]; then
  OUT="$R/setup/probe_env.tsv"
  printf 'check\tresult\tdetail\n' > "$OUT.part"
  chk() {  # name, command...
    local name=$1; shift
    local o rc d res=pass
    o=$("$@" 2>&1); rc=$?
    d=$(printf '%s\n' "$o" | tail -1 | tr '\t' ' ')
    [ "$rc" -eq 0 ] || res=fail
    printf '%s\t%s\t%s\n' "$name" "$res" "$d" | tee -a "$OUT.part"
  }
  [ -s "$R/env/epi4d_env.sh" ] || { echo "no $R/env/epi4d_env.sh; run env_setup.sh first" >&2; exit 1; }
  set +u; source "$R/env/epi4d_env.sh"; source "$CONDA_SH"; set -u
  chk runtime "$EPI4D_RT" --version
  chk sif_readable test -s "$SIF"
  chk image_filter_script sx which encode_task_filter.py
  chk image_spr_help sx encode_task_spr.py --help
  chk image_macs2 sx macs2 --version
  chk env_macs bash -c "set +u; source '$CONDA_SH'; conda activate '$ENV_MACS'; macs2 --version && samtools --version | head -1 && bedtools --version && command -v run_spp.R"
  chk env_counts bash -c "set +u; source '$CONDA_SH'; conda activate '$ENV_COUNTS'; python -c 'import sys,numpy,pandas,h5py,pyBigWig,scipy; print(sys.version.split()[0], numpy.__version__, pandas.__version__, h5py.__version__)'"
  chk chrsz_md5 bash -c "echo 'c95303fb77cc3e11d50e3c3a4b93b3fb  $CHRSZ' | md5sum -c -"
  chk umap_k36 gzip -t "$UMAP_K36"
  chk umap_k50 gzip -t "$UMAP_K50"
  chk task_hashes test -s "$R/env/task_script_hashes.tsv"
  chk root_writable bash -c "touch '$R/store/.probe' && rm -f '$R/store/.probe'"
  mv "$OUT.part" "$OUT"
  nfail=$(awk -F'\t' 'NR>1 && $2!="pass"' "$OUT" | wc -l | tr -d ' ')
  echo "== probe env done: $nfail failed $(date -u +%FT%TZ)"
  [ "$nfail" -eq 0 ] || exit 1
  exit 0
fi

echo "unknown mode $MODE" >&2
exit 2
