#!/usr/bin/env bash
# Invoke from the package root. The input directory must contain only training data.
set -euo pipefail
umask 077
directory=$(realpath "$1")
shift
python=${TVAR_PYTHON:-python3}
time_bin=${TVAR_TIME:-/usr/bin/time}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for order in 1 6; do
  "$time_bin" -f 'wall_seconds=%e peak_rss_kib=%M' -o "$directory/p$order.resources" \
    "$python" scripts/fit-tvar-endpoint.py "$directory" "$order" "$@" \
    > "$directory/p$order.log" 2>&1 &
  fit_pid=$!
  trap 'kill "$fit_pid" 2>/dev/null || true' EXIT
  printf '%s\n' 'elapsed_seconds,gpu_util_percent,device_used_mib,device_total_mib' \
    > "$directory/p$order.gpu.csv"
  printf '%s\n' 'elapsed_seconds,pid,process_vram_mib' > "$directory/p$order.vram.csv"
  started=$SECONDS
  while kill -0 "$fit_pid" 2>/dev/null; do
    nvidia-smi --id=0 --query-gpu=utilization.gpu,memory.used,memory.total --format=csv,noheader,nounits \
      | awk -v t="$((SECONDS-started))" '{ print t "," $0 }' >> "$directory/p$order.gpu.csv"
    nvidia-smi --query-compute-apps=pid,used_gpu_memory --format=csv,noheader,nounits \
      | awk -v t="$((SECONDS-started))" 'NF >= 2 { print t "," $0 }' >> "$directory/p$order.vram.csv"
    sleep 1
  done
  if ! wait "$fit_pid"; then
    tail -25 "$directory/p$order.log" >&2
    exit 1
  fi
  trap - EXIT
  cat "$directory/p$order.resources"
done
