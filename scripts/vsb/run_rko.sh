#!/usr/bin/env bash
# VS-B RKO-LIO default baseline runner on dev set (ParkingGarage1, Beltway1), 3 reps each.
# Adapted from scripts/rko/run_mech_matrix.sh without modifying the original.
# Runs on 9950x host using ws_rko/venv/bin/python3 through SLOT_MAX=4 scripts/common/slot.sh.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$REPO_ROOT"

MAX_JOBS="${MAX_JOBS:-2}"
if [ "$MAX_JOBS" -gt 4 ]; then
  echo "ERROR: MAX_JOBS must be <= 4" >&2
  exit 2
fi

SEQS=(ParkingGarage1 Beltway1)
REPS=(1 2 3)

run_one() {
  local seq="$1" rep="$2"
  local out_dir="$REPO_ROOT/outputs/vsb/rko_default_${seq}/rep${rep}"
  mkdir -p "$out_dir"
  if [ -f "$out_dir/run_meta.json" ] && [ -f "$out_dir/trajectory.tum" ]; then
    echo "[skip] rko_default_${seq}/rep${rep} already done"
    return 0
  fi
  echo "[queue] rko_default_${seq}/rep${rep} $(date +%H:%M:%S)"
  SLOT_MAX=4 "$REPO_ROOT/scripts/common/slot.sh" \
    "$REPO_ROOT/ws_rko/venv/bin/python3" \
    "$REPO_ROOT/scripts/rko/odyssey_rko.py" \
    --seq "$seq" \
    --out "$out_dir" \
    --max-expected-jerk 3.0 \
    --min-beta 200.0 \
    > "$out_dir/run.log" 2>&1
  echo "[done]  rko_default_${seq}/rep${rep} $(date +%H:%M:%S)"
}

pids=()
labels=()
active=0
failures=0

wait_one() {
  local pid="${pids[0]}"
  local lbl="${labels[0]}"
  pids=("${pids[@]:1}")
  labels=("${labels[@]:1}")
  if ! wait "$pid"; then
    echo "[FAIL] $lbl (pid=$pid)" >&2
    failures=$((failures + 1))
  fi
  active=$((active - 1))
}

for seq in "${SEQS[@]}"; do
  for rep in "${REPS[@]}"; do
    while [ "$active" -ge "$MAX_JOBS" ]; do
      wait_one
    done
    run_one "$seq" "$rep" &
    pids+=("$!")
    labels+=("rko_default_${seq}/rep${rep}")
    active=$((active + 1))
  done
done

while [ "$active" -gt 0 ]; do
  wait_one
done

echo "[summary] all 6 RKO-LIO jobs finished, failures=${failures} $(date +%H:%M:%S)"
exit "$failures"
