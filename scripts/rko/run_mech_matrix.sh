#!/usr/bin/env bash
# RKO-LIO mechanism test matrix on dev set (Beltway1, ParkingGarage1) only (ADR-0001).
# Runs 9 configs x 2 sequences = 18 runs via global slot gate scripts/common/slot.sh.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$REPO_ROOT"

MAX_JOBS="${MAX_JOBS:-3}"
if [ "$MAX_JOBS" -gt 4 ]; then
  echo "ERROR: MAX_JOBS must be <= 4" >&2
  exit 2
fi

SEQS=(Beltway1 ParkingGarage1)
# Format: cfg_name:max_expected_jerk:min_beta
CONFIGS=(
  "A_default:3.0:200.0"
  "B_nobeta:3.0:-1.0"
  "C_jerk_0p3:0.3:200.0"
  "C_jerk_0p03:0.03:200.0"
  "C_jerk_0p003:0.003:200.0"
  "C_jerk_1e-5:1e-5:200.0"
  "D_beta_50:3.0:50.0"
  "D_beta_20:3.0:20.0"
  "E_jerk_1e-5_beta_50:1e-5:50.0"
)

run_one() {
  local cfg="$1" jerk="$2" beta="$3" seq="$4"
  local out_dir="$REPO_ROOT/outputs/rko_mech/${cfg}/${seq}"
  mkdir -p "$out_dir"
  if [ -f "$out_dir/run_meta.json" ]; then
    echo "[skip] ${cfg}/${seq} already has run_meta.json"
    return 0
  fi
  echo "[queue] ${cfg}/${seq} (jerk=${jerk}, min_beta=${beta}) $(date +%H:%M:%S)"
  "$REPO_ROOT/scripts/common/slot.sh" \
    "$REPO_ROOT/ws_rko/venv/bin/python3" \
    "$REPO_ROOT/scripts/rko/odyssey_rko.py" \
    --seq "$seq" \
    --out "$out_dir" \
    --max-expected-jerk "$jerk" \
    --min-beta "$beta" \
    > "$out_dir/run.log" 2>&1
  echo "[done]  ${cfg}/${seq} $(date +%H:%M:%S)"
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

for spec in "${CONFIGS[@]}"; do
  IFS=: read -r cfg jerk beta <<< "$spec"
  for seq in "${SEQS[@]}"; do
    while [ "$active" -ge "$MAX_JOBS" ]; do
      wait_one
    done
    run_one "$cfg" "$jerk" "$beta" "$seq" &
    pids+=("$!")
    labels+=("${cfg}/${seq}")
    active=$((active + 1))
  done
done

while [ "$active" -gt 0 ]; do
  wait_one
done

echo "[summary] all 18 jobs finished, failures=${failures} $(date +%H:%M:%S)"
exit "$failures"
