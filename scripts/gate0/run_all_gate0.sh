#!/usr/bin/env bash
set -Euo pipefail

source /opt/ros/noetic/setup.bash
source /workspace/algorithms/fastlio2-covariance/devel/setup.bash

export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1

ORCH="/workspace/work/paper-gate0/orchestrator"
FL_DIR="/workspace/work/paper-gate0/fastlio2-ablations"
rm -rf "$FL_DIR/runs"
mkdir -p "$FL_DIR/runs" "$ORCH/logs"
rm -f "$ORCH/all_done.flag"

echo "[orchestrator] Launching 5 FAST-LIO2 1x ablations in parallel at $(date -Is)"

python3 "$FL_DIR/run_single.py" \
  --name exp_E \
  --config "$FL_DIR/configs/exp_E_extrinsic_est.yaml" \
  --port 11341 \
  --out "$FL_DIR/runs/exp_E" \
  --rate 1.0 \
  --expect-extrinsic-est true \
  --expect-time-offset 0.0 \
  > "$ORCH/logs/exp_E.log" 2>&1 &
PID_E=$!

python3 "$FL_DIR/run_single.py" \
  --name exp_T_neg \
  --config "$FL_DIR/configs/exp_T_neg_m003.yaml" \
  --port 11342 \
  --out "$FL_DIR/runs/exp_T_neg" \
  --rate 1.0 \
  --expect-extrinsic-est false \
  --expect-time-offset -0.03 \
  > "$ORCH/logs/exp_T_neg.log" 2>&1 &
PID_TNEG=$!

python3 "$FL_DIR/run_single.py" \
  --name exp_T_pos \
  --config "$FL_DIR/configs/exp_T_pos_p003.yaml" \
  --port 11343 \
  --out "$FL_DIR/runs/exp_T_pos" \
  --rate 1.0 \
  --expect-extrinsic-est false \
  --expect-time-offset 0.03 \
  > "$ORCH/logs/exp_T_pos.log" 2>&1 &
PID_TPOS=$!

python3 "$FL_DIR/run_single.py" \
  --name exp_V1 \
  --config "$FL_DIR/configs/baseline_ref.yaml" \
  --launch "$ORCH/bunker_voxel1m.launch" \
  --port 11344 \
  --out "$FL_DIR/runs/exp_V1" \
  --rate 1.0 \
  --expect-extrinsic-est false \
  --expect-time-offset 0.0 \
  > "$ORCH/logs/exp_V1.log" 2>&1 &
PID_V1=$!

python3 "$FL_DIR/run_single.py" \
  --name exp_B1 \
  --config "$ORCH/exp_B1_blind1m.yaml" \
  --port 11345 \
  --out "$FL_DIR/runs/exp_B1" \
  --rate 1.0 \
  --expect-extrinsic-est false \
  --expect-time-offset 0.0 \
  > "$ORCH/logs/exp_B1.log" 2>&1 &
PID_B1=$!

sleep 6
echo "[orchestrator] 6s startup check:"
head -n 5 "$ORCH"/logs/exp_*.log || true

wait $PID_E; EC_E=$?
wait $PID_TNEG; EC_TNEG=$?
wait $PID_TPOS; EC_TPOS=$?
wait $PID_V1; EC_V1=$?
wait $PID_B1; EC_B1=$?
echo "[orchestrator] FAST-LIO2 runs done: E=$EC_E Tneg=$EC_TNEG Tpos=$EC_TPOS V1=$EC_V1 B1=$EC_B1"

python3 "$ORCH/eval_all_fastlio.py" | tee "$ORCH/logs/eval_fastlio.log"
EC_EVAL=${PIPESTATUS[0]}
echo "E=$EC_E Tneg=$EC_TNEG Tpos=$EC_TPOS V1=$EC_V1 B1=$EC_B1 eval=$EC_EVAL finished_at=$(date -Is)" > "$ORCH/all_done.flag"
echo "[orchestrator] ALL DONE at $(date -Is)"
