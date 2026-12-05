#!/usr/bin/env bash
set -euo pipefail
COMMON=(
  --seq Beltway1
  --map-pose-source gt
  --use-extrinsic
  --dt-ms 10.0
  --ext-roll-deg -0.30
  --ext-pitch-deg 0.28
  --ext-yaw-deg -0.15
  --start-frame 1000
  --end-frame 1995
  --step 5
  --seed 42
  --threads 8
)
python3 /project/scripts/e2/run_e2.py run --condition M_GT_smoke_v3 --data-mode real "${COMMON[@]}"
python3 /project/scripts/e2/run_e2.py run --condition CTRL_SYN_smoke_v3 --data-mode ctrl_syn "${COMMON[@]}"
python3 /project/scripts/e2/run_e2.py run --condition CTRL_POS_002_smoke_v3 --data-mode ctrl_pos_002 "${COMMON[@]}"
python3 /project/scripts/e2/run_e2.py run --condition CTRL_POS_005_smoke_v3 --data-mode ctrl_pos_005 "${COMMON[@]}"
