#!/bin/bash
cd /project
B="--dt-ms 2.0 --ext-roll-deg -0.1 --ext-pitch-deg 0.23 --ext-yaw-deg -0.2 --end-frame 2299"
run_vx() {
  local cond=$1 v=$2
  SLOT_MAX=4 /project/scripts/common/slot.sh python3 scripts/e2/run_e2_vx.py run --seq Beltway1 --condition $cond --data-mode real --map-pose-source gt --use-extrinsic $B --start-frame 300 --step 1 --seed 42 --threads 4 --filter-size-surf $v --filter-size-map $v > outputs/e2/Beltway1/$cond.log 2>&1
  echo EXIT $? >> outputs/e2/Beltway1/$cond.log
}
run_vx E3P_VX025 0.25 &
run_vx E3P_VX100 1.0 &
wait
echo VX_E2_DONE
