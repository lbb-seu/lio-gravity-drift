#!/bin/bash
cd /project
B="--dt-ms 2.0 --ext-roll-deg -0.1 --ext-pitch-deg 0.23 --ext-yaw-deg -0.2 --end-frame 2299"
run_mu() {
  local cond=$1 d=$2
  SLOT_MAX=4 /project/scripts/common/slot.sh python3 scripts/e2/run_e2.py run --seq Beltway1 --condition $cond --data-mode real --map-pose-source gt --use-extrinsic $B --start-frame 300 --step 5 --seed 42 --threads 4 --cone-delta-deg $d > outputs/e2/Beltway1/$cond.log 2>&1
  echo EXIT $? >> outputs/e2/Beltway1/$cond.log
}
( run_mu E3P_MU_c005 0.05; run_mu E3P_MU_c020 0.20 ) &
( run_mu E3P_MU_c010 0.10 ) &
wait
echo MU_E2_DONE
