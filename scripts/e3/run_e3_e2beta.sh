#!/bin/bash
# E3 E2-beta runs (B: max-range, D: cone, L: map tilt). Two at a time, 4 threads each, via slot.sh.
cd /project
B="--dt-ms 2.0 --ext-roll-deg -0.1 --ext-pitch-deg 0.23 --ext-yaw-deg -0.2 --end-frame 2299"
P="--dt-ms 4.0 --ext-roll-deg 0.0 --ext-pitch-deg 0.25 --ext-yaw-deg -0.2 --end-frame 2237"
run() { local seq=$1 cond=$2 step=$3; shift 3
  SLOT_MAX=4 /project/scripts/common/slot.sh python3 scripts/e2/run_e2.py run --seq $seq --condition $cond --data-mode real --map-pose-source gt \
    --use-extrinsic "$@" --start-frame 300 --step $step --seed 42 --threads 4 > outputs/e2/$seq/$cond.log 2>&1; echo EXIT $? >> outputs/e2/$seq/$cond.log; }
( run Beltway1 E3B_MR25 1 $B --max-range 25; run Beltway1 E3B_MR70 1 $B --max-range 70; run Beltway1 E3D_CONE_p015 1 $B --cone-delta-deg 0.15; run Beltway1 E3L_TILT 5 $B --map-tilt-deg 0 1.0; run ParkingGarage1 E3L_TILT 5 $P --map-tilt-deg 0 1.0 ) &
( run Beltway1 E3B_MR40 1 $B --max-range 40; run Beltway1 E3D_CONE_m015 1 $B --cone-delta-deg -0.15; run ParkingGarage1 E3D_CONE_p015 1 $P --cone-delta-deg 0.15; run ParkingGarage1 E3D_CONE_m015 1 $P --cone-delta-deg -0.15 ) &
wait; echo ALLDONE
