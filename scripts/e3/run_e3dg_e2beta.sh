#!/bin/bash
# E3+ DG(a): E2-beta runs using LIO's own poses (C0, CONE_p015, CONE_m015) on Beltway1 and ParkingGarage1.
# Two concurrent E2 tasks max, 4 threads each, via SLOT_MAX=4 slot.sh.
cd /project
B="--dt-ms 2.0 --ext-roll-deg -0.1 --ext-pitch-deg 0.23 --ext-yaw-deg -0.2 --end-frame 2299"
P="--dt-ms 4.0 --ext-roll-deg 0.0 --ext-pitch-deg 0.25 --ext-yaw-deg -0.2 --end-frame 2237"
run() {
  local seq=$1 cond=$2 states=$3; shift 3
  SLOT_MAX=4 /project/scripts/common/slot.sh python3 scripts/e2/run_e2_dg_v2.py run \
    --seq $seq --condition $cond --data-mode real --map-pose-source lio \
    --lio-states "$states" --use-extrinsic "$@" --start-frame 300 --step 1 --seed 42 --threads 4 \
    > outputs/e2/$seq/$cond.log 2>&1
  echo "EXIT $?" >> outputs/e2/$seq/$cond.log
}
t0=$(date +%s)
(
  run Beltway1 E3DG_LIO_C0 /project/outputs/e3/C0/Beltway1/rep1/states.csv $B
  run Beltway1 E3DG_LIO_CONE_p015 /project/outputs/e3/CONE_p015/Beltway1/rep1/states.csv $B --cone-delta-deg 0.15
  run ParkingGarage1 E3DG_LIO_C0 /project/outputs/e3/C0/ParkingGarage1/rep1/states.csv $P
) &
(
  run Beltway1 E3DG_LIO_CONE_m015 /project/outputs/e3/CONE_m015/Beltway1/rep1/states.csv $B --cone-delta-deg -0.15
  run ParkingGarage1 E3DG_LIO_CONE_p015 /project/outputs/e3/CONE_p015/ParkingGarage1/rep1/states.csv $P --cone-delta-deg 0.15
  run ParkingGarage1 E3DG_LIO_CONE_m015 /project/outputs/e3/CONE_m015/ParkingGarage1/rep1/states.csv $P --cone-delta-deg -0.15
) &
wait
t1=$(date +%s)
echo "ALLDONE wall_s=$((t1 - t0))"
