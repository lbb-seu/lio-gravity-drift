#!/bin/bash
# G4/G7 real-data ablations (v6). Usage inside container. Each job through slot.sh.
cd /project
declare -A ARGS=( [Beltway1]="--dt-ms 2.0 --ext-roll-deg -0.1 --ext-pitch-deg 0.23 --ext-yaw-deg -0.2 --end-frame 2299"
                  [ParkingGarage1]="--dt-ms 4.0 --ext-roll-deg 0.0 --ext-pitch-deg 0.25 --ext-yaw-deg -0.2 --end-frame 2237" )
declare -A SW=( [FREEZE]="--freeze-normals" [CORNER]="--corner-filter" [IH]="--intra-half-maps" [V025]="--filter-size-map 0.25" [ST]="--shared-translation" )
for s in Beltway1 ParkingGarage1; do for k in FREEZE CORNER IH V025 ST; do
  ( SLOT_MAX=4 /project/scripts/common/slot.sh python3 scripts/e2/run_e2.py run --seq $s --condition M_GT_${k}_v6 --data-mode real --map-pose-source gt \
      --use-extrinsic ${ARGS[$s]} ${SW[$k]} --start-frame 300 --step 5 --seed 42 --threads 8 > outputs/e2/$s/g4_${k}.log 2>&1; echo EXIT $? >> outputs/e2/$s/g4_${k}.log ) &
  sleep 2
done; done; wait; echo ALLDONE
