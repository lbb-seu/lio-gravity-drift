#!/usr/bin/env bash
# Boreas-RT smoke run (frozen Odyssey parameters, no tuning; ADR-0002): FAST-LIO2, VAG, KISS-ICP, RKO-LIO + eval.
# Usage (host): scripts/boreas/run_smoke.sh <seq> <max_scans|0> <out_root> [rate]
# Every run goes through scripts/common/slot.sh; ROS ports 11600-11601 (Step 1 uses 11400-11499).
set -u
seq=$1; max=$2; out=$3; rate=${4:-1.0}
R=/home/lbb/container_home/lio-gravity-drift
V=/mnt/sata/datasets/boreas-rt-view
mkdir -p "$R/$out"
ros() {  # name ws_setup config port
  docker exec lio-lab /project/scripts/common/slot.sh bash -lc "source /opt/ros/noetic/setup.bash; source $2; \
    python3 /project/scripts/odyssey/run_odyssey_ros.py --algo fastlio2 --seq $seq --imu m300 --port $4 --rate $rate \
    --max-scans $max --data-dir $V --out /project/$out/$1 --config /project/configs/boreas/$3 \
    --launch /project/configs/odyssey/fastlio2_odyssey.launch --player /project/scripts/odyssey/odyssey_player.py \
    && python3 /project/scripts/odyssey/eval_odyssey.py --seq-dir $V/$seq --run-dir /project/$out/$1 --algo fastlio2" \
    > "$R/$out/$1.runner.log" 2>&1
  echo "$1 rc=$?"
}
ros fastlio2 /workspace/algorithms/fastlio2-covariance/devel/setup.bash fastlio2_boreas.yaml 11600 &
ros vag /project/ws/devel/setup.bash vag_v2_lam050_boreas.yaml 11601 &
docker exec lio-lab /project/scripts/common/slot.sh bash -lc "source /workspace/algorithms/kiss-icp/venv/bin/activate; \
  python3 /project/scripts/odyssey/run_odyssey_kissicp.py --seq $seq --data-dir $V --max-scans $max --out /project/$out/kiss-icp \
  && deactivate && python3 /project/scripts/odyssey/eval_odyssey.py --seq-dir $V/$seq --run-dir /project/$out/kiss-icp --algo kiss-icp" \
  > "$R/$out/kiss-icp.runner.log" 2>&1 && echo "kiss-icp rc=0" || echo "kiss-icp rc=$?" &
( cd "$R" && ./scripts/common/slot.sh ./ws_rko/venv/bin/python ./scripts/rko/odyssey_rko.py --seq $seq --data-dir $V \
  --max-scans $max --out "$out/rko-lio" && docker exec lio-lab python3 /project/scripts/odyssey/eval_odyssey.py \
  --seq-dir $V/$seq --run-dir /project/$out/rko-lio --algo rko-lio ) > "$R/$out/rko-lio.runner.log" 2>&1 \
  && echo "rko-lio rc=0" || echo "rko-lio rc=$?" &
wait
echo SMOKE_DONE
