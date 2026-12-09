#!/usr/bin/env bash
set -euo pipefail
seq=$1
port=$2
out_dir=$3
source /opt/ros/noetic/setup.bash
source /project/ws_iev2/devel/setup.bash
pkg=$(rospack find fast_lio)
if [ "$pkg" != "/project/ws_iev2/src/FAST_LIO" ]; then
  echo "rospack mismatch: $pkg" >&2
  exit 1
fi
exec python3 /project/scripts/offline/run_odyssey_offline.py   --algo fastlio2   --seq "$seq"   --imu m300   --data-dir /mnt/sata/datasets/boreas-rt-view   --port "$port"   --out "$out_dir"   --config /project/outputs/blind/prep/boreas/_configs/c0_boreas_stage0.yaml   --launch /project/configs/odyssey/fastlio2_odyssey.launch   --offline   --pump /project/scripts/offline/bag_pump.py   --max-scans 600
