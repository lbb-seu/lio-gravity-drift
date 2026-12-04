#!/bin/bash
# Highway batch: strictly sequential, frozen configs (no tuning on these sequences).
# Usage inside lio-lab container: bash /workspace/work/paper-highway/run_highway.sh
set -u
W=/workspace/work; S=$W/paper-odyssey/scripts; R=$W/paper-highway/runs; D=/mnt/sata/datasets/odyssey
mkdir -p $R
memgate() { while [ $(awk "/MemAvailable/{print int(\$2/1024)}" /proc/meminfo) -lt 6000 ]; do echo "[MEM] waiting"; sleep 30; done; echo "[MEM] MemAvailable=$(awk "/MemAvailable/{print int(\$2/1024)}" /proc/meminfo) MiB"; }
ev() { python3 $S/eval_odyssey.py --seq-dir $D/$1 --run-dir $2 --algo $3 > $2/eval.json 2> $2/eval.err && echo "  eval ok" || echo "  EVAL FAILED"; }
for seq in Highway1 HighwayTunnel2; do
  echo "=== $seq KISS-ICP $(date)"; memgate; o=$R/${seq}_kissicp
  [ -f $o/eval.json ] || { python3 $S/run_odyssey_kissicp.py --seq $seq --out $o > $R/${seq}_kissicp.log 2>&1 && ev $seq $o kiss-icp; }
  echo "=== $seq FAST-LIO2 baseline $(date)"; memgate; o=$R/${seq}_fastlio2_m300
  [ -f $o/eval.json ] || { ( source /opt/ros/noetic/setup.bash; source /workspace/algorithms/fastlio2-covariance/devel/setup.bash
      python3 $S/run_odyssey_ros.py --algo fastlio2 --seq $seq --imu m300 --port 11371 --rate 1.3 --out $o ) > $R/${seq}_fastlio2.log 2>&1 && ev $seq $o fastlio2; }
  echo "=== $seq VAG-FL2 frozen v2_lam050 $(date)"; memgate; o=$R/${seq}_vag_v2_lam050
  [ -f $o/eval.json ] || { ( source /opt/ros/noetic/setup.bash; source $W/paper-online/ws/devel/setup.bash
      python3 $S/run_odyssey_ros.py --algo fastlio2 --seq $seq --imu m300 --port 11372 --rate 1.3 --config $W/paper-online/configs/vag_v2_lam050.yaml --out $o ) > $R/${seq}_vag.log 2>&1 && ev $seq $o fastlio2; }
  echo "=== $seq Auto-VAG-FL2 $(date)"; memgate; o=$R/${seq}_vag_auto
  [ -f $o/eval.json ] || { ( source /opt/ros/noetic/setup.bash; source $W/paper-online/ws/devel/setup.bash
      python3 $S/run_odyssey_ros.py --algo fastlio2 --seq $seq --imu m300 --port 11373 --rate 1.3 --config $W/paper-online/configs/vag_auto_odyssey.yaml --out $o ) > $R/${seq}_vag_auto.log 2>&1 && ev $seq $o fastlio2; }
  echo "[LEFTOVER fastlio_mapping] $(pgrep -x fastlio_mapping | wc -l)"
done
echo ALL_DONE $(date)
