#!/usr/bin/env bash
set -Eeuo pipefail
cd /home/lbb/container_home/lio
while pgrep -f '^python3 /workspace/scripts/fastlio2/run.py' >/dev/null; do sleep 5; done
docker exec lio-lab bash -lc 'source /opt/ros/noetic/setup.bash; python3 /workspace/scripts/fastlio2/inspect_ranges.py'
bash scripts/fastlio2/run.sh stairs --profile os0-near 2>&1 | tee work/fastlio2/stairs-os0-near.log
near_run=$(python3 -c 'import pathlib; print(sorted(pathlib.Path("results/fastlio2").glob("*stairs-os0-near"))[-1].name)')
docker exec lio-lab python3 /workspace/scripts/fastlio2/summarize.py "/workspace/results/fastlio2/$near_run" > work/fastlio2/stairs-os0-near-validation.log 2>&1
