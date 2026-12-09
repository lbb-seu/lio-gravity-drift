#!/usr/bin/env bash
set -Eeuo pipefail
cd /home/lbb/container_home/lio
for sequence in quad-easy quad-medium quad-hard; do
  bash scripts/fastlio2/run.sh "$sequence" --profile os0-near 2>&1 | tee "work/fastlio2/$sequence-os0-near.log"
  near_run=$(python3 -c 'import pathlib,sys; print(sorted(pathlib.Path("results/fastlio2").glob("*"+sys.argv[1]+"-os0-near"))[-1].name)' "$sequence")
  docker exec lio-lab python3 /workspace/scripts/fastlio2/summarize.py "/workspace/results/fastlio2/$near_run" > "work/fastlio2/$sequence-os0-near-validation.log" 2>&1
done
