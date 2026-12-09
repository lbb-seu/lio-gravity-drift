#!/usr/bin/env bash
set -Eeuo pipefail
cd /home/lbb/container_home/lio
while pgrep -f '^python3 /workspace/scripts/fastlio2/run.py quad-easy$' >/dev/null; do sleep 5; done
for sequence in stairs quad-medium quad-hard; do
  bash scripts/fastlio2/run.sh "$sequence" 2>&1 | tee "work/fastlio2/$sequence.log"
done
