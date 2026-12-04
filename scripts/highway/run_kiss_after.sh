#!/bin/bash
# Waits for run_highway.sh to finish, then runs KISS-ICP (needs its own venv) sequentially.
set -u
W=/workspace/work; S=$W/paper-odyssey/scripts; R=$W/paper-highway/runs; D=/mnt/sata/datasets/odyssey
until grep -q ALL_DONE $W/paper-highway/batch.log; do sleep 60; done
for seq in Highway1 HighwayTunnel2; do
  o=$R/${seq}_kissicp; rm -rf $o; echo "=== $seq KISS-ICP $(date)"
  /workspace/algorithms/kiss-icp/venv/bin/python $S/run_odyssey_kissicp.py --seq $seq --out $o > $R/${seq}_kissicp.log 2>&1 \
    && python3 $S/eval_odyssey.py --seq-dir $D/$seq --run-dir $o --algo kiss-icp > $o/eval.json 2> $o/eval.err && echo "  eval ok" || echo "  FAILED"
done
echo KISS_DONE $(date)
