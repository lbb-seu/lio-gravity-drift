#!/bin/bash
# IEV2-A4: short Beltway1 trace run (first N scans) with IEV2_TRACE=1; no GT used.
set -e
N=${1:-12}
OUT=/project/outputs/ie_v2/smoke/trace_addc
mkdir -p $OUT
python3 - <<PY
import yaml
c=yaml.safe_load(open('/project/configs/ie_v2/iev2.yaml'))
c['ie']['diag_log_file']='$OUT/ie_diag.csv'
open('$OUT/trace_bw1.yaml','w').write(yaml.safe_dump(c,sort_keys=False))
PY
source /project/ws_iev2/devel/setup.bash
export IEV2_TRACE=1 OMP_NUM_THREADS=4
python3 /project/scripts/offline/run_odyssey_offline.py --offline --algo fastlio2 --seq Beltway1 --imu m300 \
  --data-dir /mnt/sata/datasets/odyssey --port 13341 --max-scans $N --out $OUT --config $OUT/trace_bw1.yaml \
  --launch /project/configs/odyssey/fastlio2_odyssey.launch > $OUT/runner.log 2>&1
grep IEV2_TRACE $OUT/fastlio2.log | wc -l
