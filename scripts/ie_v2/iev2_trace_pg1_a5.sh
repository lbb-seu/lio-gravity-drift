#!/bin/bash
# IEV2-A5: short ParkingGarage1 warm-start trace run (first N scans) with IEV2_TRACE=1; no GT used.
set -e
N=${1:-12}
OUT=/project/outputs/ie_v2/smoke/trace_pg1_a5
mkdir -p $OUT
python3 - <<PY
import yaml, copy
c=yaml.safe_load(open('/project/configs/ie_v2/iev2.yaml'))
w=yaml.safe_load(open('/project/configs/ie_v2/pg1_warm.yaml'))
c['ie'].update(w['ie'])
c['imu']=copy.deepcopy(w['imu'])
c['ie']['diag_log_file']='$OUT/ie_diag.csv'
open('$OUT/trace_pg1.yaml','w').write(yaml.safe_dump(c,sort_keys=False))
PY
source /project/ws_iev2/devel/setup.bash
export IEV2_TRACE=1 OMP_NUM_THREADS=4
python3 /project/scripts/offline/run_odyssey_offline.py --offline --algo fastlio2 --seq ParkingGarage1 --imu m300 \
  --data-dir /mnt/sata/datasets/odyssey --port 13342 --max-scans $N --out $OUT --config $OUT/trace_pg1.yaml \
  --launch /project/configs/odyssey/fastlio2_odyssey.launch > $OUT/runner.log 2>&1
grep IEV2_TRACE $OUT/fastlio2.log | wc -l
