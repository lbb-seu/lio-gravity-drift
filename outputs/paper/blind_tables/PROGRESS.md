# PROGRESS: blind_tables (9950x)

- [x] Step 1: Initialize `outputs/paper/blind_tables/` and verify inputs (`configs/blind/matrix.yaml`, `outputs/blind/judge/calib/`, `outputs/blind/<seq>/<mode>/rep<k>/`).
- [x] Step 2: Implement and run `scripts/paper/blind_tables.py` across all 7 sequences, all modes, and all reps; write `metrics.json` and `tables.md`.
- [x] Step 3: Cross-check all 630 per-rep metrics against `outputs/blind/judge/verdict.json` (`max_diff=0.00e+00`) and verify Boreas `gravity_up.txt` SE3 invariance (`diff < 1e-9`).
- [x] Step 4: Fix `ForestRoad1` C0 tilt ratio display (`—`) and regenerate `metrics.json` and `tables.md`.
