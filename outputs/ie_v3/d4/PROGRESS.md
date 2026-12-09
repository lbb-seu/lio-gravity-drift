2026-12-08T04:06:36Z [INIT] Started IEV3-D4: surveying wt_iev3 codebase and D2/D3 artifacts
2026-12-08T04:10:49Z [STEP1_DONE] Surveyed wt_iev3 codebase (ie_ikfom, esekfom, ie_imu_processing, laserMapping, ikd_Tree), D2/D3 reports and scripts
2026-12-08T04:21:23Z [STEP2_DONE] Completed F4 exact math derivation (sign, gauge-consistent F_w^exact, steady-state W/reg for F4a & F4b, alpha_k definition, 5 key questions)
2026-12-08T04:25:12Z [STEP3_DONE] Completed 25D unit check (cm_leak=4.4e-16, yaw_err=1.4e-17) and D2-trace offline counterfactual (offline_cf.json)
2026-12-08T04:35:17Z [STEP4_DONE] Implemented F4a/F4b in wt_iev3, built ws_iev3 Release, verified bit-exact none (BW1_300 297/297 exact, IC1_760 358/358 pre-rebuild exact), exported VARIANTS_D4.diff
2026-12-08T04:38:38Z [BATCH1_DONE] Completed IC1 & BW1 for F4a/F4b (4/10 runs, all rc=0, full coverage); launching Batch 2 (HW1 x4 + PG1 x2)
2026-12-08T04:47:12Z [STEP5_DONE] Completed all 10 closed-loop runs (Batch 2 HW1 x4 + PG1 x2 all rc=0, full coverage); running d4_eval.py
2026-12-08T04:50:44Z [STEP6_DONE] Evaluated all 10 closed-loop runs (d4_eval.json), verified F4b W>1 ratchet collapse (HW1 Z=207-211m, IC1 Z=5.33m, BW1 Z=5.08m), F4a Ring-2 suppression with residual Ring-1 reg=+24.9 (IC1 stops 0.032-0.157 deg vs C2 0.010-0.013 deg), and diagnosed HW1 C2_r2 270-274s 8.06m longitudinal slip
2026-12-08T04:53:45Z [DONE] Finalized outputs/ie_v3/d4/F4_DESIGN.md, VARIANTS_D4.diff, scripts/ie_v3/d4_*.py; all 10 closed-loop runs + bitchecks + unit checks + offline CF verified
