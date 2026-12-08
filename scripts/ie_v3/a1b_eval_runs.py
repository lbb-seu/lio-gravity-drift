#!/usr/bin/env python3
"""IEV3-D1 A1b：评测诊断性运行（warm_bg=静止段原始陀螺均值）并与盲测 IEV2/IEV2_cold/C0 对照。
python3 scripts/ie_v3/a1b_eval_runs.py [seq ...]"""
import sys
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
from common import *  # noqa

DR = DIAG / "runs"
out = {}
for sid in sys.argv[1:] or ["Boreas_skyway", "Boreas_freeway"]:
    gt = gt_of(sid)
    rows = {}
    cands = [(m, r, run_dir(sid, m, r)) for m in ["C0", "IEV2", "IEV2_cold"] for r in [1, 2, 3]]
    cands += [("IEV2_warmstat", r, run_dir(sid, "IEV2_warmstat", r, root=DR)) for r in [1, 2]]
    for mode, rep, rd in cands:
        if not (rd / "trajectory.tum").exists() or not (rd / "run_meta.json").exists():
            continue
        ev, off = J.eval_run_inmem(rd, gt)
        ta, tabs, tal, _, _ = abs_tilt(rd, gt)
        ta = ta - gt["lidar_t0"]
        rec = {"tilt_drift_max": ev["tilt_drift_max_deg"], "t_at_max": float(ta[np.argmax(tal)]),
               "tilt_abs_max": float(tabs.max()), "t_abs_max": float(ta[np.argmax(tabs)]),
               "tilt_abs_P90": float(np.percentile(tabs, 90)), "tilt_drift_P90": float(np.percentile(tal, 90)),
               "xy": ev["yaw4dof_xy_rmse_m"], "z": ev["yaw4dof_z_rmse_m"], "rpe": off["rpe_100m_m"],
               "tilt_al_at": {str(x): round(float(np.interp(x, ta, tal)), 3) for x in [2, 5, 10, 15, 30, 60, 120, 400]}}
        if (rd / "ie_diag.csv").exists():
            D = load_diag(rd); t = D["t_end"] - gt["lidar_t0"]
            rec["bg_dph_at"] = {str(x): np.round(np.array([np.interp(x, t, D[c]) for c in ["b_gx", "b_gy", "b_gz"]]) * DPH, 1).tolist()
                                for x in [1, 5, 15, 60, 120, 300, 400, float(t[-1])]}
            rec["bgz_minmax_dph"] = [float(D["b_gz"].min() * DPH), float(D["b_gz"].max() * DPH)]
        rows[f"{mode}_r{rep}"] = rec
        print(f"{sid} {mode:14s} r{rep} tilt_drift_max {rec['tilt_drift_max']}@{rec['t_at_max']:.0f}s abs_max {rec['tilt_abs_max']:.2f}@{rec['t_abs_max']:.0f}s P90(al) {rec['tilt_drift_P90']:.2f} XY {rec['xy']} Z {rec['z']} RPE {rec['rpe']}")
        print(f"      tilt_al@ {rec['tilt_al_at']}")
        if "bg_dph_at" in rec:
            print(f"      bg@ {rec['bg_dph_at']} bgz range {np.round(rec['bgz_minmax_dph'],1)}")
    out[sid] = rows
old = {}
p = DIAG / "a1b_eval_runs.json"
if p.exists():
    old = json.loads(p.read_text())
old.update(out)
write_json("a1b_eval_runs.json", old)
