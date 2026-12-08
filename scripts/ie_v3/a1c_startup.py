#!/usr/bin/env python3
"""IEV3-D1 A1c：用 ie_diag.csv 中的 R_W 四元数（不依赖 trajectory.tum）计算 0–20 s 绝对/t0 对齐倾角，
对比 Boreas 盲测 IEV2 与诊断 warmstat（可在运行未结束时使用）。"""
import sys
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
from common import *  # noqa

out = {}
for sid in ["Boreas_freeway", "Boreas_skyway"]:
    gt = gt_of(sid)
    for mode, rep, root in [("IEV2", 1, None), ("IEV2", 2, None), ("IEV2_cold", 1, None),
                            ("IEV2_warmstat", 1, DIAG / "runs"), ("IEV2_warmstat", 2, DIAG / "runs")]:
        rd = run_dir(sid, mode, rep, root=root)
        if not (rd / "ie_diag.csv").exists():
            continue
        D = load_diag(rd)
        R = J.quat_xyzw_to_R(np.c_[D["q_x"], D["q_y"], D["q_z"], D["q_w"]])
        ie, ig = J.associate(D["t_end"], gt["gt_t"], max_dt=0.06)
        Rg = gt["R_lvl"][ig]; Re = R[ie]
        tabs = np.degrees(np.arccos(np.clip(np.sum(Rg[:, 2, :] * Re[:, 2, :], 1), -1, 1)))
        Ral = np.einsum("ij,njk->nik", Rg[0] @ Re[0].T, Re)
        tal = np.degrees(np.arccos(np.clip(np.sum(Rg[:, 2, :] * Ral[:, 2, :], 1), -1, 1)))
        t = D["t_end"][ie] - gt["lidar_t0"]
        m20 = t <= 20
        th = np.degrees(np.hypot(D["theta_x"], D["theta_y"]))[ie]
        rec = {"tilt_al_max_0_20": float(tal[m20].max()), "t_al_max": float(t[m20][np.argmax(tal[m20])]),
               "tilt_abs_max_0_20": float(tabs[m20].max()), "Theta_max_0_20": float(th[m20].max()),
               "tilt_al_max_all_sofar": float(tal.max()), "t_al_max_all": float(t[np.argmax(tal)]), "t_end_sofar": float(t[-1]),
               "tilt_abs@": {str(x): round(float(np.interp(x, t, tabs)), 3) for x in [0.5, 1.3, 2, 3, 5, 10, 13, 15, 20]},
               "tilt_al@": {str(x): round(float(np.interp(x, t, tal)), 3) for x in [0.5, 1.3, 2, 3, 5, 10, 13, 15, 20]},
               "bgz_dph@": {str(x): round(float(np.interp(x, D["t_end"] - gt["lidar_t0"], D["b_gz"]) * DPH), 1) for x in [2, 10, 30, 100, 300, 1000, 2000]}}
        out[f"{sid}/{mode}_r{rep}"] = rec
        print(f"{sid} {mode} r{rep}: al_max(0-20) {rec['tilt_al_max_0_20']:.2f}@{rec['t_al_max']:.1f}s abs_max(0-20) {rec['tilt_abs_max_0_20']:.2f} |Θ|max {rec['Theta_max_0_20']:.2f}; whole-so-far al_max {rec['tilt_al_max_all_sofar']:.2f}@{rec['t_al_max_all']:.0f}s (t_end {rec['t_end_sofar']:.0f})")
        print("    abs@", rec["tilt_abs@"]); print("    al @", rec["tilt_al@"]); print("    bgz@", rec["bgz_dph@"])
write_json("a1c_startup_diagq.json", out)
