#!/usr/bin/env python3
"""IEV3-D1 A2b：起步静止段 B2 新息与 LIO 速度抖动的关系。
B2 观测 z_K 依赖窗口 W=7 帧的 LIO 后验速度差（运动学加速度项）。静止时真加速度=0，
若 LIO 速度抖动，则 a_k=(v_k - v_{k-W})/(W·Δt) 直接变成 B2 的伪倾角 atan(|a_h|/g)。"""
import sys, math
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
from common import *  # noqa

G = 9.81; W = 7
out = {}
for sid in BLIND7:
    gt = gt_of(sid); rd = run_dir(sid, iev2_mode(sid)); D = load_diag(rd)
    t = D["t_end"] - gt["lidar_t0"]
    spd = np.interp(t, gt["gt_t"] - gt["lidar_t0"], gt["speed_gt"])
    v = np.c_[D["v_x"], D["v_y"], D["v_z"]]
    dt = np.r_[np.diff(t), 0.1]
    a = np.full_like(v, np.nan)
    a[W:] = (v[W:] - v[:-W]) / (t[W:] - t[:-W])[:, None]
    pseudo = np.degrees(np.arctan2(np.hypot(a[:, 0], a[:, 1]), G))
    inn = np.degrees(np.hypot(D["innov_pre_x"], D["innov_pre_y"]) / G)
    m = (t > 1.0) & (t < 10) & (spd < 0.05) & np.isfinite(pseudo) & (D["ready"] > 0)
    if m.sum() < 5:
        out[sid] = {"n_static_frames_1_10s": int(m.sum())}
        print(sid, "static frames in 1-10 s:", int(m.sum()))
        continue
    r = float(np.corrcoef(pseudo[m], inn[m])[0, 1])
    rec = {"n_static_frames_1_10s": int(m.sum()), "v_est_med_mps": float(np.median(np.linalg.norm(v[m], axis=1))),
           "v_est_max_mps": float(np.linalg.norm(v[m], axis=1).max()),
           "pseudo_tilt_med_deg": float(np.median(pseudo[m])), "pseudo_tilt_max_deg": float(pseudo[m].max()),
           "innov_med_deg": float(np.median(inn[m])), "innov_max_deg": float(inn[m].max()), "corr_pseudo_innov": r}
    out[sid] = rec
    print(sid, {k: round(v_, 3) for k, v_ in rec.items()})
write_json("a2b_static_b2.json", out)
