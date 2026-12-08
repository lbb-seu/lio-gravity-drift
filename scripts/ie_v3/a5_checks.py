#!/usr/bin/env python3
"""IEV3-D1 A5：逐序列补充检查。
 (1) InnerCity1 IEV2 r1–r3 在 50–58 s 的 R_W 倾角是否复现（确定性触发？）；
 (2) Boreas_skyway ~401 s 事件：IEV2 / IEV2_warmstat / C0 的倾角、Θ、B2 新息、b_g、特征数、坡度；
 (3) 各序列 tilt_drift_max 发生时刻与当时速度、GT 坡度（俯仰）。"""
import sys, math
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
from common import *  # noqa

G = 9.81
out = {}
# (1)
sid = "InnerCity1"; gt = gt_of(sid)
out["innercity_reps"] = {}
for rep in [1, 2, 3]:
    rd = run_dir(sid, "IEV2", rep)
    ta, tabs, tal, _, _ = abs_tilt(rd, gt); ta -= gt["lidar_t0"]
    out["innercity_reps"][rep] = {str(p): round(float(np.interp(p, ta, tabs)), 3) for p in [50, 51, 52, 53, 54, 56, 58, 60, 70, 90]}
    print("InnerCity1 IEV2 r%d tilt_abs" % rep, out["innercity_reps"][rep])

# (2)
sid = "Boreas_skyway"; gt = gt_of(sid)
tg = gt["gt_t"] - gt["lidar_t0"]
pitch_gt = np.degrees(np.arcsin(np.clip(-gt["R_lvl"][:, 2, 0], -1, 1)))  # 体 x 轴相对水平面的俯仰
roll_gt = np.degrees(np.arctan2(gt["R_lvl"][:, 2, 1], gt["R_lvl"][:, 2, 2]))
for mode, root in [("IEV2", None), ("IEV2_warmstat", DIAG / "runs"), ("C0", None)]:
    rd = run_dir(sid, mode, 1, root=root)
    ta, tabs, tal, _, _ = abs_tilt(rd, gt); ta -= gt["lidar_t0"]
    rows = []
    D = load_diag(rd) if (rd / "ie_diag.csv").exists() else None
    for p in np.arange(360, 450, 5.0):
        r = [p, round(float(np.interp(p, ta, tabs)), 3), round(float(np.interp(p, tg, gt["speed_gt"])), 1),
             round(float(np.interp(p, tg, pitch_gt)), 2), round(float(np.interp(p, tg, roll_gt)), 2)]
        if D is not None:
            t = D["t_end"] - gt["lidar_t0"]; k = int(np.argmin(abs(t - p)))
            r += [int(D["effct_feat_num"][k]), round(float(np.degrees(math.hypot(D["theta_x"][k], D["theta_y"][k]))), 3),
                  round(float(np.degrees(math.hypot(D["innov_pre_x"][k], D["innov_pre_y"][k]) / G)), 2),
                  round(float(D["b_gz"][k] * DPH), 1), round(float(D["gate"][k]), 2)]
        rows.append(r)
    out[f"skyway_{mode}"] = rows
    print(f"== skyway {mode}: t, tilt_abs, spd, pitch_gt, roll_gt, feat, |Θ|, innov_deg, b_gz_dph, gate")
    for r in rows:
        print("  ", r)

# (3)
out["tiltmax_context"] = {}
for sid in BLIND7:
    gt = gt_of(sid)
    if not gt["qualified"]:
        continue
    tg = gt["gt_t"] - gt["lidar_t0"]
    pitch_gt = np.degrees(np.arcsin(np.clip(-gt["R_lvl"][:, 2, 0], -1, 1)))
    rd = run_dir(sid, iev2_mode(sid))
    ta, tabs, tal, _, _ = abs_tilt(rd, gt); ta -= gt["lidar_t0"]
    k = int(np.argmax(tal)); kk = int(np.argmax(tabs))
    rec = {"t_drift_max": float(ta[k]), "drift_max": float(tal[k]), "t_abs_max": float(ta[kk]), "abs_max": float(tabs[kk]),
           "tilt_abs_t0": float(tabs[0]), "spd_at": float(np.interp(ta[kk], tg, gt["speed_gt"])),
           "pitch_gt_absmax": float(np.abs(pitch_gt).max()), "pitch_gt_at": float(np.interp(ta[kk], tg, pitch_gt)),
           "abs_P90_moving": float(np.percentile(tabs[np.interp(ta, tg, gt["speed_gt"]) > 0.5], 90))}
    out["tiltmax_context"][sid] = rec
    print(sid, {k2: round(v, 3) for k2, v in rec.items()})
write_json("a5_checks.json", out)
