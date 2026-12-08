#!/usr/bin/env python3
"""IEV3-D1 任务 A2：0–15 s Θ 与绝对倾角跳变序列，及其与 σ_c、首次 B2 新息、P_Θ 的定量关系。
python3 scripts/ie_v3/a2_jump.py  （容器内 /project）"""
import sys, math
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
from common import *  # noqa

G = 9.81
SIG_VSM = 0.3182 * D2R
W = 7
SIG_C = 3.0 * D2R
out = {}
lines = []
for sid in BLIND7:
    mode = iev2_mode(sid)
    rd = run_dir(sid, mode)
    gt = gt_of(sid)
    D = load_diag(rd)
    t = D["t_end"] - gt["lidar_t0"]
    th = np.degrees(np.c_[D["theta_x"], D["theta_y"]])
    dth = np.r_[0, np.hypot(*np.diff(th, axis=0).T)]
    ready = D["ready"].astype(int)
    gate = D["gate"]
    inn = np.degrees(np.hypot(D["innov_pre_x"], D["innov_pre_y"]) / G)
    innp = np.degrees(np.hypot(D["innov_post_x"], D["innov_post_y"]) / G)
    sth = np.degrees(np.sqrt(D["P_21"] + D["P_22"]))  # 2D 合成 σ_Θ
    sth1 = np.degrees(np.sqrt(np.maximum(D["P_21"], 0)))
    srot = np.degrees(np.sqrt(np.maximum(D["P_3"], 0)))
    v = np.hypot(D["v_x"], D["v_y"])
    ta, tilt_abs, tilt_al, ie_, ig_ = abs_tilt(rd, gt)
    ta = ta - gt["lidar_t0"]
    tilt_i = np.interp(t, ta, tilt_abs)
    tilt_al_i = np.interp(t, ta, tilt_al)
    spd = np.interp(t, gt["gt_t"] - gt["lidar_t0"], gt["speed_gt"])
    k1 = int(np.argmax(ready > 0)) if ready.any() else None
    m15 = t <= 15
    # 首次 B2 帧
    rec = {"mode": mode, "first_b2_t": float(t[k1]) if k1 is not None else None}
    if k1 is not None:
        Rg_xy_deg2 = math.degrees(SIG_VSM) ** 2 * W / max(gate[k1], 1e-9)
        Pc_deg2 = sth1[k1 - 1] ** 2 if k1 > 0 else 9.0
        Kpred = 9.0 / (9.0 + Rg_xy_deg2)  # σ_c=3° 共模先验下的标量增益近似
        rec.update({
            "first_b2_innov_deg": float(inn[k1]), "first_b2_dTheta_deg": float(dth[k1]),
            "ratio_dTheta_over_innov": float(dth[k1] / max(inn[k1], 1e-9)),
            "gate": float(gate[k1]), "R_g_xy_deg": math.sqrt(Rg_xy_deg2), "K_pred_sigc3": Kpred,
            "sigma_Theta_before_deg(1axis)": float(sth1[k1 - 1]) if k1 > 0 else None,
            "sigma_Theta_after_deg(1axis)": float(sth1[k1]),
            "tilt_abs_before": float(tilt_i[k1 - 1]) if k1 > 0 else None, "tilt_abs_after": float(tilt_i[k1]),
            "speed_gt": float(spd[k1]),
        })
    # 0–15 s 序列：所有 |ΔΘ|>0.05° 的帧
    steps = []
    for k in np.where(m15 & (dth > 0.05))[0]:
        steps.append([round(float(t[k]), 2), round(float(dth[k]), 3), round(float(inn[k]), 3), round(float(innp[k]), 3),
                      round(float(sth1[k]), 3), round(float(srot[k]), 4), round(float(gate[k]), 2), int(D["effct_feat_num"][k]),
                      round(float(v[k]), 2), round(float(tilt_i[k]), 3), round(float(tilt_al_i[k]), 3)])
    rec["steps_cols"] = "t,|dTheta|deg,innov_pre_deg,innov_post_deg,sigTheta1ax_deg,sigRot_x_deg,gate,feat,v,tilt_abs,tilt_t0al"
    rec["steps_0_15s"] = steps
    rec["max_tilt_abs_0_15"] = float(tilt_i[m15].max()); rec["t_max_tilt_abs_0_15"] = float(t[m15][np.argmax(tilt_i[m15])])
    rec["max_tilt_al_0_15"] = float(tilt_al_i[m15].max())
    rec["max_Theta_0_15"] = float(np.hypot(*th[m15].T).max())
    rec["sum_dTheta_0_15"] = float(dth[m15].sum())
    rec["tilt_abs_at_t"] = {str(x): round(float(np.interp(x, ta, tilt_abs)), 3) for x in [0.5, 1, 2, 3, 5, 10, 15]}
    rec["tilt_al_at_t"] = {str(x): round(float(np.interp(x, ta, tilt_al)), 3) for x in [0.5, 1, 2, 3, 5, 10, 15]}
    rec["Theta_at_t"] = {str(x): round(float(np.interp(x, t, np.hypot(*th.T))), 3) for x in [0.5, 1, 2, 3, 5, 10, 15]}
    rec["sigTheta_at_t"] = {str(x): round(float(np.interp(x, t, sth1)), 3) for x in [0.5, 1, 2, 3, 5, 10, 15]}
    rec["speed_at_t"] = {str(x): round(float(np.interp(x, t, spd)), 2) for x in [0.5, 1, 2, 3, 5, 10, 15]}
    # 全程最大 t0 对齐倾角发生时刻（tilt_drift_max）
    rec["tilt_drift_max"] = float(tilt_al.max()); rec["t_tilt_drift_max"] = float(ta[np.argmax(tilt_al)])
    rec["tilt_abs_max"] = float(tilt_abs.max()); rec["t_tilt_abs_max"] = float(ta[np.argmax(tilt_abs)])
    rec["tilt_abs_t0"] = float(tilt_abs[0])
    out[sid] = rec
    lines.append(f"== {sid} ({mode}) first B2 t={rec['first_b2_t']}")
    if k1 is not None:
        lines.append(f"   first B2: innov {rec['first_b2_innov_deg']:.3f}° dΘ {rec['first_b2_dTheta_deg']:.3f}° ratio {rec['ratio_dTheta_over_innov']:.2f} (K_pred {Kpred:.2f}, gate {gate[k1]:.2f}, R_g {rec['R_g_xy_deg']:.2f}°) σΘ {rec['sigma_Theta_before_deg(1axis)']}→{rec['sigma_Theta_after_deg(1axis)']:.3f} tilt_abs {rec['tilt_abs_before']}→{rec['tilt_abs_after']:.3f} spd {rec['speed_gt']:.2f}")
    lines.append(f"   tilt_abs@t {rec['tilt_abs_at_t']}")
    lines.append(f"   tilt_al @t {rec['tilt_al_at_t']}")
    lines.append(f"   |Θ|    @t {rec['Theta_at_t']}  σΘ@t {rec['sigTheta_at_t']}  spd@t {rec['speed_at_t']}")
    lines.append(f"   0-15s: max tilt_abs {rec['max_tilt_abs_0_15']:.2f}@{rec['t_max_tilt_abs_0_15']:.1f}s max tilt_al {rec['max_tilt_al_0_15']:.2f} max|Θ| {rec['max_Theta_0_15']:.2f} sum|ΔΘ| {rec['sum_dTheta_0_15']:.2f}; whole: tilt_drift_max {rec['tilt_drift_max']:.2f}@{rec['t_tilt_drift_max']:.0f}s tilt_abs_max {rec['tilt_abs_max']:.2f}@{rec['t_tilt_abs_max']:.0f}s tilt_abs(t0) {rec['tilt_abs_t0']:.2f}")
    for s_ in steps[:12]:
        lines.append(f"     {s_}")
write_json("a2_jump.json", out)
(DIAG / "a2_jump.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
