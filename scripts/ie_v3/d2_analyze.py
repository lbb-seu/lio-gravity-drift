#!/usr/bin/env python3
"""IEV3-D2 full quantitative analysis & ledger generator (Host: 9950x, container: lio-lab).

Computes:
  1. Trace-off bit-exactness check vs frozen blind rep1 (trajectory.tum & ie_diag.csv)
  2. Trace rep1 / rep2 reproducibility vs blind rep1-rep3 (tilt_abs, |Theta|)
  3. Frame-by-frame & aggregate common-mode (B) ledger on InnerCity1 51.0-54.0 s
  4. Exact verification of IMU-propagation ΔP_BD / ΔP_DD leverage explosion formula
  5. Positive feedback loop metrics (map_incremental R_W insertion -> cos(d_lid, Theta) ~ +0.99)
  6. Control comparisons across all 5 InnerCity1 static segments, InnerCity1 driving (40-49 s),
     Highway1 startup static (0-1.7 s), and blind C0 / C0_warm / IEV2_noTheta
  7. Post-stop drive-off recovery (56.5-65.0 s)

Outputs: /project/outputs/ie_v3/d2/d2_analysis.json
"""
import json
import math
import pathlib
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/ie_v3")
from common import gt_of, load_diag, run_dir, abs_tilt  # noqa: E402

ROOT = pathlib.Path("/project")
D2 = ROOT / "outputs/ie_v3/d2"
R2D = 180.0 / math.pi
DPH_PER_RADS = R2D * 3600.0
Q_GYR = 1.9039e-9
Q_TH_PER_M = 0.0025 * (math.pi / 180.0) ** 2
G_MAG = 9.81


def q_to_R(q):
    x, y, z, w = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])


def so3_log(R):
    tr = max(-1.0, min(3.0, float(np.trace(R))))
    c = 0.5 * (tr - 1.0)
    w = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    wn = float(np.linalg.norm(w))
    if wn < 1e-12:
        return 0.5 * w
    return (math.atan2(0.5 * wn, c) / wn) * w


def load_frames(path, tmin, tmax):
    frames = {}
    with open(path) as f:
        for line in f:
            rec = json.loads(line)
            t = rec["t_rel"]
            if t < tmin or t > tmax:
                continue
            fr = rec["frame"]
            frames.setdefault(fr, {"t": t, "iters": []})
            if rec["ev"] == "iter":
                frames[fr]["iters"].append(rec)
            else:
                frames[fr][rec["ev"]] = rec
    return {
        fr: F
        for fr, F in frames.items()
        if all(k in F for k in ("prop", "df", "b2", "post_map")) and F["iters"]
    }


def check_invariance_and_repro():
    gt = gt_of("InnerCity1")
    blind_tum = (ROOT / "outputs/blind/InnerCity1/IEV2/rep1/trajectory.tum").read_text().splitlines()
    blind_diag = (ROOT / "outputs/blind/InnerCity1/IEV2/rep1/ie_diag.csv").read_text().splitlines()

    res = {"vs_blind_r1": {}, "tilt_summary_50_57": {}}
    for tag in ["InnerCity1_notrace_760", "InnerCity1_trace_rep1", "InnerCity1_trace_rep2"]:
        rd = D2 / tag
        tum = (rd / "trajectory.tum").read_text().splitlines()
        diag = (rd / "ie_diag.csv").read_text().splitlines()
        n = min(len(tum), len(blind_tum))
        exact_tum = sum(1 for i in range(n) if tum[i] == blind_tum[i])
        nd = min(len(diag), len(blind_diag))
        exact_diag = sum(1 for i in range(nd) if diag[i] == blind_diag[i])
        a1 = np.loadtxt(tum[:n])
        a2 = np.loadtxt(blind_tum[:n])
        diff = np.abs(a1 - a2)
        res["vs_blind_r1"][tag] = {
            "n_poses": len(tum),
            "exact_tum_lines": exact_tum,
            "exact_diag_lines": exact_diag,
            "n_diag_lines": nd,
            "max_pos_diff_m": float(diff[:, 1:4].max()),
            "max_quat_diff": float(diff[:, 4:8].max()),
        }
        ta, tilt_abs, _, _, _ = abs_tilt(rd, gt)
        ta -= gt["lidar_t0"]
        D = load_diag(rd)
        td = D["t_end"] - gt["lidar_t0"]
        th = np.degrees(np.hypot(D["theta_x"], D["theta_y"]))
        m_t = (ta >= 50.39) & (ta <= 56.49)
        m_d = (td >= 50.39) & (td <= 56.49)
        res["tilt_summary_50_57"][tag] = {
            "tilt_start_deg": float(tilt_abs[m_t][0]),
            "tilt_max_deg": float(tilt_abs[m_t].max()),
            "tilt_end_deg": float(tilt_abs[m_t][-1]),
            "theta_start_deg": float(th[m_d][0]),
            "theta_max_deg": float(th[m_d].max()),
            "theta_end_deg": float(th[m_d][-1]),
        }

    for mode in ["C0", "C0_warm", "IEV2_noTheta", "IEV2"]:
        reps = [1, 2, 3] if mode == "IEV2" else [1]
        for rep in reps:
            rd = run_dir("InnerCity1", mode, rep)
            ta, tilt_abs, _, _, _ = abs_tilt(rd, gt)
            ta -= gt["lidar_t0"]
            m_t = (ta >= 50.39) & (ta <= 56.49)
            entry = {
                "tilt_start_deg": float(tilt_abs[m_t][0]),
                "tilt_max_deg": float(tilt_abs[m_t].max()),
                "tilt_end_deg": float(tilt_abs[m_t][-1]),
                "tilt_delta_deg": float(tilt_abs[m_t].max() - tilt_abs[m_t][0]),
            }
            if mode.startswith("IEV2"):
                D = load_diag(rd)
                td = D["t_end"] - gt["lidar_t0"]
                th = np.degrees(np.hypot(D["theta_x"], D["theta_y"]))
                m_d = (td >= 50.39) & (td <= 56.49)
                entry.update({
                    "theta_start_deg": float(th[m_d][0]),
                    "theta_max_deg": float(th[m_d].max()),
                    "theta_end_deg": float(th[m_d][-1]),
                })
            res["tilt_summary_50_57"][f"blind_{mode}_rep{rep}"] = entry
    return res


def summarize_segment(name, path, tmin, tmax, collect_rows=False):
    frames = load_frames(path, tmin, tmax)
    frs = sorted(frames)
    R_start = q_to_R(frames[frs[0]]["prop"]["q_pre"])
    th_start = np.array(frames[frs[0]]["prop"]["th_pre"]) * R2D
    R_end = q_to_R(frames[frs[-1]]["post_map"]["q_final"])
    th_end = np.array(frames[frs[-1]]["post_map"]["th_final"]) * R2D

    dphi_meas = so3_log(R_end @ R_start.T)[:2] * R2D
    dth_meas = th_end - th_start
    dB_meas = (dphi_meas + dth_meas) / math.sqrt(2.0)
    dD_meas = (dphi_meas - dth_meas) / math.sqrt(2.0)

    sums = {
        k: np.zeros(2)
        for k in (
            "prop", "lid", "b2", "static",
            "it_m1", "it_rest", "Kh_m1", "Kh_tilt_m1", "Kh_nav_m1", "SBD_HTrD_m1",
            "noTj", "noG", "noTjG", "C2_m1_dphi", "C2_m1_dth", "C2_m1_dB",
            "dD_lid", "dD_b2", "dD_prop",
        )
    }

    reg_tr2_list, reg_norm_list, sBB_list, sDD_list, dlid_list, cos_list, alpha_list = [], [], [], [], [], [], []
    vel_list, add_ds_list, feat_list, hB_list, df_reg_diff_list = [], [], [], [], []
    c_phi_list, c_bg_list, c_wE_list, pred_dPBD_list, act_dPBD_list, pred_dPDD_list, act_dPDD_list = [], [], [], [], [], [], []
    b2_innov_deg_list, b2_chi2_list, b2_gain_list = [], [], []
    q_th_off = 0
    rows = []

    prev_sub10 = None
    prev_R = None

    # Load one preceding frame if available for exact pre-prop sub10 on the first frame
    all_pre = load_frames(path, max(0.0, tmin - 0.25), tmin)
    if all_pre:
        last_pre_fr = max(all_pre)
        if last_pre_fr < frs[0]:
            prev_sub10 = np.array(all_pre[last_pre_fr]["b2"]["P_post_sub10"]).reshape(10, 10)
            prev_R = q_to_R(all_pre[last_pre_fr]["b2"]["q_post"])

    for fr in frs:
        F = frames[fr]
        t = F["t"]
        p = F["prop"]
        df = F["df"]
        b2 = F["b2"]
        pm = F["post_map"]
        it0 = F["iters"][0]

        dB_prop = np.array(p["inc"]["dB"]) * R2D
        dB_lid = np.array(df["lidar_inc"]["dB"]) * R2D
        dB_b2 = np.array(b2["inc"]["dB"]) * R2D
        dB_st = np.array(pm["static_inc"]["dB"]) * R2D
        dB_m1 = np.array(it0["dx"]["dB"]) * R2D
        dB_rest = sum((np.array(it["dx"]["dB"]) for it in F["iters"][1:]), np.zeros(2)) * R2D
        dB_noTj = sum(np.array(it["cf_no_Tj"]["dB"]) for it in F["iters"]) * R2D
        dB_noG = sum(np.array(it["cf_no_G"]["dB"]) for it in F["iters"]) * R2D
        dB_noTjG = sum(np.array(it["cf_no_Tj_no_G"]["dB"]) for it in F["iters"]) * R2D

        S_BD = np.array(it0["S_bd"]["P_BD"]).reshape(2, 2)
        HTr_D = np.array(it0["HTr_D"])
        SBD_HTrD_m1 = (S_BD @ HTr_D) * R2D

        sums["prop"] += dB_prop
        sums["lid"] += dB_lid
        sums["b2"] += dB_b2
        sums["static"] += dB_st
        sums["it_m1"] += dB_m1
        sums["it_rest"] += dB_rest
        sums["Kh_m1"] += np.array(it0["Kh"]["dB"]) * R2D
        sums["Kh_tilt_m1"] += np.array(it0["Kh_from_tilt"]["dB"]) * R2D
        sums["Kh_nav_m1"] += np.array(it0["Kh_from_nav"]["dB"]) * R2D
        sums["SBD_HTrD_m1"] += SBD_HTrD_m1
        sums["noTj"] += dB_noTj
        sums["noG"] += dB_noG
        sums["noTjG"] += dB_noTjG
        sums["C2_m1_dphi"] += np.array(it0["cf_C2"]["dphi_W"][:2]) * R2D
        sums["C2_m1_dth"] += np.array(it0["cf_C2"]["dth"]) * R2D
        sums["C2_m1_dB"] += np.array(it0["cf_C2"]["dB"]) * R2D
        sums["dD_lid"] += np.array(df["lidar_inc"]["dD"]) * R2D
        sums["dD_b2"] += np.array(b2["inc"]["dD"]) * R2D
        sums["dD_prop"] += np.array(p["inc"]["dD"]) * R2D

        P_BB = np.array(it0["P_tilde_bd"]["P_BB"]).reshape(2, 2)
        P_DD = np.array(it0["P_tilde_bd"]["P_DD"]).reshape(2, 2)
        P_BD = np.array(it0["P_tilde_bd"]["P_BD"]).reshape(2, 2)
        reg = np.array(it0["P_tilde_bd"]["reg"]).reshape(2, 2)
        reg_pre_df = np.array(df["P_pre_df_bd"]["reg"]).reshape(2, 2)
        reg_pst_df = np.array(df["P_post_df_bd"]["reg"]).reshape(2, 2)
        df_reg_diff_list.append(float(np.linalg.norm(reg_pst_df - reg_pre_df)))

        reg_tr2 = 0.5 * float(np.trace(reg))
        reg_n2 = float(np.linalg.norm(reg, 2))
        sBB = math.sqrt(max(0.0, 0.5 * float(np.trace(P_BB)))) * R2D
        sDD = math.sqrt(max(0.0, 0.5 * float(np.trace(P_DD)))) * R2D
        reg_tr2_list.append(reg_tr2)
        reg_norm_list.append(reg_n2)
        sBB_list.append(sBB)
        sDD_list.append(sDD)

        d_lid = np.array(it0["d_lidar_rad"]) * R2D
        th_cur = np.array(it0["th_cur"]) * R2D
        th_fin = np.array(pm["th_final"]) * R2D
        dlid_list.append(float(np.linalg.norm(d_lid)))
        hB_list.append(float(it0["hB_rel"]))
        cos_a = float("nan")
        alpha_k = float("nan")
        if np.linalg.norm(th_cur) > 0.05 and np.linalg.norm(d_lid) > 1e-6:
            cos_a = float(np.dot(d_lid, th_cur) / (np.linalg.norm(d_lid) * np.linalg.norm(th_cur)))
            alpha_k = float(np.dot(d_lid, th_cur) / (np.linalg.norm(th_cur) ** 2))
            cos_list.append(cos_a)
            alpha_list.append(alpha_k)

        vel = float(np.linalg.norm(p["vel"]))
        vel_list.append(vel)
        if vel < 0.05:
            q_th_off += 1
        add_ds_list.append(int(pm["add_ds"]))
        feat_list.append(int(pm["effct_feat"]))

        # Prop covariance analytics
        R_p = q_to_R(p["q_post"])
        sub10_p = np.array(p["P_post_sub10"]).reshape(10, 10)
        J_om_p = np.hstack([R_p[:2, :], np.eye(2)])
        C_phi_p = -0.5 * float(np.trace(sub10_p[0:2, 5:10] @ J_om_p.T))
        C_bg_p = -0.5 * float(np.trace(sub10_p[0:2, 5:8] @ R_p[:2, :].T))
        C_wE_p = -0.5 * float(np.trace(sub10_p[0:2, 8:10]))
        c_phi_list.append(C_phi_p)
        c_bg_list.append(C_bg_p)
        c_wE_list.append(C_wE_p)

        dt = float(p["dt"])
        pred_dPBD = float("nan")
        act_dPBD = 0.5 * float(np.trace(np.array(p["P_post_bd"]["P_BD"]).reshape(2, 2) - np.array(p["P_pre_bd"]["P_BD"]).reshape(2, 2)))
        pred_dPDD = float("nan")
        act_dPDD = 0.5 * float(np.trace(np.array(p["P_post_bd"]["P_DD"]).reshape(2, 2) - np.array(p["P_pre_bd"]["P_DD"]).reshape(2, 2)))
        if prev_sub10 is not None and dt > 0:
            J_om = np.hstack([prev_R[:2, :], np.eye(2)])
            C_phi_0 = -0.5 * float(np.trace(prev_sub10[0:2, 5:10] @ J_om.T))
            C_th_0 = -0.5 * float(np.trace(prev_sub10[3:5, 5:10] @ J_om.T))
            Pom_0 = 0.5 * float(np.trace(J_om @ prev_sub10[5:10, 5:10] @ J_om.T))
            q_th_dt = Q_TH_PER_M * vel * dt if vel >= 0.05 else 0.0
            pred_dPBD = 0.5 * dt * (C_phi_0 + C_th_0) + 0.5 * (dt * dt * Pom_0 + Q_GYR * dt - q_th_dt)
            pred_dPDD = 0.5 * dt * (C_phi_0 - C_th_0) + 0.5 * (dt * dt * Pom_0 + Q_GYR * dt + q_th_dt)
            pred_dPBD_list.append(pred_dPBD)
            act_dPBD_list.append(act_dPBD)
            pred_dPDD_list.append(pred_dPDD)
            act_dPDD_list.append(act_dPDD)

        if b2["ready"]:
            r_g_W = np.array(b2["r_g_W"])
            b2_innov_deg_list.append(float(math.degrees(np.linalg.norm(r_g_W[:2]) / G_MAG)))
            b2_chi2_list.append(float(b2["chi2"]))
            K_rot_W = np.array(b2["K_rot_W"]).reshape(3, 3)
            # Effective dimensionless angle gain: ||K_rot_W[:2,:2]|| * g
            b2_gain_list.append(float(np.linalg.norm(K_rot_W[:2, :2], 2) * G_MAG))

        prev_sub10 = np.array(b2["P_post_sub10"]).reshape(10, 10)
        prev_R = q_to_R(b2["q_post"])

        if collect_rows:
            dB_tot = dB_prop + dB_lid + dB_b2 + dB_st
            rows.append({
                "frame": fr,
                "t_rel": round(t, 3),
                "vel": round(vel, 4),
                "dB_tot": [round(float(x), 5) for x in dB_tot],
                "dB_tot_norm": round(float(np.linalg.norm(dB_tot)), 5),
                "dB_prop": [round(float(x), 5) for x in dB_prop],
                "dB_lid": [round(float(x), 5) for x in dB_lid],
                "dB_lid_m1": [round(float(x), 5) for x in dB_m1],
                "dB_lid_rest": [round(float(x), 5) for x in dB_rest],
                "dB_b2": [round(float(x), 5) for x in dB_b2],
                "dB_noTj": [round(float(x), 5) for x in dB_noTj],
                "dB_noG": [round(float(x), 5) for x in dB_noG],
                "dphi_C2_m1_norm": round(float(np.linalg.norm(it0["cf_C2"]["dphi_W"][:2]) * R2D), 6),
                "sBB_deg": round(sBB, 5),
                "sDD_deg": round(sDD, 6),
                "P_BD_tr2": float(0.5 * np.trace(P_BD)),
                "reg_tr2": round(reg_tr2, 3),
                "reg_norm": round(reg_n2, 3),
                "d_lid_deg": round(float(np.linalg.norm(d_lid)), 5),
                "cos_dlid_th": None if math.isnan(cos_a) else round(cos_a, 4),
                "alpha": None if math.isnan(alpha_k) else round(alpha_k, 4),
                "effct_feat": int(pm["effct_feat"]),
                "add_ds": int(pm["add_ds"]),
                "th_final_deg": [round(float(x), 4) for x in th_fin],
                "b2_innov_deg": round(float(math.degrees(np.linalg.norm(np.array(b2["r_g_W"])[:2]) / G_MAG)), 4) if b2["ready"] else None,
                "b2_chi2": round(float(b2["chi2"]), 3) if b2["ready"] else None,
                "pred_dPBD": None if math.isnan(pred_dPBD) else float(pred_dPBD),
                "act_dPBD": float(act_dPBD),
                "pred_dPDD": None if math.isnan(pred_dPDD) else float(pred_dPDD),
                "act_dPDD": float(act_dPDD),
                "C_phi_om": float(C_phi_p),
            })

    tot_sum = sums["prop"] + sums["lid"] + sums["b2"] + sums["static"]
    err_abs = float(np.linalg.norm(tot_sum - dB_meas))
    err_pct = 100.0 * err_abs / max(1e-9, float(np.linalg.norm(dB_meas)))

    # Signed projection of each step onto the measured total dB direction
    u_B = dB_meas / max(1e-12, float(np.linalg.norm(dB_meas)))
    proj = {k: float(np.dot(v, u_B)) for k, v in sums.items()}
    proj["tot_sum"] = float(np.dot(tot_sum, u_B))
    proj["dB_meas"] = float(np.linalg.norm(dB_meas))

    summary = {
        "name": name,
        "tmin": tmin,
        "tmax": tmax,
        "n_frames": len(frs),
        "q_th_off_frames": q_th_off,
        "vel_med": float(np.median(vel_list)),
        "reg_tr2_min": float(np.min(reg_tr2_list)),
        "reg_tr2_med": float(np.median(reg_tr2_list)),
        "reg_tr2_max": float(np.max(reg_tr2_list)),
        "reg_norm_max": float(np.max(reg_norm_list)),
        "sBB_med_deg": float(np.median(sBB_list)),
        "sDD_min_deg": float(np.min(sDD_list)),
        "sDD_med_deg": float(np.median(sDD_list)),
        "dlid_med_deg": float(np.median(dlid_list)),
        "dlid_max_deg": float(np.max(dlid_list)),
        "cos_dlid_th_n": len(cos_list),
        "cos_dlid_th_med": float(np.median(cos_list)) if cos_list else None,
        "alpha_med": float(np.median(alpha_list)) if alpha_list else None,
        "hB_rel_max": float(np.max(hB_list)),
        "df_reg_diff_max": float(np.max(df_reg_diff_list)),
        "add_ds_med": float(np.median(add_ds_list)),
        "add_ds_max": int(np.max(add_ds_list)),
        "feat_min": int(np.min(feat_list)),
        "feat_max": int(np.max(feat_list)),
        "C_phi_om_med": float(np.median(c_phi_list)),
        "C_bg_med": float(np.median(c_bg_list)),
        "C_wE_med": float(np.median(c_wE_list)),
        "b2_innov_med_deg": float(np.median(b2_innov_deg_list)) if b2_innov_deg_list else None,
        "b2_innov_max_deg": float(np.max(b2_innov_deg_list)) if b2_innov_deg_list else None,
        "b2_gain_med": float(np.median(b2_gain_list)) if b2_gain_list else None,
        "dphi_meas_deg": [float(x) for x in dphi_meas],
        "dphi_meas_norm": float(np.linalg.norm(dphi_meas)),
        "dth_meas_deg": [float(x) for x in dth_meas],
        "dth_meas_norm": float(np.linalg.norm(dth_meas)),
        "dB_meas_deg": [float(x) for x in dB_meas],
        "dB_meas_norm": float(np.linalg.norm(dB_meas)),
        "dD_meas_norm": float(np.linalg.norm(dD_meas)),
        "sums_deg": {k: [float(x) for x in v] for k, v in sums.items()},
        "sums_norm_deg": {k: float(np.linalg.norm(v)) for k, v in sums.items()},
        "proj_along_dB_meas_deg": proj,
        "closure_err_deg": err_abs,
        "closure_err_pct": err_pct,
    }
    if collect_rows:
        summary["rows"] = rows
    return summary


def main():
    out = {}
    out["invariance_and_repro"] = check_invariance_and_repro()

    rep1 = D2 / "InnerCity1_trace_rep1/iev3_trace.jsonl"
    rep2 = D2 / "InnerCity1_trace_rep2/iev3_trace.jsonl"
    full = D2 / "InnerCity1_trace_full/iev3_trace.jsonl"
    hw1 = D2 / "Highway1_trace_startup/iev3_trace.jsonl"

    out["ic1_rep1_50_54_rows"] = summarize_segment("IC1_rep1_50.0_54.5", rep1, 50.0, 54.5, collect_rows=True)
    out["segments"] = {
        "IC1_rep1_51_54": summarize_segment("IC1_rep1 51.0-54.0s (Static #1)", rep1, 51.0, 54.0),
        "IC1_rep2_51_54": summarize_segment("IC1_rep2 51.0-54.0s (Static #1)", rep2, 51.0, 54.0),
        "IC1_rep1_503_565": summarize_segment("IC1_rep1 50.39-56.49s (Full Static #1)", rep1, 50.39, 56.49),
        "IC1_rep1_40_49": summarize_segment("IC1_rep1 40.0-49.0s (Driving)", rep1, 40.0, 49.0),
        "IC1_rep1_565_620": summarize_segment("IC1_rep1 56.5-62.0s (Post-stop drive-off)", rep1, 56.5, 62.0),
        "IC1_full_137_143": summarize_segment("IC1_full 137.4-142.8s (Static #2)", full, 137.4, 142.8),
        "IC1_full_195_213": summarize_segment("IC1_full 195.1-213.2s (Static #3)", full, 195.1, 213.2),
        "IC1_full_242_256": summarize_segment("IC1_full 242.2-256.3s (Static #4)", full, 242.2, 256.3),
        "IC1_full_291_295": summarize_segment("IC1_full 291.0-294.7s (Static #5)", full, 291.0, 294.7),
        "HW1_04_12_preB2": summarize_segment("HW1 0.39-1.15s (Startup static pre-B2)", hw1, 0.39, 1.15),
        "HW1_12_17_postB2": summarize_segment("HW1 1.15-1.70s (Startup static post-B2)", hw1, 1.15, 1.70),
        "HW1_04_17_all": summarize_segment("HW1 0.39-1.70s (Startup static all)", hw1, 0.39, 1.70),
    }

    out_path = D2 / "d2_analysis.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(f"Wrote {out_path}")

    # Compact summary printout
    print("\n=== INVARIANCE & REPRO ===")
    for k, v in out["invariance_and_repro"]["vs_blind_r1"].items():
        print(f"  {k:24s}: exact_tum={v['exact_tum_lines']}/{v['n_poses']}, exact_diag={v['exact_diag_lines']}/{v['n_diag_lines']}, max_pos={v['max_pos_diff_m']:.3e}m")
    for k, v in out["invariance_and_repro"]["tilt_summary_50_57"].items():
        th_s = f"th={v['theta_start_deg']:.3f}->{v['theta_max_deg']:.3f}" if "theta_max_deg" in v else "no_theta"
        print(f"  {k:24s}: tilt={v['tilt_start_deg']:.3f}->{v['tilt_max_deg']:.3f} (end {v['tilt_end_deg']:.3f}) deg, {th_s}")

    print("\n=== SEGMENT COMPARISON TABLE ===")
    print(f"{'Segment':36s} | {'N':>3s} {'Q0':>3s} | {'reg_tr2(med/max)':>17s} | {'C_phi_om':>9s} | {'cos(d,th)':>9s} | {'dB_meas':>7s} {'dB_lid':>7s} {'dB_b2':>7s} {'dB_prp':>7s} | {'err%':>6s}")
    for key, s in out["segments"].items():
        cos_s = f"{s['cos_dlid_th_med']:+.3f}" if s["cos_dlid_th_med"] is not None else "   n/a"
        p = s["proj_along_dB_meas_deg"]
        print(
            f"{s['name']:36s} | {s['n_frames']:3d} {s['q_th_off_frames']:3d} | "
            f"{s['reg_tr2_med']:+7.2f}/{s['reg_tr2_max']:+8.2f} | {s['C_phi_om_med']:+.2e} | {cos_s:>9s} | "
            f"{p['dB_meas']:+7.4f} {p['lid']:+7.4f} {p['b2']:+7.4f} {p['prop']:+7.4f} | {s['closure_err_pct']:6.3f}"
        )


if __name__ == "__main__":
    main()
