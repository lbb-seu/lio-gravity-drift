#!/usr/bin/env python3
"""IE3-D Part 2: Complete NEES 8.8 decomposition, z_g / NIS ramp audit, bend_z cause, and PG1 GT quality audit.
Host: 9950x (container lio-lab, /project). Read-only on ie2 data & PG1 GT.
"""
import csv
import json
import math
import os
import pathlib
import sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "4"
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie2")

from eval_odyssey import align_vec_to_z, associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R, rot_to_rpy_deg
from judge_ie2 import load_gt_cache, tilt_err_from_up

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2"
OUT_IE3D = REPO / "outputs/ie3d"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
DPH = RAD2DEG * 3600.0


def exp_so3(w):
    ang2 = float(np.dot(w, w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def R_theta(th):
    return exp_so3(np.array([th[0], th[1], 0.0], dtype=np.float64))


def load_ie_diag(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def main():
    sd = DATASET_ROOT / "ParkingGarage1"
    gt = load_gt_cache("ParkingGarage1")
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    dR_cal = gt["dR_cal"]
    t0_gt = gt["t0"]
    t0_lid = gt["lidar_t0"]

    # =========================================================================
    # SECTION A: NEES 8.76 DECOMPOSITION (exact judge_ie2.py reproduction first)
    # =========================================================================
    nees_reps = {}
    for rep in ("rep1", "rep2", "rep3"):
        diag = load_ie_diag(OUT_IE2 / "IE2_PG" / rep / "ie_diag.csv")
        t_d = diag["t_end"]
        ie, ig = associate(t_d, gt_t, 0.05)

        n = len(ie)
        t_rel = gt_t[ig] - t0_gt
        spd = gt["speed_gt"][ig]
        r_eval_floor = (0.05 * DEG2RAD) ** 2

        q = np.column_stack([diag["q_x"][ie], diag["q_y"][ie], diag["q_z"][ie], diag["q_w"][ie]])
        R_est = quat_xyzw_to_R(q)
        R_est_cal = np.einsum("nij,jk->nik", R_est, dR_cal)

        eW = np.zeros((n, 2))
        eB = np.zeros((n, 2))  # body-frame tilt error [roll_err, pitch_err]
        nees = np.zeros(n)
        nees_no_reval = np.zeros(n)
        nees_x = np.zeros(n)
        nees_y = np.zeros(n)
        sig_P_deg = np.zeros(n)
        sig_Reval_deg = np.zeros(n)
        sig_S_deg = np.zeros(n)
        reval_frac = np.zeros(n)
        sig_rot_b = np.zeros((n, 2))
        nis_pre_xy = np.zeros(n)
        nis_pre_3d = np.zeros(n)
        z_g_err_deg = np.zeros(n)
        z_g_err_b = np.zeros((n, 3))  # z_g - (R_gt_true^T * [0,0,+g]) in body frame (uncalibrated m300 frame!)
        z_g_norm_err = np.zeros(n)
        innov_pre_xy_deg = np.zeros(n)

        # Compute R_g_m300 = R_lvl @ dR_cal^T (true attitude of m300 IMU body frame in leveled world!)
        R_gt_m300 = np.einsum("nij,kj->nik", R_lvl[ig], dR_cal)  # R_lvl @ dR_cal.T

        g_mag = 9.81
        sigma_vsm_rad = 0.3182 * DEG2RAD
        W_eff = 7.0
        sigma_gz = 0.30

        for k in range(n):
            i_e = ie[k]
            i_g = ig[k]
            u_true_W = R_est_cal[k] @ R_lvl[i_g, 2, :]
            e_w = tilt_err_from_up(u_true_W)
            eW[k] = e_w

            # Body-frame tilt error: rotate e_w (in world XY) into body frame!
            # Actually exact body-frame up vector error: gb_est_cal = R_est_cal[k, 2, :], gb_gt = R_lvl[i_g, 2, :]
            # Or in m300 body frame: gb_est = R_est[k, 2, :], gb_gt_m300 = R_gt_m300[k, 2, :]
            # Express e_w in body frame: R_est[k].T @ [e_w[0], e_w[1], 0]
            e_b3 = R_est[k].T @ np.array([e_w[0], e_w[1], 0.0])
            eB[k] = e_b3[:2]

            P3 = np.array([
                [diag["P_3"][i_e], diag["P_rot_34"][i_e], diag["P_rot_35"][i_e]],
                [diag["P_rot_34"][i_e], diag["P_4"][i_e], diag["P_rot_45"][i_e]],
                [diag["P_rot_35"][i_e], diag["P_rot_45"][i_e], diag["P_5"][i_e]],
            ])
            P_th = (R_est[k] @ P3 @ R_est[k].T)[:2, :2]
            R2 = R_est[k, :2, :2]
            wx = diag["omega_x"][i_e]
            wy = diag["omega_y"][i_e]
            W_body = np.diag([(0.004 * wx) ** 2, (0.004 * wy) ** 2])
            R_eval = r_eval_floor * np.eye(2) + R2 @ W_body @ R2.T
            S = P_th + R_eval

            nees[k] = 0.5 * float(e_w @ np.linalg.solve(S, e_w))
            nees_no_reval[k] = 0.5 * float(e_w @ np.linalg.solve(P_th + 1e-18 * np.eye(2), e_w))
            nees_x[k] = (e_w[0] ** 2) / S[0, 0]
            nees_y[k] = (e_w[1] ** 2) / S[1, 1]

            trP = float(np.trace(P_th))
            trR = float(np.trace(R_eval))
            sig_P_deg[k] = math.sqrt(0.5 * trP) * RAD2DEG
            sig_Reval_deg[k] = math.sqrt(0.5 * trR) * RAD2DEG
            sig_S_deg[k] = math.sqrt(0.5 * (trP + trR)) * RAD2DEG
            reval_frac[k] = trR / (trP + trR)
            sig_rot_b[k] = [math.sqrt(diag["P_3"][i_e]) * RAD2DEG, math.sqrt(diag["P_4"][i_e]) * RAD2DEG]

            # Gravity obs z_g accuracy & NIS
            z_g = np.array([diag["z_gx"][i_e], diag["z_gy"][i_e], diag["z_gz"][i_e]])
            g_true_b = R_gt_m300[k].T @ np.array([0.0, 0.0, g_mag])
            z_g_err_b[k] = z_g - g_true_b
            z_g_norm_err[k] = float(np.linalg.norm(z_g) - g_mag)
            c_zg = float(np.clip(np.dot(z_g, g_true_b) / (np.linalg.norm(z_g) * g_mag), -1.0, 1.0))
            z_g_err_deg[k] = math.degrees(math.acos(c_zg))

            gate = diag["gate"][i_e]
            rdy = int(diag["ready"][i_e])
            if rdy == 1 and gate > 1e-4:
                inn = np.array([diag["innov_pre_x"][i_e], diag["innov_pre_y"][i_e], diag["innov_pre_z"][i_e]])
                R_g_xy = (g_mag * g_mag * sigma_vsm_rad * sigma_vsm_rad * W_eff) / gate
                R_g_z = (sigma_gz * sigma_gz) / gate
                Rg = np.diag([R_g_xy, R_g_xy, R_g_z])
                # Approximate S_g = H_rot P_rot H_rot^T + P_ba + R_g (ignoring cross-cov for quick NIS)
                ub = R_est[k].T @ np.array([0.0, 0.0, g_mag])
                K_ub = np.array([[0.0, -ub[2], ub[1]], [ub[2], 0.0, -ub[0]], [-ub[1], ub[0], 0.0]])
                P_ba = np.diag([diag["P_18"][i_e], diag["P_19"][i_e], diag["P_20"][i_e]])
                Sg = K_ub @ P3 @ K_ub.T + P_ba + Rg
                nis_pre_3d[k] = float(inn @ np.linalg.solve(Sg, inn)) / 3.0
                nis_pre_xy[k] = float(inn[:2] @ np.linalg.solve(Sg[:2, :2], inn[:2])) / 2.0
                innov_pre_xy_deg[k] = math.degrees(math.hypot(inn[0], inn[1]) / g_mag)

        m_eval = (t_rel >= 30.0) & (spd >= 0.5)
        nees_reps[rep] = {
            "n_eval": int(m_eval.sum()),
            "nees_med": round(float(np.median(nees[m_eval])), 4),
            "nees_mean": round(float(np.mean(nees[m_eval])), 4),
            "nees_p90": round(float(np.percentile(nees[m_eval], 90)), 4),
            "nees_no_reval_med": round(float(np.median(nees_no_reval[m_eval])), 4),
            "nees_no_reval_mean": round(float(np.mean(nees_no_reval[m_eval])), 4),
            "eW_rms_deg": round(float(np.sqrt(np.mean(np.sum((eW[m_eval] * RAD2DEG) ** 2, axis=1)))), 4),
            "eW_med_deg": round(float(np.median(np.linalg.norm(eW[m_eval] * RAD2DEG, axis=1))), 4),
            "sig_P_med_deg": round(float(np.median(sig_P_deg[m_eval])), 4),
            "sig_Reval_med_deg": round(float(np.median(sig_Reval_deg[m_eval])), 4),
            "sig_S_med_deg": round(float(np.median(sig_S_deg[m_eval])), 4),
            "reval_frac_med": round(float(np.median(reval_frac[m_eval])), 4),
            "nis_xy_med": round(float(np.median(nis_pre_xy[m_eval])), 4),
            "nis_xy_mean": round(float(np.mean(nis_pre_xy[m_eval])), 4),
            "z_g_err_med_deg": round(float(np.median(z_g_err_deg[m_eval])), 4),
            "z_g_err_rms_deg": round(float(np.sqrt(np.mean(z_g_err_deg[m_eval] ** 2))), 4),
        }

        if rep == "rep1":
            # Save detailed rep1 arrays for deep breakdown
            r1 = {
                "diag": diag, "ie": ie, "ig": ig, "t_rel": t_rel, "spd": spd,
                "eW_deg": eW * RAD2DEG, "eB_deg": eB * RAD2DEG,
                "nees": nees, "nees_no_reval": nees_no_reval,
                "sig_P_deg": sig_P_deg, "sig_Reval_deg": sig_Reval_deg, "sig_S_deg": sig_S_deg,
                "reval_frac": reval_frac, "sig_rot_b": sig_rot_b,
                "nis_pre_xy": nis_pre_xy, "nis_pre_3d": nis_pre_3d,
                "z_g_err_deg": z_g_err_deg, "z_g_err_b": z_g_err_b,
                "z_g_norm_err": z_g_norm_err, "innov_pre_xy_deg": innov_pre_xy_deg,
                "R_est": R_est, "R_gt_m300": R_gt_m300,
            }

    print("=== NEES Summary across IE2_PG rep1..3 (exact judge_ie2.py mask: t>=30s & v>=0.5m/s) ===")
    for rep, v in nees_reps.items():
        print(rep, v)
    print(
        "3-rep mean: NEES_med={:.4f}, NEES_mean={:.4f}, NEES_noReval_med={:.4f}".format(
            np.mean([nees_reps[r]["nees_med"] for r in nees_reps]),
            np.mean([nees_reps[r]["nees_mean"] for r in nees_reps]),
            np.mean([nees_reps[r]["nees_no_reval_med"] for r in nees_reps]),
        )
    )

    # =========================================================================
    # SECTION B: TIME & SEGMENT BREAKDOWN OF NEES, b_a, b_g, gate, z_g, NIS
    # =========================================================================
    diag = r1["diag"]
    ie, ig = r1["ie"], r1["ig"]
    t_rel, spd = r1["t_rel"], r1["spd"]
    ba_mg = np.column_stack([diag["b_ax"][ie], diag["b_ay"][ie], diag["b_az"][ie]]) / 9.81e-3
    bg_dph = np.column_stack([diag["b_gx"][ie], diag["b_gy"][ie], diag["b_gz"][ie]]) * DPH
    s_ba_mg = np.sqrt(np.column_stack([diag["P_18"][ie], diag["P_19"][ie], diag["P_20"][ie]])) / 9.81e-3
    s_bg_dph = np.sqrt(np.column_stack([diag["P_15"][ie], diag["P_16"][ie], diag["P_17"][ie]])) * DPH
    s_th_deg = np.sqrt(np.column_stack([diag["P_21"][ie], diag["P_22"][ie]])) * RAD2DEG
    gate = diag["gate"][ie]
    omega_dps = np.column_stack([diag["omega_x"][ie], diag["omega_y"][ie], diag["omega_z"][ie]]) * RAD2DEG

    print("\n=== NEES & State Breakdown by 20s Time Bins (rep1, ALL frames vs moving v>=0.5) ===")
    print("Bin        n_mv   z_span     v_mv  omega_z | NEES_med NEES_mn noRev | |eW|_med sig_P  sig_R  R_fr | ba_x   ba_y  s_ba | bg_x  bg_y | gate_mn nis_xy zg_err")
    bins_report = []
    for t0_b in range(0, 230, 20):
        mb = (t_rel >= t0_b) & (t_rel < t0_b + 20)
        mm = mb & (spd >= 0.5)
        if not np.any(mb):
            continue
        use = mm if np.any(mm) else mb
        z_b = p_lvl[ig[mb], 2]
        rec = {
            "bin": f"{t0_b:3d}-{t0_b+20:3d}s",
            "n_mv": int(mm.sum()),
            "z0": round(float(z_b[0]), 1), "z1": round(float(z_b[-1]), 1),
            "v_mv": round(float(spd[use].mean()), 2),
            "wz_mean_dps": round(float(omega_dps[use, 2].mean()), 1),
            "nees_med": round(float(np.median(r1["nees"][use])), 2),
            "nees_mean": round(float(np.mean(r1["nees"][use])), 2),
            "nees_noR_med": round(float(np.median(r1["nees_no_reval"][use])), 2),
            "eW_med_deg": round(float(np.median(np.linalg.norm(r1["eW_deg"][use], axis=1))), 3),
            "sig_P_deg": round(float(np.median(r1["sig_P_deg"][use])), 4),
            "sig_R_deg": round(float(np.median(r1["sig_Reval_deg"][use])), 4),
            "reval_fr": round(float(np.median(r1["reval_frac"][use])), 2),
            "ba_x_mg": round(float(ba_mg[use, 0].mean()), 2),
            "ba_y_mg": round(float(ba_mg[use, 1].mean()), 2),
            "s_ba_mg": round(float(s_ba_mg[use, :2].mean()), 2),
            "bg_x_dph": round(float(bg_dph[use, 0].mean()), 1),
            "bg_y_dph": round(float(bg_dph[use, 1].mean()), 1),
            "gate_mn": round(float(gate[use].mean()), 3),
            "nis_xy_med": round(float(np.median(r1["nis_pre_xy"][use])), 3),
            "zg_err_med": round(float(np.median(r1["z_g_err_deg"][use])), 3),
            "eB_x_mn": round(float(r1["eB_deg"][use, 0].mean()), 3),
            "eB_y_mn": round(float(r1["eB_deg"][use, 1].mean()), 3),
            "zg_err_bx_mg": round(float(r1["z_g_err_b"][use, 0].mean() / 9.81e-3), 2),
            "zg_err_by_mg": round(float(r1["z_g_err_b"][use, 1].mean() / 9.81e-3), 2),
            "zg_err_bz_mg": round(float(r1["z_g_err_b"][use, 2].mean() / 9.81e-3), 2),
        }
        bins_report.append(rec)
        print(
            f"{rec['bin']:>8s} {rec['n_mv']:4d} {rec['z0']:4.1f}->{rec['z1']:4.1f} {rec['v_mv']:5.2f} {rec['wz_mean_dps']:+7.1f} | "
            f"{rec['nees_med']:8.2f} {rec['nees_mean']:7.2f} {rec['nees_noR_med']:6.1f} | "
            f"{rec['eW_med_deg']:7.3f}d {rec['sig_P_deg']:6.4f} {rec['sig_R_deg']:6.4f} {rec['reval_fr']:5.2f} | "
            f"{rec['ba_x_mg']:+6.2f} {rec['ba_y_mg']:+6.2f} {rec['s_ba_mg']:5.2f} | "
            f"{rec['bg_x_dph']:+5.1f} {rec['bg_y_dph']:+5.1f} | "
            f"{rec['gate_mn']:7.3f} {rec['nis_xy_med']:6.3f} {rec['zg_err_med']:6.3f}d"
        )

    # Also break down by the 5 RPE 100m segments + post-Seg4 tail (191.5-225s)!
    part1 = json.loads((OUT_IE3D / "part1_rpe_theta.json").read_text())
    segs = part1["runs"]["IE2_PG"]["rep1"]["segs_t5"]
    seg_windows = [(s["t_start_s"], s["t_end_s"], f"Seg{s['seg']}") for s in segs]
    seg_windows.append((segs[-1]["t_end_s"], 230.0, "Tail"))
    print("\n=== NEES & Body-Frame Tilt / z_g Bias by 100m Segment (rep1) ===")
    seg_nees_report = []
    for t0_s, t1_s, name in seg_windows:
        ms = (t_rel >= t0_s) & (t_rel < t1_s) & (spd >= 0.5)
        if not np.any(ms):
            continue
        rec = {
            "seg": name, "t0": t0_s, "t1": t1_s, "n_mv": int(ms.sum()),
            "wz_mean_dps": round(float(omega_dps[ms, 2].mean()), 2),
            "nees_med": round(float(np.median(r1["nees"][ms])), 2),
            "nees_mean": round(float(np.mean(r1["nees"][ms])), 2),
            "eW_med_deg": round(float(np.median(np.linalg.norm(r1["eW_deg"][ms], axis=1))), 3),
            "eW_rms_deg": round(float(np.sqrt(np.mean(np.sum(r1["eW_deg"][ms] ** 2, axis=1)))), 3),
            "eB_x_mean_deg": round(float(r1["eB_deg"][ms, 0].mean()), 3),
            "eB_y_mean_deg": round(float(r1["eB_deg"][ms, 1].mean()), 3),
            "sig_P_med_deg": round(float(np.median(r1["sig_P_deg"][ms])), 4),
            "sig_S_med_deg": round(float(np.median(r1["sig_S_deg"][ms])), 4),
            "ba_mean_mg": [round(float(ba_mg[ms, c].mean()), 2) for c in range(3)],
            "s_ba_mean_mg": [round(float(s_ba_mg[ms, c].mean()), 2) for c in range(3)],
            "bg_mean_dph": [round(float(bg_dph[ms, c].mean()), 1) for c in range(3)],
            "zg_err_b_mean_mg": [round(float(r1["z_g_err_b"][ms, c].mean() / 9.81e-3), 2) for c in range(3)],
            "zg_err_b_rms_mg": [round(float(np.sqrt(np.mean((r1["z_g_err_b"][ms, c] / 9.81e-3) ** 2))), 2) for c in range(3)],
            "zg_err_deg_med": round(float(np.median(r1["z_g_err_deg"][ms])), 3),
            "gate_mean": round(float(gate[ms].mean()), 3),
            "gate_min": round(float(gate[ms].min()), 3),
            "nis_xy_med": round(float(np.median(r1["nis_pre_xy"][ms])), 3),
            "nis_xy_mean": round(float(np.mean(r1["nis_pre_xy"][ms])), 3),
        }
        seg_nees_report.append(rec)
        print(
            f"{name:5s} ({t0_s:5.1f}-{t1_s:5.1f}s) n={rec['n_mv']:3d} wz={rec['wz_mean_dps']:+6.1f}d/s | "
            f"NEES={rec['nees_med']:6.2f}({rec['nees_mean']:6.2f}) |eW|={rec['eW_med_deg']:.3f}d sigP={rec['sig_P_med_deg']:.4f}d | "
            f"eB=({rec['eB_x_mean_deg']:+.3f},{rec['eB_y_mean_deg']:+.3f})d | "
            f"ba=({rec['ba_mean_mg'][0]:+.2f},{rec['ba_mean_mg'][1]:+.2f})mg s_ba={rec['s_ba_mean_mg'][0]:.2f} | "
            f"zg_err_b=({rec['zg_err_b_mean_mg'][0]:+.1f},{rec['zg_err_b_mean_mg'][1]:+.1f},{rec['zg_err_b_mean_mg'][2]:+.1f})mg "
            f"zg_deg={rec['zg_err_deg_med']:.3f}d gate={rec['gate_mean']:.3f} nis={rec['nis_xy_med']:.3f}"
        )

    # =========================================================================
    # SECTION C: COMPARE m300 IMU vs REFSYS IMU vs GT -> TRUE m300 BIAS & PG1 GT QUALITY!
    # =========================================================================
    print("\n=== PG1 GT Quality & True m300 Bias Audit ===")
    ref_imu = np.loadtxt(sd / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_gyr = ref_imu[:, 8:11]
    ref_acc = ref_imu[:, 14:17]

    m300 = np.loadtxt(sd / "m300/imu.txt")
    m300_t = m300[:, 0] * 1e-9
    m300_gyr = m300[:, 8:11]
    m300_acc = m300[:, 14:17]

    # 1. Check refsys/imu.txt gravity consistency with GT poses (R_lvl, p_lvl)!
    # Compute smooth v_gt, a_gt from p_lvl (10 Hz)
    v_gt = np.gradient(p_lvl, gt_t, axis=0)
    a_gt = np.gradient(v_gt, gt_t, axis=0)
    # Average ref_acc and m300_acc in +-0.05s window around each gt_t
    ref_acc_s = np.zeros((len(gt_t), 3))
    ref_gyr_s = np.zeros((len(gt_t), 3))
    m300_acc_s = np.zeros((len(gt_t), 3))
    m300_gyr_s = np.zeros((len(gt_t), 3))
    for k, tk in enumerate(gt_t):
        i0, i1 = np.searchsorted(ref_t, tk - 0.05), np.searchsorted(ref_t, tk + 0.05)
        if i1 > i0:
            ref_acc_s[k] = ref_acc[i0:i1].mean(0)
            ref_gyr_s[k] = ref_gyr[i0:i1].mean(0)
        j0, j1 = np.searchsorted(m300_t, tk - 0.05), np.searchsorted(m300_t, tk + 0.05)
        if j1 > j0:
            m300_acc_s[k] = m300_acc[j0:j1].mean(0)
            m300_gyr_s[k] = m300_gyr[j0:j1].mean(0)

    # True gravity in GT leveled frame as implied by refsys RLG IMU:
    # g_up_ref_W(t) = R_lvl(t) @ ref_acc_s(t) - a_gt(t)
    # (Should be constant [0, 0, +g] if R_lvl(t) has zero tilt error!)
    g_up_ref_W = np.einsum("nij,nj->ni", R_lvl, ref_acc_s) - a_gt
    # Same for m300 (rotated into refsys body frame via dR_cal^T? Wait: R_est_G = R_est_L @ dR_cal => p_L = dR_cal @ p_G => v_G = dR_cal.T @ v_L!
    # Wait let's verify orientation of dR_cal! R_lvl is R_W_G. R_W_L = R_W_G @ dR_cal.T. So a_W = R_W_L @ a_L = R_lvl @ dR_cal.T @ m300_acc!)
    R_lvl_m300 = np.einsum("nij,kj->nik", R_lvl, dR_cal)
    g_up_m300_W = np.einsum("nij,nj->ni", R_lvl_m300, m300_acc_s) - a_gt

    # Also compute true body-frame m300 specific force residual:
    # f_m300_true = R_lvl_m300^T @ (a_gt + [0, 0, g_ref_mag])
    g_ref_mag = float(np.linalg.norm(g_up_ref_W.mean(0)))
    f_ref_pred = np.einsum("nji,nj->ni", R_lvl, a_gt + np.array([0.0, 0.0, g_ref_mag]))
    f_m300_pred = np.einsum("nji,nj->ni", R_lvl_m300, a_gt + np.array([0.0, 0.0, g_ref_mag]))
    ba_m300_true_est = m300_acc_s - f_m300_pred  # m/s^2 in m300 body frame (approx b_a_true + noise)
    ba_ref_res = ref_acc_s - f_ref_pred

    # Check static segments (spd < 0.05 m/s) for ultra-clean gravity & bias measurement!
    t_gt_rel = gt_t - t0_gt
    m_stat = gt["speed_gt"] < 0.05
    print(f"g_ref_mag = {g_ref_mag:.5f} m/s^2 | static frames (v<0.05): {m_stat.sum()}/{len(gt_t)}")
    print("Static time intervals (v<0.05):")
    stat_idx = np.where(m_stat)[0]
    if len(stat_idx) > 0:
        splits = np.where(np.diff(stat_idx) > 5)[0] + 1
        for blk in np.split(stat_idx, splits):
            if len(blk) >= 5:
                t_a_b, t_b_b = t_gt_rel[blk[0]], t_gt_rel[blk[-1]]
                u_ref = g_up_ref_W[blk].mean(0)
                e_gt_ref = tilt_err_from_up(u_ref) * RAD2DEG
                u_m3 = g_up_m300_W[blk].mean(0)
                e_gt_m3 = tilt_err_from_up(u_m3) * RAD2DEG
                ba_m3_b = ba_m300_true_est[blk].mean(0) / 9.81e-3
                gyr_m3_b = m300_gyr_s[blk].mean(0) * DPH
                gyr_ref_b = ref_gyr_s[blk].mean(0) * DPH
                print(
                    f"  t=[{t_a_b:5.1f},{t_b_b:5.1f}]s (n={len(blk):3d}, z={p_lvl[blk,2].mean():4.1f}m): "
                    f"GT_tilt_vs_refIMU=({e_gt_ref[0]:+.3f},{e_gt_ref[1]:+.3f})d |{np.linalg.norm(e_gt_ref):.3f}d| "
                    f"m300_ba=({ba_m3_b[0]:+.2f},{ba_m3_b[1]:+.2f},{ba_m3_b[2]:+.2f})mg "
                    f"m300_bg=({gyr_m3_b[0]:+.1f},{gyr_m3_b[1]:+.1f},{gyr_m3_b[2]:+.1f})dph "
                    f"ref_bg=({gyr_ref_b[0]:+.1f},{gyr_ref_b[1]:+.1f},{gyr_ref_b[2]:+.1f})dph"
                )

    # Check 20s-binned GT tilt vs refsys RLG IMU across the WHOLE sequence!
    print("\n=== GT Tilt Drift vs refsys RLG IMU (20s bins, using R_lvl @ f_ref - a_gt) ===")
    gt_bins = []
    for t0_b in range(0, 230, 20):
        mb = (t_gt_rel >= t0_b) & (t_gt_rel < t0_b + 20)
        if not np.any(mb):
            continue
        u_ref = g_up_ref_W[mb].mean(0)
        e_gt_ref = tilt_err_from_up(u_ref) * RAD2DEG
        u_m3 = g_up_m300_W[mb].mean(0)
        e_gt_m3 = tilt_err_from_up(u_m3) * RAD2DEG
        ba_m3_b = ba_m300_true_est[mb].mean(0) / 9.81e-3
        # Also check GT angular rate vs refsys gyro!
        # R_gt[k]^T R_gt[k+1] = exp(omega_gt * dt)
        idxs = np.where(mb)[0]
        w_gt_list = []
        for ii in idxs[:-1]:
            if ii + 1 < len(gt_t):
                dt_g = gt_t[ii + 1] - gt_t[ii]
                dR = R_lvl[ii].T @ R_lvl[ii + 1]
                # log SO3 small angle
                w_vec = np.array([dR[2, 1] - dR[1, 2], dR[0, 2] - dR[2, 0], dR[1, 0] - dR[0, 1]]) / (2.0 * dt_g)
                w_gt_list.append(w_vec)
        w_err_dph = (ref_gyr_s[idxs[:-1]] - np.array(w_gt_list)).mean(0) * DPH if w_gt_list else np.zeros(3)
        gt_bins.append({
            "bin": f"{t0_b:3d}-{t0_b+20:3d}s",
            "gt_tilt_vs_ref_deg": [round(float(e_gt_ref[0]), 4), round(float(e_gt_ref[1]), 4)],
            "gt_tilt_norm_deg": round(float(np.linalg.norm(e_gt_ref)), 4),
            "m300_ba_est_mg": [round(float(x), 2) for x in ba_m3_b],
            "ref_gyr_minus_gt_dph": [round(float(x), 1) for x in w_err_dph],
        })
        print(
            f"{t0_b:3d}-{t0_b+20:3d}s: GT_tilt_vs_ref=({e_gt_ref[0]:+.3f},{e_gt_ref[1]:+.3f})d (|{np.linalg.norm(e_gt_ref):.3f}|d) | "
            f"m300_W_tilt=({e_gt_m3[0]:+.3f},{e_gt_m3[1]:+.3f})d | "
            f"m300_ba_est=({ba_m3_b[0]:+.2f},{ba_m3_b[1]:+.2f},{ba_m3_b[2]:+.2f})mg | "
            f"ref_gyr-GT=({w_err_dph[0]:+.1f},{w_err_dph[1]:+.1f},{w_err_dph[2]:+.1f})dph"
        )

    # Also check navsatfix.txt status / covariance in PG1!
    nav_path = sd / "refsys/navsatfix.txt"
    nav_info = {}
    if nav_path.exists():
        lines = nav_path.read_text().splitlines()
        nav_info["n_lines"] = len(lines)
        nav_info["head"] = lines[:3]
        try:
            nav = np.loadtxt(nav_path)
            if nav.ndim == 2 and nav.shape[1] >= 10:
                nav_t = nav[:, 0] * 1e-9 - t0_gt
                # check columns
                nav_info["shape"] = list(nav.shape)
                nav_info["t_span"] = [round(float(nav_t[0]), 2), round(float(nav_t[-1]), 2)]
                nav_info["col1_unique"] = np.unique(nav[:, 1]).tolist()[:10]
        except Exception as ex:
            nav_info["parse_err"] = str(ex)
    print("\n=== navsatfix.txt info ===", nav_info)

    # Also check: compare m300_ba_true_est (overall mean & static) vs IE2_PG estimated ba!
    print("\n=== True m300 bias vs IE2_PG estimated ba/bg ===")
    m_all_good = np.ones(len(gt_t), dtype=bool)
    ba_m300_all = ba_m300_true_est.mean(0) / 9.81e-3
    ba_m300_stat = ba_m300_true_est[m_stat].mean(0) / 9.81e-3 if m_stat.sum() > 0 else np.zeros(3)
    print(f"m300 true ba (all-seq mean):  ({ba_m300_all[0]:+.2f}, {ba_m300_all[1]:+.2f}, {ba_m300_all[2]:+.2f}) mg")
    print(f"m300 true ba (static mean):   ({ba_m300_stat[0]:+.2f}, {ba_m300_stat[1]:+.2f}, {ba_m300_stat[2]:+.2f}) mg")
    print(f"IE2_PG rep1 ba (end):         ({ba_mg[-1,0]:+.2f}, {ba_mg[-1,1]:+.2f}, {ba_mg[-1,2]:+.2f}) mg")
    print(f"IE2_PG rep1 ba (t=30..220s):  ({ba_mg[t_rel>=30,0].mean():+.2f}, {ba_mg[t_rel>=30,1].mean():+.2f}, {ba_mg[t_rel>=30,2].mean():+.2f}) mg")
    # Also compute true m300 bg from static segments and full sequence
    bg_m300_stat = m300_gyr_s[m_stat].mean(0) * DPH if m_stat.sum() > 0 else np.zeros(3)
    print(f"m300 true bg (static mean):   ({bg_m300_stat[0]:+.1f}, {bg_m300_stat[1]:+.1f}, {bg_m300_stat[2]:+.1f}) dph")
    print(f"IE2_PG rep1 bg (t=30..220s):  ({bg_dph[t_rel>=30,0].mean():+.1f}, {bg_dph[t_rel>=30,1].mean():+.1f}, {bg_dph[t_rel>=30,2].mean():+.1f}) dph")
    print(f"IE2_PG rep1 bg (end):         ({bg_dph[-1,0]:+.1f}, {bg_dph[-1,1]:+.1f}, {bg_dph[-1,2]:+.1f}) dph")

    # Save JSON summary
    out = {
        "nees_reps": nees_reps,
        "bins_20s": bins_report,
        "seg_nees": seg_nees_report,
        "gt_bins": gt_bins,
        "nav_info": nav_info,
        "g_ref_mag": round(g_ref_mag, 5),
        "m300_ba_all_mg": [round(float(x), 3) for x in ba_m300_all],
        "m300_ba_stat_mg": [round(float(x), 3) for x in ba_m300_stat],
        "m300_bg_stat_dph": [round(float(x), 2) for x in bg_m300_stat],
    }
    (OUT_IE3D / "part2_nees_gt.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
