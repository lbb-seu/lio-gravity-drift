#!/usr/bin/env python3
"""IE3-D Part 3:
1) PG1 GT indoor quality audit (compare Beltway1 vs ParkingGarage1: refsys RLG IMU vs GT poses, navsatfix stds, static segments, body-vs-world separation)
2) Why bend_z = +-0.11m on spiral segments (high-res theta vs heading, velocity, map tilt, gravity obs z_g)
3) Why sig_rot_x dropped 0.2164 -> 0.1107 deg in 1 scan at t=5.095s (check states.csv P_pre vs P_post)
4) Recompute IE2_PG tilt/NEES/RPE against refsys-RLG-corrected gravity & compare IE2_PG vs IE2_M (Beltway1)
Host: 9950x (container lio-lab, /project). Read-only on ie2 data & dev-set sequences (Beltway1, ParkingGarage1).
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

from eval_odyssey import (
    align_vec_to_z, align_yaw_xyz, associate, load_gt_cal, load_gt_leveled,
    load_states_csv_safe, quat_xyzw_to_R, rot_to_rpy_deg,
)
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


def audit_gt_seq(seq):
    sd = DATASET_ROOT / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    dR_cal, _ = load_gt_cal("odyssey", seq=seq)
    t_rel = gt_t - gt_t[0]

    ref_imu = np.loadtxt(sd / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_gyr = ref_imu[:, 8:11]
    ref_acc = ref_imu[:, 14:17]

    m300 = np.loadtxt(sd / "m300/imu.txt")
    m300_t = m300[:, 0] * 1e-9
    m300_gyr = m300[:, 8:11]
    m300_acc = m300[:, 14:17]

    # NavSatFix std timeline
    nav = np.loadtxt(sd / "refsys/navsatfix.txt")
    nav_t = nav[:, 0] * 1e-9 - gt_t[0]
    nav_std = nav[:, 4:7]  # e/n/u or lat/lon/alt stds (m)

    # Smooth ref_acc / m300_acc per scan
    v_gt = np.gradient(p_lvl, gt_t, axis=0)
    a_gt = np.gradient(v_gt, gt_t, axis=0)
    spd = np.linalg.norm(v_gt, axis=1)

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

    # Fit constant body-frame rotation dR_ref_to_gt (between refsys IMU and lidar_poses_ref) using angular velocity!
    # omega_gt from R_lvl[k]^T R_lvl[k+1]
    w_gt = np.zeros((len(gt_t) - 1, 3))
    for k in range(len(gt_t) - 1):
        dt = gt_t[k + 1] - gt_t[k]
        dR = R_lvl[k].T @ R_lvl[k + 1]
        # exact log SO3
        tr = np.clip((np.trace(dR) - 1.0) * 0.5, -1.0, 1.0)
        ang = math.acos(tr)
        if ang < 1e-8:
            w_gt[k] = np.array([dR[2, 1] - dR[1, 2], dR[0, 2] - dR[2, 0], dR[1, 0] - dR[0, 1]]) / (2.0 * dt)
        else:
            axis = np.array([dR[2, 1] - dR[1, 2], dR[0, 2] - dR[2, 0], dR[1, 0] - dR[0, 1]]) / (2.0 * math.sin(ang))
            w_gt[k] = axis * (ang / dt)

    # Midpoint ref_gyr
    w_ref_mid = 0.5 * (ref_gyr_s[:-1] + ref_gyr_s[1:])
    w_m300_mid = 0.5 * (m300_gyr_s[:-1] + m300_gyr_s[1:])
    # Procrustes R_fit: w_gt ≈ R_fit @ w_ref_mid
    m_turn = np.linalg.norm(w_gt, axis=1) > 0.05
    H = w_ref_mid[m_turn].T @ w_gt[m_turn]
    U, S, Vt = np.linalg.svd(H)
    R_fit_ref = Vt.T @ U.T
    if np.linalg.det(R_fit_ref) < 0:
        Vt[-1, :] *= -1
        R_fit_ref = Vt.T @ U.T
    rpy_ref_to_gt = rot_to_rpy_deg(R_fit_ref)

    # Also check dR_cal vs Procrustes of m300_gyr -> w_gt
    H2 = w_m300_mid[m_turn].T @ w_gt[m_turn]
    U2, _, Vt2 = np.linalg.svd(H2)
    R_fit_m300 = Vt2.T @ U2.T
    if np.linalg.det(R_fit_m300) < 0:
        Vt2[-1, :] *= -1
        R_fit_m300 = Vt2.T @ U2.T
    # Note: R_est_G = R_est_L @ dR_cal => v_L = dR_cal @ v_G => v_G = dR_cal.T @ v_L!
    # So R_fit_m300 should match dR_cal.T!
    rpy_dRcalT = rot_to_rpy_deg(dR_cal.T)
    rpy_m300_fit = rot_to_rpy_deg(R_fit_m300)
    rpy_diff_m300 = rot_to_rpy_deg(R_fit_m300 @ dR_cal)

    # Now compute world-frame gravity implied by refsys IMU WITH and WITHOUT R_fit_ref!
    # g_up_ref_W(t) = R_lvl(t) @ (R_fit_ref @ ref_acc_s(t)) - a_gt(t)
    # Wait: first re-level with mean of g_up_ref_W_corr
    g_raw_W = np.einsum("nij,nj->ni", R_lvl, ref_acc_s) - a_gt
    ref_acc_corr = (R_fit_ref @ ref_acc_s.T).T
    g_corr_W = np.einsum("nij,nj->ni", R_lvl, ref_acc_corr) - a_gt
    R_fix = align_vec_to_z(g_corr_W.mean(0))
    g_corr_W_lvl = (R_fix @ g_corr_W.T).T

    # Smooth g_raw_W and g_corr_W_lvl with 5s moving average to suppress a_gt diff noise
    win = 51
    ker = np.ones(win) / win
    g_raw_sm = np.column_stack([np.convolve(g_raw_W[:, c], ker, mode="same") for c in range(3)])
    g_corr_sm = np.column_stack([np.convolve(g_corr_W_lvl[:, c], ker, mode="same") for c in range(3)])

    e_raw_deg = np.array([tilt_err_from_up(u) * RAD2DEG for u in g_raw_sm])
    e_corr_deg = np.array([tilt_err_from_up(u) * RAD2DEG for u in g_corr_sm])

    # Also check body-frame residual f_ref_corr - R_lvl^T (a_gt + g_W)
    g_mag = float(np.linalg.norm(g_corr_W.mean(0)))
    f_pred = np.einsum("nji,nj->ni", R_lvl, a_gt + np.array([0.0, 0.0, g_mag]))
    res_raw_b = ref_acc_s - f_pred
    res_corr_b = ref_acc_corr - f_pred

    # Check if e_raw_deg correlates with body heading (cos yaw, sin yaw) -> body-fixed extrinsic!
    yaws = np.array([math.atan2(R_lvl[k, 1, 0], R_lvl[k, 0, 0]) for k in range(len(gt_t))])
    # Fit e_W(t) = c_world + R_z(yaw) @ c_body
    # e_W_x = wx + cos(y)*bx - sin(y)*by
    # e_W_y = wy + sin(y)*bx + cos(y)*by
    A = np.zeros((2 * len(gt_t), 4))
    b_raw = np.zeros(2 * len(gt_t))
    b_corr = np.zeros(2 * len(gt_t))
    A[0::2, 0] = 1.0
    A[0::2, 2] = np.cos(yaws)
    A[0::2, 3] = -np.sin(yaws)
    A[1::2, 1] = 1.0
    A[1::2, 2] = np.sin(yaws)
    A[1::2, 3] = np.cos(yaws)
    b_raw[0::2], b_raw[1::2] = e_raw_deg[:, 0], e_raw_deg[:, 1]
    b_corr[0::2], b_corr[1::2] = e_corr_deg[:, 0], e_corr_deg[:, 1]
    x_raw, _, _, _ = np.linalg.lstsq(A, b_raw, rcond=None)
    x_corr, _, _, _ = np.linalg.lstsq(A, b_corr, rcond=None)
    pred_raw = (A @ x_raw).reshape(-1, 2)
    pred_corr = (A @ x_corr).reshape(-1, 2)
    resid_raw_rms = float(np.sqrt(np.mean(np.sum((e_raw_deg - pred_raw) ** 2, axis=1))))
    resid_corr_rms = float(np.sqrt(np.mean(np.sum((e_corr_deg - pred_corr) ** 2, axis=1))))

    print(f"\n================ GT AUDIT: {seq} ================")
    print(f"R_fit (ref_gyr -> w_gt) RPY: [{rpy_ref_to_gt[0]:+.4f}, {rpy_ref_to_gt[1]:+.4f}, {rpy_ref_to_gt[2]:+.4f}] deg")
    print(f"dR_cal.T RPY:                [{rpy_dRcalT[0]:+.4f}, {rpy_dRcalT[1]:+.4f}, {rpy_dRcalT[2]:+.4f}] deg")
    print(f"R_fit (m300_gyr -> w_gt) RPY:[{rpy_m300_fit[0]:+.4f}, {rpy_m300_fit[1]:+.4f}, {rpy_m300_fit[2]:+.4f}] deg (diff={rpy_diff_m300})")
    print(f"5s-sm GT_tilt_vs_ref RAW:  RMS={np.sqrt(np.mean(np.sum(e_raw_deg**2,axis=1))):.4f}d, max={np.linalg.norm(e_raw_deg,axis=1).max():.4f}d")
    print(f"  fit [wx,wy,bx,by]={np.round(x_raw,4)} deg, residual RMS={resid_raw_rms:.4f}d")
    print(f"5s-sm GT_tilt_vs_ref CORR: RMS={np.sqrt(np.mean(np.sum(e_corr_deg**2,axis=1))):.4f}d, max={np.linalg.norm(e_corr_deg,axis=1).max():.4f}d")
    print(f"  fit [wx,wy,bx,by]={np.round(x_corr,4)} deg, residual RMS={resid_corr_rms:.4f}d")
    print(f"navsatfix pos_std (m): min={nav_std.min(0).round(4)}, med={np.median(nav_std,0).round(4)}, p90={np.percentile(nav_std,90,axis=0).round(4)}, max={nav_std.max(0).round(4)}")

    # Print 20s bin summary of navsatfix std + e_corr_deg
    nav_bins = []
    for t0_b in range(0, int(t_rel[-1]) + 1, 20):
        mn = (nav_t >= t0_b) & (nav_t < t0_b + 20)
        mg = (t_rel >= t0_b) & (t_rel < t0_b + 20)
        if not np.any(mg):
            continue
        ns = nav_std[mn].mean(0) if np.any(mn) else np.zeros(3)
        ec = e_corr_deg[mg].mean(0)
        er = e_raw_deg[mg].mean(0)
        # Also yaw range in bin
        yb = np.degrees(yaws[mg])
        nav_bins.append((t0_b, ns, er, ec, float(yb.mean())))
        print(f"  {t0_b:3d}-{t0_b+20:3d}s: nav_std=({ns[0]:.3f},{ns[1]:.3f},{ns[2]:.3f})m | e_raw=({er[0]:+.3f},{er[1]:+.3f})d | e_corr=({ec[0]:+.3f},{ec[1]:+.3f})d (|{np.linalg.norm(ec):.3f}|d)")

    return {
        "seq": seq,
        "t_rel": t_rel,
        "gt_t": gt_t,
        "R_fit_ref_rpy": rpy_ref_to_gt.tolist(),
        "e_raw_deg": e_raw_deg,
        "e_corr_deg": e_corr_deg,
        "nav_std_max": nav_std.max(0).tolist(),
        "nav_std_med": np.median(nav_std, 0).tolist(),
        "x_raw": x_raw.tolist(),
        "x_corr": x_corr.tolist(),
        "resid_raw_rms": resid_raw_rms,
        "resid_corr_rms": resid_corr_rms,
    }


def main():
    bw_gt = audit_gt_seq("Beltway1")
    pg_gt = audit_gt_seq("ParkingGarage1")

    # =========================================================================
    # CORRELATION BETWEEN IE2_PG eW(t) AND PG1 GT_tilt_vs_ref(t)!!
    # =========================================================================
    gt = load_gt_cache("ParkingGarage1")
    diag = load_ie_diag(OUT_IE2 / "IE2_PG/rep1/ie_diag.csv")
    t_d = diag["t_end"]
    ie, ig = associate(t_d, gt["gt_t"], 0.05)
    t_rel = gt["gt_t"][ig] - gt["t0"]
    spd = gt["speed_gt"][ig]
    q = np.column_stack([diag["q_x"][ie], diag["q_y"][ie], diag["q_z"][ie], diag["q_w"][ie]])
    R_est = quat_xyzw_to_R(q)
    R_est_cal = np.einsum("nij,jk->nik", R_est, gt["dR_cal"])

    eW_ie2 = np.zeros((len(ie), 2))
    for k in range(len(ie)):
        u = R_est_cal[k] @ gt["R_lvl"][ig[k], 2, :]
        eW_ie2[k] = tilt_err_from_up(u) * RAD2DEG

    # Compare eW_ie2 against e_gt_corr (= tilt_err_from_up(R_lvl @ f_ref_corr - a_gt))
    # Sign check:
    # u_true_W_ie2 = R_est_cal @ R_lvl^T @ e_z_GT.
    # If true gravity up in GT frame is u_g_GT = R_lvl @ f_ref - a_gt (unit),
    # then R_lvl^T @ e_z_GT != R_lvl^T @ u_g_GT!
    # Specifically, u_g_GT = Exp(-e_gt) @ e_z_GT (check sign of tilt_err_from_up!):
    # tilt_err_from_up(u) = [u_y, -u_x] * ang / horiz = axis of rotation from u to e_z?
    # Check: u = [0, sin(a), cos(a)] -> tilt_err_from_up(u) = [+a, 0]. Exp([+a,0,0]) @ [0,sin(a),cos(a)] = [0, 0, 1] = e_z!
    # So Exp(e_gt) @ u_g_GT = e_z_GT => u_g_GT = Exp(-e_gt) @ e_z_GT.
    # Meanwhile Exp(eW_ie2) @ (R_est_cal @ R_lvl^T @ e_z_GT) = e_z_W.
    # If R_est_cal is PERFECT (maps true up u_g_GT to e_z_W, i.e., R_est_cal @ R_lvl^T @ u_g_GT = e_z_W),
    # then R_est_cal @ R_lvl^T @ e_z_GT = R_est_cal @ R_lvl^T @ Exp(+e_gt) @ u_g_GT ≈ Exp(+R_yaw @ e_gt) @ e_z_W!
    # Wait: R_est_cal has an arbitrary constant yaw R_yaw relative to R_lvl!
    # Let's rotate e_corr_deg into IE2's world frame using the exact global 4-DoF R_yaw!!
    p_W = np.column_stack([diag["p_W_x"][ie], diag["p_W_y"][ie], diag["p_W_z"][ie]])
    m5 = t_rel >= 5.2
    R_yaw_W, _, yaw_W_deg = align_yaw_xyz(p_W[m5], gt["p_lvl"][ig[m5]])
    # R_yaw_W maps IE2 W frame -> GT leveled frame!
    # So eW_ie2 in GT leveled frame is: eW_ie2_gtframe = (R_yaw_W[:2, :2] @ eW_ie2.T).T!
    eW_ie2_gt = (R_yaw_W[:2, :2] @ eW_ie2.T).T
    e_gt_raw = pg_gt["e_raw_deg"][ig]
    e_gt_corr = pg_gt["e_corr_deg"][ig]

    m_eval = (t_rel >= 30.0) & (spd >= 0.5)
    print("\n=== CORRELATION: IE2_PG eW (in GT frame) vs PG1 GT_tilt_vs_refIMU (t>=30s, v>=0.5) ===")
    print(f"Global yaw alignment IE2->GT: {yaw_W_deg:+.3f} deg")
    for label, e_gt in [("GT_raw", e_gt_raw), ("GT_corr", e_gt_corr)]:
        cx = np.corrcoef(eW_ie2_gt[m_eval, 0], e_gt[m_eval, 0])[0, 1]
        cy = np.corrcoef(eW_ie2_gt[m_eval, 1], e_gt[m_eval, 1])[0, 1]
        rms_orig = math.sqrt(np.mean(np.sum(eW_ie2_gt[m_eval] ** 2, axis=1)))
        rms_minus = math.sqrt(np.mean(np.sum((eW_ie2_gt[m_eval] - e_gt[m_eval]) ** 2, axis=1)))
        rms_plus = math.sqrt(np.mean(np.sum((eW_ie2_gt[m_eval] + e_gt[m_eval]) ** 2, axis=1)))
        rms_gt = math.sqrt(np.mean(np.sum(e_gt[m_eval] ** 2, axis=1)))
        print(
            f"  vs {label}: corr_x={cx:+.3f}, corr_y={cy:+.3f} | "
            f"RMS(eW_ie2)={rms_orig:.4f}d, RMS(e_gt)={rms_gt:.4f}d | "
            f"RMS(eW - e_gt)={rms_minus:.4f}d, RMS(eW + e_gt)={rms_plus:.4f}d"
        )

    # Also recompute NEES if we evaluate against refsys-RLG-corrected true gravity (eW_ie2_gt + e_gt_corr vs - e_gt_corr)
    # Wait: let's check sign directly from definition!
    # True up in GT world frame = u_true_gt = g_corr_sm / ||g_corr_sm||.
    # True up in body frame = R_lvl^T @ u_true_gt.
    # True up in IE2 W frame = R_est_cal @ R_lvl^T @ u_true_gt!
    # Let's compute THAT directly with zero sign ambiguity!
    sd = DATASET_ROOT / "ParkingGarage1"
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    ref_imu = np.loadtxt(sd / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_acc = ref_imu[:, 14:17]
    v_gt = np.gradient(p_lvl, gt_t, axis=0)
    a_gt = np.gradient(v_gt, gt_t, axis=0)
    ref_acc_s = np.zeros((len(gt_t), 3))
    for k, tk in enumerate(gt_t):
        i0, i1 = np.searchsorted(ref_t, tk - 0.05), np.searchsorted(ref_t, tk + 0.05)
        if i1 > i0:
            ref_acc_s[k] = ref_acc[i0:i1].mean(0)
    # Using exact R_fit_ref from rpy
    r, p_, y_ = [x * DEG2RAD for x in pg_gt["R_fit_ref_rpy"]]
    Rz = np.array([[math.cos(y_), -math.sin(y_), 0], [math.sin(y_), math.cos(y_), 0], [0, 0, 1]])
    Ry = np.array([[math.cos(p_), 0, math.sin(p_)], [0, 1, 0], [-math.sin(p_), 0, math.cos(p_)]])
    Rx = np.array([[1, 0, 0], [0, math.cos(r), -math.sin(r)], [0, math.sin(r), math.cos(r)]])
    R_fit = Rz @ Ry @ Rx
    g_corr_W = np.einsum("nij,nj->ni", R_lvl, (R_fit @ ref_acc_s.T).T) - a_gt
    ker = np.ones(51) / 51.0
    g_corr_sm = np.column_stack([np.convolve(g_corr_W[:, c], ker, mode="same") for c in range(3)])
    u_true_gt = g_corr_sm / np.linalg.norm(g_corr_sm, axis=1, keepdims=True)
    # Body-frame true gravity from refsys RLG:
    u_true_body = np.einsum("nji,nj->ni", R_lvl, u_true_gt)

    r_eval_floor = (0.05 * DEG2RAD) ** 2
    eW_true_ref = np.zeros((len(ie), 2))
    nees_orig = np.zeros(len(ie))
    nees_ref = np.zeros(len(ie))
    for k in range(len(ie)):
        i_e, i_g = ie[k], ig[k]
        u_orig = R_est_cal[k] @ R_lvl[i_g, 2, :]
        u_ref = R_est_cal[k] @ u_true_body[i_g]
        ew_o = tilt_err_from_up(u_orig)
        ew_r = tilt_err_from_up(u_ref)
        eW_true_ref[k] = ew_r * RAD2DEG

        P3 = np.array([
            [diag["P_3"][i_e], diag["P_rot_34"][i_e], diag["P_rot_35"][i_e]],
            [diag["P_rot_34"][i_e], diag["P_4"][i_e], diag["P_rot_45"][i_e]],
            [diag["P_rot_35"][i_e], diag["P_rot_45"][i_e], diag["P_5"][i_e]],
        ])
        P_th = (R_est[k] @ P3 @ R_est[k].T)[:2, :2]
        R2 = R_est[k, :2, :2]
        W_body = np.diag([(0.004 * diag["omega_x"][i_e]) ** 2, (0.004 * diag["omega_y"][i_e]) ** 2])
        R_eval = r_eval_floor * np.eye(2) + R2 @ W_body @ R2.T
        S = P_th + R_eval
        nees_orig[k] = 0.5 * float(ew_o @ np.linalg.solve(S, ew_o))
        nees_ref[k] = 0.5 * float(ew_r @ np.linalg.solve(S, ew_r))

    print("\n=== DIRECT TEST: IE2_PG evaluated vs GT poses vs refsys-RLG-derived gravity (t>=30s, v>=0.5) ===")
    print(f"  vs GT poses:      |eW| RMS={math.sqrt(np.mean(np.sum(eW_ie2[m_eval]**2,axis=1))):.4f}d, med={np.median(np.linalg.norm(eW_ie2[m_eval],axis=1)):.4f}d, max={np.linalg.norm(eW_ie2[m_eval],axis=1).max():.4f}d | NEES med={np.median(nees_orig[m_eval]):.3f}, mean={np.mean(nees_orig[m_eval]):.3f}")
    print(f"  vs refsys RLG g:  |eW| RMS={math.sqrt(np.mean(np.sum(eW_true_ref[m_eval]**2,axis=1))):.4f}d, med={np.median(np.linalg.norm(eW_true_ref[m_eval],axis=1)):.4f}d, max={np.linalg.norm(eW_true_ref[m_eval],axis=1).max():.4f}d | NEES med={np.median(nees_ref[m_eval]):.3f}, mean={np.mean(nees_ref[m_eval]):.3f}")
    for t0_b in range(0, 230, 20):
        mb = (t_rel >= t0_b) & (t_rel < t0_b + 20) & (spd >= 0.5)
        if not np.any(mb):
            continue
        print(f"  {t0_b:3d}-{t0_b+20:3d}s: vsGT |eW|={np.median(np.linalg.norm(eW_ie2[mb],axis=1)):.3f}d NEES={np.median(nees_orig[mb]):6.2f} | vsRefRLG |eW|={np.median(np.linalg.norm(eW_true_ref[mb],axis=1)):.3f}d NEES={np.median(nees_ref[mb]):6.2f}")

    # =========================================================================
    # SECTION 2: CHECK WHY sig_rot_x DROPPED AT t=5.095s (states.csv P_pre vs P_post)
    # =========================================================================
    st = load_states_csv_safe(OUT_IE2 / "IE2_PG/rep1/states.csv")
    print(f"\n=== states.csv P_pre vs P_post around t=5.095s (shape={st.shape}) ===")
    # Columns in states.csv for IE2:
    # 0:t_beg, 1:t_end, 2:n_imu, 3..5:imu_t, 6:cb, 7:eff, 8:res
    # 9..34 (26 cols): pre state (pos3, q4, vel3, bg3, ba3, g3, offR4, offT3 -> wait let's check!)
    # Earlier we saw total cols = 110:
    # 0..8 (9 cols), pre_state (26 cols: 9..34), post_state (26 cols: 35..60), P_pre (23 cols: 61..83), P_post (23 cols: 84..106), delta_rot (3 cols: 107..109)
    t_st_rel = st[:, 1] - gt["lidar_t0"]
    for k in range(len(st)):
        if 4.75 <= t_st_rel[k] <= 5.45:
            p_pre = st[k, 61:84]
            p_post = st[k, 84:107]
            sr_pre = np.sqrt(p_pre[3:6]) * RAD2DEG
            sr_post = np.sqrt(p_post[3:6]) * RAD2DEG
            sth_pre = np.sqrt(p_pre[21:23]) * RAD2DEG
            sth_post = np.sqrt(p_post[21:23]) * RAD2DEG
            sba_pre = np.sqrt(p_pre[18:21]) / 9.81e-3
            sba_post = np.sqrt(p_post[18:21]) / 9.81e-3
            sv_pre = np.sqrt(p_pre[12:15])
            sv_post = np.sqrt(p_post[12:15])
            print(
                f"t={t_st_rel[k]:5.3f}: s_rot pre=({sr_pre[0]:.4f},{sr_pre[1]:.4f},{sr_pre[2]:.4f}) -> post=({sr_post[0]:.4f},{sr_post[1]:.4f},{sr_post[2]:.4f})d | "
                f"s_th pre=({sth_pre[0]:.4f},{sth_pre[1]:.4f}) -> post=({sth_post[0]:.4f},{sth_post[1]:.4f})d | "
                f"s_v pre=({sv_pre[0]:.3f},{sv_pre[1]:.3f},{sv_pre[2]:.3f}) -> post=({sv_post[0]:.3f},{sv_post[1]:.3f},{sv_post[2]:.3f}) | "
                f"s_ba pre=({sba_pre[0]:.3f},{sba_pre[1]:.3f}) -> post=({sba_post[0]:.3f},{sba_post[1]:.3f})mg"
            )

    # =========================================================================
    # SECTION 3: WHY IS bend_z = +-0.11m ON SPIRAL SEGMENTS?
    # =========================================================================
    print("\n=== WHY bend_z = +-0.11m ON SPIRAL SEGMENTS? Check theta(t) harmonic vs heading & z_g ===")
    # Check theta_x(t), theta_y(t) in body frame!
    # Rotate (theta - theta_mean) into body frame: dth_body = R_z(yaw)^T @ (th - th_mean)
    th_d = np.column_stack([diag["theta_x"][ie], diag["theta_y"][ie]]) * RAD2DEG
    # Also check R_W_est yaw at each frame
    yaws_ie = np.array([math.atan2(R_est[k, 1, 0], R_est[k, 0, 0]) for k in range(len(ie))])
    # Compute step-by-step dz_bend = [(R(th_i)^T R(th_k) - I) dt_M]_z vs body-frame pitch of theta relative to theta_i!
    # Wait: (th_k - th_i) in body frame:
    # Let v_dir_W = dt_M / ||dt_M|| (approx body +X in world frame!)
    # Then dth_y * dx - dth_x * dy = [(th_k - th_i) x dt_M]_z? Wait:
    # ([dth_x, dth_y, 0] x [dx, dy, dz])_z = dth_x * dy - dth_y * dx!
    # Wait: R(dth) = I + [dth]_x, so (R(dth) dt_M)_z = dz + dth_x * dy - dth_y * dx!
    # Wait: for forward motion along body +X: (dx, dy) = ds * (cos psi, sin psi)
    # Then dth_x * dy - dth_y * dx = ds * (dth_x * sin psi - dth_y * cos psi) = -ds * dth_pitch_body!
    # Because body pitch axis is (-sin psi, cos psi)!
    # Let's check the EXACT body-frame pitch & roll components of (theta_k - theta_start) AND of (theta_k - theta_mean) on each segment!
    part1 = json.loads((OUT_IE3D / "part1_rpe_theta.json").read_text())
    segs = part1["runs"]["IE2_PG"]["rep1"]["segs_t5"]
    t_M = np.column_stack([diag["t_M_x"][ie], diag["t_M_y"][ie], diag["t_M_z"][ie]])
    th_rad = np.column_stack([diag["theta_x"][ie], diag["theta_y"][ie]])
    m5_t = t_rel >= 5.0
    ie_m5 = np.where(m5_t)[0]
    for s_obj in segs:
        s = s_obj["seg"]
        t0_s, t1_s = s_obj["t_start_s"], s_obj["t_end_s"]
        ms = (t_rel >= t0_s) & (t_rel <= t1_s)
        idxs = np.where(ms)[0]
        ki = idxs[0]
        # Compute projection of dth = (th_k - th_ki) onto forward axis (roll) and left axis (pitch)
        dth_body_pitch = []
        dth_body_roll = []
        dz_bend_lin = 0.0
        for k in idxs[1:]:
            dtM = t_M[k] - t_M[k - 1]
            ds_xy = math.hypot(dtM[0], dtM[1])
            dth = th_rad[k] - th_rad[ki]
            dz_bend_lin += dth[0] * dtM[1] - dth[1] * dtM[0]
            if ds_xy > 0.05:
                ux, uy = dtM[0] / ds_xy, dtM[1] / ds_xy
                # Forward = (ux, uy), Left = (-uy, ux)
                dth_roll = dth[0] * ux + dth[1] * uy
                dth_pitch = -dth[0] * uy + dth[1] * ux
                dth_body_roll.append(dth_roll * RAD2DEG)
                dth_body_pitch.append(dth_pitch * RAD2DEG)
        # Also check body-frame map tilt rate vs body-frame e_W!
        # Wait: what is the ACTUAL tilt of the map t_M on each segment?
        # Compare IE2_M yaw4dof_z vs IE2_W yaw4dof_z!
        print(
            f"Seg {s} ({t0_s:5.1f}-{t1_s:5.1f}s): dz_bend_lin={dz_bend_lin:+.4f}m | "
            f"mean dth_body_pitch={np.mean(dth_body_pitch):+.4f}d (std={np.std(dth_body_pitch):.4f}d), "
            f"mean dth_body_roll={np.mean(dth_body_roll):+.4f}d (std={np.std(dth_body_roll):.4f}d)"
        )

    # Compare global yaw4dof_z_rmse and xy_rmse of IE2_W vs IE2_M (fixed theta at 5.2s) vs C0_ie_PG!
    t_M_all = np.column_stack([diag["t_M_x"][ie], diag["t_M_y"][ie], diag["t_M_z"][ie]])
    k52 = int(np.searchsorted(t_rel, 5.2))
    R_th52 = R_theta(th_rad[k52])
    t_M_lvl = (R_th52 @ t_M_all.T).T
    for name, pts in [("IE2_W (p_W)", p_W), ("IE2_M (fixed th@5.2s)", t_M_lvl)]:
        R_y, t_y, _ = align_yaw_xyz(pts[m5], gt["p_lvl"][ig[m5]])
        err = (R_y @ pts[m5].T).T + t_y - gt["p_lvl"][ig[m5]]
        z_r = math.sqrt(np.mean(err[:, 2] ** 2))
        xy_r = math.sqrt(np.mean(err[:, 0] ** 2 + err[:, 1] ** 2))
        print(f"Global t>=5.2s 4-DoF RMSE: {name:25s} Z={z_r:.4f} m, XY={xy_r:.4f} m")

    # Also compare IE2_M (Beltway1 rep1) vs IE2_PG (rep1) key covariance/NEES stats!
    print("\n=== Comparison: IE2_M (Beltway1 rep1) vs IE2_PG (PG1 rep1) ===")
    gt_bw = load_gt_cache("Beltway1")
    d_bw = load_ie_diag(OUT_IE2 / "IE2_M/rep1/ie_diag.csv")
    ie_b, ig_b = associate(d_bw["t_end"], gt_bw["gt_t"], 0.05)
    tr_b = gt_bw["gt_t"][ig_b] - gt_bw["t0"]
    sp_b = gt_bw["speed_gt"][ig_b]
    mb = (tr_b >= 30.0) & (sp_b >= 0.5) & ~((tr_b >= 42.9) & (tr_b <= 44.9))
    sigP_b = np.sqrt(0.5 * (d_bw["P_3"][ie_b] + d_bw["P_4"][ie_b])) * RAD2DEG
    sba_b = np.sqrt(0.5 * (d_bw["P_18"][ie_b] + d_bw["P_19"][ie_b])) / 9.81e-3
    sth_b = np.sqrt(0.5 * (d_bw["P_21"][ie_b] + d_bw["P_22"][ie_b])) * RAD2DEG
    print(f"Beltway1 IE2_M rep1 (t>=30s,v>=0.5): sig_P_med={np.median(sigP_b[mb]):.4f}d, sig_th_med={np.median(sth_b[mb]):.4f}d, sig_ba_med={np.median(sba_b[mb]):.3f}mg, ba_end=({d_bw['b_ax'][-1]/9.81e-3:+.2f},{d_bw['b_ay'][-1]/9.81e-3:+.2f})mg")
    sigP_p = np.sqrt(0.5 * (diag["P_3"][ie] + diag["P_4"][ie])) * RAD2DEG
    sba_p = np.sqrt(0.5 * (diag["P_18"][ie] + diag["P_19"][ie])) / 9.81e-3
    sth_p = np.sqrt(0.5 * (diag["P_21"][ie] + diag["P_22"][ie])) * RAD2DEG
    print(f"PG1      IE2_PG rep1 (t>=30s,v>=0.5): sig_P_med={np.median(sigP_p[m_eval]):.4f}d, sig_th_med={np.median(sth_p[m_eval]):.4f}d, sig_ba_med={np.median(sba_p[m_eval]):.3f}mg, ba_end=({diag['b_ax'][-1]/9.81e-3:+.2f},{diag['b_ay'][-1]/9.81e-3:+.2f})mg")

    out_summary = {
        "bw_gt_audit": {k: v for k, v in bw_gt.items() if k not in ("t_rel", "gt_t", "e_raw_deg", "e_corr_deg")},
        "pg_gt_audit": {k: v for k, v in pg_gt.items() if k not in ("t_rel", "gt_t", "e_raw_deg", "e_corr_deg")},
        "ie2_pg_vs_gt_nees_med": round(float(np.median(nees_orig[m_eval])), 4),
        "ie2_pg_vs_gt_nees_mean": round(float(np.mean(nees_orig[m_eval])), 4),
        "ie2_pg_vs_refRLG_nees_med": round(float(np.median(nees_ref[m_eval])), 4),
        "ie2_pg_vs_refRLG_nees_mean": round(float(np.mean(nees_ref[m_eval])), 4),
        "ie2_pg_vs_gt_eW_rms_deg": round(float(math.sqrt(np.mean(np.sum(eW_ie2[m_eval] ** 2, axis=1)))), 4),
        "ie2_pg_vs_refRLG_eW_rms_deg": round(float(math.sqrt(np.mean(np.sum(eW_true_ref[m_eval] ** 2, axis=1)))), 4),
    }
    (OUT_IE3D / "part3_gt_mechanisms.json").write_text(json.dumps(out_summary, indent=2))


if __name__ == "__main__":
    main()
