#!/usr/bin/env python3
"""IE3S-D Part 5: 11-state (rot, bg, ba, theta) reduced EKF 2x2 factorial ablation (A x B) on PG1.
Validates (A=0, B=0) against actual IE2_PG/rep1 and (A=1, B=1) against actual IE3S_PG/rep1,
then evaluates the two counterfactual off-diagonals:
  - (A=1, B=0): IE3S correlated-prior startup + pre-B2 gravity obs
  - (A=0, B=1): IE-2 re-leveling startup + post-B2 gravity obs
Also computes exact t>=5s 100m RPE and Z RMSE for all 4 cells by integrating IE2's t_M with each cell's Theta(t).
Host: 9950x (container lio-lab, /project). Read-only on existing data.
"""
import csv
import json
import math
import os
import pathlib
import sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "8"
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie2")

from eval_odyssey import align_yaw_xyz, associate, quat_xyzw_to_R
from metrics_step1 import rpe_100m
from judge_ie2 import load_gt_cache

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2/IE2_PG/rep1"
OUT_IE3S = REPO / "outputs/ie3s/IE3S_PG/rep1"
OUT_DIR = REPO / "outputs/ie3sd"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")

RAD2DEG = 180.0 / math.pi
DEG2RAD = math.pi / 180.0
DPH = RAD2DEG * 3600.0
G_MAG = 9.81
MPS2_TO_MG = 1000.0 / G_MAG


def exp_so3(w):
    ang2 = float(np.dot(w, w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def log_so3(R):
    c = max(-1.0, min(1.0, 0.5 * (float(np.trace(R)) - 1.0)))
    ang = math.acos(c)
    if ang < 1e-8:
        return 0.5 * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    return (ang / (2.0 * math.sin(ang))) * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])


def hat(v):
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])


def R_theta(th):
    return exp_so3(np.array([th[0], th[1], 0.0], dtype=np.float64))


def matched_kernel_weights(t_win):
    W = len(t_win)
    w = np.zeros(W, dtype=np.float64)
    s = t_win - t_win[0]
    tau = s - np.mean(s)
    D = float(np.dot(tau, tau))
    if D <= 1e-12:
        w[W // 2] = 1.0
        return w
    w_tilde = np.zeros(W + 1, dtype=np.float64)
    for j in range(1, W):
        w_tilde[j] = ((t_win[j] - t_win[j - 1]) / D) * float(np.sum(tau[j:]))
    for i in range(W):
        w[i] = 0.5 * (w_tilde[i] + w_tilde[i + 1])
    ws = float(np.sum(w))
    if ws > 1e-12:
        w /= ws
    return w


def load_csv_dict(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def load_states_safe(st_path):
    rows = []
    with open(st_path, "r") as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) >= 107:
                try:
                    rows.append([float(x) for x in parts[:107]])
                except ValueError:
                    pass
    return np.array(rows, dtype=np.float64)


def make_poses(p, R):
    N = len(p)
    T = np.repeat(np.eye(4)[None, :, :], N, axis=0)
    T[:, :3, :3] = R
    T[:, :3, 3] = p
    return T


def eval_theta_metrics_t5(t_e, p_M, R_M_cal, th_rad, gt):
    """Integrate p_W from (p_M, th_rad), compute exact judge_ie2 t>=5s RPE, Z RMSE, and per-segment RPE."""
    N = len(t_e)
    p_W = np.zeros((N, 3))
    p_W[0] = p_M[0]
    R_W_cal = np.zeros((N, 3, 3))
    R_W_cal[0] = R_theta(th_rad[0]) @ R_M_cal[0]
    for k in range(1, N):
        Rth = R_theta(th_rad[k])
        p_W[k] = p_W[k - 1] + Rth @ (p_M[k] - p_M[k - 1])
        R_W_cal[k] = Rth @ R_M_cal[k]

    ie, ig = associate(t_e, gt["gt_t"], 0.05)
    t_assoc = gt["gt_t"][ig]
    m5 = t_assoc >= (gt["lidar_t0"] + 5.0)
    ie_s, ig_s = ie[m5], ig[m5]

    p_e = p_W[ie_s]
    R_e = R_W_cal[ie_s]
    p_g = gt["p_lvl"][ig_s]
    R_g = gt["R_lvl"][ig_s]

    E_s = make_poses(p_e, R_e)
    G_s = make_poses(p_g, R_g)
    E_s = np.linalg.inv(E_s[0]) @ E_s
    G_s = np.linalg.inv(G_s[0]) @ G_s
    rpe_rms, segs = rpe_100m(E_s, G_s, delta=100.0)

    R_yaw, t_yaw, _ = align_yaw_xyz(p_e, p_g)
    p_e_w = (R_yaw @ p_e.T).T + t_yaw[None, :]
    z_rmse = float(np.sqrt(np.mean((p_e_w[:, 2] - p_g[:, 2]) ** 2)))
    return float(rpe_rms), z_rmse, [float(s[4]) for s in segs]


def precompute_imu_chunks(d2, st2, imu_t, imu_gyr, imu_acc):
    n = len(d2["t_end"])
    t_st = st2[:, 1]
    idx_st = np.clip(np.searchsorted(t_st, d2["t_end"]), 0, len(t_st) - 1)
    chunks = []
    last_t_end = -1.0
    for k in range(n):
        t_end = float(d2["t_end"][k])
        row = st2[idx_st[k]]
        if abs(row[1] - t_end) < 1e-4:
            t_beg = float(row[0])
            i0 = int(np.searchsorted(imu_t, float(row[3]) - 1e-6))
            i1 = int(np.searchsorted(imu_t, float(row[4]) + 1e-6))
        else:
            t_beg = last_t_end if last_t_end > 0 else t_end - 0.1
            i0 = int(np.searchsorted(imu_t, t_beg))
            i1 = int(np.searchsorted(imu_t, t_end))
        chunks.append((t_beg, t_end, imu_t[i0:i1], imu_gyr[i0:i1], imu_acc[i0:i1]))
        last_t_end = t_end
    return chunks


def run_reduced_ekf(d2, R_M_seq, t_M_seq, chunks, mode_A, mode_B, sigma_lidar_deg=0.015):
    """Run 11-state [rot(3), bg(3), ba(3), theta(2)] EKF matching ie_ikfom + ie_gravity_obs.
    mode_A = 0 (IE-2 dynamic-start re-leveling & theta_frozen on [1.19, 5.09)s & ba_frozen on [0, 5.09)s)
    mode_A = 1 (IE3S correlated P0, bg=0, no freeze, no re-leveling)
    mode_B = 0 (pre-B2 gravity obs)
    mode_B = 1 (post-B2 gravity obs)
    """
    n = len(d2["t_end"])
    el = d2["elapsed_s"]
    v_norm_arr = np.linalg.norm(np.column_stack([d2["v_x"], d2["v_y"], d2["v_z"]]), axis=1)
    ds_arr = d2["ds"]

    # Constants from config
    gyr_cov = 1.9039e-9
    b_gyr_cov_xy = 1.4e-12
    b_gyr_cov_z = 3.92e-14
    b_acc_cov = 3.208e-9
    q_theta_rad2_m = 0.0025 * DEG2RAD * DEG2RAD
    sigma_vsm_rad = 0.3182 * DEG2RAD
    sigma_gz = 0.30
    W = 7
    s_lidar2 = (sigma_lidar_deg * DEG2RAD) ** 2
    R_lidar = s_lidar2 * np.eye(3)

    # Initial state at k=0 (R0 from IE2/IE3S init: rot_rpy=[0.173, -4.133, -0.006] deg -> same as R_M_seq[0])
    R0 = R_M_seq[0].copy()
    R_W = R0.copy()
    theta = np.zeros(2)
    ba = np.zeros(3)

    P = np.zeros((11, 11))
    if mode_A == 0:
        # IE-2 static-init guess at t=0: bg = [99.23, -584.10, -194.57] dph
        bg = np.array([99.23, -584.10, -194.57]) / DPH
        s_rot = 2.0 * DEG2RAD
        s_th = 2.0 * DEG2RAD
        s_bg = 30.0 / DPH
        P[0:3, 0:3] = np.diag([s_rot**2, s_rot**2, 1e-4])
        P[3:6, 3:6] = (s_bg**2) * np.eye(3)
        P[6:9, 6:9] = 1e-10 * np.eye(3)
        P[9:11, 9:11] = (s_th**2) * np.eye(2)
    else:
        # IE3S correlated P0
        bg = np.zeros(3)
        s_c = 3.0 * DEG2RAD
        s_rot = 0.1 * DEG2RAD
        s_bg = 300.0 / DPH
        s_ba = 0.51 * 9.81e-3
        P_rot_w = np.diag([s_rot**2, s_rot**2, 1e-4])
        P[0:3, 0:3] = R0.T @ P_rot_w @ R0
        P[3:6, 3:6] = (s_bg**2) * np.eye(3)
        P[6:9, 6:9] = (s_ba**2) * np.eye(3)
        P[9:11, 9:11] = 1e-10 * np.eye(2)
        B = np.zeros((11, 2))
        B[0:3, :] = R0.T[:, :2]
        B[9:11, :] = np.eye(2)
        P += (s_c**2) * (B @ B.T)
        P = 0.5 * (P + P.T)

    # Gravity obs buffer state
    buf = []
    last_t_end = -1.0
    has_last_imu = False
    last_imu_t = -1.0
    last_imu_acc = np.zeros(3)
    last_imu_gyr = np.zeros(3)

    # IE-2 startup state machine
    dyn_reset_done = (mode_A == 1)
    relevel_done = (mode_A == 1)
    ba_unlocked = (mode_A == 1)
    init_meas_sum = np.zeros(3)
    init_meas_wsum = 0.0

    th_hist = np.zeros((n, 2))
    bg_hist = np.zeros((n, 3))
    ba_hist = np.zeros((n, 3))
    sbg_hist = np.zeros((n, 3))
    srot_hist = np.zeros((n, 2))

    for k in range(n):
        t_beg, t_end, ts, gyrs, accs = chunks[k]
        dt = (t_end - last_t_end) if (last_t_end > 0 and t_end > last_t_end) else max(0.01, t_end - t_beg)
        t_start = last_t_end if (last_t_end > 0 and t_end > last_t_end) else t_beg
        t_mid = 0.5 * (t_start + t_end)

        ba_frozen = (mode_A == 0) and (el[k] < 5.0)
        if mode_A == 0 and (not ba_unlocked) and (not ba_frozen):
            s_ba = 0.51 * 9.81e-3
            P[6:9, :] = 0.0
            P[:, 6:9] = 0.0
            P[6:9, 6:9] = (s_ba**2) * np.eye(3)
            ba_unlocked = True

        theta_frozen = (mode_A == 0) and dyn_reset_done and (not relevel_done)

        # 1) Predict step using actual IMU gyro over scan
        if k > 0 and len(ts) > 0:
            # Integrate gyro over [t_start, t_end]
            dR_pred = np.eye(3)
            if has_last_imu and last_imu_t < ts[0] and (ts[0] - last_imu_t) < 0.05:
                dt0 = ts[0] - max(last_imu_t, t_start)
                if dt0 > 0:
                    w0 = 0.5 * ((last_imu_gyr - bg) + (gyrs[0] - bg))
                    dR_pred = dR_pred @ exp_so3(w0 * dt0)
            for j in range(len(ts) - 1):
                dt_i = ts[j + 1] - ts[j]
                if 0 < dt_i < 0.05:
                    wm = 0.5 * ((gyrs[j] - bg) + (gyrs[j + 1] - bg))
                    dR_pred = dR_pred @ exp_so3(wm * dt_i)
            if t_end > ts[-1]:
                dR_pred = dR_pred @ exp_so3((gyrs[-1] - bg) * (t_end - ts[-1]))

            R_W = R_W @ dR_pred

            F = np.eye(11)
            F[0:3, 0:3] = dR_pred.T
            F[0:3, 3:6] = -np.eye(3) * dt
            Q = np.zeros((11, 11))
            Q[0:3, 0:3] = (gyr_cov * dt) * np.eye(3)
            Q[3:6, 3:6] = np.diag([b_gyr_cov_xy, b_gyr_cov_xy, b_gyr_cov_z]) * dt
            if not ba_frozen:
                Q[6:9, 6:9] = (b_acc_cov * dt) * np.eye(3)
            if (not theta_frozen) and (v_norm_arr[k] >= 0.05):
                Q[9:11, 9:11] = (q_theta_rad2_m * ds_arr[k]) * np.eye(2)
            P = F @ P @ F.T + Q
            P = 0.5 * (P + P.T)

        # 2) Prepare gravity obs (pre-B2 or post-B2)
        if len(ts) > 0:
            if mode_B == 0:
                f_b = np.mean(accs, axis=0)
                w_b = np.mean(gyrs - bg[None, :], axis=0)
                dR = np.eye(3)
                for j in range(len(ts) - 1):
                    dt_i = ts[j + 1] - ts[j]
                    if 0.0 < dt_i < 0.05:
                        dR = dR @ exp_so3(0.5 * ((gyrs[j] - bg) + (gyrs[j + 1] - bg)) * dt_i)
                dR_head = exp_so3(0.5 * log_so3(dR))
                dR_tail = dR_head.T @ dR
            else:
                f_int = np.zeros(3)
                w_int = np.zeros(3)
                dt_int = 0.0
                dR_head = np.eye(3)
                dR_tail = np.eye(3)

                def integrate_trap(ta, fa, wa, tb, fb, wb):
                    nonlocal f_int, w_int, dt_int, dR_head, dR_tail
                    if tb <= ta:
                        return
                    s0 = max(ta, t_start)
                    s1 = min(tb, t_end)
                    if s1 <= s0 or (s1 - s0) > 0.05:
                        return
                    inv_span = 1.0 / (tb - ta)
                    u0 = (s0 - ta) * inv_span
                    u1 = (s1 - ta) * inv_span
                    f0 = fa + u0 * (fb - fa)
                    f1 = fa + u1 * (fb - fa)
                    w0 = wa + u0 * (wb - wa)
                    w1 = wa + u1 * (wb - wa)
                    ds = s1 - s0
                    f_int += 0.5 * (f0 + f1) * ds
                    w_int += 0.5 * (w0 + w1) * ds
                    dt_int += ds
                    if s1 <= t_mid:
                        dR_head = dR_head @ exp_so3(0.5 * (w0 + w1) * ds)
                    elif s0 >= t_mid:
                        dR_tail = dR_tail @ exp_so3(0.5 * (w0 + w1) * ds)
                    else:
                        frac = (t_mid - s0) / ds
                        wm = w0 + frac * (w1 - w0)
                        dR_head = dR_head @ exp_so3(0.5 * (w0 + wm) * (t_mid - s0))
                        dR_tail = dR_tail @ exp_so3(0.5 * (wm + w1) * (s1 - t_mid))

                if has_last_imu and last_imu_t < ts[0] and (ts[0] - last_imu_t) < 0.05:
                    integrate_trap(last_imu_t, last_imu_acc, last_imu_gyr - bg, ts[0], accs[0], gyrs[0] - bg)
                elif t_start < ts[0]:
                    integrate_trap(t_start, accs[0], gyrs[0] - bg, ts[0], accs[0], gyrs[0] - bg)
                for j in range(len(ts) - 1):
                    if ts[j + 1] > ts[j] and (ts[j + 1] - ts[j]) < 0.05:
                        integrate_trap(ts[j], accs[j], gyrs[j] - bg, ts[j + 1], accs[j + 1], gyrs[j + 1] - bg)
                if t_end > ts[-1]:
                    integrate_trap(ts[-1], accs[-1], gyrs[-1] - bg, t_end, accs[-1], gyrs[-1] - bg)
                f_b = f_int / dt_int if dt_int > 1e-6 else np.mean(accs, axis=0)
                w_b = w_int / dt_int if dt_int > 1e-6 else np.mean(gyrs - bg[None, :], axis=0)
                dR = dR_head @ dR_tail

            has_last_imu = True
            last_imu_t = ts[-1]
            last_imu_acc = accs[-1].copy()
            last_imu_gyr = gyrs[-1].copy()
        else:
            f_b = np.array([0.0, 0.0, G_MAG])
            w_b = np.zeros(3)
            dR = dR_head = dR_tail = np.eye(3)

        pending = {
            "t_end": t_end, "t_mid": t_mid, "f_b": f_b, "omega_b": w_b,
            "dR_gyro": dR, "dR_head_half": dR_head, "dR_tail_half": dR_tail,
            "R_map_body": R_M_seq[k], "t_M": t_M_seq[k], "v_b": np.zeros(3), "has_vel": False,
        }

        z_k = None
        H_ba_k = np.eye(3)
        gate = 0.0
        g_raw_mid = None
        mid_R_map = None

        N = len(buf)
        if N >= W and all(buf[i]["has_vel"] for i in range(N - W, N)):
            win_beg = N - W
            mid = N - (W + 1) // 2
            half = W // 2
            t_win = np.array([buf[win_beg + j]["t_mid" if mode_B == 1 else "t_end"] for j in range(W)])
            w_k = matched_kernel_weights(t_win)

            dR_mid = [np.eye(3) for _ in range(W)]
            R_rel = np.eye(3)
            for step in range(1, half + 1):
                kk = half + step
                dR_step = (buf[win_beg + kk - 1]["dR_tail_half"] @ buf[win_beg + kk]["dR_head_half"]) if mode_B == 1 else buf[win_beg + kk]["dR_gyro"]
                R_rel = R_rel @ dR_step
                dR_mid[kk] = R_rel.copy()
            R_rel = np.eye(3)
            for step in range(1, half + 1):
                kk = half - step
                dR_step = (buf[win_beg + kk]["dR_tail_half"] @ buf[win_beg + kk + 1]["dR_head_half"]) if mode_B == 1 else buf[win_beg + kk + 1]["dR_gyro"]
                R_rel = dR_step @ R_rel
                dR_mid[kk] = R_rel.T.copy()

            t_mean = float(np.mean(t_win))
            tau = t_win - t_mean
            denom = float(np.dot(tau, tau))
            if mode_B == 1:
                v_in_mid = np.array([dR_mid[j] @ buf[win_beg + j]["v_b"] for j in range(W)])
                v_mean = np.mean(v_in_mid, axis=0)
                a_dyn = np.sum(tau[:, None] * (v_in_mid - v_mean[None, :]), axis=0) / denom if denom > 1e-6 else np.zeros(3)
            else:
                vs = np.array([buf[win_beg + j]["v_b"] for j in range(W)])
                v_mean = np.mean(vs, axis=0)
                dv_b = np.sum(tau[:, None] * (vs - v_mean[None, :]), axis=0) / denom if denom > 1e-6 else np.zeros(3)
                a_dyn = dv_b + np.cross(buf[mid]["omega_b"], v_mean)

            f_matched_mid = np.zeros(3)
            H_ba_mid = np.zeros((3, 3))
            for j in range(W):
                f_matched_mid += w_k[j] * (dR_mid[j] @ buf[win_beg + j]["f_b"])
                H_ba_mid += w_k[j] * dR_mid[j]
            g_raw_mid = f_matched_mid - a_dyn

            if mode_B == 1:
                dR_fwd = buf[mid]["dR_tail_half"].copy()
                for i in range(mid + 1, N):
                    dR_fwd = dR_fwd @ buf[i]["dR_gyro"]
                dR_fwd = dR_fwd @ pending["dR_gyro"]
            else:
                dR_fwd = buf[mid + 1]["dR_gyro"].copy()
                for i in range(mid + 2, N):
                    dR_fwd = dR_fwd @ buf[i]["dR_gyro"]
                dR_fwd = dR_fwd @ pending["dR_gyro"]

            z_k = dR_fwd.T @ g_raw_mid
            H_ba_k = dR_fwd.T @ H_ba_mid
            mid_R_map = buf[mid]["R_map_body"]
            g_norm = float(np.linalg.norm(g_raw_mid))
            e_norm = abs(g_norm - G_MAG)
            gate = math.exp(-0.5 * (e_norm / 0.6) ** 2)
            if g_norm < 0.5 * G_MAG or g_norm > 1.5 * G_MAG:
                gate = 0.0

        # IE-2 startup events
        ready = False
        if mode_A == 0:
            if (not dyn_reset_done) and el[k] >= 1.0 and z_k is not None:
                # Dynamic start detected at t ~ 1.193s
                dyn_reset_done = True
                R_abs = R_theta(theta).T
                R_W = R_abs @ R_W
                theta = np.zeros(2)
                P[9:11, :] = 0.0
                P[:, 9:11] = 0.0
                P[9:11, 9:11] = 1e-10 * np.eye(2)
                bg = np.zeros(3)
                s_bg = 300.0 / DPH
                P[3:6, :] = 0.0
                P[:, 3:6] = 0.0
                P[3:6, 3:6] = (s_bg**2) * np.eye(3)
                theta_frozen = True
            if dyn_reset_done and (not relevel_done):
                if el[k] < 5.0:
                    if el[k] >= 1.0 and gate > 1e-4 and g_raw_mid is not None:
                        init_meas_sum += gate * (mid_R_map @ g_raw_mid)
                        init_meas_wsum += gate
                    ready = False
                else:
                    # Re-leveling trigger at t = 5.095s
                    relevel_done = True
                    theta_frozen = False
                    u = init_meas_sum / np.linalg.norm(init_meas_sum)
                    ez = np.array([0.0, 0.0, 1.0])
                    cr = np.cross(u, ez)
                    ang = math.acos(max(-1.0, min(1.0, float(np.dot(u, ez)))))
                    delta = (cr / np.linalg.norm(cr)) * ang
                    R_W = exp_so3(delta) @ R_W
                    theta = delta[:2].copy()
                    # Inject sigma2_init
                    term_obs = (W * sigma_vsm_rad**2) / max(init_meas_wsum, 1.0)
                    ba_rad = (0.51 * 9.81e-3) / G_MAG
                    bg_rad = (300.0 / DPH) * 2.0
                    sigma2_init = term_obs + ba_rad**2 + bg_rad**2
                    P[9:11, :] = 0.0
                    P[:, 9:11] = 0.0
                    B = np.zeros((11, 2))
                    B[0:3, :] = R_W.T[:, :2]
                    B[9:11, :] = np.eye(2)
                    P += sigma2_init * (B @ B.T)
                    P = 0.5 * (P + P.T)
                    ready = (gate > 1e-4) and (z_k is not None)
            elif relevel_done:
                ready = (el[k] >= 1.0) and (gate > 1e-4) and (z_k is not None)
        else:
            ready = (gate > 1e-4) and (z_k is not None)

        # 3) Joint IEKF update (LiDAR R_M + Gravity obs)
        if k > 0:
            # Build stacked H, r, R
            R_M_pred = R_theta(theta).T @ R_W
            r_M = log_so3(R_M_pred.T @ R_M_seq[k])
            H_M = np.zeros((3, 11))
            H_M[:, 0:3] = np.eye(3)
            if not theta_frozen:
                H_M[:, 9:11] = -R_W.T[:, :2]

            if ready:
                g_b = R_W.T @ np.array([0.0, 0.0, G_MAG])
                r_g = z_k - (g_b + H_ba_k @ ba)
                H_g = np.zeros((3, 11))
                H_g[:, 0:3] = hat(g_b)
                if not ba_frozen:
                    H_g[:, 6:9] = H_ba_k
                r_xy = (G_MAG * G_MAG * sigma_vsm_rad * sigma_vsm_rad * W) / gate
                r_z = (sigma_gz * sigma_gz) / gate
                H = np.vstack([H_M, H_g])
                r_vec = np.concatenate([r_M, r_g])
                R_meas = np.diag([s_lidar2, s_lidar2, s_lidar2, r_xy, r_xy, r_z])
            else:
                H = H_M
                r_vec = r_M
                R_meas = R_lidar

            S = H @ P @ H.T + R_meas
            K = P @ H.T @ np.linalg.inv(S)
            dx = K @ r_vec
            R_W = R_W @ exp_so3(dx[0:3])
            bg = bg + dx[3:6]
            if not ba_frozen:
                ba = ba + dx[6:9]
            if not theta_frozen:
                theta = theta + dx[9:11]
            I_KH = np.eye(11) - K @ H
            P = I_KH @ P @ I_KH.T + K @ R_meas @ K.T
            P = 0.5 * (P + P.T)

            if ba_frozen:
                ba = np.zeros(3)
                P[6:9, :] = 0.0
                P[:, 6:9] = 0.0
                P[6:9, 6:9] = 1e-10 * np.eye(3)
            if theta_frozen:
                theta = np.zeros(2)
                P[9:11, :] = 0.0
                P[:, 9:11] = 0.0
                P[9:11, 9:11] = 1e-10 * np.eye(2)

        # pushPosterior
        if len(buf) > 0:
            dt_v = t_end - buf[-1]["t_end"]
            if 1e-3 < dt_v < 1.0:
                dp_m = t_M_seq[k] - buf[-1]["t_M"]
                if mode_B == 1:
                    R_prev = buf[-1]["R_map_body"]
                    R_mid = R_prev @ exp_so3(0.5 * log_so3(R_prev.T @ R_M_seq[k]))
                    pending["v_b"] = R_mid.T @ (dp_m / dt_v)
                else:
                    pending["v_b"] = R_M_seq[k].T @ (dp_m / dt_v)
                pending["has_vel"] = True
        buf.append(pending)
        if len(buf) > W + 4:
            buf.pop(0)
        last_t_end = t_end

        th_hist[k] = theta
        bg_hist[k] = bg
        ba_hist[k] = ba
        sbg_hist[k] = np.sqrt(np.maximum(0.0, np.diag(P[3:6, 3:6])))
        srot_hist[k] = np.sqrt(np.maximum(0.0, np.diag(P[0:2, 0:2])))

    return th_hist, bg_hist, ba_hist, sbg_hist, srot_hist


def main():
    gt = load_gt_cache("ParkingGarage1")
    dR_cal = gt["dR_cal"]

    d2 = load_csv_dict(OUT_IE2 / "ie_diag.csv")
    st2 = load_states_safe(OUT_IE2 / "states.csv")
    d3 = load_csv_dict(OUT_IE3S / "ie_diag.csv")

    m300 = np.loadtxt(DATASET_ROOT / "ParkingGarage1/m300/imu.txt")
    imu_t = m300[:, 0] * 1e-9
    imu_gyr = m300[:, 8:11]
    imu_acc = m300[:, 14:17]

    n = len(d2["t_end"])
    th2_real = np.column_stack([d2["theta_x"], d2["theta_y"]])
    th3_real = np.column_stack([d3["theta_x"], d3["theta_y"]])
    q2 = np.column_stack([d2["q_x"], d2["q_y"], d2["q_z"], d2["q_w"]])
    RW2 = quat_xyzw_to_R(q2)
    Rth2 = np.array([R_theta(th2_real[k]) for k in range(n)])
    R_M_seq = np.einsum("nji,njk->nik", Rth2, RW2)
    R_M_cal = np.einsum("nij,jk->nik", R_M_seq, dR_cal)
    t_M_seq = np.column_stack([d2["t_M_x"], d2["t_M_y"], d2["t_M_z"]])

    chunks = precompute_imu_chunks(d2, st2, imu_t, imu_gyr, imu_acc)
    el = d2["elapsed_s"]
    t_e = d2["t_end"]

    # First check sensitivity to sigma_lidar_deg (0.010, 0.015, 0.025 deg) on (0,0) and (1,1)
    print("=== 1. Calibration & Validation of 11-state EKF against actual C++ IE2_PG & IE3S_PG ===")
    results = {}
    for sig_l in [0.015]:
        cells = [
            ("A0_B0_IE2", 0, 0),
            ("A1_B0_onlyA", 1, 0),
            ("A0_B1_onlyB", 0, 1),
            ("A1_B1_IE3S", 1, 1),
        ]
        for cname, mA, mB in cells:
            th, bg, ba, sbg, srot = run_reduced_ekf(d2, R_M_seq, t_M_seq, chunks, mA, mB, sigma_lidar_deg=sig_l)
            rpe, z_rmse, segs = eval_theta_metrics_t5(t_e, t_M_seq, R_M_cal, th, gt)
            # Compare vs real IE2 / IE3S on t >= 10s
            m10 = el >= 10.0
            rms_vs_ie2 = float(np.sqrt(np.mean(((th[m10] - th2_real[m10]) * RAD2DEG) ** 2)))
            rms_vs_ie3 = float(np.sqrt(np.mean(((th[m10] - th3_real[m10]) * RAD2DEG) ** 2)))
            k10 = int(np.argmin(np.abs(el - 10.0)))
            k50 = int(np.argmin(np.abs(el - 50.0)))
            k73 = int(np.argmin(np.abs(el - 73.0)))
            k220 = int(np.argmin(np.abs(el - 220.0)))
            results[cname] = {
                "mode_A": mA,
                "mode_B": mB,
                "t5_rpe_m": rpe,
                "t5_z_rmse_m": z_rmse,
                "seg_rpes": segs,
                "th_rms_vs_real_ie2_deg": rms_vs_ie2,
                "th_rms_vs_real_ie3s_deg": rms_vs_ie3,
                "sbg_t10_dph": [float(x * DPH) for x in sbg[k10]],
                "sbg_t50_dph": [float(x * DPH) for x in sbg[k50]],
                "bg_t50_dph": [float(x * DPH) for x in bg[k50]],
                "bg_t73_dph": [float(x * DPH) for x in bg[k73]],
                "th_t73_deg": [float(x * RAD2DEG) for x in th[k73]],
                "ba_t220_mg": [float(x * MPS2_TO_MG) for x in ba[k220]],
            }
            print(f"  {cname:13s} | RPE={rpe:.4f}m Z={z_rmse:.4f}m | segs={[round(x,4) for x in segs]}")
            print(f"                  sbg@10s=({sbg[k10,0]*DPH:4.1f},{sbg[k10,1]*DPH:4.1f})dph | bg@50s=({bg[k50,0]*DPH:+5.0f},{bg[k50,1]*DPH:+5.0f}) bg@73s=({bg[k73,0]*DPH:+5.0f},{bg[k73,1]*DPH:+5.0f})dph | "
                  f"th@73s=({th[k73,0]*RAD2DEG:+.3f},{th[k73,1]*RAD2DEG:+.3f})deg | ba@220s=({ba[k220,0]*MPS2_TO_MG:+.2f},{ba[k220,1]*MPS2_TO_MG:+.2f})mg | rms_vs_ie2={rms_vs_ie2:.4f} vs_ie3s={rms_vs_ie3:.4f}deg")

    # Print real IE2 & IE3S reference lines for direct comparison
    k73 = int(np.argmin(np.abs(el - 73.0)))
    k50 = int(np.argmin(np.abs(el - 50.0)))
    k220 = int(np.argmin(np.abs(el - 220.0)))
    print(f"\n  [REAL IE2_PG ] RPE=0.3553m Z=0.0841m | segs=[0.1212, 0.2277, 0.6681, 0.1161, 0.3238]")
    print(f"                  bg@50s=({d2['b_gx'][k50]*DPH:+5.0f},{d2['b_gy'][k50]*DPH:+5.0f}) bg@73s=({d2['b_gx'][k73]*DPH:+5.0f},{d2['b_gy'][k73]*DPH:+5.0f})dph | "
          f"th@73s=({th2_real[k73,0]*RAD2DEG:+.3f},{th2_real[k73,1]*RAD2DEG:+.3f})deg | ba@220s=({d2['b_ax'][k220]*MPS2_TO_MG:+.2f},{d2['b_ay'][k220]*MPS2_TO_MG:+.2f})mg")
    print(f"  [REAL IE3S_PG] RPE=0.4528m Z=0.2168m | segs=[0.0730, 0.1786, 0.9303, 0.1149, 0.3307]")
    print(f"                  bg@50s=({d3['b_gx'][k50]*DPH:+5.0f},{d3['b_gy'][k50]*DPH:+5.0f}) bg@73s=({d3['b_gx'][k73]*DPH:+5.0f},{d3['b_gy'][k73]*DPH:+5.0f})dph | "
          f"th@73s=({th3_real[k73,0]*RAD2DEG:+.3f},{th3_real[k73,1]*RAD2DEG:+.3f})deg | ba@220s=({d3['b_ax'][k220]*MPS2_TO_MG:+.2f},{d3['b_ay'][k220]*MPS2_TO_MG:+.2f})mg")

    # Sensitivity check across sigma_lidar_deg = [0.005, 0.015, 0.030]
    print("\n=== 2. Robustness across sigma_lidar_deg = 0.005, 0.015, 0.030 deg ===")
    sens = {}
    for sig_l in [0.005, 0.015, 0.030]:
        sens[str(sig_l)] = {}
        for cname, mA, mB in [("A0_B0", 0, 0), ("A1_B0", 1, 0), ("A0_B1", 0, 1), ("A1_B1", 1, 1)]:
            th, bg, ba, sbg, _ = run_reduced_ekf(d2, R_M_seq, t_M_seq, chunks, mA, mB, sigma_lidar_deg=sig_l)
            rpe, z_rmse, segs = eval_theta_metrics_t5(t_e, t_M_seq, R_M_cal, th, gt)
            sens[str(sig_l)][cname] = {"rpe": rpe, "z": z_rmse, "seg2": segs[2]}
        s = sens[str(sig_l)]
        print(f"  sig_L={sig_l:.3f}deg | A0_B0: RPE={s['A0_B0']['rpe']:.4f} Z={s['A0_B0']['z']:.4f} (S2={s['A0_B0']['seg2']:.4f}) | "
              f"A1_B0(onlyA): RPE={s['A1_B0']['rpe']:.4f} Z={s['A1_B0']['z']:.4f} (S2={s['A1_B0']['seg2']:.4f}) | "
              f"A0_B1(onlyB): RPE={s['A0_B1']['rpe']:.4f} Z={s['A0_B1']['z']:.4f} (S2={s['A0_B1']['seg2']:.4f}) | "
              f"A1_B1: RPE={s['A1_B1']['rpe']:.4f} Z={s['A1_B1']['z']:.4f} (S2={s['A1_B1']['seg2']:.4f})")

    out = {"factorial_sig015": results, "sensitivity": sens}
    with open(OUT_DIR / "part5_2x2_ekf_ablation.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_DIR / 'part5_2x2_ekf_ablation.json'}")


if __name__ == "__main__":
    main()
