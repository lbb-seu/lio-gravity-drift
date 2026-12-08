#!/usr/bin/env python3
"""IE-v2 T0d: Offline 11D/13D reduced EKF replay previewing FINAL3 §2.1-2.2 (Narrow Schmidt + w_E + Static Init).

Adapted (read-only copy, original untouched) from scripts/ie3sd/part5_2x2_ekf_ablation.py.
Host: 9950x (container lio-lab, /project). Read-only on existing data/configs/logs.
Writes ONLY outputs/ie_v2/t0d/t0d_results.json.

Configurations evaluated on ParkingGarage1 (PG1) and Beltway1-M:
  - N0: IE3S original (11D, joint LiDAR+B2 update, cold-start correlated P0, no narrow Schmidt, no w_E)
  - N1: Narrow Schmidt only (11D, sequential LiDAR with Pi zeroing bg_xy + Joseph cov, then full B2 update)
  - N2: Narrow Schmidt + w_E_xy (13D, lat=49.24 deg, Pi zeros bg_xy & w_E_xy + Joseph cov, B2 & kinematics subtract w_E)
  - N3: Narrow Schmidt + w_E_xy + static pure-IMU gyro-mean & anti-correlated steady-state prior
        (PG1 is dynamic start -> N3 is identical to N2)
"""
import csv
import json
import math
import os
import pathlib
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np

os.environ["OMP_NUM_THREADS"] = "8"
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie2")
sys.path.insert(0, "/project/scripts/ie3s")
sys.path.insert(0, "/project/scripts/ie_v2")

from eval_odyssey import align_yaw_xyz, associate, quat_xyzw_to_R
from metrics_step1 import rpe_100m
from judge_ie2 import load_gt_cache
from rlg_ref import build_pure_rlg_ref, tilt_err_from_up
from t0b_bg_optimism import compute_earth_rot_gtW

REPO = pathlib.Path("/project")
OUT_DIR = REPO / "outputs/ie_v2/t0d"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
T0B_RESULTS_PATH = REPO / "outputs/ie_v2/t0b/t0b_results.json"

ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}

RAD2DEG = 180.0 / math.pi
DEG2RAD = math.pi / 180.0
DPH = RAD2DEG * 3600.0
G_MAG = 9.81
MPS2_TO_MG = 1000.0 / G_MAG

# Locked FINAL3 constants (no tuning)
LAT_DEG = 49.24
OMEGA_E = 7.2921159e-5  # rad/s (matches rlg_ref.py & FINAL3 15.041 dph)
OMEGA_E_HORIZ = OMEGA_E * math.cos(LAT_DEG * DEG2RAD)
OMEGA_E_VERT = OMEGA_E * math.sin(LAT_DEG * DEG2RAD)
SIGMA_W_E = OMEGA_E_HORIZ / math.sqrt(2.0)

GYR_COV = 1.9039e-9
B_GYR_COV_XY = 1.4e-12
B_GYR_COV_Z = 3.92e-14
B_ACC_COV = 3.208e-9
Q_THETA_RAD2_M = 0.0025 * DEG2RAD * DEG2RAD
SIGMA_VSM_RAD = 0.3182 * DEG2RAD
SIGMA_GZ = 0.30
W_GRAV = 7
R_G_C = 2.159e-5  # rad^2 * s (FINAL3 §1)

# 1D CARE steady-state gyro bias variance P_22,inf (FINAL3 §2.1)
OMEGA_0_CARE = (B_GYR_COV_XY / R_G_C) ** 0.25
K_PHI_CARE = math.sqrt(GYR_COV / R_G_C + 2.0 * OMEGA_0_CARE * OMEGA_0_CARE)
P22_INF_CARE = K_PHI_CARE * (OMEGA_0_CARE ** 2) * R_G_C

# Locked reference numbers from verdict_summary.md & part5
C0_PG1_RPE_T5 = 0.2967
C0_BW1_RPE = 0.3734
REAL_IE3S_PG1_RPE_T5 = 0.4528
PART5_IE3S_PG1_RPE_T5 = 0.4658
REAL_IE3S_BW1_RPE = 0.3313


def exp_so3(w: np.ndarray) -> np.ndarray:
    ang2 = float(np.dot(w, w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]], dtype=np.float64)
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def log_so3(R: np.ndarray) -> np.ndarray:
    c = max(-1.0, min(1.0, 0.5 * (float(np.trace(R)) - 1.0)))
    ang = math.acos(c)
    if ang < 1e-8:
        return 0.5 * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]], dtype=np.float64)
    return (ang / (2.0 * math.sin(ang))) * np.array(
        [R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]], dtype=np.float64
    )


def hat(v: np.ndarray) -> np.ndarray:
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]], dtype=np.float64)


def R_theta(th: np.ndarray) -> np.ndarray:
    return exp_so3(np.array([th[0], th[1], 0.0], dtype=np.float64))


def matched_kernel_weights(t_win: np.ndarray) -> np.ndarray:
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


def load_csv_dict(path: pathlib.Path) -> Dict[str, np.ndarray]:
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def load_states_safe(st_path: pathlib.Path) -> np.ndarray:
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


def make_poses(p: np.ndarray, R: np.ndarray) -> np.ndarray:
    N = len(p)
    T = np.repeat(np.eye(4)[None, :, :], N, axis=0)
    T[:, :3, :3] = R
    T[:, :3, 3] = p
    return T


def precompute_imu_chunks(d_diag, st_arr, imu_t, imu_gyr, imu_acc):
    n = len(d_diag["t_end"])
    t_st = st_arr[:, 1]
    idx_st = np.clip(np.searchsorted(t_st, d_diag["t_end"]), 0, len(t_st) - 1)
    chunks = []
    last_t_end = -1.0
    for k in range(n):
        t_end = float(d_diag["t_end"][k])
        row = st_arr[idx_st[k]]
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


def propagate_rlg_to_exact_ts(
    t_queries: np.ndarray,
    gt_t: np.ndarray,
    R_rlg: np.ndarray,
    ref_t: np.ndarray,
    ref_gyr: np.ndarray,
    w_E_gtW: np.ndarray,
) -> np.ndarray:
    """Propagate pure RLG attitude from nearest gt_t to exact query timestamp using refsys/imu.txt."""
    n_q = len(t_queries)
    R_out = np.zeros((n_q, 3, 3), dtype=np.float64)
    for k in range(n_q):
        tq = float(t_queries[k])
        ig = int(np.clip(np.searchsorted(gt_t, tq), 0, len(gt_t) - 1))
        if ig > 0 and abs(gt_t[ig - 1] - tq) < abs(gt_t[ig] - tq):
            ig -= 1
        tg = float(gt_t[ig])
        R = R_rlg[ig].copy()
        if abs(tq - tg) > 1e-6 and abs(tq - tg) < 0.2:
            if tq > tg:
                i0 = int(np.searchsorted(ref_t, tg))
                i1 = int(np.searchsorted(ref_t, tq))
                t_prev = tg
                for i in range(max(0, i0), min(len(ref_t), i1)):
                    dt_i = float(ref_t[i]) - t_prev
                    if 0.0 < dt_i < 0.05:
                        w_c = ref_gyr[i] - R.T @ w_E_gtW
                        R = R @ exp_so3(w_c * dt_i)
                    t_prev = float(ref_t[i])
                dt_rem = tq - t_prev
                if 0.0 < dt_rem < 0.05 and i1 > 0:
                    w_c = ref_gyr[min(i1, len(ref_t) - 1)] - R.T @ w_E_gtW
                    R = R @ exp_so3(w_c * dt_rem)
            else:
                i0 = int(np.searchsorted(ref_t, tq))
                i1 = int(np.searchsorted(ref_t, tg))
                t_prev = tg
                for i in range(min(len(ref_t) - 1, i1 - 1), max(-1, i0 - 1), -1):
                    dt_i = t_prev - float(ref_t[i])
                    if 0.0 < dt_i < 0.05:
                        w_c = ref_gyr[i] - R.T @ w_E_gtW
                        R = R @ exp_so3(-w_c * dt_i)
                    t_prev = float(ref_t[i])
                dt_rem = t_prev - tq
                if 0.0 < dt_rem < 0.05 and i0 < len(ref_t):
                    w_c = ref_gyr[max(0, i0)] - R.T @ w_E_gtW
                    R = R @ exp_so3(-w_c * dt_rem)
        R_out[k] = R
    return R_out


def verify_earth_rot_jacobian() -> Dict[str, float]:
    """Deterministic finite-difference check of right-perturbed kinematics with w_E_xy (FINAL3 §2.2)."""
    rng = np.random.default_rng(42)
    R0 = exp_so3(rng.normal(0.0, 0.5, 3))
    bg0 = rng.normal(0.0, 1e-3, 3)
    wE0 = np.array([2.0e-5, -3.5e-5], dtype=np.float64)
    w_meas = np.array([0.05, -0.03, 0.40], dtype=np.float64)
    dt = 0.004  # 250 Hz sub-step

    def step_R(R, bg, wE):
        w_E_W = np.array([wE[0], wE[1], OMEGA_E_VERT], dtype=np.float64)
        w_eff = w_meas - bg - R.T @ w_E_W
        return R @ exp_so3(w_eff * dt)

    R_nom = step_R(R0, bg0, wE0)
    eps = 1e-7
    J_rot_fd = np.zeros((3, 3))
    J_bg_fd = np.zeros((3, 3))
    J_wE_fd = np.zeros((3, 2))
    for j in range(3):
        e = np.zeros(3)
        e[j] = eps
        Rp = step_R(R0 @ exp_so3(e), bg0, wE0)
        Rm = step_R(R0 @ exp_so3(-e), bg0, wE0)
        J_rot_fd[:, j] = log_so3(Rm.T @ Rp) / (2.0 * eps)

        Rp = step_R(R0, bg0 + e, wE0)
        Rm = step_R(R0, bg0 - e, wE0)
        J_bg_fd[:, j] = log_so3(Rm.T @ Rp) / (2.0 * eps)
    for j in range(2):
        e = np.zeros(2)
        e[j] = eps
        Rp = step_R(R0, bg0, wE0 + e)
        Rm = step_R(R0, bg0, wE0 - e)
        J_wE_fd[:, j] = log_so3(Rm.T @ Rp) / (2.0 * eps)

    # Analytic discrete Jacobian from FINAL3 §2.2:
    # dphi_dot = -[w_meas - bg]_x dphi - dbg - R_W^T E_xy dw_E
    dR_nom = exp_so3((w_meas - bg0) * dt)
    J_rot_an = dR_nom.T
    J_bg_an = -np.eye(3) * dt
    J_wE_an = -R0.T[:, :2] * dt
    return {
        "max_err_rot": float(np.max(np.abs(J_rot_fd - J_rot_an))),
        "max_err_bg": float(np.max(np.abs(J_bg_fd - J_bg_an))),
        "max_err_wE": float(np.max(np.abs(J_wE_fd - J_wE_an))),
    }


def run_offline_ekf(
    d_diag: Dict[str, np.ndarray],
    R_M_seq: np.ndarray,
    t_M_seq: np.ndarray,
    chunks: list,
    config: str,
    sigma_lidar_deg: float = 0.015,
    q_theta_zero_until_s: float = -1.0,
    warm_bg=None,
    warm_sigma_dph: float = 15.0,
) -> Dict[str, object]:
    """Run 11D/13D reduced EKF for config in {'N0', 'N1', 'N2', 'N3'}.

    States:
      11D (N0, N1): [rot(0:3), bg(3:6), ba(6:9), theta(9:11)]
      13D (N2, N3): [rot(0:3), bg(3:6), ba(6:9), theta(9:11), w_E_xy(11:13)]
    """
    assert config in {"N0", "N1", "N2", "N3", "S0", "S1", "S2", "S3", "S4"}
    use_narrow = config in {"N1", "N2", "N3", "S2", "S3", "S4"}
    use_wE = config in {"N2", "N3", "S1", "S3", "S4"}
    use_static_init = config in {"N3", "S0", "S1", "S2", "S3", "S4"}

    dim = 13 if use_wE else 11
    n = len(d_diag["t_end"])
    el = d_diag["elapsed_s"]
    v_norm_arr = np.linalg.norm(
        np.column_stack([d_diag["v_x"], d_diag["v_y"], d_diag["v_z"]]), axis=1
    )
    ds_arr = d_diag["ds"]

    s_lidar2 = (sigma_lidar_deg * DEG2RAD) ** 2
    R_lidar = s_lidar2 * np.eye(3)

    # Initial state at k=0 (cold-start correlated P0 from IE3S / FINAL3 §2.1)
    R0 = R_M_seq[0].copy()
    R_W = R0.copy()
    bg = np.zeros(3, dtype=np.float64)
    ba = np.zeros(3, dtype=np.float64)
    theta = np.zeros(2, dtype=np.float64)
    w_E = np.zeros(2, dtype=np.float64)

    P = np.zeros((dim, dim), dtype=np.float64)
    s_c = 3.0 * DEG2RAD
    s_rot = 0.1 * DEG2RAD
    s_bg = 300.0 / DPH
    s_ba = 0.51 * 9.81e-3
    P_rot_w = np.diag([s_rot ** 2, s_rot ** 2, 1e-4])
    P[0:3, 0:3] = R0.T @ P_rot_w @ R0
    P[3:6, 3:6] = (s_bg ** 2) * np.eye(3)
    P[6:9, 6:9] = (s_ba ** 2) * np.eye(3)
    P[9:11, 9:11] = 1e-10 * np.eye(2)
    B = np.zeros((dim, 2), dtype=np.float64)
    B[0:3, :] = R0.T[:, :2]
    B[9:11, :] = np.eye(2)
    P += (s_c ** 2) * (B @ B.T)
    if use_wE:
        P[11:13, 11:13] = (SIGMA_W_E ** 2) * np.eye(2)
    P = 0.5 * (P + P.T)
    if warm_bg is not None and config.startswith("S"):
        bg = np.array(warm_bg, dtype=np.float64).copy()
        oth = [i for i in range(dim) if i not in (3, 4, 5)]
        P[np.ix_([3, 4, 5], oth)] = 0.0
        P[np.ix_(oth, [3, 4, 5])] = 0.0
        P[3:6, 3:6] = ((warm_sigma_dph / DPH) ** 2) * np.eye(3)
        P = 0.5 * (P + P.T)

    # Projection matrix Pi for Narrow Schmidt (FINAL3 §2.1)
    Pi = np.eye(dim, dtype=np.float64)
    zero_idx: List[int] = []
    if use_narrow:
        zero_idx = [3, 4]
        if use_wE:
            zero_idx += [11, 12]
        for idx in zero_idx:
            Pi[idx, idx] = 0.0

    # Static startup detector state (for N3, FINAL3 §2.1-2.2)
    # Allan gyro white noise per-axis std at 250 Hz: sqrt(GYR_COV * 250) = 6.90e-4 rad/s
    sigma_gyr_white_3s = 3.0 * math.sqrt(GYR_COV * 250.0)
    static_possible = use_static_init
    static_confirmed = False
    static_locked_off = not use_static_init
    static_gyr_sum = np.zeros(3, dtype=np.float64)
    static_gyr_count = 0
    static_t0: Optional[float] = None
    static_t_end_last = 0.0
    static_T_dur = 0.0
    static_4x4_cond_max = 0.0
    static_4x4_min_eig = float("inf")

    # Gravity obs buffer state
    buf = []
    last_t_end = -1.0
    has_last_imu = False
    last_imu_t = -1.0
    last_imu_acc = np.zeros(3)
    last_imu_gyr = np.zeros(3)

    # Histories & numerical invariants
    RW_hist = np.zeros((n, 3, 3), dtype=np.float64)
    th_hist = np.zeros((n, 2), dtype=np.float64)
    bg_hist = np.zeros((n, 3), dtype=np.float64)
    ba_hist = np.zeros((n, 3), dtype=np.float64)
    wE_hist = np.zeros((n, 2), dtype=np.float64)
    sbg_hist = np.zeros((n, 3), dtype=np.float64)
    swE_hist = np.zeros((n, 2), dtype=np.float64)
    srot_hist = np.zeros((n, 2), dtype=np.float64)

    max_marginal_diff = 0.0
    min_P_eig = float("inf")

    for k in range(n):
        t_beg, t_end, ts, gyrs, accs = chunks[k]
        dt = (t_end - last_t_end) if (last_t_end > 0 and t_end > last_t_end) else max(0.01, t_end - t_beg)
        t_start = last_t_end if (last_t_end > 0 and t_end > last_t_end) else t_beg
        t_mid = 0.5 * (t_start + t_end)

        # Static startup detection update (N3) before predict/update
        if static_possible and (not static_locked_off):
            # 1) Pure IMU gyro sample std per axis within current scan
            imu_ok = True
            if len(gyrs) >= 5:
                per_axis_std = np.std(gyrs, axis=0)
                if float(np.max(per_axis_std)) > sigma_gyr_white_3s:
                    imu_ok = False
            # 2) Map displacement velocity (0.5 s window to reject single-scan 6mm jitter)
            vel_ok = True
            if k >= 2:
                k_ref = max(0, k - 5)
                dt_win = float(d_diag["t_end"][k] - d_diag["t_end"][k_ref])
                if dt_win > 1e-3:
                    v_win = float(np.linalg.norm(t_M_seq[k] - t_M_seq[k_ref])) / dt_win
                    if v_win >= 0.05:
                        vel_ok = False
            if imu_ok and vel_ok:
                if len(gyrs) > 0:
                    if static_t0 is None:
                        static_t0 = float(ts[0])
                    static_gyr_sum += np.sum(gyrs, axis=0)
                    static_gyr_count += len(gyrs)
                    static_t_end_last = float(ts[-1])
                    t_dur = static_t_end_last - static_t0
                    if t_dur >= 1.0:
                        static_confirmed = True
                        static_T_dur = t_dur
            else:
                static_possible = False
                static_locked_off = True

        w_E_W = np.array([w_E[0], w_E[1], OMEGA_E_VERT], dtype=np.float64) if use_wE else np.zeros(3)

        # 1) Predict step using actual IMU gyro over scan
        R_W_start = R_W.copy()
        if k > 0 and len(ts) > 0:
            if not use_wE:
                # Exact part5_2x2_ekf_ablation.py propagation for N0/N1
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
                F = np.eye(dim)
                F[0:3, 0:3] = dR_pred.T
                F[0:3, 3:6] = -np.eye(3) * dt
            else:
                # Sub-step propagation with -R_W^T @ w_E_W and exact F accumulation (FINAL3 §2.2)
                R_cur = R_W.copy()
                F_rr = np.eye(3)
                F_rbg = np.zeros((3, 3))
                F_rwE = np.zeros((3, 2))

                def prop_sub(w_raw_mid: np.ndarray, dt_i: float):
                    nonlocal R_cur, F_rr, F_rbg, F_rwE
                    w_nom = w_raw_mid - bg
                    w_eff = w_nom - R_cur.T @ w_E_W
                    dR_eff = exp_so3(w_eff * dt_i)
                    dR_nom = exp_so3(w_nom * dt_i)
                    # Discrete propagation of dphi_dot = -[w_meas - bg]_x dphi - dbg - R_cur^T E_xy dw_E
                    F_rr = dR_nom.T @ F_rr
                    F_rbg = dR_nom.T @ F_rbg - np.eye(3) * dt_i
                    F_rwE = dR_nom.T @ F_rwE - R_cur.T[:, :2] * dt_i
                    R_cur = R_cur @ dR_eff

                if has_last_imu and last_imu_t < ts[0] and (ts[0] - last_imu_t) < 0.05:
                    dt0 = ts[0] - max(last_imu_t, t_start)
                    if dt0 > 0:
                        prop_sub(0.5 * (last_imu_gyr + gyrs[0]), dt0)
                for j in range(len(ts) - 1):
                    dt_i = ts[j + 1] - ts[j]
                    if 0 < dt_i < 0.05:
                        prop_sub(0.5 * (gyrs[j] + gyrs[j + 1]), dt_i)
                if t_end > ts[-1]:
                    prop_sub(gyrs[-1], t_end - ts[-1])

                R_W = R_cur
                F = np.eye(dim)
                F[0:3, 0:3] = F_rr
                F[0:3, 3:6] = F_rbg
                F[0:3, 11:13] = F_rwE

            Q = np.zeros((dim, dim))
            Q[0:3, 0:3] = (GYR_COV * dt) * np.eye(3)
            Q[3:6, 3:6] = np.diag([B_GYR_COV_XY, B_GYR_COV_XY, B_GYR_COV_Z]) * dt
            Q[6:9, 6:9] = (B_ACC_COV * dt) * np.eye(3)
            allow_q_theta = (v_norm_arr[k] >= 0.05) and (el[k] >= q_theta_zero_until_s)
            if allow_q_theta:
                Q[9:11, 9:11] = (Q_THETA_RAD2_M * ds_arr[k]) * np.eye(2)
            # Q_wE == 0 (FINAL3 §2.2)
            P = F @ P @ F.T + Q
            P = 0.5 * (P + P.T)

        # 2) Prepare B2 gravity obs (post-B2, W=7; subtracting R_W^T @ w_E_W when use_wE)
        if len(ts) > 0:
            f_int = np.zeros(3)
            w_int = np.zeros(3)
            dt_int = 0.0
            dR_head = np.eye(3)
            dR_tail = np.eye(3)
            R_scan_cur = R_W_start.copy()

            def integrate_trap(ta, fa, wa_raw, tb, fb, wb_raw):
                nonlocal f_int, w_int, dt_int, dR_head, dR_tail, R_scan_cur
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
                w0_raw = wa_raw + u0 * (wb_raw - wa_raw)
                w1_raw = wa_raw + u1 * (wb_raw - wa_raw)
                wE_b = (R_scan_cur.T @ w_E_W) if use_wE else np.zeros(3)
                w0 = w0_raw - bg - wE_b
                w1 = w1_raw - bg - wE_b
                ds = s1 - s0
                f_int += 0.5 * (f0 + f1) * ds
                w_int += 0.5 * (w0 + w1) * ds
                dt_int += ds
                w_avg = 0.5 * (w0 + w1)
                if s1 <= t_mid:
                    dR_step = exp_so3(w_avg * ds)
                    dR_head = dR_head @ dR_step
                elif s0 >= t_mid:
                    dR_step = exp_so3(w_avg * ds)
                    dR_tail = dR_tail @ dR_step
                else:
                    frac = (t_mid - s0) / ds
                    wm = w0 + frac * (w1 - w0)
                    dR_h = exp_so3(0.5 * (w0 + wm) * (t_mid - s0))
                    dR_t = exp_so3(0.5 * (wm + w1) * (s1 - t_mid))
                    dR_head = dR_head @ dR_h
                    dR_tail = dR_tail @ dR_t
                    dR_step = dR_h @ dR_t
                if use_wE:
                    R_scan_cur = R_scan_cur @ dR_step

            if has_last_imu and last_imu_t < ts[0] and (ts[0] - last_imu_t) < 0.05:
                integrate_trap(last_imu_t, last_imu_acc, last_imu_gyr, ts[0], accs[0], gyrs[0])
            elif t_start < ts[0]:
                integrate_trap(t_start, accs[0], gyrs[0], ts[0], accs[0], gyrs[0])
            for j in range(len(ts) - 1):
                if ts[j + 1] > ts[j] and (ts[j + 1] - ts[j]) < 0.05:
                    integrate_trap(ts[j], accs[j], gyrs[j], ts[j + 1], accs[j + 1], gyrs[j + 1])
            if t_end > ts[-1]:
                integrate_trap(ts[-1], accs[-1], gyrs[-1], t_end, accs[-1], gyrs[-1])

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
            "t_end": t_end,
            "t_mid": t_mid,
            "f_b": f_b,
            "omega_b": w_b,
            "dR_gyro": dR,
            "dR_head_half": dR_head,
            "dR_tail_half": dR_tail,
            "R_map_body": R_M_seq[k],
            "t_M": t_M_seq[k],
            "v_b": np.zeros(3),
            "has_vel": False,
        }

        z_k = None
        H_ba_k = np.eye(3)
        gate = 0.0

        N_buf = len(buf)
        if N_buf >= W_GRAV and all(buf[i]["has_vel"] for i in range(N_buf - W_GRAV, N_buf)):
            win_beg = N_buf - W_GRAV
            mid = N_buf - (W_GRAV + 1) // 2
            half = W_GRAV // 2
            t_win = np.array([buf[win_beg + j]["t_mid"] for j in range(W_GRAV)])
            w_k = matched_kernel_weights(t_win)

            dR_mid = [np.eye(3) for _ in range(W_GRAV)]
            R_rel = np.eye(3)
            for step in range(1, half + 1):
                kk = half + step
                dR_step = buf[win_beg + kk - 1]["dR_tail_half"] @ buf[win_beg + kk]["dR_head_half"]
                R_rel = R_rel @ dR_step
                dR_mid[kk] = R_rel.copy()
            R_rel = np.eye(3)
            for step in range(1, half + 1):
                kk = half - step
                dR_step = buf[win_beg + kk]["dR_tail_half"] @ buf[win_beg + kk + 1]["dR_head_half"]
                R_rel = dR_step @ R_rel
                dR_mid[kk] = R_rel.T.copy()

            t_mean = float(np.mean(t_win))
            tau = t_win - t_mean
            denom = float(np.dot(tau, tau))
            v_in_mid = np.array([dR_mid[j] @ buf[win_beg + j]["v_b"] for j in range(W_GRAV)])
            v_mean = np.mean(v_in_mid, axis=0)
            a_dyn = (
                np.sum(tau[:, None] * (v_in_mid - v_mean[None, :]), axis=0) / denom
                if denom > 1e-6
                else np.zeros(3)
            )

            f_matched_mid = np.zeros(3)
            H_ba_mid = np.zeros((3, 3))
            for j in range(W_GRAV):
                f_matched_mid += w_k[j] * (dR_mid[j] @ buf[win_beg + j]["f_b"])
                H_ba_mid += w_k[j] * dR_mid[j]
            g_raw_mid = f_matched_mid - a_dyn

            dR_fwd = buf[mid]["dR_tail_half"].copy()
            for i in range(mid + 1, N_buf):
                dR_fwd = dR_fwd @ buf[i]["dR_gyro"]
            dR_fwd = dR_fwd @ pending["dR_gyro"]

            z_k = dR_fwd.T @ g_raw_mid
            H_ba_k = dR_fwd.T @ H_ba_mid
            g_norm = float(np.linalg.norm(g_raw_mid))
            e_norm = abs(g_norm - G_MAG)
            gate = math.exp(-0.5 * (e_norm / 0.6) ** 2)
            if g_norm < 0.5 * G_MAG or g_norm > 1.5 * G_MAG:
                gate = 0.0

        ready = (gate > 1e-4) and (z_k is not None)

        # 3) Measurement update
        if k > 0:
            R_M_pred = R_theta(theta).T @ R_W
            r_M = log_so3(R_M_pred.T @ R_M_seq[k])
            H_M = np.zeros((3, dim))
            H_M[:, 0:3] = np.eye(3)
            H_M[:, 9:11] = -R_W.T[:, :2]

            if not use_narrow:
                # N0: exact part5 joint update
                if ready:
                    g_b = R_W.T @ np.array([0.0, 0.0, G_MAG])
                    r_g = z_k - (g_b + H_ba_k @ ba)
                    H_g = np.zeros((3, dim))
                    H_g[:, 0:3] = hat(g_b)
                    H_g[:, 6:9] = H_ba_k
                    r_xy = (G_MAG * G_MAG * SIGMA_VSM_RAD * SIGMA_VSM_RAD * W_GRAV) / gate
                    r_z = (SIGMA_GZ * SIGMA_GZ) / gate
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
                ba = ba + dx[6:9]
                theta = theta + dx[9:11]
                I_KH = np.eye(dim) - K @ H
                P = I_KH @ P @ I_KH.T + K @ R_meas @ K.T
                P = 0.5 * (P + P.T)
            else:
                # N1/N2/N3: Sequential Narrow Schmidt LiDAR update (Joseph form) + Full B2 gravity update
                # Step 3a: LiDAR update with K_tilde = Pi @ K_L
                P_before_L = P.copy()
                S_L = H_M @ P @ H_M.T + R_lidar
                K_L = P @ H_M.T @ np.linalg.inv(S_L)
                K_tilde = Pi @ K_L
                if config == "S4":
                    u = R_W.T @ np.array([0.0, 0.0, 1.0])
                    Pt = np.zeros((dim, dim)); Pn = np.zeros((dim, dim))
                    Pt[0:3, 0:3] = np.eye(3) - np.outer(u, u)
                    Pn[0:3, 0:3] = np.outer(u, u)
                    Pt[9:11, 9:11] = np.eye(2)
                    Pn[6:9, 6:9] = np.eye(3)
                    Pt_ = Pt @ P @ Pt + Pn @ P @ Pn
                    K_tilde = Pt_ @ H_M.T @ np.linalg.inv(H_M @ Pt_ @ H_M.T + R_lidar)
                dx_L = K_tilde @ r_M
                R_W = R_W @ exp_so3(dx_L[0:3])
                bg = bg + dx_L[3:6]
                ba = ba + dx_L[6:9]
                theta = theta + dx_L[9:11]
                if use_wE:
                    w_E = w_E + dx_L[11:13]
                I_KH_L = np.eye(dim) - K_tilde @ H_M
                P = I_KH_L @ P @ I_KH_L.T + K_tilde @ R_lidar @ K_tilde.T
                P = 0.5 * (P + P.T)

                # Verify strict marginal invariance on zeroed (bg_xy, w_E_xy) block
                diff_blk = np.max(np.abs(P[np.ix_(zero_idx, zero_idx)] - P_before_L[np.ix_(zero_idx, zero_idx)]))
                if diff_blk > max_marginal_diff:
                    max_marginal_diff = float(diff_blk)

                # Step 3b: Full B2 gravity update (unprojected, Joseph form)
                if ready:
                    g_b = R_W.T @ np.array([0.0, 0.0, G_MAG])
                    r_g = z_k - (g_b + H_ba_k @ ba)
                    H_g = np.zeros((3, dim))
                    H_g[:, 0:3] = hat(g_b)
                    H_g[:, 6:9] = H_ba_k
                    r_xy = (G_MAG * G_MAG * SIGMA_VSM_RAD * SIGMA_VSM_RAD * W_GRAV) / gate
                    r_z = (SIGMA_GZ * SIGMA_GZ) / gate
                    R_g = np.diag([r_xy, r_xy, r_z])
                    S_g = H_g @ P @ H_g.T + R_g
                    K_g = P @ H_g.T @ np.linalg.inv(S_g)
                    dx_g = K_g @ r_g
                    R_W = R_W @ exp_so3(dx_g[0:3])
                    bg = bg + dx_g[3:6]
                    ba = ba + dx_g[6:9]
                    theta = theta + dx_g[9:11]
                    if use_wE:
                        w_E = w_E + dx_g[11:13]
                    I_KH_g = np.eye(dim) - K_g @ H_g
                    P = I_KH_g @ P @ I_KH_g.T + K_g @ R_g @ K_g.T
                    P = 0.5 * (P + P.T)

            # Step 3c (N3 only): While in confirmed continuous static segment from t=0,
            # anchor (bg, w_E) using pure IMU gyro mean & anti-correlated steady-state prior (FINAL3 §2.1-2.2)
            if use_static_init and (not use_wE) and static_confirmed and (not static_locked_off) and static_gyr_count > 0:
                t_stat = max(1.0, static_T_dur)
                bg = static_gyr_sum / float(static_gyr_count)
                p_eta = P22_INF_CARE + GYR_COV / t_stat
                oth = [i for i in range(dim) if i not in (3, 4, 5)]
                P[np.ix_([3, 4, 5], oth)] = 0.0
                P[np.ix_(oth, [3, 4, 5])] = 0.0
                P[3:6, 3:6] = p_eta * np.eye(3)
                P = 0.5 * (P + P.T)
            if use_static_init and use_wE and static_confirmed and (not static_locked_off) and static_gyr_count > 0:
                w_mean = static_gyr_sum / float(static_gyr_count)
                t_stat = max(1.0, static_T_dur)
                bg = w_mean - R_W.T @ np.array([0.0, 0.0, OMEGA_E_VERT], dtype=np.float64)
                w_E = np.zeros(2, dtype=np.float64)

                p_eta = P22_INF_CARE + GYR_COV / t_stat
                p_bg_xy = p_eta + SIGMA_W_E * SIGMA_W_E
                R22 = R_W[:2, :2]

                # Zero cross-covs of (bg, w_E) with other states, set exact anti-correlated block
                bw_idx = [3, 4, 5, 11, 12]
                other_idx = [0, 1, 2, 6, 7, 8, 9, 10]
                P[np.ix_(bw_idx, other_idx)] = 0.0
                P[np.ix_(other_idx, bw_idx)] = 0.0
                P[3:6, 3:6] = np.diag([p_bg_xy, p_bg_xy, p_eta])
                P[11:13, 11:13] = (SIGMA_W_E * SIGMA_W_E) * np.eye(2)
                P[3:5, 11:13] = -(SIGMA_W_E * SIGMA_W_E) * R22.T
                P[11:13, 3:5] = -(SIGMA_W_E * SIGMA_W_E) * R22
                P[5, 11:13] = 0.0
                P[11:13, 5] = 0.0
                P = 0.5 * (P + P.T)

                blk4 = P[np.ix_([3, 4, 11, 12], [3, 4, 11, 12])]
                ev4 = np.linalg.eigvalsh(blk4)
                static_4x4_min_eig = min(static_4x4_min_eig, float(ev4[0]))
                static_4x4_cond_max = max(static_4x4_cond_max, float(ev4[-1] / max(ev4[0], 1e-30)))

            ev_min = float(np.linalg.eigvalsh(P)[0])
            if ev_min < min_P_eig:
                min_P_eig = ev_min

        # pushPosterior
        if len(buf) > 0:
            dt_v = t_end - buf[-1]["t_end"]
            if 1e-3 < dt_v < 1.0:
                dp_m = t_M_seq[k] - buf[-1]["t_M"]
                R_prev = buf[-1]["R_map_body"]
                R_mid = R_prev @ exp_so3(0.5 * log_so3(R_prev.T @ R_M_seq[k]))
                pending["v_b"] = R_mid.T @ (dp_m / dt_v)
                pending["has_vel"] = True
        buf.append(pending)
        if len(buf) > W_GRAV + 4:
            buf.pop(0)
        last_t_end = t_end

        RW_hist[k] = R_W
        th_hist[k] = theta
        bg_hist[k] = bg
        ba_hist[k] = ba
        wE_hist[k] = w_E
        sbg_hist[k] = np.sqrt(np.maximum(0.0, np.diag(P[3:6, 3:6])))
        if use_wE:
            swE_hist[k] = np.sqrt(np.maximum(0.0, np.diag(P[11:13, 11:13])))
        srot_hist[k] = np.sqrt(np.maximum(0.0, np.diag(P[0:2, 0:2])))

    return {
        "R_W": RW_hist,
        "theta": th_hist,
        "bg": bg_hist,
        "ba": ba_hist,
        "w_E": wE_hist,
        "sbg": sbg_hist,
        "swE": swE_hist,
        "srot": srot_hist,
        "invariants": {
            "max_marginal_diff_L": max_marginal_diff,
            "min_P_eig": min_P_eig,
            "static_triggered": bool(static_confirmed),
            "static_T_dur_s": round(float(static_T_dur), 3),
            "static_4x4_cond_max": round(float(static_4x4_cond_max), 3) if static_confirmed else None,
            "static_4x4_min_eig": float(static_4x4_min_eig) if static_confirmed else None,
        },
    }


def evaluate_run(
    seq: str,
    config: str,
    res: Dict[str, object],
    d_diag: Dict[str, np.ndarray],
    R_M_seq: np.ndarray,
    t_M_seq: np.ndarray,
    gt: dict,
    rlg: dict,
    R_rlg_exact: np.ndarray,
    w_E_gtW: np.ndarray,
    b_sens_true_dph: np.ndarray,
    t_cut_s: float = 0.0,
) -> Dict[str, object]:
    """Compute offline RPE, Z RMSE, Seg2 bend_z, moving tilt P90, gyro bias error, and w_E convergence."""
    t_e = d_diag["t_end"]
    el = d_diag["elapsed_s"]
    th = res["theta"]
    RW = res["R_W"]
    bg_dph = res["bg"] * DPH
    wE_dph = res["w_E"] * DPH
    sbg_dph = res["sbg"] * DPH
    swE_dph = res["swE"] * DPH
    dR_cal = gt["dR_cal"]

    N = len(t_e)
    p_W = np.zeros((N, 3))
    p_W[0] = t_M_seq[0]
    R_M_cal = np.einsum("nij,jk->nik", R_M_seq, dR_cal)
    R_W_cal = np.zeros((N, 3, 3))
    R_W_cal[0] = R_theta(th[0]) @ R_M_cal[0]
    for k in range(1, N):
        Rth = R_theta(th[k])
        p_W[k] = p_W[k - 1] + Rth @ (t_M_seq[k] - t_M_seq[k - 1])
        R_W_cal[k] = Rth @ R_M_cal[k]

    # 1) RPE & Z RMSE (matching part5 & judge_ie2)
    ie, ig = associate(t_e, gt["gt_t"], 0.05)
    t_assoc = gt["gt_t"][ig]
    if t_cut_s > 0.0:
        ms = t_assoc >= (gt["lidar_t0"] + t_cut_s)
    else:
        ms = np.ones(len(ie), dtype=bool)
    ie_s, ig_s = ie[ms], ig[ms]

    p_e = p_W[ie_s]
    R_e = R_W_cal[ie_s]
    p_g = gt["p_lvl"][ig_s]
    R_g = gt["R_lvl"][ig_s]

    E_s = make_poses(p_e, R_e)
    G_s = make_poses(p_g, R_g)
    E_s = np.linalg.inv(E_s[0]) @ E_s
    G_s = np.linalg.inv(G_s[0]) @ G_s
    rpe_rms, segs = rpe_100m(E_s, G_s, delta=100.0)

    # Also compute RLG-attitude RPE for reference (PG1)
    G_rlg_s = make_poses(p_g, rlg["R_rlg"][ig_s])
    G_rlg_s = np.linalg.inv(G_rlg_s[0]) @ G_rlg_s
    rpe_rms_rlg, _ = rpe_100m(E_s, G_rlg_s, delta=100.0)

    R_yaw, t_yaw, _ = align_yaw_xyz(p_e, p_g)
    p_e_w = (R_yaw @ p_e.T).T + t_yaw[None, :]
    z_rmse = float(np.sqrt(np.mean((p_e_w[:, 2] - p_g[:, 2]) ** 2)))
    xy_rmse = float(np.sqrt(np.mean(np.sum((p_e_w[:, :2] - p_g[:, :2]) ** 2, axis=1))))

    # Segment bend_z (exact part3_rpe_z_segments.py definition: (dp_W - R_theta(th_i) @ dp_M)_z)
    seg_details = []
    for s_idx, s in enumerate(segs):
        i_loc, j_loc = int(s[0]), int(s[1])
        ki, kj = int(ie_s[i_loc]), int(ie_s[j_loc])
        dp_W_raw = p_W[kj] - p_W[ki]
        dp_rigid = R_theta(th[ki]) @ (t_M_seq[kj] - t_M_seq[ki])
        bend_w = R_yaw @ (dp_W_raw - dp_rigid)
        seg_details.append({
            "seg": s_idx,
            "t_i": round(float(el[ki]), 2),
            "t_j": round(float(el[kj]), 2),
            "rpe_m": round(float(s[4]), 4),
            "bend_z_m": round(float(bend_w[2]), 4),
        })

    # 2) Tilt error (moving P90, RMS, max) against BOTH exact-time R_rlg and GT R_lvl
    # Note: R_W_filter_cal = RW @ dR_cal vs R_W_cal = R_theta @ R_M_cal (they match to ~0.015 deg)
    RW_flt_cal = np.einsum("nij,jk->nik", RW, dR_cal)
    tilt_rlg_exact_deg = np.zeros(N)
    for k in range(N):
        ew = tilt_err_from_up(RW_flt_cal[k] @ R_rlg_exact[k, 2, :])
        tilt_rlg_exact_deg[k] = float(np.linalg.norm(ew)) * RAD2DEG

    tilt_gt_assoc_deg = np.zeros(len(ie))
    tilt_rlg_assoc_deg = np.zeros(len(ie))
    for m_idx, (i_e, i_g) in enumerate(zip(ie, ig)):
        tilt_gt_assoc_deg[m_idx] = float(np.linalg.norm(tilt_err_from_up(RW_flt_cal[i_e] @ gt["R_lvl"][i_g, 2, :]))) * RAD2DEG
        tilt_rlg_assoc_deg[m_idx] = float(np.linalg.norm(tilt_err_from_up(RW_flt_cal[i_e] @ rlg["R_rlg"][i_g, 2, :]))) * RAD2DEG

    t_rel_assoc = gt["gt_t"][ig] - gt["t0"]
    spd_assoc = gt["speed_gt"][ig]
    mov_mask = (spd_assoc >= 0.5) & (t_rel_assoc >= 10.0)
    if seq == "Beltway1":
        mov_mask &= ~((t_rel_assoc >= 42.9) & (t_rel_assoc <= 44.9))

    tilt_rlg_mov = tilt_rlg_exact_deg[ie[mov_mask]]
    tilt_gt_mov = tilt_gt_assoc_deg[mov_mask]

    # 3) Gyro bias error & w_E convergence against RLG truth
    use_wE = config in {"N2", "N3", "S1", "S3", "S4"}
    wE_W_true_dph = np.zeros((N, 3))
    wE_b_true_dph = np.zeros((N, 3))
    b_eff_est_dph = np.zeros((N, 3))
    for k in range(N):
        R_WG = RW_flt_cal[k] @ R_rlg_exact[k].T
        yaw_WG = math.atan2(R_WG[1, 0], R_WG[0, 0])
        Rz = exp_so3(np.array([0.0, 0.0, yaw_WG]))
        wE_W_true_dph[k] = (Rz @ w_E_gtW) * DPH
        wE_b_true_dph[k] = (dR_cal @ R_rlg_exact[k].T @ w_E_gtW) * DPH
        if use_wE:
            wE_W_est = np.array([wE_dph[k, 0], wE_dph[k, 1], OMEGA_E_VERT * DPH])
            b_eff_est_dph[k] = bg_dph[k] + RW[k].T @ wE_W_est
        else:
            b_eff_est_dph[k] = bg_dph[k]

    b_eff_true_dph = b_sens_true_dph[None, :] + wE_b_true_dph
    bg_err_eff_xy = np.linalg.norm(b_eff_est_dph[:, :2] - b_eff_true_dph[:, :2], axis=1)
    bg_err_sens_xy = np.linalg.norm(bg_dph[:, :2] - b_sens_true_dph[None, :2], axis=1)
    wE_err_xy = np.linalg.norm(wE_dph - wE_W_true_dph[:, :2], axis=1)

    m7 = el >= 7.0
    m10 = el >= 10.0
    m_cruise = (el >= 30.0) & (el <= 150.0)

    def summarize_err(arr, mask):
        sub = arr[mask]
        k_max = int(np.argmax(sub))
        t_max = float(el[mask][k_max])
        return {
            "p90_dph": round(float(np.percentile(sub, 90)), 3),
            "rms_dph": round(float(np.sqrt(np.mean(sub ** 2))), 3),
            "max_dph": round(float(np.max(sub)), 3),
            "t_max_s": round(t_max, 2),
        }

    # w_E timeline at key timestamps
    sample_ts = [10, 20, 30, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 160, 180, 200, 220]
    wE_timeline = []
    for ts in sample_ts:
        if ts > el[-1] + 0.5:
            continue
        k = int(np.argmin(np.abs(el - ts)))
        wE_timeline.append({
            "t_s": round(float(el[k]), 2),
            "wE_est_dph": [round(float(wE_dph[k, 0]), 3), round(float(wE_dph[k, 1]), 3)],
            "wE_true_dph": [round(float(wE_W_true_dph[k, 0]), 3), round(float(wE_W_true_dph[k, 1]), 3)],
            "wE_err_dph": round(float(wE_err_xy[k]), 3),
            "swE_dph": [round(float(swE_dph[k, 0]), 3), round(float(swE_dph[k, 1]), 3)],
            "bg_err_eff_dph": round(float(bg_err_eff_xy[k]), 3),
            "bg_err_sens_dph": round(float(bg_err_sens_xy[k]), 3),
            "sbg_xy_dph": [round(float(sbg_dph[k, 0]), 2), round(float(sbg_dph[k, 1]), 2)],
        })

    return {
        "rpe_100m_m": round(float(rpe_rms), 4),
        "rpe_100m_rlg_m": round(float(rpe_rms_rlg), 4),
        "z_rmse_m": round(float(z_rmse), 4),
        "xy_rmse_m": round(float(xy_rmse), 4),
        "seg_rpes": [round(float(s[4]), 4) for s in segs],
        "seg_details": seg_details,
        "tilt_rlg_exact_mov_p90_deg": round(float(np.percentile(tilt_rlg_mov, 90)), 4),
        "tilt_rlg_exact_mov_rms_deg": round(float(np.sqrt(np.mean(tilt_rlg_mov ** 2))), 4),
        "tilt_rlg_exact_mov_max_deg": round(float(np.max(tilt_rlg_mov)), 4),
        "tilt_rlg_exact_all_max_deg": round(float(np.max(tilt_rlg_exact_deg)), 4),
        "tilt_gt_assoc_mov_p90_deg": round(float(np.percentile(tilt_gt_mov, 90)), 4),
        "tilt_gt_assoc_mov_max_deg": round(float(np.max(tilt_gt_mov)), 4),
        "bg_err_eff_t7": summarize_err(bg_err_eff_xy, m7),
        "bg_err_eff_t10": summarize_err(bg_err_eff_xy, m10),
        "bg_err_eff_cruise": summarize_err(bg_err_eff_xy, m_cruise),
        "bg_err_sens_t7": summarize_err(bg_err_sens_xy, m7),
        "bg_err_sens_t10": summarize_err(bg_err_sens_xy, m10),
        "bg_err_sens_cruise": summarize_err(bg_err_sens_xy, m_cruise),
        "wE_timeline": wE_timeline,
        "invariants": res["invariants"],
    }


def load_sequence_bundle(seq: str, src_tag: str = "IE2"):
    assert seq in ALLOWED_SEQS
    gt = load_gt_cache(seq)
    rlg = build_pure_rlg_ref(seq)
    sd = DATASET_ROOT / seq
    w_E_gtW, lat0 = compute_earth_rot_gtW(sd, rlg["gt_t"], rlg["p_lvl"])

    if seq == "ParkingGarage1":
        run_dir = REPO / ("outputs/ie2/IE2_PG/rep1" if src_tag == "IE2" else "outputs/ie3s/IE3S_PG/rep1")
    else:
        run_dir = REPO / ("outputs/ie2/IE2_M/rep1" if src_tag == "IE2" else "outputs/ie3s/IE3S_M/rep1")

    d_diag = load_csv_dict(run_dir / "ie_diag.csv")
    st_arr = load_states_safe(run_dir / "states.csv")

    m300 = np.loadtxt(sd / "m300/imu.txt")
    imu_t = m300[:, 0] * 1e-9
    imu_gyr = m300[:, 8:11]
    imu_acc = m300[:, 14:17]

    ref_imu = np.loadtxt(sd / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_gyr = ref_imu[:, 8:11]

    n = len(d_diag["t_end"])
    th_real = np.column_stack([d_diag["theta_x"], d_diag["theta_y"]])
    q_real = np.column_stack([d_diag["q_x"], d_diag["q_y"], d_diag["q_z"], d_diag["q_w"]])
    RW_real = quat_xyzw_to_R(q_real)
    Rth_real = np.array([R_theta(th_real[k]) for k in range(n)])
    R_M_seq = np.einsum("nji,njk->nik", Rth_real, RW_real)
    t_M_seq = np.column_stack([d_diag["t_M_x"], d_diag["t_M_y"], d_diag["t_M_z"]])

    chunks = precompute_imu_chunks(d_diag, st_arr, imu_t, imu_gyr, imu_acc)
    R_rlg_exact = propagate_rlg_to_exact_ts(d_diag["t_end"], rlg["gt_t"], rlg["R_rlg"], ref_t, ref_gyr, w_E_gtW)

    t0b = json.loads(T0B_RESULTS_PATH.read_text())
    b_sens_true_dph = np.array(t0b["truth_calibration"][seq]["b_sensor_full_xyz_dph"], dtype=np.float64)

    return {
        "seq": seq,
        "src_dir": str(run_dir),
        "gt": gt,
        "rlg": rlg,
        "w_E_gtW": w_E_gtW,
        "lat0_deg": float(lat0),
        "d_diag": d_diag,
        "R_M_seq": R_M_seq,
        "t_M_seq": t_M_seq,
        "chunks": chunks,
        "R_rlg_exact": R_rlg_exact,
        "b_sens_true_dph": b_sens_true_dph,
    }


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    jac_check = verify_earth_rot_jacobian()
    print("=== 0. Analytic 13D Earth-Rotation Jacobian Check ===")
    print(f"  max_err_rot={jac_check['max_err_rot']:.2e}, max_err_bg={jac_check['max_err_bg']:.2e}, max_err_wE={jac_check['max_err_wE']:.2e}")
    print(f"  CARE P22_inf sqrt = {math.sqrt(P22_INF_CARE) * DPH:.3f} dph, sigma_wE = {SIGMA_W_E * DPH:.3f} dph, wE_vert = {OMEGA_E_VERT * DPH:.3f} dph")

    bundles = {
        "ParkingGarage1": load_sequence_bundle("ParkingGarage1", src_tag="IE2"),
        "Beltway1": load_sequence_bundle("Beltway1", src_tag="IE2"),
    }

    # Task 1: Baseline verification (N0 vs part5 + PG1 Q_Theta=0 5s control + Beltway1 IE3S source cross-check)
    print("\n=== 1. Task 1: Baseline Reproduction Check ===")
    pg_b = bundles["ParkingGarage1"]
    bw_b = bundles["Beltway1"]

    res_pg_q0 = run_offline_ekf(pg_b["d_diag"], pg_b["R_M_seq"], pg_b["t_M_seq"], pg_b["chunks"], "N0", sigma_lidar_deg=0.015, q_theta_zero_until_s=5.0)
    ev_pg_q0 = evaluate_run("ParkingGarage1", "N0", res_pg_q0, pg_b["d_diag"], pg_b["R_M_seq"], pg_b["t_M_seq"], pg_b["gt"], pg_b["rlg"], pg_b["R_rlg_exact"], pg_b["w_E_gtW"], pg_b["b_sens_true_dph"], t_cut_s=5.0)

    # Cross-check Beltway1 using IE3S_M/rep1 as input source
    bw_b_ie3s = load_sequence_bundle("Beltway1", src_tag="IE3S")
    res_bw_ie3s_n0 = run_offline_ekf(bw_b_ie3s["d_diag"], bw_b_ie3s["R_M_seq"], bw_b_ie3s["t_M_seq"], bw_b_ie3s["chunks"], "N0", sigma_lidar_deg=0.015)
    ev_bw_ie3s_n0 = evaluate_run("Beltway1", "N0", res_bw_ie3s_n0, bw_b_ie3s["d_diag"], bw_b_ie3s["R_M_seq"], bw_b_ie3s["t_M_seq"], bw_b_ie3s["gt"], bw_b_ie3s["rlg"], bw_b_ie3s["R_rlg_exact"], bw_b_ie3s["w_E_gtW"], bw_b_ie3s["b_sens_true_dph"], t_cut_s=0.0)

    all_results = {
        "host": "9950x",
        "constants": {
            "lat_deg": LAT_DEG,
            "omega_E_rad_s": OMEGA_E,
            "omega_E_horiz_dph": round(OMEGA_E_HORIZ * DPH, 4),
            "omega_E_vert_dph": round(OMEGA_E_VERT * DPH, 4),
            "sigma_wE_dph": round(SIGMA_W_E * DPH, 4),
            "sqrt_P22_inf_dph": round(math.sqrt(P22_INF_CARE) * DPH, 4),
            "sigma_lidar_deg": 0.015,
            "c0_pg1_rpe_t5_m": C0_PG1_RPE_T5,
            "c0_bw1_rpe_m": C0_BW1_RPE,
            "real_ie3s_pg1_rpe_t5_m": REAL_IE3S_PG1_RPE_T5,
            "real_ie3s_bw1_rpe_m": REAL_IE3S_BW1_RPE,
        },
        "jacobian_check": jac_check,
        "sequences": {},
        "baseline_checks": {},
        "sensitivity": {},
        "verdict": {},
    }

    # Task 2 & 3: Run N0..N3 on PG1 and Beltway1-M
    print("\n=== 2. Task 2-4: N0-N3 Replay on PG1 and Beltway1-M ===")
    for seq, t_cut in [("ParkingGarage1", 5.0), ("Beltway1", 0.0)]:
        b = bundles[seq]
        seq_res = {}
        print(f"\n--- {seq} (t_cut={t_cut}s, src={b['src_dir']}) ---")
        for cfg in ["N0", "N1", "N2", "N3"]:
            run_out = run_offline_ekf(b["d_diag"], b["R_M_seq"], b["t_M_seq"], b["chunks"], cfg, sigma_lidar_deg=0.015)
            ev = evaluate_run(seq, cfg, run_out, b["d_diag"], b["R_M_seq"], b["t_M_seq"], b["gt"], b["rlg"], b["R_rlg_exact"], b["w_E_gtW"], b["b_sens_true_dph"], t_cut_s=t_cut)
            seq_res[cfg] = ev

        # Calibration ratio real / offline
        n0_rpe = seq_res["N0"]["rpe_100m_m"]
        if seq == "ParkingGarage1":
            cal_ratio = REAL_IE3S_PG1_RPE_T5 / n0_rpe
            c0_ref = C0_PG1_RPE_T5
        else:
            cal_ratio = REAL_IE3S_BW1_RPE / n0_rpe
            c0_ref = C0_BW1_RPE

        for cfg in ["N0", "N1", "N2", "N3"]:
            ev = seq_res[cfg]
            cal_rpe = ev["rpe_100m_m"] * cal_ratio
            ev["cal_ratio_real_over_offline"] = round(cal_ratio, 6)
            ev["cal_rpe_100m_m"] = round(cal_rpe, 4)
            ev["cal_rpe_vs_c0"] = round(cal_rpe / c0_ref, 4)
            seg2_bz = ev["seg_details"][2]["bend_z_m"] if len(ev["seg_details"]) > 2 else None
            print(
                f"  {cfg}: RPE_off={ev['rpe_100m_m']:.4f}m -> RPE_cal={cal_rpe:.4f}m ({cal_rpe/c0_ref:.3f}x C0) | "
                f"Z={ev['z_rmse_m']:.4f}m | tilt_P90(RLG/GT)={ev['tilt_rlg_exact_mov_p90_deg']:.4f}/{ev['tilt_gt_assoc_mov_p90_deg']:.4f}deg "
                f"(all_max={ev['tilt_rlg_exact_all_max_deg']:.3f}deg) | "
                f"bg_eff(t>=7s) P90/max={ev['bg_err_eff_t7']['p90_dph']:.1f}/{ev['bg_err_eff_t7']['max_dph']:.1f}dph | "
                f"seg2_bend_z={seg2_bz} | inv: marg={ev['invariants']['max_marginal_diff_L']:.1e}, minEig={ev['invariants']['min_P_eig']:.1e}, stat={ev['invariants']['static_triggered']}({ev['invariants']['static_T_dur_s']}s)"
            )
            if cfg in {"N2", "N3"}:
                pts = {x["t_s"]: x for x in ev["wE_timeline"]}
                summary_str = " | ".join(
                    f"t={x['t_s']:.0f}s: err={x['wE_err_dph']:.2f} (est={x['wE_est_dph']}, true={x['wE_true_dph']})"
                    for x in ev["wE_timeline"]
                    if any(abs(x["t_s"] - target) < 0.6 for target in [30, 60, 70, 90, 120, 130, 180, 220])
                )
                print(f"      w_E: {summary_str}")

        all_results["sequences"][seq] = seq_res

    # Record baseline checks
    pg_n0_rpe = all_results["sequences"]["ParkingGarage1"]["N0"]["rpe_100m_m"]
    bw_n0_rpe = all_results["sequences"]["Beltway1"]["N0"]["rpe_100m_m"]
    all_results["baseline_checks"] = {
        "pg1_n0_rpe_m": pg_n0_rpe,
        "pg1_part5_ref_m": PART5_IE3S_PG1_RPE_T5,
        "pg1_rel_diff_pct": round(abs(pg_n0_rpe - PART5_IE3S_PG1_RPE_T5) / PART5_IE3S_PG1_RPE_T5 * 100.0, 4),
        "pg1_qth0_5s_rpe_m": ev_pg_q0["rpe_100m_m"],
        "pg1_qth0_5s_ref_m": 0.3147,
        "pg1_qth0_5s_rel_diff_pct": round(abs(ev_pg_q0["rpe_100m_m"] - 0.3147) / 0.3147 * 100.0, 4),
        "bw1_n0_ie2src_rpe_m": bw_n0_rpe,
        "bw1_n0_ie3ssrc_rpe_m": ev_bw_ie3s_n0["rpe_100m_m"],
        "bw1_ie2_vs_ie3s_src_diff_pct": round(abs(bw_n0_rpe - ev_bw_ie3s_n0["rpe_100m_m"]) / ev_bw_ie3s_n0["rpe_100m_m"] * 100.0, 4),
        "bw1_real_ie3s_rpe_m": REAL_IE3S_BW1_RPE,
        "bw1_cal_ratio": round(REAL_IE3S_BW1_RPE / bw_n0_rpe, 6),
        "pg1_cal_ratio": round(REAL_IE3S_PG1_RPE_T5 / pg_n0_rpe, 6),
    }
    print("\n  Baseline Check Summary:")
    print(f"    PG1 N0={pg_n0_rpe:.4f}m vs part5={PART5_IE3S_PG1_RPE_T5:.4f}m (diff={all_results['baseline_checks']['pg1_rel_diff_pct']:.4f}%)")
    print(f"    PG1 Q_th=0(5s)={ev_pg_q0['rpe_100m_m']:.4f}m vs part6=0.3147m (diff={all_results['baseline_checks']['pg1_qth0_5s_rel_diff_pct']:.4f}%)")
    print(f"    BW1 N0(IE2 src)={bw_n0_rpe:.4f}m vs N0(IE3S src)={ev_bw_ie3s_n0['rpe_100m_m']:.4f}m (diff={all_results['baseline_checks']['bw1_ie2_vs_ie3s_src_diff_pct']:.4f}%), real IE3S_M={REAL_IE3S_BW1_RPE:.4f}m, cal_ratio={all_results['baseline_checks']['bw1_cal_ratio']:.4f}")

    # Sensitivity across sigma_lidar_deg = [0.005, 0.015, 0.030]
    print("\n=== 3. Sensitivity across sigma_lidar_deg = [0.005, 0.015, 0.030] deg ===")
    for seq, t_cut in [("ParkingGarage1", 5.0), ("Beltway1", 0.0)]:
        b = bundles[seq]
        all_results["sensitivity"][seq] = {}
        for sig_l in [0.005, 0.015, 0.030]:
            rec = {}
            for cfg in ["N0", "N1", "N2", "N3"]:
                ro = run_offline_ekf(b["d_diag"], b["R_M_seq"], b["t_M_seq"], b["chunks"], cfg, sigma_lidar_deg=sig_l)
                ev = evaluate_run(seq, cfg, ro, b["d_diag"], b["R_M_seq"], b["t_M_seq"], b["gt"], b["rlg"], b["R_rlg_exact"], b["w_E_gtW"], b["b_sens_true_dph"], t_cut_s=t_cut)
                rec[cfg] = {
                    "rpe_m": ev["rpe_100m_m"],
                    "z_m": ev["z_rmse_m"],
                    "tilt_p90_deg": ev["tilt_rlg_exact_mov_p90_deg"],
                    "bg_eff_t7_max_dph": ev["bg_err_eff_t7"]["max_dph"],
                    "seg2_bend_z_m": ev["seg_details"][2]["bend_z_m"] if len(ev["seg_details"]) > 2 else None,
                }
            # Calibrate within each sigma_l
            ref_real = REAL_IE3S_PG1_RPE_T5 if seq == "ParkingGarage1" else REAL_IE3S_BW1_RPE
            ratio_l = ref_real / rec["N0"]["rpe_m"]
            for cfg in ["N0", "N1", "N2", "N3"]:
                rec[cfg]["cal_rpe_m"] = round(rec[cfg]["rpe_m"] * ratio_l, 4)
            all_results["sensitivity"][seq][str(sig_l)] = rec
            print(
                f"  {seq:14s} sig={sig_l:.3f} | N0={rec['N0']['rpe_m']:.4f} N1={rec['N1']['rpe_m']:.4f}(cal {rec['N1']['cal_rpe_m']:.4f}) "
                f"N2={rec['N2']['rpe_m']:.4f}(cal {rec['N2']['cal_rpe_m']:.4f}) N3={rec['N3']['rpe_m']:.4f}(cal {rec['N3']['cal_rpe_m']:.4f})"
            )

    # Evaluate locked PRELOCK thresholds D1, D2, D3
    pg_n2 = all_results["sequences"]["ParkingGarage1"]["N2"]
    bw_n3 = all_results["sequences"]["Beltway1"]["N3"]

    def get_wE_at(ev, target_t):
        best = min(ev["wE_timeline"], key=lambda x: abs(x["t_s"] - target_t))
        return best

    pg_wE_90 = get_wE_at(pg_n2, 90.0)
    # Beltway1 first U-turn ends at t=70.0s (yaw +76.8 -> -183.0 over [50, 70]s); +60s = 130.0s
    bw_wE_130 = get_wE_at(bw_n3, 130.0)
    bw_wE_120 = get_wE_at(bw_n3, 120.0)

    d1_rpe_pass = pg_n2["cal_rpe_100m_m"] <= 0.3412
    d1_bend_pass = abs(pg_n2["seg_details"][2]["bend_z_m"]) <= 0.20
    d1_bg_pass = pg_n2["bg_err_eff_t7"]["max_dph"] < 150.0
    d1_pass = bool(d1_rpe_pass and d1_bend_pass and d1_bg_pass)

    d2_rpe_pass = bw_n3["cal_rpe_100m_m"] <= 0.3921
    d2_tilt_pass = bw_n3["tilt_rlg_exact_mov_p90_deg"] <= 0.25
    d2_pass = bool(d2_rpe_pass and d2_tilt_pass)

    d3_pg_pass = pg_wE_90["wE_err_dph"] <= 4.0
    d3_bw_pass = bw_wE_130["wE_err_dph"] <= 4.0
    d3_pass = bool(d3_pg_pass and d3_bw_pass)

    overall_pass = bool(d1_pass and d2_pass and d3_pass)

    all_results["verdict"] = {
        "D1_PG1": {
            "pass": d1_pass,
            "cal_rpe_100m_m": pg_n2["cal_rpe_100m_m"],
            "cal_rpe_thresh_m": 0.3412,
            "cal_rpe_pass": d1_rpe_pass,
            "seg2_bend_z_m": pg_n2["seg_details"][2]["bend_z_m"],
            "seg2_bend_z_thresh_m": 0.20,
            "seg2_bend_z_pass": d1_bend_pass,
            "bg_err_eff_t7_max_dph": pg_n2["bg_err_eff_t7"]["max_dph"],
            "bg_err_sens_t7_max_dph": pg_n2["bg_err_sens_t7"]["max_dph"],
            "bg_err_thresh_dph": 150.0,
            "bg_err_pass": d1_bg_pass,
        },
        "D2_Beltway1_M": {
            "pass": d2_pass,
            "cal_rpe_100m_m": bw_n3["cal_rpe_100m_m"],
            "cal_rpe_thresh_m": 0.3921,
            "cal_rpe_pass": d2_rpe_pass,
            "tilt_p90_rlg_deg": bw_n3["tilt_rlg_exact_mov_p90_deg"],
            "tilt_p90_gt_deg": bw_n3["tilt_gt_assoc_mov_p90_deg"],
            "tilt_p90_thresh_deg": 0.25,
            "tilt_p90_pass": d2_tilt_pass,
        },
        "D3_wE_observability": {
            "pass": d3_pass,
            "pg1_t90": pg_wE_90,
            "pg1_pass": d3_pg_pass,
            "bw1_uturn_end_s": 70.0,
            "bw1_t130_post60s": bw_wE_130,
            "bw1_t120_ref": bw_wE_120,
            "bw1_pass": d3_bw_pass,
            "thresh_dph": 4.0,
        },
        "overall_pass": overall_pass,
        "label": "FINAL3 预测通过离线预演" if overall_pass else "FINAL3 预测不成立",
    }

    print("\n=== 4. PRELOCK Verdict (D1-D3) ===")
    print(json.dumps(all_results["verdict"], indent=2, ensure_ascii=False))

    out_path = OUT_DIR / "t0d_results.json"
    out_path.write_text(json.dumps(all_results, indent=2, ensure_ascii=False) + "\n")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
