#!/usr/bin/env python3
"""LIO-independent per-sequence GT extrinsic calibration operator (Neon-CAL).

Inputs: ONLY raw sequence directory files (never reads outputs/):
  - m300/imu.txt (col 0: timestamp ns, cols 8:11: gyro rad/s, cols 14:17: accel m/s^2)
  - refsys/imu.txt (col 0: timestamp ns, cols 8:11: RLG gyro rad/s, cols 14:17: accel m/s^2)
  - metadata/lidar_timestamps.txt (ns)
  - refsys/lidar_poses_ref.txt (N x 12, 3x4 pose matrices; fallback if refsys/imu.txt absent)

Method A (primary):
  Integrate m300 gyroscope and refsys RLG gyroscope (or GT pose relative rotation if
  refsys/imu.txt is absent) over 1 s windows aligned to LiDAR timestamps. Select
  windows with turn angle > 2 deg (excluding windows overlapping known GT position
  step frames +/- 1 s), and solve centered Kabsch (jointly eliminating constant m300
  gyro bias b_g):
      min_{dR in SO(3), b_g in R^3} sum ||a_L,i - dR @ a_G,i - b_g||^2
  yielding v^L = dR @ v^G.

Method B (verification):
  On static segments (GT speed < 0.05 m/s for >= 5 s), compare m300 specific-force
  direction with dR @ R_gt_lvl^T @ e_z and report duration-weighted angular residual.

Hard-coded qualification gates:
  - n_turn_windows >= 100
  - half_diff_deg <= 0.2 deg
  - static_residual_deg <= 0.25 deg (if static segment exists; else recorded as "无静止段")
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

# Locked operator parameters
WINDOW_SEC = 1.0
WINDOW_TOL_SEC = 0.15
WINDOW_STRIDE_FRAMES = 2
MIN_TURN_DEG = 2.0
STEP_EXCLUDE_MARGIN_SEC = 1.0

STATIC_SPEED_THRESH_MPS = 0.05
STATIC_MIN_DURATION_SEC = 5.0

# Hard-coded qualification gates
GATE_MIN_TURN_WINDOWS = 100
GATE_MAX_HALF_DIFF_DEG = 0.2
GATE_MAX_STATIC_RESIDUAL_DEG = 0.25

# Known GT position-step frames (0-indexed in lidar_timestamps / lidar_poses_ref)
KNOWN_GT_STEP_FRAMES: Dict[str, List[int]] = {
    "Beltway1": [438],
    "ParkingGarage1": [485],
}

DEFAULT_GT_FALLBACK_DIR = pathlib.Path(
    os.environ.get("ODYSSEY_GT_FALLBACK_DIR", "/workspace/work/paper-odyssey/gt_reconstructed")
)


def exp_so3(w: np.ndarray) -> np.ndarray:
    """Rodrigues exponential map from R^3 to SO(3)."""
    th = float(np.linalg.norm(w))
    if th < 1e-12:
        return np.eye(3, dtype=np.float64)
    k = w / th
    K = np.array(
        [[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]],
        dtype=np.float64,
    )
    return np.eye(3, dtype=np.float64) + np.sin(th) * K + (1.0 - np.cos(th)) * (K @ K)


def log_so3(R: np.ndarray) -> np.ndarray:
    """Logarithm map from SO(3) to R^3 (supports batch shape (..., 3, 3))."""
    R = np.asarray(R, dtype=np.float64)
    tr = np.trace(R, axis1=-2, axis2=-1)
    c = np.clip((tr - 1.0) * 0.5, -1.0, 1.0)
    th = np.arccos(c)
    v = np.stack(
        [
            R[..., 2, 1] - R[..., 1, 2],
            R[..., 0, 2] - R[..., 2, 0],
            R[..., 1, 0] - R[..., 0, 1],
        ],
        axis=-1,
    )
    sin_th = np.sin(th)
    s = np.where(th < 1e-9, 0.5, th / (2.0 * np.where(np.abs(sin_th) < 1e-12, 1.0, sin_th)))
    return v * s[..., None]


def rot_to_quat_xyzw(R: np.ndarray) -> np.ndarray:
    """Convert 3x3 rotation matrix to unit quaternion [x, y, z, w] with w >= 0."""
    tr = R[0, 0] + R[1, 1] + R[2, 2]
    if tr > 0.0:
        s = 2.0 * np.sqrt(tr + 1.0)
        w = 0.25 * s
        x = (R[2, 1] - R[1, 2]) / s
        y = (R[0, 2] - R[2, 0]) / s
        z = (R[1, 0] - R[0, 1]) / s
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = 2.0 * np.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2])
        w = (R[2, 1] - R[1, 2]) / s
        x = 0.25 * s
        y = (R[0, 1] + R[1, 0]) / s
        z = (R[0, 2] + R[2, 0]) / s
    elif R[1, 1] > R[2, 2]:
        s = 2.0 * np.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2])
        w = (R[0, 2] - R[2, 0]) / s
        x = (R[0, 1] + R[1, 0]) / s
        y = 0.25 * s
        z = (R[1, 2] + R[2, 1]) / s
    else:
        s = 2.0 * np.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1])
        w = (R[1, 0] - R[0, 1]) / s
        x = (R[0, 2] + R[2, 0]) / s
        y = (R[1, 2] + R[2, 1]) / s
        z = 0.25 * s
    q = np.array([x, y, z, w], dtype=np.float64)
    q /= np.linalg.norm(q)
    if q[3] < 0.0:
        q = -q
    return q


def rot_to_rpy_deg(R: np.ndarray) -> List[float]:
    """ZYX intrinsic Euler angles [roll, pitch, yaw] in degrees."""
    roll = float(np.degrees(np.arctan2(R[2, 1], R[2, 2])))
    pitch = float(np.degrees(np.arcsin(np.clip(-R[2, 0], -1.0, 1.0))))
    yaw = float(np.degrees(np.arctan2(R[1, 0], R[0, 0])))
    return [roll, pitch, yaw]


def align_vec_to_z(v: np.ndarray) -> np.ndarray:
    u = v / np.linalg.norm(v)
    z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    c = float(np.clip(np.dot(u, z), -1.0, 1.0))
    if c > 1.0 - 1e-12:
        return np.eye(3, dtype=np.float64)
    axis = np.cross(u, z)
    s = float(np.linalg.norm(axis))
    axis /= s
    K = np.array(
        [[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]],
        dtype=np.float64,
    )
    return np.eye(3, dtype=np.float64) + K * s + (K @ K) * (1.0 - c)


def load_raw_sequence(
    seq_dir: pathlib.Path,
    gt_fallback_dir: pathlib.Path = DEFAULT_GT_FALLBACK_DIR,
) -> Dict[str, Any]:
    """Load raw m300 IMU, refsys IMU (if present), and leveled refsys GT purely from seq_dir."""
    ts_gt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    gt_file = seq_dir / "refsys/lidar_poses_ref.txt"
    if not gt_file.exists():
        gt_file = gt_fallback_dir / f"{seq_dir.name}_lidar_poses_ref.txt"
    T_gt = np.loadtxt(gt_file, dtype=np.float64).reshape(-1, 3, 4)
    R_gt = T_gt[:, :, :3]
    p_gt = T_gt[:, :, 3]

    ref_imu_file = seq_dir / "refsys/imu.txt"
    ref_t = None
    ref_gyr = None
    ref_acc = None
    if ref_imu_file.exists():
        ref_imu = np.loadtxt(ref_imu_file, dtype=np.float64)
        rt = ref_imu[:, 0] * 1e-9
        keep_r = np.concatenate([[True], np.diff(rt) > 0.0])
        ref_t = rt[keep_r]
        ref_gyr = ref_imu[keep_r, 8:11]
        ref_acc = ref_imu[keep_r, 14:17]

    g_file = seq_dir / "refsys/gravity_up.txt"
    if g_file.exists():
        g_world_gt = np.loadtxt(g_file, dtype=np.float64).reshape(3)
    elif ref_t is not None and ref_acc is not None:
        v_gt = np.gradient(p_gt, ts_gt, axis=0)
        a_gt = np.gradient(v_gt, ts_gt, axis=0)
        idx = np.clip(np.searchsorted(ref_t, ts_gt), 0, len(ref_t) - 1)
        g_world_gt = (np.einsum("nij,nj->ni", R_gt, ref_acc[idx]) - a_gt).mean(axis=0)
    else:
        raise FileNotFoundError(f"Neither refsys/gravity_up.txt nor refsys/imu.txt found in {seq_dir}")
    R_level = align_vec_to_z(g_world_gt)
    R_gt_lvl = np.einsum("ij,njk->nik", R_level, R_gt)

    m300 = np.loadtxt(seq_dir / "m300/imu.txt", dtype=np.float64)
    imu_t = m300[:, 0] * 1e-9
    keep_m = np.concatenate([[True], np.diff(imu_t) > 0.0])
    return {
        "ts_gt": ts_gt,
        "p_gt": p_gt,
        "R_gt": R_gt,
        "R_gt_lvl": R_gt_lvl,
        "imu_t": imu_t[keep_m],
        "imu_gyr": m300[keep_m, 8:11],
        "imu_acc": m300[keep_m, 14:17],
        "ref_t": ref_t,
        "ref_gyr": ref_gyr,
    }


def integrate_gyro_window(
    imu_t: np.ndarray,
    imu_gyr: np.ndarray,
    t0: float,
    t1: float,
) -> Optional[np.ndarray]:
    """Integrate gyroscope on [t0, t1] with midpoint SO(3) rule and boundary interpolation."""
    if t0 < imu_t[0] or t1 > imu_t[-1] or t1 <= t0:
        return None
    i0 = int(np.searchsorted(imu_t, t0, side="right"))
    i1 = int(np.searchsorted(imu_t, t1, side="left"))

    def interp_gyr(t: float, idx_right: int) -> np.ndarray:
        if idx_right <= 0:
            return imu_gyr[0]
        if idx_right >= len(imu_t):
            return imu_gyr[-1]
        ta, tb = imu_t[idx_right - 1], imu_t[idx_right]
        if tb <= ta:
            return imu_gyr[idx_right - 1]
        alpha = (t - ta) / (tb - ta)
        return (1.0 - alpha) * imu_gyr[idx_right - 1] + alpha * imu_gyr[idx_right]

    w0 = interp_gyr(t0, i0)
    w1 = interp_gyr(t1, i1)

    if i0 < i1:
        ts = np.concatenate([[t0], imu_t[i0:i1], [t1]])
        ws = np.vstack([w0[None, :], imu_gyr[i0:i1], w1[None, :]])
    else:
        ts = np.array([t0, t1], dtype=np.float64)
        ws = np.vstack([w0[None, :], w1[None, :]])

    R = np.eye(3, dtype=np.float64)
    dts = np.diff(ts)
    w_mid = 0.5 * (ws[:-1] + ws[1:])
    for dt, wm in zip(dts, w_mid):
        if dt > 0.0:
            R = R @ exp_so3(wm * dt)
    return R


def solve_kabsch_centered(a_L: np.ndarray, a_G: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Solve min_{R in SO(3), b in R^3} sum ||a_L - R @ a_G - b||^2."""
    mL = np.mean(a_L, axis=0)
    mG = np.mean(a_G, axis=0)
    H = (a_L - mL).T @ (a_G - mG)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(U @ Vt)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0.0 else -1.0])
    R = U @ D @ Vt
    b = mL - R @ mG
    return R, b


def _window_overlaps_excluded(t0: float, t1: float, excluded_intervals: List[Tuple[float, float]]) -> bool:
    for ex0, ex1 in excluded_intervals:
        if t0 <= ex1 and t1 >= ex0:
            return True
    return False


def compute_method_a(
    ts_gt: np.ndarray,
    R_gt: np.ndarray,
    imu_t: np.ndarray,
    imu_gyr: np.ndarray,
    ref_t: Optional[np.ndarray],
    ref_gyr: Optional[np.ndarray],
    excluded_intervals: List[Tuple[float, float]],
) -> Dict[str, Any]:
    use_ref_imu = (ref_t is not None) and (ref_gyr is not None)
    ref_source = "refsys/imu.txt" if use_ref_imu else "refsys/lidar_poses_ref.txt"

    a_L_list: List[np.ndarray] = []
    a_G_list: List[np.ndarray] = []
    n_total_windows = 0
    n_excluded_step = 0

    min_turn_rad = np.radians(MIN_TURN_DEG)
    n_gt = len(ts_gt)
    for j in range(0, n_gt - 1, WINDOW_STRIDE_FRAMES):
        t0 = float(ts_gt[j])
        target_t1 = t0 + WINDOW_SEC
        k = int(np.searchsorted(ts_gt, target_t1))
        best_k = None
        best_err = 1e9
        for cand in (k - 1, k):
            if j < cand < n_gt:
                err = abs(float(ts_gt[cand]) - target_t1)
                if err < best_err:
                    best_err = err
                    best_k = cand
        if best_k is None or best_err > WINDOW_TOL_SEC:
            continue
        t1 = float(ts_gt[best_k])
        n_total_windows += 1
        if _window_overlaps_excluded(t0, t1, excluded_intervals):
            n_excluded_step += 1
            continue

        if use_ref_imu:
            dR_G = integrate_gyro_window(ref_t, ref_gyr, t0, t1)
            if dR_G is None:
                continue
        else:
            dR_G = R_gt[j].T @ R_gt[best_k]

        a_G = log_so3(dR_G)
        if float(np.linalg.norm(a_G)) <= min_turn_rad:
            continue

        dR_L = integrate_gyro_window(imu_t, imu_gyr, t0, t1)
        if dR_L is None:
            continue
        a_L = log_so3(dR_L)

        a_L_list.append(a_L)
        a_G_list.append(a_G)

    n_turn = len(a_L_list)
    if n_turn < 3:
        raise RuntimeError(f"Too few turn windows ({n_turn}) for Kabsch calibration")

    a_L_arr = np.asarray(a_L_list, dtype=np.float64)
    a_G_arr = np.asarray(a_G_list, dtype=np.float64)
    dR, b_g = solve_kabsch_centered(a_L_arr, a_G_arr)

    vec_res_deg = np.degrees(np.linalg.norm(a_L_arr - (a_G_arr @ dR.T + b_g[None, :]), axis=1))

    # Half-split consistency (first half vs second half of turn windows in chronological order)
    mid = n_turn // 2
    dR_h1, _ = solve_kabsch_centered(a_L_arr[:mid], a_G_arr[:mid])
    dR_h2, _ = solve_kabsch_centered(a_L_arr[mid:], a_G_arr[mid:])
    rel_h = dR_h1.T @ dR_h2
    rel_h_rv_deg = np.degrees(log_so3(rel_h))
    half_diff_deg = float(np.linalg.norm(rel_h_rv_deg))

    return {
        "dR": dR,
        "ref_source": ref_source,
        "est_gyro_bias_deg_s": [round(float(x), 6) for x in np.degrees(b_g) / WINDOW_SEC],
        "n_total_windows": int(n_total_windows),
        "n_excluded_step_windows": int(n_excluded_step),
        "n_turn_windows": int(n_turn),
        "residual_vec_deg": {
            "mean": round(float(np.mean(vec_res_deg)), 6),
            "median": round(float(np.median(vec_res_deg)), 6),
            "rms": round(float(np.sqrt(np.mean(vec_res_deg ** 2))), 6),
            "p95": round(float(np.percentile(vec_res_deg, 95)), 6),
            "max": round(float(np.max(vec_res_deg)), 6),
        },
        "half_split": {
            "n_half1": int(mid),
            "n_half2": int(n_turn - mid),
            "half1_rpy_deg": [round(x, 6) for x in rot_to_rpy_deg(dR_h1)],
            "half2_rpy_deg": [round(x, 6) for x in rot_to_rpy_deg(dR_h2)],
            "half1_vs_half2_rotvec_deg": [round(float(x), 6) for x in rel_h_rv_deg],
            "half_diff_deg": round(half_diff_deg, 6),
        },
    }


def compute_method_b(
    ts_gt: np.ndarray,
    p_gt: np.ndarray,
    R_gt_lvl: np.ndarray,
    imu_t: np.ndarray,
    imu_acc: np.ndarray,
    dR: np.ndarray,
    excluded_intervals: List[Tuple[float, float]],
) -> Dict[str, Any]:
    """Verify dR on static segments (GT speed < 0.05 m/s for >= 5 s)."""
    v_gt = np.linalg.norm(np.gradient(p_gt, ts_gt, axis=0), axis=1)
    is_static = v_gt < STATIC_SPEED_THRESH_MPS
    for ex0, ex1 in excluded_intervals:
        is_static &= ~((ts_gt >= ex0) & (ts_gt <= ex1))

    segs: List[Tuple[int, int]] = []
    i = 0
    n = len(is_static)
    while i < n:
        if is_static[i]:
            j = i
            while j < n and is_static[j]:
                j += 1
            if (ts_gt[j - 1] - ts_gt[i]) >= STATIC_MIN_DURATION_SEC:
                segs.append((i, j - 1))
            i = j
        else:
            i += 1

    if not segs:
        return {
            "has_static_segment": False,
            "status": "无静止段",
            "n_segments": 0,
            "total_duration_s": 0.0,
            "static_residual_deg": None,
            "uncalibrated_residual_deg": None,
            "segments": [],
        }

    e_z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    seg_reports = []
    total_dur = 0.0
    weighted_cal_num = 0.0
    weighted_raw_num = 0.0

    for i0, i1 in segs:
        t0, t1 = float(ts_gt[i0]), float(ts_gt[i1])
        dur = t1 - t0
        m = (imu_t >= t0) & (imu_t <= t1)
        if np.sum(m) < 10:
            continue
        acc_mean = np.mean(imu_acc[m], axis=0)
        u_imu = acc_mean / np.linalg.norm(acc_mean)

        u_gt_G_frames = np.einsum("nji,j->ni", R_gt_lvl[i0 : i1 + 1], e_z)
        u_gt_G = np.mean(u_gt_G_frames, axis=0)
        u_gt_G /= np.linalg.norm(u_gt_G)

        u_pred_cal = dR @ u_gt_G
        u_pred_cal /= np.linalg.norm(u_pred_cal)

        ang_cal_deg = float(np.degrees(np.arccos(np.clip(np.dot(u_imu, u_pred_cal), -1.0, 1.0))))
        ang_raw_deg = float(np.degrees(np.arccos(np.clip(np.dot(u_imu, u_gt_G), -1.0, 1.0))))
        rot_err_deg = np.degrees(np.cross(u_pred_cal, u_imu))

        seg_reports.append(
            {
                "frame_start": int(i0),
                "frame_end": int(i1),
                "t_rel_start_s": round(t0 - float(ts_gt[0]), 3),
                "t_rel_end_s": round(t1 - float(ts_gt[0]), 3),
                "duration_s": round(dur, 3),
                "n_imu_samples": int(np.sum(m)),
                "residual_deg": round(ang_cal_deg, 6),
                "uncalibrated_residual_deg": round(ang_raw_deg, 6),
                "axis_err_deg_xyz": [round(float(x), 6) for x in rot_err_deg],
            }
        )
        total_dur += dur
        weighted_cal_num += ang_cal_deg * dur
        weighted_raw_num += ang_raw_deg * dur

    if not seg_reports:
        return {
            "has_static_segment": False,
            "status": "无静止段",
            "n_segments": 0,
            "total_duration_s": 0.0,
            "static_residual_deg": None,
            "uncalibrated_residual_deg": None,
            "segments": [],
        }

    mean_cal_deg = weighted_cal_num / total_dur
    mean_raw_deg = weighted_raw_num / total_dur
    return {
        "has_static_segment": True,
        "status": "ok",
        "n_segments": len(seg_reports),
        "total_duration_s": round(total_dur, 3),
        "static_residual_deg": round(mean_cal_deg, 6),
        "uncalibrated_residual_deg": round(mean_raw_deg, 6),
        "segments": seg_reports,
    }


def calibrate_sequence(
    seq_dir: pathlib.Path,
    seq_name: Optional[str] = None,
    gt_fallback_dir: pathlib.Path = DEFAULT_GT_FALLBACK_DIR,
    extra_step_frames: Optional[List[int]] = None,
) -> Dict[str, Any]:
    seq_dir = pathlib.Path(seq_dir)
    seq = seq_name if seq_name is not None else seq_dir.name
    raw = load_raw_sequence(seq_dir, gt_fallback_dir=gt_fallback_dir)
    ts_gt = raw["ts_gt"]

    step_frames = list(KNOWN_GT_STEP_FRAMES.get(seq, []))
    if extra_step_frames:
        for f in extra_step_frames:
            if f not in step_frames:
                step_frames.append(int(f))
    excluded_intervals: List[Tuple[float, float]] = []
    for f in step_frames:
        if 0 <= f < len(ts_gt):
            t_s = float(ts_gt[f])
            excluded_intervals.append((t_s - STEP_EXCLUDE_MARGIN_SEC, t_s + STEP_EXCLUDE_MARGIN_SEC))

    res_a = compute_method_a(
        ts_gt,
        raw["R_gt"],
        raw["imu_t"],
        raw["imu_gyr"],
        raw["ref_t"],
        raw["ref_gyr"],
        excluded_intervals,
    )
    dR = res_a["dR"]
    res_b = compute_method_b(
        ts_gt,
        raw["p_gt"],
        raw["R_gt_lvl"],
        raw["imu_t"],
        raw["imu_acc"],
        dR,
        excluded_intervals,
    )

    n_turn = res_a["n_turn_windows"]
    half_diff = res_a["half_split"]["half_diff_deg"]
    static_res = res_b["static_residual_deg"]

    gate_turn = n_turn >= GATE_MIN_TURN_WINDOWS
    gate_half = half_diff <= GATE_MAX_HALF_DIFF_DEG
    if res_b["has_static_segment"]:
        gate_static = (static_res is not None) and (static_res <= GATE_MAX_STATIC_RESIDUAL_DEG)
    else:
        gate_static = True

    failed_gates: List[str] = []
    if not gate_turn:
        failed_gates.append(f"n_turn_windows={n_turn} < {GATE_MIN_TURN_WINDOWS}")
    if not gate_half:
        failed_gates.append(f"half_diff_deg={half_diff:.4f} > {GATE_MAX_HALF_DIFF_DEG}")
    if not gate_static:
        failed_gates.append(f"static_residual_deg={static_res:.4f} > {GATE_MAX_STATIC_RESIDUAL_DEG}")

    qualified = gate_turn and gate_half and gate_static

    quat_xyzw = rot_to_quat_xyzw(dR)
    rpy_deg = rot_to_rpy_deg(dR)
    rotvec_deg = np.degrees(log_so3(dR))

    op_path = pathlib.Path(__file__).resolve()
    op_sha256 = hashlib.sha256(op_path.read_bytes()).hexdigest()

    return {
        "sequence": seq,
        "qualified": bool(qualified),
        "failed_gates": failed_gates,
        "ref_source": res_a["ref_source"],
        "gates": {
            "min_turn_windows": GATE_MIN_TURN_WINDOWS,
            "max_half_diff_deg": GATE_MAX_HALF_DIFF_DEG,
            "max_static_residual_deg": GATE_MAX_STATIC_RESIDUAL_DEG,
            "pass_turn_windows": bool(gate_turn),
            "pass_half_diff": bool(gate_half),
            "pass_static_residual": bool(gate_static),
            "static_status": res_b["status"],
        },
        "dR_cal": [[float(v) for v in row] for row in dR],
        "quat_xyzw": [float(v) for v in quat_xyzw],
        "euler_zyx_deg": [round(float(v), 6) for v in rpy_deg],
        "rotvec_deg": [round(float(v), 6) for v in rotvec_deg],
        "est_gyro_bias_deg_s": res_a["est_gyro_bias_deg_s"],
        "n_turn_windows": int(n_turn),
        "n_total_windows": int(res_a["n_total_windows"]),
        "n_excluded_step_windows": int(res_a["n_excluded_step_windows"]),
        "excluded_step_frames": step_frames,
        "residual_vec_deg": res_a["residual_vec_deg"],
        "half_split": res_a["half_split"],
        "static_verification": res_b,
        "operator": "scripts/odyssey/calib_gt_extrinsic.py",
        "operator_sha256": op_sha256,
    }


def main() -> None:
    ap = argparse.ArgumentParser(
        description="LIO-independent per-sequence GT extrinsic calibration (v^L = dR @ v^G)."
    )
    ap.add_argument("--seq-dir", type=pathlib.Path, required=True, help="Raw sequence directory")
    ap.add_argument("--seq-name", type=str, default=None, help="Override sequence name (default: dir basename)")
    ap.add_argument("--gt-fallback-dir", type=pathlib.Path, default=DEFAULT_GT_FALLBACK_DIR)
    ap.add_argument("--extra-step-frames", type=int, nargs="*", default=None)
    ap.add_argument("--out", type=pathlib.Path, default=None, help="Optional output JSON path")
    args = ap.parse_args()

    res = calibrate_sequence(
        args.seq_dir,
        seq_name=args.seq_name,
        gt_fallback_dir=args.gt_fallback_dir,
        extra_step_frames=args.extra_step_frames,
    )
    txt = json.dumps(res, indent=2, ensure_ascii=False) + "\n"
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
