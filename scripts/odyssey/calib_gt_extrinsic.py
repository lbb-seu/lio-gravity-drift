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
DEFAULT_RIG_PATH = pathlib.Path(__file__).resolve().parents[2] / "configs/eval/odyssey_rig_ouster_m300.json"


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


# =============================================================================
# Operator v3 (Neon-CAL3): Zero-odometry LiDAR scan-to-scan point-to-plane ICP
# hand-eye calibration (Ouster <- pose) + GT quality window filter + m300 <- pose
# auxiliary verification.
# =============================================================================

# Hard-coded v3 ICP & quality-filter parameters
GT_QUALITY_MAX_DIFF_DEG = 0.1
BOOTSTRAP_N = 200
BOOTSTRAP_SEED = 20261206
GATE_MAX_BOOT_YAW_STD_DEG = 0.1

ICP_VOXEL_SIZE_M = 0.4
ICP_MIN_RANGE_M = 2.0
ICP_MAX_RANGE_M = 60.0
ICP_MAX_CORR_DIST_M = 0.8
ICP_MAX_P2PL_RES_M = 0.35
ICP_CAUCHY_SCALE_M = 0.05
ICP_MIN_NORMAL_COS = 0.90
ICP_MAX_ITERS = 30
ICP_MIN_INLIERS = 30
ICP_MIN_FITNESS = 0.30
ICP_MIN_HESSIAN_EIG = 50.0
ICP_MIN_ROT_HESSIAN_EIG = 5000.0

_NEIGH_7 = np.array(
    [[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]],
    dtype=np.int64,
)

# Reference v1 (LIO Beltway1) extrinsic for comparison only (never used in calibration)
V1_LIO_BELTWAY1_DR = np.array(
    [
        [0.999949778437848, -0.008477440277261, -0.005345428743046],
        [0.008466900377659, 0.999962172413206, -0.001991316313476],
        [0.005362107803497, 0.001945957093817, 0.999983730393096],
    ],
    dtype=np.float64,
)
V1_LIO_BELTWAY1_RPY_DEG = [0.1115, -0.3072, 0.4851]


def solve_kabsch_uncentered(a_L: np.ndarray, a_G: np.ndarray) -> np.ndarray:
    """Solve min_{R in SO(3)} sum ||a_L - R @ a_G||^2."""
    H = a_L.T @ a_G
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(U @ Vt)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0.0 else -1.0])
    return U @ D @ Vt


def _pack_voxel_keys(idx_xyz: np.ndarray) -> np.ndarray:
    off = 1 << 19
    return ((idx_xyz[:, 0] + off) << 40) | ((idx_xyz[:, 1] + off) << 20) | (idx_xyz[:, 2] + off)


def deskew_and_extract_surfels(
    raw_pc: np.ndarray,
    t_frame: float,
    imu_t: np.ndarray,
    imu_gyr: np.ndarray,
    v_L: np.ndarray,
    is_organized_128: bool = True,
    voxel_size: float = ICP_VOXEL_SIZE_M,
    rmin: float = ICP_MIN_RANGE_M,
    rmax: float = ICP_MAX_RANGE_M,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Deskew a single LiDAR scan to frame-start t_frame and extract planar surfels.

    Rotation deskewing uses 2 ms piecewise SO(3) integration of raw m300 gyro;
    translation deskewing uses linear velocity v_L = R_{m300<-pose} @ v_gt^G.
    Surface normals are computed from the 128 x n_cols organized range grid
    (or voxel PCA fallback for unorganized scans), then aggregated into
    voxel surfels with normal-consistency filtering (||mean(n)|| > 0.92).
    """
    t_grid = np.linspace(0.0, 0.12, 61)
    R_grid = np.zeros((61, 3, 3), dtype=np.float64)
    R_grid[0] = np.eye(3, dtype=np.float64)
    for i in range(1, 61):
        dR = integrate_gyro_window(imu_t, imu_gyr, t_frame + float(t_grid[i - 1]), t_frame + float(t_grid[i]))
        R_grid[i] = R_grid[i - 1] @ (dR if dR is not None else np.eye(3, dtype=np.float64))

    if is_organized_128 and (raw_pc.shape[0] % 128 == 0):
        n_cols = raw_pc.shape[0] // 128
        pc = raw_pc.reshape(128, n_cols, 6)
        xyz = pc[:, :, :3].astype(np.float64)
        t_rel = pc[:, :, 3].astype(np.float64) * 1e-9

        valid = np.all(np.isfinite(xyz), axis=-1) & np.isfinite(t_rel) & (t_rel >= 0.0) & (t_rel <= 0.15)
        r2 = np.where(valid, np.sum(np.where(valid[..., None], xyz, 0.0) ** 2, axis=-1), 0.0)
        rng = np.sqrt(r2)
        valid &= (rng > rmin) & (rng < rmax)

        xyz_d = np.zeros_like(xyz)
        vi = np.nonzero(valid)
        t_v = t_rel[vi]
        b = np.clip((t_v * 500.0).astype(np.int64), 0, 60)
        xyz_d[vi] = np.einsum("nij,nj->ni", R_grid[b], xyz[vi]) + t_v[:, None] * v_L[None, :]

        p_u = xyz_d[:-2, :, :]
        p_d = xyz_d[2:, :, :]
        p_l = np.roll(xyz_d[1:-1, :, :], 2, axis=1)
        p_r = np.roll(xyz_d[1:-1, :, :], -2, axis=1)
        p_c = xyz_d[1:-1, :, :]

        v_ok = (
            valid[1:-1, :]
            & valid[:-2, :]
            & valid[2:, :]
            & np.roll(valid[1:-1, :], 2, axis=1)
            & np.roll(valid[1:-1, :], -2, axis=1)
        )
        rc = rng[1:-1, :]
        max_jump = np.maximum(0.3, 0.06 * rc)
        v_ok &= (np.abs(rng[:-2, :] - rc) < max_jump) & (np.abs(rng[2:, :] - rc) < max_jump)
        v_ok &= (np.abs(np.roll(rc, 2, axis=1) - rc) < max_jump) & (np.abs(np.roll(rc, -2, axis=1) - rc) < max_jump)

        dv = p_d - p_u
        dh = p_r - p_l
        nrm = np.cross(dv, dh)
        n_len = np.linalg.norm(nrm, axis=-1)
        v_ok &= (n_len > 1e-6) & (n_len > 0.3 * np.linalg.norm(dv, axis=-1) * np.linalg.norm(dh, axis=-1))

        pts = p_c[v_ok]
        ns = nrm[v_ok] / n_len[v_ok, None]
        ns[np.einsum("ij,ij->i", ns, pts) > 0.0] *= -1.0

        vidx = np.floor(pts / voxel_size).astype(np.int64)
        keys = _pack_voxel_keys(vidx)
        order = np.argsort(keys)
        keys_s, pts_s, ns_s = keys[order], pts[order], ns[order]
        uniq_keys, idx_start, counts = np.unique(keys_s, return_index=True, return_counts=True)

        p_mean = np.add.reduceat(pts_s, idx_start, axis=0) / counts[:, None]
        n_sum = np.add.reduceat(ns_s, idx_start, axis=0)
        n_norm = np.linalg.norm(n_sum, axis=1)
        keep = (counts >= 3) & ((n_norm / counts) > 0.92)
        return uniq_keys[keep], p_mean[keep], n_sum[keep] / n_norm[keep, None]

    # Fallback for unorganized scans: voxel PCA planar surfels
    xyz = raw_pc[:, :3].astype(np.float64)
    t_rel = raw_pc[:, 3].astype(np.float64) * 1e-9
    valid = np.all(np.isfinite(xyz), axis=-1) & np.isfinite(t_rel) & (t_rel >= 0.0) & (t_rel <= 0.15)
    xyz = xyz[valid]
    t_rel = t_rel[valid]
    r2 = np.einsum("ij,ij->i", xyz, xyz)
    keep_r = (r2 > rmin * rmin) & (r2 < rmax * rmax)
    xyz = xyz[keep_r]
    t_rel = t_rel[keep_r]
    b = np.clip((t_rel * 500.0).astype(np.int64), 0, 60)
    pts = np.einsum("nij,nj->ni", R_grid[b], xyz) + t_rel[:, None] * v_L[None, :]

    vidx = np.floor(pts / voxel_size).astype(np.int64)
    keys = _pack_voxel_keys(vidx)
    order = np.argsort(keys)
    keys_s, pts_s = keys[order], pts[order]
    uniq_keys, idx_start, counts = np.unique(keys_s, return_index=True, return_counts=True)
    keep = counts >= 5
    means = np.add.reduceat(pts_s, idx_start, axis=0)[keep] / counts[keep, None]
    gid = np.repeat(np.arange(len(uniq_keys)), counts)
    pts_k = pts_s[keep[gid]]
    kc = counts[keep]
    ks = np.concatenate([[0], np.cumsum(kc)[:-1]])
    gid_k = np.repeat(np.arange(len(kc)), kc)
    diff = pts_k - means[gid_k]
    cov = np.add.reduceat(diff[:, :, None] * diff[:, None, :], ks, axis=0) / kc[:, None, None]
    eigvals, eigvecs = np.linalg.eigh(cov)
    planar = (eigvals[:, 1] > 1e-4) & (eigvals[:, 0] / np.maximum(eigvals[:, 1], 1e-9) < 0.05)
    ns = eigvecs[planar, :, 0]
    ms = means[planar]
    ns[np.einsum("ij,ij->i", ns, ms) > 0.0] *= -1.0
    return uniq_keys[keep][planar], ms, ns


def icp_point_to_plane(
    src_pts: np.ndarray,
    src_nrm: np.ndarray,
    tgt_keys: np.ndarray,
    tgt_pts: np.ndarray,
    tgt_nrm: np.ndarray,
    R_init: np.ndarray,
    t_init: np.ndarray,
    voxel_size: float = ICP_VOXEL_SIZE_M,
    max_iter: int = ICP_MAX_ITERS,
    max_dist: float = ICP_MAX_CORR_DIST_M,
    max_res: float = ICP_MAX_P2PL_RES_M,
    cauchy_c: float = ICP_CAUCHY_SCALE_M,
    min_cos: float = ICP_MIN_NORMAL_COS,
) -> Tuple[np.ndarray, np.ndarray, Dict[str, Any]]:
    """Independent scan-to-scan Gauss-Newton point-to-plane ICP with Cauchy weights."""
    R = R_init.copy()
    t = t_init.copy()
    n_src = len(src_pts)
    n_tgt = len(tgt_keys)
    if n_src < ICP_MIN_INLIERS or n_tgt < ICP_MIN_INLIERS:
        return R, t, {
            "converged": False,
            "fitness": 0.0,
            "n_inliers": 0,
            "n_src": int(n_src),
            "rms_m": 999.0,
            "h_min_eig": 0.0,
            "h_rot_min_eig": 0.0,
            "iters": 0,
        }

    converged = False
    last_H = np.zeros((6, 6), dtype=np.float64)
    last_inl = 0
    last_rms = 999.0
    iters_done = 0
    max_d2 = max_dist * max_dist

    for it in range(max_iter):
        iters_done = it + 1
        q = src_pts @ R.T + t[None, :]
        qn = src_nrm @ R.T
        vidx = np.floor(q / voxel_size).astype(np.int64)

        best_idx = np.full(n_src, -1, dtype=np.int64)
        best_d2 = np.full(n_src, max_d2, dtype=np.float64)
        for off in _NEIGH_7:
            k = _pack_voxel_keys(vidx + off[None, :])
            pos = np.searchsorted(tgt_keys, k)
            pos_c = np.minimum(pos, n_tgt - 1)
            hit = (pos < n_tgt) & (tgt_keys[pos_c] == k)
            if not np.any(hit):
                continue
            hi = np.nonzero(hit)[0]
            ti = pos_c[hi]
            ok_n = np.einsum("ij,ij->i", qn[hi], tgt_nrm[ti]) > min_cos
            if not np.any(ok_n):
                continue
            hi = hi[ok_n]
            ti = ti[ok_n]
            d = q[hi] - tgt_pts[ti]
            d2 = np.einsum("ij,ij->i", d, d)
            better = d2 < best_d2[hi]
            upd = hi[better]
            best_d2[upd] = d2[better]
            best_idx[upd] = ti[better]

        valid = best_idx >= 0
        if int(np.sum(valid)) < ICP_MIN_INLIERS:
            break
        q_v = q[valid]
        m_v = tgt_pts[best_idx[valid]]
        n_v = tgt_nrm[best_idx[valid]]

        r = np.einsum("ij,ij->i", n_v, q_v - m_v)
        in_p = np.abs(r) < max_res
        if int(np.sum(in_p)) < ICP_MIN_INLIERS:
            break
        q_v, m_v, n_v, r = q_v[in_p], m_v[in_p], n_v[in_p], r[in_p]

        w = 1.0 / (1.0 + (r / cauchy_c) ** 2)
        J = np.empty((len(r), 6), dtype=np.float64)
        J[:, :3] = np.cross(q_v, n_v)
        J[:, 3:] = n_v
        Jw = J * w[:, None]
        H = Jw.T @ J
        g = Jw.T @ r

        try:
            dx = -np.linalg.solve(H + 1e-6 * np.eye(6), g)
        except np.linalg.LinAlgError:
            break

        dR = exp_so3(dx[:3])
        R = dR @ R
        t = dR @ t + dx[3:]
        last_H = H
        last_inl = len(r)
        last_rms = float(np.sqrt(np.mean(r * r)))
        if float(np.linalg.norm(dx[:3])) < 1e-6 and float(np.linalg.norm(dx[3:])) < 1e-5:
            converged = True
            break

    eigs_full = np.linalg.eigvalsh(last_H)
    H_rr, H_rt, H_tt = last_H[:3, :3], last_H[:3, 3:], last_H[3:, 3:]
    try:
        H_rot_schur = H_rr - H_rt @ np.linalg.solve(H_tt + 1e-9 * np.eye(3), H_rt.T)
        h_rot_min_eig = float(np.linalg.eigvalsh(H_rot_schur)[0])
    except np.linalg.LinAlgError:
        h_rot_min_eig = 0.0

    return R, t, {
        "converged": bool(converged),
        "fitness": float(last_inl / max(n_src, 1)),
        "n_inliers": int(last_inl),
        "n_src": int(n_src),
        "rms_m": float(last_rms),
        "h_min_eig": float(eigs_full[0]),
        "h_rot_min_eig": float(h_rot_min_eig),
        "iters": int(iters_done),
    }


def _summarize_kabsch_block(
    a_L: np.ndarray,
    a_G: np.ndarray,
    centered: bool = True,
    n_boot: int = BOOTSTRAP_N,
    seed: int = BOOTSTRAP_SEED,
) -> Dict[str, Any]:
    """Solve Kabsch, half-split consistency, and 200x bootstrap std."""
    n = len(a_L)
    if n < 6:
        raise RuntimeError(f"Too few windows ({n}) for Kabsch calibration")

    if centered:
        dR, b = solve_kabsch_centered(a_L, a_G)
        res_v_deg = np.degrees(a_L - (a_G @ dR.T + b[None, :]))
    else:
        dR = solve_kabsch_uncentered(a_L, a_G)
        b = np.zeros(3, dtype=np.float64)
        res_v_deg = np.degrees(a_L - a_G @ dR.T)

    res_n_deg = np.linalg.norm(res_v_deg, axis=1)

    mid = n // 2
    if centered:
        dR_h1, _ = solve_kabsch_centered(a_L[:mid], a_G[:mid])
        dR_h2, _ = solve_kabsch_centered(a_L[mid:], a_G[mid:])
    else:
        dR_h1 = solve_kabsch_uncentered(a_L[:mid], a_G[:mid])
        dR_h2 = solve_kabsch_uncentered(a_L[mid:], a_G[mid:])
    rel_h_rv_deg = np.degrees(log_so3(dR_h1.T @ dR_h2))
    half_diff_deg = float(np.linalg.norm(rel_h_rv_deg))

    rng = np.random.default_rng(seed)
    boot_rpys = np.empty((n_boot, 3), dtype=np.float64)
    for bi in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if centered:
            Rb, _ = solve_kabsch_centered(a_L[idx], a_G[idx])
        else:
            Rb = solve_kabsch_uncentered(a_L[idx], a_G[idx])
        boot_rpys[bi] = rot_to_rpy_deg(Rb)
    boot_std = np.std(boot_rpys, axis=0)
    boot_mean = np.mean(boot_rpys, axis=0)

    return {
        "n_windows": int(n),
        "kabsch_mode": "centered" if centered else "uncentered",
        "dR": [[float(v) for v in row] for row in dR],
        "quat_xyzw": [float(v) for v in rot_to_quat_xyzw(dR)],
        "euler_zyx_deg": [round(float(v), 6) for v in rot_to_rpy_deg(dR)],
        "rotvec_deg": [round(float(v), 6) for v in np.degrees(log_so3(dR))],
        "est_bias_deg_s": [round(float(v), 6) for v in np.degrees(b) / WINDOW_SEC],
        "bootstrap": {
            "n_resamples": int(n_boot),
            "seed": int(seed),
            "rpy_mean_deg": [round(float(v), 6) for v in boot_mean],
            "rpy_std_deg": [round(float(v), 6) for v in boot_std],
        },
        "half_split": {
            "n_half1": int(mid),
            "n_half2": int(n - mid),
            "half1_rpy_deg": [round(float(v), 6) for v in rot_to_rpy_deg(dR_h1)],
            "half2_rpy_deg": [round(float(v), 6) for v in rot_to_rpy_deg(dR_h2)],
            "half1_vs_half2_rotvec_deg": [round(float(v), 6) for v in rel_h_rv_deg],
            "half_diff_deg": round(half_diff_deg, 6),
        },
        "residual_vec_deg": {
            "mean": round(float(np.mean(res_n_deg)), 6),
            "median": round(float(np.median(res_n_deg)), 6),
            "rms": round(float(np.sqrt(np.mean(res_n_deg ** 2))), 6),
            "p95": round(float(np.percentile(res_n_deg, 95)), 6),
            "per_axis_mean": [round(float(v), 6) for v in np.mean(res_v_deg, axis=0)],
            "per_axis_std": [round(float(v), 6) for v in np.std(res_v_deg, axis=0)],
        },
    }


def _collect_turn_windows_v3(
    ts_gt: np.ndarray,
    R_gt: np.ndarray,
    ref_t: Optional[np.ndarray],
    ref_gyr: Optional[np.ndarray],
    excluded_intervals: List[Tuple[float, float]],
) -> Tuple[List[Dict[str, Any]], int, int]:
    """Collect 1 s candidate turn windows (> 2 deg) and compute GT quality error."""
    cands: List[Dict[str, Any]] = []
    n_total_windows = 0
    n_excluded_step = 0
    min_turn_rad = np.radians(MIN_TURN_DEG)
    n_gt = len(ts_gt)
    has_ref = (ref_t is not None) and (ref_gyr is not None)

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

        dR_pose = R_gt[j].T @ R_gt[best_k]
        a_G = log_so3(dR_pose)
        if float(np.linalg.norm(a_G)) <= min_turn_rad:
            continue

        gt_err_deg = 0.0
        if has_ref:
            dR_ref = integrate_gyro_window(ref_t, ref_gyr, t0, t1)
            if dR_ref is not None:
                gt_err_deg = float(np.degrees(np.linalg.norm(log_so3(dR_ref.T @ dR_pose))))

        cands.append(
            {
                "j": int(j),
                "k": int(best_k),
                "t0": t0,
                "t1": t1,
                "dR_pose": dR_pose,
                "a_G": a_G,
                "gt_quality_err_deg": gt_err_deg,
                "pass_gt_quality": bool(gt_err_deg <= GT_QUALITY_MAX_DIFF_DEG),
            }
        )
    return cands, n_total_windows, n_excluded_step


def calibrate_sequence_v3(
    seq_dir: pathlib.Path,
    seq_name: Optional[str] = None,
    gt_fallback_dir: pathlib.Path = DEFAULT_GT_FALLBACK_DIR,
    extra_step_frames: Optional[List[int]] = None,
) -> Dict[str, Any]:
    """Operator v3: LiDAR scan-to-scan p2pl ICP hand-eye (Ouster <- pose) + GT quality filter."""
    import sys

    common_dir = str(pathlib.Path(__file__).resolve().parents[1] / "common")
    if common_dir not in sys.path:
        sys.path.insert(0, common_dir)
    from scan_io import is_boreas_view, load_scan

    seq_dir = pathlib.Path(seq_dir)
    seq = seq_name if seq_name is not None else seq_dir.name
    raw = load_raw_sequence(seq_dir, gt_fallback_dir=gt_fallback_dir)
    ts_ns = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
    ts_gt = raw["ts_gt"]
    R_gt = raw["R_gt"]
    p_gt = raw["p_gt"]
    imu_t = raw["imu_t"]
    imu_gyr = raw["imu_gyr"]
    imu_acc = raw["imu_acc"]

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

    # Step 1: Collect candidate turn windows (> 2 deg) and check GT quality (refsys gyro vs pose <= 0.1 deg)
    cands, n_total_windows, n_excluded_step = _collect_turn_windows_v3(
        ts_gt, R_gt, raw["ref_t"], raw["ref_gyr"], excluded_intervals
    )
    n_gt_quality_rejected = int(sum(1 for c in cands if not c["pass_gt_quality"]))

    # Step 2: Auxiliary m300 <- pose gyro hand-eye (before & after GT quality filter)
    m300_aL_all, m300_aG_all = [], []
    m300_aL_filt, m300_aG_filt = [], []
    for c in cands:
        dR_m = integrate_gyro_window(imu_t, imu_gyr, c["t0"], c["t1"])
        if dR_m is None:
            continue
        a_m = log_so3(dR_m)
        m300_aL_all.append(a_m)
        m300_aG_all.append(c["a_G"])
        if c["pass_gt_quality"]:
            m300_aL_filt.append(a_m)
            m300_aG_filt.append(c["a_G"])

    m300_before = _summarize_kabsch_block(
        np.asarray(m300_aL_all, dtype=np.float64),
        np.asarray(m300_aG_all, dtype=np.float64),
        centered=True,
    )
    m300_after = _summarize_kabsch_block(
        np.asarray(m300_aL_filt, dtype=np.float64),
        np.asarray(m300_aG_filt, dtype=np.float64),
        centered=True,
    )
    R_MG = np.asarray(m300_after["dR"], dtype=np.float64)

    # Static specific-force verification using m300 <- pose (after GT quality filter)
    static_ver = compute_method_b(
        ts_gt, p_gt, raw["R_gt_lvl"], imu_t, imu_acc, R_MG, excluded_intervals
    )

    # Step 3: Deskew unique LiDAR scans and extract surfels
    is_org = not is_boreas_view(seq_dir)
    uniq_frames = sorted(set([c["j"] for c in cands] + [c["k"] for c in cands]))
    surfels: Dict[int, Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    n_gt = len(ts_gt)
    for f in uniq_frames:
        fn = min(f + 1, n_gt - 1)
        fp = max(f - 1, 0)
        v_G = R_gt[f].T @ ((p_gt[fn] - p_gt[fp]) / max(float(ts_gt[fn] - ts_gt[fp]), 1e-3))
        v_L = R_MG @ v_G
        raw_pc = load_scan(seq_dir, int(ts_ns[f]))
        surfels[f] = deskew_and_extract_surfels(raw_pc, float(ts_gt[f]), imu_t, imu_gyr, v_L, is_organized_128=is_org)

    # Step 4: Independent scan-to-scan point-to-plane ICP on every turn window
    icp_aL_all, icp_aG_all = [], []
    icp_aL_filt, icp_aG_filt = [], []
    rej_not_conv = 0
    rej_low_fit = 0
    rej_low_heig = 0
    rej_low_hroteig = 0
    fitness_list, rms_list, hmin_list, hrmin_list = [], [], [], []

    for c in cands:
        j, k = c["j"], c["k"]
        tk, tm, tn = surfels[j]
        _, sm, sn = surfels[k]
        dR_G = c["dR_pose"]
        dt_G = R_gt[j].T @ (p_gt[k] - p_gt[j])
        R_init = R_MG @ dR_G @ R_MG.T
        t_init = R_MG @ dt_G

        R_icp, _, st = icp_point_to_plane(sm, sn, tk, tm, tn, R_init, t_init)
        fitness_list.append(st["fitness"])
        rms_list.append(st["rms_m"])
        hmin_list.append(st["h_min_eig"])
        hrmin_list.append(st["h_rot_min_eig"])

        ok_conv = st["converged"]
        ok_fit = st["fitness"] >= ICP_MIN_FITNESS
        ok_h = st["h_min_eig"] >= ICP_MIN_HESSIAN_EIG
        ok_hr = st["h_rot_min_eig"] >= ICP_MIN_ROT_HESSIAN_EIG
        if not ok_conv:
            rej_not_conv += 1
        elif not ok_fit:
            rej_low_fit += 1
        elif not ok_h:
            rej_low_heig += 1
        elif not ok_hr:
            rej_low_hroteig += 1
        else:
            a_icp = log_so3(R_icp)
            icp_aL_all.append(a_icp)
            icp_aG_all.append(c["a_G"])
            if c["pass_gt_quality"]:
                icp_aL_filt.append(a_icp)
                icp_aG_filt.append(c["a_G"])

    n_icp_valid_before_gt = len(icp_aL_all)
    n_icp_rejected_degen = len(cands) - n_icp_valid_before_gt
    n_icp_valid_after_gt = len(icp_aL_filt)

    ouster_before = _summarize_kabsch_block(
        np.asarray(icp_aL_all, dtype=np.float64),
        np.asarray(icp_aG_all, dtype=np.float64),
        centered=True,
    )
    ouster_after = _summarize_kabsch_block(
        np.asarray(icp_aL_filt, dtype=np.float64),
        np.asarray(icp_aG_filt, dtype=np.float64),
        centered=True,
    )
    ouster_after_uncentered = _summarize_kabsch_block(
        np.asarray(icp_aL_filt, dtype=np.float64),
        np.asarray(icp_aG_filt, dtype=np.float64),
        centered=False,
    )

    R_OG = np.asarray(ouster_after["dR"], dtype=np.float64)
    R_OM = R_OG @ R_MG.T

    # Compare vs v1 (LIO Beltway1)
    rel_v1_rv = np.degrees(log_so3(V1_LIO_BELTWAY1_DR.T @ R_OG))
    rpy_og = ouster_after["euler_zyx_deg"]
    rpy_diff_v1 = [round(rpy_og[i] - V1_LIO_BELTWAY1_RPY_DEG[i], 6) for i in range(3)]

    # Qualification gates (locked in Neon-CAL3)
    half_diff_deg = ouster_after["half_split"]["half_diff_deg"]
    boot_yaw_std_deg = ouster_after["bootstrap"]["rpy_std_deg"][2]
    static_res_deg = static_ver["static_residual_deg"]

    gate_turn = n_icp_valid_after_gt >= GATE_MIN_TURN_WINDOWS
    gate_half = half_diff_deg <= GATE_MAX_HALF_DIFF_DEG
    gate_boot_yaw = boot_yaw_std_deg <= GATE_MAX_BOOT_YAW_STD_DEG
    if static_ver["has_static_segment"]:
        gate_static = (static_res_deg is not None) and (static_res_deg <= GATE_MAX_STATIC_RESIDUAL_DEG)
    else:
        gate_static = True

    failed_gates: List[str] = []
    if not gate_turn:
        failed_gates.append(f"n_turn_windows={n_icp_valid_after_gt} < {GATE_MIN_TURN_WINDOWS}")
    if not gate_half:
        failed_gates.append(f"half_diff_deg={half_diff_deg:.4f} > {GATE_MAX_HALF_DIFF_DEG}")
    if not gate_boot_yaw:
        failed_gates.append(f"bootstrap_yaw_std_deg={boot_yaw_std_deg:.4f} > {GATE_MAX_BOOT_YAW_STD_DEG}")
    if not gate_static:
        failed_gates.append(f"static_residual_deg={static_res_deg:.4f} > {GATE_MAX_STATIC_RESIDUAL_DEG}")

    qualified = gate_turn and gate_half and gate_boot_yaw and gate_static

    op_path = pathlib.Path(__file__).resolve()
    op_sha256 = hashlib.sha256(op_path.read_bytes()).hexdigest()

    return {
        "version": "v3_lidar_icp",
        "host": "9950x",
        "sequence": seq,
        "qualified": bool(qualified),
        "failed_gates": failed_gates,
        "primary_frame_pair": "Ouster<-pose",
        "motion_deskew": "2ms piecewise m300 gyro rotation + linear GT velocity rotated by m300<-pose to frame start (t_rel=0)",
        "kabsch_note": "Centered Kabsch separates rigid extrinsic Ouster<-pose from per-window cone-distortion pitch drift bias; uncentered Kabsch also reported for reference.",
        "gates": {
            "min_turn_windows": GATE_MIN_TURN_WINDOWS,
            "max_half_diff_deg": GATE_MAX_HALF_DIFF_DEG,
            "max_bootstrap_yaw_std_deg": GATE_MAX_BOOT_YAW_STD_DEG,
            "max_static_residual_deg": GATE_MAX_STATIC_RESIDUAL_DEG,
            "pass_turn_windows": bool(gate_turn),
            "pass_half_diff": bool(gate_half),
            "pass_bootstrap_yaw_std": bool(gate_boot_yaw),
            "pass_static_residual": bool(gate_static),
            "static_status": static_ver["status"],
        },
        "dR_cal": ouster_after["dR"],
        "quat_xyzw": ouster_after["quat_xyzw"],
        "euler_zyx_deg": ouster_after["euler_zyx_deg"],
        "rotvec_deg": ouster_after["rotvec_deg"],
        "n_total_windows": int(n_total_windows),
        "n_excluded_step_windows": int(n_excluded_step),
        "excluded_step_frames": step_frames,
        "n_turn_windows_candidate": int(len(cands)),
        "gt_quality_filter": {
            "max_ref_gyro_vs_pose_deg": GT_QUALITY_MAX_DIFF_DEG,
            "n_rejected_gt_quality": int(n_gt_quality_rejected),
            "n_passed_gt_quality": int(len(cands) - n_gt_quality_rejected),
        },
        "icp_summary": {
            "thresholds": {
                "voxel_size_m": ICP_VOXEL_SIZE_M,
                "min_fitness": ICP_MIN_FITNESS,
                "min_hessian_eig": ICP_MIN_HESSIAN_EIG,
                "min_rot_hessian_eig": ICP_MIN_ROT_HESSIAN_EIG,
                "cauchy_scale_m": ICP_CAUCHY_SCALE_M,
                "min_normal_cos": ICP_MIN_NORMAL_COS,
            },
            "n_candidate_pairs": int(len(cands)),
            "n_valid_before_gt_filter": int(n_icp_valid_before_gt),
            "n_valid_after_gt_filter": int(n_icp_valid_after_gt),
            "n_rejected_degenerate_total": int(n_icp_rejected_degen),
            "n_rejected_not_converged": int(rej_not_conv),
            "n_rejected_low_fitness": int(rej_low_fit),
            "n_rejected_low_hessian_eig": int(rej_low_heig),
            "n_rejected_low_rot_hessian_eig": int(rej_low_hroteig),
            "fitness_median": round(float(np.median(fitness_list)), 4) if fitness_list else 0.0,
            "rms_m_median": round(float(np.median(rms_list)), 4) if rms_list else 0.0,
            "h_min_eig_median": round(float(np.median(hmin_list)), 2) if hmin_list else 0.0,
            "h_rot_min_eig_median": round(float(np.median(hrmin_list)), 1) if hrmin_list else 0.0,
        },
        "ouster_from_pose": {
            "before_gt_filter": ouster_before,
            "after_gt_filter": ouster_after,
            "after_gt_filter_uncentered_ref": ouster_after_uncentered,
        },
        "m300_from_pose": {
            "before_gt_filter": m300_before,
            "after_gt_filter": m300_after,
        },
        "ouster_from_m300": {
            "dR": [[float(v) for v in row] for row in R_OM],
            "quat_xyzw": [float(v) for v in rot_to_quat_xyzw(R_OM)],
            "euler_zyx_deg": [round(float(v), 6) for v in rot_to_rpy_deg(R_OM)],
            "rotvec_deg": [round(float(v), 6) for v in np.degrees(log_so3(R_OM))],
        },
        "vs_v1_lio_beltway1": {
            "v1_source": "configs/eval/odyssey_gt_cal_v1_beltway1_lio.json",
            "v1_rpy_deg": V1_LIO_BELTWAY1_RPY_DEG,
            "rpy_diff_v3_minus_v1_deg": rpy_diff_v1,
            "rel_rotvec_deg": [round(float(v), 6) for v in rel_v1_rv],
            "rel_angle_deg": round(float(np.linalg.norm(rel_v1_rv)), 6),
        },
        "static_verification_m300": static_ver,
        "operator": "scripts/odyssey/calib_gt_extrinsic.py",
        "operator_sha256": op_sha256,
    }


def calibrate_sequence_final(
    seq_dir: pathlib.Path,
    seq_name: Optional[str] = None,
    gt_fallback_dir: pathlib.Path = DEFAULT_GT_FALLBACK_DIR,
    extra_step_frames: Optional[List[int]] = None,
    rig_path: pathlib.Path = DEFAULT_RIG_PATH,
) -> Dict[str, Any]:
    """Operator final (Plan B): dR_eval(seq) = R_rig(Ouster<-m300) @ R_seq(m300<-pose).

    - R_rig is loaded from frozen rig JSON (calibrated once on dev set via v3 ICP + gyro).
    - R_seq is centered m300-gyro vs GT-pose hand-eye with GT quality filter
      |log(dR_ref^T dR_pose)| <= 0.1 deg.
    - Hard-coded qualification gates apply to R_seq:
        * n_turn_windows >= 100
        * half_diff_deg <= 0.2 deg
        * bootstrap_yaw_std_deg <= 0.1 deg
        * static_residual_deg <= 0.25 deg (exempt as "无静止段、免检" if no >= 5 s static segment)
    """
    seq_dir = pathlib.Path(seq_dir)
    seq = seq_name if seq_name is not None else seq_dir.name
    rig_path = pathlib.Path(rig_path)
    rig_raw = rig_path.read_bytes()
    rig_sha256 = hashlib.sha256(rig_raw).hexdigest()
    rig_cfg = json.loads(rig_raw.decode("utf-8"))
    R_rig = np.asarray(rig_cfg["dR_rig"], dtype=np.float64)
    if R_rig.shape != (3, 3):
        raise ValueError(f"Invalid dR_rig shape {R_rig.shape} in {rig_path}")

    raw = load_raw_sequence(seq_dir, gt_fallback_dir=gt_fallback_dir)
    ts_gt = raw["ts_gt"]
    R_gt = raw["R_gt"]
    imu_t = raw["imu_t"]
    imu_gyr = raw["imu_gyr"]
    imu_acc = raw["imu_acc"]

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

    cands, n_total_windows, n_excluded_step = _collect_turn_windows_v3(
        ts_gt, R_gt, raw["ref_t"], raw["ref_gyr"], excluded_intervals
    )
    n_gt_quality_rejected = int(sum(1 for c in cands if not c["pass_gt_quality"]))

    m300_aL_filt, m300_aG_filt = [], []
    for c in cands:
        if not c["pass_gt_quality"]:
            continue
        dR_m = integrate_gyro_window(imu_t, imu_gyr, c["t0"], c["t1"])
        if dR_m is None:
            continue
        m300_aL_filt.append(log_so3(dR_m))
        m300_aG_filt.append(c["a_G"])

    n_valid = len(m300_aL_filt)
    op_path = pathlib.Path(__file__).resolve()
    op_sha256 = hashlib.sha256(op_path.read_bytes()).hexdigest()

    if n_valid < 6:
        return {
            "version": "final_plan_b",
            "host": "9950x",
            "sequence": seq,
            "qualified": False,
            "failed_gates": [f"n_turn_windows={n_valid} < {GATE_MIN_TURN_WINDOWS}"],
            "gates": {
                "min_turn_windows": GATE_MIN_TURN_WINDOWS,
                "max_half_diff_deg": GATE_MAX_HALF_DIFF_DEG,
                "max_bootstrap_yaw_std_deg": GATE_MAX_BOOT_YAW_STD_DEG,
                "max_static_residual_deg": GATE_MAX_STATIC_RESIDUAL_DEG,
                "pass_turn_windows": False,
                "pass_half_diff": False,
                "pass_bootstrap_yaw_std": False,
                "pass_static_residual": False,
                "static_status": "not_evaluated",
            },
            "n_turn_windows": int(n_valid),
            "n_total_windows": int(n_total_windows),
            "n_excluded_step_windows": int(n_excluded_step),
            "excluded_step_frames": step_frames,
            "gt_quality_filter": {
                "ref_imu_available": bool((raw["ref_t"] is not None) and (raw["ref_gyr"] is not None)),
                "max_ref_gyro_vs_pose_deg": GT_QUALITY_MAX_DIFF_DEG,
                "n_turn_windows_candidate": int(len(cands)),
                "n_rejected_gt_quality": int(n_gt_quality_rejected),
                "n_passed_gt_quality": int(len(cands) - n_gt_quality_rejected),
            },
            "r_rig_ouster_from_m300": {
                "rig_path": str(rig_path),
                "rig_sha256": rig_sha256,
                "euler_zyx_deg": [round(float(v), 6) for v in rot_to_rpy_deg(R_rig)],
                "rotvec_deg": [round(float(v), 6) for v in np.degrees(log_so3(R_rig))],
            },
            "operator": "scripts/odyssey/calib_gt_extrinsic.py",
            "operator_sha256": op_sha256,
            "rig_sha256": rig_sha256,
        }

    r_seq_block = _summarize_kabsch_block(
        np.asarray(m300_aL_filt, dtype=np.float64),
        np.asarray(m300_aG_filt, dtype=np.float64),
        centered=True,
    )
    R_seq = np.asarray(r_seq_block["dR"], dtype=np.float64)
    dR_cal = R_rig @ R_seq

    static_ver = compute_method_b(
        ts_gt, raw["p_gt"], raw["R_gt_lvl"], imu_t, imu_acc, R_seq, excluded_intervals
    )
    if not static_ver["has_static_segment"]:
        static_ver["status"] = "无静止段、免检"

    half_diff_deg = float(r_seq_block["half_split"]["half_diff_deg"])
    boot_yaw_std_deg = float(r_seq_block["bootstrap"]["rpy_std_deg"][2])
    static_res_deg = static_ver["static_residual_deg"]

    gate_turn = n_valid >= GATE_MIN_TURN_WINDOWS
    gate_half = half_diff_deg <= GATE_MAX_HALF_DIFF_DEG
    gate_boot_yaw = boot_yaw_std_deg <= GATE_MAX_BOOT_YAW_STD_DEG
    if static_ver["has_static_segment"]:
        gate_static = (static_res_deg is not None) and (static_res_deg <= GATE_MAX_STATIC_RESIDUAL_DEG)
    else:
        gate_static = True

    failed_gates: List[str] = []
    if not gate_turn:
        failed_gates.append(f"n_turn_windows={n_valid} < {GATE_MIN_TURN_WINDOWS}")
    if not gate_half:
        failed_gates.append(f"half_diff_deg={half_diff_deg:.4f} > {GATE_MAX_HALF_DIFF_DEG}")
    if not gate_boot_yaw:
        failed_gates.append(f"bootstrap_yaw_std_deg={boot_yaw_std_deg:.4f} > {GATE_MAX_BOOT_YAW_STD_DEG}")
    if not gate_static:
        failed_gates.append(f"static_residual_deg={static_res_deg:.4f} > {GATE_MAX_STATIC_RESIDUAL_DEG}")

    qualified = gate_turn and gate_half and gate_boot_yaw and gate_static

    return {
        "version": "final_plan_b",
        "host": "9950x",
        "sequence": seq,
        "qualified": bool(qualified),
        "failed_gates": failed_gates,
        "gates": {
            "min_turn_windows": GATE_MIN_TURN_WINDOWS,
            "max_half_diff_deg": GATE_MAX_HALF_DIFF_DEG,
            "max_bootstrap_yaw_std_deg": GATE_MAX_BOOT_YAW_STD_DEG,
            "max_static_residual_deg": GATE_MAX_STATIC_RESIDUAL_DEG,
            "n_turn_windows": int(n_valid),
            "half_diff_deg": round(half_diff_deg, 6),
            "bootstrap_yaw_std_deg": round(boot_yaw_std_deg, 6),
            "static_residual_deg": static_res_deg,
            "pass_turn_windows": bool(gate_turn),
            "pass_half_diff": bool(gate_half),
            "pass_bootstrap_yaw_std": bool(gate_boot_yaw),
            "pass_static_residual": bool(gate_static),
            "static_status": static_ver["status"],
        },
        "dR_cal": [[float(v) for v in row] for row in dR_cal],
        "quat_xyzw": [float(v) for v in rot_to_quat_xyzw(dR_cal)],
        "euler_zyx_deg": [round(float(v), 6) for v in rot_to_rpy_deg(dR_cal)],
        "rotvec_deg": [round(float(v), 6) for v in np.degrees(log_so3(dR_cal))],
        "r_seq_m300_from_pose": r_seq_block,
        "r_rig_ouster_from_m300": {
            "rig_path": "configs/eval/odyssey_rig_ouster_m300.json",
            "rig_sha256": rig_sha256,
            "dR_rig": [[float(v) for v in row] for row in R_rig],
            "euler_zyx_deg": [round(float(v), 6) for v in rot_to_rpy_deg(R_rig)],
            "rotvec_deg": [round(float(v), 6) for v in np.degrees(log_so3(R_rig))],
        },
        "n_turn_windows": int(n_valid),
        "n_total_windows": int(n_total_windows),
        "n_excluded_step_windows": int(n_excluded_step),
        "excluded_step_frames": step_frames,
        "gt_quality_filter": {
            "ref_imu_available": bool((raw["ref_t"] is not None) and (raw["ref_gyr"] is not None)),
            "max_ref_gyro_vs_pose_deg": GT_QUALITY_MAX_DIFF_DEG,
            "n_turn_windows_candidate": int(len(cands)),
            "n_rejected_gt_quality": int(n_gt_quality_rejected),
            "n_passed_gt_quality": int(len(cands) - n_gt_quality_rejected),
        },
        "static_verification_m300": static_ver,
        "operator": "scripts/odyssey/calib_gt_extrinsic.py",
        "operator_sha256": op_sha256,
        "rig_sha256": rig_sha256,
    }


def main() -> None:
    ap = argparse.ArgumentParser(
        description="LIO-independent per-sequence GT extrinsic calibration (v^L = dR @ v^G)."
    )
    ap.add_argument("--seq-dir", type=pathlib.Path, required=True, help="Raw sequence directory")
    ap.add_argument("--seq-name", type=str, default=None, help="Override sequence name (default: dir basename)")
    ap.add_argument("--gt-fallback-dir", type=pathlib.Path, default=DEFAULT_GT_FALLBACK_DIR)
    ap.add_argument("--extra-step-frames", type=int, nargs="*", default=None)
    ap.add_argument("--version", choices=["v2", "v3", "final"], default="final", help="Calibration operator version")
    ap.add_argument("--rig-path", type=pathlib.Path, default=DEFAULT_RIG_PATH, help="Frozen rig JSON path (for --version final)")
    ap.add_argument("--out", type=pathlib.Path, default=None, help="Optional output JSON path")
    args = ap.parse_args()

    if args.version == "final":
        res = calibrate_sequence_final(
            args.seq_dir,
            seq_name=args.seq_name,
            gt_fallback_dir=args.gt_fallback_dir,
            extra_step_frames=args.extra_step_frames,
            rig_path=args.rig_path,
        )
    elif args.version == "v3":
        res = calibrate_sequence_v3(
            args.seq_dir,
            seq_name=args.seq_name,
            gt_fallback_dir=args.gt_fallback_dir,
            extra_step_frames=args.extra_step_frames,
        )
    else:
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
