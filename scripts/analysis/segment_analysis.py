#!/usr/bin/env python3
"""Offline segment-level RPE, motion-feature, correlation, and origin-APE analysis tool.

Designed for diagnosing VAG vs baseline LIO error mechanisms (e.g., frequency-domain
dilemma: motion acceleration leaking into attitude) on Odyssey sequences.

Compatibility:
  - Python 3.8+, numpy >= 1.17, matplotlib >= 3.1 (no scipy required).
  - Reuses GT loading & state utilities from scripts/odyssey/eval_odyssey.py.
  - Matches official_metrics_ref.py load(), dist(), ape(), and rpe() definitions exactly.
  - Supports both explicit run paths (--baseline / --run) and Step 1 directory trees
    (--step1-root outputs/step1 --baseline-config <cfg> --configs <cfg1> ...).
"""

import argparse
import csv
import json
import math
import os
import pathlib
import sys
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

# Ensure scripts/odyssey is importable for reusing GT & state loaders
SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent
ODYSSEY_SCRIPTS_DIR = REPO_ROOT / "scripts" / "odyssey"
if str(ODYSSEY_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(ODYSSEY_SCRIPTS_DIR))

from eval_odyssey import (  # noqa: E402
    DEFAULT_GT_FALLBACK_DIR,
    align_vec_to_z,
    load_gt_cal,
    load_gt_leveled,
    load_states_csv_safe,
    quat_xyzw_to_R,
    rot_to_rpy_deg,
)

DEFAULT_DATASET_ROOT = pathlib.Path(
    os.environ.get("ODYSSEY_DATASET_ROOT", "/mnt/sata/datasets/odyssey")
)
DEFAULT_OUT_DIR = REPO_ROOT / "outputs" / "analysis"

MOTION_FEATURES = [
    "speed_mean_mps",
    "speed_max_mps",
    "a_lon_rms_mps2",
    "a_lon_peak_mps2",
    "a_lon_pos_peak_mps2",
    "a_lon_neg_peak_mps2",
    "a_lon_mean_mps2",
    "a_lat_rms_mps2",
    "a_lat_peak_mps2",
    "a_horiz_rms_mps2",
    "yaw_rate_rms_dps",
    "yaw_rate_peak_dps",
    "yaw_change_abs_deg",
    "vz_rms_mps",
    "grade_abs_mean_pct",
    "grade_net_pct",
]

PRIMARY_QUANTILE_FEATURES = [
    "speed_mean_mps",
    "a_lon_rms_mps2",
    "a_lon_pos_peak_mps2",
    "a_lon_neg_peak_mps2",
    "a_lat_rms_mps2",
    "a_horiz_rms_mps2",
    "yaw_rate_rms_dps",
    "grade_abs_mean_pct",
]


# ---------------------------------------------------------------------------
# Pure-Python/NumPy math helpers (Spearman + Student-t p-value, SavGol, SO(3))
# ---------------------------------------------------------------------------

def _betacf(a: float, b: float, x: float) -> float:
    """Lentz continued fraction for incomplete beta function."""
    max_iter = 200
    eps = 3.0e-12
    fpmin = 1.0e-30
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _betai(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _rankdata(arr: np.ndarray) -> np.ndarray:
    """Assign average ranks to data (ties receive average rank), 1-based."""
    arr = np.asarray(arr, dtype=np.float64)
    n = len(arr)
    order = np.argsort(arr, kind="mergesort")
    sorted_arr = arr[order]
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and sorted_arr[j + 1] == sorted_arr[i]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        ranks[order[i:j + 1]] = avg_rank
        i = j + 1
    return ranks


def spearman_corr(x: np.ndarray, y: np.ndarray) -> Dict[str, Any]:
    """Compute Spearman rank correlation rho and two-sided Student-t p-value."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]
    n = int(len(x))
    if n < 3:
        return {"n": n, "rho": None, "p_value": None}
    rx = _rankdata(x)
    ry = _rankdata(y)
    dx = rx - rx.mean()
    dy = ry - ry.mean()
    denom = float(np.sqrt(np.sum(dx * dx) * np.sum(dy * dy)))
    if denom <= 1e-15:
        return {"n": n, "rho": None, "p_value": None}
    rho = float(np.clip(np.sum(dx * dy) / denom, -1.0, 1.0))
    if abs(rho) >= 1.0 - 1e-12:
        p_val = 0.0
    else:
        df = n - 2
        t_stat = rho * math.sqrt(df / (1.0 - rho * rho))
        x_beta = df / (df + t_stat * t_stat)
        p_val = float(max(0.0, min(1.0, _betai(0.5 * df, 0.5, x_beta))))
    return {"n": n, "rho": round(rho, 4), "p_value": round(p_val, 5)}


def savgol_deriv(y: np.ndarray, dt: float, win: int = 9, order: int = 2, deriv: int = 1) -> np.ndarray:
    """Pure-NumPy Savitzky-Golay derivative filter along axis 0 (robust to 10 Hz pose jitter)."""
    if len(y) < win:
        if deriv == 1:
            return np.gradient(y, dt, axis=0)
        return np.gradient(np.gradient(y, dt, axis=0), dt, axis=0)
    half = win // 2
    x = np.arange(-half, half + 1, dtype=np.float64)
    A = np.vander(x, order + 1, increasing=True)
    pinv = np.linalg.pinv(A)
    scale = math.factorial(deriv) / (dt ** deriv)
    kernel = pinv[deriv] * scale
    if y.ndim == 1:
        yp = np.pad(y, (half, half), mode="edge")
        out = np.zeros_like(y, dtype=np.float64)
        for j in range(win):
            out += kernel[j] * yp[j:j + len(y)]
        return out
    yp = np.pad(y, ((half, half), (0, 0)), mode="edge")
    out = np.zeros_like(y, dtype=np.float64)
    for j in range(win):
        out += kernel[j] * yp[j:j + len(y)]
    return out


def wrap_deg(angle_deg: Any) -> Any:
    """Wrap angles in degrees to [-180, 180)."""
    return (angle_deg + 180.0) % 360.0 - 180.0


def rot_angle_deg(R: np.ndarray) -> np.ndarray:
    """3D rotation angle in degrees from rotation matrix/matrices (..., 3, 3)."""
    tr = R[..., 0, 0] + R[..., 1, 1] + R[..., 2, 2]
    return np.degrees(np.arccos(np.clip((tr - 1.0) * 0.5, -1.0, 1.0)))


def make_se3(R: np.ndarray, p: np.ndarray) -> np.ndarray:
    """Build (N, 4, 4) SE(3) matrices from (N, 3, 3) R and (N, 3) p."""
    n = len(p)
    T = np.zeros((n, 4, 4), dtype=np.float64)
    T[:, :3, :3] = R
    T[:, :3, 3] = p
    T[:, 3, 3] = 1.0
    return T


# ---------------------------------------------------------------------------
# GT Loading & Kinematics
# ---------------------------------------------------------------------------

def load_gt_full(seq_dir: pathlib.Path, gt_fallback_dir: pathlib.Path) -> Dict[str, Any]:
    """Load full 10 Hz GT poses (reusing eval_odyssey.load_gt_leveled) and compute kinematics."""
    ts, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, g_world_gt = load_gt_leveled(
        seq_dir, gt_fallback_dir=gt_fallback_dir
    )
    n = min(len(ts), len(p_gt))
    ts = ts[:n]
    p_gt = p_gt[:n]
    R_gt = R_gt[:n]
    p_gt_lvl = p_gt_lvl[:n]
    R_gt_lvl = R_gt_lvl[:n]

    dt_arr = np.diff(ts)
    dt_med = float(np.median(dt_arr))
    dist_full = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p_gt, axis=0), axis=1))]

    # Smooth Savitzky-Golay velocity & acceleration in leveled world frame
    # Verified against refsys navigation-grade RLG IMU (r=0.92..0.99 on Beltway1 & ParkingGarage1)
    v_w_lvl = savgol_deriv(p_gt_lvl, dt_med, win=9, order=2, deriv=1)
    a_w_lvl = savgol_deriv(p_gt_lvl, dt_med, win=9, order=2, deriv=2)
    v_b = np.einsum("nji,nj->ni", R_gt_lvl, v_w_lvl)
    a_b = np.einsum("nji,nj->ni", R_gt_lvl, a_w_lvl)
    speed = np.linalg.norm(v_w_lvl, axis=1)
    v_horiz = np.hypot(v_w_lvl[:, 0], v_w_lvl[:, 1])
    vz = v_w_lvl[:, 2]

    # Body angular velocity from consecutive GT rotations R[k]^T R[k+1]
    dR = np.einsum("nji,njk->nik", R_gt[:-1], R_gt[1:])
    skew = 0.5 * (dR - np.swapaxes(dR, 1, 2))
    ang = np.arccos(np.clip((np.trace(dR, axis1=1, axis2=2) - 1.0) * 0.5, -1.0, 1.0))
    safe_ang = np.where(ang > 1e-6, ang, 1.0)
    sinc_inv = np.where(ang > 1e-6, ang / np.sin(safe_ang), 1.0)
    w_mid = np.stack([skew[:, 2, 1], skew[:, 0, 2], skew[:, 1, 0]], axis=-1) * sinc_inv[:, None] / dt_arr[:, None]
    w_b = np.zeros((n, 3), dtype=np.float64)
    w_b[:-1] = w_mid
    w_b[-1] = w_mid[-1]

    # Instantaneous road grade (%) where vehicle is moving horizontally (> 0.5 m/s)
    grade_inst_pct = np.where(v_horiz > 0.5, (vz / np.maximum(v_horiz, 0.5)) * 100.0, 0.0)
    rpy_gt_lvl = rot_to_rpy_deg(R_gt_lvl)

    return {
        "seq": seq_dir.name,
        "n": n,
        "ts": ts,
        "t_rel": ts - ts[0],
        "p_gt": p_gt,
        "R_gt": R_gt,
        "p_gt_lvl": p_gt_lvl,
        "R_gt_lvl": R_gt_lvl,
        "R_level_gt": R_level_gt,
        "g_world_gt": g_world_gt,
        "dist_full": dist_full,
        "dt_med": dt_med,
        "v_w_lvl": v_w_lvl,
        "a_w_lvl": a_w_lvl,
        "v_b": v_b,
        "a_b": a_b,
        "speed": speed,
        "v_horiz": v_horiz,
        "vz": vz,
        "w_b": w_b,
        "yaw_rate_dps": np.degrees(w_b[:, 2]),
        "grade_inst_pct": grade_inst_pct,
        "rpy_gt_lvl": rpy_gt_lvl,
    }


def compute_segment_motion_features(gt: Dict[str, Any], k0: int, k1: int) -> Dict[str, float]:
    """Compute motion features over GT frame slice [k0, k1] inclusive."""
    sl = slice(k0, k1 + 1)
    speed = gt["speed"][sl]
    a_lon = gt["a_b"][sl, 0]
    a_lat = gt["a_b"][sl, 1]
    a_horiz = np.hypot(a_lon, a_lat)
    yaw_dps = gt["yaw_rate_dps"][sl]
    vz = gt["vz"][sl]
    v_horiz = gt["v_horiz"][sl]
    grade_inst = gt["grade_inst_pct"][sl]

    # Integrated absolute yaw turn over segment
    if k1 > k0:
        dt_seg = np.diff(gt["ts"][k0:k1 + 1])
        yaw_change_abs = float(np.sum(np.abs(gt["yaw_rate_dps"][k0:k1]) * dt_seg))
    else:
        yaw_change_abs = 0.0

    ds_seg = float(gt["dist_full"][k1] - gt["dist_full"][k0])
    dz_seg = float(gt["p_gt_lvl"][k1, 2] - gt["p_gt_lvl"][k0, 2])
    grade_net_pct = (dz_seg / ds_seg * 100.0) if ds_seg > 1e-6 else 0.0
    moving = v_horiz > 0.5
    grade_abs_mean_pct = float(np.mean(np.abs(grade_inst[moving]))) if np.any(moving) else 0.0

    return {
        "speed_mean_mps": float(np.mean(speed)),
        "speed_max_mps": float(np.max(speed)),
        "a_lon_rms_mps2": float(np.sqrt(np.mean(a_lon ** 2))),
        "a_lon_peak_mps2": float(np.max(np.abs(a_lon))),
        "a_lon_pos_peak_mps2": float(max(0.0, float(np.max(a_lon)))),
        "a_lon_neg_peak_mps2": float(max(0.0, float(np.max(-a_lon)))),
        "a_lon_mean_mps2": float(np.mean(a_lon)),
        "a_lat_rms_mps2": float(np.sqrt(np.mean(a_lat ** 2))),
        "a_lat_peak_mps2": float(np.max(np.abs(a_lat))),
        "a_horiz_rms_mps2": float(np.sqrt(np.mean(a_horiz ** 2))),
        "yaw_rate_rms_dps": float(np.sqrt(np.mean(yaw_dps ** 2))),
        "yaw_rate_peak_dps": float(np.max(np.abs(yaw_dps))),
        "yaw_change_abs_deg": yaw_change_abs,
        "vz_rms_mps": float(np.sqrt(np.mean(vz ** 2))),
        "grade_abs_mean_pct": grade_abs_mean_pct,
        "grade_net_pct": float(grade_net_pct),
    }


# ---------------------------------------------------------------------------
# Run Loading & Exact official_metrics_ref Alignment
# ---------------------------------------------------------------------------

def _is_non_odyssey(seq: str, seq_dir: pathlib.Path) -> bool:
    """Return True for Boreas or other non-Odyssey datasets that must not use Odyssey dR_cal."""
    if "boreas" in seq.lower() or "boreas" in str(seq_dir).lower():
        return True
    if (seq_dir / "refsys" / "gravity_up.txt").exists():
        return True
    return False


def _find_tum_file(run_dir: pathlib.Path) -> pathlib.Path:
    tum = run_dir / "trajectory.tum"
    if tum.exists():
        return tum
    tum_alt = run_dir / "trajectory_path.tum"
    if tum_alt.exists():
        return tum_alt
    raise FileNotFoundError(f"No trajectory.tum (or trajectory_path.tum) in {run_dir}")


def _extract_states_info(
    run_dir: pathlib.Path,
    gt: Dict[str, Any],
    est_ts: np.ndarray,
    dR_cal: Optional[np.ndarray] = None,
) -> Optional[Dict[str, Any]]:
    """Optionally load states.csv to extract gravity vector, b_a, and g_init error vs GT."""
    st_path = run_dir / "states.csv"
    if not st_path.exists():
        return None
    st = load_states_csv_safe(st_path)
    if st is None or len(st) == 0:
        return None

    # Find updated gravity column (matching eval_odyssey.py)
    g_cols = []
    for c in range(0, st.shape[1] - 2):
        blk = st[:min(20, len(st)), c:c + 3]
        norms = np.linalg.norm(blk, axis=1)
        if np.all((norms > 9.0) & (norms < 10.6)) and np.all(np.abs(blk[:, 2]) > 8.5):
            g_cols.append(c)
    if not g_cols:
        return None
    g_col = g_cols[-1]
    g_traj = st[:, g_col:g_col + 3]
    ba_traj = st[:, g_col - 3:g_col]
    st_t = st[:, 0]

    g0 = g_traj[0]
    up_init = -g0 if g0[2] < 0 else g0
    R_level_est = align_vec_to_z(up_init)

    # Compare estimator initial gravity up direction against true gravity at t0 (in GT frame where R_gt[0]=I).
    # up_init is in LIO initial frame L0; map to GT frame G0 via v^G = dR_cal.T @ v^L when calibrated.
    up_init_cmp = (dR_cal.T @ up_init) if dR_cal is not None else up_init
    g_true_up = gt["g_world_gt"]
    cos_init_err = float(np.clip(
        np.dot(up_init_cmp, g_true_up) / (np.linalg.norm(up_init_cmp) * np.linalg.norm(g_true_up)),
        -1.0, 1.0,
    ))
    g_init_tilt_err_deg = float(np.degrees(np.arccos(cos_init_err)))

    # Signed pitch/roll difference between estimator initial gravity up and true gravity up
    g_up_n = up_init_cmp / np.linalg.norm(up_init_cmp)
    g_tr_n = g_true_up / np.linalg.norm(g_true_up)
    init_pitch_est = float(np.degrees(np.arcsin(np.clip(-g_up_n[0], -1.0, 1.0))))
    init_pitch_gt = float(np.degrees(np.arcsin(np.clip(-g_tr_n[0], -1.0, 1.0))))
    init_roll_est = float(np.degrees(np.arctan2(g_up_n[1], g_up_n[2])))
    init_roll_gt = float(np.degrees(np.arctan2(g_tr_n[1], g_tr_n[2])))

    cos_drift = np.clip(
        (g_traj @ g0) / (np.linalg.norm(g_traj, axis=1) * np.linalg.norm(g0)),
        -1.0, 1.0,
    )
    g_drift_deg = np.degrees(np.arccos(cos_drift))
    ba_norm = np.linalg.norm(ba_traj, axis=1)

    if st_t[0] > 1e8 and est_ts[0] > 1e8:
        t_query = est_ts
        t_src = st_t
    else:
        t_query = est_ts - est_ts[0]
        t_src = st_t - st_t[0]

    ba_norm_interp = np.interp(t_query, t_src, ba_norm)
    g_drift_interp = np.interp(t_query, t_src, g_drift_deg)

    return {
        "n_states": int(len(st)),
        "g_col": int(g_col),
        "g_init": [round(float(x), 4) for x in g0],
        "g_end": [round(float(x), 4) for x in g_traj[-1]],
        "g_world_gt": [round(float(x), 4) for x in g_true_up],
        "g_init_tilt_err_deg": round(g_init_tilt_err_deg, 3),
        "g_init_roll_err_deg": round(init_roll_est - init_roll_gt, 3),
        "g_init_pitch_err_deg": round(init_pitch_est - init_pitch_gt, 3),
        "g_tilt_drift_end_deg": round(float(g_drift_deg[-1]), 3),
        "g_tilt_drift_max_deg": round(float(g_drift_deg.max()), 3),
        "ba_max_norm": round(float(ba_norm.max()), 4),
        "ba_end_norm": round(float(ba_norm[-1]), 4),
        "R_level_est": R_level_est,
        "ba_norm_at_est": ba_norm_interp,
        "g_drift_deg_at_est": g_drift_interp,
    }


def load_run_aligned(
    run_dir: pathlib.Path,
    label: str,
    gt: Dict[str, Any],
    dR_cal: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """Load run trajectory and associate with GT identically to official_metrics_ref.py."""
    tum_path = _find_tum_file(run_dir)
    T = np.loadtxt(tum_path)
    if T.ndim == 1:
        T = T[None, :]

    lt = gt["ts"]
    n = gt["n"]
    # Exact official_metrics_ref.py association logic:
    idx = np.clip(np.searchsorted(lt, T[:, 0]), 1, n - 1)
    idx = np.where(np.abs(lt[idx - 1] - T[:, 0]) < np.abs(lt[idx] - T[:, 0]), idx - 1, idx)
    ok = np.abs(lt[idx] - T[:, 0]) < 0.02
    T = T[ok]
    idx = idx[ok]
    if len(T) < 2:
        raise ValueError(f"Run {label} ({run_dir}) has <2 associated poses with GT.")

    R_est_raw = quat_xyzw_to_R(T[:, 4:8])
    if dR_cal is not None:
        R_est_raw = np.einsum("nij,jk->nik", R_est_raw, dR_cal)
    p_est_raw = T[:, 1:4]
    E_raw = make_se3(R_est_raw, p_est_raw)
    G_raw = make_se3(gt["R_gt"][idx], gt["p_gt"][idx])

    # Origin-aligned (both start at identity, matching official_metrics_ref.py)
    E = np.linalg.inv(E_raw[0]) @ E_raw
    G = np.linalg.inv(G_raw[0]) @ G_raw

    # Cumulative GT distance on matched frames (exact official_metrics_ref.py dist(G))
    dist_matched = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(G[:, :3, 3], axis=0), axis=1))]

    # Map common origin-aligned frame -> true gravity-leveled ENU frame
    R_lvl_0 = gt["R_level_gt"] @ gt["R_gt"][idx[0]]
    R_G_lvl = np.einsum("ij,njk->nik", R_lvl_0, G[:, :3, :3])
    R_E_lvl = np.einsum("ij,njk->nik", R_lvl_0, E[:, :3, :3])

    # Origin-aligned APE (exact official_metrics_ref.py ape(E, G) plus horizontal/vertical split)
    ape_vec_raw = E[:, :3, 3] - G[:, :3, 3]
    ape_vec_lvl = (R_lvl_0 @ ape_vec_raw.T).T
    ape_3d = np.linalg.norm(ape_vec_raw, axis=1)
    ape_horiz = np.hypot(ape_vec_lvl[:, 0], ape_vec_lvl[:, 1])
    ape_vert = ape_vec_lvl[:, 2]
    ape_rmse = float(np.sqrt(np.mean(ape_3d ** 2)))
    ape_horiz_rmse = float(np.sqrt(np.mean(ape_horiz ** 2)))
    ape_vert_rmse = float(np.sqrt(np.mean(ape_vert ** 2)))

    # Attitude error in true gravity-leveled frame (origin-aligned at frame 0)
    rpy_G_lvl = rot_to_rpy_deg(R_G_lvl)
    rpy_E_lvl = rot_to_rpy_deg(R_E_lvl)
    roll_err_deg = wrap_deg(rpy_E_lvl[:, 0] - rpy_G_lvl[:, 0])
    pitch_err_deg = wrap_deg(rpy_E_lvl[:, 1] - rpy_G_lvl[:, 1])
    yaw_err_deg = wrap_deg(rpy_E_lvl[:, 2] - rpy_G_lvl[:, 2])
    gb_G = R_G_lvl[:, 2, :]
    gb_E = R_E_lvl[:, 2, :]
    tilt_err_deg = np.degrees(np.arccos(np.clip(np.sum(gb_G * gb_E, axis=1), -1.0, 1.0)))

    # Optional states.csv diagnostics
    st_info = _extract_states_info(run_dir, gt, T[:, 0], dR_cal=dR_cal)
    tilt_abs_deg = None
    roll_abs_err_deg = None
    pitch_abs_err_deg = None
    if st_info is not None:
        R_E_own_lvl = np.einsum("ij,njk->nik", st_info["R_level_est"], R_est_raw)
        gb_E_own = R_E_own_lvl[:, 2, :]
        tilt_abs_deg = np.degrees(np.arccos(np.clip(np.sum(gb_G * gb_E_own, axis=1), -1.0, 1.0)))
        rpy_E_own = rot_to_rpy_deg(R_E_own_lvl)
        roll_abs_err_deg = wrap_deg(rpy_E_own[:, 0] - rpy_G_lvl[:, 0])
        pitch_abs_err_deg = wrap_deg(rpy_E_own[:, 1] - rpy_G_lvl[:, 1])

    # KITTI average translational error % (100..800m, step 10, exact official_metrics_ref.py)
    kitti_errs = []
    for i_k in range(0, len(dist_matched), 10):
        for L in range(100, 801, 100):
            j_k = int(np.searchsorted(dist_matched, dist_matched[i_k] + L))
            if j_k >= len(dist_matched):
                continue
            dE_k = np.linalg.inv(E[i_k]) @ E[j_k]
            dG_k = np.linalg.inv(G[i_k]) @ G[j_k]
            kitti_errs.append(float(np.linalg.norm((np.linalg.inv(dG_k) @ dE_k)[:3, 3])) / L * 100.0)
    kitti_pct = float(np.mean(kitti_errs)) if kitti_errs else None

    return {
        "label": label,
        "run_dir": str(run_dir),
        "tum_file": tum_path.name,
        "n_assoc": int(len(T)),
        "n_gt": int(n),
        "coverage_pct": round(100.0 * len(T) / n, 2),
        "dist_m": float(dist_matched[-1]),
        "est_ts": T[:, 0],
        "t_rel": T[:, 0] - gt["ts"][0],
        "idx": idx,
        "E": E,
        "G": G,
        "dist": dist_matched,
        "R_lvl_0": R_lvl_0,
        "R_G_lvl": R_G_lvl,
        "R_E_lvl": R_E_lvl,
        "ape_3d": ape_3d,
        "ape_horiz": ape_horiz,
        "ape_vert": ape_vert,
        "ape_rmse_m": ape_rmse,
        "ape_horiz_rmse_m": ape_horiz_rmse,
        "ape_vert_rmse_m": ape_vert_rmse,
        "kitti_pct": kitti_pct,
        "roll_err_deg": roll_err_deg,
        "pitch_err_deg": pitch_err_deg,
        "yaw_err_deg": yaw_err_deg,
        "tilt_err_deg": tilt_err_deg,
        "tilt_abs_deg": tilt_abs_deg,
        "roll_abs_err_deg": roll_abs_err_deg,
        "pitch_abs_err_deg": pitch_abs_err_deg,
        "states_info": st_info,
    }


# ---------------------------------------------------------------------------
# RPE Segmentation & Component Decomposition
# ---------------------------------------------------------------------------

def evaluate_segments(run: Dict[str, Any], gt: Dict[str, Any], delta: float) -> Dict[str, Any]:
    """Segment trajectory by cumulative GT distance (exact RPE definition) and analyze each segment."""
    E = run["E"]
    G = run["G"]
    d = run["dist"]
    idx = run["idx"]
    R_G_lvl = run["R_G_lvl"]

    segments: List[Dict[str, Any]] = []
    i = 0
    seg_id = 0
    while True:
        j = int(np.searchsorted(d, d[i] + delta))
        if j >= len(d):
            break

        dE = np.linalg.inv(E[i]) @ E[j]
        dG = np.linalg.inv(G[i]) @ G[j]
        E_rel = np.linalg.inv(dG) @ dE

        # Exact official_metrics_ref.py translational RPE error:
        t_err_end_body = E_rel[:3, 3]
        rpe_trans_m = float(np.linalg.norm(t_err_end_body))
        rpe_rot_deg = float(rot_angle_deg(E_rel[:3, :3]))
        rel_rpy = rot_to_rpy_deg(E_rel[:3, :3])

        # Exact orthogonal decomposition preserving norm^2 == err_lon^2 + err_lat^2 + err_vert^2:
        # dt_start_body = dE[:3, 3] - dG[:3, 3] is displacement error in body frame at start i.
        # Transform to true gravity-leveled ENU frame via R_G_lvl[i]:
        dt_lvl = R_G_lvl[i] @ (dE[:3, 3] - dG[:3, 3])
        err_vert_m = float(dt_lvl[2])
        dt_horiz = dt_lvl[:2]
        err_horiz_m = float(np.hypot(dt_horiz[0], dt_horiz[1]))

        # Horizontal longitudinal axis: unit vector along segment horizontal chord in ENU
        # (fallback to start horizontal vehicle forward heading if chord < 1.0 m, e.g. tight loop)
        k0, k1 = int(idx[i]), int(idx[j])
        dp_horiz = gt["p_gt_lvl"][k1, :2] - gt["p_gt_lvl"][k0, :2]
        chord_horiz_m = float(np.hypot(dp_horiz[0], dp_horiz[1]))
        if chord_horiz_m >= 1.0:
            u_lon = dp_horiz / chord_horiz_m
        else:
            fwd_xy = R_G_lvl[i, :2, 0]
            fnorm = float(np.hypot(fwd_xy[0], fwd_xy[1]))
            u_lon = fwd_xy / fnorm if fnorm > 1e-6 else np.array([1.0, 0.0])
        u_lat = np.array([-u_lon[1], u_lon[0]])
        err_lon_m = float(np.dot(dt_horiz, u_lon))
        err_lat_m = float(np.dot(dt_horiz, u_lat))

        # Roll & pitch errors at both ends of segment (gravity-referenced, origin-aligned)
        roll_err_start = float(run["roll_err_deg"][i])
        pitch_err_start = float(run["pitch_err_deg"][i])
        roll_err_end = float(run["roll_err_deg"][j])
        pitch_err_end = float(run["pitch_err_deg"][j])
        tilt_err_start = float(run["tilt_err_deg"][i])
        tilt_err_end = float(run["tilt_err_deg"][j])
        droll_err = float(wrap_deg(roll_err_end - roll_err_start))
        dpitch_err = float(wrap_deg(pitch_err_end - pitch_err_start))

        motion = compute_segment_motion_features(gt, k0, k1)

        seg_rec: Dict[str, Any] = {
            "seg_id": seg_id,
            "delta_target_m": float(delta),
            "est_idx_start": int(i),
            "est_idx_end": int(j),
            "gt_idx_start": k0,
            "gt_idx_end": k1,
            "s_start_m": float(d[i]),
            "s_end_m": float(d[j]),
            "s_mid_m": float(0.5 * (d[i] + d[j])),
            "actual_dist_m": float(d[j] - d[i]),
            "chord_horiz_m": chord_horiz_m,
            "t_start_s": float(run["t_rel"][i]),
            "t_end_s": float(run["t_rel"][j]),
            "duration_s": float(run["t_rel"][j] - run["t_rel"][i]),
            "rpe_trans_m": rpe_trans_m,
            "err_lon_m": err_lon_m,
            "err_lat_m": err_lat_m,
            "err_horiz_m": err_horiz_m,
            "err_vert_m": err_vert_m,
            "abs_err_lon_m": abs(err_lon_m),
            "abs_err_lat_m": abs(err_lat_m),
            "abs_err_vert_m": abs(err_vert_m),
            "vert_energy_share": float((err_vert_m ** 2) / (rpe_trans_m ** 2)) if rpe_trans_m > 1e-12 else 0.0,
            "rpe_rot_deg": rpe_rot_deg,
            "seg_rel_roll_err_deg": float(rel_rpy[0]),
            "seg_rel_pitch_err_deg": float(rel_rpy[1]),
            "seg_rel_yaw_err_deg": float(rel_rpy[2]),
            "roll_err_start_deg": roll_err_start,
            "pitch_err_start_deg": pitch_err_start,
            "roll_err_end_deg": roll_err_end,
            "pitch_err_end_deg": pitch_err_end,
            "droll_err_deg": droll_err,
            "dpitch_err_deg": dpitch_err,
            "tilt_err_start_deg": tilt_err_start,
            "tilt_err_end_deg": tilt_err_end,
        }
        if run["tilt_abs_deg"] is not None:
            seg_rec["tilt_abs_start_deg"] = float(run["tilt_abs_deg"][i])
            seg_rec["tilt_abs_end_deg"] = float(run["tilt_abs_deg"][j])
            seg_rec["roll_abs_err_start_deg"] = float(run["roll_abs_err_deg"][i])
            seg_rec["pitch_abs_err_start_deg"] = float(run["pitch_abs_err_deg"][i])
            seg_rec["roll_abs_err_end_deg"] = float(run["roll_abs_err_deg"][j])
            seg_rec["pitch_abs_err_end_deg"] = float(run["pitch_abs_err_deg"][j])
        seg_rec.update(motion)
        segments.append(seg_rec)
        i = j
        seg_id += 1

    if segments:
        rpe_arr = np.array([s["rpe_trans_m"] for s in segments])
        lon_arr = np.array([s["err_lon_m"] for s in segments])
        lat_arr = np.array([s["err_lat_m"] for s in segments])
        hor_arr = np.array([s["err_horiz_m"] for s in segments])
        ver_arr = np.array([s["err_vert_m"] for s in segments])
        rot_arr = np.array([s["rpe_rot_deg"] for s in segments])
        summary = {
            "n_segments": len(segments),
            "rpe_trans_rmse_m": float(np.sqrt(np.mean(rpe_arr ** 2))),
            "rpe_trans_mean_m": float(np.mean(rpe_arr)),
            "rpe_trans_median_m": float(np.median(rpe_arr)),
            "rpe_trans_max_m": float(np.max(rpe_arr)),
            "err_lon_rmse_m": float(np.sqrt(np.mean(lon_arr ** 2))),
            "err_lat_rmse_m": float(np.sqrt(np.mean(lat_arr ** 2))),
            "err_horiz_rmse_m": float(np.sqrt(np.mean(hor_arr ** 2))),
            "err_vert_rmse_m": float(np.sqrt(np.mean(ver_arr ** 2))),
            "vert_mse_share": float(np.mean(ver_arr ** 2) / np.mean(rpe_arr ** 2)) if np.mean(rpe_arr ** 2) > 1e-12 else 0.0,
            "horiz_mse_share": float(np.mean(hor_arr ** 2) / np.mean(rpe_arr ** 2)) if np.mean(rpe_arr ** 2) > 1e-12 else 0.0,
            "rpe_rot_rmse_deg": float(np.sqrt(np.mean(rot_arr ** 2))),
        }
    else:
        summary = {"n_segments": 0, "rpe_trans_rmse_m": None}

    return {"delta_m": float(delta), "summary": summary, "segments": segments}


def official_rpe_standalone(E: np.ndarray, G: np.ndarray, delta: float = 100.0) -> float:
    """Verbatim mathematical definition of official_metrics_ref.py rpe(E, G, delta)."""
    d = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(G[:, :3, 3], axis=0), axis=1))]
    i = 0
    errs = []
    while True:
        j = int(np.searchsorted(d, d[i] + delta))
        if j >= len(d):
            break
        dE = np.linalg.inv(E[i]) @ E[j]
        dG = np.linalg.inv(G[i]) @ G[j]
        errs.append(np.linalg.norm((np.linalg.inv(dG) @ dE)[:3, 3]))
        i = j
    return float(np.sqrt(np.mean(np.square(errs)))) if errs else float("nan")


# ---------------------------------------------------------------------------
# Baseline vs Comparison Analysis (Deltas, Spearman, Quantile Groups)
# ---------------------------------------------------------------------------

def pair_segments(
    base_segs: List[Dict[str, Any]],
    cmp_segs: List[Dict[str, Any]],
    delta: float,
) -> Tuple[List[Tuple[Dict[str, Any], Dict[str, Any]]], bool]:
    """Pair segments between baseline and comparison run by matching GT distance midpoints."""
    exact_gt_match = (
        len(base_segs) == len(cmp_segs)
        and all(
            b["gt_idx_start"] == c["gt_idx_start"] and b["gt_idx_end"] == c["gt_idx_end"]
            for b, c in zip(base_segs, cmp_segs)
        )
    )
    if exact_gt_match:
        return list(zip(base_segs, cmp_segs)), True

    # Fallback: match each baseline segment to nearest comparison segment within 0.25*delta
    pairs = []
    used = set()
    tol = 0.25 * delta
    for b in base_segs:
        best_k = None
        best_diff = tol
        for k, c in enumerate(cmp_segs):
            if k in used:
                continue
            diff = abs(c["s_mid_m"] - b["s_mid_m"])
            if diff <= best_diff:
                best_diff = diff
                best_k = k
        if best_k is not None:
            used.add(best_k)
            pairs.append((b, cmp_segs[best_k]))
    return pairs, False


def quantile_group_stats(
    paired_rows: List[Dict[str, Any]],
    feature: str,
    n_quantiles: Optional[int] = None,
) -> Dict[str, Any]:
    """Group paired segments into quantile bins of a motion feature and summarize RPE deltas."""
    n = len(paired_rows)
    if n < 4:
        return {"feature": feature, "n": n, "n_bins": 0, "bins": []}
    if n_quantiles is None:
        if n >= 16:
            q = 4
        elif n >= 6:
            q = 3
        else:
            q = 2
    else:
        q = max(2, min(n_quantiles, n // 2))

    vals = np.array([r[feature] for r in paired_rows], dtype=np.float64)
    order = np.argsort(vals, kind="mergesort")
    chunks = np.array_split(order, q)
    labels_map = {
        2: ["Low (Q1)", "High (Q2)"],
        3: ["Low (T1)", "Mid (T2)", "High (T3)"],
        4: ["Q1 (Low)", "Q2", "Q3", "Q4 (High)"],
    }
    bin_labels = labels_map.get(q, [f"Q{k + 1}" for k in range(q)])
    bins = []
    for bi, idxs in enumerate(chunks):
        if len(idxs) == 0:
            continue
        sub = [paired_rows[int(k)] for k in idxs]
        fvals = np.array([r[feature] for r in sub])
        b_rpe = np.array([r["base_rpe_trans_m"] for r in sub])
        c_rpe = np.array([r["cmp_rpe_trans_m"] for r in sub])
        d_rpe = np.array([r["delta_rpe_trans_m"] for r in sub])
        d_hor = np.array([r["delta_err_horiz_m"] for r in sub])
        d_ver = np.array([r["delta_abs_err_vert_m"] for r in sub])
        bins.append({
            "bin": bin_labels[bi],
            "n": int(len(sub)),
            "feat_min": round(float(fvals.min()), 4),
            "feat_max": round(float(fvals.max()), 4),
            "feat_mean": round(float(fvals.mean()), 4),
            "base_rpe_mean_m": round(float(b_rpe.mean()), 4),
            "base_rpe_rmse_m": round(float(np.sqrt(np.mean(b_rpe ** 2))), 4),
            "cmp_rpe_mean_m": round(float(c_rpe.mean()), 4),
            "cmp_rpe_rmse_m": round(float(np.sqrt(np.mean(c_rpe ** 2))), 4),
            "delta_rpe_mean_m": round(float(d_rpe.mean()), 4),
            "delta_rpe_median_m": round(float(np.median(d_rpe)), 4),
            "delta_horiz_mean_m": round(float(d_hor.mean()), 4),
            "delta_vert_mean_m": round(float(d_ver.mean()), 4),
            "pct_worse": round(100.0 * float(np.mean(d_rpe > 0.0)), 1),
        })
    return {"feature": feature, "n": n, "n_bins": len(bins), "bins": bins}


def compare_against_baseline(
    base_label: str,
    cmp_label: str,
    base_eval: Dict[str, Any],
    cmp_eval: Dict[str, Any],
    n_quantiles: Optional[int] = None,
) -> Dict[str, Any]:
    """Compute per-segment deltas, Spearman correlations, and quantile stats vs baseline."""
    delta = base_eval["delta_m"]
    pairs, exact_match = pair_segments(base_eval["segments"], cmp_eval["segments"], delta)
    paired_rows: List[Dict[str, Any]] = []
    for b, c in pairs:
        row: Dict[str, Any] = {
            "seg_id": b["seg_id"],
            "s_start_m": b["s_start_m"],
            "s_end_m": b["s_end_m"],
            "s_mid_m": b["s_mid_m"],
            "t_start_s": b["t_start_s"],
            "t_end_s": b["t_end_s"],
            "base_rpe_trans_m": b["rpe_trans_m"],
            "cmp_rpe_trans_m": c["rpe_trans_m"],
            "delta_rpe_trans_m": c["rpe_trans_m"] - b["rpe_trans_m"],
            "delta_rpe_trans_sq_m2": (c["rpe_trans_m"] ** 2) - (b["rpe_trans_m"] ** 2),
            "base_err_horiz_m": b["err_horiz_m"],
            "cmp_err_horiz_m": c["err_horiz_m"],
            "delta_err_horiz_m": c["err_horiz_m"] - b["err_horiz_m"],
            "base_abs_err_lon_m": b["abs_err_lon_m"],
            "cmp_abs_err_lon_m": c["abs_err_lon_m"],
            "delta_abs_err_lon_m": c["abs_err_lon_m"] - b["abs_err_lon_m"],
            "base_abs_err_lat_m": b["abs_err_lat_m"],
            "cmp_abs_err_lat_m": c["abs_err_lat_m"],
            "delta_abs_err_lat_m": c["abs_err_lat_m"] - b["abs_err_lat_m"],
            "base_abs_err_vert_m": b["abs_err_vert_m"],
            "cmp_abs_err_vert_m": c["abs_err_vert_m"],
            "delta_abs_err_vert_m": c["abs_err_vert_m"] - b["abs_err_vert_m"],
            "delta_err_horiz_sq_m2": (c["err_horiz_m"] ** 2) - (b["err_horiz_m"] ** 2),
            "delta_err_vert_sq_m2": (c["err_vert_m"] ** 2) - (b["err_vert_m"] ** 2),
            "delta_rpe_rot_deg": c["rpe_rot_deg"] - b["rpe_rot_deg"],
            "delta_abs_droll_deg": abs(c["droll_err_deg"]) - abs(b["droll_err_deg"]),
            "delta_abs_dpitch_deg": abs(c["dpitch_err_deg"]) - abs(b["dpitch_err_deg"]),
            "base_tilt_end_deg": b["tilt_err_end_deg"],
            "cmp_tilt_end_deg": c["tilt_err_end_deg"],
            "delta_tilt_end_deg": c["tilt_err_end_deg"] - b["tilt_err_end_deg"],
        }
        for feat in MOTION_FEATURES:
            row[feat] = b[feat]
        paired_rows.append(row)

    targets = [
        "delta_rpe_trans_m",
        "delta_err_horiz_m",
        "delta_abs_err_vert_m",
        "delta_rpe_rot_deg",
        "cmp_rpe_trans_m",
    ]
    spearman: Dict[str, Dict[str, Any]] = {}
    for tgt in targets:
        y = np.array([r[tgt] for r in paired_rows], dtype=np.float64)
        spearman[tgt] = {}
        for feat in MOTION_FEATURES:
            x = np.array([r[feat] for r in paired_rows], dtype=np.float64)
            spearman[tgt][feat] = spearman_corr(x, y)

    quantiles = {
        feat: quantile_group_stats(paired_rows, feat, n_quantiles=n_quantiles)
        for feat in PRIMARY_QUANTILE_FEATURES
    }

    if paired_rows:
        d_rpe = np.array([r["delta_rpe_trans_m"] for r in paired_rows])
        d_sq = np.array([r["delta_rpe_trans_sq_m2"] for r in paired_rows])
        d_hor_sq = np.array([r["delta_err_horiz_sq_m2"] for r in paired_rows])
        d_ver_sq = np.array([r["delta_err_vert_sq_m2"] for r in paired_rows])
        mean_dsq = float(np.mean(d_sq))
        agg = {
            "n_paired": len(paired_rows),
            "exact_gt_segment_match": exact_match,
            "base_rpe_rmse_m": base_eval["summary"]["rpe_trans_rmse_m"],
            "cmp_rpe_rmse_m": cmp_eval["summary"]["rpe_trans_rmse_m"],
            "delta_rpe_rmse_m": (
                cmp_eval["summary"]["rpe_trans_rmse_m"] - base_eval["summary"]["rpe_trans_rmse_m"]
            ),
            "delta_rpe_mean_m": float(np.mean(d_rpe)),
            "delta_rpe_median_m": float(np.median(d_rpe)),
            "delta_rpe_max_m": float(np.max(d_rpe)),
            "delta_rpe_min_m": float(np.min(d_rpe)),
            "pct_segments_worse": round(100.0 * float(np.mean(d_rpe > 0.0)), 1),
            "delta_mse_total_m2": mean_dsq,
            "delta_mse_horiz_m2": float(np.mean(d_hor_sq)),
            "delta_mse_vert_m2": float(np.mean(d_ver_sq)),
            "delta_mse_horiz_share": float(np.mean(d_hor_sq) / mean_dsq) if abs(mean_dsq) > 1e-12 else None,
            "delta_mse_vert_share": float(np.mean(d_ver_sq) / mean_dsq) if abs(mean_dsq) > 1e-12 else None,
        }
    else:
        agg = {"n_paired": 0, "exact_gt_segment_match": exact_match}

    return {
        "baseline": base_label,
        "comparison": cmp_label,
        "delta_m": float(delta),
        "summary": agg,
        "spearman": spearman,
        "quantiles": quantiles,
        "paired_segments": paired_rows,
    }


# ---------------------------------------------------------------------------
# Plotting (PNG via Matplotlib Agg)
# ---------------------------------------------------------------------------

def _contiguous_intervals(x: np.ndarray, mask: np.ndarray) -> List[Tuple[float, float]]:
    """Convert boolean mask over monotonic x into (x_start, x_end) intervals."""
    intervals: List[Tuple[float, float]] = []
    n = len(mask)
    i = 0
    while i < n:
        if mask[i]:
            j = i
            while j + 1 < n and mask[j + 1]:
                j += 1
            x0 = float(x[max(0, i - 1)] if i == j and i > 0 else x[i])
            x1 = float(x[min(n - 1, j + 1)] if i == j and j + 1 < n else x[j])
            intervals.append((x0, x1))
            i = j + 1
        else:
            i += 1
    return intervals


def _shade_intervals(ax: Any, intervals: List[Tuple[float, float]], color: str, alpha: float, label: str) -> None:
    for idx_iv, (x0, x1) in enumerate(intervals):
        ax.axvspan(x0, x1, color=color, alpha=alpha, lw=0, label=label if idx_iv == 0 else None)


def generate_plots(
    seq: str,
    gt: Dict[str, Any],
    runs: List[Dict[str, Any]],
    evals_by_label: Dict[str, Dict[float, Dict[str, Any]]],
    comparisons: List[Dict[str, Any]],
    out_dir: pathlib.Path,
    accel_thresh: float = 0.8,
    turn_lat_thresh: float = 1.2,
    turn_yaw_thresh: float = 10.0,
) -> List[str]:
    """Generate PNG plots for RPE along mileage, APE/attitude along time, and delta-motion scatter."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plot_paths: List[str] = []
    s_gt = gt["dist_full"]
    t_gt = gt["t_rel"]
    a_lon = gt["a_b"][:, 0]
    a_lat = gt["a_b"][:, 1]
    yaw_dps = gt["yaw_rate_dps"]

    accel_mask = np.abs(a_lon) >= accel_thresh
    turn_mask = (np.abs(a_lat) >= turn_lat_thresh) | (np.abs(yaw_dps) >= turn_yaw_thresh)
    accel_ivs_s = _contiguous_intervals(s_gt, accel_mask)
    turn_ivs_s = _contiguous_intervals(s_gt, turn_mask)
    accel_ivs_t = _contiguous_intervals(t_gt, accel_mask)
    turn_ivs_t = _contiguous_intervals(t_gt, turn_mask)

    colors = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]
    markers = ["o", "s", "^", "D", "v", "P"]

    # ------------------------------------------------------------------
    # Plot 1: Segment RPE along mileage (50 m & 100 m + H/V decomposition + kinematics)
    # ------------------------------------------------------------------
    avail_deltas = sorted(list(next(iter(evals_by_label.values())).keys()))
    plot_deltas = [d for d in (50.0, 100.0) if d in avail_deltas]
    if not plot_deltas:
        plot_deltas = avail_deltas[:2]

    n_rows = len(plot_deltas) + 2
    fig, axes = plt.subplots(n_rows, 1, figsize=(13, 3.2 * n_rows), sharex=True)
    if n_rows == 1:
        axes = [axes]

    for row_i, delta in enumerate(plot_deltas):
        ax = axes[row_i]
        _shade_intervals(ax, accel_ivs_s, "#ff7f0e", 0.18, f"|a_lon|>={accel_thresh} m/s^2 (accel/brake)")
        _shade_intervals(ax, turn_ivs_s, "#17becf", 0.16, f"turn (|a_lat|>={turn_lat_thresh} or |wz|>={turn_yaw_thresh})")
        for r_i, run in enumerate(runs):
            lbl = run["label"]
            segs = evals_by_label[lbl][delta]["segments"]
            if not segs:
                continue
            sm = [s["s_mid_m"] for s in segs]
            err = [s["rpe_trans_m"] for s in segs]
            rmse = evals_by_label[lbl][delta]["summary"]["rpe_trans_rmse_m"]
            ax.plot(
                sm, err,
                color=colors[r_i % len(colors)],
                marker=markers[r_i % len(markers)],
                markersize=4.5,
                linewidth=1.8,
                label=f"{lbl} (RMSE={rmse:.3f} m)",
            )
        ax.set_ylabel(f"{int(delta)}m RPE (m)")
        ax.set_title(f"{seq}: {int(delta)} m Segment Translation RPE Along Mileage")
        ax.grid(True, linestyle="--", alpha=0.35)
        ax.legend(loc="upper right", fontsize=8, ncol=2)

    hv_delta = (
        100.0
        if (100.0 in avail_deltas and len(evals_by_label[runs[0]["label"]][100.0]["segments"]) >= 8)
        else plot_deltas[0]
    )
    ax_hv = axes[len(plot_deltas)]
    _shade_intervals(ax_hv, accel_ivs_s, "#ff7f0e", 0.15, "accel/brake")
    _shade_intervals(ax_hv, turn_ivs_s, "#17becf", 0.13, "turn")
    for r_i, run in enumerate(runs[:3]):
        lbl = run["label"]
        segs = evals_by_label[lbl][hv_delta]["segments"]
        if not segs:
            continue
        sm = [s["s_mid_m"] for s in segs]
        eh = [s["err_horiz_m"] for s in segs]
        ev = [s["abs_err_vert_m"] for s in segs]
        c = colors[r_i % len(colors)]
        ax_hv.plot(sm, eh, color=c, linestyle="-", marker="o", markersize=3.5, lw=1.5, label=f"{lbl} Horiz")
        ax_hv.plot(sm, ev, color=c, linestyle="--", marker="x", markersize=4.5, lw=1.5, label=f"{lbl} |Vert|")
    ax_hv.set_ylabel(f"{int(hv_delta)}m H / |V| (m)")
    ax_hv.set_title(f"{seq}: {int(hv_delta)} m RPE Horizontal vs |Vertical| Components")
    ax_hv.grid(True, linestyle="--", alpha=0.35)
    ax_hv.legend(loc="upper right", fontsize=8, ncol=3)

    ax_k = axes[-1]
    _shade_intervals(ax_k, accel_ivs_s, "#ff7f0e", 0.15, "accel/brake")
    _shade_intervals(ax_k, turn_ivs_s, "#17becf", 0.13, "turn")
    ax_k.plot(s_gt, a_lon, color="#d62728", lw=1.0, alpha=0.85, label="a_lon (m/s^2)")
    ax_k.plot(s_gt, a_lat, color="#1f77b4", lw=1.0, alpha=0.85, label="a_lat (m/s^2)")
    ax_k.set_ylabel("Accel (m/s^2)")
    ax_k.set_xlabel("Cumulative GT Distance (m)")
    ax_k.grid(True, linestyle="--", alpha=0.35)
    ax_k2 = ax_k.twinx()
    ax_k2.plot(s_gt, gt["speed"], color="#2ca02c", lw=1.0, alpha=0.65, linestyle=":", label="Speed (m/s)")
    ax_k2.set_ylabel("Speed (m/s)", color="#2ca02c")
    h1, l1 = ax_k.get_legend_handles_labels()
    h2, l2 = ax_k2.get_legend_handles_labels()
    ax_k.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8, ncol=3)

    fig.tight_layout()
    p1 = out_dir / f"{seq}_rpe_mileage.png"
    fig.savefig(p1, dpi=160)
    plt.close(fig)
    plot_paths.append(str(p1))

    # ------------------------------------------------------------------
    # Plot 2: Origin-aligned APE (3D / |Vert|) + Attitude (Roll / Pitch) over time
    # ------------------------------------------------------------------
    has_states = any(r["states_info"] is not None for r in runs)
    n_rows2 = 4 if has_states else 3
    fig, axes = plt.subplots(n_rows2, 1, figsize=(13, 3.0 * n_rows2), sharex=True)

    ax = axes[0]
    _shade_intervals(ax, accel_ivs_t, "#ff7f0e", 0.15, "accel/brake")
    _shade_intervals(ax, turn_ivs_t, "#17becf", 0.13, "turn")
    for r_i, run in enumerate(runs):
        c = colors[r_i % len(colors)]
        ax.plot(run["t_rel"], run["ape_3d"], color=c, lw=1.8,
                label=f"{run['label']} 3D (RMSE={run['ape_rmse_m']:.2f}m)")
        ax.plot(run["t_rel"], np.abs(run["ape_vert"]), color=c, lw=1.1, linestyle="--", alpha=0.8,
                label=f"{run['label']} |Z| ({run['ape_vert_rmse_m']:.2f}m)")
    ax.set_ylabel("Origin APE (m)")
    ax.set_title(f"{seq}: Origin-Aligned (First-Frame) APE Evolution Over Time")
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(loc="upper left", fontsize=8, ncol=2)

    ax = axes[1]
    _shade_intervals(ax, accel_ivs_t, "#ff7f0e", 0.15, "accel/brake")
    _shade_intervals(ax, turn_ivs_t, "#17becf", 0.13, "turn")
    for r_i, run in enumerate(runs):
        c = colors[r_i % len(colors)]
        ax.plot(run["t_rel"], run["pitch_err_deg"], color=c, lw=1.5, linestyle="-",
                label=f"{run['label']} Pitch err")
        ax.plot(run["t_rel"], run["roll_err_deg"], color=c, lw=1.2, linestyle="--", alpha=0.85,
                label=f"{run['label']} Roll err")
    ax.set_ylabel("Attitude Err (deg)")
    ax.set_title(f"{seq}: Origin-Aligned Roll & Pitch Error vs Refsys GT")
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(loc="upper left", fontsize=8, ncol=3)

    ax = axes[2]
    ax.plot(t_gt, gt["speed"], color="#2ca02c", lw=1.3, label="Speed (m/s)")
    ax.plot(t_gt, a_lon, color="#d62728", lw=1.0, alpha=0.75, label="a_lon (m/s^2)")
    ax.set_ylabel("Speed / a_lon")
    ax.grid(True, linestyle="--", alpha=0.35)
    ax2 = ax.twinx()
    ax2.plot(t_gt, gt["p_gt_lvl"][:, 2] - gt["p_gt_lvl"][0, 2], color="#7f7f7f", lw=1.2, linestyle=":", label="GT Z (m)")
    ax2.set_ylabel("GT Rel Z (m)", color="#7f7f7f")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=8, ncol=3)

    if has_states:
        ax = axes[3]
        for r_i, run in enumerate(runs):
            st = run["states_info"]
            if st is None:
                continue
            c = colors[r_i % len(colors)]
            ax.plot(run["t_rel"], st["ba_norm_at_est"], color=c, lw=1.4, label=f"{run['label']} ||b_a|| (m/s^2)")
            ax.plot(run["t_rel"], st["g_drift_deg_at_est"] * 0.1, color=c, lw=1.1, linestyle="--",
                    label=f"{run['label']} g_drift*0.1 (deg)")
        ax.set_ylabel("||b_a|| / 0.1*g_drift")
        ax.set_title(f"{seq}: Internal Filter State Evolution (states.csv)")
        ax.grid(True, linestyle="--", alpha=0.35)
        ax.legend(loc="upper left", fontsize=8, ncol=2)

    axes[-1].set_xlabel("Time Since Sequence Start (s)")
    fig.tight_layout()
    p2 = out_dir / f"{seq}_ape_attitude_time.png"
    fig.savefig(p2, dpi=160)
    plt.close(fig)
    plot_paths.append(str(p2))

    # ------------------------------------------------------------------
    # Plot 3: Delta-RPE vs Motion Features scatter (at 50m & 100m)
    # ------------------------------------------------------------------
    for cmp_obj in comparisons:
        if cmp_obj["delta_m"] not in (50.0, 100.0):
            continue
        rows = cmp_obj["paired_segments"]
        if len(rows) < 4:
            continue
        feats = [
            ("a_lon_rms_mps2", "a_lon RMS (m/s^2)"),
            ("a_lat_rms_mps2", "a_lat RMS (m/s^2)"),
            ("yaw_rate_rms_dps", "Yaw Rate RMS (deg/s)"),
            ("a_horiz_rms_mps2", "a_horiz RMS (m/s^2)"),
            ("speed_mean_mps", "Mean Speed (m/s)"),
            ("grade_abs_mean_pct", "Mean |Grade| (%)"),
        ]
        fig, axes = plt.subplots(2, 3, figsize=(13, 7.2))
        axes_flat = axes.ravel()
        y_tot = np.array([r["delta_rpe_trans_m"] for r in rows])
        y_hor = np.array([r["delta_err_horiz_m"] for r in rows])
        y_ver = np.array([r["delta_abs_err_vert_m"] for r in rows])

        for fi, (fkey, flabel) in enumerate(feats):
            ax = axes_flat[fi]
            x = np.array([r[fkey] for r in rows])
            sp = cmp_obj["spearman"]["delta_rpe_trans_m"][fkey]
            ax.axhline(0.0, color="black", lw=0.8, linestyle="--", alpha=0.6)
            ax.scatter(x, y_tot, color="#d62728", s=34, alpha=0.85, label="dRPE total")
            ax.scatter(x, y_hor, color="#1f77b4", s=22, alpha=0.6, marker="^", label="dRPE horiz")
            ax.scatter(x, y_ver, color="#2ca02c", s=22, alpha=0.6, marker="s", label="d|Vert|")
            rho_s = f"{sp['rho']:+.3f}" if sp["rho"] is not None else "N/A"
            p_s = f"{sp['p_value']:.3f}" if sp["p_value"] is not None else "N/A"
            ax.set_title(f"{flabel}\nSpearman rho={rho_s}, p={p_s} (n={sp['n']})", fontsize=9.5)
            ax.set_xlabel(flabel, fontsize=8.5)
            ax.set_ylabel("Cmp - Base Error (m)", fontsize=8.5)
            ax.grid(True, linestyle="--", alpha=0.35)
            if fi == 0:
                ax.legend(fontsize=7.5, loc="best")

        fig.suptitle(
            f"{seq} ({int(cmp_obj['delta_m'])} m segments): "
            f"{cmp_obj['comparison']} minus {cmp_obj['baseline']} vs Motion Features",
            fontsize=11.5,
        )
        fig.tight_layout(rect=[0, 0, 1, 0.95])
        safe_cmp = cmp_obj["comparison"].replace("/", "_").replace(" ", "_")
        p3 = out_dir / f"{seq}_delta{int(cmp_obj['delta_m'])}m_{safe_cmp}_vs_motion.png"
        fig.savefig(p3, dpi=150)
        plt.close(fig)
        plot_paths.append(str(p3))

    return plot_paths


# ---------------------------------------------------------------------------
# CSV / JSON Output Helpers & Step 1 Tree Discovery
# ---------------------------------------------------------------------------

def write_csv(path: pathlib.Path, rows: List[Dict[str, Any]]) -> None:
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def parse_labeled_run(spec: str) -> Tuple[str, pathlib.Path]:
    if "=" in spec:
        label, path_str = spec.split("=", 1)
        return label.strip(), pathlib.Path(path_str.strip())
    p = pathlib.Path(spec.strip())
    return p.name, p


def discover_step1_runs(
    step1_root: pathlib.Path,
    seq: str,
    baseline_config: Optional[str],
    configs: Optional[List[str]],
) -> Tuple[Optional[Tuple[str, pathlib.Path]], List[Tuple[str, pathlib.Path]], Dict[str, List[str]]]:
    """Discover runs under <step1_root>/<config>/<seq>/[rep*]/."""
    if not step1_root.exists():
        raise FileNotFoundError(f"Step1 root not found: {step1_root}")

    if configs:
        cfg_list = list(configs)
    else:
        cfg_list = sorted([p.name for p in step1_root.iterdir() if p.is_dir() and (p / seq).is_dir()])

    if baseline_config and baseline_config not in cfg_list:
        cfg_list = [baseline_config] + cfg_list

    discovered: List[Tuple[str, pathlib.Path]] = []
    config_groups: Dict[str, List[str]] = {}
    baseline_entry: Optional[Tuple[str, pathlib.Path]] = None

    for cfg in cfg_list:
        seq_base = step1_root / cfg / seq
        if not seq_base.is_dir():
            continue
        rep_dirs = sorted([p for p in seq_base.iterdir() if p.is_dir() and p.name.startswith("rep")])
        if rep_dirs:
            for rd in rep_dirs:
                if (rd / "trajectory.tum").exists() or (rd / "trajectory_path.tum").exists():
                    lbl = f"{cfg}/{rd.name}"
                    config_groups.setdefault(cfg, []).append(lbl)
                    if cfg == baseline_config and baseline_entry is None:
                        baseline_entry = (lbl, rd)
                    else:
                        discovered.append((lbl, rd))
        elif (seq_base / "trajectory.tum").exists() or (seq_base / "trajectory_path.tum").exists():
            lbl = cfg
            config_groups.setdefault(cfg, []).append(lbl)
            if cfg == baseline_config and baseline_entry is None:
                baseline_entry = (lbl, seq_base)
            else:
                discovered.append((lbl, seq_base))

    return baseline_entry, discovered, config_groups


def aggregate_rep_groups(
    config_groups: Dict[str, List[str]],
    run_summaries: Dict[str, Dict[str, Any]],
    deltas: List[float],
) -> Dict[str, Any]:
    """Aggregate multi-rep summary metrics (mean +/- std) per config when --step1-root is used."""
    out: Dict[str, Any] = {}
    for cfg, labels in config_groups.items():
        if not labels:
            continue
        apes = [run_summaries[l]["ape_rmse_m"] for l in labels if l in run_summaries]
        entry: Dict[str, Any] = {
            "n_reps": len(apes),
            "reps": labels,
            "ape_rmse_mean_m": round(float(np.mean(apes)), 4) if apes else None,
            "ape_rmse_std_m": round(float(np.std(apes, ddof=1)), 4) if len(apes) > 1 else 0.0,
            "rpe_by_delta": {},
        }
        for d in deltas:
            vals = [
                run_summaries[l]["rpe_by_delta"][str(int(d))]["rpe_trans_rmse_m"]
                for l in labels
                if l in run_summaries and run_summaries[l]["rpe_by_delta"][str(int(d))]["rpe_trans_rmse_m"] is not None
            ]
            entry["rpe_by_delta"][str(int(d))] = {
                "mean_m": round(float(np.mean(vals)), 4) if vals else None,
                "std_m": round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else 0.0,
            }
        out[cfg] = entry
    return out


# ---------------------------------------------------------------------------
# Main CLI
# ---------------------------------------------------------------------------

def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Offline segment-level RPE, motion-feature, correlation, and origin-APE analyzer."
    )
    p.add_argument("--seq", required=True, help="Odyssey sequence name (e.g., Beltway1, ParkingGarage1).")
    p.add_argument(
        "--seq-dir",
        type=pathlib.Path,
        default=None,
        help="Override sequence dataset directory (default: /mnt/sata/datasets/odyssey/<seq>).",
    )
    p.add_argument(
        "--gt-fallback-dir",
        type=pathlib.Path,
        default=DEFAULT_GT_FALLBACK_DIR,
        help="Fallback directory for reconstructed GT files.",
    )
    p.add_argument(
        "--baseline",
        type=str,
        default=None,
        help="Baseline run as 'label=/path/to/run_dir' or '/path/to/run_dir'.",
    )
    p.add_argument(
        "--run",
        action="append",
        default=[],
        help="Comparison run(s) as 'label=/path/to/run_dir' or '/path/to/run_dir' (repeatable).",
    )
    p.add_argument(
        "--step1-root",
        type=pathlib.Path,
        default=None,
        help="Optional Step 1 root (e.g., outputs/step1) to auto-discover <config>/<seq>/rep<k>/.",
    )
    p.add_argument(
        "--baseline-config",
        type=str,
        default=None,
        help="Config name under --step1-root to treat as baseline.",
    )
    p.add_argument(
        "--configs",
        nargs="*",
        default=None,
        help="Config names under --step1-root to include (default: all with <seq>).",
    )
    p.add_argument(
        "--deltas",
        nargs="+",
        type=float,
        default=[50.0, 100.0, 200.0],
        help="Segment lengths in meters (default: 50 100 200).",
    )
    p.add_argument(
        "--quantiles",
        type=int,
        default=None,
        help="Fixed number of quantile bins (default: adaptive 4/3/2 based on segment count).",
    )
    p.add_argument("--accel-thresh", type=float, default=0.8, help="Plot shading threshold for |a_lon| (m/s^2).")
    p.add_argument("--turn-lat-thresh", type=float, default=1.2, help="Plot shading threshold for |a_lat| (m/s^2).")
    p.add_argument("--turn-yaw-thresh", type=float, default=10.0, help="Plot shading threshold for |yaw_rate| (deg/s).")
    p.add_argument(
        "--out-dir",
        type=pathlib.Path,
        default=None,
        help="Output directory for JSON, CSV, and PNGs (default: outputs/analysis/<seq>).",
    )
    p.add_argument("--no-plots", action="store_true", help="Skip PNG plot generation.")
    p.add_argument(
        "--gt-cal",
        choices=["none", "odyssey"],
        default=None,
        help="Extrinsic rotation calibration between est body (L) and GT refsys (G). "
             "Defaults to 'odyssey' for Odyssey sequences and 'none' for Boreas/non-Odyssey.",
    )
    p.add_argument(
        "--verify-official",
        action="store_true",
        help="Verify exact consistency of 100 m RPE against standalone official_metrics_ref formula.",
    )
    return p


def main() -> None:
    args = build_argparser().parse_args()
    seq_dir = args.seq_dir if args.seq_dir is not None else (DEFAULT_DATASET_ROOT / args.seq)
    if not seq_dir.exists():
        raise FileNotFoundError(f"Sequence dataset directory not found: {seq_dir}")

    out_dir = args.out_dir if args.out_dir is not None else (DEFAULT_OUT_DIR / args.seq)
    out_dir.mkdir(parents=True, exist_ok=True)

    run_specs: List[Tuple[str, pathlib.Path]] = []
    baseline_label: Optional[str] = None
    config_groups: Dict[str, List[str]] = {}

    if args.baseline:
        b_lbl, b_path = parse_labeled_run(args.baseline)
        baseline_label = b_lbl
        run_specs.append((b_lbl, b_path))

    for r_spec in args.run:
        run_specs.append(parse_labeled_run(r_spec))

    if args.step1_root is not None:
        s1_base, s1_runs, config_groups = discover_step1_runs(
            args.step1_root, args.seq, args.baseline_config, args.configs
        )
        if s1_base is not None:
            if baseline_label is None:
                baseline_label = s1_base[0]
            run_specs.insert(0, s1_base)
        run_specs.extend(s1_runs)

    if not run_specs:
        raise SystemExit("Error: specify at least one run via --baseline, --run, or --step1-root.")

    is_non_odyssey = _is_non_odyssey(args.seq, seq_dir)
    if args.gt_cal is None:
        gt_cal = "none" if is_non_odyssey else "odyssey"
    else:
        if args.gt_cal == "odyssey" and is_non_odyssey:
            raise SystemExit(
                f"Error: --gt-cal odyssey must not be applied to non-Odyssey dataset "
                f"(seq={args.seq}, seq_dir={seq_dir}); use --gt-cal none."
            )
        gt_cal = args.gt_cal
    dR_cal, gt_cal_sha256 = load_gt_cal(gt_cal, seq=args.seq)

    gt = load_gt_full(seq_dir, gt_fallback_dir=args.gt_fallback_dir)

    runs: List[Dict[str, Any]] = []
    evals_by_label: Dict[str, Dict[float, Dict[str, Any]]] = {}
    run_summaries: Dict[str, Dict[str, Any]] = {}
    verification: Dict[str, Any] = {}

    for lbl, rpath in run_specs:
        run = load_run_aligned(rpath, lbl, gt, dR_cal=dR_cal)
        runs.append(run)
        evals_by_label[lbl] = {}
        rpe_summary_map = {}

        for delta in args.deltas:
            ev = evaluate_segments(run, gt, delta)
            evals_by_label[lbl][delta] = ev
            rpe_summary_map[str(int(delta))] = ev["summary"]

            safe_lbl = lbl.replace("/", "_").replace(" ", "_")
            csv_path = out_dir / f"{args.seq}_{safe_lbl}_segments_{int(delta)}m.csv"
            write_csv(csv_path, ev["segments"])

        if args.verify_official or (100.0 in evals_by_label[lbl]):
            ref_100 = official_rpe_standalone(run["E"], run["G"], delta=100.0)
            tool_100 = (
                evals_by_label[lbl][100.0]["summary"]["rpe_trans_rmse_m"]
                if 100.0 in evals_by_label[lbl]
                else evaluate_segments(run, gt, 100.0)["summary"]["rpe_trans_rmse_m"]
            )
            abs_diff = abs(tool_100 - ref_100)
            verification[lbl] = {
                "tool_rpe_100m": tool_100,
                "official_ref_rpe_100m": ref_100,
                "abs_diff": abs_diff,
                "exact_match": bool(abs_diff < 1e-12),
            }

        st_public = None
        if run["states_info"] is not None:
            st_public = {
                k: v for k, v in run["states_info"].items()
                if k not in ("R_level_est", "ba_norm_at_est", "g_drift_deg_at_est")
            }

        run_summaries[lbl] = {
            "label": lbl,
            "run_dir": run["run_dir"],
            "tum_file": run["tum_file"],
            "n_assoc": run["n_assoc"],
            "n_gt": run["n_gt"],
            "coverage_pct": run["coverage_pct"],
            "dist_m": round(run["dist_m"], 2),
            "ape_rmse_m": round(run["ape_rmse_m"], 4),
            "ape_horiz_rmse_m": round(run["ape_horiz_rmse_m"], 4),
            "ape_vert_rmse_m": round(run["ape_vert_rmse_m"], 4),
            "kitti_pct": round(run["kitti_pct"], 4) if run["kitti_pct"] is not None else None,
            "tilt_err_rms_deg": round(float(np.sqrt(np.mean(run["tilt_err_deg"] ** 2))), 4),
            "tilt_err_max_deg": round(float(np.max(run["tilt_err_deg"])), 4),
            "tilt_abs_rms_deg": (
                round(float(np.sqrt(np.mean(run["tilt_abs_deg"] ** 2))), 4)
                if run["tilt_abs_deg"] is not None else None
            ),
            "states_info": st_public,
            "rpe_by_delta": rpe_summary_map,
        }

    comparisons: List[Dict[str, Any]] = []
    if baseline_label is not None:
        for run in runs:
            lbl = run["label"]
            if lbl == baseline_label:
                continue
            for delta in args.deltas:
                cmp_res = compare_against_baseline(
                    baseline_label,
                    lbl,
                    evals_by_label[baseline_label][delta],
                    evals_by_label[lbl][delta],
                    n_quantiles=args.quantiles,
                )
                comparisons.append(cmp_res)
                safe_lbl = lbl.replace("/", "_").replace(" ", "_")
                safe_base = baseline_label.replace("/", "_").replace(" ", "_")
                csv_cmp = out_dir / f"{args.seq}_cmp_{safe_lbl}_vs_{safe_base}_{int(delta)}m.csv"
                write_csv(csv_cmp, cmp_res["paired_segments"])

    plot_paths: List[str] = []
    if not args.no_plots:
        plot_paths = generate_plots(
            args.seq,
            gt,
            runs,
            evals_by_label,
            comparisons,
            out_dir,
            accel_thresh=args.accel_thresh,
            turn_lat_thresh=args.turn_lat_thresh,
            turn_yaw_thresh=args.turn_yaw_thresh,
        )

    payload: Dict[str, Any] = {
        "seq": args.seq,
        "seq_dir": str(seq_dir),
        "gt_cal": gt_cal,
        "gt_cal_sha256": gt_cal_sha256,
        "gt_summary": {
            "n_gt": gt["n"],
            "duration_s": round(float(gt["t_rel"][-1]), 2),
            "dist_full_m": round(float(gt["dist_full"][-1]), 2),
            "gt_z_span_m": round(float(gt["p_gt_lvl"][:, 2].max() - gt["p_gt_lvl"][:, 2].min()), 3),
            "g_world_gt": [round(float(x), 4) for x in gt["g_world_gt"]],
            "speed_mean_mps": round(float(gt["speed"].mean()), 3),
            "speed_max_mps": round(float(gt["speed"].max()), 3),
            "a_lon_rms_mps2": round(float(np.sqrt(np.mean(gt["a_b"][:, 0] ** 2))), 3),
            "a_lat_rms_mps2": round(float(np.sqrt(np.mean(gt["a_b"][:, 1] ** 2))), 3),
            "yaw_rate_rms_dps": round(float(np.sqrt(np.mean(gt["yaw_rate_dps"] ** 2))), 3),
        },
        "deltas_m": [float(d) for d in args.deltas],
        "baseline": baseline_label,
        "runs": run_summaries,
        "rpe_verification": verification,
        "comparisons": comparisons,
        "step1_config_aggregates": (
            aggregate_rep_groups(config_groups, run_summaries, args.deltas) if config_groups else None
        ),
        "plots": plot_paths,
    }
    json_path = out_dir / f"{args.seq}_segment_analysis.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n")

    print(f"=== Segment Analysis: {args.seq} (GT dist={payload['gt_summary']['dist_full_m']:.1f} m) ===")
    for lbl, rs in run_summaries.items():
        rpe_str = ", ".join(
            f"{int(d)}m={rs['rpe_by_delta'][str(int(d))]['rpe_trans_rmse_m']:.4f}m"
            for d in args.deltas
            if rs["rpe_by_delta"][str(int(d))]["rpe_trans_rmse_m"] is not None
        )
        print(
            f"  [{lbl}] APE={rs['ape_rmse_m']:.4f}m (H={rs['ape_horiz_rmse_m']:.4f}, V={rs['ape_vert_rmse_m']:.4f}) | "
            f"RPE: {rpe_str} | KITTI={rs['kitti_pct']:.3f}%"
        )
    if verification:
        print("--- 100 m RPE Verification vs official_metrics_ref ---")
        for lbl, v in verification.items():
            print(
                f"  [{lbl}] tool={v['tool_rpe_100m']:.12f} ref={v['official_ref_rpe_100m']:.12f} "
                f"diff={v['abs_diff']:.3e} match={v['exact_match']}"
            )
    if comparisons:
        print("--- Baseline Comparisons ---")
        for c in comparisons:
            sm = c["summary"]
            if sm["n_paired"] == 0:
                continue
            h_sh = f"{sm['delta_mse_horiz_share']:.2f}" if sm["delta_mse_horiz_share"] is not None else "N/A"
            v_sh = f"{sm['delta_mse_vert_share']:.2f}" if sm["delta_mse_vert_share"] is not None else "N/A"
            print(
                f"  [{c['comparison']} vs {c['baseline']} @ {int(c['delta_m'])}m, n={sm['n_paired']}] "
                f"RMSE {sm['base_rpe_rmse_m']:.4f}->{sm['cmp_rpe_rmse_m']:.4f} "
                f"(delta={sm['delta_rpe_rmse_m']:+.4f}m, worse={sm['pct_segments_worse']}%, "
                f"dMSE_H_share={h_sh}, dMSE_V_share={v_sh})"
            )
    print(f"Outputs written to: {out_dir}")


if __name__ == "__main__":
    main()
