"""Shared utilities for E4 offline evaluation scripts (scripts/e4/).

All offline runs strictly call the incremental API of `scripts/gauge/observer_core.py`:
  obs = Observer(cfg)
  obs.push_imu(t, acc, gyr)
  obs.push_pose(t, R_IM, p_IM)

Verified states.csv columns (no header, 110 columns):
  - col 1:     lidar_end_time (s)  [verified against trajectory.tum col 0]
  - cols 35:38: p_IM (m)           [verified against trajectory.tum cols 1:4]
  - cols 38:42: q_IM (xyzw)        [verified against trajectory.tum cols 4:8]

Verified m300/imu.txt columns (space-separated, 20 columns):
  - col 0:      timestamp (ns) -> * 1e-9 for seconds
  - cols 8:11:  angular velocity gyr (rad/s)
  - cols 14:17: linear acceleration acc (m/s^2)
"""

from __future__ import annotations

import pathlib
import sys
from typing import Any, List, Optional, Tuple
import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/gauge")

from eval_odyssey import associate, load_gt_leveled, load_states_csv_safe, quat_xyzw_to_R
from observer_core import Estimate, Observer, ObserverConfig, u_to_theta

# Locked Delta_R_cal from experiments/e5-insertion-hook/prelock/CAL_APPEND.md
# Maps GT body frame (refsys) vectors to LiDAR/IMU frame (Ouster/m300): v^L = DELTA_R_CAL @ v^G
DELTA_R_CAL = np.array([
    [0.999949778437848, -0.008477440277261, -0.005345428743046],
    [0.008466900377659,  0.999962172413206, -0.001991316313476],
    [0.005362107803497,  0.001945957093817,  0.999983730393096],
], dtype=np.float64)

# Odyssey m300 is pre-transformed to Ouster origin (extrinsic_R = I_3, extrinsic_T = 0)
EXTRINSIC_R_IL = np.eye(3, dtype=np.float64)

DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
E3_C0_ROOT = pathlib.Path("/project/outputs/e3/C0")
OUT_E4_ROOT = pathlib.Path("/project/outputs/e4")


def load_states_poses(states_csv: pathlib.Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load (t, R_IM, p_IM) from FAST-LIO2 states.csv (cols 1, 35:38, 38:42)."""
    st = load_states_csv_safe(states_csv)
    if st is None or len(st) == 0:
        raise RuntimeError(f"Failed to load valid rows from {states_csv}")
    t = st[:, 1].astype(np.float64)
    p = st[:, 35:38].astype(np.float64)
    q = st[:, 38:42].astype(np.float64)
    R = quat_xyzw_to_R(q)
    # Ensure strictly increasing timestamps
    keep = np.concatenate([[True], np.diff(t) > 0.0])
    return t[keep], R[keep], p[keep]


def load_m300_imu(seq: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load (t_s, acc, gyr) from Odyssey m300/imu.txt."""
    imu_path = DATASET_ROOT / seq / "m300/imu.txt"
    data = np.loadtxt(imu_path, dtype=np.float64)
    t = data[:, 0] * 1e-9
    gyr = data[:, 8:11]
    acc = data[:, 14:17]
    return t, acc, gyr


def run_observer_offline(
    imu_t: np.ndarray,
    imu_acc: np.ndarray,
    imu_gyr: np.ndarray,
    pose_t: np.ndarray,
    pose_R: np.ndarray,
    pose_p: np.ndarray,
    cfg: Optional[Any] = None,
) -> List[Estimate]:
    """Drive Observer purely via incremental push_imu / push_pose calls."""
    obs = Observer(cfg)
    ests: List[Estimate] = []
    n_imu = len(imu_t)
    imu_ptr = 0
    # Skip IMU samples far before first pose (keep 1 s margin)
    if len(pose_t) > 0:
        imu_ptr = max(0, int(np.searchsorted(imu_t, pose_t[0] - 1.0, side="left")))

    for k in range(len(pose_t)):
        tk = float(pose_t[k])
        while imu_ptr < n_imu and imu_t[imu_ptr] <= tk + 1e-12:
            obs.push_imu(float(imu_t[imu_ptr]), imu_acc[imu_ptr], imu_gyr[imu_ptr])
            imu_ptr += 1
        est = obs.push_pose(tk, pose_R[k], pose_p[k])
        if est is not None:
            ests.append(est)
    return ests


def compute_theta_true_series(
    seq: str,
    pose_t: np.ndarray,
    pose_R_IM: np.ndarray,
    R_IL: np.ndarray = EXTRINSIC_R_IL,
    delta_R_cal: np.ndarray = DELTA_R_CAL,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute oracle_gt absolute u^M_k and theta_true_k at associated pose frames.

    Formula (INTERFACE_E4E5.md §2):
      u^M_k = R_hat_ML,k @ Delta_R_cal @ R_gt,k^T @ e_z
      theta_true_k = (u^M_y, -u^M_x)
    where R_hat_ML,k = R_hat_MI,k @ R_IL.

    Returns (assoc_pose_idx, assoc_t, theta_true (M, 2)).
    """
    sd = DATASET_ROOT / seq
    gt_t, _p_gt, _R_gt, _p_lvl, R_lvl, _R_level, _g_w = load_gt_leveled(sd)
    ie, ig = associate(pose_t, gt_t, max_dt=0.05)
    e_z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    u_M = np.zeros((len(ie), 3), dtype=np.float64)
    th = np.zeros((len(ie), 2), dtype=np.float64)
    for m in range(len(ie)):
        R_ML = pose_R_IM[ie[m]] @ R_IL
        u = R_ML @ delta_R_cal @ (R_lvl[ig[m]].T @ e_z)
        u /= np.linalg.norm(u)
        u_M[m] = u
        th[m] = u_to_theta(u)
    return ie, pose_t[ie], th
