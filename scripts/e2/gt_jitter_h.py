#!/usr/bin/env python3
"""Independent GT-vs-Gyro relative rotation jitter extractor (Hydrogen).

Reads refsys IMU (200 Hz) and LiDAR GT poses (10 Hz), estimates gyro bias from
stationary segments, calibrates R_lg (gyro -> LiDAR) via Kabsch on rotation
vectors (|omega| > 2 deg/s), searches gyro time offset in [-20, +20] ms
(1 ms step) minimizing residual RMS, and writes per-frame residual CSV and
calibration metadata JSON.
"""

import argparse
import csv
import json
import math
import pathlib
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np


JUMP_FRAMES: Dict[str, int] = {
    "Beltway1": 439,        # 438 -> 439 (0-based)
    "ParkingGarage1": 486,  # 485 -> 486 (0-based)
}


def exp_so3(w: np.ndarray) -> np.ndarray:
    """Exponential map so(3) -> SO(3) for a single 3-vector."""
    ang = float(np.linalg.norm(w))
    K = np.array([
        [0.0, -w[2], w[1]],
        [w[2], 0.0, -w[0]],
        [-w[1], w[0], 0.0],
    ], dtype=np.float64)
    if ang < 1e-9:
        return np.eye(3, dtype=np.float64) + K + 0.5 * (K @ K)
    axis = w / ang
    Ka = np.array([
        [0.0, -axis[2], axis[1]],
        [axis[2], 0.0, -axis[0]],
        [-axis[1], axis[0], 0.0],
    ], dtype=np.float64)
    return np.eye(3, dtype=np.float64) + math.sin(ang) * Ka + (1.0 - math.cos(ang)) * (Ka @ Ka)


def exp_so3_batch(W: np.ndarray) -> np.ndarray:
    """Vectorized exponential map so(3) -> SO(3) for array of shape (N, 3)."""
    N = W.shape[0]
    if N == 0:
        return np.empty((0, 3, 3), dtype=np.float64)
    ang = np.linalg.norm(W, axis=-1)
    K = np.zeros((N, 3, 3), dtype=np.float64)
    K[:, 0, 1] = -W[:, 2]
    K[:, 0, 2] = W[:, 1]
    K[:, 1, 0] = W[:, 2]
    K[:, 1, 2] = -W[:, 0]
    K[:, 2, 0] = -W[:, 1]
    K[:, 2, 1] = W[:, 0]
    K2 = np.einsum("nij,njk->nik", K, K)

    small = ang < 1e-7
    safe_ang = np.where(small, 1.0, ang)
    a = np.where(small, 1.0 - (ang ** 2) / 6.0, np.sin(safe_ang) / safe_ang)
    b = np.where(small, 0.5 - (ang ** 2) / 24.0, (1.0 - np.cos(safe_ang)) / (safe_ang ** 2))
    eye = np.broadcast_to(np.eye(3, dtype=np.float64), (N, 3, 3)).copy()
    return eye + a[:, None, None] * K + b[:, None, None] * K2


def log_so3_batch(R: np.ndarray) -> np.ndarray:
    """Log map SO(3) -> R^3 for array of shape (N, 3, 3)."""
    tr = R[:, 0, 0] + R[:, 1, 1] + R[:, 2, 2]
    cos_th = np.clip((tr - 1.0) * 0.5, -1.0, 1.0)
    th = np.arccos(cos_th)
    vee = np.stack([
        R[:, 2, 1] - R[:, 1, 2],
        R[:, 0, 2] - R[:, 2, 0],
        R[:, 1, 0] - R[:, 0, 1],
    ], axis=-1) * 0.5
    sin_th = np.sin(th)
    scale = np.where(th < 1e-7, 1.0, th / np.where(np.abs(sin_th) < 1e-12, 1.0, sin_th))
    return vee * scale[:, None]


def rot_angle_deg(R: np.ndarray) -> float:
    """Return rotation angle of a 3x3 SO(3) matrix in degrees."""
    cos_th = float(np.clip((np.trace(R) - 1.0) * 0.5, -1.0, 1.0))
    return float(np.degrees(np.arccos(cos_th)))


def load_imu_txt(path: pathlib.Path) -> Dict[str, np.ndarray]:
    """Load Odyssey refsys/imu.txt preserving int64 nanosecond timestamps."""
    ts_ns = []
    gyr = []
    with open(path, "r") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 17:
                continue
            ts_ns.append(int(parts[0]))
            gyr.append((float(parts[8]), float(parts[9]), float(parts[10])))
    return {
        "ts_ns": np.asarray(ts_ns, dtype=np.int64),
        "gyr": np.asarray(gyr, dtype=np.float64),
    }


def load_gt_poses(seq_dir: pathlib.Path) -> Dict[str, np.ndarray]:
    """Load LiDAR timestamps (ns) and 3x4 GT poses."""
    ts_ns = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
    gt_raw = np.loadtxt(seq_dir / "refsys/lidar_poses_ref.txt", dtype=np.float64)
    T_gt = gt_raw.reshape(-1, 3, 4)
    R_gt = T_gt[:, :, :3]
    p_gt = T_gt[:, :, 3]
    t_s = (ts_ns - ts_ns[0]).astype(np.float64) * 1e-9
    v_w = np.gradient(p_gt, t_s, axis=0)
    speed = np.linalg.norm(v_w, axis=1)
    return {
        "ts_ns": ts_ns,
        "R_gt": R_gt,
        "p_gt": p_gt,
        "speed": speed,
    }


def estimate_gyro_bias_stationary(
    t_imu: np.ndarray,
    gyr: np.ndarray,
    t_gt: np.ndarray,
    speed_gt: np.ndarray,
    speed_thresh_mps: float = 0.05,
    gyr_thresh_rad_s: float = 0.02,
) -> Tuple[np.ndarray, int]:
    """Estimate constant gyro bias from stationary segments across the full sequence."""
    speed_at_imu = np.interp(t_imu, t_gt, speed_gt)
    gyr_norm = np.linalg.norm(gyr, axis=1)
    stat_mask = (speed_at_imu < speed_thresh_mps) & (gyr_norm < gyr_thresh_rad_s)
    n_stat = int(np.sum(stat_mask))
    if n_stat == 0:
        return np.zeros(3, dtype=np.float64), 0
    return gyr[stat_mask].mean(axis=0), n_stat


def integrate_gyro_intervals(
    t_imu: np.ndarray,
    gyr_corr: np.ndarray,
    t_gt: np.ndarray,
) -> np.ndarray:
    """Integrate corrected gyro over each [t_gt[k-1], t_gt[k]] via trapezoidal + exp_so3."""
    n_pairs = len(t_gt) - 1
    dR_out = np.empty((n_pairs, 3, 3), dtype=np.float64)

    # Pre-interpolate gyro at all GT timestamps
    wx_gt = np.interp(t_gt, t_imu, gyr_corr[:, 0])
    wy_gt = np.interp(t_gt, t_imu, gyr_corr[:, 1])
    wz_gt = np.interp(t_gt, t_imu, gyr_corr[:, 2])
    w_gt = np.stack([wx_gt, wy_gt, wz_gt], axis=-1)

    i_starts = np.searchsorted(t_imu, t_gt[:-1], side="right")
    i_ends = np.searchsorted(t_imu, t_gt[1:], side="left")

    for k in range(n_pairs):
        a = t_gt[k]
        b = t_gt[k + 1]
        i0 = int(i_starts[k])
        i1 = int(i_ends[k])
        if i1 > i0:
            t_seg = np.concatenate(([a], t_imu[i0:i1], [b]))
            w_seg = np.vstack((w_gt[k][None, :], gyr_corr[i0:i1], w_gt[k + 1][None, :]))
        else:
            t_seg = np.array([a, b], dtype=np.float64)
            w_seg = np.vstack((w_gt[k][None, :], w_gt[k + 1][None, :]))

        dt = np.diff(t_seg)
        w_mid = 0.5 * (w_seg[:-1] + w_seg[1:])
        dR_subs = exp_so3_batch(w_mid * dt[:, None])

        R_acc = np.eye(3, dtype=np.float64)
        for m in range(dR_subs.shape[0]):
            R_acc = R_acc @ dR_subs[m]
        dR_out[k] = R_acc

    return dR_out


def kabsch_so3(u_lidar: np.ndarray, v_gyro: np.ndarray) -> np.ndarray:
    """Solve min_{R in SO(3)} sum || u_i - R v_i ||^2 via SVD."""
    H = u_lidar.T @ v_gyro
    U, _, Vt = np.linalg.svd(H)
    d = 1.0 if np.linalg.det(U @ Vt) >= 0.0 else -1.0
    return U @ np.diag([1.0, 1.0, d]) @ Vt


def compute_residuals(
    R_lg: np.ndarray,
    dR_gyro: np.ndarray,
    dR_gt: np.ndarray,
) -> np.ndarray:
    """Compute r_k = log( (R_lg dR_gyro R_lg^T)^T dR_gt )."""
    dR_gyro_lidar = np.einsum("ij,njk,lk->nil", R_lg, dR_gyro, R_lg)
    dR_err = np.einsum("nji,njk->nik", dR_gyro_lidar, dR_gt)
    return log_so3_batch(dR_err)


def run_calibration_and_residuals(
    ts_gt_ns: np.ndarray,
    R_gt: np.ndarray,
    speed_gt: np.ndarray,
    ts_imu_ns: np.ndarray,
    gyr_raw: np.ndarray,
    jump_frame_idx: Optional[int] = None,
    min_omega_deg_s: float = 2.0,
    offset_range_ms: int = 20,
) -> Tuple[Dict, List[Dict]]:
    """Run full pipeline: bias, time-offset search, R_lg Kabsch, residual sequence."""
    t0_ns = int(min(ts_gt_ns[0], ts_imu_ns[0]))
    t_gt = (ts_gt_ns - t0_ns).astype(np.float64) * 1e-9
    t_imu = (ts_imu_ns - t0_ns).astype(np.float64) * 1e-9

    b_gyro, n_stat = estimate_gyro_bias_stationary(t_imu, gyr_raw, t_gt, speed_gt)
    gyr_corr = gyr_raw - b_gyro[None, :]

    dR_gt = np.einsum("nji,njk->nik", R_gt[:-1], R_gt[1:])
    rotvec_gt = log_so3_batch(dR_gt)
    dt_gt = np.diff(t_gt)
    omega_gt_norm = np.linalg.norm(rotvec_gt, axis=1) / np.maximum(dt_gt, 1e-9)

    min_omega_rad_s = math.radians(min_omega_deg_s)
    kabsch_mask = omega_gt_norm > min_omega_rad_s
    if int(np.sum(kabsch_mask)) < 3:
        raise RuntimeError("Insufficient frames with |omega| > 2 deg/s for Kabsch.")

    curve: List[Dict[str, float]] = []
    best_offset_ms = 0
    best_rms = float("inf")
    best_R_lg = np.eye(3, dtype=np.float64)
    best_res = None

    for offset_ms in range(-offset_range_ms, offset_range_ms + 1):
        t_imu_shifted = t_imu + (offset_ms * 1e-3)
        dR_gyro = integrate_gyro_intervals(t_imu_shifted, gyr_corr, t_gt)
        rotvec_gyro = log_so3_batch(dR_gyro)
        R_lg = kabsch_so3(rotvec_gt[kabsch_mask], rotvec_gyro[kabsch_mask])
        res = compute_residuals(R_lg, dR_gyro, dR_gt)
        rms_rad = float(np.sqrt(np.mean(np.sum(res ** 2, axis=1))))
        curve.append({
            "offset_ms": int(offset_ms),
            "rms_rad": rms_rad,
            "R_lg_angle_deg": rot_angle_deg(R_lg),
        })
        if rms_rad < best_rms:
            best_rms = rms_rad
            best_offset_ms = int(offset_ms)
            best_R_lg = R_lg
            best_res = res

    assert best_res is not None
    rows: List[Dict] = []
    n_pairs = len(ts_gt_ns) - 1
    for idx in range(n_pairs):
        frame_idx = idx + 1
        near_jump = 0
        if jump_frame_idx is not None and abs(frame_idx - jump_frame_idx) <= 2:
            near_jump = 1
        rows.append({
            "frame_idx": frame_idx,
            "ts_ns": int(ts_gt_ns[frame_idx]),
            "r_x": float(best_res[idx, 0]),
            "r_y": float(best_res[idx, 1]),
            "r_z": float(best_res[idx, 2]),
            "omega_norm": float(omega_gt_norm[idx]),
            "speed_mps": float(speed_gt[frame_idx]),
            "near_jump": near_jump,
        })

    meta = {
        "bias_method": "stationary_segment_mean",
        "stationary_sample_count": n_stat,
        "gyro_bias_rad_s": [float(x) for x in b_gyro],
        "kabsch_min_omega_deg_s": float(min_omega_deg_s),
        "kabsch_frame_count": int(np.sum(kabsch_mask)),
        "R_lg": [[float(v) for v in row] for row in best_R_lg],
        "R_lg_angle_deg": rot_angle_deg(best_R_lg),
        "R_lg_angle_rad": float(math.radians(rot_angle_deg(best_R_lg))),
        "time_offset_ms": best_offset_ms,
        "time_offset_convention": "t_imu_aligned = t_imu + time_offset_ms * 1e-3",
        "time_offset_rms_rad": best_rms,
        "time_offset_curve": curve,
        "jump_frame_idx": jump_frame_idx,
        "total_pairs": n_pairs,
    }
    return meta, rows


def run_self_test() -> None:
    """Verify pipeline on synthetic data with known R_lg (0.4 deg) and constant bias."""
    dt_imu = 0.005  # 200 Hz
    dt_gt = 0.1     # 10 Hz
    t_total = 40.0
    n_imu = int(round(t_total / dt_imu)) + 1
    n_gt = int(round(t_total / dt_gt)) + 1

    t_imu = np.arange(n_imu, dtype=np.float64) * dt_imu
    t_gt = np.arange(n_gt, dtype=np.float64) * dt_gt
    t0_ns = 1_700_000_000_000_000_000
    ts_imu_ns = t0_ns + np.round(t_imu * 1e9).astype(np.int64)
    ts_gt_ns = t0_ns + np.round(t_gt * 1e9).astype(np.int64)

    # Known 0.4 deg R_lg
    axis = np.array([1.0, -2.0, 3.0], dtype=np.float64)
    axis /= np.linalg.norm(axis)
    ang_true_rad = math.radians(0.4)
    R_lg_true = exp_so3(axis * ang_true_rad)
    bias_true = np.array([0.0025, -0.0018, 0.0012], dtype=np.float64)

    # Smooth angular velocity in LiDAR frame: 0 for first 10 s (stationary), then multi-axis rotation
    def omega_lidar_fn(t: np.ndarray) -> np.ndarray:
        w = np.zeros((len(t), 3), dtype=np.float64)
        m = t >= 10.0
        tm = t[m] - 10.0
        # Smooth ramp-up over first 2 s to avoid discontinuity
        ramp = np.clip(tm / 2.0, 0.0, 1.0)
        w[m, 0] = ramp * 0.25 * np.sin(0.35 * tm)
        w[m, 1] = ramp * 0.20 * np.cos(0.28 * tm)
        w[m, 2] = ramp * 0.30 * np.sin(0.21 * tm + 0.5)
        return w

    # Integrate true LiDAR orientation at fine resolution (200 Hz)
    w_lidar_imu = omega_lidar_fn(t_imu)
    R_gt_fine = np.empty((n_imu, 3, 3), dtype=np.float64)
    R_gt_fine[0] = np.eye(3, dtype=np.float64)
    w_mid = 0.5 * (w_lidar_imu[:-1] + w_lidar_imu[1:])
    dR_fine = exp_so3_batch(w_mid * dt_imu)
    for i in range(n_imu - 1):
        R_gt_fine[i + 1] = R_gt_fine[i] @ dR_fine[i]

    gt_indices = np.round(t_gt / dt_imu).astype(int)
    R_gt = R_gt_fine[gt_indices]
    speed_gt = np.where(t_gt < 10.0, 0.0, 2.0)

    # True gyro measurements: w_gyro = R_lg_true^T @ w_lidar + bias_true
    gyr_raw = (R_lg_true.T @ w_lidar_imu.T).T + bias_true[None, :]

    meta, rows = run_calibration_and_residuals(
        ts_gt_ns=ts_gt_ns,
        R_gt=R_gt,
        speed_gt=speed_gt,
        ts_imu_ns=ts_imu_ns,
        gyr_raw=gyr_raw,
        jump_frame_idx=None,
    )

    R_lg_est = np.asarray(meta["R_lg"], dtype=np.float64)
    R_err_deg = rot_angle_deg(R_lg_true.T @ R_lg_est)
    max_res_rad = max(
        math.sqrt(r["r_x"] ** 2 + r["r_y"] ** 2 + r["r_z"] ** 2)
        for r in rows
    )
    bias_err = float(np.linalg.norm(np.asarray(meta["gyro_bias_rad_s"]) - bias_true))

    print(
        f"[SELF-TEST] R_lg_true=0.400000 deg, R_lg_est={meta['R_lg_angle_deg']:.6f} deg, "
        f"R_err={R_err_deg:.3e} deg, time_offset={meta['time_offset_ms']} ms, "
        f"bias_err={bias_err:.3e} rad/s, max_res={max_res_rad:.3e} rad"
    )

    assert meta["time_offset_ms"] == 0, f"Expected 0 ms offset, got {meta['time_offset_ms']}"
    assert R_err_deg < 1e-4, f"R_lg recovery error too large: {R_err_deg} deg"
    assert max_res_rad < 1e-6, f"Residual too large: {max_res_rad} rad"
    print("[SELF-TEST] PASSED")


def process_sequence(seq: str, dataset_root: pathlib.Path, out_root: pathlib.Path) -> None:
    seq_dir = dataset_root / seq
    out_dir = out_root / seq
    out_dir.mkdir(parents=True, exist_ok=True)

    imu = load_imu_txt(seq_dir / "refsys/imu.txt")
    gt = load_gt_poses(seq_dir)
    jump_idx = JUMP_FRAMES.get(seq)

    meta, rows = run_calibration_and_residuals(
        ts_gt_ns=gt["ts_ns"],
        R_gt=gt["R_gt"],
        speed_gt=gt["speed"],
        ts_imu_ns=imu["ts_ns"],
        gyr_raw=imu["gyr"],
        jump_frame_idx=jump_idx,
    )
    meta["sequence"] = seq

    csv_path = out_dir / "gt_jitter_hydrogen.csv"
    fieldnames = [
        "frame_idx",
        "ts_ns",
        "r_x",
        "r_y",
        "r_z",
        "omega_norm",
        "speed_mps",
        "near_jump",
    ]
    with open(csv_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    meta_path = out_dir / "gt_jitter_hydrogen_meta.json"
    with open(meta_path, "w") as fh:
        json.dump(meta, fh, indent=2)

    print(
        f"[{seq}] R_lg_angle={meta['R_lg_angle_deg']:.6f} deg, "
        f"time_offset={meta['time_offset_ms']} ms, "
        f"rms={meta['time_offset_rms_rad']:.6e} rad, "
        f"stat_samples={meta['stationary_sample_count']}, "
        f"kabsch_frames={meta['kabsch_frame_count']}, "
        f"wrote {csv_path} ({len(rows)} rows) and {meta_path}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="GT vs refsys gyro jitter extractor (Hydrogen).")
    parser.add_argument("--self-test", action="store_true", help="Run synthetic self-test.")
    parser.add_argument("--seq", nargs="+", default=["Beltway1", "ParkingGarage1"], help="Sequences to process.")
    parser.add_argument("--dataset-root", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    parser.add_argument("--out-root", type=pathlib.Path, default=pathlib.Path("/project/outputs/e2"))
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return 0

    for seq in args.seq:
        if seq not in ("Beltway1", "ParkingGarage1"):
            raise ValueError(f"Unsupported sequence: {seq}")
        process_sequence(seq, args.dataset_root, args.out_root)
    return 0


if __name__ == "__main__":
    sys.exit(main())
