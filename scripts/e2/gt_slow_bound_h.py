#!/usr/bin/env python3
"""GT slow-varying attitude error upper bound & static leveling sequence extractor (Hydrogen).

Reuses calibration & SO(3) utilities from gt_jitter_h.py without modifying it.
Outputs:
  1) /project/outputs/e2/<seq>/gt_slow_bound_h.csv
  2) /project/outputs/e2/<seq>/gt_static_level_h.csv
  3) /project/outputs/e2/<seq>/gt_slow_bound_h_meta.json
"""

import argparse
import csv
import json
import math
import pathlib
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import gt_jitter_h as gj


TAUS_FRAMES: Tuple[int, ...] = (1, 5, 10, 20, 50, 100, 200, 300)

# 0-based frame pair (prev, next) across which GT has a known jump
JUMP_PAIR: Dict[str, Tuple[int, int]] = {
    "Beltway1": (438, 439),
    "ParkingGarage1": (485, 486),
}


def load_refsys_imu_full(path: pathlib.Path) -> Dict[str, np.ndarray]:
    """Load Odyssey refsys/imu.txt with timestamps (ns), gyro (rad/s), and acc (m/s^2)."""
    ts_ns = []
    gyr = []
    acc = []
    with open(path, "r") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 17:
                continue
            ts_ns.append(int(parts[0]))
            gyr.append((float(parts[8]), float(parts[9]), float(parts[10])))
            acc.append((float(parts[14]), float(parts[15]), float(parts[16])))
    return {
        "ts_ns": np.asarray(ts_ns, dtype=np.int64),
        "gyr": np.asarray(gyr, dtype=np.float64),
        "acc": np.asarray(acc, dtype=np.float64),
    }


def align_vec_to_z(v: np.ndarray) -> np.ndarray:
    """Rotation matrix R such that R @ (v / ||v||) = [0, 0, 1]^T (matches roll_mode_check.py)."""
    u = v / np.linalg.norm(v)
    z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    c = float(np.clip(np.dot(u, z), -1.0, 1.0))
    if c > 1.0 - 1e-12:
        return np.eye(3, dtype=np.float64)
    if c < -1.0 + 1e-12:
        return np.diag([1.0, -1.0, -1.0])
    axis = np.cross(u, z)
    s = float(np.linalg.norm(axis))
    axis /= s
    K = np.array([
        [0.0, -axis[2], axis[1]],
        [axis[2], 0.0, -axis[0]],
        [-axis[1], axis[0], 0.0],
    ], dtype=np.float64)
    return np.eye(3, dtype=np.float64) + K * s + (K @ K) * (1.0 - c)


def compute_gt_level_matrix(
    ts_gt_ns: np.ndarray,
    R_gt: np.ndarray,
    p_gt: np.ndarray,
    ts_imu_ns: np.ndarray,
    acc_imu: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute R_level_gt and g_world_gt using the exact method of load_gt_leveled in roll_mode_check.py."""
    ts = ts_gt_ns.astype(np.float64) * 1e-9
    ref_t = ts_imu_ns.astype(np.float64) * 1e-9
    v_gt_w = np.gradient(p_gt, ts, axis=0)
    a_gt_w = np.gradient(v_gt_w, ts, axis=0)
    idx = np.clip(np.searchsorted(ref_t, ts), 0, len(ref_t) - 1)
    g_world_gt = (np.einsum("nij,nj->ni", R_gt, acc_imu[idx]) - a_gt_w).mean(axis=0)
    R_level_gt = align_vec_to_z(g_world_gt)
    return R_level_gt, g_world_gt


def compose_step_rotations(dR_1: np.ndarray, tau: int) -> np.ndarray:
    """Compose tau consecutive 1-step relative rotations: dR_1[k] @ ... @ dR_1[k + tau - 1]."""
    n_out = len(dR_1) + 1 - tau
    if n_out <= 0:
        return np.empty((0, 3, 3), dtype=np.float64)
    if tau == 1:
        return dR_1.copy()

    # Binary lifting over step rotations for O(N log tau) exact forward products
    res = np.broadcast_to(np.eye(3, dtype=np.float64), (n_out, 3, 3)).copy()
    power = dR_1
    step = 1
    rem = tau
    offset = 0
    while rem > 0:
        if rem & 1:
            res = np.einsum("nij,njk->nik", res, power[offset : offset + n_out])
            offset += step
        rem >>= 1
        if rem > 0:
            power = np.einsum("nij,njk->nik", power[:-step], power[step:])
            step <<= 1
    return res


def mean_so3(R_seq: np.ndarray, n_iter: int = 3) -> np.ndarray:
    """Fréchet/Karcher mean on SO(3) for a sequence of rotation matrices."""
    R_mean = R_seq[0].copy()
    for _ in range(n_iter):
        rel = np.einsum("ji,njk->nik", R_mean, R_seq)
        delta = gj.log_so3_batch(rel).mean(axis=0)
        R_mean = R_mean @ gj.exp_so3(delta)
    return R_mean


def up_vec_to_rp_deg(u: np.ndarray) -> Tuple[float, float]:
    """Extract roll and pitch (deg) from body-frame gravity-up unit vector (matches rot_to_rpy_deg)."""
    u_n = u / np.linalg.norm(u)
    roll_deg = math.degrees(math.atan2(float(u_n[1]), float(u_n[2])))
    pitch_deg = math.degrees(math.asin(float(np.clip(-u_n[0], -1.0, 1.0))))
    return roll_deg, pitch_deg


def wrap_deg_180(deg: float) -> float:
    return (deg + 180.0) % 360.0 - 180.0


def find_stationary_segments(
    t_gt: np.ndarray,
    speed_gt: np.ndarray,
    t_imu: np.ndarray,
    gyr_imu: np.ndarray,
    speed_thresh_mps: float = 0.05,
    gyr_thresh_rad_s: float = 0.02,
    min_duration_s: float = 2.0,
) -> List[Tuple[int, int, float]]:
    """Find contiguous stationary segments [start_frame, end_frame] (inclusive) with duration >= 2 s."""
    idx = np.clip(np.searchsorted(t_imu, t_gt), 0, len(t_imu) - 1)
    gyr_norm_gt = np.linalg.norm(gyr_imu[idx], axis=1)
    mask = (speed_gt < speed_thresh_mps) & (gyr_norm_gt < gyr_thresh_rad_s)

    segments: List[Tuple[int, int, float]] = []
    n = len(mask)
    i = 0
    while i < n:
        if mask[i]:
            j = i
            while j < n and mask[j]:
                j += 1
            dur = float(t_gt[j - 1] - t_gt[i])
            if dur >= min_duration_s:
                segments.append((i, j - 1, dur))
            i = j
        else:
            i += 1
    return segments


def compute_multi_lag_residuals(
    R_gt: np.ndarray,
    speed_gt: np.ndarray,
    dR_gyro_1: np.ndarray,
    R_lg: np.ndarray,
    taus: Tuple[int, ...],
    jump_pair: Optional[Tuple[int, int]] = None,
) -> List[Dict]:
    """Compute multi-lag residuals r_tau(k) = log( (R_lg dR_gyro R_lg^T)^T dR_gt ) for each tau."""
    n_frames = len(R_gt)
    rows: List[Dict] = []
    for tau in taus:
        if tau >= n_frames:
            continue
        dR_gt_tau = np.einsum("nji,njk->nik", R_gt[:-tau], R_gt[tau:])
        dR_gyro_tau = compose_step_rotations(dR_gyro_1, tau)
        res = gj.compute_residuals(R_lg, dR_gyro_tau, dR_gt_tau)
        n_k = len(res)
        for k in range(n_k):
            crosses = 0
            if jump_pair is not None:
                jp0, jp1 = jump_pair
                if k <= jp0 and (k + tau) >= jp1:
                    crosses = 1
            rows.append({
                "tau_frames": int(tau),
                "frame_idx": int(k),
                "r_x": float(res[k, 0]),
                "r_y": float(res[k, 1]),
                "r_z": float(res[k, 2]),
                "crosses_jump": crosses,
                "speed_mps": float(speed_gt[k]),
            })
    return rows


def compute_static_leveling(
    t_gt: np.ndarray,
    R_gt: np.ndarray,
    speed_gt: np.ndarray,
    t_imu_aligned: np.ndarray,
    gyr_imu: np.ndarray,
    acc_imu: np.ndarray,
    R_level_gt: np.ndarray,
    R_lg: np.ndarray,
) -> List[Dict]:
    """Compare refsys acc up-direction vs leveled GT up-direction (via R_lg^T) on stationary segments."""
    segments = find_stationary_segments(t_gt, speed_gt, t_imu_aligned, gyr_imu)
    R_gt_lvl = np.einsum("ij,njk->nik", R_level_gt, R_gt)
    z_world = np.array([0.0, 0.0, 1.0], dtype=np.float64)

    rows: List[Dict] = []
    for seg_idx, (f0, f1, dur) in enumerate(segments):
        im_mask = (t_imu_aligned >= t_gt[f0]) & (t_imu_aligned <= t_gt[f1])
        if not np.any(im_mask):
            continue
        acc_mean = acc_imu[im_mask].mean(axis=0)
        u_acc_imu = acc_mean / np.linalg.norm(acc_mean)

        R_lvl_mean = mean_so3(R_gt_lvl[f0 : f1 + 1])
        u_gt_lidar = R_lvl_mean.T @ z_world
        u_gt_imu = R_lg.T @ u_gt_lidar
        u_gt_imu = u_gt_imu / np.linalg.norm(u_gt_imu)

        roll_acc, pitch_acc = up_vec_to_rp_deg(u_acc_imu)
        roll_gt, pitch_gt = up_vec_to_rp_deg(u_gt_imu)
        rows.append({
            "seg_idx": seg_idx,
            "start_frame": int(f0),
            "end_frame": int(f1),
            "duration_s": float(dur),
            "roll_diff_deg": wrap_deg_180(roll_acc - roll_gt),
            "pitch_diff_deg": wrap_deg_180(pitch_acc - pitch_gt),
            "roll_acc_deg": roll_acc,
            "pitch_acc_deg": pitch_acc,
            "roll_gt_deg": roll_gt,
            "pitch_gt_deg": pitch_gt,
        })
    return rows


def run_self_test() -> None:
    """Synthetic test: known R_lg, constant gyro bias, linear GT drift (0.01 deg/s) -> linear residual vs tau."""
    dt_imu = 0.005  # 200 Hz
    dt_gt = 0.1     # 10 Hz
    t_total = 50.0
    n_imu = int(round(t_total / dt_imu)) + 1
    n_gt = int(round(t_total / dt_gt)) + 1

    t_imu = np.arange(n_imu, dtype=np.float64) * dt_imu
    t_gt = np.arange(n_gt, dtype=np.float64) * dt_gt
    t0_ns = 1_700_000_000_000_000_000
    ts_imu_ns = t0_ns + np.round(t_imu * 1e9).astype(np.int64)
    ts_gt_ns = t0_ns + np.round(t_gt * 1e9).astype(np.int64)

    axis = np.array([1.0, -2.0, 1.5], dtype=np.float64)
    axis /= np.linalg.norm(axis)
    R_lg_true = gj.exp_so3(axis * math.radians(0.4))
    bias_true = np.array([0.0025, -0.0018, 0.0012], dtype=np.float64)

    def omega_lidar_fn(t: np.ndarray) -> np.ndarray:
        w = np.zeros((len(t), 3), dtype=np.float64)
        m = t >= 10.0
        tm = t[m] - 10.0
        ramp = np.clip(tm / 2.0, 0.0, 1.0)
        w[m, 0] = ramp * 0.25 * np.sin(0.35 * tm)
        w[m, 1] = ramp * 0.20 * np.cos(0.28 * tm)
        w[m, 2] = ramp * 0.30 * np.sin(0.21 * tm + 0.5)
        return w

    w_lidar_imu = omega_lidar_fn(t_imu)
    R_true_fine = np.empty((n_imu, 3, 3), dtype=np.float64)
    R_true_fine[0] = np.eye(3, dtype=np.float64)
    w_mid = 0.5 * (w_lidar_imu[:-1] + w_lidar_imu[1:])
    dR_fine = gj.exp_so3_batch(w_mid * dt_imu)
    for i in range(n_imu - 1):
        R_true_fine[i + 1] = R_true_fine[i] @ dR_fine[i]

    gt_indices = np.round(t_gt / dt_imu).astype(int)
    R_true_gt = R_true_fine[gt_indices]
    speed_gt = np.where(t_gt < 10.0, 0.0, 2.0)

    # Inject linear GT attitude drift: 0.01 deg/s
    drift_rate_deg_s = 0.01
    drift_axis = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    drift_vec = drift_axis * math.radians(drift_rate_deg_s)
    R_gt = np.empty_like(R_true_gt)
    for k in range(n_gt):
        R_gt[k] = gj.exp_so3(drift_vec * t_gt[k]) @ R_true_gt[k]

    gyr_raw = (R_lg_true.T @ w_lidar_imu.T).T + bias_true[None, :]

    meta, _ = gj.run_calibration_and_residuals(
        ts_gt_ns=ts_gt_ns,
        R_gt=R_gt,
        speed_gt=speed_gt,
        ts_imu_ns=ts_imu_ns,
        gyr_raw=gyr_raw,
        jump_frame_idx=None,
    )

    R_lg_est = np.asarray(meta["R_lg"], dtype=np.float64)
    b_gyro = np.asarray(meta["gyro_bias_rad_s"], dtype=np.float64)
    offset_ms = int(meta["time_offset_ms"])
    t_imu_aligned = t_imu + offset_ms * 1e-3
    dR_gyro_1 = gj.integrate_gyro_intervals(t_imu_aligned, gyr_raw - b_gyro[None, :], t_gt)

    rows = compute_multi_lag_residuals(
        R_gt=R_gt,
        speed_gt=speed_gt,
        dR_gyro_1=dR_gyro_1,
        R_lg=R_lg_est,
        taus=TAUS_FRAMES,
        jump_pair=None,
    )

    for tau in TAUS_FRAMES:
        norms_deg = [
            math.degrees(math.sqrt(r["r_x"] ** 2 + r["r_y"] ** 2 + r["r_z"] ** 2))
            for r in rows
            if r["tau_frames"] == tau
        ]
        mean_deg = float(np.mean(norms_deg))
        expected_deg = drift_rate_deg_s * (tau * dt_gt)
        rel_err = abs(mean_deg - expected_deg) / expected_deg
        print(f"[SELF-TEST] tau={tau:3d} ({tau*dt_gt:4.1f}s): mean_res={mean_deg:.6f} deg, expected={expected_deg:.6f} deg, rel_err={rel_err:.3e}")
        assert rel_err < 0.05, f"Linear growth mismatch at tau={tau}: {mean_deg} vs {expected_deg}"

    print("[SELF-TEST] PASSED")


def process_sequence(seq: str, dataset_root: pathlib.Path, out_root: pathlib.Path) -> None:
    seq_dir = dataset_root / seq
    out_dir = out_root / seq
    out_dir.mkdir(parents=True, exist_ok=True)

    imu = load_refsys_imu_full(seq_dir / "refsys/imu.txt")
    gt = gj.load_gt_poses(seq_dir)
    jump_pair = JUMP_PAIR.get(seq)

    meta_cal, _ = gj.run_calibration_and_residuals(
        ts_gt_ns=gt["ts_ns"],
        R_gt=gt["R_gt"],
        speed_gt=gt["speed"],
        ts_imu_ns=imu["ts_ns"],
        gyr_raw=imu["gyr"],
        jump_frame_idx=jump_pair[1] if jump_pair is not None else None,
    )

    t0_ns = int(min(gt["ts_ns"][0], imu["ts_ns"][0]))
    t_gt = (gt["ts_ns"] - t0_ns).astype(np.float64) * 1e-9
    t_imu = (imu["ts_ns"] - t0_ns).astype(np.float64) * 1e-9

    b_gyro = np.asarray(meta_cal["gyro_bias_rad_s"], dtype=np.float64)
    R_lg = np.asarray(meta_cal["R_lg"], dtype=np.float64)
    offset_ms = int(meta_cal["time_offset_ms"])
    t_imu_aligned = t_imu + offset_ms * 1e-3

    dR_gyro_1 = gj.integrate_gyro_intervals(t_imu_aligned, imu["gyr"] - b_gyro[None, :], t_gt)

    lag_rows = compute_multi_lag_residuals(
        R_gt=gt["R_gt"],
        speed_gt=gt["speed"],
        dR_gyro_1=dR_gyro_1,
        R_lg=R_lg,
        taus=TAUS_FRAMES,
        jump_pair=jump_pair,
    )

    lag_csv_path = out_dir / "gt_slow_bound_h.csv"
    lag_fields = ["tau_frames", "frame_idx", "r_x", "r_y", "r_z", "crosses_jump", "speed_mps"]
    with open(lag_csv_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=lag_fields)
        writer.writeheader()
        writer.writerows(lag_rows)

    R_level_gt, g_world_gt = compute_gt_level_matrix(
        ts_gt_ns=gt["ts_ns"],
        R_gt=gt["R_gt"],
        p_gt=gt["p_gt"],
        ts_imu_ns=imu["ts_ns"],
        acc_imu=imu["acc"],
    )
    static_rows = compute_static_leveling(
        t_gt=t_gt,
        R_gt=gt["R_gt"],
        speed_gt=gt["speed"],
        t_imu_aligned=t_imu_aligned,
        gyr_imu=imu["gyr"],
        acc_imu=imu["acc"],
        R_level_gt=R_level_gt,
        R_lg=R_lg,
    )

    static_csv_path = out_dir / "gt_static_level_h.csv"
    static_fields = [
        "seg_idx",
        "start_frame",
        "end_frame",
        "duration_s",
        "roll_diff_deg",
        "pitch_diff_deg",
        "roll_acc_deg",
        "pitch_acc_deg",
        "roll_gt_deg",
        "pitch_gt_deg",
    ]
    with open(static_csv_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=static_fields)
        writer.writeheader()
        writer.writerows(static_rows)

    meta_out = {
        "sequence": seq,
        "taus_frames": list(TAUS_FRAMES),
        "jump_pair": list(jump_pair) if jump_pair is not None else None,
        "calibration_source": "gt_jitter_h.run_calibration_and_residuals",
        "bias_method": meta_cal["bias_method"],
        "gyro_bias_rad_s": meta_cal["gyro_bias_rad_s"],
        "R_lg": meta_cal["R_lg"],
        "R_lg_angle_deg": meta_cal["R_lg_angle_deg"],
        "time_offset_ms": meta_cal["time_offset_ms"],
        "multi_lag_method": "binary_lifting_1frame_gyro_vs_R_kT_R_k_plus_tau",
        "multi_lag_row_count": len(lag_rows),
        "stationary_definition": {
            "speed_lt_mps": 0.05,
            "omega_lt_rad_s": 0.02,
            "min_duration_s": 2.0,
        },
        "leveling_method": "load_gt_leveled_world_up_to_lidar_then_R_lg_T_to_imu_vs_refsys_acc_mean",
        "g_world_gt": [float(x) for x in g_world_gt],
        "stationary_segment_count": len(static_rows),
    }
    meta_path = out_dir / "gt_slow_bound_h_meta.json"
    with open(meta_path, "w") as fh:
        json.dump(meta_out, fh, indent=2)

    print(
        f"[{seq}] lag_rows={len(lag_rows)}, stationary_segments={len(static_rows)}, "
        f"wrote {lag_csv_path}, {static_csv_path}, {meta_path}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="GT slow-varying bound & static leveling extractor (Hydrogen).")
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
