#!/usr/bin/env python3
"""Diagnose Odyssey calibration reference frame mismatch and yaw observability (Neon-CAL2)."""

from __future__ import annotations

import json
import pathlib
import sys
from typing import Any, Dict, List, Tuple

import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
import calib_gt_extrinsic as cal

DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
DEV_SEQS = ["Beltway1", "ParkingGarage1"]
V1_CFG = pathlib.Path("/project/configs/eval/odyssey_gt_cal_v1_beltway1_lio.json")
V2_CFG = pathlib.Path("/project/configs/eval/odyssey_gt_cal.json")
OUT_JSON = pathlib.Path("/project/outputs/eval_fix/calib_frame_diag.json")

BOOTSTRAP_N = 200
BOOTSTRAP_SEED = 20261206


def collect_windows(seq: str) -> Dict[str, Any]:
    seq_dir = DATA_DIR / seq
    raw = cal.load_raw_sequence(seq_dir)
    ts_gt = raw["ts_gt"]
    R_gt = raw["R_gt"]
    imu_t, imu_gyr = raw["imu_t"], raw["imu_gyr"]
    ref_t, ref_gyr = raw["ref_t"], raw["ref_gyr"]

    step_frames = list(cal.KNOWN_GT_STEP_FRAMES.get(seq, []))
    excluded_intervals: List[Tuple[float, float]] = []
    for f in step_frames:
        if 0 <= f < len(ts_gt):
            t_s = float(ts_gt[f])
            excluded_intervals.append((t_s - cal.STEP_EXCLUDE_MARGIN_SEC, t_s + cal.STEP_EXCLUDE_MARGIN_SEC))

    a_pose_list, a_ref_list, a_m300_list = [], [], []
    n_total = 0
    n_excl = 0
    min_turn_rad = np.radians(cal.MIN_TURN_DEG)
    n_gt = len(ts_gt)

    for j in range(0, n_gt - 1, cal.WINDOW_STRIDE_FRAMES):
        t0 = float(ts_gt[j])
        target_t1 = t0 + cal.WINDOW_SEC
        k = int(np.searchsorted(ts_gt, target_t1))
        best_k, best_err = None, 1e9
        for cand in (k - 1, k):
            if j < cand < n_gt:
                err = abs(float(ts_gt[cand]) - target_t1)
                if err < best_err:
                    best_err = err
                    best_k = cand
        if best_k is None or best_err > cal.WINDOW_TOL_SEC:
            continue
        t1 = float(ts_gt[best_k])
        n_total += 1
        if cal._window_overlaps_excluded(t0, t1, excluded_intervals):
            n_excl += 1
            continue

        dR_pose = R_gt[j].T @ R_gt[best_k]
        a_pose = cal.log_so3(dR_pose)
        if float(np.linalg.norm(a_pose)) <= min_turn_rad:
            continue

        dR_m300 = cal.integrate_gyro_window(imu_t, imu_gyr, t0, t1)
        if dR_m300 is None:
            continue
        dR_ref = cal.integrate_gyro_window(ref_t, ref_gyr, t0, t1) if (ref_t is not None and ref_gyr is not None) else None
        if dR_ref is None:
            continue

        a_pose_list.append(a_pose)
        a_m300_list.append(cal.log_so3(dR_m300))
        a_ref_list.append(cal.log_so3(dR_ref))

    return {
        "raw": raw,
        "excluded_intervals": excluded_intervals,
        "step_frames": step_frames,
        "n_total_windows": n_total,
        "n_excluded_step_windows": n_excl,
        "a_pose": np.asarray(a_pose_list, dtype=np.float64),
        "a_ref": np.asarray(a_ref_list, dtype=np.float64),
        "a_m300": np.asarray(a_m300_list, dtype=np.float64),
    }


def analyze_pair(a_L: np.ndarray, a_G: np.ndarray, seed: int = BOOTSTRAP_SEED) -> Dict[str, Any]:
    n = len(a_L)
    dR, b_g = cal.solve_kabsch_centered(a_L, a_G)
    res_deg = np.degrees(np.linalg.norm(a_L - (a_G @ dR.T + b_g[None, :]), axis=1))

    mid = n // 2
    dR_h1, _ = cal.solve_kabsch_centered(a_L[:mid], a_G[:mid])
    dR_h2, _ = cal.solve_kabsch_centered(a_L[mid:], a_G[mid:])
    rel_h_deg = np.degrees(cal.log_so3(dR_h1.T @ dR_h2))
    half_diff_deg = float(np.linalg.norm(rel_h_deg))

    # Observability: covariance of centered rotation vectors (and unit axes)
    a_G_c = a_G - np.mean(a_G, axis=0)
    cov_vec = (a_G_c.T @ a_G_c) / max(n - 1, 1)
    eigvals_vec = np.sort(np.linalg.eigvalsh(cov_vec))[::-1]
    cond_vec = float(eigvals_vec[0] / max(eigvals_vec[-1], 1e-18))

    norms = np.linalg.norm(a_G, axis=1, keepdims=True)
    axes = a_G / np.maximum(norms, 1e-12)
    axes_c = axes - np.mean(axes, axis=0)
    cov_axis = (axes_c.T @ axes_c) / max(n - 1, 1)
    eigvals_axis = np.sort(np.linalg.eigvalsh(cov_axis))[::-1]
    cond_axis = float(eigvals_axis[0] / max(eigvals_axis[-1], 1e-18))

    # Second moment of unit axes (uncentered)
    M_axis = (axes.T @ axes) / max(n, 1)
    eigvals_M_axis = np.sort(np.linalg.eigvalsh(M_axis))[::-1]
    cond_M_axis = float(eigvals_M_axis[0] / max(eigvals_M_axis[-1], 1e-18))

    # Bootstrap (resample windows 200 times)
    rng = np.random.default_rng(seed)
    boot_rpys = np.empty((BOOTSTRAP_N, 3), dtype=np.float64)
    for i in range(BOOTSTRAP_N):
        idx = rng.integers(0, n, size=n)
        R_b, _ = cal.solve_kabsch_centered(a_L[idx], a_G[idx])
        boot_rpys[i] = cal.rot_to_rpy_deg(R_b)

    boot_mean = np.mean(boot_rpys, axis=0)
    boot_std = np.std(boot_rpys, axis=0, ddof=1)
    boot_p05 = np.percentile(boot_rpys, 5, axis=0)
    boot_p95 = np.percentile(boot_rpys, 95, axis=0)

    return {
        "n_windows": int(n),
        "dR": [[float(v) for v in row] for row in dR],
        "euler_zyx_deg": [round(float(x), 6) for x in cal.rot_to_rpy_deg(dR)],
        "rotvec_deg": [round(float(x), 6) for x in np.degrees(cal.log_so3(dR))],
        "est_bias_deg_s": [round(float(x), 6) for x in np.degrees(b_g) / cal.WINDOW_SEC],
        "residual_vec_deg": {
            "mean": round(float(np.mean(res_deg)), 6),
            "median": round(float(np.median(res_deg)), 6),
            "rms": round(float(np.sqrt(np.mean(res_deg ** 2))), 6),
            "p95": round(float(np.percentile(res_deg, 95)), 6),
            "max": round(float(np.max(res_deg)), 6),
        },
        "half_diff_deg": round(half_diff_deg, 6),
        "half1_rpy_deg": [round(float(x), 6) for x in cal.rot_to_rpy_deg(dR_h1)],
        "half2_rpy_deg": [round(float(x), 6) for x in cal.rot_to_rpy_deg(dR_h2)],
        "observability": {
            "rotvec_cov_eigvals_rad2": [float(f"{v:.6e}") for v in eigvals_vec],
            "rotvec_cov_cond": round(cond_vec, 3),
            "unit_axis_cov_eigvals": [round(float(v), 6) for v in eigvals_axis],
            "unit_axis_cov_cond": round(cond_axis, 3),
            "unit_axis_second_moment_eigvals": [round(float(v), 6) for v in eigvals_M_axis],
            "unit_axis_second_moment_cond": round(cond_M_axis, 3),
            "bootstrap_n": BOOTSTRAP_N,
            "bootstrap_seed": seed,
            "bootstrap_rpy_mean_deg": [round(float(x), 6) for x in boot_mean],
            "bootstrap_rpy_std_deg": [round(float(x), 6) for x in boot_std],
            "bootstrap_rpy_p05_deg": [round(float(x), 6) for x in boot_p05],
            "bootstrap_rpy_p95_deg": [round(float(x), 6) for x in boot_p95],
        },
    }


def main() -> None:
    v1 = json.loads(V1_CFG.read_text(encoding="utf-8"))
    v2 = json.loads(V2_CFG.read_text(encoding="utf-8"))
    R_v1 = np.asarray(v1["dR_cal"], dtype=np.float64)

    diag: Dict[str, Any] = {
        "host": "9950x",
        "eval_gt_pose_file": "refsys/lidar_poses_ref.txt",
        "eval_gt_pose_verified_in": "scripts/odyssey/eval_odyssey.py:load_gt_leveled (L110); orientation rebuilt from refsys/imu.txt quaternions via slerp in scripts/odyssey/make_gt_from_refsys.py (L19)",
        "v1_lio_ref": {
            "source": "configs/eval/odyssey_gt_cal_v1_beltway1_lio.json",
            "euler_zyx_deg": v1["euler_zyx_deg"],
        },
        "fastlio2_state_frame_d": {
            "states_csv_pose_frame": "IMU body frame (state_point.pos, state_point.rot in laserMapping.cpp:L657-666, L1189-1216)",
            "odometry_tum_frame": "IMU body frame (camera_init -> body via publish_odometry, laserMapping.cpp:L603-634)",
            "odyssey_extrinsic_config": {
                "files": ["configs/odyssey/fastlio2_odyssey.yaml", "configs/vag/vag_auto_odyssey.yaml"],
                "extrinsic_est_en": False,
                "extrinsic_R": "I_3 (identity)",
                "extrinsic_T": [0.0, 0.0, 0.0],
                "player_imu_transform": "none (scripts/odyssey/odyssey_player.py publishes raw m300/imu.txt directly on /imu/data with frame_id=os_sensor)",
            },
            "conclusion": "FAST-LIO2 states.csv and trajectory.tum nominally output the IMU (m300) body frame; because Odyssey configs set extrinsic_R=I and extrinsic_T=0 (extrinsic_est_en=false), Ouster lidar frame and m300 IMU frame are treated as identical in FAST-LIO2, so the output attitude is anchored by Ouster geometry + m300 gyro increments with identity nominal extrinsic.",
        },
        "sequences": {},
    }

    for seq in DEV_SEQS:
        w = collect_windows(seq)
        a_ref_pose = analyze_pair(w["a_ref"], w["a_pose"])
        b_m300_pose = analyze_pair(w["a_m300"], w["a_pose"])
        m300_ref = analyze_pair(w["a_m300"], w["a_ref"])

        R_ref_pose = np.asarray(a_ref_pose["dR"], dtype=np.float64)
        R_m300_pose = np.asarray(b_m300_pose["dR"], dtype=np.float64)
        R_m300_ref = np.asarray(m300_ref["dR"], dtype=np.float64)

        # Composition check: R_m300_ref @ R_ref_pose vs R_m300_pose
        R_comp = R_m300_ref @ R_ref_pose
        comp_err_deg = np.degrees(cal.log_so3(R_comp.T @ R_m300_pose))

        # Diff vs v1
        diff_v3_v1_deg = np.degrees(cal.log_so3(R_v1.T @ R_m300_pose))

        # Static verification for new R_m300_pose
        static_v3 = cal.compute_method_b(
            w["raw"]["ts_gt"],
            w["raw"]["p_gt"],
            w["raw"]["R_gt_lvl"],
            w["raw"]["imu_t"],
            w["raw"]["imu_acc"],
            R_m300_pose,
            w["excluded_intervals"],
        )

        diag["sequences"][seq] = {
            "n_total_windows": w["n_total_windows"],
            "n_excluded_step_windows": w["n_excluded_step_windows"],
            "n_turn_windows": int(len(w["a_pose"])),
            "a_R_ref_from_pose": a_ref_pose,
            "b_R_m300_from_pose_v3": b_m300_pose,
            "v2_R_m300_from_ref_recomputed": m300_ref,
            "v2_config_rpy_deg": v2["per_seq"][seq]["euler_zyx_deg"],
            "composition_check_deg": {
                "R_m300_ref_times_R_ref_pose_rpy_deg": [round(float(x), 6) for x in cal.rot_to_rpy_deg(R_comp)],
                "rotvec_err_vs_direct_deg": [round(float(x), 6) for x in comp_err_deg],
                "norm_err_deg": round(float(np.linalg.norm(comp_err_deg)), 6),
            },
            "vs_v1_lio": {
                "rpy_diff_v3_minus_v1_deg": [
                    round(b_m300_pose["euler_zyx_deg"][i] - v1["euler_zyx_deg"][i], 6)
                    for i in range(3)
                ],
                "rel_rotvec_deg": [round(float(x), 6) for x in diff_v3_v1_deg],
                "rel_angle_deg": round(float(np.linalg.norm(diff_v3_v1_deg)), 6),
            },
            "static_verification_v3": static_v3,
            "v3_gate_precheck": {
                "pass_turn_windows": bool(len(w["a_pose"]) >= 100),
                "pass_half_diff": bool(b_m300_pose["half_diff_deg"] <= 0.2),
                "pass_boot_yaw_std": bool(b_m300_pose["observability"]["bootstrap_rpy_std_deg"][2] <= 0.1),
                "pass_static_residual": bool(static_v3["static_residual_deg"] <= 0.25) if static_v3["has_static_segment"] else True,
                "qualified": bool(
                    len(w["a_pose"]) >= 100
                    and b_m300_pose["half_diff_deg"] <= 0.2
                    and b_m300_pose["observability"]["bootstrap_rpy_std_deg"][2] <= 0.1
                    and (static_v3["static_residual_deg"] <= 0.25 if static_v3["has_static_segment"] else True)
                ),
            },
        }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(diag, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON}")
    for seq in DEV_SEQS:
        s = diag["sequences"][seq]
        print(f"=== {seq} (n_turn={s['n_turn_windows']}) ===")
        print("  (a) R_ref<-pose rpy:", s["a_R_ref_from_pose"]["euler_zyx_deg"],
              "half_diff:", s["a_R_ref_from_pose"]["half_diff_deg"],
              "boot_std:", s["a_R_ref_from_pose"]["observability"]["bootstrap_rpy_std_deg"])
        print("  (b) R_m300<-pose rpy:", s["b_R_m300_from_pose_v3"]["euler_zyx_deg"],
              "half_diff:", s["b_R_m300_from_pose_v3"]["half_diff_deg"],
              "boot_std:", s["b_R_m300_from_pose_v3"]["observability"]["bootstrap_rpy_std_deg"])
        print("  v2  R_m300<-ref  rpy:", s["v2_config_rpy_deg"])
        print("  v1  LIO Beltway1 rpy:", v1["euler_zyx_deg"])
        print("  comp err norm_deg:", s["composition_check_deg"]["norm_err_deg"])
        print("  (c) rotvec_cov_eigvals:", s["b_R_m300_from_pose_v3"]["observability"]["rotvec_cov_eigvals_rad2"],
              "cond:", s["b_R_m300_from_pose_v3"]["observability"]["rotvec_cov_cond"])
        print("  (c) unit_axis_cov_eigvals:", s["b_R_m300_from_pose_v3"]["observability"]["unit_axis_cov_eigvals"],
              "cond:", s["b_R_m300_from_pose_v3"]["observability"]["unit_axis_cov_cond"])
        print("  static_res_v3_deg:", s["static_verification_v3"]["static_residual_deg"])


if __name__ == "__main__":
    main()
