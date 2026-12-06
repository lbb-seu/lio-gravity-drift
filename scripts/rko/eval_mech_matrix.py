#!/usr/bin/env python3
"""Evaluate RKO-LIO mechanism experiment runs, reconstruct exact C++ BodyAccelKF mirror, and generate plots.

Strictly limited to dev sequences Beltway1 and ParkingGarage1 (ADR-0001).
"""
import argparse
import csv
import json
import os
import pathlib
import sys
import tempfile
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts/odyssey"))
sys.path.insert(0, str(REPO_ROOT / "scripts/rko"))

import eval_odyssey as eo
from eval_odyssey import load_gt_cal
import official_metrics as om

DEV_SEQS = ("Beltway1", "ParkingGarage1")
GRAVITY_MAG = 9.8107
G_WORLD = np.array([0.0, 0.0, -GRAVITY_MAG], dtype=np.float64)
G_UP = np.array([0.0, 0.0, GRAVITY_MAG], dtype=np.float64)

CONFIG_SPECS = [
    ("A_default", "A (jerk=3, beta=200)", 3.0, 200.0),
    ("B_nobeta", "B (min_beta=-1)", 3.0, -1.0),
    ("C_jerk_0p3", "C (jerk=0.3)", 0.3, 200.0),
    ("C_jerk_0p03", "C (jerk=0.03)", 0.03, 200.0),
    ("C_jerk_0p003", "C (jerk=0.003)", 0.003, 200.0),
    ("C_jerk_1e-5", "C (jerk=1e-5)", 1e-5, 200.0),
    ("D_beta_50", "D (beta=50)", 3.0, 50.0),
    ("D_beta_20", "D (beta=20)", 3.0, 20.0),
    ("E_jerk_1e-5_beta_50", "E (jerk=1e-5, beta=50)", 1e-5, 50.0),
]

_IMU_CACHE = {}
_GT_CACHE = {}


def load_imu_cached(seq_dir: pathlib.Path):
    key = str(seq_dir)
    if key not in _IMU_CACHE:
        ts_l, gyr_l, acc_l = [], [], []
        with open(seq_dir / "m300/imu.txt", "r") as f:
            for line in f:
                p = line.split()
                if not p:
                    continue
                ts_l.append(int(p[0]))
                gyr_l.append((float(p[8]), float(p[9]), float(p[10])))
                acc_l.append((float(p[14]), float(p[15]), float(p[16])))
        _IMU_CACHE[key] = (
            np.array(ts_l, dtype=np.int64),
            np.array(gyr_l, dtype=np.float64),
            np.array(acc_l, dtype=np.float64),
        )
    return _IMU_CACHE[key]


def load_gt_cached(seq_dir: pathlib.Path):
    key = str(seq_dir)
    if key not in _GT_CACHE:
        _GT_CACHE[key] = eo.load_gt_leveled(seq_dir)
    return _GT_CACHE[key]


def so3_exp(w: np.ndarray) -> np.ndarray:
    theta = float(np.linalg.norm(w))
    if theta < 1e-12:
        return np.eye(3)
    k = w / theta
    K = np.array([
        [0.0, -k[2], k[1]],
        [k[2], 0.0, -k[0]],
        [-k[1], k[0], 0.0],
    ], dtype=np.float64)
    return np.eye(3) + np.sin(theta) * K + (1.0 - np.cos(theta)) * (K @ K)


def _validate_gt_cal_for_dataset(seq: str, data_dir: pathlib.Path, gt_cal: str):
    if gt_cal == "odyssey":
        if seq not in DEV_SEQS or "boreas" in str(data_dir).lower() or "boreas" in seq.lower():
            raise ValueError(
                f"Refusing to apply Odyssey extrinsic (--gt-cal odyssey) to non-Odyssey data: seq={seq!r}, data_dir={data_dir}"
            )
    return load_gt_cal(gt_cal, seq=seq)


def compute_official_metrics_decomposed(
    seq: str, traj_path: pathlib.Path, data_dir: pathlib.Path, gt_cal: str = "odyssey"
):
    _validate_gt_cal_for_dataset(seq, data_dir, gt_cal)
    gt_fallback = pathlib.Path(
        os.environ.get("ODYSSEY_GT_FALLBACK_DIR", "/workspace/work/paper-odyssey/gt_reconstructed")
    )
    E, G, n_matched, n_total = om.load(seq, traj_path, data_dir, gt_fallback, gt_cal=gt_cal)
    err = E[:, :3, 3] - G[:, :3, 3]
    ape_total = float(np.sqrt(np.mean(np.sum(err ** 2, axis=1))))
    ape_xy = float(np.sqrt(np.mean(err[:, 0] ** 2 + err[:, 1] ** 2)))
    ape_z = float(np.sqrt(np.mean(err[:, 2] ** 2)))
    return {
        "seq": seq,
        "traj": str(traj_path),
        "n_matched": int(n_matched),
        "n_total": int(n_total),
        "dist_km": round(float(om.dist(G)[-1]) / 1000.0, 3),
        "ape_first_frame_m": round(ape_total, 4),
        "ape_first_frame_xy_m": round(ape_xy, 4),
        "ape_first_frame_z_m": round(ape_z, 4),
        "rpe_100m_m": round(om.rpe(E, G, 100.0), 4),
        "kitti_pct": round(om.kitti(E, G), 4),
    }


def evaluate_single_run(
    seq: str,
    run_dir: pathlib.Path,
    data_dir: pathlib.Path,
    write_files: bool = True,
    gt_cal: str = "odyssey",
    out_dir: pathlib.Path = None,
):
    assert seq in DEV_SEQS, f"Refusing to evaluate non-dev sequence {seq} (ADR-0001)"
    dR_cal, _ = _validate_gt_cal_for_dataset(seq, data_dir, gt_cal)
    seq_dir = data_dir / seq
    traj_path = run_dir / "trajectory.tum"
    meta_path = run_dir / "run_meta.json"
    stats_path = run_dir / "interval_stats.csv"
    target_dir = run_dir if out_dir is None else pathlib.Path(out_dir)
    if write_files:
        target_dir.mkdir(parents=True, exist_ok=True)

    meta = json.loads(meta_path.read_text())
    cfg = meta["config"]
    max_expected_jerk = float(cfg["max_expected_jerk"])
    min_beta = float(cfg["min_beta"])

    # 1. Standard eval_odyssey.py
    if write_files:
        eval_res = eo.eval_run(seq_dir, run_dir, "rko-lio", gt_cal=gt_cal, out_json=target_dir / "eval.json")
    else:
        eval_path = run_dir / "eval.json"
        existing = json.loads(eval_path.read_text()) if eval_path.exists() else None
        existing_cal = existing.get("gt_cal", "none") if existing is not None else None
        if existing is not None and existing_cal == gt_cal:
            eval_res = existing
        else:
            with tempfile.TemporaryDirectory() as td:
                eval_res = eo.eval_run(
                    seq_dir, run_dir, "rko-lio", gt_cal=gt_cal, out_json=pathlib.Path(td) / "eval.json"
                )

    # 2. Official metrics with APE XY / Z split
    off_res = compute_official_metrics_decomposed(seq, traj_path, data_dir, gt_cal=gt_cal)
    if write_files:
        (target_dir / "official_metrics.json").write_text(json.dumps(off_res, indent=2) + "\n")

    # 3. Load GT & trajectory for world-frame diagnostics + exact C++ KF mirror
    gt_t, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, g_world_gt = load_gt_cached(seq_dir)
    tum = np.loadtxt(traj_path)
    if tum.ndim == 1:
        tum = tum[None, :]
    est_t = tum[:, 0]
    p_est = tum[:, 1:4]
    R_est = eo.quat_xyzw_to_R(tum[:, 4:8])

    ie, ig = eo.associate(est_t, gt_t, max_dt=0.06)
    p_e = p_est[ie]
    # Body-frame extrinsic calibration (R_est_G = R_est_L @ dR_cal; translation unchanged).
    R_e = R_est[ie] @ dR_cal if dR_cal is not None else R_est[ie]
    p_g_lvl = p_gt_lvl[ig]
    R_g_lvl = R_gt_lvl[ig]
    t_a = est_t[ie]
    t_rel = t_a - t_a[0]
    dist_m = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p_g_lvl, axis=0), axis=1))]

    # Standard init_pose_gt_level 4-DoF Z error time series
    R_lvl_init = R_g_lvl[0] @ R_e[0].T
    p_e_lvl = (R_lvl_init @ p_e.T).T
    R_e_lvl = np.einsum("ij,njk->nik", R_lvl_init, R_e)
    R_yaw, t_yaw, _ = eo.align_yaw_xyz(p_e_lvl, p_g_lvl)
    p_e_4dof = (R_yaw @ p_e_lvl.T).T + t_yaw
    z_err_4dof = p_e_4dof[:, 2] - p_g_lvl[:, 2]

    # Cumulative tilt drift (t0 zeroed)
    z_est_b_lvl = np.einsum("nji,j->ni", R_e_lvl, np.array([0.0, 0.0, 1.0]))
    z_gt_b = np.einsum("nji,j->ni", R_g_lvl, np.array([0.0, 0.0, 1.0]))
    cos_drift = np.clip(np.sum(z_est_b_lvl * z_gt_b, axis=1), -1.0, 1.0)
    drift_tilt_deg = np.degrees(np.arccos(cos_drift))

    # Own-world-frame (R_level_est = I) diagnostics
    R_yaw_w, t_yaw_w, _ = eo.align_yaw_xyz(p_e, p_g_lvl)
    p_e_w4dof = (R_yaw_w @ p_e.T).T + t_yaw_w
    z_err_world_4dof = p_e_w4dof[:, 2] - p_g_lvl[:, 2]
    world_4dof_z_rmse = float(np.sqrt(np.mean(z_err_world_4dof ** 2)))
    world_4dof_z_end = float((p_e[-1, 2] - p_e[0, 2]) - (p_g_lvl[-1, 2] - p_g_lvl[0, 2]))

    z_est_b_world = np.einsum("nji,j->ni", R_e, np.array([0.0, 0.0, 1.0]))
    cos_world = np.clip(np.sum(z_est_b_world * z_gt_b, axis=1), -1.0, 1.0)
    world_tilt_deg = np.degrees(np.arccos(cos_world))

    # 4. Exact Python mirror of C++ step_body_accel_filter (lio.cpp:79-114, 445-454)
    imu_ts, imu_gyr, imu_acc = load_imu_cached(seq_dir)
    with open(stats_path, "r") as f:
        srows = list(csv.DictReader(f))

    n_scans = len(srows)
    assert n_scans == len(R_est), f"Mismatch scans {n_scans} vs poses {len(R_est)}"

    beta_vals = np.array([float(r["beta_eff"]) for r in srows[1:]], dtype=np.float64)
    var_vals = np.array([float(r["accel_mag_var"]) for r in srows[1:]], dtype=np.float64)

    mean = np.zeros(3, dtype=np.float64)
    cov = 1.0  # isotropic: cov * I_3
    imu_idx = 0
    cnt_mismatch = 0
    max_err_mean = 0.0
    max_err_var = 0.0

    kf_means = np.zeros((n_scans, 3), dtype=np.float64)
    kf_covs = np.full(n_scans, np.nan, dtype=np.float64)
    kf_gains = np.full(n_scans, np.nan, dtype=np.float64)
    meas_arr = np.zeros((n_scans, 3), dtype=np.float64)
    loc_grav_arr = np.zeros((n_scans, 3), dtype=np.float64)
    ori_res_pre = np.full(n_scans, np.nan, dtype=np.float64)
    ori_res_post = np.full(n_scans, np.nan, dtype=np.float64)
    R_ig_arr = np.zeros((n_scans, 3, 3), dtype=np.float64)
    R_ig_arr[0] = R_est[0]

    prev_end_ns = 0
    for k, r in enumerate(srows):
        end_ns = int(r["end_ts_ns"])
        b_acc = []
        b_gyr = []
        while imu_idx < len(imu_ts) and int(imu_ts[imu_idx]) < end_ns:
            if k > 0:
                b_acc.append(imu_acc[imu_idx])
                b_gyr.append(imu_gyr[imu_idx])
            imu_idx += 1
        if k == 0:
            prev_end_ns = end_ns
            kf_covs[0] = cov
            continue

        dt = (end_ns - prev_end_ns) * 1e-9
        prev_end_ns = end_ns
        cnt = len(b_acc)
        if cnt != int(r["imu_count"]):
            cnt_mismatch += 1
        b_acc_np = np.asarray(b_acc, dtype=np.float64)
        b_gyr_np = np.asarray(b_gyr, dtype=np.float64)
        avg_acc = b_acc_np.mean(axis=0)
        avg_gyr = b_gyr_np.mean(axis=0)
        norms = np.linalg.norm(b_acc_np, axis=1)
        accel_mag_mean = float(norms.mean())
        accel_mag_var = float(norms.var(ddof=1)) if cnt > 1 else 0.0
        max_err_mean = max(max_err_mean, abs(accel_mag_mean - float(r["accel_mag_mean"])))
        max_err_var = max(max_err_var, abs(accel_mag_var - float(r["accel_mag_var"])))

        R_ig = R_est[k - 1] @ so3_exp(avg_gyr * dt)
        R_ig_arr[k] = R_ig
        if cnt > 1:
            body_accel_meas = avg_acc + R_ig.T @ G_WORLD
            q_val = ((max_expected_jerk * dt) ** 2) / 3.0
            cov_pred = cov + q_val
            r_val = accel_mag_var / 3.0
            K = cov_pred / (cov_pred + r_val) if (cov_pred + r_val) > 0.0 else 0.0
            mean = mean + K * (body_accel_meas - mean)
            cov = cov_pred - K * cov_pred
            local_grav = avg_acc - mean
            res_pre = np.linalg.norm(R_ig.T @ G_UP - local_grav)
            res_post = np.linalg.norm(R_est[k].T @ G_UP - local_grav)

            kf_means[k] = mean
            kf_covs[k] = cov
            kf_gains[k] = K
            meas_arr[k] = body_accel_meas
            loc_grav_arr[k] = local_grav
            ori_res_pre[k] = res_pre
            ori_res_post[k] = res_post

    # True gravity mismatch vector entering body_accel_measurement in IMU/RKO body frame (L):
    # body_accel_meas = avg_imu_accel + R_ig^T * (-g_up) = a_true + b_a + (dR_cal R_gt_lvl^T g_up - R_ig^T g_up)
    g_up_true_b = np.einsum("nji,j->ni", R_g_lvl, G_UP)
    if dR_cal is not None:
        g_up_true_b = g_up_true_b @ dR_cal.T  # v^L = dR_cal @ v^G
    g_up_est_b = np.einsum("nji,j->ni", R_ig_arr[ie], G_UP)
    dg_world = g_up_true_b - g_up_est_b
    dg_world_norm = np.linalg.norm(dg_world, axis=1)

    m_a = kf_means[ie]
    m_norm = np.linalg.norm(m_a, axis=1)
    meas_norm = np.linalg.norm(meas_arr[ie], axis=1)
    cos_kf_dg = np.sum(m_a * dg_world, axis=1) / np.maximum(m_norm * dg_world_norm, 1e-12)
    kf_proj_dg = np.sum(m_a * dg_world, axis=1) / np.maximum(dg_world_norm, 1e-12)
    # 5-second rolling mean of 3D kf_mean vector (at 10 Hz -> 51 frames)
    k51 = np.ones(51) / 51.0
    m_a_5s = np.column_stack([np.convolve(m_a[:, c], k51, mode="same") for c in range(3)])
    m_5s_norm = np.linalg.norm(m_a_5s, axis=1)
    g_sin_drift = GRAVITY_MAG * np.sin(np.radians(drift_tilt_deg))

    if write_files:
        kf_csv = target_dir / "kf_mirror.csv"
        with open(kf_csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow([
                "idx_est", "t_rel_s", "dist_m", "kf_gain", "kf_cov",
                "kf_mean_x", "kf_mean_y", "kf_mean_z", "kf_mean_norm", "kf_mean_5s_norm",
                "kf_proj_dg",
                "body_accel_meas_norm",
                "local_grav_x", "local_grav_y", "local_grav_z",
                "ori_res_pre_norm", "ori_res_post_norm",
                "dg_world_x", "dg_world_y", "dg_world_z", "dg_world_norm",
                "cos_kf_dg", "world_tilt_deg", "drift_tilt_deg", "g_sin_drift_tilt",
                "z_err_4dof_m", "z_err_world_4dof_m",
            ])
            for i in range(len(ie)):
                k_i = int(ie[i])
                w.writerow([
                    k_i, f"{t_rel[i]:.4f}", f"{dist_m[i]:.3f}",
                    f"{kf_gains[k_i]:.6e}", f"{kf_covs[k_i]:.6e}",
                    f"{m_a[i,0]:.6f}", f"{m_a[i,1]:.6f}", f"{m_a[i,2]:.6f}", f"{m_norm[i]:.6f}", f"{m_5s_norm[i]:.6f}",
                    f"{kf_proj_dg[i]:.6f}",
                    f"{meas_norm[i]:.6f}",
                    f"{loc_grav_arr[k_i,0]:.6f}", f"{loc_grav_arr[k_i,1]:.6f}", f"{loc_grav_arr[k_i,2]:.6f}",
                    f"{ori_res_pre[k_i]:.6f}", f"{ori_res_post[k_i]:.6f}",
                    f"{dg_world[i,0]:.6f}", f"{dg_world[i,1]:.6f}", f"{dg_world[i,2]:.6f}", f"{dg_world_norm[i]:.6f}",
                    f"{cos_kf_dg[i]:.6f}", f"{world_tilt_deg[i]:.4f}", f"{drift_tilt_deg[i]:.4f}", f"{g_sin_drift[i]:.6f}",
                    f"{z_err_4dof[i]:.4f}", f"{z_err_world_4dof[i]:.4f}",
                ])

    sl = slice(10, None)
    corr_val = float(np.corrcoef(m_norm[sl], dg_world_norm[sl])[0, 1]) if np.std(m_norm[sl]) > 1e-12 and np.std(dg_world_norm[sl]) > 1e-12 else float("nan")
    corr_5s = float(np.corrcoef(m_5s_norm[25:-25], dg_world_norm[25:-25])[0, 1]) if np.std(m_5s_norm[25:-25]) > 1e-12 and np.std(dg_world_norm[25:-25]) > 1e-12 else float("nan")
    corr_drift = float(np.corrcoef(m_norm[sl], g_sin_drift[sl])[0, 1]) if np.std(m_norm[sl]) > 1e-12 and np.std(g_sin_drift[sl]) > 1e-12 else float("nan")
    mask_abs = (dg_world_norm[sl] > 0.05)
    abs_ratio = float(np.median(kf_proj_dg[sl][mask_abs] / dg_world_norm[sl][mask_abs])) if np.any(mask_abs) else float("nan")

    diag = {
        "seq": seq,
        "run_dir": str(run_dir),
        "max_expected_jerk": max_expected_jerk,
        "min_beta": min_beta,
        "wall_s": meta.get("wall_s"),
        "fps": meta.get("fps"),
        "peak_rss_mib": meta.get("peak_rss_mib"),
        "dropped_scans": meta.get("dropped_scans"),
        "beta_eff_median": round(float(np.median(beta_vals)), 3),
        "beta_eff_mean": round(float(np.mean(beta_vals)), 3),
        "beta_eff_min": round(float(np.min(beta_vals)), 3),
        "beta_eff_max": round(float(np.max(beta_vals)), 3),
        "accel_mag_var_median": round(float(np.median(var_vals)), 5),
        "accel_mag_var_max": round(float(np.max(var_vals)), 5),
        "world_4dof_z_rmse_m": round(world_4dof_z_rmse, 3),
        "world_4dof_z_end_err_m": round(world_4dof_z_end, 3),
        "world_tilt_start_deg": round(float(world_tilt_deg[0]), 3),
        "world_tilt_rms_deg": round(float(np.sqrt(np.mean(world_tilt_deg ** 2))), 3),
        "world_tilt_max_deg": round(float(np.max(world_tilt_deg)), 3),
        "world_tilt_end_deg": round(float(world_tilt_deg[-1]), 3),
        "kf_cross_check": {
            "cnt_mismatch": int(cnt_mismatch),
            "max_err_accel_mag_mean": float(f"{max_err_mean:.2e}"),
            "max_err_accel_mag_var": float(f"{max_err_var:.2e}"),
        },
        "kf_gain_median": float(f"{np.nanmedian(kf_gains[ie]):.4e}"),
        "kf_gain_mean": float(f"{np.nanmean(kf_gains[ie]):.4e}"),
        "kf_gain_end": float(f"{kf_gains[ie[-1]]:.4e}"),
        "kf_mean_norm_rms": round(float(np.sqrt(np.mean(m_norm[sl] ** 2))), 4),
        "kf_mean_norm_end": round(float(m_norm[-1]), 4),
        "dg_world_norm_rms": round(float(np.sqrt(np.mean(dg_world_norm[sl] ** 2))), 4),
        "dg_world_norm_end": round(float(dg_world_norm[-1]), 4),
        "corr_kf_norm_vs_dg_world": round(corr_val, 4) if np.isfinite(corr_val) else None,
        "corr_kf_5s_vs_dg_world": round(corr_5s, 4) if np.isfinite(corr_5s) else None,
        "corr_kf_norm_vs_g_sin_drift": round(corr_drift, 4) if np.isfinite(corr_drift) else None,
        "median_kf_absorption_ratio": round(abs_ratio, 4) if np.isfinite(abs_ratio) else None,
        "median_cos_kf_dg_world": round(float(np.median(cos_kf_dg[sl])), 4),
        "ori_res_pre_median": round(float(np.nanmedian(ori_res_pre[ie])), 5),
        "ori_res_pre_rms": round(float(np.sqrt(np.nanmean(ori_res_pre[ie] ** 2))), 5),
        "ori_res_post_median": round(float(np.nanmedian(ori_res_post[ie])), 5),
        "ori_res_post_rms": round(float(np.sqrt(np.nanmean(ori_res_post[ie] ** 2))), 5),
    }
    if write_files:
        (target_dir / "mech_diag.json").write_text(json.dumps(diag, indent=2) + "\n")

    return {
        "eval": eval_res,
        "official": off_res,
        "diag": diag,
    }


def load_kf_csv(path: pathlib.Path):
    with open(path, "r") as f:
        r = csv.DictReader(f)
        cols = r.fieldnames
        buf = {c: [] for c in cols}
        for row in r:
            for c in cols:
                buf[c].append(float(row[c]))
    return {c: np.array(vals, dtype=np.float64) for c, vals in buf.items()}


def make_plots(mech_root: pathlib.Path, summary: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.size": 10,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "lines.linewidth": 1.6,
    })

    # --- Fig 1 & 2: KF Absorption Mechanism (A_default vs C_jerk_1e-5 vs E_jerk_1e-5_beta_50) ---
    for idx_s, seq in enumerate(DEV_SEQS):
        dA = load_kf_csv(mech_root / "A_default" / seq / "kf_mirror.csv")
        dC = load_kf_csv(mech_root / "C_jerk_1e-5" / seq / "kf_mirror.csv")
        dE = load_kf_csv(mech_root / "E_jerk_1e-5_beta_50" / seq / "kf_mirror.csv")
        dB = load_kf_csv(mech_root / "B_nobeta" / seq / "kf_mirror.csv")

        fig, axes = plt.subplots(2, 2, figsize=(13, 8.5), sharex=True)
        fig.suptitle(f"RKO-LIO Body-Accel KF Absorption Diagnostic — {seq}", fontsize=13, fontweight="bold")

        # (a) |KF mean| (raw + 5s smoothed) vs true gravity error |dg_world| & g*sin(tilt_drift)
        ax = axes[0, 0]
        ax.plot(dA["t_rel_s"], dA["kf_mean_norm"], color="#1f77b4", alpha=0.22, lw=0.9, label="A (jerk=3): |KF mean| raw")
        ax.plot(dA["t_rel_s"], dA["kf_mean_5s_norm"], color="#1f77b4", lw=1.8, label="A (jerk=3): ||KF mean|| (5s avg)")
        ax.plot(dA["t_rel_s"], dA["dg_world_norm"], color="#1f77b4", ls="--", lw=1.8, label="A (jerk=3): |g×δ_world|")
        ax.plot(dC["t_rel_s"], dC["kf_mean_5s_norm"], color="#d62728", lw=1.8, label="C (jerk=1e-5): ||KF mean|| (5s avg)")
        ax.plot(dC["t_rel_s"], dC["dg_world_norm"], color="#d62728", ls="--", lw=1.8, label="C (jerk=1e-5): |g×δ_world|")
        ax.plot(dA["t_rel_s"], dA["g_sin_drift_tilt"], color="#2ca02c", ls=":", lw=1.4, label="A: g·sin(tilt_drift_t0)")
        ax.set_ylabel("Acceleration norm (m/s²)")
        ax.set_title("(a) |KF Mean| vs True Gravity Error |g×δ|")
        ax.legend(fontsize=7.5, loc="upper left")

        # (b) Cosine similarity cos(KF mean, dg_world) & KF Gain K
        ax = axes[0, 1]
        k_sm = np.ones(11) / 11.0
        cosA = np.convolve(dA["cos_kf_dg"], k_sm, mode="same")
        cosC = np.convolve(dC["cos_kf_dg"], k_sm, mode="same")
        ax.plot(dA["t_rel_s"], cosA, color="#1f77b4", label="A (jerk=3): cos(KF, δg)")
        ax.plot(dC["t_rel_s"], cosC, color="#d62728", label="C (jerk=1e-5): cos(KF, δg)")
        ax.axhline(1.0, color="gray", ls=":", lw=0.8)
        ax.axhline(0.0, color="gray", ls=":", lw=0.8)
        ax.set_ylim(-1.05, 1.15)
        ax.set_ylabel("cos(KF mean, δg_world) [1s smooth]")
        ax2 = ax.twinx()
        ax2.semilogy(dA["t_rel_s"][1:], dA["kf_gain"][1:], color="#1f77b4", ls=":", alpha=0.6, label="A: KF gain K")
        ax2.semilogy(dC["t_rel_s"][1:], dC["kf_gain"][1:], color="#d62728", ls=":", alpha=0.6, label="C: KF gain K")
        ax2.set_ylabel("Kalman Gain K (log scale)")
        ax.set_title("(b) Vector Alignment cos(KF, δg) & KF Gain K")
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower left")

        # (c) Pre-ICP orientation residual norm
        ax = axes[1, 0]
        resA = np.convolve(np.nan_to_num(dA["ori_res_pre_norm"]), k_sm, mode="same")
        resC = np.convolve(np.nan_to_num(dC["ori_res_pre_norm"]), k_sm, mode="same")
        resE = np.convolve(np.nan_to_num(dE["ori_res_pre_norm"]), k_sm, mode="same")
        ax.plot(dA["t_rel_s"], resA, color="#1f77b4", label="A (jerk=3, β=200)")
        ax.plot(dC["t_rel_s"], resC, color="#d62728", label="C (jerk=1e-5, β=200)")
        ax.plot(dE["t_rel_s"], resE, color="#9467bd", label="E (jerk=1e-5, β=50)")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("||r_ori|| pre-ICP (m/s², 1s smooth)")
        ax.set_title("(c) Orientation Constraint Residual ||Rᵀ(-g) - g_local||")
        ax.legend(fontsize=8)

        # (d) Tilt comparison
        ax = axes[1, 1]
        ax.plot(dB["t_rel_s"], dB["world_tilt_deg"], color="black", ls="--", label="B (β=-1): world tilt")
        ax.plot(dA["t_rel_s"], dA["world_tilt_deg"], color="#1f77b4", label="A (jerk=3, β=200): world tilt")
        ax.plot(dC["t_rel_s"], dC["world_tilt_deg"], color="#d62728", label="C (jerk=1e-5, β=200): world tilt")
        ax.plot(dE["t_rel_s"], dE["world_tilt_deg"], color="#9467bd", label="E (jerk=1e-5, β=50): world tilt")
        ax.plot(dA["t_rel_s"], dA["drift_tilt_deg"], color="#1f77b4", ls=":", alpha=0.7, label="A: t0-zeroed tilt drift")
        ax.plot(dC["t_rel_s"], dC["drift_tilt_deg"], color="#d62728", ls=":", alpha=0.7, label="C: t0-zeroed tilt drift")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Tilt Error (deg)")
        ax.set_title("(d) Absolute World Tilt vs t0-Zeroed Tilt Drift")
        ax.legend(fontsize=7.5, loc="upper left")

        plt.tight_layout(rect=[0, 0, 1, 0.96])
        fig.savefig(mech_root / f"fig{idx_s+1}_kf_absorption_{seq}.png", dpi=160)
        plt.close(fig)

    # --- Fig 3: Parameter sweep (jerk & min_beta) across Beltway1 & ParkingGarage1 ---
    jerk_cfgs = ["A_default", "C_jerk_0p3", "C_jerk_0p03", "C_jerk_0p003", "C_jerk_1e-5"]
    jerk_vals = [3.0, 0.3, 0.03, 0.003, 1e-5]
    beta_cfgs = ["B_nobeta", "A_default", "D_beta_50", "D_beta_20"]
    beta_labels = ["∞ (β=-1)", "200 (A)", "50 (D1)", "20 (D2)"]

    fig, axes = plt.subplots(3, 2, figsize=(12.5, 10.5))
    fig.suptitle("RKO-LIO Parameter Sweep: max_expected_jerk & min_beta (Dev Set)", fontsize=13, fontweight="bold")

    colors = {"Beltway1": "#1f77b4", "ParkingGarage1": "#ff7f0e"}
    markers = {"Beltway1": "o", "ParkingGarage1": "s"}

    for seq in DEV_SEQS:
        c, m = colors[seq], markers[seq]
        z4 = [summary[k][seq]["eval"]["yaw4dof_z_rmse_m"] for k in jerk_cfgs]
        zw = [summary[k][seq]["diag"]["world_4dof_z_rmse_m"] for k in jerk_cfgs]
        td = [summary[k][seq]["eval"]["tilt_drift_end_deg"] for k in jerk_cfgs]
        tw = [summary[k][seq]["diag"]["world_tilt_end_deg"] for k in jerk_cfgs]
        rpe = [summary[k][seq]["official"]["rpe_100m_m"] for k in jerk_cfgs]
        z4_B = summary["B_nobeta"][seq]["eval"]["yaw4dof_z_rmse_m"]
        rpe_B = summary["B_nobeta"][seq]["official"]["rpe_100m_m"]
        td_B = summary["B_nobeta"][seq]["eval"]["tilt_drift_end_deg"]

        axes[0, 0].semilogx(jerk_vals, z4, marker=m, color=c, label=f"{seq}: 4-DoF Z (t0-lvl)")
        axes[0, 0].semilogx(jerk_vals, zw, marker=m, color=c, ls="--", alpha=0.65, label=f"{seq}: 4-DoF Z (world)")
        axes[0, 0].axhline(z4_B, color=c, ls=":", alpha=0.5)

        axes[1, 0].semilogx(jerk_vals, td, marker=m, color=c, label=f"{seq}: tilt drift end (t0)")
        axes[1, 0].semilogx(jerk_vals, tw, marker=m, color=c, ls="--", alpha=0.65, label=f"{seq}: world tilt end")
        axes[1, 0].axhline(td_B, color=c, ls=":", alpha=0.5)

        axes[2, 0].semilogx(jerk_vals, rpe, marker=m, color=c, label=f"{seq}: 100m RPE (B={rpe_B:.3f})")
        axes[2, 0].axhline(rpe_B, color=c, ls=":", alpha=0.5)

    for r in range(3):
        axes[r, 0].invert_xaxis()
        axes[r, 0].legend(fontsize=8)
    axes[0, 0].set_title("max_expected_jerk Sweep (min_beta=200; dotted = B nobeta)")
    axes[0, 0].set_ylabel("4-DoF Z RMSE (m)")
    axes[1, 0].set_ylabel("End Tilt (deg)")
    axes[2, 0].set_ylabel("100 m RPE (m)")
    axes[2, 0].set_xlabel("max_expected_jerk (m/s³, decreasing →)")

    x_pos = np.arange(len(beta_cfgs) + 1)
    x_lbls = beta_labels + ["E (1e-5, 50)"]
    all_r_cfgs = beta_cfgs + ["E_jerk_1e-5_beta_50"]
    for seq in DEV_SEQS:
        c, m = colors[seq], markers[seq]
        z4 = [summary[k][seq]["eval"]["yaw4dof_z_rmse_m"] for k in all_r_cfgs]
        zw = [summary[k][seq]["diag"]["world_4dof_z_rmse_m"] for k in all_r_cfgs]
        td = [summary[k][seq]["eval"]["tilt_drift_end_deg"] for k in all_r_cfgs]
        tw = [summary[k][seq]["diag"]["world_tilt_end_deg"] for k in all_r_cfgs]
        rpe = [summary[k][seq]["official"]["rpe_100m_m"] for k in all_r_cfgs]

        axes[0, 1].plot(x_pos, z4, marker=m, color=c, label=f"{seq}: 4-DoF Z (t0-lvl)")
        axes[0, 1].plot(x_pos, zw, marker=m, color=c, ls="--", alpha=0.65, label=f"{seq}: 4-DoF Z (world)")
        axes[1, 1].plot(x_pos, td, marker=m, color=c, label=f"{seq}: tilt drift end (t0)")
        axes[1, 1].plot(x_pos, tw, marker=m, color=c, ls="--", alpha=0.65, label=f"{seq}: world tilt end")
        axes[2, 1].plot(x_pos, rpe, marker=m, color=c, label=f"{seq}: 100m RPE")

    for r in range(3):
        axes[r, 1].set_xticks(x_pos)
        axes[r, 1].set_xticklabels(x_lbls, fontsize=8.5)
        axes[r, 1].legend(fontsize=8)
    axes[0, 1].set_title("min_beta Sweep (jerk=3) + Combined E (jerk=1e-5, β=50)")
    axes[0, 1].set_ylabel("4-DoF Z RMSE (m)")
    axes[1, 1].set_ylabel("End Tilt (deg)")
    axes[2, 1].set_ylabel("100 m RPE (m)")
    axes[2, 1].set_xlabel("Configuration")

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(mech_root / "fig3_sweep_jerk_beta.png", dpi=160)
    plt.close(fig)

    # --- Fig 4: Z error & Tilt trajectories over distance ---
    sel_cfgs = [
        ("B_nobeta", "B (β=-1)", "black", "--"),
        ("A_default", "A (jerk=3, β=200)", "#1f77b4", "-"),
        ("C_jerk_0p03", "C (jerk=0.03)", "#2ca02c", "-"),
        ("C_jerk_1e-5", "C (jerk=1e-5)", "#d62728", "-"),
        ("D_beta_20", "D (jerk=3, β=20)", "#ff7f0e", "-."),
        ("E_jerk_1e-5_beta_50", "E (jerk=1e-5, β=50)", "#9467bd", "-"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.2))
    fig.suptitle("4-DoF Z Error & World Tilt Evolution vs Distance", fontsize=13, fontweight="bold")
    for col, seq in enumerate(DEV_SEQS):
        for cfg, lbl, color, ls in sel_cfgs:
            d = load_kf_csv(mech_root / cfg / seq / "kf_mirror.csv")
            axes[0, col].plot(d["dist_m"], d["z_err_world_4dof_m"], color=color, ls=ls, label=lbl)
            axes[1, col].plot(d["dist_m"], d["world_tilt_deg"], color=color, ls=ls, label=lbl)
        axes[0, col].set_title(f"{seq}: 4-DoF Z Error (RKO world frame, R_level=I)")
        axes[0, col].set_ylabel("Z Error (m)")
        axes[0, col].legend(fontsize=8)
        axes[1, col].set_title(f"{seq}: Absolute World Tilt vs True Gravity")
        axes[1, col].set_xlabel("Distance (m)")
        axes[1, col].set_ylabel("Tilt Error (deg)")
        axes[1, col].legend(fontsize=8)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(mech_root / "fig4_z_tilt_trajectories.png", dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument("--mech-root", type=pathlib.Path, default=REPO_ROOT / "outputs/rko_mech")
    p.add_argument("--smoke-root", type=pathlib.Path, default=REPO_ROOT / "outputs/rko")
    p.add_argument("--out-root", type=pathlib.Path, default=None)
    p.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    p.add_argument("--single-seq", type=str, default=None)
    p.add_argument("--single-dir", type=pathlib.Path, default=None)
    p.add_argument("--no-write", action="store_true")
    p.add_argument("--no-plots", action="store_true")
    args = p.parse_args()

    if args.single_seq and args.single_dir:
        res = evaluate_single_run(
            args.single_seq,
            args.single_dir,
            args.data_dir,
            write_files=not args.no_write,
            gt_cal=args.gt_cal,
            out_dir=args.out_root,
        )
        print(json.dumps(res, indent=2))
        return

    out_root = args.mech_root if args.out_root is None else args.out_root

    summary = {}
    summary["A_smoke"] = {}
    for seq in DEV_SEQS:
        sdir = args.smoke_root / seq
        if (sdir / "trajectory.tum").exists():
            summary["A_smoke"][seq] = evaluate_single_run(
                seq, sdir, args.data_dir, write_files=False, gt_cal=args.gt_cal
            )

    for cfg, lbl, jerk, beta in CONFIG_SPECS:
        summary[cfg] = {}
        for seq in DEV_SEQS:
            rdir = args.mech_root / cfg / seq
            if not (rdir / "trajectory.tum").exists():
                print(f"[WARN] Missing {rdir / 'trajectory.tum'}", file=sys.stderr)
                continue
            print(f"[eval] {cfg}/{seq} ...", flush=True)
            summary[cfg][seq] = evaluate_single_run(
                seq, rdir, args.data_dir, write_files=True, gt_cal=args.gt_cal, out_dir=out_root / cfg / seq
            )

    out_root.mkdir(parents=True, exist_ok=True)
    (out_root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    csv_rows = []
    all_keys = ["A_smoke"] + [c[0] for c in CONFIG_SPECS]
    for cfg in all_keys:
        for seq in DEV_SEQS:
            if seq not in summary.get(cfg, {}):
                continue
            item = summary[cfg][seq]
            ev, of, dg = item["eval"], item["official"], item["diag"]
            csv_rows.append({
                "cfg": cfg,
                "seq": seq,
                "jerk": dg["max_expected_jerk"],
                "min_beta": dg["min_beta"],
                "ape_total_m": of["ape_first_frame_m"],
                "ape_xy_m": of["ape_first_frame_xy_m"],
                "ape_z_m": of["ape_first_frame_z_m"],
                "rpe_100m_m": of["rpe_100m_m"],
                "kitti_pct": of["kitti_pct"],
                "yaw4dof_xy_m": ev["yaw4dof_xy_rmse_m"],
                "yaw4dof_z_rmse_m": ev["yaw4dof_z_rmse_m"],
                "yaw4dof_z_end_m": ev["yaw4dof_z_end_err_m"],
                "world_4dof_z_rmse_m": dg["world_4dof_z_rmse_m"],
                "world_4dof_z_end_m": dg["world_4dof_z_end_err_m"],
                "tilt_drift_rms_deg": ev["tilt_drift_rms_deg"],
                "tilt_drift_end_deg": ev["tilt_drift_end_deg"],
                "world_tilt_start_deg": dg["world_tilt_start_deg"],
                "world_tilt_rms_deg": dg["world_tilt_rms_deg"],
                "world_tilt_end_deg": dg["world_tilt_end_deg"],
                "beta_eff_median": dg["beta_eff_median"],
                "beta_eff_max": dg["beta_eff_max"],
                "kf_gain_median": dg["kf_gain_median"],
                "kf_mean_norm_end": dg["kf_mean_norm_end"],
                "dg_world_norm_end": dg["dg_world_norm_end"],
                "corr_kf_dg": dg["corr_kf_norm_vs_dg_world"],
                "corr_kf_5s_dg": dg["corr_kf_5s_vs_dg_world"],
                "kf_abs_ratio_med": dg["median_kf_absorption_ratio"],
                "median_cos_kf_dg": dg["median_cos_kf_dg_world"],
                "ori_res_pre_med": dg["ori_res_pre_median"],
                "wall_s": dg["wall_s"],
                "peak_rss_mib": dg["peak_rss_mib"],
            })

    if csv_rows:
        with open(out_root / "summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
            w.writeheader()
            w.writerows(csv_rows)

    if not args.no_plots:
        print("[plot] generating figures ...", flush=True)
        make_plots(out_root, summary)
        print("[plot] done.", flush=True)


if __name__ == "__main__":
    main()
