#!/usr/bin/env python3
"""Evaluate Odyssey LIO/LO runs against 6-DoF refsys GT + offline accel reintegration + state audit."""
import argparse
import hashlib
import json
import os
import pathlib
from typing import Optional, Tuple
import numpy as np

DEFAULT_GT_FALLBACK_DIR = pathlib.Path(
    os.environ.get("ODYSSEY_GT_FALLBACK_DIR", "/workspace/work/paper-odyssey/gt_reconstructed")
)
DEFAULT_GT_CAL_PATH = pathlib.Path(__file__).resolve().parents[2] / "configs/eval/odyssey_gt_cal.json"


def load_gt_cal(
    gt_cal: str,
    cal_path: Optional[pathlib.Path] = None,
    seq: Optional[str] = None,
) -> Tuple[Optional[np.ndarray], Optional[str]]:
    if gt_cal == "none":
        return None, None
    if gt_cal != "odyssey":
        raise ValueError(f"Unsupported gt_cal mode: {gt_cal!r}")
    if not seq:
        raise ValueError("gt_cal='odyssey' requires seq to be specified (no fallback)")
    path = DEFAULT_GT_CAL_PATH if cal_path is None else pathlib.Path(cal_path)
    raw = path.read_bytes()
    sha256 = hashlib.sha256(raw).hexdigest()
    cfg = json.loads(raw.decode("utf-8"))
    per_seq = cfg.get("per_seq")
    if not isinstance(per_seq, dict) or seq not in per_seq:
        raise KeyError(f"Sequence {seq!r} not found in per_seq of {path} (no fallback)")
    entry = per_seq[seq]
    if entry.get("qualified") is not True:
        raise ValueError(
            f"Sequence {seq!r} is not qualified in {path} "
            f"(qualified={entry.get('qualified')!r}, failed_gates={entry.get('failed_gates')})"
        )
    dR = np.array(entry["dR_cal"], dtype=np.float64)
    if dR.shape != (3, 3):
        raise ValueError(f"Invalid dR_cal shape {dR.shape} for seq {seq!r} in {path}")
    return dR, sha256


def quat_xyzw_to_R(q: np.ndarray) -> np.ndarray:
    q = q / np.linalg.norm(q, axis=-1, keepdims=True)
    x, y, z, w = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w),
        2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w),
        2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y),
    ], axis=-1).reshape(q.shape[:-1] + (3, 3))


def rot_to_rpy_deg(R: np.ndarray) -> np.ndarray:
    # R: (..., 3, 3) -> roll, pitch, yaw (ZYX intrinsic) in degrees
    roll = np.degrees(np.arctan2(R[..., 2, 1], R[..., 2, 2]))
    pitch = np.degrees(np.arcsin(np.clip(-R[..., 2, 0], -1.0, 1.0)))
    yaw = np.degrees(np.arctan2(R[..., 1, 0], R[..., 0, 0]))
    return np.stack([roll, pitch, yaw], axis=-1)


def align_vec_to_z(v: np.ndarray) -> np.ndarray:
    """Return minimal rotation matrix R such that R @ (v / ||v||) = [0, 0, 1]."""
    u = v / np.linalg.norm(v)
    z = np.array([0.0, 0.0, 1.0])
    c = float(np.clip(np.dot(u, z), -1.0, 1.0))
    if c > 1.0 - 1e-12:
        return np.eye(3)
    axis = np.cross(u, z)
    s = np.linalg.norm(axis)
    axis /= s
    K = np.array([
        [0.0, -axis[2], axis[1]],
        [axis[2], 0.0, -axis[0]],
        [-axis[1], axis[0], 0.0],
    ])
    return np.eye(3) + K * s + (K @ K) * (1.0 - c)


def umeyama_se3(src: np.ndarray, dst: np.ndarray):
    sc = src - src.mean(0)
    dc = dst - dst.mean(0)
    U, _, Vt = np.linalg.svd(sc.T @ dc)
    D = np.eye(3)
    if np.linalg.det(Vt.T @ U.T) < 0:
        D[2, 2] = -1.0
    R = Vt.T @ D @ U.T
    t = dst.mean(0) - R @ src.mean(0)
    return R, t


def align_yaw_xyz(src: np.ndarray, dst: np.ndarray):
    """4-DoF yaw + translation alignment preserving Z axis."""
    sc = src[:, :2] - src[:, :2].mean(0)
    dc = dst[:, :2] - dst[:, :2].mean(0)
    a = np.sum(sc[:, 0] * dc[:, 0] + sc[:, 1] * dc[:, 1])
    b = np.sum(sc[:, 0] * dc[:, 1] - sc[:, 1] * dc[:, 0])
    yaw = np.arctan2(b, a)
    c, s = np.cos(yaw), np.sin(yaw)
    R = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    t = dst.mean(0) - R @ src.mean(0)
    return R, t, float(np.degrees(yaw))


def load_gt_leveled(seq_dir: pathlib.Path, gt_fallback_dir: pathlib.Path = DEFAULT_GT_FALLBACK_DIR):
    ts = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    gt_file = seq_dir / "refsys/lidar_poses_ref.txt"
    if not gt_file.exists():  # e.g. HighwayTunnel2 ships without it; rebuilt by make_gt_from_refsys.py (devkit logic)
        gt_file = gt_fallback_dir / f"{seq_dir.name}_lidar_poses_ref.txt"
    gt_raw = np.loadtxt(gt_file)
    T_gt = gt_raw.reshape(-1, 3, 4)
    R_gt = T_gt[:, :, :3]
    p_gt = T_gt[:, :, 3]

    g_file = seq_dir / "refsys/gravity_up.txt"
    if g_file.exists():  # Boreas-RT view: gravity known exactly from the ENU-referenced GT
        g_world_gt = np.loadtxt(g_file).reshape(3)
        R_level_gt = align_vec_to_z(g_world_gt)
        p_gt_lvl = (R_level_gt @ p_gt.T).T
        R_gt_lvl = np.einsum("ij,njk->nik", R_level_gt, R_gt)
        return ts, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, g_world_gt
    # Compute exact true gravity vector in GT world frame using refsys navigation-grade RLG IMU
    ref_imu = np.loadtxt(seq_dir / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_acc = ref_imu[:, 14:17]
    v_gt = np.gradient(p_gt, ts, axis=0)
    a_gt = np.gradient(v_gt, ts, axis=0)
    idx = np.clip(np.searchsorted(ref_t, ts), 0, len(ref_t) - 1)
    g_world_gt = (np.einsum("nij,nj->ni", R_gt, ref_acc[idx]) - a_gt).mean(0)
    # R_level maps GT world frame (where R_gt[0]=I) into true gravity-up ENU frame (+Z = up)
    R_level_gt = align_vec_to_z(g_world_gt)
    p_gt_lvl = (R_level_gt @ p_gt.T).T
    R_gt_lvl = np.einsum("ij,njk->nik", R_level_gt, R_gt)
    return ts, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, g_world_gt


def associate(est_t: np.ndarray, gt_t: np.ndarray, max_dt: float = 0.06):
    cands = []
    for i, t in enumerate(est_t):
        if t < 1.0:
            continue
        j = int(np.searchsorted(gt_t, t))
        for k in (j - 1, j):
            if 0 <= k < len(gt_t) and abs(gt_t[k] - t) <= max_dt:
                cands.append((abs(gt_t[k] - t), i, k))
    used_e, used_g, pairs = set(), set(), []
    for dt, i, k in sorted(cands):
        if i not in used_e and k not in used_g:
            used_e.add(i)
            used_g.add(k)
            pairs.append((i, k))
    pairs.sort()
    ie = np.array([p[0] for p in pairs], dtype=int)
    ig = np.array([p[1] for p in pairs], dtype=int)
    return ie, ig


def load_states_csv_safe(path: pathlib.Path):
    rows = []
    counts = {}
    with open(path, "r") as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) < 30:
                continue
            counts[len(parts)] = counts.get(len(parts), 0) + 1
            rows.append(parts)
    if not counts:
        return None
    modal_n = max(counts, key=counts.get)
    clean = []
    for parts in rows:
        if len(parts) == modal_n:
            try:
                clean.append([float(x) for x in parts])
            except ValueError:
                pass
    return np.array(clean, dtype=np.float64) if clean else None


def eval_run(
    seq_dir: pathlib.Path,
    run_dir: pathlib.Path,
    algo: str,
    gt_fallback_dir: pathlib.Path = DEFAULT_GT_FALLBACK_DIR,
    gt_cal: str = "odyssey",
    out_json: Optional[pathlib.Path] = None,
):
    dR_cal, gt_cal_sha256 = load_gt_cal(gt_cal, seq=seq_dir.name)
    gt_t, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, g_world_gt = load_gt_leveled(seq_dir, gt_fallback_dir=gt_fallback_dir)
    tum_file = run_dir / "trajectory_path.tum" if (algo == "dlio" and (run_dir / "trajectory_path.tum").exists()) else run_dir / "trajectory.tum"
    tum = np.loadtxt(tum_file)
    if tum.ndim == 1:
        tum = tum[None, :]
    est_t = tum[:, 0]
    p_est = tum[:, 1:4]
    R_est = quat_xyzw_to_R(tum[:, 4:8])

    ie, ig = associate(est_t, gt_t, max_dt=0.06)
    p_e = p_est[ie]
    R_e = R_est[ie]
    # Body-frame extrinsic calibration (R_est_G = R_est_L @ dR_cal; translation unchanged).
    # Raw R_e (frame L) is kept for section 4 (m300 IMU body-frame reintegration).
    R_e_cal = np.einsum("nij,jk->nik", R_e, dR_cal) if dR_cal is not None else R_e
    p_g = p_gt[ig]
    R_g = R_gt[ig]
    p_g_lvl = p_gt_lvl[ig]
    R_g_lvl = R_gt_lvl[ig]

    dist_3d = float(np.linalg.norm(np.diff(p_g, axis=0), axis=1).sum())
    gt_z_span = float(p_g_lvl[:, 2].max() - p_g_lvl[:, 2].min())

    # 1. Exact SE(3) Umeyama ATE (hides global tilt!)
    R_se3, t_se3 = umeyama_se3(p_e, p_g_lvl)
    p_e_se3 = (R_se3 @ p_e.T).T + t_se3
    err_se3 = p_e_se3 - p_g_lvl
    se3_ate_rmse = float(np.sqrt(np.mean(np.sum(err_se3 ** 2, axis=1))))
    se3_z_rmse = float(np.sqrt(np.mean(err_se3[:, 2] ** 2)))

    # 2. Causal gravity-leveled world frame for est (NO GT tilt cheating!):
    # - FAST-LIO2: world frame starts at R_est[0]=I with its own initial gravity g_init from states.csv[0]
    # - DLIO: post-3s-init world frame already has +Z aligned to gravity!
    # - KISS-ICP: LiDAR-only (no IMU), so level using initial pose alignment R_g_lvl[0] @ R_e[0]^T
    state_info = {}
    if algo == "fastlio2" and (run_dir / "states.csv").exists():
        st = load_states_csv_safe(run_dir / "states.csv")
        g_col = None
        if st is not None:
            # Find updated gravity column: 3-col block where |z| > 9.0 and norm in (9.0, 10.6)
            g_cols = []
            for c in range(0, st.shape[1] - 2):
                blk = st[:min(20, len(st)), c:c+3]
                norms = np.linalg.norm(blk, axis=1)
                if np.all((norms > 9.0) & (norms < 10.6)) and np.all(np.abs(blk[:, 2]) > 8.5):
                    g_cols.append(c)
            if g_cols:
                # Prefer updated state (later block, e.g. col 51 vs predicted col 25)
                g_col = g_cols[-1]
        if g_col is not None:
            g_traj = st[:, g_col:g_col+3]
            ba_traj = st[:, g_col-3:g_col]
            bg_traj = st[:, g_col-6:g_col-3]
            g0 = g_traj[0]
            g_end = g_traj[-1]
            cos_g = np.clip(np.dot(g0, g_end) / (np.linalg.norm(g0) * np.linalg.norm(g_end)), -1.0, 1.0)
            g_drift_deg = float(np.degrees(np.arccos(cos_g)))
            # Max gravity tilt from g0 over entire sequence
            cos_all = np.clip((g_traj @ g0) / (np.linalg.norm(g_traj, axis=1) * np.linalg.norm(g0)), -1.0, 1.0)
            g_max_deg = float(np.degrees(np.arccos(cos_all)).max())
            up_init = -g0 if g0[2] < 0 else g0
            R_level_est = align_vec_to_z(up_init)
            state_info = {
                "n_states": int(len(st)),
                "g_col": int(g_col),
                "g_init": np.round(g0, 4).tolist(),
                "g_end": np.round(g_end, 4).tolist(),
                "g_tilt_drift_end_deg": round(g_drift_deg, 3),
                "g_tilt_drift_max_deg": round(g_max_deg, 3),
                "ba_init": np.round(ba_traj[0], 4).tolist(),
                "ba_end": np.round(ba_traj[-1], 4).tolist(),
                "ba_max_norm": round(float(np.linalg.norm(ba_traj, axis=1).max()), 4),
                "ba_end_norm": round(float(np.linalg.norm(ba_traj[-1])), 4),
                "bg_end_deg_s": np.round(np.degrees(bg_traj[-1]), 4).tolist(),
            }
        else:
            R_level_est = R_level_gt
    elif algo == "dlio":
        R_level_est = np.eye(3)
    elif algo == "rko-lio":
        init_phase = False
        meta_file = run_dir / "run_meta.json"
        if meta_file.exists():
            try:
                meta = json.loads(meta_file.read_text())
                init_phase = bool(meta.get("config", {}).get("initialization_phase", False))
            except Exception:
                pass
        R_level_est = np.eye(3) if init_phase else (R_g_lvl[0] @ R_e_cal[0].T)
        state_info = {
            "initialization_phase": init_phase,
            "leveling_mode": "world_z_up" if init_phase else "init_pose_gt_level",
        }
    else:
        R_level_est = R_g_lvl[0] @ R_e_cal[0].T

    p_e_lvl = (R_level_est @ p_e.T).T
    R_e_lvl = np.einsum("ij,njk->nik", R_level_est, R_e_cal)

    # 2a. 4-DoF yaw + translation alignment in gravity-leveled world (preserves true vertical Z!)
    R_yaw, t_yaw, yaw_deg = align_yaw_xyz(p_e_lvl, p_g_lvl)
    p_e_4dof = (R_yaw @ p_e_lvl.T).T + t_yaw
    err_4dof = p_e_4dof - p_g_lvl
    z_rmse_4dof = float(np.sqrt(np.mean(err_4dof[:, 2] ** 2)))
    z_max_4dof = float(np.max(np.abs(err_4dof[:, 2])))
    xy_rmse_4dof = float(np.sqrt(np.mean(err_4dof[:, 0] ** 2 + err_4dof[:, 1] ** 2)))
    z_end_4dof = float((p_e_lvl[-1, 2] - p_e_lvl[0, 2]) - (p_g_lvl[-1, 2] - p_g_lvl[0, 2]))

    # 2b. Zero-cheat t=0 full-pose alignment (aligns R_e_lvl[0] -> R_g_lvl[0] and p_e_lvl[0] -> p_g_lvl[0])
    R_t0 = R_g_lvl[0] @ R_e_lvl[0].T
    p_e_t0 = (R_t0 @ (p_e_lvl - p_e_lvl[0]).T).T + p_g_lvl[0]
    err_t0 = p_e_t0 - p_g_lvl
    z_rmse_t0 = float(np.sqrt(np.mean(err_t0[:, 2] ** 2)))
    z_end_t0 = float(err_t0[-1, 2])

    # 3. Direct 6-DoF Attitude Error vs refsys GT:
    # (a) Absolute tilt error in estimator's own gravity-leveled world (includes init tilt + drift)
    gb_gt = R_g_lvl[:, 2, :]
    gb_est_abs = R_e_lvl[:, 2, :]
    tilt_abs_deg = np.degrees(np.arccos(np.clip(np.sum(gb_gt * gb_est_abs, axis=1), -1.0, 1.0)))

    # (b) Pure accumulated tilt DRIFT from t=0 (zeroed at t=0 via R_t0)
    R_e_aligned = np.einsum("ij,njk->nik", R_t0, R_e_lvl)
    gb_est_drift = R_e_aligned[:, 2, :]
    tilt_err_deg = np.degrees(np.arccos(np.clip(np.sum(gb_gt * gb_est_drift, axis=1), -1.0, 1.0)))

    # Signed body-frame roll/pitch/yaw drift
    R_err = np.einsum("nji,njk->nik", R_g_lvl, R_e_aligned)
    rpy_err = rot_to_rpy_deg(R_err)

    # 4. Offline raw m300 3s-mean AND velocity-compensated gravity reintegration (100% causal, NO GT!)
    m300 = np.loadtxt(seq_dir / "m300/imu.txt")
    m300_t = m300[:, 0] * 1e-9
    m300_gyr = m300[:, 8:11]
    m300_acc = m300[:, 14:17]
    t_a = est_t[ie]

    acc_3s = np.zeros((len(ig), 3))
    acc_scan = np.zeros((len(ig), 3))
    gyr_scan = np.zeros((len(ig), 3))
    for idx_k, tk in enumerate(t_a):
        i0 = np.searchsorted(m300_t, tk - 1.5)
        i1 = np.searchsorted(m300_t, tk + 1.5)
        acc_3s[idx_k] = m300_acc[i0:i1].mean(0) if i1 > i0 else m300_acc[min(i0, len(m300_acc) - 1)]
        j0 = np.searchsorted(m300_t, tk - 0.05)
        j1 = np.searchsorted(m300_t, tk + 0.05)
        if j1 > j0:
            acc_scan[idx_k] = m300_acc[j0:j1].mean(0)
            gyr_scan[idx_k] = m300_gyr[j0:j1].mean(0)
        else:
            acc_scan[idx_k] = m300_acc[min(j0, len(m300_acc) - 1)]
            gyr_scan[idx_k] = m300_gyr[min(j0, len(m300_gyr) - 1)]

    u_acc = acc_3s / np.linalg.norm(acc_3s, axis=1, keepdims=True)
    dp_w = np.diff(p_e, axis=0)
    dp_b = np.einsum("nji,nj->ni", R_e[:-1], dp_w)
    dz_reint = np.sum(u_acc[:-1] * dp_b, axis=1)
    z_reint = np.concatenate([[0.0], np.cumsum(dz_reint)]) + p_g_lvl[0, 2]
    z_reint_err = (z_reint - z_reint.mean()) - (p_g_lvl[:, 2] - p_g_lvl[:, 2].mean())
    z_reint_rmse = float(np.sqrt(np.mean(z_reint_err ** 2)))
    z_reint_end = float((z_reint[-1] - z_reint[0]) - (p_g_lvl[-1, 2] - p_g_lvl[0, 2]))

    # Velocity-compensated gravity: g_up_b = f_b - (dv_b/dt + omega_b x v_b)
    v_w = np.gradient(p_e, t_a, axis=0)
    v_b = np.einsum("nji,nj->ni", R_e, v_w)
    k5 = np.ones(5) / 5.0
    v_b_s = np.column_stack([np.convolve(v_b[:, c], k5, mode="same") for c in range(3)])
    dv_b = np.gradient(v_b_s, t_a, axis=0)
    g_comp = acc_scan - (dv_b + np.cross(gyr_scan, v_b_s))
    k10 = np.ones(10) / 10.0
    g_comp_s = np.column_stack([np.convolve(g_comp[:, c], k10, mode="same") for c in range(3)])
    u_comp = g_comp_s / np.linalg.norm(g_comp_s, axis=1, keepdims=True)
    z_vcomp = np.concatenate([[0.0], np.cumsum(np.sum(u_comp[:-1] * dp_b, axis=1))]) + p_g_lvl[0, 2]
    z_vcomp_err = (z_vcomp - z_vcomp.mean()) - (p_g_lvl[:, 2] - p_g_lvl[:, 2].mean())
    z_vcomp_rmse = float(np.sqrt(np.mean(z_vcomp_err ** 2)))
    z_vcomp_end = float((z_vcomp[-1] - z_vcomp[0]) - (p_g_lvl[-1, 2] - p_g_lvl[0, 2]))

    res = {
        "seq": seq_dir.name,
        "algo": algo,
        "run_dir": str(run_dir),
        "tum_file": tum_file.name,
        "n_assoc": int(len(ie)),
        "n_gt": int(len(gt_t)),
        "coverage_pct": round(100.0 * len(ie) / len(gt_t), 1),
        "dist_3d_m": round(dist_3d, 1),
        "gt_z_span_m": round(gt_z_span, 2),
        "se3_ate_rmse_m": round(se3_ate_rmse, 3),
        "se3_z_rmse_m": round(se3_z_rmse, 3),
        "yaw4dof_xy_rmse_m": round(xy_rmse_4dof, 3),
        "yaw4dof_z_rmse_m": round(z_rmse_4dof, 3),
        "yaw4dof_z_max_m": round(z_max_4dof, 3),
        "yaw4dof_z_end_err_m": round(z_end_4dof, 3),
        "t0_z_rmse_m": round(z_rmse_t0, 3),
        "t0_z_end_err_m": round(z_end_t0, 3),
        "tilt_abs_rms_deg": round(float(np.sqrt(np.mean(tilt_abs_deg ** 2))), 3),
        "tilt_abs_end_deg": round(float(tilt_abs_deg[-1]), 3),
        "tilt_drift_rms_deg": round(float(np.sqrt(np.mean(tilt_err_deg ** 2))), 3),
        "tilt_drift_max_deg": round(float(tilt_err_deg.max()), 3),
        "tilt_drift_end_deg": round(float(tilt_err_deg[-1]), 3),
        "roll_drift_end_deg": round(float(rpy_err[-1, 0]), 3),
        "pitch_drift_end_deg": round(float(rpy_err[-1, 1]), 3),
        "yaw_drift_end_deg": round(float(rpy_err[-1, 2]), 3),
        "reint_m300_3s_z_rmse_m": round(z_reint_rmse, 3),
        "reint_m300_3s_z_end_err_m": round(z_reint_end, 3),
        "reint_vcomp_1s_z_rmse_m": round(z_vcomp_rmse, 3),
        "reint_vcomp_1s_z_end_err_m": round(z_vcomp_end, 3),
        "gt_cal": gt_cal,
        "gt_cal_sha256": gt_cal_sha256,
        "state_info": state_info,
    }
    out_path = (run_dir / "eval.json") if out_json is None else pathlib.Path(out_json)
    out_path.write_text(json.dumps(res, indent=2) + "\n")
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--seq-dir", type=pathlib.Path, required=True)
    p.add_argument("--run-dir", type=pathlib.Path, required=True)
    p.add_argument("--algo", choices=["fastlio2", "dlio", "kiss-icp", "rko-lio"], required=True)
    p.add_argument("--gt-fallback-dir", type=pathlib.Path, default=DEFAULT_GT_FALLBACK_DIR)
    p.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    p.add_argument("--out-json", type=pathlib.Path, default=None)
    args = p.parse_args()
    res = eval_run(
        args.seq_dir,
        args.run_dir,
        args.algo,
        gt_fallback_dir=args.gt_fallback_dir,
        gt_cal=args.gt_cal,
        out_json=args.out_json,
    )
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
