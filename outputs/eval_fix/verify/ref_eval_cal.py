#!/usr/bin/env python3
"""Independent reference evaluator for Odyssey extrinsic calibration (Delta R_cal).

Strictly derived from first principles + CAL_APPEND.md + git HEAD eval_odyssey.py
and HEAD metrics_step1.py. Does NOT import or inspect EvalA's modified eval_odyssey.py.
"""
import json
import pathlib
import numpy as np

# Locked Delta R_cal from experiments/e5-insertion-hook/prelock/CAL_APPEND.md
# Maps vectors from GT body frame G (refsys) to LiDAR/IMU frame L (Ouster/m300): v^L = DELTA_R_CAL @ v^G.
# Right-multiplying estimated rotation R_ML by DELTA_R_CAL yields R_MG = R_ML @ DELTA_R_CAL.
DELTA_R_CAL = np.array([
    [ 0.999949778437848, -0.008477440277261, -0.005345428743046],
    [ 0.008466900377659,  0.999962172413206, -0.001991316313476],
    [ 0.005362107803497,  0.001945957093817,  0.999983730393096],
], dtype=np.float64)

DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
PROJECT_DIR = pathlib.Path("/project")

RUNS = [
    ("C0_Beltway1", "Beltway1", PROJECT_DIR / "outputs/e3/C0/Beltway1/rep1"),
    ("C0_ParkingGarage1", "ParkingGarage1", PROJECT_DIR / "outputs/e3/C0/ParkingGarage1/rep1"),
    ("A_FULL_Beltway1", "Beltway1", PROJECT_DIR / "outputs/e5/A_FULL/Beltway1/rep1"),
    ("A_FULL_ParkingGarage1", "ParkingGarage1", PROJECT_DIR / "outputs/e5/A_FULL/ParkingGarage1/rep1"),
    ("L050_Beltway1", "Beltway1", PROJECT_DIR / "outputs/step1/L050/Beltway1/rep1"),
    ("L050_ParkingGarage1", "ParkingGarage1", PROJECT_DIR / "outputs/step1/L050/ParkingGarage1/rep1"),
]


def verify_delta_r_cal():
    ortho_err = float(np.linalg.norm(DELTA_R_CAL.T @ DELTA_R_CAL - np.eye(3), "fro"))
    det_val = float(np.linalg.det(DELTA_R_CAL))
    assert ortho_err < 1e-12, f"DELTA_R_CAL not orthogonal: {ortho_err}"
    assert abs(det_val - 1.0) < 1e-12, f"DELTA_R_CAL det != 1: {det_val}"


def quat_xyzw_to_R(q: np.ndarray) -> np.ndarray:
    q = q / np.linalg.norm(q, axis=-1, keepdims=True)
    x, y, z, w = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w),
        2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w),
        2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y),
    ], axis=-1).reshape(q.shape[:-1] + (3, 3))


def rot_to_rpy_deg(R: np.ndarray) -> np.ndarray:
    """Intrinsic ZYX Euler angles (roll, pitch, yaw) in degrees."""
    roll = np.degrees(np.arctan2(R[..., 2, 1], R[..., 2, 2]))
    pitch = np.degrees(np.arcsin(np.clip(-R[..., 2, 0], -1.0, 1.0)))
    yaw = np.degrees(np.arctan2(R[..., 1, 0], R[..., 0, 0]))
    return np.stack([roll, pitch, yaw], axis=-1)


def align_vec_to_z(v: np.ndarray) -> np.ndarray:
    """Minimal rotation R in SO(3) mapping v / ||v|| to [0, 0, 1]."""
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


def align_yaw_xyz_4dof(src: np.ndarray, dst: np.ndarray):
    """4-DoF yaw + 3D translation alignment preserving +Z."""
    sc = src[:, :2] - src[:, :2].mean(0)
    dc = dst[:, :2] - dst[:, :2].mean(0)
    a = np.sum(sc[:, 0] * dc[:, 0] + sc[:, 1] * dc[:, 1])
    b = np.sum(sc[:, 0] * dc[:, 1] - sc[:, 1] * dc[:, 0])
    yaw = np.arctan2(b, a)
    c, s = np.cos(yaw), np.sin(yaw)
    R = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    t = dst.mean(0) - R @ src.mean(0)
    return R, t, float(np.degrees(yaw))


def load_gt_leveled(seq_dir: pathlib.Path):
    ts = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    gt_raw = np.loadtxt(seq_dir / "refsys/lidar_poses_ref.txt")
    T_gt = gt_raw.reshape(-1, 3, 4)
    n = min(len(ts), len(T_gt))
    ts = ts[:n]
    T_gt = T_gt[:n]
    R_gt = T_gt[:, :, :3]
    p_gt = T_gt[:, :, 3]

    ref_imu = np.loadtxt(seq_dir / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_acc = ref_imu[:, 14:17]
    v_gt = np.gradient(p_gt, ts, axis=0)
    a_gt = np.gradient(v_gt, ts, axis=0)
    idx = np.clip(np.searchsorted(ref_t, ts), 0, len(ref_t) - 1)
    g_world_gt = (np.einsum("nij,nj->ni", R_gt, ref_acc[idx]) - a_gt).mean(0)
    R_level_gt = align_vec_to_z(g_world_gt)
    p_gt_lvl = (R_level_gt @ p_gt.T).T
    R_gt_lvl = np.einsum("ij,njk->nik", R_level_gt, R_gt)
    return ts, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt


def associate_greedy(est_t: np.ndarray, gt_t: np.ndarray, max_dt: float = 0.06):
    """One-to-one greedy nearest-time association (matches HEAD eval_odyssey.py)."""
    cands = []
    for i, t in enumerate(est_t):
        if t < 1.0:
            continue
        j = int(np.searchsorted(gt_t, t))
        for k in (j - 1, j):
            if 0 <= k < len(gt_t) and abs(gt_t[k] - t) <= max_dt:
                cands.append((abs(gt_t[k] - t), i, k))
    used_e, used_g, pairs = set(), set(), []
    for _, i, k in sorted(cands):
        if i not in used_e and k not in used_g:
            used_e.add(i)
            used_g.add(k)
            pairs.append((i, k))
    pairs.sort()
    return np.array([p[0] for p in pairs], dtype=int), np.array([p[1] for p in pairs], dtype=int)


def associate_official(est_t: np.ndarray, gt_t: np.ndarray, max_dt: float = 0.02):
    """Nearest-time association (< 0.02 s, matches HEAD metrics_step1.py / official_metrics.py)."""
    n = len(gt_t)
    idx = np.clip(np.searchsorted(gt_t, est_t), 1, n - 1)
    idx = np.where(np.abs(gt_t[idx - 1] - est_t) < np.abs(gt_t[idx] - est_t), idx - 1, idx)
    ok = np.abs(gt_t[idx] - est_t) < max_dt
    return np.nonzero(ok)[0], idx[ok]


def load_states_g0(states_path: pathlib.Path) -> np.ndarray:
    rows = []
    counts = {}
    with open(states_path, "r") as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) < 30:
                continue
            counts[len(parts)] = counts.get(len(parts), 0) + 1
            rows.append(parts)
    modal_n = max(counts, key=counts.get)
    clean = []
    for parts in rows:
        if len(parts) == modal_n:
            try:
                clean.append([float(x) for x in parts])
            except ValueError:
                pass
    st = np.array(clean, dtype=np.float64)
    g_cols = []
    for c in range(0, st.shape[1] - 2):
        blk = st[:min(20, len(st)), c:c+3]
        norms = np.linalg.norm(blk, axis=1)
        if np.all((norms > 9.0) & (norms < 10.6)) and np.all(np.abs(blk[:, 2]) > 8.5):
            g_cols.append(c)
    g_col = g_cols[-1]
    return st[0, g_col:g_col+3]


def compute_rpe_100m(p_e: np.ndarray, R_e: np.ndarray, p_g: np.ndarray, R_g: np.ndarray, delta: float = 100.0):
    """Non-overlapping 100 m RPE (matches HEAD metrics_step1.py / official_metrics.py).

    dE = E_i^{-1} E_j has translation R_{e,i}^T (p_{e,j} - p_{e,i}).
    dG = G_i^{-1} G_j has translation R_{g,i}^T (p_{g,j} - p_{g,i}).
    ||(dG^{-1} dE)_t|| = ||t_{dE} - t_{dG}||.
    """
    d = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p_g, axis=0), axis=1))]
    i = 0
    errs = []
    while True:
        j = int(np.searchsorted(d, d[i] + delta))
        if j >= len(d):
            break
        t_dE = R_e[i].T @ (p_e[j] - p_e[i])
        t_dG = R_g[i].T @ (p_g[j] - p_g[i])
        errs.append(float(np.linalg.norm(t_dE - t_dG)))
        i = j
    return float(np.sqrt(np.mean(np.square(errs)))) if errs else float("nan"), len(errs)


def eval_single(seq_name: str, run_dir: pathlib.Path, gt_cache: dict, cal_mode: str):
    assert cal_mode in ("none", "odyssey")
    gt_t, p_gt, R_gt, p_gt_lvl, R_gt_lvl, _ = gt_cache[seq_name]

    tum = np.loadtxt(run_dir / "trajectory.tum")
    if tum.ndim == 1:
        tum = tum[None, :]
    est_t = tum[:, 0]
    p_est = tum[:, 1:4]
    R_est_raw = quat_xyzw_to_R(tum[:, 4:8])

    if cal_mode == "odyssey":
        R_est = np.einsum("nij,jk->nik", R_est_raw, DELTA_R_CAL)
    else:
        R_est = R_est_raw

    # --- 1. eval_odyssey.py metrics (greedy assoc, max_dt=0.06) ---
    ie, ig = associate_greedy(est_t, gt_t, max_dt=0.06)
    p_e = p_est[ie]
    R_e = R_est[ie]
    p_g = p_gt[ig]
    R_g = R_gt[ig]
    p_g_lvl = p_gt_lvl[ig]
    R_g_lvl = R_gt_lvl[ig]

    g0 = load_states_g0(run_dir / "states.csv")
    up_init = -g0 if g0[2] < 0 else g0
    R_level_est = align_vec_to_z(up_init)

    p_e_lvl = (R_level_est @ p_e.T).T
    R_e_lvl = np.einsum("ij,njk->nik", R_level_est, R_e)

    # 4-DoF APE (XY / Z)
    R_yaw, t_yaw, _ = align_yaw_xyz_4dof(p_e_lvl, p_g_lvl)
    p_e_4dof = (R_yaw @ p_e_lvl.T).T + t_yaw
    err_4dof = p_e_4dof - p_g_lvl
    yaw4dof_xy_rmse_m = float(np.sqrt(np.mean(err_4dof[:, 0] ** 2 + err_4dof[:, 1] ** 2)))
    yaw4dof_z_rmse_m = float(np.sqrt(np.mean(err_4dof[:, 2] ** 2)))
    yaw4dof_z_max_m = float(np.max(np.abs(err_4dof[:, 2])))
    yaw4dof_z_end_err_m = float((p_e_lvl[-1, 2] - p_e_lvl[0, 2]) - (p_g_lvl[-1, 2] - p_g_lvl[0, 2]))

    # t=0 full-pose alignment (also track t0_z_rmse_m for completeness)
    R_t0 = R_g_lvl[0] @ R_e_lvl[0].T
    p_e_t0 = (R_t0 @ (p_e_lvl - p_e_lvl[0]).T).T + p_g_lvl[0]
    err_t0 = p_e_t0 - p_g_lvl
    t0_z_rmse_m = float(np.sqrt(np.mean(err_t0[:, 2] ** 2)))
    t0_z_end_err_m = float(err_t0[-1, 2])

    # Absolute tilt error in leveled world: angle between R_g_lvl^T e_z and R_e_lvl^T e_z
    gb_gt = R_g_lvl[:, 2, :]
    gb_est_abs = R_e_lvl[:, 2, :]
    tilt_abs_deg = np.degrees(np.arccos(np.clip(np.sum(gb_gt * gb_est_abs, axis=1), -1.0, 1.0)))

    # Accumulated tilt drift from t=0: angle between R_g_lvl^T e_z and (R_t0 R_e_lvl)^T e_z
    R_e_aligned = np.einsum("ij,njk->nik", R_t0, R_e_lvl)
    gb_est_drift = R_e_aligned[:, 2, :]
    tilt_drift_deg = np.degrees(np.arccos(np.clip(np.sum(gb_gt * gb_est_drift, axis=1), -1.0, 1.0)))

    # Signed body-frame roll/pitch/yaw drift
    R_err = np.einsum("nji,njk->nik", R_g_lvl, R_e_aligned)
    rpy_err = rot_to_rpy_deg(R_err)

    # Diagnostic: start-to-end heading change in GT leveled world
    rpy_gt_0 = rot_to_rpy_deg(R_g_lvl[0])
    rpy_gt_end = rot_to_rpy_deg(R_g_lvl[-1])
    d_yaw_gt_end = float((rpy_gt_end[2] - rpy_gt_0[2] + 180.0) % 360.0 - 180.0)

    # --- 2. 100 m RPE ---
    # (a) Official association (< 0.02 s, matches HEAD metrics_step1.py)
    ie_off, ig_off = associate_official(est_t, gt_t, max_dt=0.02)
    rpe_100m_off, n_segs_off = compute_rpe_100m(p_est[ie_off], R_est[ie_off], p_gt[ig_off], R_gt[ig_off], 100.0)
    # (b) eval_odyssey greedy association (max_dt=0.06)
    rpe_100m_eval, n_segs_eval = compute_rpe_100m(p_e, R_e, p_g, R_g, 100.0)

    return {
        "n_assoc_eval": int(len(ie)),
        "n_assoc_official": int(len(ie_off)),
        "gt_delta_yaw_end_deg": round(d_yaw_gt_end, 4),
        "rpe_100m_m": rpe_100m_off,
        "rpe_100m_n_segs": int(n_segs_off),
        "rpe_100m_eval_assoc_m": rpe_100m_eval,
        "rpe_100m_eval_assoc_n_segs": int(n_segs_eval),
        "yaw4dof_xy_rmse_m": yaw4dof_xy_rmse_m,
        "yaw4dof_z_rmse_m": yaw4dof_z_rmse_m,
        "yaw4dof_z_max_m": yaw4dof_z_max_m,
        "yaw4dof_z_end_err_m": yaw4dof_z_end_err_m,
        "t0_z_rmse_m": t0_z_rmse_m,
        "t0_z_end_err_m": t0_z_end_err_m,
        "tilt_abs_rms_deg": float(np.sqrt(np.mean(tilt_abs_deg ** 2))),
        "tilt_abs_end_deg": float(tilt_abs_deg[-1]),
        "tilt_drift_rms_deg": float(np.sqrt(np.mean(tilt_drift_deg ** 2))),
        "tilt_drift_max_deg": float(tilt_drift_deg.max()),
        "tilt_drift_end_deg": float(tilt_drift_deg[-1]),
        "roll_drift_end_deg": float(rpy_err[-1, 0]),
        "pitch_drift_end_deg": float(rpy_err[-1, 1]),
        "yaw_drift_end_deg": float(rpy_err[-1, 2]),
    }


def main():
    verify_delta_r_cal()
    gt_cache = {}
    for seq in ("Beltway1", "ParkingGarage1"):
        gt_cache[seq] = load_gt_leveled(DATA_DIR / seq)

    out = {
        "host": "9950x",
        "delta_r_cal_source": "experiments/e5-insertion-hook/prelock/CAL_APPEND.md",
        "delta_r_cal": DELTA_R_CAL.tolist(),
        "runs": {},
    }

    for run_id, seq_name, run_dir in RUNS:
        res_none = eval_single(seq_name, run_dir, gt_cache, "none")
        res_cal = eval_single(seq_name, run_dir, gt_cache, "odyssey")
        diff = {}
        for k in res_none:
            if isinstance(res_none[k], float):
                diff[k] = res_cal[k] - res_none[k]
        out["runs"][run_id] = {
            "seq": seq_name,
            "run_dir": str(run_dir),
            "none": res_none,
            "odyssey": res_cal,
            "diff_cal_minus_none": diff,
        }

    out_path = PROJECT_DIR / "outputs/eval_fix/verify/ref_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {out_path}")
    for run_id, data in out["runs"].items():
        n = data["none"]
        c = data["odyssey"]
        print(
            f"{run_id:22s} | RPE: {n['rpe_100m_m']:.4f}->{c['rpe_100m_m']:.4f} | "
            f"XY4: {n['yaw4dof_xy_rmse_m']:.4f}->{c['yaw4dof_xy_rmse_m']:.4f} | "
            f"Z4: {n['yaw4dof_z_rmse_m']:.4f}->{c['yaw4dof_z_rmse_m']:.4f} | "
            f"tAbsR: {n['tilt_abs_rms_deg']:.4f}->{c['tilt_abs_rms_deg']:.4f} | "
            f"tDrR: {n['tilt_drift_rms_deg']:.4f}->{c['tilt_drift_rms_deg']:.4f} | "
            f"tDrE: {n['tilt_drift_end_deg']:.4f}->{c['tilt_drift_end_deg']:.4f} | "
            f"R/P/Y_end: ({n['roll_drift_end_deg']:.3f},{n['pitch_drift_end_deg']:.3f},{n['yaw_drift_end_deg']:.3f})->"
            f"({c['roll_drift_end_deg']:.3f},{c['pitch_drift_end_deg']:.3f},{c['yaw_drift_end_deg']:.3f}) | "
            f"dYawGT={n['gt_delta_yaw_end_deg']:.1f}"
        )


if __name__ == "__main__":
    main()
