#!/usr/bin/env python3
"""Evaluate online VAG-FAST-LIO2 Bunker runs against RTK ENU ground truth."""
import argparse
import json
import pathlib
import numpy as np


def quat_xyzw_to_R(q):
    q = q / np.linalg.norm(q, axis=-1, keepdims=True)
    x, y, z, w = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w),
        2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w),
        2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y),
    ], axis=-1).reshape(q.shape[:-1] + (3, 3))


def align_vec_to_z(v):
    u = v / np.linalg.norm(v)
    z = np.array([0.0, 0.0, 1.0])
    c = float(np.clip(np.dot(u, z), -1.0, 1.0))
    if c > 1.0 - 1e-12:
        return np.eye(3)
    ax = np.cross(u, z)
    s = np.linalg.norm(ax)
    ax /= s
    K = np.array([[0.0, -ax[2], ax[1]], [ax[2], 0.0, -ax[0]], [-ax[1], ax[0], 0.0]])
    return np.eye(3) + K * s + (K @ K) * (1.0 - c)


def umeyama_se3(src, dst):
    sc = src - src.mean(0)
    dc = dst - dst.mean(0)
    U, _, Vt = np.linalg.svd(sc.T @ dc)
    D = np.eye(3)
    if np.linalg.det(Vt.T @ U.T) < 0:
        D[2, 2] = -1.0
    R = Vt.T @ D @ U.T
    t = dst.mean(0) - R @ src.mean(0)
    return R, t


def align_yaw_xyz(src, dst):
    sc = src[:, :2] - src[:, :2].mean(0)
    dc = dst[:, :2] - dst[:, :2].mean(0)
    a = np.sum(sc[:, 0] * dc[:, 0] + sc[:, 1] * dc[:, 1])
    b = np.sum(sc[:, 0] * dc[:, 1] - sc[:, 1] * dc[:, 0])
    yaw = np.arctan2(b, a)
    c, s = np.cos(yaw), np.sin(yaw)
    R = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    t = dst.mean(0) - R @ src.mean(0)
    return R, t


def load_states_safe(path):
    rows, counts = [], {}
    with open(path) as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) < 30:
                continue
            counts[len(parts)] = counts.get(len(parts), 0) + 1
            rows.append(parts)
    if not counts:
        return None
    m = max(counts, key=counts.get)
    return np.array([[float(x) for x in p] for p in rows if len(p) == m], dtype=np.float64)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bag-name", required=True)
    p.add_argument("--run-dir", type=pathlib.Path, required=True)
    p.add_argument("--const-pitch-deg", type=float, default=0.0)
    args = p.parse_args()

    gt_path = pathlib.Path(f"/workspace/results/bunker/ground_truth/{args.bag_name}-enu-positions.txt")
    gt = np.loadtxt(gt_path)
    gt_t, gt_p = gt[:, 0], gt[:, 1:4]

    tum = np.loadtxt(args.run_dir / "trajectory.tum")
    est_t, est_p, est_R = tum[:, 0], tum[:, 1:4], quat_xyzw_to_R(tum[:, 4:8])

    # Interpolate/associate to GT RTK timestamps (<= 0.15s)
    ie, ig = [], []
    for j, t in enumerate(gt_t):
        i = int(np.searchsorted(est_t, t))
        cands = [k for k in (i - 1, i) if 0 <= k < len(est_t)]
        if not cands:
            continue
        best = min(cands, key=lambda k: abs(est_t[k] - t))
        if abs(est_t[best] - t) <= 0.15:
            ie.append(best)
            ig.append(j)
    ie, ig = np.array(ie), np.array(ig)
    pe, Re, pg = est_p[ie], est_R[ie], gt_p[ig]

    # Causal initial gravity leveling (exact same convention as Odyssey!)
    state_info = {}
    R_lvl = np.eye(3)
    st_path = args.run_dir / "states.csv"
    if st_path.exists():
        st = load_states_safe(st_path)
        if st is not None:
            g0 = st[0, 51:54]
            g_end = st[-1, 51:54]
            ba_end = st[-1, 48:51]
            ba_max = float(np.linalg.norm(st[:, 48:51], axis=1).max())
            p_rad = np.radians(args.const_pitch_deg)
            c_, s_ = np.cos(p_rad), np.sin(p_rad)
            R_comp = np.array([[c_, 0.0, s_], [0.0, 1.0, 0.0], [-s_, 0.0, c_]])
            up0 = R_comp @ (-g0)
            R_lvl = align_vec_to_z(up0)
            cos_g = float(np.clip(np.dot(g0, g_end) / (np.linalg.norm(g0) * np.linalg.norm(g_end)), -1, 1))
            state_info = {
                "g_init": np.round(g0, 4).tolist(),
                "g_end": np.round(g_end, 4).tolist(),
                "g_drift_deg": round(float(np.degrees(np.arccos(cos_g))), 3),
                "ba_end": np.round(ba_end, 4).tolist(),
                "ba_max_norm": round(ba_max, 4),
            }

    pe_lvl = (R_lvl @ pe.T).T
    Re_lvl = np.einsum("ij,njk->nik", R_lvl, Re)

    # Raw Z (unleveled, same as Gate-0 baseline metric) AND leveled 4-DoF yaw+XYZ Z RMSE
    R_yaw_raw, t_yaw_raw = align_yaw_xyz(pe, pg)
    err_raw = (R_yaw_raw @ pe.T).T + t_yaw_raw - pg
    z_rmse_raw = float(np.sqrt(np.mean(err_raw[:, 2] ** 2)))
    xy_rmse_raw = float(np.sqrt(np.mean(err_raw[:, 0] ** 2 + err_raw[:, 1] ** 2)))

    R_yaw_lvl, t_yaw_lvl = align_yaw_xyz(pe_lvl, pg)
    err_lvl = (R_yaw_lvl @ pe_lvl.T).T + t_yaw_lvl - pg
    z_rmse_lvl = float(np.sqrt(np.mean(err_lvl[:, 2] ** 2)))
    xy_rmse_lvl = float(np.sqrt(np.mean(err_lvl[:, 0] ** 2 + err_lvl[:, 1] ** 2)))
    z_end_lvl = float((pe_lvl[-1, 2] - pe_lvl[0, 2]) - (pg[-1, 2] - pg[0, 2]))

    R_se3, t_se3 = umeyama_se3(pe_lvl, pg)
    err_se3 = (R_se3 @ pe_lvl.T).T + t_se3 - pg
    se3_ate = float(np.sqrt(np.mean(np.sum(err_se3 ** 2, axis=1))))

    # End tilt of Re_lvl relative to [0, 0, 1]
    end_tilt = float(np.degrees(np.arccos(np.clip(Re_lvl[-1, 2, 2], -1.0, 1.0))))
    end_roll = float(np.degrees(np.arctan2(Re_lvl[-1, 2, 1], Re_lvl[-1, 2, 2])))
    end_pitch = float(np.degrees(np.arcsin(np.clip(-Re_lvl[-1, 2, 0], -1.0, 1.0))))

    res = {
        "bag": args.bag_name,
        "run_dir": str(args.run_dir),
        "n_est": int(len(tum)),
        "n_assoc": int(len(ie)),
        "dist_gt_m": round(float(np.linalg.norm(np.diff(pg, axis=0), axis=1).sum()), 1),
        "se3_ate_rmse_m": round(se3_ate, 3),
        "yaw4dof_xy_rmse_m": round(xy_rmse_lvl, 3),
        "yaw4dof_z_rmse_m": round(z_rmse_lvl, 3),
        "yaw4dof_z_rmse_unleveled_m": round(z_rmse_raw, 3),
        "yaw4dof_z_end_err_m": round(z_end_lvl, 3),
        "end_roll_deg": round(end_roll, 2),
        "end_pitch_deg": round(end_pitch, 2),
        "end_tilt_deg": round(end_tilt, 2),
        "state_info": state_info,
    }
    (args.run_dir / "eval.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
