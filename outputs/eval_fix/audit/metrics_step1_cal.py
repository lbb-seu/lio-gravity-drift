#!/usr/bin/env python3
"""Official Odyssey metrics (APE total + leveled XY/Z, 100m RPE, KITTI%) for Step 1 dev-set runs.

Strictly enforces ADR-0001 dev-set allowlist (Beltway1, ParkingGarage1).
Uses the exact official metric definitions from scripts/step1/official_metrics_ref.py.
"""
import argparse
import json
import pathlib
import numpy as np

DEV_SEQS = {"Beltway1", "ParkingGarage1"}
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")


def q2R(q):
    x, y, z, w = q / np.linalg.norm(q)
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])


def align_vec_to_z(v: np.ndarray) -> np.ndarray:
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


def compute_gt_level_rotation(seq_dir: pathlib.Path, lt: np.ndarray, P: np.ndarray) -> np.ndarray:
    """Compute R_level_gt mapping GT world frame into gravity-up (+Z up) frame."""
    R_gt = P[:, :, :3]
    p_gt = P[:, :, 3]
    ref_imu = np.loadtxt(seq_dir / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_acc = ref_imu[:, 14:17]
    v_gt = np.gradient(p_gt, lt, axis=0)
    a_gt = np.gradient(v_gt, lt, axis=0)
    idx = np.clip(np.searchsorted(ref_t, lt), 0, len(ref_t) - 1)
    g_world_gt = (np.einsum("nij,nj->ni", R_gt, ref_acc[idx]) - a_gt).mean(0)
    return align_vec_to_z(g_world_gt)


def load_eg(seq: str, tum_file: pathlib.Path, data_dir: pathlib.Path = DATA_DIR):
    if seq not in DEV_SEQS:
        raise ValueError(f"ADR-0001 violation: sequence {seq!r} not in dev set {sorted(DEV_SEQS)}")
    seq_dir = data_dir / seq
    lt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    gf = seq_dir / "refsys/lidar_poses_ref.txt"
    P = np.loadtxt(gf).reshape(-1, 3, 4)
    n = min(len(lt), len(P))
    lt = lt[:n]
    P = P[:n]
    R_level_gt = compute_gt_level_rotation(seq_dir, lt, P)

    T = np.loadtxt(tum_file)
    if T.ndim == 1:
        T = T[None, :]
    idx = np.clip(np.searchsorted(lt, T[:, 0]), 1, n - 1)
    idx = np.where(np.abs(lt[idx - 1] - T[:, 0]) < np.abs(lt[idx] - T[:, 0]), idx - 1, idx)
    ok = np.abs(lt[idx] - T[:, 0]) < 0.02
    T = T[ok]
    idx = idx[ok]

    def H(R, p):
        M = np.eye(4)
        M[:3, :3] = R
        M[:3, 3] = p
        return M

    _DR_CAL = np.array([
    [0.999949778437848, -0.008477440277261, -0.005345428743046],
    [0.008466900377659,  0.999962172413206, -0.001991316313476],
    [0.005362107803497,  0.001945957093817,  0.999983730393096],
], dtype=np.float64)
    E = np.array([H(q2R(t[4:8]) @ _DR_CAL, t[1:4]) for t in T])
    G = np.array([H(P[i, :, :3], P[i, :, 3]) for i in idx])
    R_g0_lvl = R_level_gt @ G[0, :3, :3]
    E = np.linalg.inv(E[0]) @ E
    G = np.linalg.inv(G[0]) @ G
    return E, G, lt[idx], R_g0_lvl


def ape_decomp(E: np.ndarray, G: np.ndarray, R_g0_lvl: np.ndarray):
    err_body0 = E[:, :3, 3] - G[:, :3, 3]
    # Rotate into gravity-leveled ENU frame (orthogonal -> preserves total 3D norm identically!)
    err_lvl = (R_g0_lvl @ err_body0.T).T
    total = float(np.sqrt(np.mean(np.sum(err_body0 ** 2, axis=1))))
    xy_lvl = float(np.sqrt(np.mean(err_lvl[:, 0] ** 2 + err_lvl[:, 1] ** 2)))
    z_lvl = float(np.sqrt(np.mean(err_lvl[:, 2] ** 2)))
    xy_body0 = float(np.sqrt(np.mean(err_body0[:, 0] ** 2 + err_body0[:, 1] ** 2)))
    z_body0 = float(np.sqrt(np.mean(err_body0[:, 2] ** 2)))
    return {
        "ape_t0_m": round(total, 4),
        "ape_t0_xy_m": round(xy_lvl, 4),
        "ape_t0_z_m": round(z_lvl, 4),
        "ape_t0_xy_body0_m": round(xy_body0, 4),
        "ape_t0_z_body0_m": round(z_body0, 4),
    }


def dist_cum(G: np.ndarray) -> np.ndarray:
    return np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(G[:, :3, 3], axis=0), axis=1))]


def rpe_100m(E: np.ndarray, G: np.ndarray, delta: float = 100.0):
    d = dist_cum(G)
    i = 0
    errs = []
    segs = []
    while True:
        j = int(np.searchsorted(d, d[i] + delta))
        if j >= len(d):
            break
        dE = np.linalg.inv(E[i]) @ E[j]
        dG = np.linalg.inv(G[i]) @ G[j]
        e = float(np.linalg.norm((np.linalg.inv(dG) @ dE)[:3, 3]))
        errs.append(e)
        segs.append((i, j, float(d[i]), float(d[j]), e))
        i = j
    return float(np.sqrt(np.mean(np.square(errs)))), segs


def kitti_pct(E: np.ndarray, G: np.ndarray) -> float:
    d = dist_cum(G)
    errs = []
    for i in range(0, len(d), 10):
        for L in range(100, 801, 100):
            j = int(np.searchsorted(d, d[i] + L))
            if j >= len(d):
                continue
            dE = np.linalg.inv(E[i]) @ E[j]
            dG = np.linalg.inv(G[i]) @ G[j]
            errs.append(np.linalg.norm((np.linalg.inv(dG) @ dE)[:3, 3]) / L * 100.0)
    return float(np.mean(errs))


def eval_official(seq: str, run_dir: pathlib.Path, data_dir: pathlib.Path = DATA_DIR):
    tum = run_dir / "trajectory.tum"
    E, G, t_assoc, R_g0_lvl = load_eg(seq, tum, data_dir=data_dir)
    ap = ape_decomp(E, G, R_g0_lvl)
    rpe_val, segs = rpe_100m(E, G, delta=100.0)
    kitti_val = kitti_pct(E, G)
    res = {
        "seq": seq,
        "n_assoc_official": int(len(E)),
        "dist_m_official": round(float(dist_cum(G)[-1]), 2),
        **ap,
        "rpe_100m_m": round(rpe_val, 4),
        "rpe_100m_n_segs": len(segs),
        "kitti_pct": round(kitti_val, 4),
    }
    pass
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--seq", required=True)
    p.add_argument("--run-dir", type=pathlib.Path, required=True)
    p.add_argument("--data-dir", type=pathlib.Path, default=DATA_DIR)
    args = p.parse_args()
    res = eval_official(args.seq, args.run_dir, data_dir=args.data_dir)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
