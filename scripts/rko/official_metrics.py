#!/usr/bin/env python3
"""Odyssey official-style metrics (APE, 100 m RPE, KITTI %) adapted from scripts/step1/official_metrics_ref.py."""
import argparse
import json
import os
import pathlib
import numpy as np


def q2R(q):
    x, y, z, w = q / np.linalg.norm(q)
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])


def load(seq: str, traj_path: pathlib.Path, data_dir: pathlib.Path, gt_fallback_dir: pathlib.Path):
    lt = np.loadtxt(data_dir / seq / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    gf = data_dir / seq / "refsys/lidar_poses_ref.txt"
    if not gf.exists():
        gf = gt_fallback_dir / f"{seq}_lidar_poses_ref.txt"
    P = np.loadtxt(gf).reshape(-1, 3, 4)
    n = min(len(lt), len(P))
    lt = lt[:n]
    P = P[:n]
    T = np.loadtxt(traj_path)
    if T.ndim == 1:
        T = T[None, :]
    idx = np.clip(np.searchsorted(lt, T[:, 0]), 1, n - 1)
    idx = np.where(np.abs(lt[idx - 1] - T[:, 0]) < np.abs(lt[idx] - T[:, 0]), idx - 1, idx)
    ok = np.abs(lt[idx] - T[:, 0]) < 0.02
    T_ok = T[ok]
    idx_ok = idx[ok]

    def H(R, p):
        M = np.eye(4)
        M[:3, :3] = R
        M[:3, 3] = p
        return M

    E = np.array([H(q2R(t[4:8]), t[1:4]) for t in T_ok])
    G = np.array([H(P[i, :, :3], P[i, :, 3]) for i in idx_ok])
    E = np.linalg.inv(E[0]) @ E
    G = np.linalg.inv(G[0]) @ G  # both start at identity
    return E, G, len(T_ok), len(T)


def ape(E, G):
    return float(np.sqrt((np.linalg.norm(E[:, :3, 3] - G[:, :3, 3], axis=1) ** 2).mean()))


def dist(G):
    return np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(G[:, :3, 3], axis=0), axis=1))]


def rpe(E, G, delta=100.0):
    d = dist(G)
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


def kitti(E, G):
    d = dist(G)
    errs = []
    for i in range(0, len(d), 10):
        for L in range(100, 801, 100):
            j = int(np.searchsorted(d, d[i] + L))
            if j >= len(d):
                continue
            dE = np.linalg.inv(E[i]) @ E[j]
            dG = np.linalg.inv(G[i]) @ G[j]
            errs.append(np.linalg.norm((np.linalg.inv(dG) @ dE)[:3, 3]) / L * 100.0)
    return float(np.mean(errs)) if errs else float("nan")


def main():
    p = argparse.ArgumentParser(description="Compute Odyssey official-style APE, 100 m RPE, and KITTI %.")
    p.add_argument("--seq", required=True)
    p.add_argument("--traj", type=pathlib.Path, required=True)
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument(
        "--gt-fallback-dir",
        type=pathlib.Path,
        default=pathlib.Path(os.environ.get("ODYSSEY_GT_FALLBACK_DIR", "/workspace/work/paper-odyssey/gt_reconstructed")),
    )
    p.add_argument("--out-json", type=pathlib.Path, default=None)
    args = p.parse_args()

    E, G, n_matched, n_total = load(args.seq, args.traj, args.data_dir, args.gt_fallback_dir)
    res = {
        "seq": args.seq,
        "traj": str(args.traj),
        "n_matched": n_matched,
        "n_total": n_total,
        "dist_km": round(float(dist(G)[-1]) / 1000.0, 3),
        "ape_first_frame_m": round(ape(E, G), 3),
        "rpe_100m_m": round(rpe(E, G, 100.0), 3),
        "kitti_pct": round(kitti(E, G), 3),
    }
    if args.out_json is not None:
        args.out_json.write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
