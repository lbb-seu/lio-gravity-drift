#!/usr/bin/env python3
"""Run KISS-ICP directly on an Odyssey sequence (LiDAR-only, Ouster per-point deskewing)."""
import argparse
import json
import pathlib
import sys
import time
import numpy as np
from kiss_icp.config import KISSConfig
from kiss_icp.kiss_icp import KissICP
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
from scan_io import load_scan  # noqa: E402  (Odyssey bins and Boreas-RT views)


def rot_to_quat_xyzw(R: np.ndarray) -> np.ndarray:
    tr = R[0, 0] + R[1, 1] + R[2, 2]
    if tr > 0:
        s = 0.5 / np.sqrt(tr + 1.0)
        w = 0.25 / s
        x = (R[2, 1] - R[1, 2]) * s
        y = (R[0, 2] - R[2, 0]) * s
        z = (R[1, 0] - R[0, 1]) * s
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = 2.0 * np.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2])
        w = (R[2, 1] - R[1, 2]) / s
        x = 0.25 * s
        y = (R[0, 1] + R[1, 0]) / s
        z = (R[0, 2] + R[2, 0]) / s
    elif R[1, 1] > R[2, 2]:
        s = 2.0 * np.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2])
        w = (R[0, 2] - R[2, 0]) / s
        x = (R[0, 1] + R[1, 0]) / s
        y = 0.25 * s
        z = (R[1, 2] + R[2, 1]) / s
    else:
        s = 2.0 * np.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1])
        w = (R[1, 0] - R[0, 1]) / s
        x = (R[0, 2] + R[2, 0]) / s
        y = (R[1, 2] + R[2, 1]) / s
        z = 0.25 * s
    q = np.array([x, y, z, w], dtype=np.float64)
    return q / np.linalg.norm(q)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--seq", required=True)
    p.add_argument("--out", type=pathlib.Path, required=True)
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument("--max-scans", type=int, default=0)
    args = p.parse_args()

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    seq_dir = args.data_dir / args.seq
    ts = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
    if args.max_scans > 0:
        ts = ts[: args.max_scans]

    cfg = KISSConfig()
    cfg.data.deskew = True
    cfg.data.max_range = 100.0
    cfg.data.min_range = 2.0
    cfg.mapping.voxel_size = 1.0
    odometry = KissICP(config=cfg)

    t0 = time.monotonic()
    rows = []
    for k, ts_ns in enumerate(ts):
        pc = load_scan(seq_dir, int(ts_ns))
        valid = np.all(np.isfinite(pc[:, :4]), axis=1) & (pc[:, 3] >= 0.0) & (pc[:, 3] <= 1.5e8)
        pts = pc[valid, :3].astype(np.float64)
        # Normalize per-point timestamp to [0, 1] for KISS-ICP deskewing
        t_rel = pc[valid, 3].astype(np.float64)
        t_max = max(float(t_rel.max()), 1.0)
        t_norm = t_rel / t_max
        odometry.register_frame(pts, t_norm)
        pose = odometry.last_pose
        t_sec = int(ts_ns) * 1e-9
        q = rot_to_quat_xyzw(pose[:3, :3])
        p_ = pose[:3, 3]
        rows.append((t_sec, p_[0], p_[1], p_[2], q[0], q[1], q[2], q[3]))
        if (k + 1) % 300 == 0 or k + 1 == len(ts):
            print(f"[kiss-icp] {args.seq} {k+1}/{len(ts)} wall={time.monotonic()-t0:.1f}s", flush=True)

    with open(out / "trajectory.tum", "w") as f:
        for r in rows:
            f.write(f"{r[0]:.9f} {r[1]:.6f} {r[2]:.6f} {r[3]:.6f} {r[4]:.6f} {r[5]:.6f} {r[6]:.6f} {r[7]:.6f}\n")

    meta = {
        "algo": "kiss-icp",
        "seq": args.seq,
        "poses": len(rows),
        "wall_s": round(time.monotonic() - t0, 2),
    }
    (out / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta), flush=True)


if __name__ == "__main__":
    main()
