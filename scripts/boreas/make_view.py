#!/usr/bin/env python3
"""Build an Odyssey-layout "view" of a Boreas-RT sequence so the Odyssey pipeline can run on it unchanged.

The view is small (no point copies). It contains:
  metadata/lidar_timestamps.txt  frame START times [ns] (Boreas names frames by scan MID time in us)
  metadata/boreas_scans.txt      "<start_ns> <raw_bin_path>" per frame, read by scripts/common/scan_io.py
  metadata/boreas_view.json      source paths, extrinsics, IMU choice, dropped frames
  m300/imu.txt                   DMU41 IMU rotated into LiDAR axes, Odyssey 20-column layout (identity quaternion)
  refsys/lidar_poses_ref.txt     Applanix LiDAR GT interpolated at frame start, relative to first frame (3x4 rows)
  refsys/gravity_up.txt          specific-force "up" vector (9.81 m/s^2) in the GT first-frame coordinates
Conventions (verified on tunnel and skyway, see experiments/boreas-adapter/REPORT.md):
  R_enu_lidar = (Rz(heading) Ry(pitch) Rx(roll))^T from applanix/lidar_poses.csv.
  T_lidar_dmu = inv(T_applanix_lidar) @ T_applanix_dmu (DMU is mounted z-down).
  IMU frame used by the LIO = LiDAR axes with origin at the DMU, so FAST-LIO2 extrinsic_R = I and
  extrinsic_T = lidar origin in that frame = -t_lidar_dmu (written to boreas_view.json).
Usage: make_view.py <boreas_seq_dir> <view_dir> [--imu infilled|raw]
"""
import argparse
import json
import os
import numpy as np


def rot_zyx_T(r, p, h):
    cr, sr, cp, sp, ch, sh = np.cos(r), np.sin(r), np.cos(p), np.sin(p), np.cos(h), np.sin(h)
    Rx = np.array([[1, 0, 0], [0, cr, -sr], [0, sr, cr]])
    Ry = np.array([[cp, 0, sp], [0, 1, 0], [-sp, 0, cp]])
    Rz = np.array([[ch, -sh, 0], [sh, ch, 0], [0, 0, 1]])
    return (Rz @ Ry @ Rx).T


def so3_log(R):
    c = np.clip((np.trace(R) - 1) / 2, -1, 1)
    th = np.arccos(c)
    if th < 1e-9:
        return np.zeros(3)
    w = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]) / (2 * np.sin(th))
    return w * th


def so3_exp(w):
    th = np.linalg.norm(w)
    if th < 1e-12:
        return np.eye(3)
    k = w / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("seq_dir"); ap.add_argument("view_dir")
    ap.add_argument("--imu", choices=["infilled", "raw"], default="infilled",
                    help="infilled: official gap-filled DMU (values rounded to 1e-4); raw has gaps up to 0.3 s")
    a = ap.parse_args()
    S, V = os.path.abspath(a.seq_dir), os.path.abspath(a.view_dir)
    for d in ("metadata", "m300", "refsys"):
        os.makedirs(f"{V}/{d}", exist_ok=True)

    T_al = np.loadtxt(f"{S}/calib/T_applanix_lidar.txt")
    T_ad = np.loadtxt(f"{S}/calib/T_applanix_dmu.txt")
    T_ld = np.linalg.inv(T_al) @ T_ad
    R_ld, t_ld = T_ld[:3, :3], T_ld[:3, 3]

    # IMU: exact int ns timestamps, rotate into LiDAR axes
    fn = "dmu_imu_infilled.csv" if a.imu == "infilled" else "dmu_imu.csv"
    with open(f"{S}/imu/{fn}") as f:
        next(f)
        rows = [l.strip().split(",") for l in f if l.strip()]
    imu_t = np.array([int(r[0]) for r in rows], dtype=np.int64)
    imu = np.array([[float(x) for x in r[1:7]] for r in rows])
    order = np.argsort(imu_t, kind="stable")
    imu_t, imu = imu_t[order], imu[order]
    w_L, f_L = imu[:, :3] @ R_ld.T, imu[:, 3:6] @ R_ld.T
    with open(f"{V}/m300/imu.txt", "w") as f:
        for t, w, acc in zip(imu_t, w_L, f_L):
            f.write(f"{t} 0 0 0 1 0 0 0 {w[0]:.10f} {w[1]:.10f} {w[2]:.10f} 0 0 0 {acc[0]:.10f} {acc[1]:.10f} {acc[2]:.10f} 0 0 0\n")

    # Frames: start = mid + min(dt); keep frames fully covered by IMU
    tg_us = np.genfromtxt(f"{S}/applanix/lidar_poses.csv", delimiter=",", names=True)["GPSTime"].astype(np.int64)
    names = sorted(os.listdir(f"{S}/lidar"))
    starts, ends, paths, dropped = [], [], [], []
    for n in names:
        mid_ns = int(n[:-4]) * 1000
        dt = np.fromfile(f"{S}/lidar/{n}", np.float32).reshape(-1, 6)[:, 5].astype(np.float64)
        dt = dt[np.isfinite(dt)]
        s_ns, e_ns = mid_ns + int(round(dt.min() * 1e9)), mid_ns + int(round(dt.max() * 1e9))
        # need IMU over the whole scan and GT on both sides of the frame start (no extrapolation)
        if s_ns < imu_t[0] or e_ns > imu_t[-1] or s_ns < tg_us[0] * 1000 or s_ns > tg_us[-1] * 1000:
            dropped.append(n)
            continue
        starts.append(s_ns); ends.append(e_ns); paths.append(f"{S}/lidar/{n}")
    starts = np.array(starts, dtype=np.int64)
    np.savetxt(f"{V}/metadata/lidar_timestamps.txt", starts, fmt="%d")
    with open(f"{V}/metadata/boreas_scans.txt", "w") as f:
        for s_ns, pth in zip(starts, paths):
            f.write(f"{s_ns} {pth}\n")

    # GT: lidar_poses.csv at scan mid (us) -> interpolate to frame start
    g = np.genfromtxt(f"{S}/applanix/lidar_poses.csv", delimiter=",", names=True)
    tg = g["GPSTime"].astype(np.int64) * 1000
    P = np.c_[g["easting"], g["northing"], g["altitude"]]
    Rg = np.array([rot_zyx_T(r, p, h) for r, p, h in zip(g["roll"], g["pitch"], g["heading"])])
    Rs, Ps = [], []
    for s_ns in starts:
        j = int(np.clip(np.searchsorted(tg, s_ns) - 1, 0, len(tg) - 2))
        u = (s_ns - tg[j]) / (tg[j + 1] - tg[j])
        Ps.append((1 - u) * P[j] + u * P[j + 1])
        Rs.append(Rg[j] @ so3_exp(u * so3_log(Rg[j].T @ Rg[j + 1])))
    Rs, Ps = np.array(Rs), np.array(Ps)
    R0, P0 = Rs[0], Ps[0]
    with open(f"{V}/refsys/lidar_poses_ref.txt", "w") as f:
        for R, p in zip(Rs, Ps):
            Rr, pr = R0.T @ R, R0.T @ (p - P0)
            f.write(" ".join(f"{x:.18e}" for x in np.c_[Rr, pr].ravel()) + "\n")
    np.savetxt(f"{V}/refsys/gravity_up.txt", (R0.T @ np.array([0, 0, 9.81]))[None])

    meta = {
        "source": S, "imu_file": fn, "frames": int(len(starts)), "dropped_frames": dropped,
        "imu_samples": int(len(imu_t)), "imu_max_gap_s": float(np.diff(imu_t).max() * 1e-9),
        "scan_duration_s_median": float(np.median((np.array(ends) - starts) * 1e-9)),
        "T_lidar_dmu": T_ld.tolist(),
        "fastlio_extrinsic_T": (-t_ld).tolist(), "fastlio_extrinsic_R": np.eye(3).ravel().tolist(),
        "gt": "applanix/lidar_poses.csv, R_enu_lidar=(Rz(h)Ry(p)Rx(r))^T, linear/SLERP to frame start",
    }
    with open(f"{V}/metadata/boreas_view.json", "w") as f:
        json.dump(meta, f, indent=2)
    print(json.dumps({k: v for k, v in meta.items() if k != "dropped_frames"} | {"dropped": len(dropped)}, indent=1))


if __name__ == "__main__":
    main()
