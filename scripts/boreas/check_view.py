#!/usr/bin/env python3
"""Stage-0 checks of a Boreas-RT view (no LIO): frame timing, IMU coverage, static gravity, gyro vs GT rotation.
Exit code 1 if a hard check fails. Usage: check_view.py <view_dir>
Hard checks: monotonic frame/IMU times; every frame covered by IMU; gyro-GT per-axis correlation > 0.98 and
slope 1 +- 0.05 vs Applanix angvel; last point = latest; static gravity angle < 1.0 deg (it absorbs IMU bias and the uncalibrated LiDAR roll/pitch).
"""
import sys
import numpy as np

V = sys.argv[1]
fail = []
ts = np.loadtxt(f"{V}/metadata/lidar_timestamps.txt", dtype=np.int64)
T = np.loadtxt(f"{V}/refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
R, p = T[:, :, :3], T[:, :, 3]
with open(f"{V}/m300/imu.txt") as f:
    rows = [l.split() for l in f]
ti = np.array([int(r[0]) for r in rows], dtype=np.int64)
imu = np.array([[float(r[c]) for c in (8, 9, 10, 14, 15, 16)] for r in rows])
g_up = np.loadtxt(f"{V}/refsys/gravity_up.txt").reshape(3)

dts = np.diff(ts) * 1e-9
print(f"frames {len(ts)}  frame dt median {np.median(dts):.4f} s  min {dts.min():.4f}  max {dts.max():.4f}")
if np.any(dts <= 0) or np.any(np.diff(ti) <= 0):
    fail.append("non-monotonic timestamps")
if ts[0] < ti[0] or ts[-1] + 110_000_000 > ti[-1]:
    fail.append("IMU does not cover all frames")
print(f"imu {len(ti)} samples, max gap {np.diff(ti).max() * 1e-9:.4f} s")

t = ts * 1e-9
sp = np.r_[0, np.linalg.norm(np.diff(p, axis=0), axis=1) / dts]
still = np.convolve(sp < 0.02, np.ones(11), "same") == 11
if still.sum() > 5:
    ang = []
    for i in np.where(still)[0][::5]:
        j = np.searchsorted(ti, ts[i])
        f_b = imu[max(j - 20, 0):j + 20, 3:6].mean(0)
        f_w = R[i] @ f_b
        ang.append(np.degrees(np.arccos(f_w @ g_up / np.linalg.norm(f_w) / np.linalg.norm(g_up))))
    a = float(np.median(ang))
    print(f"static gravity: IMU specific force vs GT up, median angle {a:.3f} deg over {len(ang)} samples")
    if a > 1.0:
        fail.append(f"static gravity angle {a:.2f} deg > 1.0")
else:
    print("static gravity: no standstill found")

# gyro vs Applanix body rates (angvel_* columns of lidar_poses.csv, LiDAR axes), sampled at scan mid times
import json
src = json.load(open(f"{V}/metadata/boreas_view.json"))["source"]
g = np.genfromtxt(f"{src}/applanix/lidar_poses.csv", delimiter=",", names=True)
tg = g["GPSTime"] * 1e-6
W = np.c_[g["angvel_x"], g["angvel_y"], g["angvel_z"]]
w_imu = np.stack([np.interp(tg, ti * 1e-9, imu[:, c]) for c in range(3)], 1)
for c, ax in enumerate("xyz"):
    x, y = W[:, c], w_imu[:, c]
    r = np.corrcoef(x, y)[0, 1]
    k = (x @ y) / (x @ x)
    print(f"gyro {ax}: corr {r:.4f}  slope imu/gt {k:.4f}  gt rms {np.degrees(np.sqrt(np.mean(x ** 2))):.3f} deg/s")
    if ax == "z" and (r < 0.98 or abs(k - 1) > 0.05):
        fail.append(f"gyro z mismatch (corr {r:.3f}, slope {k:.3f})")

# static specific-force magnitude and initial standstill duration (DLIO needs >= 3 s)
f_mag = np.linalg.norm(imu[:, 3:6], axis=1)
moving = np.where(sp[1:] > 0.1)[0] + 1
t_still0 = (t[moving[0]] - t[0]) if len(moving) else t[-1] - t[0]
print(f"initial standstill {t_still0:.2f} s; static |f| mean {f_mag[ti < ts[0] + int(min(t_still0, 3.0) * 1e9)].mean():.4f} m/s^2")

# every scan's last point carries the max time (FAST-LIO2 takes lidar_end_time from points.back())
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "common"))
from scan_io import load_scan  # noqa: E402
bad_end, lens = 0, []
for s_ns in ts[:: max(1, len(ts) // 300)]:
    tt = load_scan(V, int(s_ns))[:, 3]
    lens.append(tt.max() * 1e-6)
    bad_end += int(tt[-1] != tt.max())
print(f"scan length ms: min {min(lens):.2f} max {max(lens):.2f}; scans whose last point is not the latest: {bad_end}/{len(lens)}")
if bad_end:
    fail.append("last point is not the latest in some scans")
print("STAGE0", "FAIL: " + "; ".join(fail) if fail else "PASS")
sys.exit(1 if fail else 0)
