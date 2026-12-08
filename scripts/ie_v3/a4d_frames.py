#!/usr/bin/env python3
"""IEV3-D1 A4d：InnerCity1 45–62 s 世界系 R_W、地图系 R_M=R_θ^T R_W 与 C0 的绝对倾角对比（判断是 LiDAR 配准倾斜还是共模漂移）。"""
import sys, math
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
from common import *  # noqa


def expso3(v):
    th = np.linalg.norm(v)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    if th < 1e-12:
        return np.eye(3) + K
    return np.eye(3) + math.sin(th) / th * K + (1 - math.cos(th)) / th ** 2 * K @ K

sid = "InnerCity1"; gt = gt_of(sid)


def tilt_series(R_e, ig):
    if gt["dR_cal"] is not None:
        R_e = np.einsum("nij,jk->nik", R_e, gt["dR_cal"])
    R_g = gt["R_lvl"][ig]
    return np.degrees(np.arccos(np.clip(np.sum(R_g[:, 2, :] * R_e[:, 2, :], 1), -1, 1)))


res = {}
for mode in ["IEV2", "IEV2_noTheta", "C0", "C0_warm"]:
    rd = run_dir(sid, mode)
    tum = np.loadtxt(rd / "trajectory.tum")
    ie, ig = J.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
    Rw = J.quat_xyzw_to_R(tum[ie, 4:8])
    t = tum[ie, 0] - gt["lidar_t0"]
    tw = tilt_series(Rw, ig)
    row = {"t": t, "R_W": tw}
    if mode.startswith("IEV2"):
        D = load_diag(rd)
        thx = np.interp(tum[ie, 0], D["t_end"], D["theta_x"]); thy = np.interp(tum[ie, 0], D["t_end"], D["theta_y"])
        Rm = np.array([expso3(np.array([a, b, 0.0])).T @ R for a, b, R in zip(thx, thy, Rw)])
        row["R_M"] = tilt_series(Rm, ig)
    res[mode] = row
pts = [45, 50, 51, 51.5, 52, 52.5, 53, 54, 55, 56, 56.5, 57, 57.5, 58, 59, 60, 62, 65, 70, 80, 90]
out = {}
for mode, row in res.items():
    out[mode] = {k: {str(p): round(float(np.interp(p, row["t"], row[k])), 3) for p in pts} for k in row if k != "t"}
    for k in out[mode]:
        print(f"{mode:13s} {k}: ", " ".join(f"{p}:{v}" for p, v in out[mode][k].items()))
write_json("a4d_innercity_frames.json", out)
