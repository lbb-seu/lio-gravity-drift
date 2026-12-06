#!/usr/bin/env python3
"""IE3S-D Part 4: Deep dissection of t in [0, 120]s mechanism:
- Why did sig_bg3 stay 10x larger than sig_bg2 during t=[5, 80]s, and when/why did it collapse?
- Why did bg3 swing +176 -> +361 -> -122 -> -102 dph and drag Theta_y down by -0.70 deg in Seg 2?
- Is that swing driven by (A) startup/P_bg structure, (B) B2 z_g change, or both?
Host: 9950x (container lio-lab, /project). Read-only on existing data.
"""
import csv
import json
import math
import os
import pathlib
import sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "8"
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/ie2")

from eval_odyssey import associate, quat_xyzw_to_R

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2/IE2_PG/rep1"
OUT_IE3S = REPO / "outputs/ie3s/IE3S_PG/rep1"
OUT_DIR = REPO / "outputs/ie3sd"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")

RAD2DEG = 180.0 / math.pi
DEG2RAD = math.pi / 180.0
DPH = RAD2DEG * 3600.0
G_MAG = 9.81
MPS2_TO_MG = 1000.0 / G_MAG


def load_csv_dict(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def main():
    d2 = load_csv_dict(OUT_IE2 / "ie_diag.csv")
    d3 = load_csv_dict(OUT_IE3S / "ie_diag.csv")
    i2, i3 = associate(d2["t_end"], d3["t_end"], 1e-4)

    el = d2["elapsed_s"][i2]
    th2 = np.column_stack([d2["theta_x"][i2], d2["theta_y"][i2]]) * RAD2DEG
    th3 = np.column_stack([d3["theta_x"][i3], d3["theta_y"][i3]]) * RAD2DEG
    dth = th3 - th2

    bg2 = np.column_stack([d2["b_gx"][i2], d2["b_gy"][i2], d2["b_gz"][i2]]) * DPH
    bg3 = np.column_stack([d3["b_gx"][i3], d3["b_gy"][i3], d3["b_gz"][i3]]) * DPH
    ba2 = np.column_stack([d2["b_ax"][i2], d2["b_ay"][i2], d2["b_az"][i2]]) * MPS2_TO_MG
    ba3 = np.column_stack([d3["b_ax"][i3], d3["b_ay"][i3], d3["b_az"][i3]]) * MPS2_TO_MG

    sbg2 = np.sqrt(np.column_stack([d2["P_15"][i2], d2["P_16"][i2], d2["P_17"][i2]])) * DPH
    sbg3 = np.sqrt(np.column_stack([d3["P_15"][i3], d3["P_16"][i3], d3["P_17"][i3]])) * DPH
    srot2 = np.sqrt(np.column_stack([d2["P_3"][i2], d2["P_4"][i2], d2["P_5"][i2]])) * RAD2DEG
    srot3 = np.sqrt(np.column_stack([d3["P_3"][i3], d3["P_4"][i3], d3["P_5"][i3]])) * RAD2DEG
    sth2 = np.sqrt(np.column_stack([d2["P_21"][i2], d2["P_22"][i2]])) * RAD2DEG
    sth3 = np.sqrt(np.column_stack([d3["P_21"][i3], d3["P_22"][i3]])) * RAD2DEG

    v2 = np.linalg.norm(np.column_stack([d2["v_x"][i2], d2["v_y"][i2], d2["v_z"][i2]]), axis=1)
    wz2 = d2["omega_z"][i2] * RAD2DEG
    q2 = np.column_stack([d2["q_x"][i2], d2["q_y"][i2], d2["q_z"][i2], d2["q_w"][i2]])
    RW2 = quat_xyzw_to_R(q2)
    yaw2 = np.degrees(np.arctan2(RW2[:, 1, 0], RW2[:, 0, 0]))

    zg2 = np.column_stack([d2["z_gx"][i2], d2["z_gy"][i2], d2["z_gz"][i2]]) * MPS2_TO_MG
    zg3 = np.column_stack([d3["z_gx"][i3], d3["z_gy"][i3], d3["z_gz"][i3]]) * MPS2_TO_MG
    dzg = zg3 - zg2
    ipre2 = np.column_stack([d2["innov_pre_x"][i2], d2["innov_pre_y"][i2]]) * MPS2_TO_MG
    ipre3 = np.column_stack([d3["innov_pre_x"][i3], d3["innov_pre_y"][i3]]) * MPS2_TO_MG

    print("=== 1. Fine timeline t in [0, 125]s (every 5s + dense [5, 15]s & [50, 95]s) ===")
    ts_list = (
        [0.4, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 4.0, 5.0, 5.1, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 10.0, 12.0, 15.0]
        + list(range(20, 55, 5))
        + list(range(55, 100, 3))
        + [100, 105, 110, 115, 120, 125]
    )
    rows = []
    print(f"{'el':>5s} | {'spd':>4s} | {'wz':>6s} | {'yaw':>5s} | {'dth(x,y)deg':>15s} | {'sbg2(x,y,z)':>14s} | {'sbg3(x,y,z)':>14s} | {'bg3-bg2(x,y)dph':>15s} | {'srot3':>5s} | {'dzg(x,y)mg':>13s} | {'ipre3(x,y)':>13s}")
    for ts in ts_list:
        k = int(np.argmin(np.abs(el - ts)))
        r = {
            "el": float(el[k]),
            "spd": float(v2[k]),
            "wz": float(wz2[k]),
            "yaw": float(yaw2[k]),
            "th2": [float(th2[k, 0]), float(th2[k, 1])],
            "th3": [float(th3[k, 0]), float(th3[k, 1])],
            "dth": [float(dth[k, 0]), float(dth[k, 1])],
            "sbg2": [float(x) for x in sbg2[k]],
            "sbg3": [float(x) for x in sbg3[k]],
            "bg2": [float(x) for x in bg2[k]],
            "bg3": [float(x) for x in bg3[k]],
            "dbg": [float(x) for x in (bg3[k] - bg2[k])],
            "srot2": [float(x) for x in srot2[k]],
            "srot3": [float(x) for x in srot3[k]],
            "sth3": [float(x) for x in sth3[k]],
            "dzg_xy": [float(dzg[k, 0]), float(dzg[k, 1])],
            "ipre2_xy": [float(ipre2[k, 0]), float(ipre2[k, 1])],
            "ipre3_xy": [float(ipre3[k, 0]), float(ipre3[k, 1])],
            "effct_feat2": int(d2["effct_feat_num"][i2[k]]),
            "effct_feat3": int(d3["effct_feat_num"][i3[k]]),
        }
        rows.append(r)
        print(f"{el[k]:5.1f} | {v2[k]:4.2f} | {wz2[k]:+6.1f} | {yaw2[k]:+5.0f} | ({dth[k,0]:+6.3f},{dth[k,1]:+6.3f}) | "
              f"({sbg2[k,0]:4.1f},{sbg2[k,1]:4.1f},{sbg2[k,2]:3.1f}) | ({sbg3[k,0]:4.1f},{sbg3[k,1]:4.1f},{sbg3[k,2]:3.1f}) | "
              f"({bg3[k,0]-bg2[k,0]:+6.0f},{bg3[k,1]-bg2[k,1]:+6.0f}) | {srot3[k,0]:5.3f} | "
              f"({dzg[k,0]:+5.1f},{dzg[k,1]:+5.1f}) | ({ipre3[k,0]:+5.1f},{ipre3[k,1]:+5.1f})")

    # 2. Check exact frame where sbg3 drops sharply!
    print("\n=== 2. Biggest drops in sbg3_x / sbg3_y (per 1-second bin, t in [0, 130]s) ===")
    for t0 in range(0, 125, 5):
        k0 = int(np.argmin(np.abs(el - t0)))
        k1 = int(np.argmin(np.abs(el - (t0 + 5))))
        dsx = sbg3[k1, 0] - sbg3[k0, 0]
        dsy = sbg3[k1, 1] - sbg3[k0, 1]
        mk = (el >= t0) & (el < t0 + 5)
        print(f"  [{t0:3d},{t0+5:3d})s: sbg3_x {sbg3[k0,0]:5.1f}->{sbg3[k1,0]:5.1f} ({dsx:+6.1f}), sbg3_y {sbg3[k0,1]:5.1f}->{sbg3[k1,1]:5.1f} ({dsy:+6.1f}) | "
              f"spd_mean={np.mean(v2[mk]):4.2f}m/s (min={np.min(v2[mk]):4.2f}), ds_sum={np.sum(d3['ds'][i3[mk]]):5.1f}m, mean|wz|={np.mean(np.abs(wz2[mk])):4.1f}dps, "
              f"dth_y {dth[k0,1]:+.3f}->{dth[k1,1]:+.3f}deg")

    # 3. Check world-frame gyro bias drift integration vs actual dTheta(t)!
    # Remember: R_W integrates (omega - bg) => error in bg causes d(R_W)/dt error = -R_W @ (bg3 - bg2)!
    # Since R_M is fixed by LiDAR (dRM ~ 0.02 deg), R_W = R(theta) R_M => d(theta_xy)/dt ~= -(R_W @ dbg)_xy !
    print("\n=== 3. Physics check: Integrating -(R_W @ (bg3 - bg2))_xy dt vs actual dTheta_xy ===")
    dbg_rads = (bg3 - bg2) / DPH * DEG2RAD  # rad/s
    dbg_W_dps = np.einsum("nij,nj->ni", RW2, dbg_rads) * RAD2DEG  # deg/s
    dt_arr = np.diff(el, prepend=el[0])
    dt_arr[0] = 0.0
    for (ta, tb) in [(5.2, 15.0), (15.0, 30.0), (30.0, 50.0), (50.0, 65.0), (65.0, 80.0), (80.0, 100.0), (100.0, 120.0)]:
        mk = (el >= ta) & (el <= tb)
        idx = np.where(mk)[0]
        k0, k1 = idx[0], idx[-1]
        int_drift = -np.sum(dbg_W_dps[idx, :2] * dt_arr[idx, None], axis=0)
        actual_ddth = dth[k1] - dth[k0]
        print(f"  [{ta:5.1f},{tb:5.1f}]s: -int(R_W*dbg)dt = ({int_drift[0]:+.3f}, {int_drift[1]:+.3f})deg | actual delta(dTheta) = ({actual_ddth[0]:+.3f}, {actual_ddth[1]:+.3f})deg | "
              f"mean_dbg_body=({np.mean(bg3[idx,0]-bg2[idx,0]):+6.1f},{np.mean(bg3[idx,1]-bg2[idx,1]):+6.1f})dph")

    # 4. Check IE2_PG vs IE3S_PG static frames (||v|| < 0.05 m/s -> Q_theta = 0!)
    st_mask = v2 < 0.05
    st_idx = np.where(st_mask)[0]
    print(f"\n=== 4. Low-speed / static windows (||v|| < 0.05 m/s, Q_theta=0): count={len(st_idx)} ===")
    if len(st_idx) > 0:
        # Find contiguous intervals
        splits = np.where(np.diff(st_idx) > 5)[0] + 1
        groups = np.split(st_idx, splits)
        for g in groups:
            print(f"  t=[{el[g[0]]:6.2f}, {el[g[-1]]:6.2f}]s (n={len(g)}): sbg3_x {sbg3[g[0],0]:.1f}->{sbg3[g[-1],0]:.1f}, sbg3_y {sbg3[g[0],1]:.1f}->{sbg3[g[-1],1]:.1f} dph")

    # 5. Also check Beltway1-M (IE3S_M vs IE2_M) for quick cross-check of sig_bg!
    print("\n=== 5. Cross-check: IE2_M vs IE3S_M (Beltway1-M rep1) sig_bg & bg ===")
    dm2 = load_csv_dict(REPO / "outputs/ie2/IE2_M/rep1/ie_diag.csv")
    dm3 = load_csv_dict(REPO / "outputs/ie3s/IE3S_M/rep1/ie_diag.csv")
    for ts in [1.0, 5.0, 10.0, 30.0, 60.0, 120.0]:
        km2 = int(np.argmin(np.abs(dm2["elapsed_s"] - ts)))
        km3 = int(np.argmin(np.abs(dm3["elapsed_s"] - ts)))
        print(f"  Beltway1-M t={ts:5.1f}s | sig_bg2=({math.sqrt(dm2['P_15'][km2])*DPH:5.1f},{math.sqrt(dm2['P_16'][km2])*DPH:5.1f}) vs "
              f"sig_bg3=({math.sqrt(dm3['P_15'][km3])*DPH:5.1f},{math.sqrt(dm3['P_16'][km3])*DPH:5.1f}) dph | "
              f"bg2=({dm2['b_gx'][km2]*DPH:+5.0f},{dm2['b_gy'][km2]*DPH:+5.0f}) vs bg3=({dm3['b_gx'][km3]*DPH:+5.0f},{dm3['b_gy'][km3]*DPH:+5.0f}) dph")

    with open(OUT_DIR / "part4_mechanism_t0_120.json", "w") as f:
        json.dump({"fine_timeline": rows}, f, indent=2)
    print(f"\nSaved {OUT_DIR / 'part4_mechanism_t0_120.json'}")


if __name__ == "__main__":
    main()
