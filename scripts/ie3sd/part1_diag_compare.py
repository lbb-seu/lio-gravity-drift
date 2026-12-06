#!/usr/bin/env python3
"""IE3S-D Part 1: Compare ie_diag.csv & states.csv between IE3S_PG and IE2_PG (rep1..3).
Focus:
  1. Theta(t) time history, R_W tilt vs GT, R_M map tilt, and t >= 10s convergence/divergence.
  2. Innovation (pre/post) and NIS (measurement-only & EKF-S-matrix, 2D xy & 3D).
  3. b_a(t) and b_g(t) trajectories, covariance diagonals P_rot / P_theta / P_bg / P_ba.
  4. Logged z_g comparison in body and world frames.
Host: 9950x (container lio-lab, /project). Read-only on outputs/ie3s and outputs/ie2.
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
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie2")

from eval_odyssey import associate, quat_xyzw_to_R
from judge_ie2 import load_gt_cache

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2/IE2_PG"
OUT_IE3S = REPO / "outputs/ie3s/IE3S_PG"
OUT_DIR = REPO / "outputs/ie3sd"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")

RAD2DEG = 180.0 / math.pi
DEG2RAD = math.pi / 180.0
DPH = RAD2DEG * 3600.0
G_MAG = 9.81
MPS2_TO_MG = 1000.0 / G_MAG


def exp_so3(w):
    ang2 = float(np.dot(w, w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def hat(v):
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])


def load_csv_dict(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def compute_nis(diag):
    """Compute per-scan innovation metrics and NIS (measurement-R only & EKF S=H P H^T + R)."""
    n = len(diag["t_end"])
    ready = diag["ready"] > 0.5
    gate = diag["gate"]
    innov_pre = np.column_stack([diag["innov_pre_x"], diag["innov_pre_y"], diag["innov_pre_z"]])
    innov_post = np.column_stack([diag["innov_post_x"], diag["innov_post_y"], diag["innov_post_z"]])

    sigma_vsm_rad = 0.3182 * DEG2RAD
    W_eff = 7.0
    sigma_gz = 0.30

    q = np.column_stack([diag["q_x"], diag["q_y"], diag["q_z"], diag["q_w"]])
    R_W = quat_xyzw_to_R(q)

    nis_R_3d = np.full(n, np.nan)
    nis_R_2d = np.full(n, np.nan)
    nis_S_3d = np.full(n, np.nan)
    nis_S_2d = np.full(n, np.nan)

    for k in range(n):
        if not ready[k] or gate[k] <= 1e-4:
            continue
        r_xy = (G_MAG * G_MAG * sigma_vsm_rad * sigma_vsm_rad * W_eff) / gate[k]
        r_z = (sigma_gz * sigma_gz) / gate[k]
        R_mat = np.diag([r_xy, r_xy, r_z])
        y = innov_pre[k]
        nis_R_3d[k] = y[0]**2 / r_xy + y[1]**2 / r_xy + y[2]**2 / r_z
        nis_R_2d[k] = y[0]**2 / r_xy + y[1]**2 / r_xy

        P_rot = np.array([
            [diag["P_3"][k], diag["P_rot_34"][k], diag["P_rot_35"][k]],
            [diag["P_rot_34"][k], diag["P_4"][k], diag["P_rot_45"][k]],
            [diag["P_rot_35"][k], diag["P_rot_45"][k], diag["P_5"][k]],
        ])
        P_ba = np.diag([diag["P_18"][k], diag["P_19"][k], diag["P_20"][k]])
        g_b = R_W[k].T @ np.array([0.0, 0.0, G_MAG])
        H_rot = hat(g_b)
        S = H_rot @ P_rot @ H_rot.T + P_ba + R_mat
        try:
            nis_S_3d[k] = float(y @ np.linalg.solve(S, y))
            nis_S_2d[k] = float(y[:2] @ np.linalg.solve(S[:2, :2], y[:2]))
        except np.linalg.LinAlgError:
            pass

    return {
        "ready": ready,
        "innov_pre": innov_pre,
        "innov_post": innov_post,
        "nis_R_3d": nis_R_3d,
        "nis_R_2d": nis_R_2d,
        "nis_S_3d": nis_S_3d,
        "nis_S_2d": nis_S_2d,
    }


def load_states_safe(st_path):
    rows = []
    with open(st_path, "r") as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) >= 107:
                try:
                    rows.append([float(x) for x in parts[:107]])
                except ValueError:
                    pass
    return np.array(rows, dtype=np.float64)


def compute_exact_nis_from_states(diag, st_path):
    """Use states.csv P_pre (diagonal rot & ba) + R_pre to compute pre-update S = H P_pre H^T + R."""
    st = load_states_safe(st_path)
    t_st = st[:, 1]
    idx = np.searchsorted(t_st, diag["t_end"])
    idx = np.clip(idx, 0, len(t_st) - 1)
    matched = np.abs(t_st[idx] - diag["t_end"]) < 1e-4

    n = len(diag["t_end"])
    nis_Spre_3d = np.full(n, np.nan)
    nis_Spre_2d = np.full(n, np.nan)
    sigma_vsm_rad = 0.3182 * DEG2RAD
    W_eff = 7.0
    sigma_gz = 0.30

    ready = diag["ready"] > 0.5
    gate = diag["gate"]
    innov_pre = np.column_stack([diag["innov_pre_x"], diag["innov_pre_y"], diag["innov_pre_z"]])

    for k in range(n):
        if not ready[k] or gate[k] <= 1e-4 or not matched[k]:
            continue
        row = st[idx[k]]
        q_pre = row[12:16][None, :]
        R_pre = quat_xyzw_to_R(q_pre)[0]
        P_rot_pre = np.diag(row[64:67])
        P_ba_pre = np.diag(row[79:82])
        r_xy = (G_MAG * G_MAG * sigma_vsm_rad * sigma_vsm_rad * W_eff) / gate[k]
        r_z = (sigma_gz * sigma_gz) / gate[k]
        R_mat = np.diag([r_xy, r_xy, r_z])
        g_b = R_pre.T @ np.array([0.0, 0.0, G_MAG])
        H_rot = hat(g_b)
        S = H_rot @ P_rot_pre @ H_rot.T + P_ba_pre + R_mat
        y = innov_pre[k]
        nis_Spre_3d[k] = float(y @ np.linalg.solve(S, y))
        nis_Spre_2d[k] = float(y[:2] @ np.linalg.solve(S[:2, :2], y[:2]))
    return nis_Spre_3d, nis_Spre_2d


def stats_arr(x):
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return {}
    return {
        "n": int(len(x)),
        "mean": float(np.mean(x)),
        "std": float(np.std(x)),
        "median": float(np.median(x)),
        "p90": float(np.percentile(x, 90)),
        "p95": float(np.percentile(x, 95)),
        "max": float(np.max(x)),
        "min": float(np.min(x)),
        "rms": float(np.sqrt(np.mean(x * x))),
    }


def main():
    gt = load_gt_cache("ParkingGarage1")
    gt_t = gt["gt_t"]
    R_lvl = gt["R_lvl"]
    dR_cal = gt["dR_cal"]

    reps = ["rep1", "rep2", "rep3"]
    d2_all = {r: load_csv_dict(OUT_IE2 / r / "ie_diag.csv") for r in reps}
    d3_all = {r: load_csv_dict(OUT_IE3S / r / "ie_diag.csv") for r in reps}

    out = {"rep_consistency": {}, "rep1_detail": {}}

    print("=== 1. Rep-to-rep consistency (max abs diff across rep1/2/3, t>=10s) ===")
    for name, dall in [("IE2_PG", d2_all), ("IE3S_PG", d3_all)]:
        d_ref = dall["rep1"]
        c_res = {}
        for r in ["rep2", "rep3"]:
            dr = dall[r]
            n_min = min(len(d_ref["t_end"]), len(dr["t_end"]))
            m10 = d_ref["elapsed_s"][:n_min] >= 10.0
            c_res[r] = {
                "n_rows": int(len(dr["t_end"])),
                "max_dt_ms": float(np.max(np.abs(d_ref["t_end"][:n_min] - dr["t_end"][:n_min])) * 1e3),
                "max_dtheta_x_deg": float(np.max(np.abs(d_ref["theta_x"][:n_min][m10] - dr["theta_x"][:n_min][m10])) * RAD2DEG),
                "max_dtheta_y_deg": float(np.max(np.abs(d_ref["theta_y"][:n_min][m10] - dr["theta_y"][:n_min][m10])) * RAD2DEG),
                "max_dba_mg": float(np.max(np.abs(
                    np.column_stack([d_ref["b_ax"], d_ref["b_ay"], d_ref["b_az"]])[:n_min][m10] -
                    np.column_stack([dr["b_ax"], dr["b_ay"], dr["b_az"]])[:n_min][m10]
                )) * MPS2_TO_MG),
                "max_dbg_dph": float(np.max(np.abs(
                    np.column_stack([d_ref["b_gx"], d_ref["b_gy"], d_ref["b_gz"]])[:n_min][m10] -
                    np.column_stack([dr["b_gx"], dr["b_gy"], dr["b_gz"]])[:n_min][m10]
                )) * DPH),
                "max_dpW_z_m": float(np.max(np.abs(d_ref["p_W_z"][:n_min][m10] - dr["p_W_z"][:n_min][m10]))),
            }
            cr = c_res[r]
            print(f"  {name} {r} vs rep1: n={cr['n_rows']}, dth=({cr['max_dtheta_x_deg']:.4f}, {cr['max_dtheta_y_deg']:.4f})deg, "
                  f"dba={cr['max_dba_mg']:.3f}mg, dbg={cr['max_dbg_dph']:.2f}dph, dpWz={cr['max_dpW_z_m']:.4f}m")
        out["rep_consistency"][name] = c_res

    d2 = d2_all["rep1"]
    d3 = d3_all["rep1"]
    i2, i3 = associate(d2["t_end"], d3["t_end"], 0.01)
    print(f"\nMatched rep1 scans: IE2={len(d2['t_end'])}, IE3S={len(d3['t_end'])}, matched={len(i2)}, "
          f"max_dt={np.max(np.abs(d2['t_end'][i2]-d3['t_end'][i3]))*1e3:.3f}ms")

    t = d2["t_end"][i2]
    el = d2["elapsed_s"][i2]
    im, ig = associate(t, gt_t, 0.05)
    el_m = el[im]

    th2 = np.column_stack([d2["theta_x"][i2], d2["theta_y"][i2]]) * RAD2DEG
    th3 = np.column_stack([d3["theta_x"][i3], d3["theta_y"][i3]]) * RAD2DEG
    dth = th3 - th2

    q2 = np.column_stack([d2["q_x"][i2], d2["q_y"][i2], d2["q_z"][i2], d2["q_w"][i2]])
    q3 = np.column_stack([d3["q_x"][i3], d3["q_y"][i3], d3["q_z"][i3], d3["q_w"][i3]])
    RW2 = quat_xyzw_to_R(q2)
    RW3 = quat_xyzw_to_R(q3)
    Rth2 = np.array([exp_so3(np.array([th[0]*DEG2RAD, th[1]*DEG2RAD, 0.0])) for th in th2])
    Rth3 = np.array([exp_so3(np.array([th[0]*DEG2RAD, th[1]*DEG2RAD, 0.0])) for th in th3])
    RM2 = np.einsum("nji,njk->nik", Rth2, RW2)
    RM3 = np.einsum("nji,njk->nik", Rth3, RW3)

    ez = np.array([0.0, 0.0, 1.0])
    ub2 = np.einsum("nji,j->ni", RW2, ez)
    ub3 = np.einsum("nji,j->ni", RW3, ez)
    tilt_diff_RW_deg = np.degrees(np.arccos(np.clip(np.sum(ub2 * ub3, axis=1), -1.0, 1.0)))

    dRW = np.einsum("nij,nkj->nik", RW3, RW2)
    u_dRW = np.einsum("nij,j->ni", dRW, ez)
    dRW_tx_deg = np.degrees(np.arctan2(-u_dRW[:, 1], u_dRW[:, 2]))
    dRW_ty_deg = np.degrees(np.arctan2(u_dRW[:, 0], u_dRW[:, 2]))

    dRM = np.einsum("nij,nkj->nik", RM3, RM2)
    u_dRM = np.einsum("nij,j->ni", dRM, ez)
    dRM_tx_deg = np.degrees(np.arctan2(-u_dRM[:, 1], u_dRM[:, 2]))
    dRM_ty_deg = np.degrees(np.arctan2(u_dRM[:, 0], u_dRM[:, 2]))
    tilt_diff_RM_deg = np.degrees(np.arccos(np.clip(u_dRM[:, 2], -1.0, 1.0)))

    R_gt_imu = np.einsum("nij,kj->nik", R_lvl[ig], dR_cal)
    ub_gt = np.einsum("nji,j->ni", R_gt_imu, ez)
    tilt_gt_2 = np.degrees(np.arccos(np.clip(np.sum(ub2[im] * ub_gt, axis=1), -1.0, 1.0)))
    tilt_gt_3 = np.degrees(np.arccos(np.clip(np.sum(ub3[im] * ub_gt, axis=1), -1.0, 1.0)))

    ba2 = np.column_stack([d2["b_ax"][i2], d2["b_ay"][i2], d2["b_az"][i2]]) * MPS2_TO_MG
    ba3 = np.column_stack([d3["b_ax"][i3], d3["b_ay"][i3], d3["b_az"][i3]]) * MPS2_TO_MG
    bg2 = np.column_stack([d2["b_gx"][i2], d2["b_gy"][i2], d2["b_gz"][i2]]) * DPH
    bg3 = np.column_stack([d3["b_gx"][i3], d3["b_gy"][i3], d3["b_gz"][i3]]) * DPH
    omega2 = np.column_stack([d2["omega_x"][i2], d2["omega_y"][i2], d2["omega_z"][i2]]) * RAD2DEG

    print("\n=== 2. Timeline snapshots (rep1): Theta, dTheta, dRW_tilt, dRM_tilt, ba(mg), bg(dph) ===")
    sample_ts = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 4.9, 5.0, 5.1, 5.2, 6.0, 7.0, 8.0, 10.0,
                 15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 120.0, 140.0, 160.0, 180.0, 200.0, 220.0]
    timeline = []
    print(f"{'el(s)':>6s} | {'th2(x,y)deg':>17s} | {'th3(x,y)deg':>17s} | {'dth(x,y)deg':>16s} | {'dRW(deg)':>8s} | {'dRM(deg)':>8s} | {'ba2(x,y)mg':>13s} | {'ba3(x,y)mg':>13s} | {'bg2(x,y,z)dph':>20s} | {'bg3(x,y,z)dph':>20s}")
    for ts in sample_ts:
        k = int(np.argmin(np.abs(el - ts)))
        row = {
            "elapsed_s": float(el[k]),
            "th2_deg": [float(th2[k, 0]), float(th2[k, 1])],
            "th3_deg": [float(th3[k, 0]), float(th3[k, 1])],
            "dth_deg": [float(dth[k, 0]), float(dth[k, 1])],
            "dRW_tilt_deg": float(tilt_diff_RW_deg[k]),
            "dRW_txy_deg": [float(dRW_tx_deg[k]), float(dRW_ty_deg[k])],
            "dRM_tilt_deg": float(tilt_diff_RM_deg[k]),
            "dRM_txy_deg": [float(dRM_tx_deg[k]), float(dRM_ty_deg[k])],
            "ba2_mg": [float(ba2[k, 0]), float(ba2[k, 1]), float(ba2[k, 2])],
            "ba3_mg": [float(ba3[k, 0]), float(ba3[k, 1]), float(ba3[k, 2])],
            "bg2_dph": [float(bg2[k, 0]), float(bg2[k, 1]), float(bg2[k, 2])],
            "bg3_dph": [float(bg3[k, 0]), float(bg3[k, 1]), float(bg3[k, 2])],
            "pWz_diff_m": float(d3["p_W_z"][i3[k]] - d2["p_W_z"][i2[k]]),
            "tMz_diff_m": float(d3["t_M_z"][i3[k]] - d2["t_M_z"][i2[k]]),
        }
        timeline.append(row)
        print(f"{el[k]:6.2f} | ({th2[k,0]:+7.3f},{th2[k,1]:+7.3f}) | ({th3[k,0]:+7.3f},{th3[k,1]:+7.3f}) | ({dth[k,0]:+6.3f},{dth[k,1]:+6.3f}) | {tilt_diff_RW_deg[k]:8.4f} | {tilt_diff_RM_deg[k]:8.4f} | ({ba2[k,0]:+5.2f},{ba2[k,1]:+5.2f}) | ({ba3[k,0]:+5.2f},{ba3[k,1]:+5.2f}) | ({bg2[k,0]:+5.0f},{bg2[k,1]:+5.0f},{bg2[k,2]:+5.0f}) | ({bg3[k,0]:+5.0f},{bg3[k,1]:+5.0f},{bg3[k,2]:+5.0f})")
    out["rep1_detail"]["timeline"] = timeline

    m10 = el >= 10.0
    m10_m = el_m >= 10.0
    spiral = m10 & (np.abs(omega2[:, 2]) > 8.0)
    straight = m10 & (np.abs(omega2[:, 2]) <= 8.0)
    print(f"\n=== 3. Summary stats (t >= 10s: n={np.sum(m10)}; spiral |wz|>8dps: n={np.sum(spiral)}; straight: n={np.sum(straight)}) ===")
    for lbl, mask in [("all_t10", m10), ("spiral_t10", spiral), ("straight_t10", straight)]:
        s = {
            "n": int(np.sum(mask)),
            "dth_x_deg": stats_arr(dth[mask, 0]),
            "dth_y_deg": stats_arr(dth[mask, 1]),
            "dth_norm_deg": stats_arr(np.linalg.norm(dth[mask], axis=1)),
            "dRW_tilt_deg": stats_arr(tilt_diff_RW_deg[mask]),
            "dRM_tilt_deg": stats_arr(tilt_diff_RM_deg[mask]),
            "dba_x_mg": stats_arr((ba3 - ba2)[mask, 0]),
            "dba_y_mg": stats_arr((ba3 - ba2)[mask, 1]),
            "dba_z_mg": stats_arr((ba3 - ba2)[mask, 2]),
            "ba2_x_mg": stats_arr(ba2[mask, 0]),
            "ba2_y_mg": stats_arr(ba2[mask, 1]),
            "ba3_x_mg": stats_arr(ba3[mask, 0]),
            "ba3_y_mg": stats_arr(ba3[mask, 1]),
            "dbg_x_dph": stats_arr((bg3 - bg2)[mask, 0]),
            "dbg_y_dph": stats_arr((bg3 - bg2)[mask, 1]),
            "dbg_z_dph": stats_arr((bg3 - bg2)[mask, 2]),
        }
        out["rep1_detail"][f"stats_{lbl}"] = s
        print(f"  [{lbl}] dth_x={s['dth_x_deg']['mean']:+.4f}±{s['dth_x_deg']['std']:.4f} (max|x|={max(abs(s['dth_x_deg']['min']),abs(s['dth_x_deg']['max'])):.4f})deg, "
              f"dth_y={s['dth_y_deg']['mean']:+.4f}±{s['dth_y_deg']['std']:.4f} (max|y|={max(abs(s['dth_y_deg']['min']),abs(s['dth_y_deg']['max'])):.4f})deg, "
              f"dRW={s['dRW_tilt_deg']['mean']:.4f}(max {s['dRW_tilt_deg']['max']:.4f})deg, dRM={s['dRM_tilt_deg']['mean']:.4f}deg")
        print(f"           dba(x,y,z)=({s['dba_x_mg']['mean']:+.3f}, {s['dba_y_mg']['mean']:+.3f}, {s['dba_z_mg']['mean']:+.3f})mg | "
              f"dbg(x,y,z)=({s['dbg_x_dph']['mean']:+.1f}, {s['dbg_y_dph']['mean']:+.1f}, {s['dbg_z_dph']['mean']:+.1f})dph")

    print("\n=== 4. Absolute tilt error vs PG1 GT (t >= 10s) ===")
    s_gt2 = stats_arr(tilt_gt_2[m10_m])
    s_gt3 = stats_arr(tilt_gt_3[m10_m])
    out["rep1_detail"]["tilt_vs_gt_t10"] = {"IE2": s_gt2, "IE3S": s_gt3}
    print(f"  IE2_PG : med={s_gt2['median']:.4f}deg, mean={s_gt2['mean']:.4f}deg, rms={s_gt2['rms']:.4f}deg, p90={s_gt2['p90']:.4f}deg, max={s_gt2['max']:.4f}deg")
    print(f"  IE3S_PG: med={s_gt3['median']:.4f}deg, mean={s_gt3['mean']:.4f}deg, rms={s_gt3['rms']:.4f}deg, p90={s_gt3['p90']:.4f}deg, max={s_gt3['max']:.4f}deg")

    print("\n=== 5. Innovation & NIS comparison (t >= 5.2s, t >= 10s, spiral vs straight) ===")
    nis2 = compute_nis(d2)
    nis3 = compute_nis(d3)
    nis2_pre3, nis2_pre2 = compute_exact_nis_from_states(d2, OUT_IE2 / "rep1/states.csv")
    nis3_pre3, nis3_pre2 = compute_exact_nis_from_states(d3, OUT_IE3S / "rep1/states.csv")

    nis_summary = {}
    for name, d, nis, np3, np2, idx_m in [
        ("IE2_PG", d2, nis2, nis2_pre3, nis2_pre2, i2),
        ("IE3S_PG", d3, nis3, nis3_pre3, nis3_pre2, i3),
    ]:
        nis_summary[name] = {}
        for lbl, mask_m in [("t5_2", el >= 5.2), ("t10", m10), ("spiral_t10", spiral), ("straight_t10", straight)]:
            idx_sub = idx_m[mask_m]
            rdy = d["ready"][idx_sub] > 0.5
            idx_r = idx_sub[rdy]
            ipre = nis["innov_pre"][idx_r] * MPS2_TO_MG
            ipost = nis["innov_post"][idx_r] * MPS2_TO_MG
            entry = {
                "n_ready": int(len(idx_r)),
                "innov_pre_xy_norm_mg": stats_arr(np.linalg.norm(ipre[:, :2], axis=1)),
                "innov_pre_x_mg": stats_arr(ipre[:, 0]),
                "innov_pre_y_mg": stats_arr(ipre[:, 1]),
                "innov_pre_z_mg": stats_arr(ipre[:, 2]),
                "innov_post_xy_norm_mg": stats_arr(np.linalg.norm(ipost[:, :2], axis=1)),
                "nis_R_2d": stats_arr(nis["nis_R_2d"][idx_r]),
                "nis_R_3d": stats_arr(nis["nis_R_3d"][idx_r]),
                "nis_Spre_2d": stats_arr(np2[idx_r]),
                "nis_Spre_3d": stats_arr(np3[idx_r]),
                "nis_Spost_3d": stats_arr(nis["nis_S_3d"][idx_r]),
                "gate_mean": float(np.mean(d["gate"][idx_r])) if len(idx_r) else float("nan"),
            }
            nis_summary[name][lbl] = entry
            print(f"  {name:7s} [{lbl:12s}] n={entry['n_ready']:4d} | |innov_xy| med={entry['innov_pre_xy_norm_mg']['median']:5.2f} rms={entry['innov_pre_xy_norm_mg']['rms']:5.2f} mg | "
                  f"innov(x,y)=({entry['innov_pre_x_mg']['mean']:+5.2f},{entry['innov_pre_y_mg']['mean']:+5.2f})mg | "
                  f"NIS_Spre_2D med={entry['nis_Spre_2d']['median']:.3f} mean={entry['nis_Spre_2d']['mean']:.3f} | "
                  f"NIS_Spre_3D med={entry['nis_Spre_3d']['median']:.3f} mean={entry['nis_Spre_3d']['mean']:.3f}")
    out["rep1_detail"]["nis"] = nis_summary

    print("\n=== 6. Posterior std (sqrt(P_diag)) comparison ===")
    p_times = [0.5, 1.0, 2.0, 4.9, 5.1, 6.0, 10.0, 30.0, 60.0, 120.0, 200.0]
    p_tab = []
    for ts in p_times:
        k = int(np.argmin(np.abs(el - ts)))
        k2, k3 = i2[k], i3[k]
        rec = {
            "elapsed_s": float(el[k]),
            "ie2_sig_rot_deg": [float(math.sqrt(d2["P_3"][k2])*RAD2DEG), float(math.sqrt(d2["P_4"][k2])*RAD2DEG)],
            "ie3_sig_rot_deg": [float(math.sqrt(d3["P_3"][k3])*RAD2DEG), float(math.sqrt(d3["P_4"][k3])*RAD2DEG)],
            "ie2_sig_th_deg": [float(math.sqrt(d2["P_21"][k2])*RAD2DEG), float(math.sqrt(d2["P_22"][k2])*RAD2DEG)],
            "ie3_sig_th_deg": [float(math.sqrt(d3["P_21"][k3])*RAD2DEG), float(math.sqrt(d3["P_22"][k3])*RAD2DEG)],
            "ie2_sig_bg_dph": [float(math.sqrt(d2["P_15"][k2])*DPH), float(math.sqrt(d2["P_16"][k2])*DPH), float(math.sqrt(d2["P_17"][k2])*DPH)],
            "ie3_sig_bg_dph": [float(math.sqrt(d3["P_15"][k3])*DPH), float(math.sqrt(d3["P_16"][k3])*DPH), float(math.sqrt(d3["P_17"][k3])*DPH)],
            "ie2_sig_ba_mg": [float(math.sqrt(d2["P_18"][k2])*MPS2_TO_MG), float(math.sqrt(d2["P_19"][k2])*MPS2_TO_MG)],
            "ie3_sig_ba_mg": [float(math.sqrt(d3["P_18"][k3])*MPS2_TO_MG), float(math.sqrt(d3["P_19"][k3])*MPS2_TO_MG)],
        }
        p_tab.append(rec)
        print(f"  t={el[k]:6.2f}s | sig_rot2=({rec['ie2_sig_rot_deg'][0]:.3f},{rec['ie2_sig_rot_deg'][1]:.3f}) vs 3=({rec['ie3_sig_rot_deg'][0]:.3f},{rec['ie3_sig_rot_deg'][1]:.3f})deg | "
              f"sig_th2=({rec['ie2_sig_th_deg'][0]:.3f},{rec['ie2_sig_th_deg'][1]:.3f}) vs 3=({rec['ie3_sig_th_deg'][0]:.3f},{rec['ie3_sig_th_deg'][1]:.3f})deg | "
              f"sig_ba2={rec['ie2_sig_ba_mg'][0]:.3f} vs 3={rec['ie3_sig_ba_mg'][0]:.3f}mg | sig_bg2={rec['ie2_sig_bg_dph'][0]:.1f} vs 3={rec['ie3_sig_bg_dph'][0]:.1f}dph")
    out["rep1_detail"]["P_diag_timeline"] = p_tab

    zg2 = np.column_stack([d2["z_gx"][i2], d2["z_gy"][i2], d2["z_gz"][i2]]) * MPS2_TO_MG
    zg3 = np.column_stack([d3["z_gx"][i3], d3["z_gy"][i3], d3["z_gz"][i3]]) * MPS2_TO_MG
    dzg = zg3 - zg2
    print("\n=== 7. Logged z_g difference (IE3S - IE2) in body frame (mg) ===")
    zg_res = {}
    for lbl, mask in [("all_t10", m10), ("spiral_t10", spiral), ("straight_t10", straight)]:
        zg_res[lbl] = {
            "dzg_x_mg": stats_arr(dzg[mask, 0]),
            "dzg_y_mg": stats_arr(dzg[mask, 1]),
            "dzg_z_mg": stats_arr(dzg[mask, 2]),
            "dzg_xy_norm_mg": stats_arr(np.linalg.norm(dzg[mask, :2], axis=1)),
        }
        print(f"  [{lbl:12s}] dzg(x,y,z) mean=({zg_res[lbl]['dzg_x_mg']['mean']:+.3f}, {zg_res[lbl]['dzg_y_mg']['mean']:+.3f}, {zg_res[lbl]['dzg_z_mg']['mean']:+.3f})mg | "
              f"rms(x,y)=({zg_res[lbl]['dzg_x_mg']['rms']:.3f}, {zg_res[lbl]['dzg_y_mg']['rms']:.3f})mg | max|xy|={zg_res[lbl]['dzg_xy_norm_mg']['max']:.2f}mg")
    out["rep1_detail"]["logged_zg_diff"] = zg_res

    print("\n=== 8. 20-second window breakdown (rep1) ===")
    win_rows = []
    for t0 in range(0, 220, 20):
        t1 = t0 + 20
        mk = (el >= t0) & (el < t1)
        if np.sum(mk) == 0:
            continue
        r = {
            "t_win": [t0, t1],
            "n": int(np.sum(mk)),
            "wz_mean_dps": float(np.mean(omega2[mk, 2])),
            "wz_abs_mean_dps": float(np.mean(np.abs(omega2[mk, 2]))),
            "dth_x_mean_deg": float(np.mean(dth[mk, 0])),
            "dth_y_mean_deg": float(np.mean(dth[mk, 1])),
            "dRW_mean_deg": float(np.mean(tilt_diff_RW_deg[mk])),
            "dRM_mean_deg": float(np.mean(tilt_diff_RM_deg[mk])),
            "dba_x_mean_mg": float(np.mean((ba3 - ba2)[mk, 0])),
            "dba_y_mean_mg": float(np.mean((ba3 - ba2)[mk, 1])),
            "dzg_x_mean_mg": float(np.mean(dzg[mk, 0])),
            "dzg_y_mean_mg": float(np.mean(dzg[mk, 1])),
        }
        win_rows.append(r)
        print(f"  [{t0:3d},{t1:3d})s | wz={r['wz_mean_dps']:+6.2f} (|wz|={r['wz_abs_mean_dps']:5.2f})dps | dth=({r['dth_x_mean_deg']:+.3f},{r['dth_y_mean_deg']:+.3f})deg | "
              f"dRW={r['dRW_mean_deg']:.3f} dRM={r['dRM_mean_deg']:.3f}deg | dba=({r['dba_x_mean_mg']:+.2f},{r['dba_y_mean_mg']:+.2f})mg | dzg=({r['dzg_x_mean_mg']:+.2f},{r['dzg_y_mean_mg']:+.2f})mg")
    out["rep1_detail"]["windows_20s"] = win_rows

    out_path = OUT_DIR / "part1_diag_compare.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
