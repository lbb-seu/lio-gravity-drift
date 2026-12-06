#!/usr/bin/env python3
"""IE3S-D Part 3: Exact 100m segment RPE & Z increment decomposition (matching judge_ie2 / ie3d),
global Z(t) error attribution, and counterfactual Theta/t_M splice analysis.
Host: 9950x (container lio-lab, /project). Read-only on existing outputs.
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

from eval_odyssey import align_vec_to_z, align_yaw_xyz, associate, quat_xyzw_to_R
from metrics_step1 import load_eg, rpe_100m
from judge_ie2 import extract_grav_traj, load_gt_cache

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2"
OUT_IE3S = REPO / "outputs/ie3s"
OUT_DIR = REPO / "outputs/ie3sd"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
RAD2DEG = 180.0 / math.pi


def exp_so3(w):
    ang2 = float(np.dot(w, w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def R_theta(th):
    return exp_so3(np.array([th[0], th[1], 0.0], dtype=np.float64))


def load_csv_dict(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def decompose_R_err_tilt_yaw(dR):
    ez = np.array([0.0, 0.0, 1.0])
    u = dR @ ez
    u = u / np.linalg.norm(u)
    cross = np.cross(ez, u)
    cn = np.linalg.norm(cross)
    c = float(np.clip(np.dot(ez, u), -1.0, 1.0))
    if cn < 1e-12:
        R_tilt = np.eye(3)
        tilt_deg = 0.0
    else:
        ang = math.acos(c)
        R_tilt = exp_so3((cross / cn) * ang)
        tilt_deg = math.degrees(ang)
    R_z = R_tilt.T @ dR
    dyaw_deg = math.degrees(math.atan2(R_z[1, 0], R_z[0, 0]))
    return R_tilt, R_z, tilt_deg, dyaw_deg


def make_poses(p, R):
    N = len(p)
    T = np.repeat(np.eye(4)[None, :, :], N, axis=0)
    T[:, :3, :3] = R
    T[:, :3, 3] = p
    return T


def eval_custom_traj_t5(t_e, p_e, R_e_cal, gt, R_level_est=None, p_M=None, th_arr=None):
    """Exact judge_ie2 / ie3d t>=5s evaluation + 100m segment decomposition on arbitrary (t_e, p_e, R_e_cal)."""
    if R_level_est is None:
        R_level_est = np.eye(3)
    gt_t = gt["gt_t"]
    t_cut = gt["lidar_t0"] + 5.0

    # Associate using exact associate(t_e, gt_t, 0.05) -> same as load_eg
    ie, ig = associate(t_e, gt_t, 0.05)
    t_assoc = gt_t[ig]
    m5 = t_assoc >= t_cut

    ie_s = ie[m5]
    ig_s = ig[m5]
    t_s = t_assoc[m5]

    p_e_lvl = (R_level_est @ p_e[ie_s].T).T
    R_e_lvl = np.einsum("ij,njk->nik", R_level_est, R_e_cal[ie_s])
    p_g_lvl = gt["p_lvl"][ig_s]
    R_g_lvl = gt["R_lvl"][ig_s]

    # Build SE(3) poses for rpe_100m
    E_s = make_poses(p_e_lvl, R_e_lvl)
    G_s = make_poses(p_g_lvl, R_g_lvl)
    E_s = np.linalg.inv(E_s[0]) @ E_s
    G_s = np.linalg.inv(G_s[0]) @ G_s
    rpe_rms, segs_raw = rpe_100m(E_s, G_s, delta=100.0)

    # Global 4-DoF yaw alignment on t>=5s
    R_yaw, t_yaw, yaw_deg = align_yaw_xyz(p_e_lvl, p_g_lvl)
    p_e_w = (R_yaw @ p_e_lvl.T).T + t_yaw[None, :]
    R_e_w = np.einsum("ij,njk->nik", R_yaw, R_e_lvl)

    z_err = p_e_w[:, 2] - p_g_lvl[:, 2]
    z_rmse = float(np.sqrt(np.mean(z_err ** 2)))
    xy_rmse = float(np.sqrt(np.mean(np.sum((p_e_w[:, :2] - p_g_lvl[:, :2]) ** 2, axis=1))))

    # Also full t>=0s Z RMSE
    p_e_lvl_all = (R_level_est @ p_e[ie].T).T
    R_yaw_all, t_yaw_all, _ = align_yaw_xyz(p_e_lvl_all, gt["p_lvl"][ig])
    p_e_w_all = (R_yaw_all @ p_e_lvl_all.T).T + t_yaw_all[None, :]
    z_rmse_all = float(np.sqrt(np.mean((p_e_w_all[:, 2] - gt["p_lvl"][ig, 2]) ** 2)))

    segs = []
    for seg_idx, (i, j, di, dj, rpe_e) in enumerate(segs_raw):
        dp_e_w = p_e_w[j] - p_e_w[i]
        dp_g_w = p_g_lvl[j] - p_g_lvl[i]
        t_dE = R_e_w[i].T @ dp_e_w
        t_dG = R_g_lvl[i].T @ dp_g_w
        e_vec = t_dE - t_dG
        err_world = R_g_lvl[i] @ e_vec

        dR_i = R_e_w[i] @ R_g_lvl[i].T
        R_tilt_i, R_z_i, tilt_i_deg, dyaw_i_deg = decompose_R_err_tilt_yaw(dR_i)

        e_rot = (dR_i.T - np.eye(3)) @ dp_g_w
        e_rot_tilt = (R_tilt_i.T - np.eye(3)) @ dp_g_w
        e_rot_yaw = (R_z_i.T - np.eye(3)) @ dp_g_w
        e_pos = dR_i.T @ (dp_e_w - dp_g_w)
        cos_ang = float(np.dot(e_rot, e_pos) / (np.linalg.norm(e_rot) * np.linalg.norm(e_pos) + 1e-12))

        bend_w = None
        if p_M is not None and th_arr is not None:
            dp_W_raw = p_e[ie_s[j]] - p_e[ie_s[i]]
            dp_rigid = R_theta(th_arr[ie_s[i]]) @ (p_M[ie_s[j]] - p_M[ie_s[i]])
            bend_w = R_yaw @ (R_level_est @ (dp_W_raw - dp_rigid))

        segs.append({
            "seg": seg_idx,
            "i": int(i),
            "j": int(j),
            "ie_i": int(ie_s[i]),
            "ie_j": int(ie_s[j]),
            "t_i": float(t_s[i] - gt["lidar_t0"]),
            "t_j": float(t_s[j] - gt["lidar_t0"]),
            "dist_i_m": float(di),
            "dist_j_m": float(dj),
            "dp_G": [float(x) for x in dp_g_w],
            "rpe_m": float(rpe_e),
            "rpe_check_m": float(np.linalg.norm(e_vec)),
            "err_world": [float(x) for x in err_world],
            "e_rot_norm_m": float(np.linalg.norm(e_rot)),
            "e_rot_world": [float(x) for x in e_rot],
            "e_rot_tilt_m": float(np.linalg.norm(e_rot_tilt)),
            "e_rot_yaw_m": float(np.linalg.norm(e_rot_yaw)),
            "e_pos_norm_m": float(np.linalg.norm(e_pos)),
            "e_pos_world": [float(x) for x in e_pos],
            "cos_rot_pos": cos_ang,
            "dz_inc_err_m": float(dp_e_w[2] - dp_g_w[2]),
            "z_err_i_m": float(z_err[i]),
            "z_err_j_m": float(z_err[j]),
            "tilt_i_deg": float(tilt_i_deg),
            "dyaw_i_deg": float(dyaw_i_deg),
            "bend_world": [float(x) for x in bend_w] if bend_w is not None else None,
        })

    return {
        "rpe_rms_m": float(rpe_rms),
        "z_rmse_m": z_rmse,
        "z_rmse_all_m": z_rmse_all,
        "xy_rmse_m": xy_rmse,
        "segs": segs,
        "t_s": t_s,
        "z_err": z_err,
        "ie_s": ie_s,
    }


def eval_run_dir(rd, gt):
    odom = np.loadtxt(rd / "trajectory.tum")
    t_e = odom[:, 0]
    p_e = odom[:, 1:4]
    R_e = quat_xyzw_to_R(odom[:, 4:8])
    R_e_cal = np.einsum("nij,jk->nik", R_e, gt["dR_cal"])

    t_cut = gt["lidar_t0"] + 5.0
    t_st, g_st = extract_grav_traj(rd)
    if t_st is not None and len(g_st) > 0:
        idx_cut = int(np.clip(np.searchsorted(t_st, t_cut), 0, len(g_st) - 1))
        g_cut = g_st[idx_cut]
        up_cut = (-g_cut if g_cut[2] < 0 else g_cut)
        up_cut = up_cut / np.linalg.norm(up_cut)
        R_level_est = align_vec_to_z(up_cut)
    else:
        R_level_est = np.eye(3)
    return eval_custom_traj_t5(t_e, p_e, R_e_cal, gt, R_level_est=R_level_est)


def build_counterfactual_pW(t_M, th_rad):
    N = len(t_M)
    pW = np.zeros((N, 3), dtype=np.float64)
    pW[0] = t_M[0]
    for k in range(1, N):
        pW[k] = pW[k - 1] + R_theta(th_rad[k]) @ (t_M[k] - t_M[k - 1])
    return pW


def main():
    gt = load_gt_cache("ParkingGarage1")
    dR_cal = gt["dR_cal"]

    out = {"reps_summary": {}, "rep1_segments_t5": {}, "counterfactuals_t5": {}, "z_err_timeline_t5": [], "z_err_windows_t5": {}}

    print("=== 1. Official t>=5s metrics across rep1..3 (exact judge_ie2 convention) ===")
    for name, root in [("IE2_PG", OUT_IE2 / "IE2_PG"), ("IE3S_PG", OUT_IE3S / "IE3S_PG"), ("C0_ie_PG", OUT_IE3S / "C0_ie_PG")]:
        rep_vals = []
        for rep in ["rep1", "rep2", "rep3"]:
            r = eval_run_dir(root / rep, gt)
            rep_vals.append({
                "rep": rep,
                "t5_rpe_m": r["rpe_rms_m"],
                "t5_z_m": r["z_rmse_m"],
                "t5_xy_m": r["xy_rmse_m"],
                "t0_z_m": r["z_rmse_all_m"],
                "t5_seg_rpes": [s["rpe_m"] for s in r["segs"]],
            })
        out["reps_summary"][name] = rep_vals
        print(f"  {name:8s}: t>=5s RPE={np.mean([r['t5_rpe_m'] for r in rep_vals]):.4f}m (reps={[round(r['t5_rpe_m'],4) for r in rep_vals]}), "
              f"t>=5s Z={np.mean([r['t5_z_m'] for r in rep_vals]):.4f}m (reps={[round(r['t5_z_m'],4) for r in rep_vals]}), "
              f"t>=0s Z={np.mean([r['t0_z_m'] for r in rep_vals]):.4f}m")

    # 2. Load rep1 ie_diag for IE2 & IE3S (2236 scans exact match)
    d2 = load_csv_dict(OUT_IE2 / "IE2_PG/rep1/ie_diag.csv")
    d3 = load_csv_dict(OUT_IE3S / "IE3S_PG/rep1/ie_diag.csv")
    i2, i3 = associate(d2["t_end"], d3["t_end"], 1e-4)
    assert len(i2) == len(d2["t_end"]) == len(d3["t_end"])

    t_e = d2["t_end"][i2]
    el = t_e - gt["lidar_t0"]

    def unpack_diag(d, idx):
        th = np.column_stack([d["theta_x"][idx], d["theta_y"][idx]])
        pM = np.column_stack([d["t_M_x"][idx], d["t_M_y"][idx], d["t_M_z"][idx]])
        pW = np.column_stack([d["p_W_x"][idx], d["p_W_y"][idx], d["p_W_z"][idx]])
        qW = np.column_stack([d["q_x"][idx], d["q_y"][idx], d["q_z"][idx], d["q_w"][idx]])
        RW = quat_xyzw_to_R(qW)
        Rth = np.array([R_theta(th[k]) for k in range(len(th))])
        RM = np.einsum("nji,njk->nik", Rth, RW)
        RW_cal = np.einsum("nij,jk->nik", RW, dR_cal)
        RM_cal = np.einsum("nij,jk->nik", RM, dR_cal)
        wz_dps = d["omega_z"][idx] * RAD2DEG
        return th, pM, pW, RM_cal, RW_cal, wz_dps

    th2, pM2, pW2, RM2_cal, RW2_cal, wz2 = unpack_diag(d2, i2)
    th3, pM3, pW3, RM3_cal, RW3_cal, wz3 = unpack_diag(d3, i3)

    res_ie2_W = eval_custom_traj_t5(t_e, pW2, RW2_cal, gt, p_M=pM2, th_arr=th2)
    res_ie2_M = eval_custom_traj_t5(t_e, pM2, RM2_cal, gt)
    res_ie3_W = eval_custom_traj_t5(t_e, pW3, RW3_cal, gt, p_M=pM3, th_arr=th3)
    res_ie3_M = eval_custom_traj_t5(t_e, pM3, RM3_cal, gt)
    res_c0 = eval_run_dir(OUT_IE3S / "C0_ie_PG/rep1", gt)

    for k_name, r in [("IE2_W", res_ie2_W), ("IE2_M", res_ie2_M), ("IE3S_W", res_ie3_W), ("IE3S_M", res_ie3_M), ("C0_ie", res_c0)]:
        out["rep1_segments_t5"][k_name] = {
            "rpe_rms_m": r["rpe_rms_m"],
            "z_rmse_m": r["z_rmse_m"],
            "z_rmse_all_m": r["z_rmse_all_m"],
            "xy_rmse_m": r["xy_rmse_m"],
            "segs": r["segs"],
        }

    print("\n=== 2. 100m Segment Decomposition (rep1, t >= 5s) ===")
    print(f"  IE2_W : RPE={res_ie2_W['rpe_rms_m']:.4f}m, Z(t>=5s)={res_ie2_W['z_rmse_m']:.4f}m, Z(all)={res_ie2_W['z_rmse_all_m']:.4f}m")
    print(f"  IE2_M : RPE={res_ie2_M['rpe_rms_m']:.4f}m, Z(t>=5s)={res_ie2_M['z_rmse_m']:.4f}m")
    print(f"  IE3S_W: RPE={res_ie3_W['rpe_rms_m']:.4f}m, Z(t>=5s)={res_ie3_W['z_rmse_m']:.4f}m, Z(all)={res_ie3_W['z_rmse_all_m']:.4f}m")
    print(f"  IE3S_M: RPE={res_ie3_M['rpe_rms_m']:.4f}m, Z(t>=5s)={res_ie3_M['z_rmse_m']:.4f}m")
    print(f"  C0_ie : RPE={res_c0['rpe_rms_m']:.4f}m, Z(t>=5s)={res_c0['z_rmse_m']:.4f}m")

    for s_idx in range(len(res_ie3_W["segs"])):
        s2w = res_ie2_W["segs"][s_idx]
        s2m = res_ie2_M["segs"][s_idx]
        s3w = res_ie3_W["segs"][s_idx]
        s3m = res_ie3_M["segs"][s_idx]
        sc0 = res_c0["segs"][s_idx]
        sl = slice(s2w["ie_i"], s2w["ie_j"] + 1)
        wz_seg = wz2[sl]
        dth_seg = (th3[sl] - th2[sl]) * RAD2DEG
        print(f"\n  Seg {s_idx}: t=[{s2w['t_i']:5.1f}, {s2w['t_j']:5.1f}]s (dist=[{s2w['dist_i_m']:5.1f}, {s2w['dist_j_m']:5.1f}]m), "
              f"mean_wz={np.mean(wz_seg):+5.1f} (mean|wz|={np.mean(np.abs(wz_seg)):4.1f})dps, "
              f"dp_G=({s2w['dp_G'][0]:+5.1f},{s2w['dp_G'][1]:+5.1f},{s2w['dp_G'][2]:+5.2f})m")
        print(f"         dTheta_start=({dth_seg[0,0]:+.3f},{dth_seg[0,1]:+.3f})deg, mean=({np.mean(dth_seg[:,0]):+.3f},{np.mean(dth_seg[:,1]):+.3f})deg, max|dTheta|=({np.max(np.abs(dth_seg[:,0])):.3f},{np.max(np.abs(dth_seg[:,1])):.3f})deg")
        for lbl, s in [("IE3S_W", s3w), ("IE2_W ", s2w), ("IE3S_M", s3m), ("IE2_M ", s2m), ("C0_ie ", sc0)]:
            bend_z = s["bend_world"][2] if s["bend_world"] is not None else float("nan")
            print(f"    {lbl}: RPE={s['rpe_m']:.4f}m | err_W=({s['err_world'][0]:+.3f},{s['err_world'][1]:+.3f},{s['err_world'][2]:+.3f}) | "
                  f"|e_rot|={s['e_rot_norm_m']:.4f}(Z={s['e_rot_world'][2]:+.3f}) | |e_pos|={s['e_pos_norm_m']:.4f}(Z={s['e_pos_world'][2]:+.3f}) | "
                  f"dz_inc={s['dz_inc_err_m']:+.3f}m | bend_z={bend_z:+.3f}m | tilt_i={s['tilt_i_deg']:.3f}deg")

    # 3. Counterfactuals on rep1 (t >= 5s)
    print("\n=== 3. Counterfactual experiments on rep1 (t >= 5s) ===")
    cf_specs = [
        ("CF1_tM3_th2", pM3, RM3_cal, th2),
        ("CF2_tM2_th3", pM2, RM2_cal, th3),
        ("CF3_tM2_th3_lt110_th2_ge110", pM2, RM2_cal, np.where((el < 110.0)[:, None], th3, th2)),
        ("CF4_tM2_th2_lt110_th3_ge110", pM2, RM2_cal, np.where((el < 110.0)[:, None], th2, th3)),
        ("CF5_tM2_th3_lt60_th2_ge60", pM2, RM2_cal, np.where((el < 60.0)[:, None], th3, th2)),
        ("CF6_tM2_th2_lt60_th3_ge60", pM2, RM2_cal, np.where((el < 60.0)[:, None], th2, th3)),
        ("CF7_tM2_th3_60to110_only", pM2, RM2_cal, np.where(((el >= 60.0) & (el < 110.0))[:, None], th3, th2)),
        ("CF8_tM2_th3_5to60_only", pM2, RM2_cal, np.where(((el >= 5.0) & (el < 60.0))[:, None], th3, th2)),
        ("CF9_tM2_th3_ge110_only", pM2, RM2_cal, np.where((el >= 110.0)[:, None], th3, th2)),
    ]
    for cname, pM_use, RM_use, th_use in cf_specs:
        pW_cf = build_counterfactual_pW(pM_use, th_use)
        Rth_cf = np.array([R_theta(th_use[k]) for k in range(len(th_use))])
        RW_cf = np.einsum("nij,njk->nik", Rth_cf, RM_use)
        r_cf = eval_custom_traj_t5(t_e, pW_cf, RW_cf, gt, p_M=pM_use, th_arr=th_use)
        seg_rpes = [round(s["rpe_m"], 4) for s in r_cf["segs"]]
        seg_dz = [round(s["dz_inc_err_m"], 3) for s in r_cf["segs"]]
        out["counterfactuals_t5"][cname] = {
            "rpe_rms_m": r_cf["rpe_rms_m"],
            "z_rmse_m": r_cf["z_rmse_m"],
            "xy_rmse_m": r_cf["xy_rmse_m"],
            "seg_rpes": [s["rpe_m"] for s in r_cf["segs"]],
            "seg_dz_inc": [s["dz_inc_err_m"] for s in r_cf["segs"]],
        }
        print(f"  {cname:28s}: RPE={r_cf['rpe_rms_m']:.4f}m, Z={r_cf['z_rmse_m']:.4f}m | seg_RPE={seg_rpes} | seg_dz={seg_dz}")

    # 4. Global Z error timeline (t >= 5s)
    print("\n=== 4. Global Z(t) aligned error timeline (rep1, t >= 5s) ===")
    el5 = res_ie2_W["t_s"] - gt["lidar_t0"]
    z2 = res_ie2_W["z_err"]
    z3 = res_ie3_W["z_err"]
    for ts in [5.5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 140, 160, 180, 200, 220]:
        k = int(np.argmin(np.abs(el5 - ts)))
        row = {
            "elapsed_s": float(el5[k]),
            "z_err_ie2_m": float(z2[k]),
            "z_err_ie3s_m": float(z3[k]),
            "dz_ie3s_minus_ie2_m": float(z3[k] - z2[k]),
        }
        out["z_err_timeline_t5"].append(row)
        print(f"  t={el5[k]:6.2f}s | eZ_IE2={z2[k]:+.3f}m | eZ_IE3S={z3[k]:+.3f}m | diff={z3[k]-z2[k]:+.3f}m")

    for a, b in [(5, 60), (60, 110), (110, 230)]:
        mk = (el5 >= a) & (el5 < b)
        r2 = float(np.sqrt(np.mean(z2[mk] ** 2)))
        r3 = float(np.sqrt(np.mean(z3[mk] ** 2)))
        out["z_err_windows_t5"][f"{a}_{b}"] = {"n": int(np.sum(mk)), "ie2_z_rmse_m": r2, "ie3s_z_rmse_m": r3}
        print(f"  Z RMSE on [{a:3d},{b:3d})s (n={np.sum(mk):4d}): IE2={r2:.4f}m, IE3S={r3:.4f}m")

    out_path = OUT_DIR / "part3_rpe_z_segments.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
