#!/usr/bin/env python3
"""IE3-D Part 6:
1) Compare cumulative (dR_GT - dR_refIMU) on Beltway1 (control) vs ParkingGarage1!
2) Reconstruct RLG-integrated continuous attitude R_rlg(t) anchored at open-sky static roof [107, 121]s (where ref-GT = 0.088 deg!)
   and compare IE2_PG, C0_ie_PG, VF_PG against BOTH GT poses AND R_rlg(t) (accounting for Earth rotation at lat=49.233 deg N)!
3) Check how much of PG1 NEES (8.76 med / 17.45 mean) and RPE (0.3553 vs 0.2966) is GT indoor error vs real IE2 error!
Host: 9950x (container lio-lab, /project).
"""
import csv
import json
import math
import os
import pathlib
import sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "4"
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie2")

from eval_odyssey import align_vec_to_z, associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R
from judge_ie2 import load_gt_cache, tilt_err_from_up

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2"
OUT_IE3D = REPO / "outputs/ie3d"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi


def exp_so3(w):
    ang2 = float(np.dot(w, w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def log_so3(R):
    tr = float(np.clip((np.trace(R) - 1.0) * 0.5, -1.0, 1.0))
    ang = math.acos(tr)
    v = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    if ang < 1e-8:
        return 0.5 * v
    return (ang / (2.0 * math.sin(ang))) * v


def load_ie_diag(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def compute_gt_vs_rlg_gyro(seq):
    sd = DATASET_ROOT / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    t_rel = gt_t - gt_t[0]
    ref_imu = np.loadtxt(sd / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_gyr = ref_imu[:, 8:11]
    ref_acc = ref_imu[:, 14:17]

    # Integrate ref_gyr between consecutive gt_t frames
    n = len(gt_t)
    dR_imu_list = np.repeat(np.eye(3)[None, :, :], n - 1, axis=0)
    step_rot_W = np.zeros((n - 1, 3))
    for k in range(n - 1):
        i0 = int(np.searchsorted(ref_t, gt_t[k]))
        i1 = int(np.searchsorted(ref_t, gt_t[k + 1]))
        dR = np.eye(3)
        for i in range(max(0, i0), min(len(ref_t) - 1, i1)):
            dt_i = ref_t[i + 1] - ref_t[i]
            if 0 < dt_i < 0.05:
                dR = dR @ exp_so3(0.5 * (ref_gyr[i] + ref_gyr[i + 1]) * dt_i)
        dR_imu_list[k] = dR
        dR_gt = R_lvl[k].T @ R_lvl[k + 1]
        step_rot_W[k] = R_lvl[k] @ (log_so3(dR.T @ dR_gt) * RAD2DEG)

    # Also fit constant world-frame Earth rotation omega_E_W (and any tiny body-frame ref_gyr bias)
    # Actually let's check both raw strapdown (with zero bias) and Earth-rotation-compensated strapdown!
    # In Beltway1 (control), how big is cumulative step_rot_W?
    cum_W = np.vstack([np.zeros(3), np.cumsum(step_rot_W, axis=0)])
    # Also compute exact RLG strapdown trajectory anchored at k_anchor (static open-sky frame!)
    if seq == "Beltway1":
        k_anc = int(np.searchsorted(t_rel, 160.0))  # static open-sky
    else:
        k_anc = int(np.searchsorted(t_rel, 114.0))  # static open-sky top roof (ref-GT = 0.088 deg!)

    # Estimate refsys gyro constant bias in world/body frame using linear drift of cum_W?
    # Better: in static open-sky segment, w_ref_mean = b_g_ref + R^T @ omega_E_W.
    # For Beltway1, let's see what raw cum_W looks like FIRST!
    print(f"\n=== Control Check: Cumulative world-frame (dR_GT - dR_refIMU) on {seq} (20s bins) ===")
    for t0_b in range(0, int(t_rel[-1]) + 1, 20):
        mb = (t_rel[:-1] >= t0_b) & (t_rel[:-1] < t0_b + 20)
        if np.any(mb):
            sW = step_rot_W[mb].sum(0)
            cW = cum_W[np.where(mb)[0][-1] + 1] - cum_W[k_anc]
            print(f"  {t0_b:3d}-{t0_b+20:3d}s: bin_sum=({sW[0]:+.4f},{sW[1]:+.4f},{sW[2]:+.4f})d | cum_rel_anc=({cW[0]:+.4f},{cW[1]:+.4f},{cW[2]:+.4f})d")

    # Build exact RLG strapdown R_rlg anchored at k_anc using ref_gyr (also subtract constant Earth-rot / mean drift on Beltway1 check)
    # Wait: R_rlg[k] with zero bias subtraction vs subtracting constant world-frame Earth rotation (15.041 dph at lat 49.23N)
    # Wait: we don't know the azimuth of GT world X relative to True North, BUT we can read navsatfix.txt to get exact True North!
    nav = np.loadtxt(sd / "refsys/navsatfix.txt")
    # Convert lat/lon to ENU displacement to get GT-world-to-ENU yaw!
    lat0, lon0 = nav[0, 1], nav[0, 2]
    # match nav to gt_t
    nav_t = nav[:, 0] * 1e-9
    idx_n = np.clip(np.searchsorted(nav_t, gt_t), 0, len(nav_t) - 1)
    dE = (nav[idx_n, 2] - lon0) * DEG2RAD * 6378137.0 * math.cos(lat0 * DEG2RAD)
    dN = (nav[idx_n, 1] - lat0) * DEG2RAD * 6378137.0
    # Fit 2D rotation from p_lvl[:, :2] to [dE, dN]
    P_xy = p_lvl[:, :2] - p_lvl[:, :2].mean(0)
    G_en = np.column_stack([dE - dE.mean(), dN - dN.mean()])
    H2 = P_xy.T @ G_en
    U2, _, Vt2 = np.linalg.svd(H2)
    R_gt_to_enu = Vt2.T @ U2.T
    if np.linalg.det(R_gt_to_enu) < 0:
        Vt2[-1, :] *= -1
        R_gt_to_enu = Vt2.T @ U2.T
    # Earth rotation in ENU: [0, omega_E*cos(lat), omega_E*sin(lat)]
    omega_E = 7.2921159e-5  # rad/s
    w_E_enu = np.array([0.0, omega_E * math.cos(lat0 * DEG2RAD), omega_E * math.sin(lat0 * DEG2RAD)])
    R3_gt_to_enu = np.eye(3)
    R3_gt_to_enu[:2, :2] = R_gt_to_enu
    w_E_gtW = R3_gt_to_enu.T @ w_E_enu  # Earth rotation vector in GT leveled world frame!
    print(f"  Earth rotation in GT world frame: {w_E_gtW * RAD2DEG * 3600} dph (norm={np.linalg.norm(w_E_gtW)*RAD2DEG*3600:.2f} dph)")

    # Now integrate R_rlg_earth_comp anchored at k_anc (subtracting R_lvl^T @ w_E_gtW from ref_gyr!)
    # First check static ref_gyr minus R_lvl^T @ w_E_gtW!
    if seq == "ParkingGarage1":
        m_st = (t_rel >= 107.0) & (t_rel <= 121.0)
    else:
        m_st = (t_rel >= 150.0) & (t_rel <= 185.0)
    k_st = np.where(m_st)[0]
    mr = (ref_t >= gt_t[k_st[0]]) & (ref_t <= gt_t[k_st[-1]])
    w_ref_st = ref_gyr[mr].mean(0)
    w_E_body_st = R_lvl[k_st[len(k_st)//2]].T @ w_E_gtW
    bg_ref_resid = w_ref_st - w_E_body_st
    print(f"  Static ref_gyr={w_ref_st*RAD2DEG*3600} dph, Earth_body={w_E_body_st*RAD2DEG*3600} dph, resid_bg={bg_ref_resid*RAD2DEG*3600} dph")

    # Integrate R_rlg forward and backward from k_anc (compensating BOTH Earth rotation AND tiny static residual bias!)
    R_rlg = np.zeros_like(R_lvl)
    R_rlg[k_anc] = R_lvl[k_anc]
    # Helper: step increment using Earth-rot + static bg compensated ref_gyr
    dR_comp = np.repeat(np.eye(3)[None, :, :], n - 1, axis=0)
    for k in range(n - 1):
        i0 = int(np.searchsorted(ref_t, gt_t[k]))
        i1 = int(np.searchsorted(ref_t, gt_t[k + 1]))
        w_E_b = R_lvl[k].T @ w_E_gtW
        dR = np.eye(3)
        for i in range(max(0, i0), min(len(ref_t) - 1, i1)):
            dt_i = ref_t[i + 1] - ref_t[i]
            if 0 < dt_i < 0.05:
                w_c = 0.5 * (ref_gyr[i] + ref_gyr[i + 1]) - w_E_b - bg_ref_resid
                dR = dR @ exp_so3(w_c * dt_i)
        dR_comp[k] = dR
    for k in range(k_anc, n - 1):
        R_rlg[k + 1] = R_rlg[k] @ dR_comp[k]
    for k in range(k_anc - 1, -1, -1):
        R_rlg[k] = R_rlg[k + 1] @ dR_comp[k].T

    # Now compute tilt difference between GT (R_lvl) and RLG-strapdown (R_rlg)!
    e_gt_vs_rlg = np.array([tilt_err_from_up(R_lvl[k] @ R_rlg[k, 2, :]) * RAD2DEG for k in range(n)])
    print(f"  RLG-strapdown vs GT tilt error ({seq}): RMS={math.sqrt(np.mean(np.sum(e_gt_vs_rlg**2,axis=1))):.4f}d, med={np.median(np.linalg.norm(e_gt_vs_rlg,axis=1)):.4f}d, max={np.linalg.norm(e_gt_vs_rlg,axis=1).max():.4f}d")
    for t0_b in range(0, int(t_rel[-1]) + 1, 20):
        mb = (t_rel >= t0_b) & (t_rel < t0_b + 20)
        if np.any(mb):
            em = e_gt_vs_rlg[mb].mean(0)
            print(f"    {t0_b:3d}-{t0_b+20:3d}s: GT_minus_RLG=({em[0]:+.3f},{em[1]:+.3f})d (|{np.linalg.norm(em):.3f}|d)")

    return gt_t, t_rel, R_lvl, R_rlg, e_gt_vs_rlg


def main():
    compute_gt_vs_rlg_gyro("Beltway1")
    gt_t, t_rel_gt, R_lvl, R_rlg, e_gt_vs_rlg = compute_gt_vs_rlg_gyro("ParkingGarage1")

    # Now evaluate IE2_PG rep1 against R_rlg (RLG-integrated true gravity!) vs against GT poses!
    gt = load_gt_cache("ParkingGarage1")
    diag = load_ie_diag(OUT_IE2 / "IE2_PG/rep1/ie_diag.csv")
    t_d = diag["t_end"]
    ie, ig = associate(t_d, gt_t, 0.05)
    t_rel = gt_t[ig] - gt_t[0]
    spd = gt["speed_gt"][ig]
    dR_cal = gt["dR_cal"]

    q = np.column_stack([diag["q_x"][ie], diag["q_y"][ie], diag["q_z"][ie], diag["q_w"][ie]])
    R_est = quat_xyzw_to_R(q)
    R_est_cal = np.einsum("nij,jk->nik", R_est, dR_cal)

    r_eval_floor = (0.05 * DEG2RAD) ** 2
    eW_gt = np.zeros((len(ie), 2))
    eW_rlg = np.zeros((len(ie), 2))
    nees_gt = np.zeros(len(ie))
    nees_rlg = np.zeros(len(ie))
    for k in range(len(ie)):
        i_e, i_g = ie[k], ig[k]
        ew1 = tilt_err_from_up(R_est_cal[k] @ R_lvl[i_g, 2, :])
        ew2 = tilt_err_from_up(R_est_cal[k] @ R_rlg[i_g, 2, :])
        eW_gt[k] = ew1 * RAD2DEG
        eW_rlg[k] = ew2 * RAD2DEG

        P3 = np.array([
            [diag["P_3"][i_e], diag["P_rot_34"][i_e], diag["P_rot_35"][i_e]],
            [diag["P_rot_34"][i_e], diag["P_4"][i_e], diag["P_rot_45"][i_e]],
            [diag["P_rot_35"][i_e], diag["P_rot_45"][i_e], diag["P_5"][i_e]],
        ])
        P_th = (R_est[k] @ P3 @ R_est[k].T)[:2, :2]
        R2 = R_est[k, :2, :2]
        W_body = np.diag([(0.004 * diag["omega_x"][i_e]) ** 2, (0.004 * diag["omega_y"][i_e]) ** 2])
        R_eval = r_eval_floor * np.eye(2) + R2 @ W_body @ R2.T
        S = P_th + R_eval
        nees_gt[k] = 0.5 * float(ew1 @ np.linalg.solve(S, ew1))
        nees_rlg[k] = 0.5 * float(ew2 @ np.linalg.solve(S, ew2))

    m30 = (t_rel >= 30.0) & (spd >= 0.5)
    print("\n=== SMOKING GUN: IE2_PG rep1 evaluated vs GT poses vs RLG-strapdown R_rlg (t>=30s, v>=0.5) ===")
    print(f"  vs GT poses:     |eW| med={np.median(np.linalg.norm(eW_gt[m30],axis=1)):.4f}d, RMS={math.sqrt(np.mean(np.sum(eW_gt[m30]**2,axis=1))):.4f}d, max={np.linalg.norm(eW_gt[m30],axis=1).max():.4f}d | NEES med={np.median(nees_gt[m30]):.3f}, mean={np.mean(nees_gt[m30]):.3f}")
    print(f"  vs R_rlg (RLG):  |eW| med={np.median(np.linalg.norm(eW_rlg[m30],axis=1)):.4f}d, RMS={math.sqrt(np.mean(np.sum(eW_rlg[m30]**2,axis=1))):.4f}d, max={np.linalg.norm(eW_rlg[m30],axis=1).max():.4f}d | NEES med={np.median(nees_rlg[m30]):.3f}, mean={np.mean(nees_rlg[m30]):.3f}")
    for t0_b in range(0, 230, 20):
        mb = (t_rel >= t0_b) & (t_rel < t0_b + 20) & (spd >= 0.5)
        if np.any(mb):
            print(
                f"  {t0_b:3d}-{t0_b+20:3d}s: vsGT |eW|={np.median(np.linalg.norm(eW_gt[mb],axis=1)):.3f}d NEES={np.median(nees_gt[mb]):6.2f} | "
                f"vsRLG |eW|={np.median(np.linalg.norm(eW_rlg[mb],axis=1)):.3f}d NEES={np.median(nees_rlg[mb]):6.2f}"
            )

    # Also check: what happens to PG1 100m RPE of C0, VF, IE2_W, IE2_M if we replace ONLY G[i]'s attitude R_G[i] with R_rlg[i]?!
    print("\n=== CHECK: What happens to Seg 0..4 RPE if GT attitude R_G is replaced by R_rlg (keeping GT positions p_G)? ===")
    part1 = json.loads((OUT_IE3D / "part1_rpe_theta.json").read_text())
    segs = part1["runs"]["IE2_PG"]["rep1"]["segs_t5"]
    # Build G_rlg with R_rlg and p_lvl on t>=5s
    m5 = t_rel >= 5.0
    ig5 = ig[m5]
    p_g5 = gt["p_lvl"][ig5]
    R_g5 = R_lvl[ig5]
    R_rlg5 = R_rlg[ig5]
    for grp in ("C0_ie_PG", "VF_PG", "IE2_PG"):
        odom = np.loadtxt(OUT_IE2 / grp / "rep1/trajectory.tum")
        t_e, p_e, R_e = odom[:, 0], odom[:, 1:4], quat_xyzw_to_R(odom[:, 4:8])
        R_ec = np.einsum("nij,jk->nik", R_e, dR_cal)
        ie_o = np.clip(np.searchsorted(t_e, gt_t[ig5]), 1, len(t_e) - 1)
        ie_o = np.where(np.abs(t_e[ie_o - 1] - gt_t[ig5]) < np.abs(t_e[ie_o] - gt_t[ig5]), ie_o - 1, ie_o)
        e_orig_list, e_rlg_list = [], []
        for s_obj in segs:
            i, j = s_obj["i"], s_obj["j"]
            t_dE = R_ec[ie_o[i]].T @ (p_e[ie_o[j]] - p_e[ie_o[i]])
            t_dG = R_g5[i].T @ (p_g5[j] - p_g5[i])
            t_dGr = R_rlg5[i].T @ (p_g5[j] - p_g5[i])
            e_orig_list.append(float(np.linalg.norm(t_dE - t_dG)))
            e_rlg_list.append(float(np.linalg.norm(t_dE - t_dGr)))
        rms_o = math.sqrt(np.mean(np.square(e_orig_list)))
        rms_r = math.sqrt(np.mean(np.square(e_rlg_list)))
        print(f"  {grp:10s}: orig_RPE={rms_o:.4f}m {[round(x,3) for x in e_orig_list]} | R_rlg_RPE={rms_r:.4f}m {[round(x,3) for x in e_rlg_list]}")

    out = {
        "ie2_vs_gt_nees_med": round(float(np.median(nees_gt[m30])), 4),
        "ie2_vs_gt_nees_mean": round(float(np.mean(nees_gt[m30])), 4),
        "ie2_vs_rlg_nees_med": round(float(np.median(nees_rlg[m30])), 4),
        "ie2_vs_rlg_nees_mean": round(float(np.mean(nees_rlg[m30])), 4),
        "ie2_vs_gt_eW_med_deg": round(float(np.median(np.linalg.norm(eW_gt[m30], axis=1))), 4),
        "ie2_vs_rlg_eW_med_deg": round(float(np.median(np.linalg.norm(eW_rlg[m30], axis=1))), 4),
        "ie2_vs_gt_eW_rms_deg": round(float(math.sqrt(np.mean(np.sum(eW_gt[m30] ** 2, axis=1)))), 4),
        "ie2_vs_rlg_eW_rms_deg": round(float(math.sqrt(np.mean(np.sum(eW_rlg[m30] ** 2, axis=1)))), 4),
        "ie2_vs_gt_eW_max_deg": round(float(np.linalg.norm(eW_gt[m30], axis=1).max()), 4),
        "ie2_vs_rlg_eW_max_deg": round(float(np.linalg.norm(eW_rlg[m30], axis=1).max()), 4),
    }
    (OUT_IE3D / "part6_rlg_gt_audit.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
