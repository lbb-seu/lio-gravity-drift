#!/usr/bin/env python3
"""IE3-D Part 6b: Pure zero-bias-subtraction Earth-rotation-compensated RLG strapdown check on Beltway1 & PG1.
Anchors R_rlg at open-sky static roof [111, 118]s (where ref_acc agrees with GT to 0.099 deg & w_ref agrees with Earth_body to 0.10 dph!).
Also checks IE2_M (map frame) vs IE2_W vs C0 vs VF under R_rlg!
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


def load_ie_diag(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def build_pure_rlg(seq):
    sd = DATASET_ROOT / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    t_rel = gt_t - gt_t[0]
    ref_imu = np.loadtxt(sd / "refsys/imu.txt")
    ref_t, ref_gyr, ref_acc = ref_imu[:, 0] * 1e-9, ref_imu[:, 8:11], ref_imu[:, 14:17]

    nav = np.loadtxt(sd / "refsys/navsatfix.txt")
    lat0, lon0 = nav[0, 1], nav[0, 2]
    nav_t = nav[:, 0] * 1e-9
    idx_n = np.clip(np.searchsorted(nav_t, gt_t), 0, len(nav_t) - 1)
    dE = (nav[idx_n, 2] - lon0) * DEG2RAD * 6378137.0 * math.cos(lat0 * DEG2RAD)
    dN = (nav[idx_n, 1] - lat0) * DEG2RAD * 6378137.0
    P_xy = p_lvl[:, :2] - p_lvl[:, :2].mean(0)
    G_en = np.column_stack([dE - dE.mean(), dN - dN.mean()])
    U2, _, Vt2 = np.linalg.svd(P_xy.T @ G_en)
    R_gt_to_enu = Vt2.T @ U2.T
    if np.linalg.det(R_gt_to_enu) < 0:
        Vt2[-1, :] *= -1
        R_gt_to_enu = Vt2.T @ U2.T

    omega_E = 7.2921159e-5
    w_E_enu = np.array([0.0, omega_E * math.cos(lat0 * DEG2RAD), omega_E * math.sin(lat0 * DEG2RAD)])
    R3 = np.eye(3)
    R3[:2, :2] = R_gt_to_enu
    w_E_gtW = R3.T @ w_E_enu

    # Anchor at static open-sky frame (leveling anchor using ref_acc gravity at anchor so even the 0.09 deg GT anchor offset is removed!)
    k_anc = int(np.searchsorted(t_rel, 160.0 if seq == "Beltway1" else 114.5))
    # Average ref_acc over pure static window [111, 118]s for PG1, [155, 180]s for BW1
    t0_s, t1_s = (155.0, 180.0) if seq == "Beltway1" else (111.0, 118.0)
    m_st = (t_rel >= t0_s) & (t_rel <= t1_s)
    ks_st = np.where(m_st)[0]
    mr = (ref_t >= gt_t[ks_st[0]]) & (ref_t <= gt_t[ks_st[-1]])
    f_st = ref_acc[mr].mean(0)
    u_st_W = R_lvl[k_anc] @ (f_st / np.linalg.norm(f_st))
    R_anc_fix = align_vec_to_z(u_st_W)
    R_anc = R_anc_fix @ R_lvl[k_anc]

    n = len(gt_t)
    dR_comp = np.repeat(np.eye(3)[None, :, :], n - 1, axis=0)
    for k in range(n - 1):
        i0 = int(np.searchsorted(ref_t, gt_t[k]))
        i1 = int(np.searchsorted(ref_t, gt_t[k + 1]))
        w_E_b = R_lvl[k].T @ w_E_gtW
        dR = np.eye(3)
        for i in range(max(0, i0), min(len(ref_t) - 1, i1)):
            dt_i = ref_t[i + 1] - ref_t[i]
            if 0 < dt_i < 0.05:
                w_c = 0.5 * (ref_gyr[i] + ref_gyr[i + 1]) - w_E_b
                dR = dR @ exp_so3(w_c * dt_i)
        dR_comp[k] = dR

    R_rlg = np.zeros_like(R_lvl)
    R_rlg[k_anc] = R_anc
    for k in range(k_anc, n - 1):
        R_rlg[k + 1] = R_rlg[k] @ dR_comp[k]
    for k in range(k_anc - 1, -1, -1):
        R_rlg[k] = R_rlg[k + 1] @ dR_comp[k].T

    # Verify R_rlg against static ref_acc at t=[222.9, 223.8]s on PG1!
    e_gt_vs_rlg = np.array([tilt_err_from_up(R_lvl[k] @ R_rlg[k, 2, :]) * RAD2DEG for k in range(n)])
    print(f"=== Pure Zero-Bias-Sub RLG Strapdown vs GT ({seq}) ===")
    print(f"  RMS={math.sqrt(np.mean(np.sum(e_gt_vs_rlg**2,axis=1))):.4f}d, med={np.median(np.linalg.norm(e_gt_vs_rlg,axis=1)):.4f}d, max={np.linalg.norm(e_gt_vs_rlg,axis=1).max():.4f}d")
    if seq == "ParkingGarage1":
        # Check static exit [222.9, 223.8]s!
        m_ex = (t_rel >= 222.9) & (t_rel <= 223.8)
        k_ex = np.where(m_ex)[0]
        mr_ex = (ref_t >= gt_t[k_ex[0]]) & (ref_t <= gt_t[k_ex[-1]])
        f_ex = ref_acc[mr_ex].mean(0)
        u_ex_b = f_ex / np.linalg.norm(f_ex)
        ang_rlg_acc = math.degrees(math.acos(float(np.clip(np.dot(R_rlg[k_ex[len(k_ex)//2], 2, :], u_ex_b), -1, 1))))
        ang_gt_acc = math.degrees(math.acos(float(np.clip(np.dot(R_lvl[k_ex[len(k_ex)//2], 2, :], u_ex_b), -1, 1))))
        print(f"  Exit static [222.9,223.8]s verification: |R_rlg - ref_acc|={ang_rlg_acc:.4f}d vs |R_GT - ref_acc|={ang_gt_acc:.4f}d!!")
        for t0_b in range(0, 230, 20):
            mb = (t_rel >= t0_b) & (t_rel < t0_b + 20)
            if np.any(mb):
                em = e_gt_vs_rlg[mb].mean(0)
                print(f"    {t0_b:3d}-{t0_b+20:3d}s: GT_err_vs_RLG=({em[0]:+.3f},{em[1]:+.3f})d (|{np.linalg.norm(em):.3f}|d)")
    return gt_t, t_rel, R_lvl, R_rlg, e_gt_vs_rlg


def main():
    build_pure_rlg("Beltway1")
    gt_t, t_rel_gt, R_lvl, R_rlg, e_gt_vs_rlg = build_pure_rlg("ParkingGarage1")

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
    print("\n=== IE2_PG rep1 vs GT vs Pure RLG Strapdown (t>=30s, v>=0.5) ===")
    print(f"  vs GT:  |eW| med={np.median(np.linalg.norm(eW_gt[m30],axis=1)):.4f}d, RMS={math.sqrt(np.mean(np.sum(eW_gt[m30]**2,axis=1))):.4f}d, max={np.linalg.norm(eW_gt[m30],axis=1).max():.4f}d | NEES med={np.median(nees_gt[m30]):.3f}, mean={np.mean(nees_gt[m30]):.3f}")
    print(f"  vs RLG: |eW| med={np.median(np.linalg.norm(eW_rlg[m30],axis=1)):.4f}d, RMS={math.sqrt(np.mean(np.sum(eW_rlg[m30]**2,axis=1))):.4f}d, max={np.linalg.norm(eW_rlg[m30],axis=1).max():.4f}d | NEES med={np.median(nees_rlg[m30]):.3f}, mean={np.mean(nees_rlg[m30]):.3f}")
    for t0_b in range(0, 230, 20):
        mb = (t_rel >= t0_b) & (t_rel < t0_b + 20) & (spd >= 0.5)
        if np.any(mb):
            print(
                f"  {t0_b:3d}-{t0_b+20:3d}s: vsGT |eW|={np.median(np.linalg.norm(eW_gt[mb],axis=1)):.3f}d NEES={np.median(nees_gt[mb]):6.2f} | "
                f"vsRLG |eW|={np.median(np.linalg.norm(eW_rlg[mb],axis=1)):.3f}d NEES={np.median(nees_rlg[mb]):6.2f}"
            )

    # Check RPE of C0, VF, IE2_W, IE2_M under R_rlg vs GT!
    part1 = json.loads((OUT_IE3D / "part1_rpe_theta.json").read_text())
    segs = part1["runs"]["IE2_PG"]["rep1"]["segs_t5"]
    m5 = t_rel >= 5.0
    ig5 = ig[m5]
    p_g5 = gt["p_lvl"][ig5]
    R_g5 = R_lvl[ig5]
    R_rlg5 = R_rlg[ig5]

    print("\n=== RPE under GT vs Pure RLG Attitude (Seg 0..4, rep1) ===")
    th_all = np.column_stack([diag["theta_x"], diag["theta_y"]])
    R_th_all = np.array([exp_so3(np.array([th[0], th[1], 0.0])) for th in th_all])
    R_W_all = quat_xyzw_to_R(np.column_stack([diag["q_x"], diag["q_y"], diag["q_z"], diag["q_w"]]))
    R_M_all = np.einsum("nji,njk->nik", R_th_all, R_W_all)
    t_M_all = np.column_stack([diag["t_M_x"], diag["t_M_y"], diag["t_M_z"]])
    p_W_all = np.column_stack([diag["p_W_x"], diag["p_W_y"], diag["p_W_z"]])

    rpe_cmp = {}
    for label, R_src, p_src, t_src in [
        ("IE2_W", np.einsum("nij,jk->nik", R_W_all, dR_cal), p_W_all, t_d),
        ("IE2_M", np.einsum("nij,jk->nik", R_M_all, dR_cal), t_M_all, t_d),
    ]:
        ie_o = np.clip(np.searchsorted(t_src, gt_t[ig5]), 1, len(t_src) - 1)
        ie_o = np.where(np.abs(t_src[ie_o - 1] - gt_t[ig5]) < np.abs(t_src[ie_o] - gt_t[ig5]), ie_o - 1, ie_o)
        eo, er = [], []
        for s_obj in segs:
            i, j = s_obj["i"], s_obj["j"]
            t_dE = R_src[ie_o[i]].T @ (p_src[ie_o[j]] - p_src[ie_o[i]])
            eo.append(float(np.linalg.norm(t_dE - R_g5[i].T @ (p_g5[j] - p_g5[i]))))
            er.append(float(np.linalg.norm(t_dE - R_rlg5[i].T @ (p_g5[j] - p_g5[i]))))
        print(f"  {label:10s}: orig_RPE={math.sqrt(np.mean(np.square(eo))):.4f}m {[round(x,3) for x in eo]} | R_rlg_RPE={math.sqrt(np.mean(np.square(er))):.4f}m {[round(x,3) for x in er]}")
        rpe_cmp[label] = {"orig": round(math.sqrt(np.mean(np.square(eo))), 4), "rlg": round(math.sqrt(np.mean(np.square(er))), 4), "segs_orig": [round(x, 4) for x in eo], "segs_rlg": [round(x, 4) for x in er]}

    for grp in ("C0_ie_PG", "VF_PG"):
        odom = np.loadtxt(OUT_IE2 / grp / "rep1/trajectory.tum")
        t_e, p_e, R_e = odom[:, 0], odom[:, 1:4], quat_xyzw_to_R(odom[:, 4:8])
        R_ec = np.einsum("nij,jk->nik", R_e, dR_cal)
        ie_o = np.clip(np.searchsorted(t_e, gt_t[ig5]), 1, len(t_e) - 1)
        ie_o = np.where(np.abs(t_e[ie_o - 1] - gt_t[ig5]) < np.abs(t_e[ie_o] - gt_t[ig5]), ie_o - 1, ie_o)
        eo, er = [], []
        for s_obj in segs:
            i, j = s_obj["i"], s_obj["j"]
            t_dE = R_ec[ie_o[i]].T @ (p_e[ie_o[j]] - p_e[ie_o[i]])
            eo.append(float(np.linalg.norm(t_dE - R_g5[i].T @ (p_g5[j] - p_g5[i]))))
            er.append(float(np.linalg.norm(t_dE - R_rlg5[i].T @ (p_g5[j] - p_g5[i]))))
        print(f"  {grp:10s}: orig_RPE={math.sqrt(np.mean(np.square(eo))):.4f}m {[round(x,3) for x in eo]} | R_rlg_RPE={math.sqrt(np.mean(np.square(er))):.4f}m {[round(x,3) for x in er]}")
        rpe_cmp[grp] = {"orig": round(math.sqrt(np.mean(np.square(eo))), 4), "rlg": round(math.sqrt(np.mean(np.square(er))), 4), "segs_orig": [round(x, 4) for x in eo], "segs_rlg": [round(x, 4) for x in er]}

    out = {
        "gt_vs_rlg_rms_deg": round(float(math.sqrt(np.mean(np.sum(e_gt_vs_rlg ** 2, axis=1)))), 4),
        "gt_vs_rlg_max_deg": round(float(np.linalg.norm(e_gt_vs_rlg, axis=1).max()), 4),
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
        "rpe_cmp": rpe_cmp,
    }
    (OUT_IE3D / "part6b_pure_rlg_audit.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
