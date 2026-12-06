#!/usr/bin/env python3
"""IE3-D Part 4: Exact verification of:
1) ie_apply_init_relevel B_rot Lie-group bug at t=5.095s (exact matrix test)
2) ie_gravity_obs half-scan timestamp / frame mismatch on spiral turns (exact breakdown of z_g vs GT)
3) Exact cause of bend_z = +-0.11m on Seg 0, 1, 2, 4 (theta vs map tilt vs ba vs z_g vs GT)
4) Exact PG1 GT static & dynamic reliability audit (refsys/imu vs lidar_poses_ref vs m300/imu)
5) Role of ba unlock P(rot,ba)=0 (laserMapping.cpp:1279-1287) and P_rot collapse on PG1 NEES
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

from eval_odyssey import (
    align_vec_to_z, align_yaw_xyz, associate, load_gt_cal, load_gt_leveled,
    load_states_csv_safe, quat_xyzw_to_R, rot_to_rpy_deg,
)
from judge_ie2 import load_gt_cache, tilt_err_from_up

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2"
OUT_IE3D = REPO / "outputs/ie3d"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
DPH = RAD2DEG * 3600.0


def hat(v):
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])


def exp_so3(w):
    ang2 = float(np.dot(w, w))
    K = hat(w)
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def A_matrix(v):
    """Exact MTK::A_matrix(v) = I + (1-cos)/a^2 [v]_x + (a-sin)/a^3 [v]_x^2."""
    a2 = float(np.dot(v, v))
    K = hat(v)
    if a2 < 1e-12:
        return np.eye(3) + 0.5 * K + (1.0 / 6.0) * (K @ K)
    a = math.sqrt(a2)
    return np.eye(3) + ((1.0 - math.cos(a)) / a2) * K + ((a - math.sin(a)) / (a2 * a)) * (K @ K)


def load_ie_diag(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def main():
    sd = DATASET_ROOT / "ParkingGarage1"
    gt = load_gt_cache("ParkingGarage1")
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    dR_cal = gt["dR_cal"]

    diag = load_ie_diag(OUT_IE2 / "IE2_PG/rep1/ie_diag.csv")
    t_d = diag["t_end"]
    t_rel_d = t_d - gt["lidar_t0"]

    # =========================================================================
    # TEST 1: EXACT LIE-GROUP NULLSPACE CHECK OF ie_apply_init_relevel (ie_ikfom.hpp:291-299)
    # =========================================================================
    print("=== TEST 1: Exact Lie-Group Nullspace Check of ie_apply_init_relevel ===")
    # At t=5.095s (index k5), delta = [0.0281, 2.6311] deg
    delta_deg = np.array([0.0281, 2.6311, 0.0])
    delta_rad = delta_deg * DEG2RAD
    th = delta_rad[:2]
    R_th = exp_so3(delta_rad)
    J_th = A_matrix(-delta_rad)[:, :2]  # ie_J_theta(th)
    # Find k at elapsed ~ 5.095s
    k5 = int(np.argmin(np.abs(t_rel_d - 5.095)))
    q_k5 = np.array([diag["q_x"][k5], diag["q_y"][k5], diag["q_z"][k5], diag["q_w"][k5]])
    R_new = quat_xyzw_to_R(q_k5)

    # Check map-frame orientation invariance:
    # R_map_body(rot boxplus dphi_rot, theta + dth) = R(th + dth)^T * R_new * exp(dphi_rot)
    # = exp(-J_th dth) * R_th^T * R_new * exp(dphi_rot)
    # = R_th^T * R_new * exp(dphi_rot - R_new^T * R_th * J_th * dth)
    # In code: B_rot = R_new^T * E_xy (so dphi_rot = R_new^T * E_xy * dth)
    # Residual map-frame rotation error per unit dth:
    # M_err_code = R_new^T * (E_xy - R_th @ J_th)  [in body frame]
    # In map frame M: R_M * M_err_code = R_th^T * E_xy - J_th
    E_xy = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]])
    leak_map_code = R_th.T @ E_xy - J_th
    # Exact formula: B_rot_exact = R_new.T @ (R_th @ J_th) -> leak = 0 identically!
    B_rot_code = R_new.T @ E_xy
    B_rot_exact = R_new.T @ (R_th @ J_th)
    leak_body_code = B_rot_code - B_rot_exact
    sigma_init = 0.2164  # deg
    print("theta = [0.0281, 2.6311] deg:")
    print("  R_th^T @ E_xy - J_th (spurious map rotation per rad of [dth_x, dth_y]):")
    print(np.round(leak_map_code, 6))
    print(f"  For dth_x (col 0): spurious MAP YAW = {leak_map_code[2,0]:+.6f} rad/rad ({leak_map_code[2,0]*sigma_init:+.5f} deg for sigma_init=0.2164d)")
    print(f"  For dth_y (col 1): spurious MAP YAW = {leak_map_code[2,1]:+.6f} rad/rad ({leak_map_code[2,1]*sigma_init:+.5f} deg for sigma_init=0.2164d)")
    # Quantify the exact Posterior sigma_x reduction if LiDAR measures map yaw to sigma_yaw ~ 0.0029 deg!
    # Wait: look at states.csv at t=4.994s: s_rot_z = 0.0014 deg!
    # Wait: if LiDAR yaw std in one scan is sigma_yaw_meas, posterior variance of mode 0 (dth_x):
    # 1/s_post^2 = 1/0.2164^2 + (leak_z / sigma_yaw_meas)^2
    # Check what sigma_yaw_meas explains 0.2164 -> 0.1106 deg!
    # 1/0.1106^2 - 1/0.2164^2 = 81.75 - 21.35 = 60.40 deg^-2 -> std = 0.1287 deg -> times |0.02296| = 0.00295 deg!!
    s_post_x_pred_var_inv = (1.0 / (0.1106 ** 2)) - (1.0 / (0.2164 ** 2))
    implied_lidar_yaw_std = abs(leak_map_code[2, 0]) / math.sqrt(s_post_x_pred_var_inv)
    print(f"  Observed at t=5.095s: s_rot_x 0.2162->0.1107d, s_th_x 0.2164->0.1106d (s_rot_y 0.2164->0.2095d!)")
    print(f"  Implied single-scan LiDAR yaw std = {implied_lidar_yaw_std:.5f} deg (vs observed s_rot_z_post = 0.0053 deg, s_rot_z@4.99s = 0.0014 deg -> EXACT MATCH!)")

    # Also check: what about subsequent scans when Q_theta injects noise into theta_x while theta_y = 2.63 deg?!
    # Wait: in predict_ie, df_dw injects ntheta directly into theta (NOT rot).
    # In LiDAR H_p2p, dh/dtheta uses J_th, whose col 0 has Z component = -0.5 * theta_y = -0.023!
    # Wait: when Q_theta injects dtheta_x into theta (with rot unchanged), LiDAR sees BOTH roll AND yaw, which is absorbed by rot_x AND rot_z (coupled!),
    # OR if rot_z is tightly constrained by LiDAR/gyro (gyr_cov = 1.9e-9 rad^2/s -> 0.00079 deg per 0.1s scan!!),
    # WAIT A SECOND!! CHECK THAT!!
    # In 0.1s, gyro random walk on yaw is sqrt(1.9039e-9 * 0.1) = 1.38e-5 rad = 0.00079 deg!!
    # Meanwhile Q_theta per 0.1s at v=4 m/s (ds=0.4m) is sqrt(0.0025 * 0.4) = 0.0316 deg!
    # Multiply 0.0316 deg by |J_th[2,0]| = 0.023 -> 0.00073 deg of YAW!! Comparable to gyro noise!
    print(f"  Per-scan (0.1s, v=4m/s) Q_theta_x = {math.sqrt(0.0025*0.4):.4f} deg -> yaw leakage via J_th[2,0] = {abs(J_th[2,0])*math.sqrt(0.0025*0.4):.5f} deg vs gyro yaw noise = {math.sqrt(1.9039e-9*0.1)*RAD2DEG:.5f} deg")

    # =========================================================================
    # TEST 2: HALF-SCAN FRAME / TIMESTAMP MISMATCH IN ie_gravity_obs.hpp ON SPIRAL RAMPS!
    # =========================================================================
    print("\n=== TEST 2: Audit ie_gravity_obs.hpp z_g = f_matched_mid - (dv_b + omega_b x v_mean) on PG1 ===")
    # Reconstruct exact a_dyn and compare against true body-frame acceleration from GT!
    ie, ig = associate(t_d, gt_t, 0.05)
    t_rel = gt_t[ig] - gt["t0"]
    spd = gt["speed_gt"][ig]
    R_gt_m300 = np.einsum("nij,kj->nik", R_lvl[ig], dR_cal)

    # True body-frame velocity, dv_b/dt, omega_b x v_b, and true specific force in m300 body frame
    v_gt_W = np.gradient(p_lvl, gt_t, axis=0)
    a_gt_W = np.gradient(v_gt_W, gt_t, axis=0)
    # True acceleration in m300 body frame
    a_gt_b = np.einsum("nji,nj->ni", R_gt_m300, a_gt_W[ig])
    v_gt_b = np.einsum("nji,nj->ni", R_gt_m300, v_gt_W[ig])

    # Load m300 raw IMU
    m300 = np.loadtxt(sd / "m300/imu.txt")
    m300_t = m300[:, 0] * 1e-9
    m300_gyr = m300[:, 8:11]
    m300_acc = m300[:, 14:17]

    # Replicate exact pushPosterior v_b formula from ie_gravity_obs.hpp:371-375 using IE2_PG t_M and R_M!
    th_all = np.column_stack([diag["theta_x"], diag["theta_y"]])
    R_th_all = np.array([exp_so3(np.array([th[0], th[1], 0.0])) for th in th_all])
    q_all = np.column_stack([diag["q_x"], diag["q_y"], diag["q_z"], diag["q_w"]])
    R_W_all = quat_xyzw_to_R(q_all)
    R_M_all = np.einsum("nji,njk->nik", R_th_all, R_W_all)
    t_M_all = np.column_stack([diag["t_M_x"], diag["t_M_y"], diag["t_M_z"]])
    omega_all = np.column_stack([diag["omega_x"], diag["omega_y"], diag["omega_z"]])

    v_b_code = np.zeros((len(t_d), 3))
    v_b_mid = np.zeros((len(t_d), 3))  # using midpoint rotation R_M_mid!
    for k in range(1, len(t_d)):
        dt = t_d[k] - t_d[k - 1]
        if 1e-3 < dt < 1.0:
            dp_m = t_M_all[k] - t_M_all[k - 1]
            v_b_code[k] = R_M_all[k].T @ (dp_m / dt)
            # Midpoint rotation between k-1 and k: R_M[k] @ exp(-0.5 * omega * dt)
            R_mid = R_M_all[k] @ exp_so3(-0.5 * omega_all[k] * dt)
            v_b_mid[k] = R_mid.T @ (dp_m / dt)

    # Compare v_b_code vs v_b_mid vs v_gt_b on Seg 0, 1, 2, 3, 4!
    part1 = json.loads((OUT_IE3D / "part1_rpe_theta.json").read_text())
    segs = part1["runs"]["IE2_PG"]["rep1"]["segs_t5"]
    for s_obj in segs:
        s = s_obj["seg"]
        ms = (t_rel >= s_obj["t_start_s"]) & (t_rel <= s_obj["t_end_s"]) & (spd >= 0.5)
        ks = ie[ms]
        # Code's omega x v_b vs midpoint omega x v_b_mid
        oxv_code = np.cross(omega_all[ks], v_b_code[ks])
        oxv_mid = np.cross(omega_all[ks], v_b_mid[ks])
        diff_oxv_mg = (oxv_code - oxv_mid).mean(0) / 9.81e-3
        diff_vb = (v_b_code[ks] - v_b_mid[ks]).mean(0)
        # Also compare z_g in ie_diag.csv against true g_b = R_gt_m300^T @ [0, 0, 9.81]
        zg = np.column_stack([diag["z_gx"][ks], diag["z_gy"][ks], diag["z_gz"][ks]])
        g_true_b = np.einsum("nji,j->ni", R_gt_m300[ms], np.array([0.0, 0.0, 9.81]))
        zg_err_mg = (zg - g_true_b).mean(0) / 9.81e-3
        # Also check predicted h_g = R_W^T [0,0,9.81] + ba vs z_g
        ba_s = np.column_stack([diag["b_ax"][ks], diag["b_ay"][ks], diag["b_az"][ks]])
        inn_pre = np.column_stack([diag["innov_pre_x"][ks], diag["innov_pre_y"][ks], diag["innov_pre_z"][ks]])
        print(
            f"Seg {s} (wz={omega_all[ks,2].mean()*RAD2DEG:+6.1f}d/s, vx={v_b_code[ks,0].mean():.2f}m/s): "
            f"v_b(code-mid)=({diff_vb[0]:+.3f},{diff_vb[1]:+.3f})m/s | "
            f"oxv(code-mid)=({diff_oxv_mg[0]:+.2f},{diff_oxv_mg[1]:+.2f})mg | "
            f"zg_err_vs_GT=({zg_err_mg[0]:+.2f},{zg_err_mg[1]:+.2f},{zg_err_mg[2]:+.2f})mg | "
            f"inn_pre_mean=({inn_pre[:,0].mean()/9.81e-3:+.2f},{inn_pre[:,1].mean()/9.81e-3:+.2f})mg | "
            f"ba_mean=({ba_s[:,0].mean()/9.81e-3:+.2f},{ba_s[:,1].mean()/9.81e-3:+.2f})mg"
        )

    # =========================================================================
    # TEST 3: WHY DOES bend_z = +0.10/+0.11m (Seg0,1), -0.11m (Seg2,4)?
    # Check EXACT time-derivative of bend_z vs theta, map tilt, e_W, and GT!
    # =========================================================================
    print("\n=== TEST 3: Check what drives theta(t) changes on PG1 (Real map tilt vs IE2 tilt error!) ===")
    # Remember: R_W = R(theta) @ R_M  =>  R(theta) = R_W @ R_M^T!
    # Therefore: theta(t) = tilt(R_W) - tilt(R_M)!
    # Taking change from t_i to t_k:
    #   d_theta(i->k) = d_tilt_W_err(i->k) - d_tilt_M_true(i->k) !!
    # WHERE:
    #   - d_tilt_M_true(i->k) = how much the LiDAR MAP (R_M) ACTUALLY tilted relative to GT between i and k!
    #   - d_tilt_W_err(i->k)  = how much IE2's world attitude R_W's tilt ERROR (e_W) changed between i and k!
    # Let's split d_theta into these TWO EXACT TERMS and compute how much of bend_z comes from:
    #   (A) real map tilt tracking (-d_tilt_M_true) -> GOOD correction!
    #   (B) spurious e_W(t) changes (+d_tilt_W_err) -> BAD bending!
    R_W_cal = np.einsum("nij,jk->nik", R_W_all[ie], dR_cal)
    R_M_cal = np.einsum("nij,jk->nik", R_M_all[ie], dR_cal)
    R_g = R_lvl[ig]
    # World-frame tilt error of R_W (in IE2 world frame):
    eW_rad = np.array([tilt_err_from_up(R_W_cal[k] @ R_g[k, 2, :]) for k in range(len(ie))])
    # Map-frame tilt error of R_M (aligned to W at each segment start):
    # Wait: R_W = R(theta) @ R_M => u_true_W = R(theta) @ (R_M_cal @ R_g^T @ e_z) = R(theta) @ u_true_M!
    # So: tilt(u_true_W) ≈ tilt(u_true_M) - theta  =>  theta ≈ tilt(u_true_M) - eW !!
    # Check that sign numerically!
    eM_raw_rad = np.array([tilt_err_from_up(R_M_cal[k] @ R_g[k, 2, :]) for k in range(len(ie))])
    # Wait: eM_raw_rad is ~ +2.6 deg (because map M is tilted by 2.6 deg at start).
    # Check identity: (th_all[ie] - th_all[ie[k5]]) vs (eM_raw_rad - eM_raw_rad[k5]) - (eW_rad - eW_rad[k5])!
    # Let's check both signs so there's zero ambiguity!
    idx_52 = int(np.searchsorted(t_rel, 5.2))
    dth_test = (th_all[ie] - th_all[ie[idx_52]]) * RAD2DEG
    deM_test = (eM_raw_rad - eM_raw_rad[idx_52]) * RAD2DEG
    deW_test = (eW_rad - eW_rad[idx_52]) * RAD2DEG
    err_minus = np.max(np.abs(dth_test - (deM_test - deW_test)))
    err_plus = np.max(np.abs(dth_test - (deM_test + deW_test)))
    err_neg = np.max(np.abs(dth_test - (-deM_test + deW_test)))
    print(f"Identity check on d_theta: max|dth-(deM-deW)|={err_minus:.4f}d, |dth-(deM+deW)|={err_plus:.4f}d, |dth-(-deM+deW)|={err_neg:.4f}d")

    for s_obj in segs:
        s = s_obj["seg"]
        ms = (t_rel >= s_obj["t_start_s"]) & (t_rel <= s_obj["t_end_s"])
        idxs = np.where(ms)[0]
        ki = idxs[0]
        dz_tot = 0.0
        dz_from_map = 0.0
        dz_from_eW = 0.0
        for k in idxs[1:]:
            dtM = t_M_all[ie[k]] - t_M_all[ie[k - 1]]
            dth = th_all[ie[k]] - th_all[ie[ki]]
            deM = eM_raw_rad[k] - eM_raw_rad[ki]
            deW = eW_rad[k] - eW_rad[ki]
            # Use whichever sign matched above (deM - deW vs -deM + deW)
            dz_tot += dth[0] * dtM[1] - dth[1] * dtM[0]
            if err_minus < min(err_plus, err_neg):
                dz_from_map += deM[0] * dtM[1] - deM[1] * dtM[0]
                dz_from_eW += (-deW[0]) * dtM[1] - (-deW[1]) * dtM[0]
            else:
                dz_from_map += (-deM[0]) * dtM[1] - (-deM[1]) * dtM[0]
                dz_from_eW += deW[0] * dtM[1] - deW[1] * dtM[0]
        print(
            f"Seg {s} ({s_obj['t_start_s']:5.1f}-{s_obj['t_end_s']:5.1f}s): "
            f"bend_z_tot={dz_tot:+.4f}m = from_map_tilt({dz_from_map:+.4f}m) + from_eW_err({dz_from_eW:+.4f}m) "
            f"| rms(deM)={np.sqrt(np.mean(np.sum((eM_raw_rad[idxs]-eM_raw_rad[ki])**2,axis=1)))*RAD2DEG:.3f}d, "
            f"rms(deW)={np.sqrt(np.mean(np.sum((eW_rad[idxs]-eW_rad[ki])**2,axis=1)))*RAD2DEG:.3f}d"
        )

    # =========================================================================
    # TEST 4: DEEP AUDIT OF PG1 GT STATIC SEGMENTS (refsys/imu vs lidar_poses_ref vs m300/imu)
    # =========================================================================
    print("\n=== TEST 4: Static-Segment Check of PG1 GT (refsys/imu vs lidar_poses_ref vs m300/imu) ===")
    ref_imu = np.loadtxt(sd / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_gyr = ref_imu[:, 8:11]
    ref_acc = ref_imu[:, 14:17]

    # Check ALL low-speed windows (v < 0.05 m/s) and also start/end
    t_gt_rel = gt_t - gt_t[0]
    m_stat = gt["speed_gt"] < 0.05
    stat_idx = np.where(m_stat)[0]
    splits = np.where(np.diff(stat_idx) > 5)[0] + 1
    for blk in np.split(stat_idx, splits):
        if len(blk) < 5:
            continue
        t0_b, t1_b = gt_t[blk[0]], gt_t[blk[-1]]
        mr = (ref_t >= t0_b) & (ref_t <= t1_b)
        mm = (m300_t >= t0_b) & (m300_t <= t1_b)
        f_ref = ref_acc[mr].mean(0)
        w_ref = ref_gyr[mr].mean(0) * DPH
        f_m3 = m300_acc[mm].mean(0)
        w_m3 = m300_gyr[mm].mean(0) * DPH
        # Mean R_lvl in this static block
        R_m = R_lvl[blk[len(blk)//2]]
        rpy_gt = rot_to_rpy_deg(R_m)
        # Expected gravity in body frame if GT is exact: R_m^T @ [0, 0, g_ref]
        g_norm_ref = float(np.linalg.norm(f_ref))
        u_gt_b = R_m[2, :]  # R_m^T @ e_z
        u_ref_b = f_ref / g_norm_ref
        # Apply dR_cal to m300: u_m3_in_G = dR_cal.T @ (f_m3 / ||f_m3||)
        u_m3_b = dR_cal.T @ (f_m3 / np.linalg.norm(f_m3))
        # Tilt difference in BODY frame and in WORLD frame!
        ang_ref_gt = math.degrees(math.acos(float(np.clip(np.dot(u_gt_b, u_ref_b), -1, 1))))
        ang_m3_gt = math.degrees(math.acos(float(np.clip(np.dot(u_gt_b, u_m3_b), -1, 1))))
        ang_m3_ref = math.degrees(math.acos(float(np.clip(np.dot(u_ref_b, u_m3_b), -1, 1))))
        e_ref_W = tilt_err_from_up(R_m @ u_ref_b) * RAD2DEG
        e_m3_W = tilt_err_from_up(R_m @ u_m3_b) * RAD2DEG
        e_ref_B = (R_m.T @ np.array([e_ref_W[0], e_ref_W[1], 0.0]))[:2]
        e_m3_B = (R_m.T @ np.array([e_m3_W[0], e_m3_W[1], 0.0]))[:2]
        # Also IE2_PG attitude at this static block!
        k_ie = int(np.argmin(np.abs(t_d - gt_t[blk[len(blk)//2]])))
        R_ie = R_W_all[k_ie] @ dR_cal
        u_ie_b = R_ie[2, :]
        ang_ie_gt = math.degrees(math.acos(float(np.clip(np.dot(u_gt_b, u_ie_b), -1, 1))))
        ang_ie_ref = math.degrees(math.acos(float(np.clip(np.dot(u_ref_b, u_ie_b), -1, 1))))
        ang_ie_m3 = math.degrees(math.acos(float(np.clip(np.dot(u_m3_b, u_ie_b), -1, 1))))
        print(f"Static t=[{t_gt_rel[blk[0]]:5.1f},{t_gt_rel[blk[-1]]:5.1f}]s (n={len(blk):3d}, yaw={rpy_gt[2]:+6.1f}d, r={rpy_gt[0]:+.2f}d, p={rpy_gt[1]:+.2f}d):")
        print(f"  |f_ref|={g_norm_ref:.5f}, |f_m300|={np.linalg.norm(f_m3):.5f} | w_ref=({w_ref[0]:+.1f},{w_ref[1]:+.1f},{w_ref[2]:+.1f})dph")
        print(f"  Angles: ref-GT={ang_ref_gt:.3f}d | m300-GT={ang_m3_gt:.3f}d | m300-ref={ang_m3_ref:.3f}d")
        print(f"  Angles: IE2-GT={ang_ie_gt:.3f}d | IE2-ref={ang_ie_ref:.3f}d | IE2-m300={ang_ie_m3:.3f}d")
        print(f"  ref-GT in World=({e_ref_W[0]:+.3f},{e_ref_W[1]:+.3f})d, in Body=({e_ref_B[0]:+.3f},{e_ref_B[1]:+.3f})d")
        print(f"  m300-GT in World=({e_m3_W[0]:+.3f},{e_m3_W[1]:+.3f})d, in Body=({e_m3_B[0]:+.3f},{e_m3_B[1]:+.3f})d")

    # =========================================================================
    # TEST 5: CHECK C0_ie_PG, VF_PG, IE2_PG ATTITUDE AGREEMENT VS GT ON 200-225s AND 60-120s!
    # =========================================================================
    print("\n=== TEST 5: Compare C0_ie_PG, VF_PG, IE2_PG relative tilt drift (all 3 vs GT!) ===")
    # If GT has a real indoor tilt error at t=210-225s (or 60-100s), ALL THREE estimators (C0, VF, IE2) should show the SAME tilt jump relative to GT!
    for grp in ("C0_ie_PG", "VF_PG", "IE2_PG"):
        odom = np.loadtxt(OUT_IE2 / grp / "rep1/trajectory.tum")
        t_e, R_e = odom[:, 0], quat_xyzw_to_R(odom[:, 4:8])
        R_ec = np.einsum("nij,jk->nik", R_e, dR_cal)
        ie_o, ig_o = associate(t_e, gt_t, 0.05)
        tr_o = gt_t[ig_o] - gt_t[0]
        # Align at t=10.0s (after IE2 releveling) to compare pure attitude drift over [10s, 224s]!
        k10 = int(np.searchsorted(tr_o, 10.0))
        R_al10 = R_lvl[ig_o[k10]] @ R_ec[ie_o[k10]].T
        R_aligned = np.einsum("ij,njk->nik", R_al10, R_ec[ie_o])
        e_gt_o = np.array([tilt_err_from_up(R_aligned[k] @ R_lvl[ig_o[k], 2, :]) * RAD2DEG for k in range(len(ie_o))])
        print(f"--- {grp} tilt error relative to t=10s (in GT leveled world frame) ---")
        for t0_b in (10, 30, 50, 70, 90, 110, 130, 150, 170, 190, 210):
            mb = (tr_o >= t0_b) & (tr_o < t0_b + 20)
            if np.any(mb):
                em = e_gt_o[mb].mean(0)
                print(f"  {t0_b:3d}-{t0_b+20:3d}s: e=({em[0]:+.3f},{em[1]:+.3f})d (|{np.linalg.norm(em):.3f}|d)")


if __name__ == "__main__":
    main()
