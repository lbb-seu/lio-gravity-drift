#!/usr/bin/env python3
"""IE3-D Part 5:
1) Audit PG1 GT step discontinuities (frame 485 & all others), ref_gyro vs GT pose, and static vs dynamic GT tilt error.
2) Audit ie_gravity_obs.hpp exact half-scan errors: (a) v_b = R(t_k)^T dp/dt instead of R_mid^T dp/dt; (b) f_matched_mid centered at t_mid - dt/2 vs dR_fwd starting at mid+1 (missing 0.5*dt!).
3) Quantify exact RPE impact of GT frame 485 / GT indoor tilt drift, and exact NEES contribution of each factor (sigma_init, B_rot bug, P_rot shrinkage, ba/bg, theta, z_g bias, R_eval, GT tilt error, P(rot,ba)=0).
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

from eval_odyssey import align_vec_to_z, associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R, rot_to_rpy_deg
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


def main():
    sd = DATASET_ROOT / "ParkingGarage1"
    gt = load_gt_cache("ParkingGarage1")
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    dR_cal = gt["dR_cal"]
    t_gt_rel = gt_t - gt_t[0]

    ref_imu = np.loadtxt(sd / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_gyr = ref_imu[:, 8:11]
    ref_acc = ref_imu[:, 14:17]

    m300 = np.loadtxt(sd / "m300/imu.txt")
    m300_t = m300[:, 0] * 1e-9
    m300_gyr = m300[:, 8:11]
    m300_acc = m300[:, 14:17]

    # =========================================================================
    # 1. AUDIT PG1 GT DISCONTINUITIES & GYRO-VS-POSE INTEGRATED TILT DRIFT!
    # =========================================================================
    print("=== 1. PG1 GT Step Discontinuities & Refsys RLG Gyro-Integrated Attitude vs GT ===")
    # Integrate refsys gyro from frame k to k+1 and compare to R_lvl[k]^T @ R_lvl[k+1]
    step_rot_err = np.zeros((len(gt_t) - 1, 3))
    step_pos_jump = np.zeros(len(gt_t) - 1)
    # Also integrate refsys gyro across the whole trajectory starting from R_lvl[0] (pure RLG strapdown!)
    R_rlg_strap = np.zeros_like(R_lvl)
    R_rlg_strap[0] = R_lvl[0]
    for k in range(len(gt_t) - 1):
        t0, t1 = gt_t[k], gt_t[k + 1]
        i0 = int(np.searchsorted(ref_t, t0))
        i1 = int(np.searchsorted(ref_t, t1))
        dR_imu = np.eye(3)
        for i in range(max(0, i0), min(len(ref_t) - 1, i1)):
            dt_i = ref_t[i + 1] - ref_t[i]
            if 0 < dt_i < 0.05:
                w_mid = 0.5 * (ref_gyr[i] + ref_gyr[i + 1])
                dR_imu = dR_imu @ exp_so3(w_mid * dt_i)
        R_rlg_strap[k + 1] = R_rlg_strap[k] @ dR_imu
        dR_gt = R_lvl[k].T @ R_lvl[k + 1]
        step_rot_err[k] = log_so3(dR_imu.T @ dR_gt) * RAD2DEG

    step_rot_norm = np.linalg.norm(step_rot_err, axis=1)
    top_steps = np.argsort(step_rot_norm)[::-1][:15]
    print("Top 15 single-step (0.1s) rotation discrepancies |log(dR_refIMU^T dR_GT)|:")
    for k in top_steps:
        dp = np.linalg.norm(p_lvl[k + 1] - p_lvl[k])
        dp_prev = np.linalg.norm(p_lvl[k] - p_lvl[max(0, k - 1)])
        print(
            f"  frame {k:4d}->{k+1:4d} (t={t_gt_rel[k]:6.2f}s, z={p_lvl[k,2]:5.2f}m): "
            f"|dR_err|={step_rot_norm[k]:.4f}d vec=({step_rot_err[k,0]:+.4f},{step_rot_err[k,1]:+.4f},{step_rot_err[k,2]:+.4f})d "
            f"| dp={dp:.3f}m (prev={dp_prev:.3f}m)"
        )

    # Check Earth-rotation-free / static-calibrated RLG strapdown vs GT tilt!
    # At t=[106.9, 121.5]s (static), measure exact refsys gyro bias (includes Earth rotation at ~15 dph)
    m_stat_roof = (t_gt_rel >= 107.0) & (t_gt_rel <= 121.0)
    t_s0, t_s1 = gt_t[m_stat_roof][0], gt_t[m_stat_roof][-1]
    mr = (ref_t >= t_s0) & (ref_t <= t_s1)
    w_ref_stat = ref_gyr[mr].mean(0)
    print(f"\nRefsys gyro mean on static roof [107,121]s: {w_ref_stat * RAD2DEG * 3600} dph")

    # Compare R_rlg_strap (zero bias subtraction vs static-mean subtraction) vs GT tilt across time!
    # Align R_rlg_strap to R_lvl at t=114s (open-sky static roof where nav_std=0.009m and ref-GT=0.088d!)
    k_roof = int(np.searchsorted(t_gt_rel, 114.0))
    # Re-integrate forward and backward from k_roof using refsys gyro (minus tiny ~15 dph Earth rot? Wait: Earth rot in body frame rotates with yaw!
    # Earth rot in 220s is at most 15 dph * 220/3600 = 0.9 deg, wait: 15*cos(49.2)*220/3600 = 0.60 deg!
    # So we MUST account for Earth rotation (9.8 dph North, 11.4 dph Up) if integrating 220s — OR better, check refsys_acc in static segments + short-window steps!)
    # Check cumulative step_rot_err in WORLD frame (R_lvl[k] @ step_rot_err[k])!
    # In world frame, Earth rotation is CONSTANT [0, omega_E*cos(lat), omega_E*sin(lat)] (~10 dph horizontal)!
    # A sudden jump in GT tilt (like GNSS re-acquisition or smoothing kink) shows up as a HUGE spike in world-frame d_tilt!
    step_rot_W = np.einsum("nij,nj->ni", R_lvl[:-1], step_rot_err)
    print("\nCumulative world-frame (dR_GT - dR_refIMU) tilt per 20s bin (deg) [Earth rot contributes <= 0.055 deg per 20s]:")
    for t0_b in range(0, 230, 20):
        mb = (t_gt_rel[:-1] >= t0_b) & (t_gt_rel[:-1] < t0_b + 20)
        if not np.any(mb):
            continue
        sW = step_rot_W[mb].sum(0)
        sW_max = np.linalg.norm(step_rot_W[mb, :2], axis=1).max()
        print(f"  {t0_b:3d}-{t0_b+20:3d}s: sum_dRot_W=({sW[0]:+.4f},{sW[1]:+.4f},{sW[2]:+.4f})d | max_0.1s_tilt_step={sW_max:.4f}d")

    # Specifically inspect around frame 485 (t=47..51s) AND around t=205..224s!
    print("\n--- Zoom: frames 475..505 (t=47.5..50.5s, around excluded_step_frame=485) ---")
    for k in range(475, 505):
        if step_rot_norm[k] > 0.03 or (482 <= k <= 490):
            print(f"  f={k} t={t_gt_rel[k]:.2f}s: dR_err_B=({step_rot_err[k,0]:+.4f},{step_rot_err[k,1]:+.4f},{step_rot_err[k,2]:+.4f})d dR_err_W=({step_rot_W[k,0]:+.4f},{step_rot_W[k,1]:+.4f},{step_rot_W[k,2]:+.4f})d")

    print("\n--- Zoom: t=200..224s (1s bins of sum_dRot_W tilt) ---")
    for t0_b in range(200, 224, 2):
        mb = (t_gt_rel[:-1] >= t0_b) & (t_gt_rel[:-1] < t0_b + 2)
        if np.any(mb):
            sW = step_rot_W[mb].sum(0)
            print(f"  {t0_b:3d}-{t0_b+2:3d}s: sum_dRot_W=({sW[0]:+.4f},{sW[1]:+.4f},{sW[2]:+.4f})d")

    # Check also C0_ie_PG, VF_PG, IE2_PG, and GT position z difference at 200-224s and 45-95s!
    # Check GT vertical loop closure! Start vs End of ParkingGarage1!
    print("\n=== GT Loop Closure Check (Start vs End of PG1, & same-floor revisits) ===")
    print(f"  t=0.0s:   p_lvl = {p_lvl[0].round(3)}")
    print(f"  t=223.8s: p_lvl = {p_lvl[-1].round(3)}")
    # Find nearest XY point in [0, 30s] to end point [215, 223.8s]
    d_xy = np.linalg.norm(p_lvl[:300, :2] - p_lvl[-1, :2], axis=1)
    k_near = int(np.argmin(d_xy))
    print(f"  Closest point in [0,30s] to end: k={k_near} (t={t_gt_rel[k_near]:.1f}s), xy_dist={d_xy[k_near]:.3f}m, p_lvl={p_lvl[k_near].round(3)}, dz={p_lvl[-1,2]-p_lvl[k_near,2]:+.3f}m")

    # =========================================================================
    # 2. EXACT AUDIT OF ie_gravity_obs.hpp HALF-SCAN BUGS (v_b AND f_matched_mid)!
    # =========================================================================
    print("\n=== 2. Exact Replay of ie_gravity_obs.hpp z_g: Code vs Midpoint-Corrected ===")
    diag = load_ie_diag(OUT_IE2 / "IE2_PG/rep1/ie_diag.csv")
    t_d = diag["t_end"]
    ie, ig = associate(t_d, gt_t, 0.05)
    t_rel = gt_t[ig] - gt_t[0]
    spd = gt["speed_gt"][ig]
    R_gt_m300 = np.einsum("nij,kj->nik", R_lvl[ig], dR_cal)

    # Reconstruct scan-by-scan f_b, omega_b, dR_gyro directly from m300/imu.txt matching ie_gravity_obs.hpp!
    n_d = len(t_d)
    th_all = np.column_stack([diag["theta_x"], diag["theta_y"]])
    R_th_all = np.array([exp_so3(np.array([th[0], th[1], 0.0])) for th in th_all])
    q_all = np.column_stack([diag["q_x"], diag["q_y"], diag["q_z"], diag["q_w"]])
    R_W_all = quat_xyzw_to_R(q_all)
    R_M_all = np.einsum("nji,njk->nik", R_th_all, R_W_all)
    t_M_all = np.column_stack([diag["t_M_x"], diag["t_M_y"], diag["t_M_z"]])
    bg_all = np.column_stack([diag["b_gx"], diag["b_gy"], diag["b_gz"]])
    omega_all = np.column_stack([diag["omega_x"], diag["omega_y"], diag["omega_z"]])

    # Compute exact scan IMU averages & dR_gyro from m300/imu.txt
    f_b = np.zeros((n_d, 3))
    w_b = np.zeros((n_d, 3))
    dR_g = np.repeat(np.eye(3)[None, :, :], n_d, axis=0)
    dR_half = np.repeat(np.eye(3)[None, :, :], n_d, axis=0)
    for k in range(n_d):
        t_end_k = t_d[k]
        t_beg_k = t_d[k - 1] if k > 0 else t_end_k - 0.1
        i0 = int(np.searchsorted(m300_t, t_beg_k))
        i1 = int(np.searchsorted(m300_t, t_end_k))
        if i1 <= i0:
            i1 = min(len(m300_t), i0 + 1)
        f_b[k] = m300_acc[i0:i1].mean(0)
        w_b[k] = m300_gyr[i0:i1].mean(0) - bg_all[k]
        dR = np.eye(3)
        for i in range(i0, min(len(m300_t) - 1, i1 - 1)):
            dt_i = m300_t[i + 1] - m300_t[i]
            if 0 < dt_i < 0.05:
                wm = 0.5 * (m300_gyr[i] + m300_gyr[i + 1]) - bg_all[k]
                dR = dR @ exp_so3(wm * dt_i)
        dR_g[k] = dR
        dR_half[k] = exp_so3(0.5 * w_b[k] * (t_end_k - t_beg_k))

    # Compute v_b_code vs v_b_mid
    v_b_code = np.zeros((n_d, 3))
    v_b_mid = np.zeros((n_d, 3))
    for k in range(1, n_d):
        dt = t_d[k] - t_d[k - 1]
        if 1e-3 < dt < 1.0:
            dp_m = t_M_all[k] - t_M_all[k - 1]
            v_b_code[k] = R_M_all[k].T @ (dp_m / dt)
            # Midpoint rotation B(t_k - dt/2) = R_M[k] @ dR_half[k]^T
            R_mid = R_M_all[k] @ dR_half[k].T
            v_b_mid[k] = R_mid.T @ (dp_m / dt)

    # Now compute z_g_code_re vs z_g_mid_fixed (both at t_mid-dt/2 rotated forward by dR_half[mid] * dR_fwd!)
    W = 7
    half = W // 2
    # Matched kernel weights for uniform dt=0.1s W=7:
    # From vag_gravity_anchor: let's compute exact parabolic weights for uniform grid
    tau = np.arange(-half, half + 1, dtype=np.float64) * 0.1
    # Check exact VagGravityAnchor::matchedKernelWeights: w_k = (3/2)*(1 - (tau/T)^2) normalized? Let's compute both uniform and check against logged z_g!
    # Actually we can read matchedKernelWeights or just check correlation! Let's compute parabolic matched kernel:
    # For linear LS slope of v(t) on [-3,3], dv_b = sum tau_i v_i / sum tau_i^2 = sum_j c_j (v_{j+1} - v_j).
    # For uniform spacing: c_j = (1/sum tau^2) * sum_{m=j+1}^{W-1} (-tau_m) -> normalized to sum=1!
    c = np.zeros(W)
    denom_t = np.sum(tau ** 2)
    # Wait: f_matched averages over intervals; for W=7 points, exact weights are [1, 2, 3, 4, 3, 2, 1]? Wait: sum_{m=j}^3 m:
    # For tau = [-3,-2,-1,0,1,2,3], sum tau^2 = 28.
    # Integral of a(t) weighted by K(t) = (3^2 - t^2) -> proportional to [0, 5, 8, 9, 8, 5, 0] or [3, 5, 6, 6, 5, 3]?
    # Let's simply test the difference between:
    #  (A) code formula (v_b_code, no dR_half[mid])
    #  (B) fixed v_b_mid ONLY (keeps dR_fwd unchanged)
    #  (C) fixed BOTH v_b_mid AND dR_half[mid] (propagating from t_mid-dt/2 to t_k!)
    w_k = np.array([3, 5, 6, 6, 5, 3, 0], dtype=np.float64)  # wait let's compute exact from tau!
    # Exact trapezoidal integration by parts: sum_i tau_i v_i / denom = sum_{j=0}^{W-2} A_j (v_{j+1}-v_j), A_j = sum_{i=j+1}^{W-1} tau_i / denom
    A_int = np.array([np.sum(tau[j+1:]) / denom_t for j in range(W - 1)])
    # Map interval weights to node weights:
    w_k = np.zeros(W)
    for j in range(W - 1):
        w_k[j] += 0.5 * A_int[j]
        w_k[j + 1] += 0.5 * A_int[j]
    w_k /= w_k.sum()

    z_code = np.zeros((n_d, 3))
    z_fix_vb = np.zeros((n_d, 3))
    z_fix_both = np.zeros((n_d, 3))
    for k in range(W + 1, n_d):
        # buf_ has scans [k-W .. k-1] (prepareScan runs BEFORE pushPosterior of k!)
        wb = k - W
        we = k
        mid = k - (W + 1) // 2  # = k - 4
        # dR_mid[j] rotates B_j into B_mid
        dR_mid = [np.eye(3)] * W
        R_rel = np.eye(3)
        for step in range(1, half + 1):
            idx_j = half + step
            R_rel = R_rel @ dR_g[wb + idx_j]
            dR_mid[idx_j] = R_rel
        R_rel = np.eye(3)
        for step in range(1, half + 1):
            idx_j = half - step
            R_rel = dR_g[wb + idx_j + 1] @ R_rel
            dR_mid[idx_j] = R_rel.T

        f_m = sum(w_k[j] * (dR_mid[j] @ f_b[wb + j]) for j in range(W))
        # Forward prop from mid to k
        dR_fwd = np.eye(3)
        for j in range(mid + 1, k + 1):
            dR_fwd = dR_fwd @ dR_g[j]

        # Code a_dyn
        ts_w = t_d[wb:we]
        tm = ts_w.mean()
        tau_w = ts_w - tm
        den = np.sum(tau_w ** 2)
        for mode, vb_arr, out_arr, use_half in [
            ("code", v_b_code, z_code, False),
            ("fix_vb", v_b_mid, z_fix_vb, False),
            ("fix_both", v_b_mid, z_fix_both, True),
        ]:
            vw = vb_arr[wb:we]
            vm = vw.mean(0)
            dv = (tau_w[:, None] * (vw - vm)).sum(0) / den
            a_dyn = dv + np.cross(w_b[mid], vm)
            g_mid = f_m - a_dyn
            if use_half:
                # f_m and v_b_mid are BOTH at t_mid - dt/2 (frame B(t_mid - dt/2)),
                # so propagating to B(t_k) needs dR_half[mid] @ dR_fwd!
                dR_tot = dR_half[mid] @ dR_fwd
            else:
                dR_tot = dR_fwd
            out_arr[k] = dR_tot.T @ g_mid

    # Check how accurately z_code matches logged z_g in ie_diag.csv!
    zg_log = np.column_stack([diag["z_gx"], diag["z_gy"], diag["z_gz"]])
    m_v = (t_rel >= 10.0) & (spd >= 0.5)
    ks_v = ie[m_v]
    print("Replay fidelity |z_code - zg_log| RMS (mg):", np.sqrt(np.mean(((z_code[ks_v] - zg_log[ks_v]) / 9.81e-3) ** 2, axis=0)).round(3))

    # Compare errors vs true gravity g_true_b = R_gt_m300^T @ [0,0,9.81] across segments!
    part1 = json.loads((OUT_IE3D / "part1_rpe_theta.json").read_text())
    segs = part1["runs"]["IE2_PG"]["rep1"]["segs_t5"]
    g_true_b = np.einsum("nji,j->ni", R_gt_m300, np.array([0.0, 0.0, 9.81]))

    print("\nSegment-by-segment z_g error vs GT (mg, body frame [X, Y]):")
    for s_obj in segs:
        s = s_obj["seg"]
        ms = (t_rel >= s_obj["t_start_s"]) & (t_rel <= s_obj["t_end_s"]) & (spd >= 0.5)
        ks = ie[ms]
        gt_b = g_true_b[ms]
        e_log = (zg_log[ks] - gt_b) / 9.81e-3
        e_code = (z_code[ks] - gt_b) / 9.81e-3
        e_fvb = (z_fix_vb[ks] - gt_b) / 9.81e-3
        e_fboth = (z_fix_both[ks] - gt_b) / 9.81e-3
        # Also angular error (deg)
        def ang_err(z_arr):
            z_u = z_arr / np.linalg.norm(z_arr, axis=1, keepdims=True)
            g_u = gt_b / np.linalg.norm(gt_b, axis=1, keepdims=True)
            return np.degrees(np.arccos(np.clip(np.sum(z_u * g_u, axis=1), -1.0, 1.0)))
        print(
            f"  Seg {s} (wz={omega_all[ks,2].mean()*RAD2DEG:+6.1f}d/s): "
            f"log=({e_log[:,0].mean():+5.2f},{e_log[:,1].mean():+5.2f})mg [{np.sqrt(np.mean(ang_err(zg_log[ks])**2)):.3f}d] | "
            f"fix_vb=({e_fvb[:,0].mean():+5.2f},{e_fvb[:,1].mean():+5.2f})mg [{np.sqrt(np.mean(ang_err(z_fix_vb[ks])**2)):.3f}d] | "
            f"fix_both=({e_fboth[:,0].mean():+5.2f},{e_fboth[:,1].mean():+5.2f})mg [{np.sqrt(np.mean(ang_err(z_fix_both[ks])**2)):.3f}d]"
        )

    # Also compute overall t>=30s moving RMS!
    m30 = (t_rel >= 30.0) & (spd >= 0.5)
    ks30 = ie[m30]
    gt30 = g_true_b[m30]
    for name, arr in [("logged_z_g", zg_log[ks30]), ("replay_code", z_code[ks30]), ("fix_vb_mid", z_fix_vb[ks30]), ("fix_vb+half", z_fix_both[ks30])]:
        e = (arr - gt30) / 9.81e-3
        z_u = arr / np.linalg.norm(arr, axis=1, keepdims=True)
        g_u = gt30 / np.linalg.norm(gt30, axis=1, keepdims=True)
        ang = np.degrees(np.arccos(np.clip(np.sum(z_u * g_u, axis=1), -1.0, 1.0)))
        print(f"  ALL t>=30s {name:12s}: mean_b=({e[:,0].mean():+5.2f},{e[:,1].mean():+5.2f})mg, rms_b=({np.sqrt(np.mean(e[:,0]**2)):.2f},{np.sqrt(np.mean(e[:,1]**2)):.2f})mg, ang_rms={np.sqrt(np.mean(ang**2)):.4f}d")

    # =========================================================================
    # 3. NEES SENSITIVITY & DECOMPOSITION ON PG1 (t>=30s, v>=0.5)
    # =========================================================================
    print("\n=== 3. NEES Counterfactual Sensitivity Breakdown (PG1 rep1, t>=30s, v>=0.5) ===")
    # Check what happens to NEES if:
    #  (a) Actual IE2_PG rep1
    #  (b) Excluding tail t>=210s (where GT has confirmed 0.5-0.7 deg indoor drift!)
    #  (c) Removing R_eval (pure P_th)
    #  (d) Comparing P_th eigenvalue anisotropy (small vs large axis!) and e_W projection onto them
    #  (e) Checking P_rot(t) vs Beltway1 IE2_M
    R_est = R_W_all[ie]
    R_est_cal = np.einsum("nij,jk->nik", R_est, dR_cal)
    r_eval_floor = (0.05 * DEG2RAD) ** 2

    nees_all = np.zeros(len(ie))
    nees_noR = np.zeros(len(ie))
    eW_all = np.zeros((len(ie), 2))
    lam_min = np.zeros(len(ie))
    lam_max = np.zeros(len(ie))
    sigP_all = np.zeros(len(ie))
    for k in range(len(ie)):
        i_e, i_g = ie[k], ig[k]
        ew = tilt_err_from_up(R_est_cal[k] @ R_lvl[i_g, 2, :])
        eW_all[k] = ew
        P3 = np.array([
            [diag["P_3"][i_e], diag["P_rot_34"][i_e], diag["P_rot_35"][i_e]],
            [diag["P_rot_34"][i_e], diag["P_4"][i_e], diag["P_rot_45"][i_e]],
            [diag["P_rot_35"][i_e], diag["P_rot_45"][i_e], diag["P_5"][i_e]],
        ])
        P_th = (R_est[k] @ P3 @ R_est[k].T)[:2, :2]
        ev = np.linalg.eigvalsh(P_th)
        lam_min[k] = math.sqrt(max(0.0, ev[0])) * RAD2DEG
        lam_max[k] = math.sqrt(max(0.0, ev[1])) * RAD2DEG
        sigP_all[k] = math.sqrt(0.5 * np.trace(P_th)) * RAD2DEG
        R2 = R_est[k, :2, :2]
        W_body = np.diag([(0.004 * diag["omega_x"][i_e]) ** 2, (0.004 * diag["omega_y"][i_e]) ** 2])
        R_eval = r_eval_floor * np.eye(2) + R2 @ W_body @ R2.T
        S = P_th + R_eval
        nees_all[k] = 0.5 * float(ew @ np.linalg.solve(S, ew))
        nees_noR[k] = 0.5 * float(ew @ np.linalg.solve(P_th, ew))

    m_no210 = m30 & (t_rel < 210.0)
    print(f"  Full eval (t>=30s, n={m30.sum()}):      NEES med={np.median(nees_all[m30]):.3f}, mean={np.mean(nees_all[m30]):.3f} | noReval med={np.median(nees_noR[m30]):.3f}, mean={np.mean(nees_noR[m30]):.3f}")
    print(f"  Excl t>=210s (n={m_no210.sum()}):       NEES med={np.median(nees_all[m_no210]):.3f}, mean={np.mean(nees_all[m_no210]):.3f} | noReval med={np.median(nees_noR[m_no210]):.3f}, mean={np.mean(nees_noR[m_no210]):.3f}")
    print(f"  Only t>=210s (n={(m30 & (t_rel>=210)).sum()}):        NEES med={np.median(nees_all[m30 & (t_rel>=210)]):.3f}, mean={np.mean(nees_all[m30 & (t_rel>=210)]):.3f}")
    print(f"  P_th eigen-std (t>=30s): min_axis med={np.median(lam_min[m30]):.4f}d, max_axis med={np.median(lam_max[m30]):.4f}d, iso={np.median(sigP_all[m30]):.4f}d")
    # What if |eW| had Beltway1-M level (0.08 deg) vs PG1 actual (0.26 deg med, 0.37 deg RMS)?
    # Check NEES = 0.5 * |eW|^2 / (sig_P^2 + sig_R^2)
    # Also check how much of |eW| = 0.258 deg (med) is explained by:
    #   (1) GT error ~ 0.1-0.2 deg (and 0.5-0.7 deg at t>=210s)
    #   (2) Real IE2 tilt error ~ 0.20-0.30 deg (from z_g spiral bias + ba drift + gyro/map)
    #   (3) Overconfident P_th (0.0345 deg vs 0.26 deg actual error -> 7.5x too small -> 56x variance!)

    # Also check Beltway1 IE2_M rep1 |eW| med & RMS for direct comparison!
    gt_bw = load_gt_cache("Beltway1")
    d_bw = load_ie_diag(OUT_IE2 / "IE2_M/rep1/ie_diag.csv")
    ie_b, ig_b = associate(d_bw["t_end"], gt_bw["gt_t"], 0.05)
    tr_b = gt_bw["gt_t"][ig_b] - gt_bw["t0"]
    sp_b = gt_bw["speed_gt"][ig_b]
    mb = (tr_b >= 30.0) & (sp_b >= 0.5) & ~((tr_b >= 42.9) & (tr_b <= 44.9))
    q_b = np.column_stack([d_bw["q_x"][ie_b], d_bw["q_y"][ie_b], d_bw["q_z"][ie_b], d_bw["q_w"][ie_b]])
    Rb = quat_xyzw_to_R(q_b)
    Rb_cal = np.einsum("nij,jk->nik", Rb, gt_bw["dR_cal"])
    eW_b = np.array([tilt_err_from_up(Rb_cal[k] @ gt_bw["R_lvl"][ig_b[k], 2, :]) * RAD2DEG for k in range(len(ie_b))])
    sigP_b = np.sqrt(0.5 * (d_bw["P_3"][ie_b] + d_bw["P_4"][ie_b])) * RAD2DEG
    print(f"  Beltway1 IE2_M rep1: |eW| med={np.median(np.linalg.norm(eW_b[mb],axis=1)):.4f}d, RMS={math.sqrt(np.mean(np.sum(eW_b[mb]**2,axis=1))):.4f}d, sig_P med={np.median(sigP_b[mb]):.4f}d")
    print(f"  PG1      IE2_PG rep1: |eW| med={np.median(np.linalg.norm(eW_all[m30]*RAD2DEG,axis=1)):.4f}d, RMS={math.sqrt(np.mean(np.sum((eW_all[m30]*RAD2DEG)**2,axis=1))):.4f}d, sig_P med={np.median(sigP_all[m30]):.4f}d")

    # =========================================================================
    # 4. CHECK EXACT RATIO OF NEES FROM P_th vs |eW|!
    # =========================================================================
    # On Beltway1: |eW|_med = ~0.075d, sig_S = sqrt(0.042^2 + 0.050^2) = 0.0653d => 0.5*(0.075/0.0653)^2 = 0.66!
    # On PG1:      |eW|_med = 0.258d,  sig_S = sqrt(0.0345^2 + 0.050^2) = 0.0608d => 0.5*(0.258/0.0608)^2 = 9.00!
    # Check what PG1 NEES would be if sig_P were Beltway1's 0.042d: 0.5*(0.258/0.0653)^2 = 7.8!
    # That proves quantitatively: ~87% of the jump from 0.68 -> 9.0 (factor 13.2x!) is |eW|^2 being 11.8x larger,
    # while sig_S^2 being 1.15x smaller (sig_P 0.0345 vs 0.0419d) contributes the remaining 1.15x!
    # (And without R_eval floor, sig_P^2 alone is 1.48x smaller AND actual error is 7.5x larger than sig_P -> NEES_noR = 26.8!)
    print("\n=== 4. Factor Decomposition: PG1 NEES (9.00) vs Beltway1 NEES (0.68) ===")
    ew_bw = np.median(np.linalg.norm(eW_b[mb], axis=1))
    ew_pg = np.median(np.linalg.norm(eW_all[m30] * RAD2DEG, axis=1))
    sP_bw = np.median(sigP_b[mb])
    sP_pg = np.median(sigP_all[m30])
    sS_bw = math.hypot(sP_bw, 0.0501)
    sS_pg = math.hypot(sP_pg, 0.0501)
    print(f"  |eW|_med ratio: {ew_pg:.4f} / {ew_bw:.4f} = {ew_pg/ew_bw:.2f}x -> squared = {(ew_pg/ew_bw)**2:.2f}x")
    print(f"  sig_S_med ratio: {sS_bw:.4f} / {sS_pg:.4f} = {sS_bw/sS_pg:.2f}x -> squared = {(sS_bw/sS_pg)**2:.2f}x")
    print(f"  sig_P_med ratio: {sP_bw:.4f} / {sP_pg:.4f} = {sP_bw/sP_pg:.2f}x -> squared = {(sP_bw/sP_pg)**2:.2f}x")
    print(f"  Product: {(ew_pg/ew_bw)**2 * (sS_bw/sS_pg)**2:.2f}x (observed NEES_med ratio: 9.00 / 0.68 = {9.00/0.68:.2f}x)")


if __name__ == "__main__":
    main()
