#!/usr/bin/env python3
"""IE3-D Part 1: PG1 RPE decomposition, Theta trajectory, p_W/R_W consistency, and tilt timeline.
Host: 9950x (container lio-lab, /project). Read-only on ie2 data.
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

from eval_odyssey import align_vec_to_z, align_yaw_xyz, associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R, rot_to_rpy_deg
from metrics_step1 import dist_cum, load_eg, rpe_100m
from judge_ie2 import load_gt_cache, extract_grav_traj, tilt_err_from_up

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2"
OUT_IE3D = REPO / "outputs/ie3d"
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


def load_ie_diag(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    d = {}
    for k in rows[0].keys():
        d[k] = np.array([float(r[k]) for r in rows], dtype=np.float64)
    return d


def decompose_R_err_tilt_yaw(dR):
    """Decompose dR = R_z(dyaw) @ R_tilt (so R_tilt aligns z_W to dR^T z_W, wait: dR = R_est @ R_gt^T).
    Wait: dR @ e_z = R_est @ R_gt^T @ e_z.
    Actually let u = dR @ e_z. If dR = R_tilt @ R_z(dyaw):
      dR @ e_z = R_tilt @ e_z = u.
    So R_tilt = exp(axis_angle(e_z -> u)), and R_z(dyaw) = R_tilt^T @ dR is pure Z rotation!
    Check: R_tilt @ R_z(dyaw) == dR identically!
    """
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
    dyaw_rad = math.atan2(R_z[1, 0], R_z[0, 0])
    return R_tilt, R_z, tilt_deg, math.degrees(dyaw_rad)


def analyze_run(group, rep, gt):
    rd = OUT_IE2 / group / rep
    tum = rd / "trajectory.tum"
    E, G, t_assoc, R_g0_lvl = load_eg("ParkingGarage1", tum, data_dir=DATASET_ROOT, gt_cal="odyssey")

    # Raw trajectory poses aligned with GT
    odom = np.loadtxt(tum)
    t_e = odom[:, 0]
    p_e = odom[:, 1:4]
    R_e = quat_xyzw_to_R(odom[:, 4:8])
    dR_cal = gt["dR_cal"]
    R_e_cal = np.einsum("nij,jk->nik", R_e, dR_cal)

    ie, ig = associate(t_e, gt["gt_t"], 0.05)
    t_a = t_e[ie]
    t_cut = gt["lidar_t0"] + 5.0

    # Leveling est frame (same as judge_ie2.py)
    t_st, g_st = extract_grav_traj(rd)
    if t_st is not None and len(g_st) > 0:
        idx_cut = int(np.clip(np.searchsorted(t_st, t_cut), 0, len(g_st) - 1))
        g_cut = g_st[idx_cut]
        up_cut = (-g_cut if g_cut[2] < 0 else g_cut)
        up_cut = up_cut / np.linalg.norm(up_cut)
        R_level_est = align_vec_to_z(up_cut)
    else:
        R_level_est = np.eye(3)

    # Full & t>=5s slice in judge_ie2 exact convention
    m_eg = t_assoc >= t_cut
    E_s = np.linalg.inv(E[m_eg][0]) @ E[m_eg]
    G_s = np.linalg.inv(G[m_eg][0]) @ G[m_eg]
    t_s = t_assoc[m_eg]
    val_t5, segs_t5 = rpe_100m(E_s, G_s, delta=100.0)
    val_full, segs_full = rpe_100m(E, G, delta=100.0)

    # Match t_s to gt_t and odom for world-frame decomposition
    # Note: load_eg associates to lt (which == gt_t) with < 0.02s
    gt_t = gt["gt_t"]
    ig_s = np.clip(np.searchsorted(gt_t, t_s), 0, len(gt_t) - 1)
    ie_s = np.clip(np.searchsorted(t_e, t_s), 1, len(t_e) - 1)
    ie_s = np.where(np.abs(t_e[ie_s - 1] - t_s) < np.abs(t_e[ie_s] - t_s), ie_s - 1, ie_s)

    p_e_lvl = (R_level_est @ p_e[ie_s].T).T
    R_e_lvl = np.einsum("ij,njk->nik", R_level_est, R_e_cal[ie_s])
    p_g_lvl = gt["p_lvl"][ig_s]
    R_g_lvl = gt["R_lvl"][ig_s]

    # Global 4-DoF yaw alignment on t>=5s
    R_yaw, t_yaw, yaw_deg = align_yaw_xyz(p_e_lvl, p_g_lvl)
    p_e_w = (R_yaw @ p_e_lvl.T).T + t_yaw
    R_e_w = np.einsum("ij,njk->nik", R_yaw, R_e_lvl)

    # Verify exact identity of dE translation in world-aligned frame vs E_s
    seg_details = []
    for seg_idx, (i, j, di, dj, rpe_e) in enumerate(segs_t5):
        dp_e_w = p_e_w[j] - p_e_w[i]
        dp_g_w = p_g_lvl[j] - p_g_lvl[i]

        # Body-frame relative translation
        t_dE = R_e_w[i].T @ dp_e_w
        t_dG = R_g_lvl[i].T @ dp_g_w
        e_vec = t_dE - t_dG
        e_norm_check = float(np.linalg.norm(e_vec))

        # Exact decomposition:
        # e_vec = [R_e_w[i]^T - R_g_lvl[i]^T] dp_g_w + R_e_w[i]^T (dp_e_w - dp_g_w)
        # Note R_e_w[i] = dR_i @ R_g_lvl[i], where dR_i = R_e_w[i] @ R_g_lvl[i]^T
        dR_i = R_e_w[i] @ R_g_lvl[i].T
        R_tilt_i, R_z_i, tilt_i_deg, dyaw_i_deg = decompose_R_err_tilt_yaw(dR_i)

        # In world frame (multiplying e_vec by R_g_lvl[i]):
        # R_g_lvl[i] @ e_vec = (dR_i^T - I) dp_g_w + dR_i^T (dp_e_w - dp_g_w)
        e_rot_w = (dR_i.T - np.eye(3)) @ dp_g_w
        e_pos_w = dR_i.T @ (dp_e_w - dp_g_w)
        # Further split e_rot_w: dR_i^T - I = R_z^T R_tilt^T - I = R_z^T (R_tilt^T - I) + (R_z^T - I)
        e_rot_tilt_w = (R_tilt_i.T - np.eye(3)) @ dp_g_w
        e_rot_yaw_w = (R_z_i.T - np.eye(3)) @ dp_g_w

        # Also check world-frame dp error directly (dp_e_w - dp_g_w)
        dp_err_w = dp_e_w - dp_g_w

        # Road geometry stats on [i, j]
        t_rel_i = float(t_s[i] - gt["lidar_t0"])
        t_rel_j = float(t_s[j] - gt["lidar_t0"])
        z_i = float(p_g_lvl[i, 2])
        z_j = float(p_g_lvl[j, 2])
        dz_net = z_j - z_i
        z_span = float(p_g_lvl[i:j+1, 2].max() - p_g_lvl[i:j+1, 2].min())
        chord_3d = float(np.linalg.norm(dp_g_w))
        chord_xy = float(np.hypot(dp_g_w[0], dp_g_w[1]))

        # Cumulative yaw change (total turning)
        yaws = np.array([math.atan2(R_g_lvl[k, 1, 0], R_g_lvl[k, 0, 0]) for k in range(i, j + 1)])
        dyaws = np.unwrap(yaws)
        yaw_net_deg = float(math.degrees(dyaws[-1] - dyaws[0]))
        yaw_abs_sum_deg = float(math.degrees(np.sum(np.abs(np.diff(dyaws)))))
        # Mean grade |dz/ds|
        ds_step = np.linalg.norm(np.diff(p_g_lvl[i:j+1], axis=0), axis=1)
        dz_step = np.diff(p_g_lvl[i:j+1, 2])
        valid = ds_step > 0.02
        max_grade_pct = float(np.percentile(np.abs(dz_step[valid] / ds_step[valid]) * 100.0, 90)) if np.any(valid) else 0.0
        mean_abs_dz_ds_pct = float(np.sum(np.abs(dz_step)) / max(1e-6, np.sum(ds_step)) * 100.0)

        # True tilt error at start i (using exact world-up angle)
        gb_est_i = R_e_w[i, 2, :]
        gb_gt_i = R_g_lvl[i, 2, :]
        tilt_i_exact = math.degrees(math.acos(float(np.clip(np.dot(gb_est_i, gb_gt_i), -1.0, 1.0))))

        seg_details.append({
            "seg": seg_idx,
            "i": int(i), "j": int(j),
            "t_start_s": round(t_rel_i, 2), "t_end_s": round(t_rel_j, 2),
            "d_start_m": round(di, 1), "d_end_m": round(dj, 1),
            "z_start_m": round(z_i, 2), "z_end_m": round(z_j, 2), "dz_net_m": round(dz_net, 2), "z_span_m": round(z_span, 2),
            "chord_3d_m": round(chord_3d, 2), "chord_xy_m": round(chord_xy, 2),
            "yaw_net_deg": round(yaw_net_deg, 1), "yaw_abs_sum_deg": round(yaw_abs_sum_deg, 1),
            "grade_p90_pct": round(max_grade_pct, 1), "mean_abs_grade_pct": round(mean_abs_dz_ds_pct, 1),
            "rpe_m": round(rpe_e, 4),
            "rpe_check_m": round(e_norm_check, 4),
            "e_rot_m": round(float(np.linalg.norm(e_rot_w)), 4),
            "e_rot_tilt_m": round(float(np.linalg.norm(e_rot_tilt_w)), 4),
            "e_rot_yaw_m": round(float(np.linalg.norm(e_rot_yaw_w)), 4),
            "e_pos_m": round(float(np.linalg.norm(e_pos_w)), 4),
            "dp_err_xy_m": round(float(np.hypot(dp_err_w[0], dp_err_w[1])), 4),
            "dp_err_z_m": round(float(dp_err_w[2]), 4),
            "e_rot_vec_w": [round(float(x), 4) for x in e_rot_w],
            "e_pos_vec_w": [round(float(x), 4) for x in e_pos_w],
            "e_tot_vec_w": [round(float(x), 4) for x in (e_rot_w + e_pos_w)],
            "cos_rot_pos": round(float(np.dot(e_rot_w, e_pos_w) / max(1e-12, np.linalg.norm(e_rot_w) * np.linalg.norm(e_pos_w))), 3),
            "tilt_start_deg": round(tilt_i_exact, 4),
            "dyaw_start_deg": round(dyaw_i_deg, 4),
        })

    return {
        "group": group, "rep": rep,
        "rpe_full_m": round(val_full, 4),
        "rpe_t5_m": round(val_t5, 4),
        "t_s0_rel": round(float(t_s[0] - gt["lidar_t0"]), 4),
        "yaw_align_deg": round(yaw_deg, 4),
        "segs_t5": seg_details,
        "segs_full": [(round(float(t_assoc[i] - gt["lidar_t0"]), 2), round(float(t_assoc[j] - gt["lidar_t0"]), 2), round(e, 4)) for (i, j, di, dj, e) in segs_full],
    }


def analyze_ie2_theta_and_frames(rep, gt):
    rd = OUT_IE2 / "IE2_PG" / rep
    diag = load_ie_diag(rd / "ie_diag.csv")
    t_d = diag["t_end"]
    t0_lid = gt["lidar_t0"]
    t_rel = t_d - t0_lid

    # Compare trajectory.tum vs ie_diag.csv (p_W, q)
    odom = np.loadtxt(rd / "trajectory.tum")
    t_e = odom[:, 0]
    p_e = odom[:, 1:4]
    q_e = odom[:, 4:8]
    # Associate odom with diag
    idx_o, idx_d = associate(t_e, t_d, 0.01)
    p_W_d = np.column_stack([diag["p_W_x"], diag["p_W_y"], diag["p_W_z"]])
    t_M_d = np.column_stack([diag["t_M_x"], diag["t_M_y"], diag["t_M_z"]])
    q_d = np.column_stack([diag["q_x"], diag["q_y"], diag["q_z"], diag["q_w"]])
    R_W_d = quat_xyzw_to_R(q_d)
    th_d = np.column_stack([diag["theta_x"], diag["theta_y"]])

    max_p_diff = float(np.max(np.linalg.norm(p_e[idx_o] - p_W_d[idx_d], axis=1)))
    max_q_diff = float(np.max(np.linalg.norm(np.abs(q_e[idx_o]) - np.abs(q_d[idx_d]), axis=1)))

    # Compute map-frame pose (R_M, t_M) where R_M = R(theta)^T @ R_W
    R_th_all = np.array([R_theta(th) for th in th_d])
    R_M_d = np.einsum("nji,njk->nik", R_th_all, R_W_d)

    # Also compute p_W_const = R(theta_k0) @ t_M (fixed theta at t>=5s) vs actual incremental p_W
    # Construct SE(3) trajectories for:
    #  A) actual output (R_W, p_W)
    #  B) map frame (R_M, t_M)
    #  C) mixed: (R_W, R(theta_k) @ t_M) -> note non-incremental direct rotation
    #  D) fixed-frame rotated map: (R(theta_5s) @ R_M, R(theta_5s) @ t_M) -> identical RPE to B
    #  E) what if p_W used R_W(k) but with p_M? No, test (R_W, p_W) vs (R_M, t_M) on t>=5s!
    dR_cal = gt["dR_cal"]
    gt_t = gt["gt_t"]
    # Use load_eg matching logic on t_d
    lt = gt_t
    idx = np.clip(np.searchsorted(lt, t_d), 1, len(lt) - 1)
    idx = np.where(np.abs(lt[idx - 1] - t_d) < np.abs(lt[idx] - t_d), idx - 1, idx)
    ok = np.abs(lt[idx] - t_d) < 0.02
    t_ok = lt[idx[ok]]
    d_idx = np.where(ok)[0]
    g_idx = idx[ok]

    def make_SE3(Rs, ps):
        M = np.repeat(np.eye(4)[None, :, :], len(Rs), axis=0)
        M[:, :3, :3] = np.einsum("nij,jk->nik", Rs, dR_cal)
        M[:, :3, 3] = ps
        return M

    G_all = np.repeat(np.eye(4)[None, :, :], len(g_idx), axis=0)
    G_all[:, :3, :3] = gt["R_lvl"][g_idx]
    G_all[:, :3, 3] = gt["p_lvl"][g_idx]

    E_W = make_SE3(R_W_d[d_idx], p_W_d[d_idx])
    E_M = make_SE3(R_M_d[d_idx], t_M_d[d_idx])

    # Also test: what if p_W is replaced by incremental integration using TRUE/FIXED theta at 5.2s, or direct R_th_k @ t_M?
    # And what if R_W is replaced by R(theta_k) @ R_M (already identical to R_W!), vs R_M with p_W (mismatched)?
    t_cut = t0_lid + 5.0
    m = t_ok >= t_cut
    def slice_rpe(E_arr):
        Es = np.linalg.inv(E_arr[m][0]) @ E_arr[m]
        Gs = np.linalg.inv(G_all[m][0]) @ G_all[m]
        val, segs = rpe_100m(Es, Gs, delta=100.0)
        return val, segs

    rpe_W, segs_W = slice_rpe(E_W)
    rpe_M, segs_M = slice_rpe(E_M)

    # Also compute p_W_recheck: re-integrate p_W from t_M with R(theta_k) to verify exact formula
    p_W_re = np.zeros_like(t_M_d)
    p_W_re[0] = t_M_d[0]
    for k in range(1, len(t_M_d)):
        p_W_re[k] = p_W_re[k - 1] + R_th_all[k] @ (t_M_d[k] - t_M_d[k - 1])
    max_pw_re_diff = float(np.max(np.linalg.norm(p_W_re - p_W_d, axis=1)))

    # Difference between (R_W, p_W) and (R_M, t_M) per segment!
    # Algebraically:
    # t_dE_W = R_W(i)^T (p_W(j) - p_W(i)) = R_M(i)^T sum_{k=i+1}^j R(theta_i)^T R(theta_k) dt_M,k
    # t_dE_M = R_M(i)^T (t_M(j) - t_M(i)) = R_M(i)^T sum_{k=i+1}^j dt_M,k
    # Difference = R_M(i)^T sum_{k=i+1}^j (R(theta_i)^T R(theta_k) - I) dt_M,k
    d_idx_s = d_idx[m]
    t_ok_s = t_ok[m]
    theta_seg_report = []
    for seg_idx, ((i, j, di, dj, eW), (_, _, _, _, eM)) in enumerate(zip(segs_W, segs_M)):
        ki = d_idx_s[i]
        kj = d_idx_s[j]
        th_i = th_d[ki] * RAD2DEG
        th_j = th_d[kj] * RAD2DEG
        th_seg = th_d[ki:kj+1] * RAD2DEG
        dth_seg = th_seg - th_i[None, :]
        dth_norm = np.linalg.norm(dth_seg, axis=1)
        # Compute exact incremental bending vector: sum_{k=ki+1}^{kj} (R(th_ki)^T R(th_k) - I) dt_M,k
        bend_M = np.zeros(3)
        R_ti_T = R_th_all[ki].T
        for k in range(ki + 1, kj + 1):
            dt_M = t_M_d[k] - t_M_d[k - 1]
            bend_M += (R_ti_T @ R_th_all[k] - np.eye(3)) @ dt_M
        # Also check total step-to-step theta jump max
        step_dth = np.linalg.norm(np.diff(th_seg, axis=0), axis=1)
        theta_seg_report.append({
            "seg": seg_idx,
            "t_start_s": round(float(t_ok_s[i] - t0_lid), 2),
            "t_end_s": round(float(t_ok_s[j] - t0_lid), 2),
            "rpe_W_m": round(eW, 4),
            "rpe_M_m": round(eM, 4),
            "diff_W_minus_M_m": round(eW - eM, 4),
            "bend_norm_m": round(float(np.linalg.norm(bend_M)), 4),
            "bend_vec_M": [round(float(x), 4) for x in bend_M],
            "theta_start_deg": [round(float(th_i[0]), 3), round(float(th_i[1]), 3)],
            "theta_end_deg": [round(float(th_j[0]), 3), round(float(th_j[1]), 3)],
            "dtheta_end_deg": [round(float(th_j[0] - th_i[0]), 3), round(float(th_j[1] - th_i[1]), 3)],
            "dtheta_max_deg": round(float(dth_norm.max()), 3),
            "step_dtheta_max_deg": round(float(step_dth.max()) if len(step_dth) > 0 else 0.0, 4),
        })

    # Tilt timeline against GT (both absolute tilt in W and drift relative to t=0!)
    R_W_cal = np.einsum("nij,jk->nik", R_W_d[d_idx], dR_cal)
    R_g_lvl_ok = gt["R_lvl"][g_idx]
    t_rel_ok = t_ok - t0_lid

    # Absolute tilt error: angle between R_W_cal[k, 2, :] and R_g_lvl_ok[k, 2, :]
    gb_est = R_W_cal[:, 2, :]
    gb_gt = R_g_lvl_ok[:, 2, :]
    tilt_abs_deg = np.degrees(np.arccos(np.clip(np.sum(gb_est * gb_gt, axis=1), -1.0, 1.0)))

    # Signed world-frame tilt error e_W (same formula as judge_ie2.py NEES)
    eW_deg = np.zeros((len(d_idx), 2))
    for k in range(len(d_idx)):
        u_true_W = R_W_cal[k] @ R_g_lvl_ok[k, 2, :]
        eW_deg[k] = tilt_err_from_up(u_true_W) * RAD2DEG

    # Drift relative to t=0 (same formula as eval_odyssey.py)
    R_t0 = R_g_lvl_ok[0] @ R_W_cal[0].T
    R_W_aligned = np.einsum("ij,njk->nik", R_t0, R_W_cal)
    tilt_drift_deg = np.degrees(np.arccos(np.clip(np.sum(R_W_aligned[:, 2, :] * gb_gt, axis=1), -1.0, 1.0)))

    # Map-frame tilt error (R_M relative to R_M[t=5.2s] or relative to GT)
    R_M_cal = np.einsum("nij,jk->nik", R_M_d[d_idx], dR_cal)
    # Level R_M using R_M[k5] aligned to GT[k5] to see pure map tilt drift after t=5.2s!
    k5 = int(np.searchsorted(t_rel_ok, 5.2))
    R_M_to_GT = R_g_lvl_ok[k5] @ R_M_cal[k5].T
    R_M_aligned = np.einsum("ij,njk->nik", R_M_to_GT, R_M_cal)
    map_tilt_drift_after5_deg = np.degrees(np.arccos(np.clip(np.sum(R_M_aligned[:, 2, :] * gb_gt, axis=1), -1.0, 1.0)))
    # Also signed map tilt change after t=5.2s in W frame:
    # R_M_aligned @ R_g_lvl_ok^T -> world tilt of map
    map_eW_after5 = np.zeros((len(d_idx), 2))
    for k in range(len(d_idx)):
        u_m = R_M_aligned[k] @ R_g_lvl_ok[k, 2, :]
        map_eW_after5[k] = tilt_err_from_up(u_m) * RAD2DEG

    # Key events around t=0..10s
    early_rows = []
    for k in range(len(d_idx)):
        if t_rel_ok[k] <= 6.5:
            di_k = d_idx[k]
            early_rows.append({
                "t_rel": round(float(t_rel_ok[k]), 3),
                "elapsed_diag": round(float(diag["elapsed_s"][di_k]), 3),
                "ready": int(diag["ready"][di_k]),
                "ba_froz": int(diag["ba_frozen"][di_k]),
                "th_x_deg": round(float(th_d[di_k, 0] * RAD2DEG), 3),
                "th_y_deg": round(float(th_d[di_k, 1] * RAD2DEG), 3),
                "tilt_abs_deg": round(float(tilt_abs_deg[k]), 3),
                "tilt_drift_deg": round(float(tilt_drift_deg[k]), 3),
                "eW_x_deg": round(float(eW_deg[k, 0]), 3),
                "eW_y_deg": round(float(eW_deg[k, 1]), 3),
                "sig_rot_x_deg": round(math.sqrt(diag["P_3"][di_k]) * RAD2DEG, 4),
                "sig_rot_y_deg": round(math.sqrt(diag["P_4"][di_k]) * RAD2DEG, 4),
            })

    # Find max of tilt_abs and tilt_drift
    idx_max_drift = int(np.argmax(tilt_drift_deg))
    idx_max_abs_all = int(np.argmax(tilt_abs_deg))
    m_post5 = t_rel_ok >= 5.0
    m_post52 = t_rel_ok >= 5.2
    m_post10 = t_rel_ok >= 10.0
    idx_max_abs_p5 = int(np.where(m_post5)[0][np.argmax(tilt_abs_deg[m_post5])])
    idx_max_abs_p52 = int(np.where(m_post52)[0][np.argmax(tilt_abs_deg[m_post52])])

    # Theta trajectory summary in 10s bins
    bins_summary = []
    for t0_b in range(0, 230, 10):
        mb = (t_rel_ok >= t0_b) & (t_rel_ok < t0_b + 10)
        if not np.any(mb):
            continue
        di_b = d_idx[mb]
        z_b = gt["p_lvl"][g_idx[mb], 2]
        spd_b = gt["speed_gt"][g_idx[mb]]
        bins_summary.append({
            "t_bin": f"{t0_b}-{t0_b+10}s",
            "z_start": round(float(z_b[0]), 2),
            "z_end": round(float(z_b[-1]), 2),
            "dz": round(float(z_b[-1] - z_b[0]), 2),
            "spd_mean": round(float(spd_b.mean()), 2),
            "th_x_mean": round(float(th_d[di_b, 0].mean() * RAD2DEG), 3),
            "th_y_mean": round(float(th_d[di_b, 1].mean() * RAD2DEG), 3),
            "th_step_max": round(float(np.linalg.norm(np.diff(th_d[di_b] * RAD2DEG, axis=0), axis=1).max()) if len(di_b) > 1 else 0.0, 4),
            "tilt_abs_mean": round(float(tilt_abs_deg[mb].mean()), 3),
            "tilt_abs_max": round(float(tilt_abs_deg[mb].max()), 3),
            "eW_x_mean": round(float(eW_deg[mb, 0].mean()), 3),
            "eW_y_mean": round(float(eW_deg[mb, 1].mean()), 3),
            "map_tilt_after5_mean": round(float(map_tilt_drift_after5_deg[mb].mean()), 3),
            "map_eW_x": round(float(map_eW_after5[mb, 0].mean()), 3),
            "map_eW_y": round(float(map_eW_after5[mb, 1].mean()), 3),
        })

    return {
        "rep": rep,
        "max_p_diff_tum_vs_diag": max_p_diff,
        "max_q_diff_tum_vs_diag": max_q_diff,
        "max_pw_reintegration_diff": max_pw_re_diff,
        "rpe_W_t5_m": round(rpe_W, 4),
        "rpe_M_t5_m": round(rpe_M, 4),
        "theta_segs": theta_seg_report,
        "tilt_summary": {
            "tilt_drift_max_deg": round(float(tilt_drift_deg[idx_max_drift]), 4),
            "tilt_drift_max_t_rel_s": round(float(t_rel_ok[idx_max_drift]), 3),
            "tilt_abs_t0_deg": round(float(tilt_abs_deg[0]), 4),
            "tilt_abs_max_all_deg": round(float(tilt_abs_deg[idx_max_abs_all]), 4),
            "tilt_abs_max_all_t_rel_s": round(float(t_rel_ok[idx_max_abs_all]), 3),
            "tilt_abs_post5_max_deg": round(float(tilt_abs_deg[idx_max_abs_p5]), 4),
            "tilt_abs_post5_max_t_rel_s": round(float(t_rel_ok[idx_max_abs_p5]), 3),
            "tilt_abs_post52_max_deg": round(float(tilt_abs_deg[idx_max_abs_p52]), 4),
            "tilt_abs_post52_max_t_rel_s": round(float(t_rel_ok[idx_max_abs_p52]), 3),
            "tilt_abs_post52_rms_deg": round(float(np.sqrt(np.mean(tilt_abs_deg[m_post52] ** 2))), 4),
            "tilt_abs_post52_median_deg": round(float(np.median(tilt_abs_deg[m_post52])), 4),
            "tilt_abs_post10_rms_deg": round(float(np.sqrt(np.mean(tilt_abs_deg[m_post10] ** 2))), 4),
            "tilt_abs_post10_p90_deg": round(float(np.percentile(tilt_abs_deg[m_post10], 90)), 4),
            "map_tilt_after5_max_deg": round(float(map_tilt_drift_after5_deg[m_post52].max()), 4),
            "map_tilt_after5_rms_deg": round(float(np.sqrt(np.mean(map_tilt_drift_after5_deg[m_post52] ** 2))), 4),
        },
        "early_rows": early_rows,
        "bins_10s": bins_summary,
    }


def main():
    gt = load_gt_cache("ParkingGarage1")
    res = {"runs": {}, "ie2_theta_frames": {}}
    for grp in ("IE2_PG", "C0_ie_PG", "VF_PG"):
        res["runs"][grp] = {}
        for rep in ("rep1", "rep2", "rep3"):
            res["runs"][grp][rep] = analyze_run(grp, rep, gt)

    for rep in ("rep1", "rep2", "rep3"):
        res["ie2_theta_frames"][rep] = analyze_ie2_theta_and_frames(rep, gt)

    out_path = OUT_IE3D / "part1_rpe_theta.json"
    out_path.write_text(json.dumps(res, indent=2))

    print("=== RPE t>=5s Summary (3-rep mean) ===")
    for grp in ("C0_ie_PG", "VF_PG", "IE2_PG"):
        rpes = [res["runs"][grp][f"rep{k}"]["rpe_t5_m"] for k in (1, 2, 3)]
        rpes_f = [res["runs"][grp][f"rep{k}"]["rpe_full_m"] for k in (1, 2, 3)]
        print(f"{grp:10s}: t>=5s RPE={np.mean(rpes):.4f} m {rpes} | full RPE={np.mean(rpes_f):.4f} m {rpes_f}")

    print("\n=== Per-Segment RPE (t>=5s, 3-rep mean & rep1 decomp) ===")
    print("Seg       Time(s)      z0->z1(dz)  YawSum Grd% |     C0     VF  IE2_W  IE2_M | IE2_rot IE2_tilt IE2_yaw IE2_pos | C0_rot C0_pos |     dtheta(i->j)   bend")
    n_segs = len(res["runs"]["IE2_PG"]["rep1"]["segs_t5"])
    for s in range(n_segs):
        ie1 = res["runs"]["IE2_PG"]["rep1"]["segs_t5"][s]
        c01 = res["runs"]["C0_ie_PG"]["rep1"]["segs_t5"][s]
        th1 = res["ie2_theta_frames"]["rep1"]["theta_segs"][s]
        ie_m = np.mean([res["runs"]["IE2_PG"][f"rep{k}"]["segs_t5"][s]["rpe_m"] for k in (1,2,3)])
        c0_m = np.mean([res["runs"]["C0_ie_PG"][f"rep{k}"]["segs_t5"][s]["rpe_m"] for k in (1,2,3)])
        vf_m = np.mean([res["runs"]["VF_PG"][f"rep{k}"]["segs_t5"][s]["rpe_m"] for k in (1,2,3)])
        iem_m = np.mean([res["ie2_theta_frames"][f"rep{k}"]["theta_segs"][s]["rpe_M_m"] for k in (1,2,3)])
        dth = th1["dtheta_end_deg"]
        print(
            f"{s:3d} {ie1[t_start_s]:5.1f}-{ie1[t_end_s]:5.1f}s "
            f"{ie1[z_start_m]:4.1f}->{ie1[z_end_m]:4.1f}({ie1[dz_net_m]:+5.1f}) "
            f"{ie1[yaw_abs_sum_deg]:6.0f}d {ie1[mean_abs_grade_pct]:4.1f}% | "
            f"{c0_m:6.3f} {vf_m:6.3f} {ie_m:6.3f} {iem_m:6.3f} | "
            f"{ie1[e_rot_m]:7.4f} {ie1[e_rot_tilt_m]:8.4f} {ie1[e_rot_yaw_m]:7.4f} {ie1[e_pos_m]:7.4f} | "
            f"{c01[e_rot_m]:6.3f} {c01[e_pos_m]:6.3f} | "
            f"({dth[0]:+5.2f},{dth[1]:+5.2f})d {th1[bend_norm_m]:6.3f}"
        )

    print("\n=== IE2_PG rep1 Frame & Tilt Summary ===")
    tf1 = res["ie2_theta_frames"]["rep1"]
    print("rpe_W_t5:", tf1["rpe_W_t5_m"], "rpe_M_t5:", tf1["rpe_M_t5_m"])
    print("tum vs diag max_p_diff:", tf1["max_p_diff_tum_vs_diag"], "max_q_diff:", tf1["max_q_diff_tum_vs_diag"], "pw_re_diff:", tf1["max_pw_reintegration_diff"])
    print("tilt_summary:", json.dumps(tf1["tilt_summary"], indent=2))

    print("\n=== Early Timeline (t <= 6.0s, rep1) ===")
    for r in tf1["early_rows"]:
        if r["t_rel"] <= 1.5 or r["t_rel"] >= 4.7:
            print(r)

    print("\n=== 10s Bins Timeline (rep1) ===")
    for b in tf1["bins_10s"]:
        print(f"{b[t_bin]:>8s} z={b[z_start]:5.1f}->{b[z_end]:5.1f}({b[dz]:+5.1f}) v={b[spd_mean]:4.2f} th=({b[th_x_mean]:+6.3f},{b[th_y_mean]:+6.3f})d step={b[th_step_max]:.4f}d | tilt_abs={b[tilt_abs_mean]:.3f}(max {b[tilt_abs_max]:.3f})d eW=({b[eW_x_mean]:+6.3f},{b[eW_y_mean]:+6.3f})d | map_tilt5={b[map_tilt_after5_mean]:.3f}d")

if __name__ == "__main__":
    main()
