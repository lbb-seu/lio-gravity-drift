#!/usr/bin/env python3
"""Deep-dive read-only diagnostic of Boreas_tunnel XY (1.28x) and 100m RPE (1.69x) degradation."""
import json
import os
import pathlib
import sys

os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np

REPO = pathlib.Path("/project")
sys.path.insert(0, str(REPO / "scripts/odyssey"))
sys.path.insert(0, str(REPO / "scripts/step1"))
sys.path.insert(0, str(REPO / "scripts/vsm"))

import eval_odyssey as eo
import official_metrics_ref as omr
import eval_matched_kernel as emk

SEQ_DIR = pathlib.Path("/mnt/sata/datasets/boreas-rt-view/boreas-2024-12-04-14-28")
OUT_FINAL = REPO / "outputs/final/Boreas_tunnel"


def H_mat(R, p):
    M = np.eye(4)
    M[:3, :3] = R
    M[:3, 3] = p
    return M


def Rz(ang):
    ca, sa = np.cos(ang), np.sin(ang)
    M = np.zeros((len(ang), 3, 3))
    M[:, 0, 0] = ca
    M[:, 0, 1] = -sa
    M[:, 1, 0] = sa
    M[:, 1, 1] = ca
    M[:, 2, 2] = 1.0
    return M


def load_run_exact(cfg, rep, gt_data, imu_data):
    rd = OUT_FINAL / cfg / f"rep{rep}"
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = gt_data
    ti, gyr, acc = imu_data

    tum = np.loadtxt(rd / "trajectory.tum")
    ie, ig = eo.associate(tum[:, 0], gt_t, 0.06)
    pe = tum[ie, 1:4]
    Re = eo.quat_xyzw_to_R(tum[ie, 4:8])
    pg = p_lvl[ig]
    Rg = R_lvl[ig]
    t_abs = gt_t[ig]
    t_rel = t_abs - gt_t[0]

    # Exact eval_odyssey leveling using states.csv g_init
    st = emk.load_states_clean(rd / "states.csv")
    g_init = st[0, 51:54]
    R_level_est = eo.align_vec_to_z(-g_init)
    pe_lvl = (R_level_est @ pe.T).T
    Re_lvl = np.einsum("ij,njk->nik", R_level_est, Re)

    A, ta, yaw_deg = eo.align_yaw_xyz(pe_lvl, pg)
    pe_4dof = (A @ pe_lvl.T).T + ta
    Re_4dof = np.einsum("ij,njk->nik", A, Re_lvl)

    # Zero-cheat t=0 alignment
    R_t0 = Rg[0] @ Re_lvl[0].T
    pe_t0 = (R_t0 @ (pe_lvl - pe_lvl[0]).T).T + pg[0]
    Re_t0 = np.einsum("ij,njk->nik", R_t0, Re_lvl)

    # Tilt drift
    gb_gt = Rg[:, 2, :]
    gb_est_drift = Re_t0[:, 2, :]
    tilt_drift = np.degrees(np.arccos(np.clip(np.sum(gb_gt * gb_est_drift, axis=1), -1.0, 1.0)))

    # Signed roll/pitch/yaw drift (exact eval_odyssey)
    R_err = np.einsum("nji,njk->nik", Rg, Re_t0)
    rpy_err = eo.rot_to_rpy_deg(R_err)  # [:,0]=roll, [:,1]=pitch, [:,2]=yaw

    # Yaw in world frame (for NoYaw)
    yaw_fn = lambda R: np.unwrap(np.arctan2(R[:, 1, 0], R[:, 0, 0]))
    dpsi_raw = np.degrees(yaw_fn(Re_4dof) - yaw_fn(Rg))
    dpsi = dpsi_raw - dpsi_raw[0]

    # Body-frame displacement errors per step (in GT body frame!)
    dt = np.diff(t_abs)
    dP_e = np.diff(pe_4dof, axis=0)
    dP_g = np.diff(pg, axis=0)
    # In estimate's own body frame vs GT body frame (rotation-invariant odometry increment):
    db_e = np.einsum("nji,nj->ni", Re_4dof[:-1], dP_e)
    db_g = np.einsum("nji,nj->ni", Rg[:-1], dP_g)
    # Body-frame velocity error: (db_e - db_g) / dt -> [vx_err, vy_err, vz_err]
    dv_body = (db_e - db_g) / np.maximum(dt[:, None], 1e-3)
    # World-frame displacement error projected onto GT body axes (includes attitude error):
    dP_err_in_gtb = np.einsum("nji,nj->ni", Rg[:-1], dP_e - dP_g)

    # Offline matched kernel W=7
    rec = emk.reconstruct_scan_records(st, ti, gyr, acc)
    u_true, v_gt_b, v_gt_clean, has_vel_gt, in_gt, speed_gt, _ = emk.interp_gt_at_scans(
        rec["t_end"], gt_t, p_lvl, R_lvl, np.eye(3)
    )
    _, g_mat_post, _, valid_post = emk.compute_observations(
        rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], rec["v_b"], rec["has_vel"], W=7
    )
    _, g_mat_gt, _, valid_gt = emk.compute_observations(
        rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], v_gt_clean, has_vel_gt, W=7
    )
    t_st = rec["t_end"] - gt_t[0]
    m_both = valid_post & valid_gt & in_gt
    gerr_post = np.full(len(st), np.nan)
    gerr_gt = np.full(len(st), np.nan)
    _, _, th_p = emk.horizontal_dir_error_deg(g_mat_post, u_true, m_both)
    _, _, th_g = emk.horizontal_dir_error_deg(g_mat_gt, u_true, m_both)
    gerr_post[m_both] = th_p
    gerr_gt[m_both] = th_g

    v_err_b = rec["v_b"] - v_gt_clean  # body frame [vx, vy, vz]
    v_err_b[~in_gt] = np.nan
    drot_deg = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
    feats = st[:, 7]

    # Moving-only 4-DoF XY RMSE (exclude stationary stop where speed < 0.5 m/s)
    v_g_norm = np.linalg.norm(np.gradient(pg, t_abs, axis=0), axis=1)
    mov = v_g_norm >= 0.5
    A_m, ta_m, _ = eo.align_yaw_xyz(pe_lvl[mov], pg[mov])
    pe_4dof_mov = (A_m @ pe_lvl[mov].T).T + ta_m
    xy_rmse_all = float(np.sqrt(np.mean(np.sum((pe_4dof - pg)[:, :2] ** 2, axis=1))))
    xy_rmse_mov = float(np.sqrt(np.mean(np.sum((pe_4dof_mov - pg[mov])[:, :2] ** 2, axis=1))))

    # Official 100m RPE
    lt = np.loadtxt(SEQ_DIR / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    P_ref = np.loadtxt(SEQ_DIR / "refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
    n_ref = min(len(lt), len(P_ref))
    lt, P_ref = lt[:n_ref], P_ref[:n_ref]
    idx_o = np.clip(np.searchsorted(lt, tum[:, 0]), 1, n_ref - 1)
    idx_o = np.where(np.abs(lt[idx_o - 1] - tum[:, 0]) < np.abs(lt[idx_o] - tum[:, 0]), idx_o - 1, idx_o)
    ok_o = np.abs(lt[idx_o] - tum[:, 0]) < 0.02
    T_o = tum[ok_o]
    idx_o = idx_o[ok_o]
    E_o = np.array([H_mat(omr.q2R(t[4:8]), t[1:4]) for t in T_o])
    G_o = np.array([H_mat(P_ref[i, :, :3], P_ref[i, :, 3]) for i in idx_o])
    E_o = np.linalg.inv(E_o[0]) @ E_o
    G_o = np.linalg.inv(G_o[0]) @ G_o
    rpe_orig = float(omr.rpe(E_o, G_o, delta=100.0))

    # Counterfactuals (exact leveled frame):
    def eval_cf(dP_cf):
        p_cf = np.vstack([pe_4dof[0], pe_4dof[0] + np.cumsum(dP_cf, axis=0)])
        B, tb, _ = eo.align_yaw_xyz(p_cf, pg)
        p_al = (B @ p_cf.T).T + tb
        xy_all = float(np.sqrt(np.mean(np.sum((p_al - pg)[:, :2] ** 2, axis=1))))
        Bm, tbm, _ = eo.align_yaw_xyz(p_cf[mov], pg[mov])
        p_alm = (Bm @ p_cf[mov].T).T + tbm
        xy_m = float(np.sqrt(np.mean(np.sum((p_alm - pg[mov])[:, :2] ** 2, axis=1))))
        return xy_all, xy_m, p_al

    # CF A: Replace ONLY body-frame longitudinal/lateral/vertical slip (i.e. keep Re_4dof, replace db_e with db_g)
    dP_gt_body_est_R = np.einsum("nij,nj->ni", Re_4dof[:-1], db_g)
    # CF B: Keep db_e, replace Re_4dof with Rg (pure body-odometry error!)
    dP_est_body_gt_R = np.einsum("nij,nj->ni", Rg[:-1], db_e)
    # CF C: Replace db_e with db_g ONLY in [122, 136]s (removes local odometry slip in spike window, keeps yaw/tilt!)
    in_122_136 = (t_rel[:-1] >= 122.0) & (t_rel[:-1] <= 136.0)
    in_60_80 = (t_rel[:-1] >= 60.0) & (t_rel[:-1] <= 80.0)
    in_85_115 = (t_rel[:-1] >= 85.0) & (t_rel[:-1] <= 115.0)

    dP_fix_122_136_body = np.where(in_122_136[:, None], dP_gt_body_est_R, dP_e)
    dP_fix_60_80_body = np.where(in_60_80[:, None], dP_gt_body_est_R, dP_e)
    dP_fix_both_body = np.where((in_122_136 | in_60_80)[:, None], dP_gt_body_est_R, dP_e)
    dP_fix_122_136_full = np.where(in_122_136[:, None], dP_g, dP_e)
    # CF D: NoYaw (world-frame)
    a_ny = -np.radians(dpsi[:-1])
    c_ny, s_ny = np.cos(a_ny), np.sin(a_ny)
    dP_noyaw = np.c_[c_ny * dP_e[:, 0] - s_ny * dP_e[:, 1], s_ny * dP_e[:, 0] + c_ny * dP_e[:, 1], dP_e[:, 2]]
    # CF E: NoYaw + fix body slip in [122, 136]
    dP_noyaw_fix122 = np.where(in_122_136[:, None], dP_g, dP_noyaw)
    # CF F: NoTilt (keep est yaw + db_e, use GT tilt)
    R_notilt = np.einsum("nij,njk->nik", Rz(np.radians(dpsi_raw[:-1])), Rg[:-1])
    dP_notilt = np.einsum("nij,nj->ni", R_notilt, db_e)

    # Also compute RPE when replacing db_e in [122, 136] with db_g (keep Re_4dof!)
    p_fix122 = np.vstack([pe_4dof[0], pe_4dof[0] + np.cumsum(dP_fix_122_136_body, axis=0)])
    E_lvl = np.array([H_mat(Re_4dof[k], pe_4dof[k]) for k in range(len(pe_4dof))])
    G_lvl = np.array([H_mat(Rg[k], pg[k]) for k in range(len(pg))])
    E_lvl_fix122 = np.array([H_mat(Re_4dof[k], p_fix122[k]) for k in range(len(pe_4dof))])
    # And RPE with GT body disp everywhere (keeps Est R everywhere!)
    p_gtbody = np.vstack([pe_4dof[0], pe_4dof[0] + np.cumsum(dP_gt_body_est_R, axis=0)])
    E_lvl_gtbody = np.array([H_mat(Re_4dof[k], p_gtbody[k]) for k in range(len(pe_4dof))])

    # Cumulative body-frame slip (integral of db_e - db_g) in key windows
    def cum_slip(t0, t1):
        m = (t_rel[:-1] >= t0) & (t_rel[:-1] < t1)
        if not m.any():
            return [0.0, 0.0, 0.0]
        return [float(x) for x in np.sum(db_e[m] - db_g[m], axis=0)]

    return {
        "cfg": cfg, "rep": rep,
        "xy_all": xy_rmse_all, "xy_mov": xy_rmse_mov, "rpe_orig": rpe_orig,
        "mov_frac": float(mov.mean()),
        "cf_xy_all": {
            "orig": xy_rmse_all,
            "gt_body_est_R": eval_cf(dP_gt_body_est_R)[0],
            "est_body_gt_R": eval_cf(dP_est_body_gt_R)[0],
            "noyaw": eval_cf(dP_noyaw)[0],
            "notilt": eval_cf(dP_notilt)[0],
            "fix_122_136_body": eval_cf(dP_fix_122_136_body)[0],
            "fix_60_80_body": eval_cf(dP_fix_60_80_body)[0],
            "fix_both_body": eval_cf(dP_fix_both_body)[0],
            "fix_122_136_full": eval_cf(dP_fix_122_136_full)[0],
            "noyaw_fix122": eval_cf(dP_noyaw_fix122)[0],
        },
        "cf_xy_mov": {
            "orig": xy_rmse_mov,
            "gt_body_est_R": eval_cf(dP_gt_body_est_R)[1],
            "est_body_gt_R": eval_cf(dP_est_body_gt_R)[1],
            "noyaw": eval_cf(dP_noyaw)[1],
            "fix_122_136_body": eval_cf(dP_fix_122_136_body)[1],
        },
        "cf_rpe": {
            "orig_lvl": float(omr.rpe(E_lvl, G_lvl, delta=100.0)),
            "fix_122_136_body": float(omr.rpe(E_lvl_fix122, G_lvl, delta=100.0)),
            "gt_body_est_R": float(omr.rpe(E_lvl_gtbody, G_lvl, delta=100.0)),
        },
        "cum_slip_body": {
            "0_60": cum_slip(0, 60),
            "60_80": cum_slip(60, 80),
            "80_120": cum_slip(80, 120),
            "122_136": cum_slip(122, 136),
            "total": cum_slip(0, 300),
        },
        "t_rel": t_rel, "t_st": t_st, "dv_body": dv_body, "v_err_b": v_err_b,
        "tilt_drift": tilt_drift, "dpsi": dpsi, "feats": feats,
        "gerr_post": gerr_post, "gerr_gt": gerr_gt, "drot_deg": drot_deg, "speed_gt": speed_gt,
    }


def main():
    gt_data = eo.load_gt_leveled(SEQ_DIR)
    imu_data = emk.load_m300_imu(SEQ_DIR / "m300/imu.txt")

    res = {}
    for cfg in ["C0", "VAG_final"]:
        res[cfg] = [load_run_exact(cfg, rep, gt_data, imu_data) for rep in [1, 2, 3]]

    print("=== EXACT 4-DoF XY & COUNTERFACTUALS (matching eval.json!) ===")
    for cfg in ["C0", "VAG_final"]:
        for r in res[cfg]:
            c = r["cf_xy_all"]
            cm = r["cf_xy_mov"]
            cr = r["cf_rpe"]
            print(
                f"{cfg} rep{r['rep']}: XY_all={c['orig']:.3f} (mov={cm['orig']:.3f}, mov_frac={r['mov_frac']:.2f}) | "
                f"GTbody+EstR={c['gt_body_est_R']:.3f} | EstBody+GTR={c['est_body_gt_R']:.3f} | "
                f"NoYaw={c['noyaw']:.3f} | NoTilt={c['notilt']:.3f} | "
                f"Fix122_136_body={c['fix_122_136_body']:.3f} | FixBoth_body={c['fix_both_body']:.3f} | "
                f"NoYaw+Fix122={c['noyaw_fix122']:.3f}"
            )
            print(
                f"   RPE_lvl={cr['orig_lvl']:.4f} | Fix122_136_body={cr['fix_122_136_body']:.4f} | "
                f"GTbody+EstR={cr['gt_body_est_R']:.4f}"
            )
            cs = r["cum_slip_body"]
            print(
                f"   Cum body slip [dx,dy,dz] m: 0-60={[round(x,2) for x in cs['0_60']]} | "
                f"60-80={[round(x,2) for x in cs['60_80']]} | 80-120={[round(x,2) for x in cs['80_120']]} | "
                f"122-136={[round(x,2) for x in cs['122_136']]} | total={[round(x,2) for x in cs['total']]}"
            )

    print("\n=== C0 vs VAG_final body-frame velocity error [dvx, dvy, dvz] (m/s) in 122-135s (rep3) ===")
    c0_3 = res["C0"][2]
    vg_3 = res["VAG_final"][2]
    print("  t(s) | spd  | C0_feats VAG_feats | C0_dvx  VAG_dvx | C0_dvy  VAG_dvy | C0_dvz  VAG_dvz | VAG_tilt | VAG_gErrP")
    for t0 in range(122, 136):
        mc = (c0_3["t_st"] >= t0) & (c0_3["t_st"] < t0 + 1)
        mv = (vg_3["t_st"] >= t0) & (vg_3["t_st"] < t0 + 1)
        mvt = (vg_3["t_rel"] >= t0) & (vg_3["t_rel"] < t0 + 1)
        if mc.any() and mv.any():
            cv = np.nanmean(c0_3["v_err_b"][mc], axis=0)
            vv = np.nanmean(vg_3["v_err_b"][mv], axis=0)
            print(
                f"{t0:5d} | {np.nanmean(vg_3['speed_gt'][mv]):4.1f} | "
                f"{np.nanmedian(c0_3['feats'][mc]):8.0f} {np.nanmedian(vg_3['feats'][mv]):9.0f} | "
                f"{cv[0]:+6.3f} {vv[0]:+8.3f} | {cv[1]:+6.3f} {vv[1]:+8.3f} | {cv[2]:+6.3f} {vv[2]:+8.3f} | "
                f"{np.max(vg_3['tilt_drift'][mvt]):8.2f} | {np.nanmean(vg_3['gerr_post'][mv]):9.2f}"
            )

    print("\n=== C0 vs VAG_final in 60-80s (rep1) ===")
    c0_1 = res["C0"][0]
    vg_1 = res["VAG_final"][0]
    for t0 in range(60, 80, 2):
        mc = (c0_1["t_st"] >= t0) & (c0_1["t_st"] < t0 + 2)
        mv = (vg_1["t_st"] >= t0) & (vg_1["t_st"] < t0 + 2)
        mvt = (vg_1["t_rel"] >= t0) & (vg_1["t_rel"] < t0 + 2)
        if mc.any() and mv.any():
            cv = np.nanmean(c0_1["v_err_b"][mc], axis=0)
            vv = np.nanmean(vg_1["v_err_b"][mv], axis=0)
            print(
                f"{t0:3d}-{t0+2:2d}s | spd={np.nanmean(vg_1['speed_gt'][mv]):4.1f} | "
                f"feats C0={np.nanmedian(c0_1['feats'][mc]):5.0f} V={np.nanmedian(vg_1['feats'][mv]):5.0f} | "
                f"dvx C0={cv[0]:+6.3f} V={vv[0]:+6.3f} | dvy V={vv[1]:+6.3f} | dvz V={vv[2]:+6.3f} | "
                f"tilt={np.max(vg_1['tilt_drift'][mvt]):4.2f} | gErrP={np.nanmean(vg_1['gerr_post'][mv]):5.2f}"
            )


if __name__ == "__main__":
    main()
