#!/usr/bin/env python3
"""Read-only diagnostic of Boreas_tunnel XY (1.28x) and 100m RPE (1.69x) degradation."""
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
OUT_TD = REPO / "outputs/td"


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


def compute_rpe_segments(E, G, t_rel, delta=100.0):
    d = omr.dist(G)
    i = 0
    segs = []
    while True:
        j = int(np.searchsorted(d, d[i] + delta))
        if j >= len(d):
            break
        dE = np.linalg.inv(E[i]) @ E[j]
        dG = np.linalg.inv(G[i]) @ G[j]
        err_vec = (np.linalg.inv(dG) @ dE)[:3, 3]
        err_3d = float(np.linalg.norm(err_vec))
        dp_E_in_Ei = dE[:3, 3]
        dp_G_in_Gi = dG[:3, 3]
        diff_body = dp_E_in_Ei - dp_G_in_Gi
        dR_i = G[i, :3, :3].T @ E[i, :3, :3]
        rot_at_i_err = float(np.linalg.norm((dR_i.T - np.eye(3)) @ dp_G_in_Gi))
        dp_E_w = E[j, :3, 3] - E[i, :3, 3]
        dp_G_w = G[j, :3, 3] - G[i, :3, 3]
        len_err = float(np.linalg.norm(dp_E_w) - np.linalg.norm(dp_G_w))
        segs.append({
            "i": i, "j": j,
            "t0": float(t_rel[i]), "t1": float(t_rel[j]),
            "d0": float(d[i]), "d1": float(d[j]),
            "rpe_3d": err_3d,
            "rpe_x": float(diff_body[0]), "rpe_y": float(diff_body[1]), "rpe_z": float(diff_body[2]),
            "rpe_xy": float(np.hypot(diff_body[0], diff_body[1])),
            "rpe_abs_z": float(abs(diff_body[2])),
            "rot_at_i_err": rot_at_i_err,
            "len_err": len_err,
        })
        i = j
    return segs


def analyze_run(cfg: str, rep: int, gt_data, imu_data):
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
    dist_g = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(pg, axis=0), axis=1))])

    A, ta, yaw_align = eo.align_yaw_xyz(pe, pg)
    pe_al = (A @ pe.T).T + ta
    Re_al = np.einsum("ij,njk->nik", A, Re)

    err_xyz = pe_al - pg
    err_xy = np.hypot(err_xyz[:, 0], err_xyz[:, 1])
    err_z = err_xyz[:, 2]
    xy_rmse = float(np.sqrt(np.mean(err_xy ** 2)))
    z_rmse = float(np.sqrt(np.mean(err_z ** 2)))

    up0 = Rg[0].T @ np.array([0.0, 0.0, 1.0])
    ue = np.einsum("nji,j->ni", np.einsum("ji,njk->nik", Re[0], Re), up0)
    ug = np.einsum("nji,j->ni", np.einsum("ji,njk->nik", Rg[0], Rg), up0)
    tilt_drift = np.degrees(np.arccos(np.clip(np.sum(ue * ug, axis=1), -1.0, 1.0)))

    ue_b = Re_al[:, 2, :]
    ug_b = Rg[:, 2, :]
    tilt_abs = np.degrees(np.arccos(np.clip(np.sum(ue_b * ug_b, axis=1), -1.0, 1.0)))

    yaw_fn = lambda R: np.unwrap(np.arctan2(R[:, 1, 0], R[:, 0, 0]))
    dpsi_raw = np.degrees(yaw_fn(Re_al) - yaw_fn(Rg))
    dpsi = dpsi_raw - dpsi_raw[0]

    # Official 100 m RPE (exact eval_final.py口径)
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
    t_rel_o = lt[idx_o] - lt[0]
    rpe_segs = compute_rpe_segments(E_o, G_o, t_rel_o, delta=100.0)
    rpe_100m = float(np.sqrt(np.mean([s["rpe_3d"] ** 2 for s in rpe_segs])))

    # Counterfactuals on XY
    dP = np.diff(pe_al, axis=0)
    a_ny = -np.radians(dpsi[:-1])
    c_ny, s_ny = np.cos(a_ny), np.sin(a_ny)
    dP_ny = np.c_[c_ny * dP[:, 0] - s_ny * dP[:, 1], s_ny * dP[:, 0] + c_ny * dP[:, 1], dP[:, 2]]
    p_ny = np.vstack([pe_al[0], pe_al[0] + np.cumsum(dP_ny, axis=0)])
    B_ny, tb_ny, _ = eo.align_yaw_xyz(p_ny, pg)
    p_ny_al = (B_ny @ p_ny.T).T + tb_ny
    xy_noyaw = float(np.sqrt(np.mean(np.sum((p_ny_al - pg)[:, :2] ** 2, axis=1))))

    db_e = np.einsum("nji,nj->ni", Re_al[:-1], dP)
    R_notilt = np.einsum("nij,njk->nik", Rz(np.radians(dpsi_raw[:-1])), Rg[:-1])
    dP_notilt = np.einsum("nij,nj->ni", R_notilt, db_e)
    p_notilt = np.vstack([pe_al[0], pe_al[0] + np.cumsum(dP_notilt, axis=0)])
    B_nt, tb_nt, _ = eo.align_yaw_xyz(p_notilt, pg)
    p_notilt_al = (B_nt @ p_notilt.T).T + tb_nt
    xy_notilt = float(np.sqrt(np.mean(np.sum((p_notilt_al - pg)[:, :2] ** 2, axis=1))))

    dP_gtr = np.einsum("nij,nj->ni", Rg[:-1], db_e)
    p_gtr = np.vstack([pe_al[0], pe_al[0] + np.cumsum(dP_gtr, axis=0)])
    B_gr, tb_gr, _ = eo.align_yaw_xyz(p_gtr, pg)
    p_gtr_al = (B_gr @ p_gtr.T).T + tb_gr
    xy_gtr = float(np.sqrt(np.mean(np.sum((p_gtr_al - pg)[:, :2] ** 2, axis=1))))

    in_spike = (t_rel[:-1] >= 115.0) & (t_rel[:-1] <= 145.0)
    dP_notilt_spk = np.where(in_spike[:, None], dP_notilt, dP)
    p_nt_spk = np.vstack([pe_al[0], pe_al[0] + np.cumsum(dP_notilt_spk, axis=0)])
    B_ns, tb_ns, _ = eo.align_yaw_xyz(p_nt_spk, pg)
    p_nt_spk_al = (B_ns @ p_nt_spk.T).T + tb_ns
    xy_notilt_spk = float(np.sqrt(np.mean(np.sum((p_nt_spk_al - pg)[:, :2] ** 2, axis=1))))

    dP_gt = np.diff(pg, axis=0)
    dP_gt_spk = np.where(in_spike[:, None], dP_gt, dP)
    p_gt_spk = np.vstack([pe_al[0], pe_al[0] + np.cumsum(dP_gt_spk, axis=0)])
    B_gs, tb_gs, _ = eo.align_yaw_xyz(p_gt_spk, pg)
    p_gt_spk_al = (B_gs @ p_gt_spk.T).T + tb_gs
    xy_gt_spk = float(np.sqrt(np.mean(np.sum((p_gt_spk_al - pg)[:, :2] ** 2, axis=1))))

    dpsi_inc = np.diff(dpsi)
    dpsi_inc_nospk = np.where(in_spike, 0.0, dpsi_inc)
    dpsi_removed = dpsi[1:] - np.cumsum(dpsi_inc_nospk)
    a_yspk = -np.radians(np.r_[0.0, dpsi_removed[:-1]])
    c_ys, s_ys = np.cos(a_yspk), np.sin(a_yspk)
    dP_yspk = np.c_[c_ys * dP[:, 0] - s_ys * dP[:, 1], s_ys * dP[:, 0] + c_ys * dP[:, 1], dP[:, 2]]
    p_yspk = np.vstack([pe_al[0], pe_al[0] + np.cumsum(dP_yspk, axis=0)])
    B_ys, tb_ys, _ = eo.align_yaw_xyz(p_yspk, pg)
    p_yspk_al = (B_ys @ p_yspk.T).T + tb_ys
    xy_noyaw_spk = float(np.sqrt(np.mean(np.sum((p_yspk_al - pg)[:, :2] ** 2, axis=1))))

    # RPE counterfactuals
    E_gtr = E_o.copy()
    E_gtr[:, :3, :3] = G_o[:, :3, :3]
    rpe_gtr = float(omr.rpe(E_gtr, G_o, delta=100.0))

    E_gtp = E_o.copy()
    E_gtp[:, :3, 3] = G_o[:, :3, 3]
    rpe_gtp = float(omr.rpe(E_gtp, G_o, delta=100.0))

    E_lvl = np.array([H_mat(Re_al[k], pe_al[k]) for k in range(len(pe_al))])
    G_lvl = np.array([H_mat(Rg[k], pg[k]) for k in range(len(pg))])
    R_nt_full = np.einsum("nij,njk->nik", Rz(np.radians(dpsi_raw)), Rg)
    E_lvl_notilt_R = np.array([H_mat(R_nt_full[k], pe_al[k]) for k in range(len(pe_al))])
    E_lvl_notilt_RP = np.array([H_mat(R_nt_full[k], p_notilt_al[k]) for k in range(len(pe_al))])
    R_ny_full = np.einsum("nij,njk->nik", Rz(-np.radians(dpsi)), Re_al)
    E_lvl_noyaw = np.array([H_mat(R_ny_full[k], p_ny_al[k]) for k in range(len(pe_al))])

    rpe_lvl_orig = float(omr.rpe(E_lvl, G_lvl, delta=100.0))
    rpe_lvl_notilt_R = float(omr.rpe(E_lvl_notilt_R, G_lvl, delta=100.0))
    rpe_lvl_notilt_RP = float(omr.rpe(E_lvl_notilt_RP, G_lvl, delta=100.0))
    rpe_lvl_noyaw = float(omr.rpe(E_lvl_noyaw, G_lvl, delta=100.0))

    # Offline gravity observation replay (Matched Kernel W=7)
    st = emk.load_states_clean(rd / "states.csv")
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
    gnorm_post = np.full(len(st), np.nan)
    _, _, th_p = emk.horizontal_dir_error_deg(g_mat_post, u_true, m_both)
    _, _, th_g = emk.horizontal_dir_error_deg(g_mat_gt, u_true, m_both)
    gerr_post[m_both] = th_p
    gerr_gt[m_both] = th_g
    gnorm_post[m_both] = np.linalg.norm(g_mat_post[m_both], axis=1)

    v_diff = np.linalg.norm(rec["v_b"] - v_gt_clean, axis=1)
    v_diff[~in_gt] = np.nan
    drot_deg = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
    feats = st[:, 7]

    return {
        "cfg": cfg, "rep": rep,
        "xy_rmse": xy_rmse, "z_rmse": z_rmse, "rpe_100m": rpe_100m,
        "tilt_drift_max": float(tilt_drift.max()),
        "tilt_drift_max_t": float(t_rel[np.argmax(tilt_drift)]),
        "tilt_drift_rms": float(np.sqrt(np.mean(tilt_drift ** 2))),
        "yaw_err_rms": float(np.sqrt(np.mean(dpsi ** 2))),
        "yaw_err_end": float(dpsi[-1]),
        "cf": {
            "xy_orig": xy_rmse,
            "xy_noyaw": xy_noyaw,
            "xy_notilt": xy_notilt,
            "xy_gtr": xy_gtr,
            "xy_notilt_spk_115_145": xy_notilt_spk,
            "xy_gt_dp_spk_115_145": xy_gt_spk,
            "xy_noyaw_spk_115_145": xy_noyaw_spk,
            "rpe_orig": rpe_100m,
            "rpe_gtr_only": rpe_gtr,
            "rpe_gtp_only": rpe_gtp,
            "rpe_lvl_orig": rpe_lvl_orig,
            "rpe_lvl_notilt_R": rpe_lvl_notilt_R,
            "rpe_lvl_notilt_RP": rpe_lvl_notilt_RP,
            "rpe_lvl_noyaw": rpe_lvl_noyaw,
        },
        "rpe_segs": rpe_segs,
        "series": {
            "t_rel": t_rel, "dist_g": dist_g, "err_xy": err_xy, "err_z": err_z,
            "tilt_drift": tilt_drift, "tilt_abs": tilt_abs, "dpsi": dpsi,
            "t_st": t_st, "feats": feats, "v_diff": v_diff,
            "gerr_post": gerr_post, "gerr_gt": gerr_gt, "gnorm_post": gnorm_post,
            "drot_deg": drot_deg, "speed_gt": speed_gt,
        },
    }


def main():
    gt_data = eo.load_gt_leveled(SEQ_DIR)
    imu_data = emk.load_m300_imu(SEQ_DIR / "m300/imu.txt")

    results = {}
    for cfg in ["C0", "VAG_final"]:
        results[cfg] = []
        for rep in [1, 2, 3]:
            r = analyze_run(cfg, rep, gt_data, imu_data)
            results[cfg].append(r)

    print("=== SUMMARY (Boreas_tunnel) ===")
    for cfg in ["C0", "VAG_final"]:
        for r in results[cfg]:
            cf = r["cf"]
            print(
                f"{cfg} rep{r['rep']}: XY={r['xy_rmse']:.3f} | NoYaw={cf['xy_noyaw']:.3f} | "
                f"NoTilt={cf['xy_notilt']:.3f} | GT_R={cf['xy_gtr']:.3f} | "
                f"NoYawSpk={cf['xy_noyaw_spk_115_145']:.3f} | NoTiltSpk={cf['xy_notilt_spk_115_145']:.3f} | "
                f"GTdPSpk={cf['xy_gt_dp_spk_115_145']:.3f}"
            )
            print(
                f"   RPE={r['rpe_100m']:.4f} | RPE(GT_R,Est_p)={cf['rpe_gtr_only']:.4f} | "
                f"RPE(Est_R,GT_p)={cf['rpe_gtp_only']:.4f} | RPE_lvl={cf['rpe_lvl_orig']:.4f} | "
                f"NoTilt_R={cf['rpe_lvl_notilt_R']:.4f} | NoTilt_RP={cf['rpe_lvl_notilt_RP']:.4f} | "
                f"NoYaw={cf['rpe_lvl_noyaw']:.4f}"
            )
            print(
                f"   tilt_max={r['tilt_drift_max']:.3f} deg @ t={r['tilt_drift_max_t']:.1f}s | "
                f"yaw_rms={r['yaw_err_rms']:.3f} end={r['yaw_err_end']:+.3f} deg"
            )

    print("\n=== 100m RPE SEGMENTS (mean across 3 reps: C0 vs VAG_final) ===")
    n_seg = min(len(results["C0"][0]["rpe_segs"]), len(results["VAG_final"][0]["rpe_segs"]))
    print("seg |   t0-t1 (s)  |   d0-d1 (m) | C0_rpe | VAG_rpe | VAG_xy | VAG_z  | VAG_rot_i | d(rpe^2) share")
    c0_sq_tot = sum(np.mean([results["C0"][k]["rpe_segs"][s]["rpe_3d"]**2 for k in range(3)]) for s in range(n_seg))
    vg_sq_tot = sum(np.mean([results["VAG_final"][k]["rpe_segs"][s]["rpe_3d"]**2 for k in range(3)]) for s in range(n_seg))
    diff_sq_tot = vg_sq_tot - c0_sq_tot
    for s in range(n_seg):
        c0_s = [results["C0"][k]["rpe_segs"][s] for k in range(3)]
        vg_s = [results["VAG_final"][k]["rpe_segs"][s] for k in range(3)]
        c0_r = np.sqrt(np.mean([x["rpe_3d"]**2 for x in c0_s]))
        vg_r = np.sqrt(np.mean([x["rpe_3d"]**2 for x in vg_s]))
        vg_xy = np.mean([x["rpe_xy"] for x in vg_s])
        vg_z = np.mean([x["rpe_abs_z"] for x in vg_s])
        vg_ri = np.mean([x["rot_at_i_err"] for x in vg_s])
        share = (vg_r**2 - c0_r**2) / diff_sq_tot * 100.0
        print(
            f"{s:3d} | {vg_s[0]['t0']:5.1f}-{vg_s[0]['t1']:5.1f} | {vg_s[0]['d0']:5.0f}-{vg_s[0]['d1']:5.0f} | "
            f"{c0_r:6.3f} | {vg_r:7.3f} | {vg_xy:6.3f} | {vg_z:6.3f} | {vg_ri:9.3f} | {share:+6.1f}%"
        )

    print("\n=== TIME-WINDOW BREAKDOWN (20s bins, mean across 3 reps) ===")
    bins = [(0, 20), (20, 40), (40, 60), (60, 80), (80, 100), (100, 120), (120, 140), (140, 160), (160, 180), (180, 220)]
    print("  t_bin   | C0_XY  VAG_XY | d(XY^2)% | C0_yaw VAG_yaw | C0_tlt VAG_tlt | feats(C0/V) | vdiff_V | gErrP/G | drot_V")
    tot_c0_xy2 = float(np.mean([np.mean(r["series"]["err_xy"]**2) for r in results["C0"]]))
    tot_vg_xy2 = float(np.mean([np.mean(r["series"]["err_xy"]**2) for r in results["VAG_final"]]))
    for t0, t1 in bins:
        def bstat(cfg, key, fn=np.nanmean):
            vals = []
            for r in results[cfg]:
                s = r["series"]
                tk = "t_st" if key in ("feats", "v_diff", "gerr_post", "gerr_gt", "drot_deg", "speed_gt") else "t_rel"
                m = (s[tk] >= t0) & (s[tk] < t1)
                if m.any():
                    vals.append(fn(s[key][m]))
            return float(np.nanmean(vals)) if vals else np.nan

        def xy2_contrib(cfg):
            vals = []
            for r in results[cfg]:
                s = r["series"]
                m = (s["t_rel"] >= t0) & (s["t_rel"] < t1)
                vals.append(np.sum(s["err_xy"][m]**2) / len(s["err_xy"]))
            return float(np.mean(vals))

        c0_xy = np.sqrt(bstat("C0", "err_xy", lambda x: np.mean(x**2)))
        vg_xy = np.sqrt(bstat("VAG_final", "err_xy", lambda x: np.mean(x**2)))
        share = (xy2_contrib("VAG_final") - xy2_contrib("C0")) / (tot_vg_xy2 - tot_c0_xy2) * 100.0
        c0_y = bstat("C0", "dpsi")
        vg_y = bstat("VAG_final", "dpsi")
        c0_t = bstat("C0", "tilt_drift", np.nanmax)
        vg_t = bstat("VAG_final", "tilt_drift", np.nanmax)
        fc0 = bstat("C0", "feats", np.nanmedian)
        fvg = bstat("VAG_final", "feats", np.nanmedian)
        vd = bstat("VAG_final", "v_diff")
        gp = bstat("VAG_final", "gerr_post")
        gg = bstat("VAG_final", "gerr_gt")
        dr = bstat("VAG_final", "drot_deg")
        print(
            f"{t0:3d}-{t1:3d}s | {c0_xy:6.3f} {vg_xy:6.3f} | {share:+7.1f}% | "
            f"{c0_y:+6.2f} {vg_y:+7.2f} | {c0_t:6.2f} {vg_t:7.2f} | "
            f"{fc0:5.0f}/{fvg:5.0f} | {vd:7.3f} | {gp:4.1f}/{gg:3.1f} | {dr:6.4f}"
        )

    print("\n=== FINE-GRAINED 1s TABLE around 115-145s (VAG_final rep3 max tilt=3.71 deg) ===")
    r3 = results["VAG_final"][2]
    s3 = r3["series"]
    print("  t(s) | speed | feats | tilt_dr |  dpsi  | err_xy | v_diff | gErr_P | gErr_G | |g|-9.81 | drot_deg")
    for t0 in range(115, 146):
        m = (s3["t_rel"] >= t0) & (s3["t_rel"] < t0 + 1)
        ms = (s3["t_st"] >= t0) & (s3["t_st"] < t0 + 1)
        if m.any() and ms.any():
            print(
                f"{t0:5d} | {np.nanmean(s3['speed_gt'][ms]):5.1f} | {np.nanmedian(s3['feats'][ms]):5.0f} | "
                f"{np.max(s3['tilt_drift'][m]):7.2f} | {np.mean(s3['dpsi'][m]):+6.2f} | "
                f"{np.mean(s3['err_xy'][m]):6.3f} | {np.nanmean(s3['v_diff'][ms]):6.3f} | "
                f"{np.nanmean(s3['gerr_post'][ms]):6.2f} | {np.nanmean(s3['gerr_gt'][ms]):6.2f} | "
                f"{np.nanmean(np.abs(s3['gnorm_post'][ms] - 9.81)):8.3f} | {np.nanmean(s3['drot_deg'][ms]):8.4f}"
            )


if __name__ == "__main__":
    main()
