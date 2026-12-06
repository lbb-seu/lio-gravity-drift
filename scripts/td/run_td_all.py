#!/usr/bin/env python3
"""Master read-only diagnostic script for Task TD.

Produces:
  - /project/outputs/td/td_results.json
  - /project/outputs/td/fig1_boreas_xy_rpe_diag.png
  - /project/outputs/td/fig2_ht2_roll_oscillation.png
  - /project/outputs/td/fig3_dev_vs_test_consistency.png
"""
import json
import os
import pathlib
import sys

os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = pathlib.Path("/project")
sys.path.insert(0, str(REPO / "scripts/odyssey"))
sys.path.insert(0, str(REPO / "scripts/step1"))
sys.path.insert(0, str(REPO / "scripts/vsm"))

import eval_odyssey as eo
import official_metrics_ref as omr
import eval_matched_kernel as emk

OUT_TD = REPO / "outputs/td"
OUT_TD.mkdir(parents=True, exist_ok=True)
GT_FALLBACK_DIR = pathlib.Path("/workspace/work/paper-odyssey/gt_reconstructed")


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


def welch_stats(x, fs=10.0, nperseg=256):
    if len(x) < nperseg:
        n = len(x)
        w = np.hanning(n)
        X = np.fft.rfft((x - np.mean(x)) * w)
        P = (np.abs(X) ** 2) / (np.sum(w * w) * fs)
        P[1:-1] *= 2.0
        f = np.fft.rfftfreq(n, 1.0 / fs)
    else:
        f, P = emk.welch_psd_onesided(x, nperseg=nperseg, fs=fs)
    tot = f > 0.05
    b15_30 = (f >= 1.5) & (f <= 3.0)
    b10_15 = (f >= 1.0) & (f < 1.5)
    b10_30 = (f >= 1.0) & (f <= 3.0)
    b20_25 = (f >= 2.0) & (f <= 2.5)
    tot_p = float(P[tot].sum())
    return {
        "pct_1p5_3p0": round(100.0 * float(P[b15_30].sum()) / tot_p, 2) if tot_p > 0 else 0.0,
        "pct_1p0_1p5": round(100.0 * float(P[b10_15].sum()) / tot_p, 2) if tot_p > 0 else 0.0,
        "pct_1p0_3p0": round(100.0 * float(P[b10_30].sum()) / tot_p, 2) if tot_p > 0 else 0.0,
        "pct_2p0_2p5": round(100.0 * float(P[b20_25].sum()) / tot_p, 2) if tot_p > 0 else 0.0,
        "band_p_1p5_3p0": round(float(P[b15_30].sum()), 6),
        "band_p_1p0_3p0": round(float(P[b10_30].sum()), 6),
        "tot_p": round(tot_p, 6),
        "pk_f_hz": round(float(f[tot][np.argmax(P[tot])]), 3) if tot.any() else 0.0,
        "f": f, "P": P,
    }


def strip_fp(d):
    return {k: v for k, v in d.items() if k not in ("f", "P")}


def run_boreas():
    seq_dir = pathlib.Path("/mnt/sata/datasets/boreas-rt-view/boreas-2024-12-04-14-28")
    gt_t, p_gt, R_gt, p_lvl, R_lvl, _, _ = eo.load_gt_leveled(seq_dir)
    ti, gyr, acc = emk.load_m300_imu(seq_dir / "m300/imu.txt")
    lt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    P_ref = np.loadtxt(seq_dir / "refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
    n_ref = min(len(lt), len(P_ref))
    lt, P_ref = lt[:n_ref], P_ref[:n_ref]

    runs = {}
    plot_data = {}
    for cfg in ["C0", "VAG_final"]:
        runs[cfg] = []
        plot_data[cfg] = []
        for rep in [1, 2, 3]:
            rd = REPO / f"outputs/final/Boreas_tunnel/{cfg}/rep{rep}"
            tum = np.loadtxt(rd / "trajectory.tum")
            ie, ig = eo.associate(tum[:, 0], gt_t, 0.06)
            pe, Re = tum[ie, 1:4], eo.quat_xyzw_to_R(tum[ie, 4:8])
            pg, Rg = p_lvl[ig], R_lvl[ig]
            t_abs = gt_t[ig]
            t_rel = t_abs - gt_t[0]

            st = emk.load_states_clean(rd / "states.csv")
            g_init = st[0, 51:54]
            R_level_est = eo.align_vec_to_z(-g_init)
            pe_lvl = (R_level_est @ pe.T).T
            Re_lvl = np.einsum("ij,njk->nik", R_level_est, Re)

            A, ta, _ = eo.align_yaw_xyz(pe_lvl, pg)
            pe_4dof = (A @ pe_lvl.T).T + ta
            Re_4dof = np.einsum("ij,njk->nik", A, Re_lvl)

            R_t0 = Rg[0] @ Re_lvl[0].T
            Re_t0 = np.einsum("ij,njk->nik", R_t0, Re_lvl)
            tilt_drift = np.degrees(np.arccos(np.clip(np.sum(Rg[:, 2, :] * Re_t0[:, 2, :], axis=1), -1.0, 1.0)))
            yaw_fn = lambda R: np.unwrap(np.arctan2(R[:, 1, 0], R[:, 0, 0]))
            dpsi_raw = np.degrees(yaw_fn(Re_4dof) - yaw_fn(Rg))
            dpsi = dpsi_raw - dpsi_raw[0]

            err_xy = np.hypot((pe_4dof - pg)[:, 0], (pe_4dof - pg)[:, 1])
            xy_all = float(np.sqrt(np.mean(err_xy ** 2)))
            v_g_norm = np.linalg.norm(np.gradient(pg, t_abs, axis=0), axis=1)
            mov_t = v_g_norm >= 0.5
            Am, tam, _ = eo.align_yaw_xyz(pe_lvl[mov_t], pg[mov_t])
            pe_4dof_m = (Am @ pe_lvl[mov_t].T).T + tam
            xy_mov = float(np.sqrt(np.mean(np.sum((pe_4dof_m - pg[mov_t])[:, :2] ** 2, axis=1))))

            # Official 100m RPE & per-segment
            idx_o = np.clip(np.searchsorted(lt, tum[:, 0]), 1, n_ref - 1)
            idx_o = np.where(np.abs(lt[idx_o - 1] - tum[:, 0]) < np.abs(lt[idx_o] - tum[:, 0]), idx_o - 1, idx_o)
            ok_o = np.abs(lt[idx_o] - tum[:, 0]) < 0.02
            T_o, idx_o = tum[ok_o], idx_o[ok_o]
            E_o = np.array([H_mat(omr.q2R(t[4:8]), t[1:4]) for t in T_o])
            G_o = np.array([H_mat(P_ref[i, :, :3], P_ref[i, :, 3]) for i in idx_o])
            E_o = np.linalg.inv(E_o[0]) @ E_o
            G_o = np.linalg.inv(G_o[0]) @ G_o
            t_o = lt[idx_o] - lt[0]
            d_o = omr.dist(G_o)
            rpe_segs = []
            i = 0
            while True:
                j = int(np.searchsorted(d_o, d_o[i] + 100.0))
                if j >= len(d_o):
                    break
                dE = np.linalg.inv(E_o[i]) @ E_o[j]
                dG = np.linalg.inv(G_o[i]) @ G_o[j]
                diff_b = dE[:3, 3] - dG[:3, 3]
                rpe_segs.append({
                    "t0": round(float(t_o[i]), 2), "t1": round(float(t_o[j]), 2),
                    "d0": round(float(d_o[i]), 1), "d1": round(float(d_o[j]), 1),
                    "rpe_3d": round(float(np.linalg.norm((np.linalg.inv(dG) @ dE)[:3, 3])), 4),
                    "rpe_xy": round(float(np.hypot(diff_b[0], diff_b[1])), 4),
                    "rpe_z": round(float(abs(diff_b[2])), 4),
                })
                i = j
            rpe_100m = float(np.sqrt(np.mean([s["rpe_3d"] ** 2 for s in rpe_segs])))

            # Counterfactuals
            dP_e = np.diff(pe_4dof, axis=0)
            dP_g = np.diff(pg, axis=0)
            db_e = np.einsum("nji,nj->ni", Re_4dof[:-1], dP_e)
            db_g = np.einsum("nji,nj->ni", Rg[:-1], dP_g)
            dP_gtb_estR = np.einsum("nij,nj->ni", Re_4dof[:-1], db_g)
            dP_estb_gtR = np.einsum("nij,nj->ni", Rg[:-1], db_e)

            in_122_136 = (t_rel[:-1] >= 122.0) & (t_rel[:-1] <= 136.0)
            in_80_120 = (t_rel[:-1] >= 80.0) & (t_rel[:-1] <= 120.0)
            in_80_136 = (t_rel[:-1] >= 80.0) & (t_rel[:-1] <= 136.0)

            a_ny = -np.radians(dpsi[:-1])
            c_ny, s_ny = np.cos(a_ny), np.sin(a_ny)
            dP_noyaw = np.c_[c_ny * dP_e[:, 0] - s_ny * dP_e[:, 1], s_ny * dP_e[:, 0] + c_ny * dP_e[:, 1], dP_e[:, 2]]
            R_notilt = np.einsum("nij,njk->nik", Rz(np.radians(dpsi_raw[:-1])), Rg[:-1])
            dP_notilt = np.einsum("nij,nj->ni", R_notilt, db_e)

            def cf_xy(dP_cf):
                p_cf = np.vstack([pe_4dof[0], pe_4dof[0] + np.cumsum(dP_cf, axis=0)])
                B, tb, _ = eo.align_yaw_xyz(p_cf, pg)
                p_al = (B @ p_cf.T).T + tb
                return float(np.sqrt(np.mean(np.sum((p_al - pg)[:, :2] ** 2, axis=1))))

            def cf_rpe(dP_cf):
                p_cf = np.vstack([pe_4dof[0], pe_4dof[0] + np.cumsum(dP_cf, axis=0)])
                E_l = np.array([H_mat(Re_4dof[k], p_cf[k]) for k in range(len(pe_4dof))])
                G_l = np.array([H_mat(Rg[k], pg[k]) for k in range(len(pg))])
                return float(omr.rpe(E_l, G_l, delta=100.0))

            dP_fix_122 = np.where(in_122_136[:, None], dP_gtb_estR, dP_e)
            dP_fix_80_120 = np.where(in_80_120[:, None], dP_gtb_estR, dP_e)
            dP_fix_80_136 = np.where(in_80_136[:, None], dP_gtb_estR, dP_e)

            # Offline matched kernel W=7
            rec = emk.reconstruct_scan_records(st, ti, gyr, acc)
            u_true, _, v_gt_clean, has_vel_gt, in_gt, speed_gt, _ = emk.interp_gt_at_scans(
                rec["t_end"], gt_t, p_lvl, R_lvl, np.eye(3)
            )
            _, g_mat_post, _, valid_post = emk.compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], rec["v_b"], rec["has_vel"], W=7
            )
            _, g_mat_gt, _, valid_gt = emk.compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], v_gt_clean, has_vel_gt, W=7
            )
            t_st = rec["t_end"] - gt_t[0]
            fs = 1.0 / float(np.median(np.diff(rec["t_end"])))
            m_both = valid_post & valid_gt & in_gt
            mov_st = speed_gt >= 0.5
            m_psd = m_both & mov_st

            dr_p, dp_p, th_p = emk.horizontal_dir_error_deg(g_mat_post, u_true, m_both)
            dr_g, dp_g, th_g = emk.horizontal_dir_error_deg(g_mat_gt, u_true, m_both)
            gerr_post = np.full(len(st), np.nan); gerr_post[m_both] = th_p
            gerr_gt = np.full(len(st), np.nan); gerr_gt[m_both] = th_g
            gr_post = np.full(len(st), np.nan); gr_post[m_both] = dr_p
            gp_post = np.full(len(st), np.nan); gp_post[m_both] = dp_p
            gr_gt = np.full(len(st), np.nan); gr_gt[m_both] = dr_g
            gp_gt = np.full(len(st), np.nan); gp_gt[m_both] = dp_g

            psd_dr = welch_stats(np.degrees(st[mov_st, 107]), fs=fs)
            psd_dp = welch_stats(np.degrees(st[mov_st, 108]), fs=fs)
            psd_gr_p = welch_stats(gr_post[m_psd], fs=fs)
            psd_gr_g = welch_stats(gr_gt[m_psd], fs=fs)

            v_err_b = rec["v_b"] - v_gt_clean
            v_err_b[~in_gt] = np.nan

            def cum_slip(t0, t1):
                m = (t_rel[:-1] >= t0) & (t_rel[:-1] < t1)
                return [round(float(x), 3) for x in np.sum(db_e[m] - db_g[m], axis=0)] if m.any() else [0, 0, 0]

            runs[cfg].append({
                "rep": rep,
                "xy_all": round(xy_all, 4), "xy_mov": round(xy_mov, 4),
                "rpe_100m": round(rpe_100m, 4),
                "tilt_max": round(float(tilt_drift.max()), 3),
                "tilt_max_t": round(float(t_rel[np.argmax(tilt_drift)]), 2),
                "yaw_rms": round(float(np.sqrt(np.mean(dpsi ** 2))), 3),
                "yaw_end": round(float(dpsi[-1]), 3),
                "cf_xy": {
                    "orig": round(xy_all, 4),
                    "notilt": round(cf_xy(dP_notilt), 4),
                    "noyaw": round(cf_xy(dP_noyaw), 4),
                    "gt_body_est_R": round(cf_xy(dP_gtb_estR), 4),
                    "est_body_gt_R": round(cf_xy(dP_estb_gtR), 4),
                    "fix_122_136_body": round(cf_xy(dP_fix_122), 4),
                    "fix_80_120_body": round(cf_xy(dP_fix_80_120), 4),
                    "fix_80_136_body": round(cf_xy(dP_fix_80_136), 4),
                },
                "cf_rpe": {
                    "orig": round(rpe_100m, 4),
                    "fix_122_136_body": round(cf_rpe(dP_fix_122), 4),
                    "fix_80_136_body": round(cf_rpe(dP_fix_80_136), 4),
                    "gt_body_est_R": round(cf_rpe(dP_gtb_estR), 4),
                },
                "cum_slip_body": {
                    "80_120": cum_slip(80, 120),
                    "122_136": cum_slip(122, 136),
                    "total": cum_slip(0, 300),
                },
                "rpe_segs": rpe_segs,
                "psd": {
                    "drot_roll": strip_fp(psd_dr), "drot_pitch": strip_fp(psd_dp),
                    "gerr_post_roll": strip_fp(psd_gr_p), "gerr_gt_roll": strip_fp(psd_gr_g),
                },
            })
            plot_data[cfg].append({
                "t_rel": t_rel, "err_xy": err_xy, "tilt_drift": tilt_drift, "dpsi": dpsi,
                "t_st": t_st, "feats": st[:, 7], "gerr_post": gerr_post, "gerr_gt": gerr_gt,
                "v_err_b": v_err_b, "drot_deg": np.degrees(np.linalg.norm(st[:, 107:110], axis=1)),
                "psd_dr": psd_dr, "psd_gr_p": psd_gr_p, "psd_gr_g": psd_gr_g,
            })

    # Print Boreas extra counterfactual summary
    print("=== BOREAS EXTRA CF (3-rep mean) ===")
    for cfg in ["C0", "VAG_final"]:
        for k in ["orig", "notilt", "fix_122_136_body", "fix_80_120_body", "fix_80_136_body", "gt_body_est_R", "noyaw", "est_body_gt_R"]:
            v = np.mean([r["cf_xy"][k] for r in runs[cfg]])
            print(f"  {cfg:9s} XY {k:18s}: {v:.4f} m")
        for k in ["orig", "fix_122_136_body", "fix_80_136_body", "gt_body_est_R"]:
            v = np.mean([r["cf_rpe"][k] for r in runs[cfg]])
            print(f"  {cfg:9s} RPE {k:17s}: {v:.4f} m")

    return runs, plot_data


def run_ht2():
    seq_dir = pathlib.Path("/mnt/sata/datasets/odyssey/HighwayTunnel2")
    ht2_cal = json.loads((REPO / "outputs/final/ht2_eval_cal.json").read_text())
    dR_cal = np.array(ht2_cal["dR_cal"], dtype=np.float64)
    gt_t, p_gt, R_gt, p_lvl, R_lvl, _, _ = eo.load_gt_leveled(seq_dir, gt_fallback_dir=GT_FALLBACK_DIR)
    ti, gyr, acc = emk.load_m300_imu(seq_dir / "m300/imu.txt")
    lt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    gf = seq_dir / "refsys/lidar_poses_ref.txt"
    if not gf.exists():
        gf = GT_FALLBACK_DIR / "HighwayTunnel2_lidar_poses_ref.txt"
    P_ref = np.loadtxt(gf).reshape(-1, 3, 4)
    n_ref = min(len(lt), len(P_ref))
    lt, P_ref = lt[:n_ref], P_ref[:n_ref]

    runs = {}
    plot_data = {}
    for cfg in ["C0", "VAG_final"]:
        runs[cfg] = []
        plot_data[cfg] = []
        for rep in [1, 2, 3]:
            rd = REPO / f"outputs/final/HT2/{cfg}/rep{rep}"
            st = emk.load_states_clean(rd / "states.csv")
            rec = emk.reconstruct_scan_records(st, ti, gyr, acc)
            t_st = rec["t_end"] - gt_t[0]
            fs = 1.0 / float(np.median(np.diff(rec["t_end"])))
            u_true, _, v_gt_clean, has_vel_gt, in_gt, speed_gt, _ = emk.interp_gt_at_scans(
                rec["t_end"], gt_t, p_lvl, R_lvl, dR_cal
            )
            _, g_mat_post, _, valid_post = emk.compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], rec["v_b"], rec["has_vel"], W=7
            )
            _, g_mat_gt, _, valid_gt = emk.compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], v_gt_clean, has_vel_gt, W=7
            )
            m_both = valid_post & valid_gt & in_gt
            mov = speed_gt >= 0.5
            m_psd = m_both & mov

            dr_p, dp_p, _ = emk.horizontal_dir_error_deg(g_mat_post, u_true, m_both)
            dr_g, dp_g, _ = emk.horizontal_dir_error_deg(g_mat_gt, u_true, m_both)
            gr_post = np.full(len(st), np.nan); gr_post[m_both] = dr_p
            gp_post = np.full(len(st), np.nan); gp_post[m_both] = dp_p
            gr_gt = np.full(len(st), np.nan); gr_gt[m_both] = dr_g
            gp_gt = np.full(len(st), np.nan); gp_gt[m_both] = dp_g

            drot_r = np.degrees(st[:, 107])
            drot_p = np.degrees(st[:, 108])
            v_err_xy = np.hypot(rec["v_b"][:, 0] - v_gt_clean[:, 0], rec["v_b"][:, 1] - v_gt_clean[:, 1])
            v_err_xy[~in_gt] = np.nan

            # Trajectory tilt
            tum = np.loadtxt(rd / "trajectory.tum")
            ie, ig = eo.associate(tum[:, 0], gt_t, 0.06)
            Re = eo.quat_xyzw_to_R(tum[ie, 4:8]) @ dR_cal
            Rg = R_lvl[ig]
            t_rel = gt_t[ig] - gt_t[0]
            R_level_est = eo.align_vec_to_z(-st[0, 51:54])
            Re_lvl = np.einsum("ij,njk->nik", R_level_est, Re)
            R_t0 = Rg[0] @ Re_lvl[0].T
            Re_t0 = np.einsum("ij,njk->nik", R_t0, Re_lvl)
            tilt_drift = np.degrees(np.arccos(np.clip(np.sum(Rg[:, 2, :] * Re_t0[:, 2, :], axis=1), -1.0, 1.0)))

            # 100m RPE burst vs non-burst
            idx_o = np.clip(np.searchsorted(lt, tum[:, 0]), 1, n_ref - 1)
            idx_o = np.where(np.abs(lt[idx_o - 1] - tum[:, 0]) < np.abs(lt[idx_o] - tum[:, 0]), idx_o - 1, idx_o)
            ok_o = np.abs(lt[idx_o] - tum[:, 0]) < 0.02
            T_o, idx_o = tum[ok_o], idx_o[ok_o]
            E_o = np.array([H_mat(omr.q2R(t[4:8]) @ dR_cal, t[1:4]) for t in T_o])
            G_o = np.array([H_mat(P_ref[i, :, :3], P_ref[i, :, 3]) for i in idx_o])
            E_o = np.linalg.inv(E_o[0]) @ E_o
            G_o = np.linalg.inv(G_o[0]) @ G_o
            t_o = lt[idx_o] - lt[0]
            d_o = omr.dist(G_o)
            i = 0
            e_all, e_b1, e_b2, e_non = [], [], [], []
            while True:
                j = int(np.searchsorted(d_o, d_o[i] + 100.0))
                if j >= len(d_o):
                    break
                dE = np.linalg.inv(E_o[i]) @ E_o[j]
                dG = np.linalg.inv(G_o[i]) @ G_o[j]
                err = float(np.linalg.norm((np.linalg.inv(dG) @ dE)[:3, 3]))
                tm = 0.5 * (t_o[i] + t_o[j])
                e_all.append(err)
                if 510.0 <= tm <= 540.0:
                    e_b1.append(err)
                elif 720.0 <= tm <= 840.0:
                    e_b2.append(err)
                else:
                    e_non.append(err)
                i = j

            # 30s sliding window stats
            win30 = []
            for t0 in range(0, int(t_st[-1]) - 30, 30):
                t1 = t0 + 30
                mw = (t_st >= t0) & (t_st < t1)
                mwt = (t_rel >= t0) & (t_rel < t1)
                if mw.sum() < 200:
                    continue
                ws_r = welch_stats(drot_r[mw], fs=fs, nperseg=128)
                win30.append({
                    "t0": t0, "t1": t1,
                    "pct_1p5_3p0": ws_r["pct_1p5_3p0"], "pct_1p0_3p0": ws_r["pct_1p0_3p0"],
                    "band_p_1p5_3p0": ws_r["band_p_1p5_3p0"], "band_p_1p0_3p0": ws_r["band_p_1p0_3p0"],
                    "pk_f_hz": ws_r["pk_f_hz"],
                    "speed": round(float(np.nanmean(speed_gt[mw])), 2),
                    "feats": round(float(np.nanmedian(st[mw, 7])), 0),
                    "drot_r_abs": round(float(np.mean(np.abs(drot_r[mw]))), 5),
                    "tilt_max": round(float(np.max(tilt_drift[mwt])), 3) if mwt.any() else 0.0,
                    "v_err_xy": round(float(np.nanmean(v_err_xy[mw])), 4),
                })

            psd_dr = welch_stats(drot_r[mov], fs=fs)
            psd_dp = welch_stats(drot_p[mov], fs=fs)
            psd_gr_p = welch_stats(gr_post[m_psd], fs=fs)
            psd_gp_p = welch_stats(gp_post[m_psd], fs=fs)
            psd_gr_g = welch_stats(gr_gt[m_psd], fs=fs)
            psd_gp_g = welch_stats(gp_gt[m_psd], fs=fs)

            tot_bp = sum(w["band_p_1p5_3p0"] for w in win30)
            b1_share = sum(w["band_p_1p5_3p0"] for w in win30 if w["t0"] == 510) / tot_bp * 100.0
            b2_share = sum(w["band_p_1p5_3p0"] for w in win30 if 720 <= w["t0"] < 840) / tot_bp * 100.0

            runs[cfg].append({
                "rep": rep,
                "rpe_overall": round(float(np.sqrt(np.mean(np.square(e_all)))), 4),
                "rpe_non_burst": round(float(np.sqrt(np.mean(np.square(e_non)))), 4),
                "rpe_burst1_510_540": round(float(np.sqrt(np.mean(np.square(e_b1)))), 4),
                "rpe_burst2_720_840": round(float(np.sqrt(np.mean(np.square(e_b2)))), 4),
                "burst1_power_share_pct": round(b1_share, 2),
                "burst2_power_share_pct": round(b2_share, 2),
                "psd": {
                    "drot_roll": strip_fp(psd_dr), "drot_pitch": strip_fp(psd_dp),
                    "gerr_post_roll": strip_fp(psd_gr_p), "gerr_post_pitch": strip_fp(psd_gp_p),
                    "gerr_gt_roll": strip_fp(psd_gr_g), "gerr_gt_pitch": strip_fp(psd_gp_g),
                },
                "win30": win30,
            })
            if rep == 1:
                plot_data[cfg] = {
                    "t_st": t_st, "t_rel": t_rel, "speed_gt": speed_gt, "tilt_drift": tilt_drift,
                    "drot_r": drot_r, "v_err_xy": v_err_xy, "win30": win30,
                    "psd_dr": psd_dr, "psd_dp": psd_dp,
                    "psd_gr_p": psd_gr_p, "psd_gp_p": psd_gp_p,
                    "psd_gr_g": psd_gr_g, "psd_gp_g": psd_gp_g,
                }
    return runs, plot_data


def run_beltway1():
    seq_dir = pathlib.Path("/mnt/sata/datasets/odyssey/Beltway1")
    dR_cal, _ = eo.load_gt_cal("odyssey", seq="Beltway1")
    gt_t, p_gt, R_gt, p_lvl, R_lvl, _, _ = eo.load_gt_leveled(seq_dir, gt_fallback_dir=GT_FALLBACK_DIR)
    ti, gyr, acc = emk.load_m300_imu(seq_dir / "m300/imu.txt")

    runs = {}
    plot_data = {}
    for cfg in ["C0", "V7"]:
        runs[cfg] = []
        for rep in [1, 2, 3]:
            rd = REPO / f"outputs/vs4/{cfg}/rep{rep}"
            st = emk.load_states_clean(rd / "states.csv")
            rec = emk.reconstruct_scan_records(st, ti, gyr, acc)
            fs = 1.0 / float(np.median(np.diff(rec["t_end"])))
            u_true, _, v_gt_clean, has_vel_gt, in_gt, speed_gt, _ = emk.interp_gt_at_scans(
                rec["t_end"], gt_t, p_lvl, R_lvl, dR_cal
            )
            _, g_mat_post, _, valid_post = emk.compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], rec["v_b"], rec["has_vel"], W=7
            )
            _, g_mat_gt, _, valid_gt = emk.compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], v_gt_clean, has_vel_gt, W=7
            )
            m_psd = valid_post & valid_gt & in_gt & (speed_gt >= 0.5)
            mov = speed_gt >= 0.5
            dr_p, dp_p, th_p = emk.horizontal_dir_error_deg(g_mat_post, u_true, m_psd)
            dr_g, dp_g, th_g = emk.horizontal_dir_error_deg(g_mat_gt, u_true, m_psd)

            psd_dr = welch_stats(np.degrees(st[mov, 107]), fs=fs)
            psd_dp = welch_stats(np.degrees(st[mov, 108]), fs=fs)
            psd_gr_p = welch_stats(dr_p, fs=fs)
            psd_gp_p = welch_stats(dp_p, fs=fs)
            psd_gr_g = welch_stats(dr_g, fs=fs)
            psd_gp_g = welch_stats(dp_g, fs=fs)

            ev = json.loads((rd / "eval.json").read_text())
            off = json.loads((rd / "official_metrics.json").read_text())
            runs[cfg].append({
                "rep": rep,
                "xy_all": ev["yaw4dof_xy_rmse_m"], "rpe_100m": off["rpe_100m_m"],
                "tilt_max": ev["tilt_drift_max_deg"], "tilt_rms": ev["tilt_drift_rms_deg"],
                "gerr_post_med": round(float(np.median(th_p)), 3),
                "gerr_gt_med": round(float(np.median(th_g)), 3),
                "psd": {
                    "drot_roll": strip_fp(psd_dr), "drot_pitch": strip_fp(psd_dp),
                    "gerr_post_roll": strip_fp(psd_gr_p), "gerr_post_pitch": strip_fp(psd_gp_p),
                    "gerr_gt_roll": strip_fp(psd_gr_g), "gerr_gt_pitch": strip_fp(psd_gp_g),
                },
            })
            if rep == 1:
                plot_data[cfg] = {
                    "psd_dr": psd_dr, "psd_gr_p": psd_gr_p, "psd_gr_g": psd_gr_g,
                }
    return runs, plot_data


def make_figures(bor_runs, bor_pd, ht2_runs, ht2_pd, bw1_pd):
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3})

    # === FIG 1: Boreas_tunnel XY & RPE Diagnosis ===
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.5))

    # (a) 100 m RPE per segment
    ax = axes[0, 0]
    n_seg = len(bor_runs["VAG_final"][0]["rpe_segs"])
    x_seg = np.arange(n_seg)
    c0_rpe = [np.sqrt(np.mean([bor_runs["C0"][k]["rpe_segs"][s]["rpe_3d"]**2 for k in range(3)])) for s in range(n_seg)]
    vg_rpe = [np.sqrt(np.mean([bor_runs["VAG_final"][k]["rpe_segs"][s]["rpe_3d"]**2 for k in range(3)])) for s in range(n_seg)]
    ax.bar(x_seg - 0.18, c0_rpe, width=0.35, label="C0 (3-rep RMS)", color="#4c78a8")
    ax.bar(x_seg + 0.18, vg_rpe, width=0.35, label="VAG-final (3-rep RMS)", color="#e45756")
    ax.annotate("Seg 14 (122.5-128.1s)\n1.014 vs 0.087 m\n(+78.8% of dRPE^2)",
                xy=(14.18, 1.014), xytext=(8.2, 0.85),
                arrowprops=dict(arrowstyle="->", color="black"), fontsize=8,
                bbox=dict(boxstyle="round,pad=0.3", fc="#fff3cd", ec="#e45756"))
    ax.set_xlabel("100 m Segment Index (0..18)")
    ax.set_ylabel("100 m RPE (m)")
    ax.set_title("(a) Boreas_tunnel: Per-Segment 100 m RPE")
    ax.legend(loc="upper left")

    # (b) Spike zoom 118-138s (VAG rep3)
    ax = axes[0, 1]
    s3 = bor_pd["VAG_final"][2]
    m_st = (s3["t_st"] >= 118) & (s3["t_st"] <= 138)
    m_tr = (s3["t_rel"] >= 118) & (s3["t_rel"] <= 138)
    ax.plot(s3["t_st"][m_st], s3["gerr_post"][m_st], label="g_meas err (post-vel, W=7)", color="#e45756", lw=1.4)
    ax.plot(s3["t_st"][m_st], s3["gerr_gt"][m_st], label="g_meas err (GT-vel, W=7)", color="#54a24b", lw=1.4)
    ax.plot(s3["t_rel"][m_tr], s3["tilt_drift"][m_tr], label="State tilt_drift (deg)", color="#4c78a8", lw=1.6)
    ax2 = ax.twinx()
    ax2.plot(s3["t_st"][m_st], s3["feats"][m_st] / 1000.0, "--", color="gray", lw=1.1, label="Eff. features (k)")
    ax2.set_ylabel("Effective Features (x1000)", color="gray")
    ax.set_xlabel("Time t (s)")
    ax.set_ylabel("Angle Error (deg)")
    ax.set_title("(b) Spike Zoom 118-138 s (VAG rep3): g_meas Leads Tilt")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=7.5)

    # (c) Body-frame velocity slip in 118-138s (C0 vs VAG rep3)
    ax = axes[1, 0]
    c3 = bor_pd["C0"][2]
    mc_st = (c3["t_st"] >= 118) & (c3["t_st"] <= 138)
    ax.plot(s3["t_st"][m_st], s3["v_err_b"][m_st, 0], label="VAG dv_x (fwd)", color="#e45756", lw=1.3)
    ax.plot(s3["t_st"][m_st], s3["v_err_b"][m_st, 1], label="VAG dv_y (lat)", color="#f58518", lw=1.3)
    ax.plot(c3["t_st"][mc_st], c3["v_err_b"][mc_st, 0], "--", label="C0 dv_x", color="#4c78a8", lw=1.1)
    ax.plot(c3["t_st"][mc_st], c3["v_err_b"][mc_st, 1], ":", label="C0 dv_y", color="#72b7b2", lw=1.1)
    ax.axvspan(122.5, 128.1, color="#f8d7da", alpha=0.4, label="Seg 14 (122.5-128.1s)")
    ax.set_xlabel("Time t (s)")
    ax.set_ylabel("Body-Frame Velocity Error (m/s)")
    ax.set_title("(c) Local Horizontal Velocity Slip During Spike")
    ax.legend(loc="lower right", fontsize=7.5)

    # (d) Counterfactuals for XY and RPE (3-rep mean)
    ax = axes[1, 1]
    labels = ["Orig", "NoTilt", "Fix 122-136\n(body)", "Fix 80-136\n(body)", "GT_body\n+Est_R", "NoYaw"]
    keys = ["orig", "notilt", "fix_122_136_body", "fix_80_136_body", "gt_body_est_R", "noyaw"]
    c0_xy_cf = [np.mean([r["cf_xy"][k] for r in bor_runs["C0"]]) for k in keys]
    vg_xy_cf = [np.mean([r["cf_xy"][k] for r in bor_runs["VAG_final"]]) for k in keys]
    x = np.arange(len(labels))
    ax.bar(x - 0.18, c0_xy_cf, width=0.35, label="C0 4-DoF XY", color="#4c78a8")
    ax.bar(x + 0.18, vg_xy_cf, width=0.35, label="VAG-final 4-DoF XY", color="#e45756")
    for xi, v in zip(x + 0.18, vg_xy_cf):
        ax.text(xi, v + 0.03, f"{v:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("4-DoF XY RMSE (m)")
    ax.set_title("(d) Counterfactual Attribution of 4-DoF XY (3-rep mean)")
    ax.legend(loc="upper right")

    fig.tight_layout()
    fig.savefig(OUT_TD / "fig1_boreas_xy_rpe_diag.png", dpi=150)
    plt.close(fig)

    # === FIG 2: HT2 Roll 1.5-3.0 Hz Oscillation ===
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.5))
    v1 = ht2_pd["VAG_final"]
    c1 = ht2_pd["C0"]

    # (a) PSD of drot_roll & drot_pitch
    ax = axes[0, 0]
    ax.semilogy(v1["psd_dr"]["f"], v1["psd_dr"]["P"], label="VAG drot_roll (pk 1.52 Hz)", color="#e45756", lw=1.6)
    ax.semilogy(v1["psd_dp"]["f"], v1["psd_dp"]["P"], label="VAG drot_pitch", color="#f58518", lw=1.3)
    ax.semilogy(c1["psd_dr"]["f"], c1["psd_dr"]["P"], "--", label="C0 drot_roll", color="#4c78a8", lw=1.2)
    ax.axvspan(1.5, 3.0, color="#ffe5b4", alpha=0.35, label="1.5-3.0 Hz band")
    ax.set_xlim(0.1, 4.8)
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("Welch PSD (deg^2/Hz)")
    ax.set_title("(a) HT2 Attitude Update PSD: Roll-Only Peak at ~1.52 Hz")
    ax.legend(loc="upper right", fontsize=8)

    # (b) PSD of offline g_meas error (post-vel vs GT-vel, roll vs pitch)
    ax = axes[0, 1]
    ax.semilogy(v1["psd_gr_p"]["f"], v1["psd_gr_p"]["P"], label="VAG gErr_post Roll (53.3% in 1.5-3Hz)", color="#e45756", lw=1.6)
    ax.semilogy(v1["psd_gp_p"]["f"], v1["psd_gp_p"]["P"], label="VAG gErr_post Pitch (18.2%)", color="#f58518", lw=1.3)
    ax.semilogy(v1["psd_gr_g"]["f"], v1["psd_gr_g"]["P"], "--", label="GT-vel gErr Roll (15.3%, NO peak)", color="#54a24b", lw=1.4)
    ax.semilogy(v1["psd_gp_g"]["f"], v1["psd_gp_g"]["P"], ":", label="GT-vel gErr Pitch (12.7%)", color="#4c78a8", lw=1.2)
    ax.axvspan(1.5, 3.0, color="#ffe5b4", alpha=0.35)
    ax.set_xlim(0.1, 4.8)
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("Welch PSD (deg^2/Hz)")
    ax.set_title("(b) HT2 Offline g_meas Error PSD (Matched Kernel W=7)")
    ax.legend(loc="upper right", fontsize=7.5)

    # (c) 30s window roll power & tilt_max across 0-870s
    ax = axes[1, 0]
    w30 = v1["win30"]
    tc = [0.5 * (w["t0"] + w["t1"]) for w in w30]
    p15 = [w["band_p_1p5_3p0"] * 1e3 for w in w30]
    p10 = [w["band_p_1p0_3p0"] * 1e3 for w in w30]
    ax.bar(tc, p10, width=26, color="#f58518", alpha=0.45, label="Roll power 1.0-3.0 Hz (x1e-3)")
    ax.bar(tc, p15, width=26, color="#e45756", alpha=0.85, label="Roll power 1.5-3.0 Hz (x1e-3)")
    ax2 = ax.twinx()
    ax2.plot(tc, [w["tilt_max"] for w in w30], "k-o", ms=3, lw=1.1, label="Window tilt_max (deg)")
    ax2.set_ylabel("tilt_max (deg)")
    ax.set_xlabel("Time t (s)")
    ax.set_ylabel("Roll Update Band Power (x1e-3 deg^2)")
    ax.set_title("(c) HT2 Localization: 93.5% Power in 510-540s & 720-840s")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.5)

    # (d) HT2 100m RPE & v_err_xy in bursts vs non-burst
    ax = axes[1, 1]
    cats = ["Overall", "Non-burst", "Burst 1\n(510-540s)", "Burst 2\n(720-840s)"]
    c0_rpes = [
        np.mean([r["rpe_overall"] for r in ht2_runs["C0"]]),
        np.mean([r["rpe_non_burst"] for r in ht2_runs["C0"]]),
        np.mean([r["rpe_burst1_510_540"] for r in ht2_runs["C0"]]),
        np.mean([r["rpe_burst2_720_840"] for r in ht2_runs["C0"]]),
    ]
    vg_rpes = [
        np.mean([r["rpe_overall"] for r in ht2_runs["VAG_final"]]),
        np.mean([r["rpe_non_burst"] for r in ht2_runs["VAG_final"]]),
        np.mean([r["rpe_burst1_510_540"] for r in ht2_runs["VAG_final"]]),
        np.mean([r["rpe_burst2_720_840"] for r in ht2_runs["VAG_final"]]),
    ]
    x = np.arange(len(cats))
    ax.bar(x - 0.18, c0_rpes, width=0.35, label="C0 100m RPE", color="#4c78a8")
    ax.bar(x + 0.18, vg_rpes, width=0.35, label="VAG-final 100m RPE", color="#e45756")
    for xi, v in zip(x + 0.18, vg_rpes):
        ax.text(xi, v + 0.008, f"{v:.3f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylabel("100 m RPE (m)")
    ax.set_title("(d) HT2 100 m RPE: Local Rise in Bursts, Still < C0")
    ax.legend(loc="upper right")

    fig.tight_layout()
    fig.savefig(OUT_TD / "fig2_ht2_roll_oscillation.png", dpi=150)
    plt.close(fig)

    # === FIG 3: Dev (Beltway1 VS-4 V7) vs Test (HT2 & Boreas) Consistency ===
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    panels = [
        ("Beltway1 (Dev, VS-4 V7)", bw1_pd["C0"], bw1_pd["V7"]),
        ("HT2 (Test, VAG-final)", ht2_pd["C0"], ht2_pd["VAG_final"]),
        ("Boreas_tunnel (Test, VAG-final)", bor_pd["C0"][0], bor_pd["VAG_final"][0]),
    ]
    for ax, (title, pc0, pvag) in zip(axes, panels):
        ax.semilogy(pvag["psd_dr"]["f"], pvag["psd_dr"]["P"], label="VAG drot_roll", color="#e45756", lw=1.6)
        ax.semilogy(pc0["psd_dr"]["f"], pc0["psd_dr"]["P"], "--", label="C0 drot_roll", color="#4c78a8", lw=1.2)
        ax.axvspan(1.5, 3.0, color="#ffe5b4", alpha=0.35, label="1.5-3.0 Hz")
        ax.axvline(1.5, color="gray", ls=":", lw=0.9)
        ax.set_xlim(0.1, 4.8)
        ax.set_ylim(1e-6, 1e-1)
        ax.set_xlabel("Frequency (Hz)")
        ax.set_title(title)
        ax.legend(loc="upper right", fontsize=7.5)
    axes[0].set_ylabel("Roll Update Welch PSD (deg^2/Hz)")
    fig.tight_layout()
    fig.savefig(OUT_TD / "fig3_dev_vs_test_consistency.png", dpi=150)
    plt.close(fig)


def main():
    bor_runs, bor_pd = run_boreas()
    ht2_runs, ht2_pd = run_ht2()
    bw1_runs, bw1_pd = run_beltway1()
    make_figures(bor_runs, bor_pd, ht2_runs, ht2_pd, bw1_pd)

    out = {
        "host": "9950x",
        "scope": "Read-only diagnosis of frozen outputs/final/{Boreas_tunnel,HT2} and outputs/vs4/{C0,V7}",
        "boreas_tunnel": bor_runs,
        "ht2": ht2_runs,
        "beltway1_vs4": bw1_runs,
    }
    (OUT_TD / "td_results.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("WROTE outputs/td/td_results.json and 3 figures.")


if __name__ == "__main__":
    main()
