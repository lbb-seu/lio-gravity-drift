#!/usr/bin/env python3
"""Read-only diagnostic of HT2 VAG_final roll 1.5-3.0 Hz oscillation (53.6% vs C0 27.4%)."""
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

SEQ_DIR = pathlib.Path("/mnt/sata/datasets/odyssey/HighwayTunnel2")
GT_FALLBACK_DIR = pathlib.Path("/workspace/work/paper-odyssey/gt_reconstructed")
OUT_FINAL = REPO / "outputs/final/HT2"
HT2_CAL_JSON = REPO / "outputs/final/ht2_eval_cal.json"


def welch_band(x, fs=10.0, nperseg=256):
    if len(x) < nperseg:
        # fallback single window
        n = len(x)
        w = np.hanning(n)
        X = np.fft.rfft((x - np.mean(x)) * w)
        P = (np.abs(X) ** 2) / (np.sum(w * w) * fs)
        P[1:-1] *= 2.0
        f = np.fft.rfftfreq(n, 1.0 / fs)
    else:
        f, P = emk.welch_psd_onesided(x, nperseg=nperseg, fs=fs)
    tot = f > 0.05
    band = (f >= 1.5) & (f <= 3.0)
    tot_p = float(np.sum(P[tot]))
    band_p = float(np.sum(P[band]))
    pct = 100.0 * band_p / tot_p if tot_p > 0 else 0.0
    pk_f = float(f[tot][np.argmax(P[tot])]) if tot.any() else 0.0
    pk_band_f = float(f[band][np.argmax(P[band])]) if band.any() else 0.0
    return {"pct": pct, "band_p": band_p, "tot_p": tot_p, "pk_f": pk_f, "pk_band_f": pk_band_f, "f": f, "P": P}


def analyze_ht2_run(cfg, rep, gt_data, imu_data, dR_cal):
    rd = OUT_FINAL / cfg / f"rep{rep}"
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = gt_data
    ti, gyr, acc = imu_data

    st = emk.load_states_clean(rd / "states.csv")
    rec = emk.reconstruct_scan_records(st, ti, gyr, acc)
    t_st = rec["t_end"] - gt_t[0]
    dt = float(np.median(np.diff(rec["t_end"])))
    fs = 1.0 / dt

    # GT at scan times (using HT2 frozen dR_cal!)
    u_true, v_gt_b, v_gt_clean, has_vel_gt, in_gt, speed_gt, _ = emk.interp_gt_at_scans(
        rec["t_end"], gt_t, p_lvl, R_lvl, dR_cal
    )

    # Trajectory alignment for tilt & local XY/RPE
    tum = np.loadtxt(rd / "trajectory.tum")
    ie, ig = eo.associate(tum[:, 0], gt_t, 0.06)
    pe = tum[ie, 1:4]
    Re = eo.quat_xyzw_to_R(tum[ie, 4:8]) @ dR_cal
    pg = p_lvl[ig]
    Rg = R_lvl[ig]
    t_rel = gt_t[ig] - gt_t[0]

    g_init = st[0, 51:54]
    R_level_est = eo.align_vec_to_z(-g_init)
    pe_lvl = (R_level_est @ pe.T).T
    Re_lvl = np.einsum("ij,njk->nik", R_level_est, Re)
    A, ta, _ = eo.align_yaw_xyz(pe_lvl, pg)
    pe_4dof = (A @ pe_lvl.T).T + ta
    R_t0 = Rg[0] @ Re_lvl[0].T
    Re_t0 = np.einsum("ij,njk->nik", R_t0, Re_lvl)
    tilt_drift = np.degrees(np.arccos(np.clip(np.sum(Rg[:, 2, :] * Re_t0[:, 2, :], axis=1), -1.0, 1.0)))
    err_xy = np.hypot((pe_4dof - pg)[:, 0], (pe_4dof - pg)[:, 1])

    # Local body-frame horizontal odometry error rate (|dv_xy| in body frame)
    v_err_xy = np.hypot(rec["v_b"][:, 0] - v_gt_clean[:, 0], rec["v_b"][:, 1] - v_gt_clean[:, 1])
    v_err_xy[~in_gt] = np.nan

    # Per-scan attitude updates (deg)
    drot_r = np.degrees(st[:, 107])
    drot_p = np.degrees(st[:, 108])
    drot_y = np.degrees(st[:, 109])
    feats = st[:, 7]
    yaw_rate = np.degrees(np.abs(rec["w_b"][:, 2]))

    # Offline gravity observation replay (Matched Kernel W=7)
    _, g_mat_post, _, valid_post = emk.compute_observations(
        rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], rec["v_b"], rec["has_vel"], W=7
    )
    _, g_mat_gt, _, valid_gt = emk.compute_observations(
        rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], v_gt_clean, has_vel_gt, W=7
    )
    m_both = valid_post & valid_gt & in_gt
    gr_post = np.full(len(st), np.nan)
    gp_post = np.full(len(st), np.nan)
    gr_gt = np.full(len(st), np.nan)
    gp_gt = np.full(len(st), np.nan)
    dr_p, dp_p, _ = emk.horizontal_dir_error_deg(g_mat_post, u_true, m_both)
    dr_g, dp_g, _ = emk.horizontal_dir_error_deg(g_mat_gt, u_true, m_both)
    gr_post[m_both] = dr_p
    gp_post[m_both] = dp_p
    gr_gt[m_both] = dr_g
    gp_gt[m_both] = dp_g

    # Global PSDs (moving frames, matching judge_vs1)
    mov = speed_gt >= 0.5
    m_psd = m_both & mov

    psd_summary = {
        "drot_roll": welch_band(drot_r[mov], fs=fs),
        "drot_pitch": welch_band(drot_p[mov], fs=fs),
        "gerr_post_roll": welch_band(gr_post[m_psd], fs=fs),
        "gerr_post_pitch": welch_band(gp_post[m_psd], fs=fs),
        "gerr_gt_roll": welch_band(gr_gt[m_psd], fs=fs),
        "gerr_gt_pitch": welch_band(gp_gt[m_psd], fs=fs),
        "imu_acc_x": welch_band(rec["f_b"][mov, 0], fs=fs),
        "imu_acc_y": welch_band(rec["f_b"][mov, 1], fs=fs),
        "imu_gyr_x": welch_band(np.degrees(rec["w_b"][mov, 0]), fs=fs),
        "imu_gyr_y": welch_band(np.degrees(rec["w_b"][mov, 1]), fs=fs),
    }

    return {
        "cfg": cfg, "rep": rep, "fs": fs, "t_st": t_st, "t_rel": t_rel,
        "speed_gt": speed_gt, "feats": feats, "yaw_rate": yaw_rate,
        "drot_r": drot_r, "drot_p": drot_p, "drot_y": drot_y,
        "gr_post": gr_post, "gp_post": gp_post, "gr_gt": gr_gt, "gp_gt": gp_gt,
        "tilt_drift": tilt_drift, "err_xy": err_xy, "v_err_xy": v_err_xy,
        "m_both": m_both, "mov": mov,
        "psd": {k: {kk: vv for kk, vv in v.items() if kk not in ("f", "P")} for k, v in psd_summary.items()},
    }


def main():
    ht2_cal = json.loads(HT2_CAL_JSON.read_text())
    dR_cal = np.array(ht2_cal["dR_cal"], dtype=np.float64)
    gt_data = eo.load_gt_leveled(SEQ_DIR, gt_fallback_dir=GT_FALLBACK_DIR)
    imu_data = emk.load_m300_imu(SEQ_DIR / "m300/imu.txt")

    res = {}
    for cfg in ["C0", "VAG_final"]:
        res[cfg] = [analyze_ht2_run(cfg, rep, gt_data, imu_data, dR_cal) for rep in [1, 2, 3]]

    print("=== HT2 GLOBAL WELCH PSD SUMMARY (mean across 3 reps) ===")
    for cfg in ["C0", "VAG_final"]:
        print(f"--- {cfg} ---")
        for key in ["drot_roll", "drot_pitch", "gerr_post_roll", "gerr_post_pitch",
                    "gerr_gt_roll", "gerr_gt_pitch", "imu_acc_x", "imu_acc_y", "imu_gyr_x", "imu_gyr_y"]:
            pcts = [r["psd"][key]["pct"] for r in res[cfg]]
            pks = [r["psd"][key]["pk_f"] for r in res[cfg]]
            pkbs = [r["psd"][key]["pk_band_f"] for r in res[cfg]]
            bps = [r["psd"][key]["band_p"] for r in res[cfg]]
            print(
                f"  {key:16s}: 1.5-3Hz={np.mean(pcts):5.2f}% ({pcts[0]:.1f},{pcts[1]:.1f},{pcts[2]:.1f}) | "
                f"band_P={np.mean(bps):.5f} | pk_all={np.mean(pks):.2f}Hz | pk_band={np.mean(pkbs):.2f}Hz"
            )

    print("\n=== HT2 60s SEGMENT BREAKDOWN (VAG_final rep1 vs C0 rep1) ===")
    v1 = res["VAG_final"][0]
    c1 = res["C0"][0]
    t_max = float(v1["t_st"][-1])
    print("  t_bin   | spd  | feats(V) | V_R%  C_R% | V_R_P(1e-4) | V_P%  | |dr_r| | tilt_V(rms/max) | vErrXY(C/V) | gErrP_R%/P% | gErrG_R%/P%")
    seg_rows = []
    for t0 in range(0, int(t_max), 60):
        t1 = t0 + 60
        mv = (v1["t_st"] >= t0) & (v1["t_st"] < t1)
        mc = (c1["t_st"] >= t0) & (c1["t_st"] < t1)
        mvt = (v1["t_rel"] >= t0) & (v1["t_rel"] < t1)
        if mv.sum() < 150 or mc.sum() < 150:
            continue
        vr = welch_band(v1["drot_r"][mv], fs=v1["fs"], nperseg=128)
        cr = welch_band(c1["drot_r"][mc], fs=c1["fs"], nperseg=128)
        vp = welch_band(v1["drot_p"][mv], fs=v1["fs"], nperseg=128)
        mv_b = mv & v1["m_both"]
        gr_p = welch_band(v1["gr_post"][mv_b], fs=v1["fs"], nperseg=128)
        gp_p = welch_band(v1["gp_post"][mv_b], fs=v1["fs"], nperseg=128)
        gr_g = welch_band(v1["gr_gt"][mv_b], fs=v1["fs"], nperseg=128)
        gp_g = welch_band(v1["gp_gt"][mv_b], fs=v1["fs"], nperseg=128)

        spd = float(np.nanmean(v1["speed_gt"][mv]))
        fts = float(np.nanmedian(v1["feats"][mv]))
        drr = float(np.mean(np.abs(v1["drot_r"][mv])))
        t_rms = float(np.sqrt(np.mean(v1["tilt_drift"][mvt] ** 2)))
        t_mx = float(np.max(v1["tilt_drift"][mvt]))
        vec = float(np.nanmean(c1["v_err_xy"][mc]))
        vev = float(np.nanmean(v1["v_err_xy"][mv]))
        seg_rows.append((t0, t1, spd, fts, vr["pct"], vr["band_p"], drr, t_rms, t_mx, vev))
        print(
            f"{t0:3d}-{t1:3d}s | {spd:4.1f} | {fts:8.0f} | {vr['pct']:4.1f} {cr['pct']:5.1f} | {vr['band_p']*1e4:11.3f} | "
            f"{vp['pct']:5.1f} | {drr:6.4f} | {t_rms:5.2f} / {t_mx:5.2f}   | {vec:.3f}/{vev:.3f} | "
            f"{gr_p['pct']:4.1f}/{gp_p['pct']:4.1f}   | {gr_g['pct']:4.1f}/{gp_g['pct']:4.1f}"
        )

    # Correlations across 30s windows on VAG_final rep1
    print("\n=== CORRELATIONS ACROSS 30s WINDOWS (VAG_final rep1) ===")
    w_spd, w_fts, w_rpct, w_rpow, w_drr, w_trms, w_tmax, w_vxy, w_gyr = [], [], [], [], [], [], [], [], []
    for t0 in range(0, int(t_max) - 30, 30):
        t1 = t0 + 30
        mv = (v1["t_st"] >= t0) & (v1["t_st"] < t1)
        mvt = (v1["t_rel"] >= t0) & (v1["t_rel"] < t1)
        if mv.sum() < 200:
            continue
        vr = welch_band(v1["drot_r"][mv], fs=v1["fs"], nperseg=128)
        w_spd.append(float(np.nanmean(v1["speed_gt"][mv])))
        w_fts.append(float(np.nanmedian(v1["feats"][mv])))
        w_rpct.append(vr["pct"])
        w_rpow.append(vr["band_p"])
        w_drr.append(float(np.mean(np.abs(v1["drot_r"][mv]))))
        w_trms.append(float(np.sqrt(np.mean(v1["tilt_drift"][mvt] ** 2))))
        w_tmax.append(float(np.max(v1["tilt_drift"][mvt])))
        w_vxy.append(float(np.nanmean(v1["v_err_xy"][mv])))
        w_gyr.append(float(np.nanmean(v1["yaw_rate"][mv])))
    arrs = {
        "speed": np.array(w_spd), "feats": np.array(w_fts), "drot_r_abs": np.array(w_drr),
        "tilt_rms": np.array(w_trms), "tilt_max": np.array(w_tmax), "v_err_xy": np.array(w_vxy),
        "yaw_rate": np.array(w_gyr),
    }
    rpct_a = np.array(w_rpct)
    rpow_a = np.array(w_rpow)
    for name, a in arrs.items():
        r1 = float(np.corrcoef(rpct_a, a)[0, 1])
        r2 = float(np.corrcoef(rpow_a, a)[0, 1])
        print(f"  corr with {name:10s}: roll_1.5_3Hz_pct r={r1:+.3f} | roll_1.5_3Hz_power r={r2:+.3f}")

    # Find top 30s windows by roll 1.5-3Hz power
    order = np.argsort(rpow_a)[::-1]
    print("\n=== TOP 8 30s WINDOWS BY ROLL 1.5-3Hz POWER (VAG_final rep1) ===")
    tot_rpow = float(np.sum(rpow_a))
    for rank in range(min(8, len(order))):
        idx = int(order[rank])
        t0 = idx * 30
        print(
            f"  #{rank+1}: {t0:3d}-{t0+30:3d}s | share={rpow_a[idx]/tot_rpow*100:5.1f}% | "
            f"roll%={rpct_a[idx]:5.1f}% | spd={w_spd[idx]:4.1f} m/s | feats={w_fts[idx]:5.0f} | "
            f"|dr_r|={w_drr[idx]:.4f} deg | tilt_rms/max={w_trms[idx]:.2f}/{w_tmax[idx]:.2f} deg | vErrXY={w_vxy[idx]:.3f} m/s"
        )


if __name__ == "__main__":
    main()
