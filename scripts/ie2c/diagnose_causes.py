#!/usr/bin/env python3
"""Targeted root-cause diagnosis for IE2-C:
1. Constructive/destructive interference between IE_M baseline error eW_M and IE_E ba-induced error eW_ba_inc.
2. Autocorrelation & effective sample size of gravity observation error (z_k - R_true^T(-g_w) - b_a_true) vs W=7.
3. P_rot vs P_theta vs P_ba evolution from t=0..250s (especially ba_freeze [0,5s] and unlock at 5s).
4. Gyro bias init error (bg_init vs bg_inj_0) and tilt lag contribution from db_g.
5. Heading distribution & alignment with injected b_a direction across seeds 11,22,33,44,55.
"""
import csv
import json
import math
import os
import pathlib
import sys

os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np

sys.path.insert(0, "/project/scripts/ie2c")
from diagnose_nees import (
    G_ACC, DEG2RAD, RAD2DEG, DPH2RADS, RADS2DPH, MPS2_TO_MG,
    SEEDS, OUT_IE, OUT_DIR, load_gt, reproduce_injected_biases, analyze_run, pearson
)
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import quat_xyzw_to_R


def autocorr_times(x: np.ndarray, max_lag: int = 100, dt: float = 0.1) -> dict:
    """Compute autocorrelation function and integral correlation time (in scans and seconds)."""
    xc = x - np.mean(x)
    v = np.var(xc)
    if v < 1e-18:
        return {"lag1": 0.0, "lag7": 0.0, "lag20": 0.0, "tau_int_scans": 1.0, "tau_int_s": dt}
    n = len(xc)
    acf = np.array([np.dot(xc[:n - k], xc[k:]) / ((n - k) * v) for k in range(max_lag + 1)])
    # Integral time: 1 + 2 * sum_{k=1}^{K} acf[k] up to first zero crossing
    tau_scans = 1.0
    for k in range(1, max_lag + 1):
        if acf[k] <= 0:
            break
        tau_scans += 2.0 * acf[k]
    return {
        "lag1": round(float(acf[1]), 3),
        "lag7": round(float(acf[7]), 3),
        "lag15": round(float(acf[15]), 3),
        "lag30": round(float(acf[30]), 3),
        "tau_int_scans": round(float(tau_scans), 2),
        "tau_int_s": round(float(tau_scans * dt), 2),
    }


def main():
    gt = load_gt()
    ts_imu, biases = reproduce_injected_biases()

    ref_M = analyze_run(OUT_IE / "IE_M/rep1", gt)
    t_M = np.array([r["t_rel"] for r in ref_M])
    eW_M = np.array([r["e_W"] for r in ref_M])
    ba_M = np.array([r["ba_hat"] for r in ref_M])
    bg_M = np.array([r["bg_hat"] for r in ref_M])
    th_M = np.array([r["theta"] for r in ref_M])
    Pth_M = np.array([r["P_th"] for r in ref_M])
    Ptheta_M = np.array([r["P_theta"] for r in ref_M])
    spd_M = np.array([r["spd"] for r in ref_M])
    mM = (t_M >= 30.0) & (spd_M >= 0.5)

    # 1. Check P_rot vs P_theta and gravity observation true error in IE_M
    print("=== 1. IE_M Covariance & Gravity Observation Error Analysis ===")
    rows_M = list(csv.DictReader(open(OUT_IE / "IE_M/rep1/ie_diag.csv")))
    # Check true gravity observation error: z_k - R_true^T * [0, 0, g]
    # Note: R_true (body->W) = R_lvl @ dR_cal.T  (since R_est @ dR_cal ≈ R_lvl -> R_est ≈ R_lvl @ dR_cal.T)
    from eval_odyssey import associate
    t_d = np.array([float(r["t_end"]) for r in rows_M])
    ie, ig = associate(t_d, gt["gt_t"], 0.05)
    dR_cal = gt["dR_cal"]
    R_lvl = gt["R_lvl"]
    g_obs_err_B = []
    g_obs_err_W = []
    innov_pre_M = []
    t_g = []
    for i_e, i_g in zip(ie, ig):
        t_rel = float(gt["gt_t"][i_g] - gt["t0"])
        if t_rel < 30.0 or (42.9 <= t_rel <= 44.9) or gt["speed_gt"][i_g] < 0.5:
            continue
        r = rows_M[i_e]
        if int(r["ready"]) == 0 or float(r["gate"]) < 0.1:
            continue
        z_k = np.array([float(r["z_gx"]), float(r["z_gy"]), float(r["z_gz"])])
        R_true = R_lvl[i_g] @ dR_cal.T
        z_true = R_true.T @ np.array([0.0, 0.0, G_ACC])
        err_B = z_k - z_true
        err_W = R_true @ err_B
        g_obs_err_B.append(err_B)
        g_obs_err_W.append(err_W)
        innov_pre_M.append([float(r["innov_pre_x"]), float(r["innov_pre_y"]), float(r["innov_pre_z"])])
        t_g.append(t_rel)
    g_obs_err_B = np.array(g_obs_err_B)
    g_obs_err_W = np.array(g_obs_err_W)
    innov_pre_M = np.array(innov_pre_M)
    print(f"IE_M true grav obs err B (n={len(g_obs_err_B)}): mean={(g_obs_err_B.mean(0)*MPS2_TO_MG).round(2)} mg, std={(g_obs_err_B.std(0)*MPS2_TO_MG).round(2)} mg (std m/s2={g_obs_err_B.std(0).round(4)})")
    print(f"IE_M true grav obs err W: mean={(g_obs_err_W.mean(0)*MPS2_TO_MG).round(2)} mg (=mean tilt {(g_obs_err_W.mean(0)[:2]/G_ACC*RAD2DEG).round(4)} deg), std={(g_obs_err_W.std(0)*MPS2_TO_MG).round(2)} mg")
    print(f"IE_M grav obs err B autocorr X: {autocorr_times(g_obs_err_B[:,0])}")
    print(f"IE_M grav obs err B autocorr Y: {autocorr_times(g_obs_err_B[:,1])}")
    print(f"IE_M grav obs err W autocorr X: {autocorr_times(g_obs_err_W[:,0])}")
    print(f"IE_M grav obs err W autocorr Y: {autocorr_times(g_obs_err_W[:,1])}")
    print(f"IE_M innov_pre autocorr X: {autocorr_times(innov_pre_M[:,0])}")
    print(f"IE_M innov_pre autocorr Y: {autocorr_times(innov_pre_M[:,1])}")
    print(f"IE_M P_rot vs P_theta (t>=30, moving): sig_rot={np.sqrt(np.mean(0.5*np.trace(Pth_M[mM],axis1=1,axis2=2)))*RAD2DEG:.4f} deg, sig_theta={np.sqrt(np.mean(0.5*(Ptheta_M[mM,0]+Ptheta_M[mM,1])))*RAD2DEG:.4f} deg")

    # 2. Check t=0..30s evolution for Seed 11 (ba_freeze & unlock)
    print("\n=== 2. Early-Time Evolution (t=0..40s) for IE_E Seed 11 ===")
    rows_11 = list(csv.DictReader(open(OUT_IE / "IE_E/seed_11/ie_diag.csv")))
    for k in [0, 5, 10, 20, 45, 48, 49, 50, 51, 55, 70, 100, 150, 200, 300, 400]:
        if k < len(rows_11):
            r = rows_11[k]
            s_rot = math.sqrt(0.5 * (float(r["P_3"]) + float(r["P_4"]))) * RAD2DEG
            s_th = math.sqrt(0.5 * (float(r["P_21"]) + float(r["P_22"]))) * RAD2DEG
            s_ba = math.sqrt(0.5 * (float(r["P_18"]) + float(r["P_19"]))) * MPS2_TO_MG
            s_bg = math.sqrt(0.5 * (float(r["P_15"]) + float(r["P_16"]))) * RADS2DPH
            ba = [float(r["b_ax"]) * MPS2_TO_MG, float(r["b_ay"]) * MPS2_TO_MG]
            th = [float(r["theta_x"]) * RAD2DEG, float(r["theta_y"]) * RAD2DEG]
            print(
                f"  k={k:3d} t={float(r['elapsed_s']):5.2f}s frz={r['ba_frozen']} rdy={r['ready']} "
                f"sig_rot={s_rot:.4f}deg sig_th={s_th:.4f}deg sig_ba={s_ba:.3f}mg sig_bg={s_bg:.1f}dph "
                f"ba=[{ba[0]:5.2f},{ba[1]:5.2f}]mg th=[{th[0]:5.2f},{th[1]:5.2f}]deg"
            )

    # 3. Constructive vs Destructive interference & Gyro Bias Init across ALL 5 seeds
    print("\n=== 3. Constructive/Destructive Interference (eW_M vs deW) & Gyro Bias Init ===")
    out_causes = {}
    for seed in SEEDS:
        recs = analyze_run(OUT_IE / f"IE_E/seed_{seed}", gt, ts_imu, biases[seed])
        t = np.array([r["t_rel"] for r in recs])
        spd = np.array([r["spd"] for r in recs])
        m = (t >= 30.0) & (spd >= 0.5)

        eW = np.array([r["e_W"] for r in recs])
        eW_M_i = np.column_stack([np.interp(t, t_M, eW_M[:, j]) for j in range(2)])
        deW = eW - eW_M_i

        # Decompose ||eW||^2 = ||eW_M||^2 + ||deW||^2 + 2 <eW_M, deW>
        E_tot = float(np.mean(np.sum(eW[m] ** 2, axis=1))) * (RAD2DEG ** 2)
        E_M = float(np.mean(np.sum(eW_M_i[m] ** 2, axis=1))) * (RAD2DEG ** 2)
        E_d = float(np.mean(np.sum(deW[m] ** 2, axis=1))) * (RAD2DEG ** 2)
        E_cross = 2.0 * float(np.mean(np.sum(eW_M_i[m] * deW[m], axis=1))) * (RAD2DEG ** 2)
        cos_ang = float(np.mean(np.sum(eW_M_i[m] * deW[m], axis=1))) / math.sqrt(max(E_M * E_d, 1e-18) / (RAD2DEG ** 4))

        # Also check bg_hat[0] vs bg_M[0] + bg_inj[0]
        bg_hat_0 = recs[0]["bg_hat_0"]
        bg_M_0 = ref_M[0]["bg_hat_0"]
        bg_inj_0 = biases[seed]["b_g_tot"][0]
        bg_init_err = (bg_hat_0 - bg_M_0 - bg_inj_0) * RADS2DPH

        # Check mean eW and mean deW in deg
        eW_mean = eW[m].mean(0) * RAD2DEG
        deW_mean = deW[m].mean(0) * RAD2DEG

        # Check ba_inj(t) variance & max excursion during t in [30, 230]
        ba_inj = np.array([r["ba_inj"] for r in recs])
        ba_hat = np.array([r["ba_hat"] for r in recs])
        ba_M_i = np.column_stack([np.interp(t, t_M, ba_M[:, j]) for j in range(3)])
        db_a_inc = ba_inj - (ba_hat - ba_M_i)

        # Compute gravity obs error autocorr for this seed too
        innov_pre = np.array([r["innov_pre"] for r in recs])
        ac_in = autocorr_times(innov_pre[m, 0])

        print(
            f"seed {seed}: ||eW||^2={E_tot:.5f} = ||eW_M||^2({E_M:.5f}) + ||deW||^2({E_d:.5f}) + 2<eW_M,deW>({E_cross:+.5f}) [cos={cos_ang:+.3f}] | "
            f"eW_mean={eW_mean.round(3)} deW_mean={deW_mean.round(3)} deg | bg_init_err_xy={bg_init_err[:2].round(1)} dph | innov_tau={ac_in['tau_int_s']}s"
        )
        out_causes[str(seed)] = {
            "E_tot_deg2": round(E_tot, 6),
            "E_M_deg2": round(E_M, 6),
            "E_deW_deg2": round(E_d, 6),
            "E_cross_deg2": round(E_cross, 6),
            "cos_eWM_deW": round(cos_ang, 3),
            "eW_mean_deg": [round(float(x), 4) for x in eW_mean],
            "deW_mean_deg": [round(float(x), 4) for x in deW_mean],
            "bg_init_err_dph": [round(float(x), 2) for x in bg_init_err],
            "innov_pre_tau_s": ac_in["tau_int_s"],
        }

    # 4. Check Beltway1 heading distribution weighted by moving frames (t>=30s)
    print("\n=== 4. Beltway1 Heading Distribution (t>=30s, moving) ===")
    yaw_deg = np.degrees(np.array([r["yaw_gt"] for r in ref_M]))[mM]
    bins = np.arange(-180, 181, 45)
    hist, _ = np.histogram(yaw_deg, bins=bins)
    for b0, b1, c in zip(bins[:-1], bins[1:], hist):
        print(f"  yaw [{b0:+4d}, {b1:+4d}) deg: {c:4d} frames ({c/len(yaw_deg)*100:5.1f}%)")
    # Mean cos/sin of heading (resultant vector length R_bar)
    R_bar = math.hypot(float(np.mean(np.cos(np.radians(yaw_deg)))), float(np.mean(np.sin(np.radians(yaw_deg)))))
    mean_yaw = math.degrees(math.atan2(float(np.mean(np.sin(np.radians(yaw_deg)))), float(np.mean(np.cos(np.radians(yaw_deg))))))
    print(f"  Circular mean yaw = {mean_yaw:.1f} deg, resultant length R_bar = {R_bar:.3f}")

    (OUT_DIR / "diag_causes.json").write_text(json.dumps(out_causes, indent=2) + "\n")

if __name__ == "__main__":
    main()
