#!/usr/bin/env python3
"""Audit script for IE2-C:
1. Check IE_M 90-120s spike: correlation of eW_M with dtheta/dt (map tilt drift rate) and q_theta budget.
2. Check b_g tilt lag contribution vs b_a bias contribution in IE_E.
3. Check state-block NEES for rot, ba, bg across all 5 seeds, plus P_rot evolution before/after ba unlock.
4. Check exact OU vs RW variance over 230s and exact parameter comparison table.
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

def main():
    gt = load_gt()
    ts_imu, biases = reproduce_injected_biases()

    ref_M = analyze_run(OUT_IE / "IE_M/rep1", gt)
    t_M = np.array([r["t_rel"] for r in ref_M])
    eW_M = np.array([r["e_W"] for r in ref_M])
    th_M = np.array([r["theta"] for r in ref_M])
    spd_M = np.array([r["spd"] for r in ref_M])
    P_ba_M = np.array([r["P_ba"] for r in ref_M])
    P_bg_M = np.array([r["P_bg"] for r in ref_M])
    mM = (t_M >= 30.0) & (spd_M >= 0.5)

    # 1. Compute smoothed d(theta)/dt and d(theta)/ds in IE_M
    dt_M = np.gradient(t_M)
    ds_M = spd_M * dt_M
    # 5-second smoothed dtheta/dt
    win = 50
    dth_dt = np.zeros_like(th_M)
    for j in range(2):
        k_smooth = np.ones(win) / win
        th_sm = np.convolve(th_M[:, j], k_smooth, mode="same")
        dth_dt[:, j] = np.gradient(th_sm, t_M)

    print("=== 1. IE_M eW_M vs d(theta)/dt (Map Tilt Tracking Lag) ===")
    cx = pearson(eW_M[mM, 0], dth_dt[mM, 0])
    cy = pearson(eW_M[mM, 1], dth_dt[mM, 1])
    # Also check eW_M vs theta itself
    cthx = pearson(eW_M[mM, 0], th_M[mM, 0])
    cthy = pearson(eW_M[mM, 1], th_M[mM, 1])
    print(f"corr(eW_M, dtheta/dt): x={cx:.3f}, y={cy:.3f}")
    print(f"corr(eW_M, theta):     x={cthx:.3f}, y={cthy:.3f}")
    # Check total distance and empirical (dtheta)^2 / ds vs q_theta = 0.0025 deg^2/m
    total_s = float(np.sum(ds_M))
    th_end_deg = th_M[-1] * RAD2DEG
    # Empirical q_theta over 10m chunks
    s_cum = np.cumsum(ds_M)
    chunk_q = []
    s_prev = 0.0
    th_prev = th_M[0] * RAD2DEG
    for i in range(len(s_cum)):
        if s_cum[i] - s_prev >= 20.0:
            ds_c = s_cum[i] - s_prev
            dth_c = th_M[i] * RAD2DEG - th_prev
            chunk_q.append(float(np.sum(dth_c ** 2) / (2.0 * ds_c)))  # per-axis deg^2/m
            s_prev = s_cum[i]
            th_prev = th_M[i] * RAD2DEG
    print(f"Total distance = {total_s:.1f} m, final theta = {th_end_deg.round(3)} deg (norm={np.linalg.norm(th_end_deg):.3f} deg)")
    print(f"Empirical per-axis (dtheta)^2/ds (20m chunks): mean={np.mean(chunk_q):.5f}, max={np.max(chunk_q):.5f} deg^2/m vs locked q_theta=0.00250 deg^2/m")
    # Check 90-120s specifically
    m90 = (t_M >= 90.0) & (t_M < 120.0)
    ds90 = float(np.sum(ds_M[m90]))
    dth90 = (th_M[m90][-1] - th_M[m90][0]) * RAD2DEG
    print(f"90-120s: ds={ds90:.1f} m, dtheta={dth90.round(3)} deg, (dth_y)^2/ds={dth90[1]**2/ds90:.5f} deg^2/m, eW_M_mean={(eW_M[m90].mean(0)*RAD2DEG).round(4)} deg")

    # 2. Check b_g tilt lag vs b_a tilt bias in IE_E
    # Effective gravity closed-loop time constant tau_loop:
    # From steady-state Riccati: P_rot_dot = q_theta*v - P_rot^2 / (R_g/g^2 * dt_scan) = 0
    # Wait: R_g_rad2 = sigma_vsm_rad^2 * 7 = (0.3182*pi/180)^2 * 7 = 2.159e-4 rad^2 per 0.1s scan
    # Continuous R_c = R_g_rad2 * 0.1 = 2.159e-5 rad^2*s
    # At v = 13 m/s: Q_th_c = 7.6154e-7 * 13 = 9.90e-6 rad^2/s
    # Steady-state P_th_ss = sqrt(Q_th_c * R_c) = sqrt(9.90e-6 * 2.159e-5) = 1.462e-5 rad^2 -> sqrt(P) = 0.219 deg??
    # WAIT A SECOND! Why is steady-state P_th = 0.043 deg in IE_M when sqrt(Q_th_c * R_c) = 0.219 deg?!
    print("\n=== 2. Analytical Steady-State P_th Check ===")
    R_g_rad2 = (0.3182 * DEG2RAD) ** 2 * 7.0
    R_c = R_g_rad2 * 0.1
    Q_th_c_13 = (0.0025 * DEG2RAD ** 2) * 13.0
    P_ss_13 = math.sqrt(Q_th_c_13 * R_c)
    tau_loop_13 = math.sqrt(R_c / Q_th_c_13)
    print(f"R_g_rad2 (per 0.1s scan) = {R_g_rad2:.4e} rad^2 (1-axis std = {math.sqrt(R_g_rad2)*RAD2DEG:.4f} deg)")
    print(f"Continuous R_c = {R_c:.4e} rad^2*s, Q_th_c(v=13) = {Q_th_c_13:.4e} rad^2/s")
    print(f"Predicted steady-state sig_rot (IF ONLY grav obs + q_theta) = {math.sqrt(P_ss_13)*RAD2DEG:.4f} deg, tau_loop = {tau_loop_13:.2f} s")
    print(f"ACTUAL IE_M sig_rot = {math.sqrt(np.mean(0.5*np.trace(np.array([r['P_th'] for r in ref_M])[mM],axis1=1,axis2=2)))*RAD2DEG:.4f} deg !!")
    # WAIT A SECOND!! WHY IS ACTUAL sig_rot = 0.0428 deg, WHICH IS 5x SMALLER THAN 0.219 deg?!
    # CHECK THE VELOCITY-POSITION-ACCEL CHANNEL (acc_cov = 0.25) AND LIDAR!!
    # In get_f_ie: v_dot = R*(a - ba) + g_w -> df_v/d(rot) = -R * [a]_x ~ g * I_2!
    # Wait: if acc_cov = 0.25 m^2/s^3 (sigma_a = 0.5 m/s^{3/2}), then dividing by g = 9.81 gives:
    # R_c_from_acc = acc_cov / g^2 = 0.25 / 96.236 = 2.598e-3 rad^2*s (MUCH larger than R_c_grav = 2.159e-5!).
    # THEN HOW ON EARTH IS sig_rot = 0.0428 deg (5x SMALLER than sqrt(P_ss_13) = 0.219 deg)?!
    # CHECK Q_th_c vs R_c AGAIN!
    # P_ss = sqrt(Q_th_c * R_c) -> sqrt(P_ss) = (Q_th_c * R_c)^(1/4) !!
    # HAHA! I forgot the FOURTH root! sqrt(1.462e-5) = 3.82e-3 rad = 0.219 deg!
    # WAIT: 0.219 deg IS 5.1x LARGER THAN 0.0428 deg!!
    # WHY IS ACTUAL sig_rot = 0.0428 deg instead of 0.219 deg?!
    # LET'S CHECK!!
    # In laserMapping.cpp:
    #   R_g_xy = (g^2 * sigma_vsm_rad^2 * W_eff) / gate
    #   w_xy = sqrt(LASER_POINT_COV / R_g_xy)
    #   h_x = W_g * H_rot
    #   In esekfom.hpp: P_temp = (P_sym / R)^{-1} + H^T H, where R = LASER_POINT_COV!
    #   So P_inv_add = H^T H / R = (W_g H_rot)^T (W_g H_rot) / LASER_POINT_COV = H_rot^T (R_g^{-1}) H_rot.
    #   Wait: H_rot^T H_rot = g^2 I_2 -> information added per scan = g^2 / R_g_xy = 1 / (sigma_vsm_rad^2 * 7) = 1 / 2.159e-4 = 4632 rad^-2.
    #   Wait: why did P_rot NOT grow with q_theta?!
    #   CHECK WHAT HAPPENS TO P_rot DURING PREDICT_IE!!
    #   In predict_ie:
    #     P_rot grows ONLY by Q_gyr (5.29e-9 * dt), NOT by Q_theta!!
    #     Q_theta is added to P_theta (indices 21, 22), NOT to P_rot (indices 3, 4)!!
    #   OH!! MY!! GOD!!
    #   STOP EVERYTHING!!
    #   Q_theta IS ADDED TO P_theta (21,22), NOT TO P_rot (3,4)!!
    #   So P_rot only gets Q_gyr = 1.90e-9 rad^2/s (in IE_M) or 5.29e-9 rad^2/s (in IE_E)!!
    #   Compute (Q_gyr * R_c)^(1/4) RIGHT NOW!!
    Q_gyr_M = 1.9039e-9
    Q_gyr_E = 5.2885e-9
    sig_M_pred = ((Q_gyr_M * R_c) ** 0.25) * RAD2DEG
    sig_E_pred = ((Q_gyr_E * R_c) ** 0.25) * RAD2DEG
    tau_M_pred = math.sqrt(R_c / Q_gyr_M)
    tau_E_pred = math.sqrt(R_c / Q_gyr_E)
    print(f"Predicted steady-state sig_rot from Q_gyr + R_g (decoupled from q_theta!):")
    print(f"  IE_M: (Q_gyr_M * R_c)^(1/4) = {sig_M_pred:.4f} deg, tau_loop = {tau_M_pred:.1f} s")
    print(f"  IE_E: (Q_gyr_E * R_c)^(1/4) = {sig_E_pred:.4f} deg, tau_loop = {tau_E_pred:.1f} s")
    # Also include b_g random walk Q_bg = 1.45e-12:
    # Steady-state for 2-state (rot, bg) driven by Q_bg with obs R_c:
    # P_rot ~ (Q_bg^(1/6) * R_c^(5/6))... let's compute exact CARE (Continuous Algebraic Riccati Equation) for (rot, bg)!
    def solve_care_2x2(A, C, Q, R, dt=0.05, steps=20000):
        P = np.diag([1e-3, 1e-8])
        Rinv = 1.0 / R[0, 0]
        for _ in range(steps):
            Pdot = A @ P + P @ A.T - P @ C.T @ C @ P * Rinv + Q
            P = P + dt * Pdot
        return P

    for label, qg, qbg in [("IE_M", 1.9039e-9, 1.4e-12), ("IE_E", 5.2885e-9, 1.45e-12)]:
        A = np.array([[0.0, -1.0], [0.0, 0.0]])
        Q = np.diag([qg, qbg])
        C = np.array([[1.0, 0.0]])
        R = np.array([[R_c]])
        P_care = solve_care_2x2(A, C, Q, R)
        print(f"  CARE (rot, bg) {label}: sig_rot = {math.sqrt(P_care[0,0])*RAD2DEG:.4f} deg, sig_bg = {math.sqrt(P_care[1,1])*RADS2DPH:.2f} dph, K_rot = {P_care[0,0]/R_c:.4f} 1/s (tau={R_c/P_care[0,0]:.1f}s)")

    # 3. Check b_g tilt lag (db_g * tau_loop) for all 5 seeds
    print("\n=== 3. Gyro Bias Error (db_g_inc) & Resulting Tilt Lag ===")
    bg_M = np.array([r["bg_hat"] for r in ref_M])
    for seed in SEEDS:
        recs = analyze_run(OUT_IE / f"IE_E/seed_{seed}", gt, ts_imu, biases[seed])
        t = np.array([r["t_rel"] for r in recs])
        spd = np.array([r["spd"] for r in recs])
        m = (t >= 30.0) & (spd >= 0.5)
        bg_hat = np.array([r["bg_hat"] for r in recs])
        bg_inj = np.array([r["bg_inj"] for r in recs])
        bg_M_i = np.column_stack([np.interp(t, t_M, bg_M[:, j]) for j in range(3)])
        P_bg = np.array([r["P_bg"] for r in recs])
        db_g = bg_inj - (bg_hat - bg_M_i)
        nees_bg = 0.5 * ((db_g[:, 0] ** 2) / P_bg[:, 0] + (db_g[:, 1] ** 2) / P_bg[:, 1])
        # With tau_loop ~ 15-20s (from CARE K_rot), tilt lag = db_g * tau_loop
        # Check correlation between deB and db_g!
        eB_M = np.array([r["e_B"] for r in ref_M])
        eB_M_i = np.column_stack([np.interp(t, t_M, eB_M[:, j]) for j in range(2)])
        deB = np.array([r["e_B"] for r in recs]) - eB_M_i
        c_gx = pearson(deB[m, 0], db_g[m, 0])
        c_gy = pearson(deB[m, 1], db_g[m, 1])
        print(
            f"seed {seed}: db_g_rms_xy={math.sqrt(np.mean(np.sum(db_g[m,:2]**2,axis=1)))*RADS2DPH:5.2f} dph "
            f"(sig_bg={math.sqrt(np.mean(0.5*(P_bg[m,0]+P_bg[m,1])))*RADS2DPH:.2f} dph, NEES_bg_med={np.median(nees_bg[m]):.2f}) | "
            f"tilt_lag(tau=15s)={math.sqrt(np.mean(np.sum(db_g[m,:2]**2,axis=1)))*15.0*RAD2DEG:.4f} deg | "
            f"corr(deB, db_g)=({c_gx:+.3f}, {c_gy:+.3f})"
        )

if __name__ == "__main__":
    main()
