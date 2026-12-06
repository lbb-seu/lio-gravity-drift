#!/usr/bin/env python3
"""Deep-dive diagnosis for IE2-C:
1. IE_M baseline (native m300 ba_hat, bg_hat, e_W, e_B, theta, P).
2. Differential analysis: IE_E(seed) - IE_M_mean for e_W, e_B, ba_hat, bg_hat, theta.
3. Exact error attribution: ba_err (true vs est, accounting for m300 native), bg_err, theta, yaw/heading coupling.
4. Covariance evolution P_rot, P_ba, P_bg, P_theta, and anisotropy of P_th vs e_W.
5. Seed 11 & 44 vs 22, 33, 55: bias direction, magnitude, OU drift, heading distribution.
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
    SEEDS, OUT_IE, OUT_DIR, load_gt, reproduce_injected_biases, analyze_run, pearson, spearman
)

def main():
    gt = load_gt()
    ts_imu, biases = reproduce_injected_biases()

    # Load IE_M rep1..3
    m_runs = [analyze_run(OUT_IE / f"IE_M/rep{r}", gt) for r in (1, 2, 3)]
    # Use rep1 as reference timeline (check lengths)
    print("IE_M lengths:", [len(x) for x in m_runs])
    ref_M = m_runs[0]
    t_M = np.array([r["t_rel"] for r in ref_M])
    ba_M = np.array([r["ba_hat"] for r in ref_M])
    bg_M = np.array([r["bg_hat"] for r in ref_M])
    eW_M = np.array([r["e_W"] for r in ref_M])
    eB_M = np.array([r["e_B"] for r in ref_M])
    th_M = np.array([r["theta"] for r in ref_M])
    spd_M = np.array([r["spd"] for r in ref_M])
    wz_M = np.array([r["wz"] for r in ref_M])
    yaw_M = np.array([r["yaw_gt"] for r in ref_M])
    m_judge_M = (t_M >= 30.0) & (spd_M >= 0.5)

    print("\n=== 1. IE_M Baseline (rep1) ===")
    print(f"ba_hat mean (t>=30, moving) [mg]: {(ba_M[m_judge_M].mean(0)*MPS2_TO_MG).round(3)}")
    print(f"ba_hat std  (t>=30, moving) [mg]: {(ba_M[m_judge_M].std(0)*MPS2_TO_MG).round(3)}")
    print(f"e_W mean [deg]: {(eW_M[m_judge_M].mean(0)*RAD2DEG).round(4)}, std: {(eW_M[m_judge_M].std(0)*RAD2DEG).round(4)}")
    print(f"e_B mean [deg]: {(eB_M[m_judge_M].mean(0)*RAD2DEG).round(4)}, std: {(eB_M[m_judge_M].std(0)*RAD2DEG).round(4)}")
    print(f"theta final [deg]: {(th_M[-1]*RAD2DEG).round(3)}")
    print("IE_M time windows:")
    for a, b in [(5,30),(30,60),(60,90),(90,120),(120,150),(150,180),(180,250)]:
        mw = (t_M >= a) & (t_M < b) & (spd_M >= 0.5)
        if np.any(mw):
            nees_w = np.array([ref_M[i]["nees"] for i in np.where(mw)[0]])
            print(
                f"  {a:3d}-{b:3d}s n={mw.sum():3d} NEES={np.median(nees_w):5.2f} "
                f"eW_mean={(eW_M[mw].mean(0)*RAD2DEG).round(3)} eB_mean={(eB_M[mw].mean(0)*RAD2DEG).round(3)} "
                f"ba_hat={(ba_M[mw,:2].mean(0)*MPS2_TO_MG).round(2)}mg th={(th_M[mw].mean(0)*RAD2DEG).round(2)}deg "
                f"yaw_mean={math.degrees(np.arctan2(np.mean(np.sin(yaw_M[mw])), np.mean(np.cos(yaw_M[mw])))):6.1f}deg"
            )

    # Beltway1 trajectory / heading profile
    print("\n=== 2. Beltway1 Heading & Kinematics Profile ===")
    for a, b in [(0,30),(30,60),(60,90),(90,120),(120,150),(150,180),(180,250)]:
        mw = (t_M >= a) & (t_M < b)
        if np.any(mw):
            dyaw = np.degrees(np.unwrap(yaw_M[mw])[-1] - np.unwrap(yaw_M[mw])[0])
            yaw_deg = np.degrees(yaw_M[mw])
            stat_frac = np.mean(spd_M[mw] < 0.5)
            turn_frac = np.mean(np.abs(wz_M[mw]) >= 0.05)
            print(
                f"  {a:3d}-{b:3d}s spd_mean={spd_M[mw].mean():4.1f}m/s stat={stat_frac*100:4.1f}% "
                f"turn={turn_frac*100:4.1f}% yaw_start={yaw_deg[0]:6.1f} yaw_end={yaw_deg[-1]:6.1f} "
                f"dyaw_net={dyaw:+6.1f}deg"
            )

    # Load all IE_E seeds and compare against IE_M!
    print("\n=== 3. Differential Analysis: IE_E(seed) vs IE_M (accounting for m300 native bias) ===")
    summary_deep = {}
    for seed in SEEDS:
        recs = analyze_run(OUT_IE / f"IE_E/seed_{seed}", gt, ts_imu, biases[seed])
        t = np.array([r["t_rel"] for r in recs])
        spd = np.array([r["spd"] for r in recs])
        m = (t >= 30.0) & (spd >= 0.5)

        # Interpolate IE_M baseline onto seed's t_rel
        ba_M_i = np.column_stack([np.interp(t, t_M, ba_M[:, j]) for j in range(3)])
        bg_M_i = np.column_stack([np.interp(t, t_M, bg_M[:, j]) for j in range(3)])
        eW_M_i = np.column_stack([np.interp(t, t_M, eW_M[:, j]) for j in range(2)])
        eB_M_i = np.column_stack([np.interp(t, t_M, eB_M[:, j]) for j in range(2)])
        th_M_i = np.column_stack([np.interp(t, t_M, th_M[:, j]) for j in range(2)])

        ba_hat = np.array([r["ba_hat"] for r in recs])
        ba_inj = np.array([r["ba_inj"] for r in recs])
        bg_hat = np.array([r["bg_hat"] for r in recs])
        bg_inj = np.array([r["bg_inj"] for r in recs])
        eW = np.array([r["e_W"] for r in recs])
        eB = np.array([r["e_B"] for r in recs])
        th = np.array([r["theta"] for r in recs])
        nees = np.array([r["nees"] for r in recs])
        P_ba = np.array([r["P_ba"] for r in recs])
        P_bg = np.array([r["P_bg"] for r in recs])
        P_th = np.array([r["P_th"] for r in recs])
        S = np.array([r["S"] for r in recs])

        # True incremental error relative to IE_M:
        # db_a_true = (ba_M + ba_inj) - ba_hat = ba_inj - (ba_hat - ba_M)
        db_a_inc = ba_inj - (ba_hat - ba_M_i)
        db_g_inc = bg_inj - (bg_hat - bg_M_i)
        deW = eW - eW_M_i
        deB = eB - eB_M_i
        dth = th - th_M_i

        # Compute predicted deW from db_a_inc:
        # Need R_est for each frame
        eW_from_ba_inc = np.zeros_like(eW)
        for i, r in enumerate(recs):
            # Reconstruct R_est rotation in xy from yaw_est
            cy, sy = math.cos(r["yaw_est"]), math.sin(r["yaw_est"])
            R2 = np.array([[cy, -sy], [sy, cy]])
            db_W = R2 @ db_a_inc[i, :2]
            eW_from_ba_inc[i] = np.array([-db_W[1] / G_ACC, db_W[0] / G_ACC])

        # Compare deW vs eW_from_ba_inc
        res_deW = deW - eW_from_ba_inc
        var_deW = np.mean(np.sum(deW[m] ** 2, axis=1))
        var_res_deW = np.mean(np.sum(res_deW[m] ** 2, axis=1))
        r2_inc = 1.0 - var_res_deW / max(var_deW, 1e-18)
        cx = pearson(deW[m, 0], eW_from_ba_inc[m, 0])
        cy_c = pearson(deW[m, 1], eW_from_ba_inc[m, 1])

        # Also check total eW vs eW_from_ba_inc (does ba_inc explain total eW?)
        eW_minus_ba_inc = eW - eW_from_ba_inc
        nees_minus_ba_inc = np.array([0.5 * float(eW_minus_ba_inc[i] @ np.linalg.solve(S[i], eW_minus_ba_inc[i])) for i in range(len(recs))])

        # Check NEES of db_a_inc itself!
        nees_ba_inc = 0.5 * ((db_a_inc[:, 0] ** 2) / P_ba[:, 0] + (db_a_inc[:, 1] ** 2) / P_ba[:, 1])

        # Check anisotropy of P_th and alignment of eW with P_th eigenvectors
        eig_ratios = []
        proj_major = []
        proj_minor = []
        for i in np.where(m)[0]:
            vals, vecs = np.linalg.eigh(P_th[i])
            eig_ratios.append(math.sqrt(vals[1] / max(vals[0], 1e-18)))
            proj_minor.append(float(np.dot(eW[i], vecs[:, 0])))
            proj_major.append(float(np.dot(eW[i], vecs[:, 1])))

        # Check b_a_tot(t) stats for this seed
        ba_inj_t0 = biases[seed]["b_a_tot"][0, :2] * MPS2_TO_MG
        ba_inj_mean = ba_inj[m, :2].mean(0) * MPS2_TO_MG
        ba_inj_end = ba_inj[-1, :2] * MPS2_TO_MG
        ba_inj_drift = (ba_inj[-1, :2] - ba_inj[0, :2]) * MPS2_TO_MG
        bg_inj_const = biases[seed]["b_g_const"] * RADS2DPH
        bg_inj_t0 = biases[seed]["b_g_tot"][0] * RADS2DPH
        bg_inj_mean = bg_inj[m].mean(0) * RADS2DPH

        print(f"\n--- Seed {seed} (NEES_med={np.median(nees[m]):.3f}, NEES_after_sub_ba_inc={np.median(nees_minus_ba_inc[m]):.3f}) ---")
        print(f"  ba_const: az={biases[seed]['az_deg']:.1f}deg, val={(biases[seed]['b_a_const'][:2]*MPS2_TO_MG).round(2)} mg")
        print(f"  ba_inj:   t0={ba_inj_t0.round(2)}, mean={ba_inj_mean.round(2)} (norm={np.linalg.norm(ba_inj_mean):.2f}mg), end={ba_inj_end.round(2)}, drift(end-t0)={ba_inj_drift.round(2)} mg")
        print(f"  db_a_inc (ba_inj - (ba_hat-ba_M)): mean={(db_a_inc[m,:2].mean(0)*MPS2_TO_MG).round(2)}mg, RMS={math.sqrt(np.mean(np.sum(db_a_inc[m,:2]**2,axis=1)))*MPS2_TO_MG:.2f}mg, sig_ba={math.sqrt(np.mean(0.5*(P_ba[m,0]+P_ba[m,1])))*MPS2_TO_MG:.2f}mg, NEES_ba_inc={np.median(nees_ba_inc[m]):.2f}")
        print(f"  deW (IE_E - IE_M) RMS={math.sqrt(var_deW)*RAD2DEG:.4f}deg | eW_from_ba_inc RMS={math.sqrt(np.mean(np.sum(eW_from_ba_inc[m]**2,axis=1)))*RAD2DEG:.4f}deg | res RMS={math.sqrt(var_res_deW)*RAD2DEG:.4f}deg")
        print(f"  corr(deW, eW_from_ba_inc)=({cx:.3f}, {cy_c:.3f}) | R2_inc={r2_inc:.3f}")
        print(f"  bg_inj: const={bg_inj_const.round(2)}, t0={bg_inj_t0.round(2)}, mean={bg_inj_mean.round(2)} dph")
        print(f"  db_g_inc (bg_inj - (bg_hat-bg_M)): mean={(db_g_inc[m,:2].mean(0)*RADS2DPH).round(2)}dph, RMS={math.sqrt(np.mean(np.sum(db_g_inc[m,:2]**2,axis=1)))*RADS2DPH:.2f}dph, sig_bg={math.sqrt(np.mean(0.5*(P_bg[m,0]+P_bg[m,1])))*RADS2DPH:.2f}dph")
        print(f"  dtheta (IE_E - IE_M) RMS={math.sqrt(np.mean(np.sum(dth[m]**2,axis=1)))*RAD2DEG:.3f}deg, final={(dth[-1]*RAD2DEG).round(3)}deg")
        print(f"  P_th anisotropy (sig_max/sig_min)={np.mean(eig_ratios):.2f}, eW_rms on minor/major=({np.sqrt(np.mean(np.array(proj_minor)**2))*RAD2DEG:.4f}, {np.sqrt(np.mean(np.array(proj_major)**2))*RAD2DEG:.4f})deg")

        # Per-window differential table
        for a, b in [(5,30),(30,60),(60,90),(90,120),(120,150),(180,250)]:
            mw = (t >= a) & (t < b) & (spd >= 0.5)
            if np.any(mw):
                print(
                    f"    {a:3d}-{b:3d}s NEES={np.median(nees[mw]):5.2f}->no_ba={np.median(nees_minus_ba_inc[mw]):5.2f} "
                    f"db_a_inc={(db_a_inc[mw,:2].mean(0)*MPS2_TO_MG).round(2)}mg "
                    f"db_g_inc={(db_g_inc[mw,:2].mean(0)*RADS2DPH).round(1)}dph "
                    f"deB={(deB[mw].mean(0)*RAD2DEG).round(3)}deg dth={(dth[mw].mean(0)*RAD2DEG).round(2)}deg"
                )

        summary_deep[str(seed)] = {
            "nees_med": round(float(np.median(nees[m])), 4),
            "nees_after_sub_ba_inc_med": round(float(np.median(nees_minus_ba_inc[m])), 4),
            "db_a_inc_rms_mg": round(float(math.sqrt(np.mean(np.sum(db_a_inc[m,:2]**2,axis=1)))*MPS2_TO_MG), 3),
            "nees_ba_inc_med": round(float(np.median(nees_ba_inc[m])), 3),
            "r2_inc": round(float(r2_inc), 3),
            "corr_deW_ba_inc": [round(float(cx), 3), round(float(cy_c), 3)],
            "db_g_inc_rms_dph": round(float(math.sqrt(np.mean(np.sum(db_g_inc[m,:2]**2,axis=1)))*RADS2DPH), 2),
        }

    (OUT_DIR / "diag_deep.json").write_text(json.dumps(summary_deep, indent=2) + "\n")

if __name__ == "__main__":
    main()
