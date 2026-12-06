#!/usr/bin/env python3
"""IE3S-D Part 6: Sub-mechanism verification:
1) Beltway1-E (s11, dynamic start) cross-check of sig_bg(x,y,z) between IE2_E and IE3S_E.
2) Check P_min_eig in IE3S_PG/rep1/ie_diag.csv (no numerical PSD breakdown).
3) Corrected world-frame gyro-bias drift integration -int(R_W @ dbg)_xy dt vs delta(dTheta_xy).
4) Sub-mechanism check in 11-state EKF: A1_B1 with bg-prior pinned to 5.5 dph (or theta frozen [1,5]s only)
   to prove unconverged P_bg_xy is the exact causal link inside A.
Host: 9950x (container lio-lab, /project).
"""
import csv
import json
import math
import os
import pathlib
import sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "8"
sys.path.insert(0, "/project/scripts/ie3sd")
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie2")

from eval_odyssey import associate, quat_xyzw_to_R
from judge_ie2 import load_gt_cache
from part5_2x2_ekf_ablation import (
    DPH, DEG2RAD, RAD2DEG, MPS2_TO_MG, G_MAG, R_theta, exp_so3, log_so3, hat,
    matched_kernel_weights, load_csv_dict, load_states_safe,
    precompute_imu_chunks, eval_theta_metrics_t5, run_reduced_ekf,
)

REPO = pathlib.Path("/project")
OUT_DIR = REPO / "outputs/ie3sd"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")


def main():
    out = {"beltway_e_s11": {}, "p_min_eig": {}, "gyro_drift_integral": [], "submech_ekf": {}}

    print("=== 1. Beltway1-E (first dynamic-start seed) cross-check of sig_bg(x,y,z) ===")
    e2_seeds = sorted((REPO / "outputs/ie2/IE2_E").glob("*/ie_diag.csv"))
    e3_seeds = sorted((REPO / "outputs/ie3s/IE3S_E").glob("*/ie_diag.csv"))
    pair_e = []
    if e2_seeds and e3_seeds:
        sname = e2_seeds[0].parent.name
        pair_e = [(f"IE2_E/{sname}", e2_seeds[0]), (f"IE3S_E/{sname}", REPO / "outputs/ie3s/IE3S_E" / sname / "ie_diag.csv")]
    for name, p in pair_e:
        d = load_csv_dict(p)
        el = d["elapsed_s"]
        recs = []
        print(f"  {name}:")
        for ts in [5.0, 10.0, 30.0, 60.0, 120.0]:
            k = int(np.argmin(np.abs(el - ts)))
            sbg = [math.sqrt(d["P_15"][k]) * DPH, math.sqrt(d["P_16"][k]) * DPH, math.sqrt(d["P_17"][k]) * DPH]
            bg = [d["b_gx"][k] * DPH, d["b_gy"][k] * DPH, d["b_gz"][k] * DPH]
            recs.append({"t": float(el[k]), "sbg_dph": sbg, "bg_dph": bg})
            print(f"    t={el[k]:5.1f}s sbg=({sbg[0]:5.1f},{sbg[1]:5.1f},{sbg[2]:4.1f})dph bg=({bg[0]:+5.0f},{bg[1]:+5.0f},{bg[2]:+5.0f})dph")
        out["beltway_e_s11"][name] = recs

    print("\n=== 2. P_min_eig check in IE3S_PG/rep1/ie_diag.csv ===")
    d2 = load_csv_dict(REPO / "outputs/ie2/IE2_PG/rep1/ie_diag.csv")
    d3 = load_csv_dict(REPO / "outputs/ie3s/IE3S_PG/rep1/ie_diag.csv")
    pmin = d3["P_min_eig"]
    out["p_min_eig"] = {
        "min": float(np.min(pmin)),
        "p05": float(np.percentile(pmin, 5)),
        "median": float(np.median(pmin)),
        "n_nonpos": int(np.sum(pmin <= 0.0)),
    }
    print(f"  P_min_eig: min={out['p_min_eig']['min']:.3e}, p05={out['p_min_eig']['p05']:.3e}, med={out['p_min_eig']['median']:.3e}, n_nonpos={out['p_min_eig']['n_nonpos']}")

    print("\n=== 3. Exact world-frame gyro-bias drift integral: -int(R_W @ (bg3 - bg2))_xy dt ===")
    i2, i3 = associate(d2["t_end"], d3["t_end"], 1e-4)
    el = d2["elapsed_s"][i2]
    th2 = np.column_stack([d2["theta_x"][i2], d2["theta_y"][i2]]) * RAD2DEG
    th3 = np.column_stack([d3["theta_x"][i3], d3["theta_y"][i3]]) * RAD2DEG
    dth = th3 - th2
    q2 = np.column_stack([d2["q_x"][i2], d2["q_y"][i2], d2["q_z"][i2], d2["q_w"][i2]])
    RW2 = quat_xyzw_to_R(q2)
    # b_g in ie_diag.csv is in rad/s! Convert directly to deg/s (* RAD2DEG)
    dbg_dps = (np.column_stack([d3["b_gx"][i3], d3["b_gy"][i3], d3["b_gz"][i3]]) -
               np.column_stack([d2["b_gx"][i2], d2["b_gy"][i2], d2["b_gz"][i2]])) * RAD2DEG
    dbg_W_dps = np.einsum("nij,nj->ni", RW2, dbg_dps)
    dt_arr = np.diff(el, prepend=el[0])
    dt_arr[0] = 0.0
    for (ta, tb) in [(5.2, 15.0), (15.0, 30.0), (30.0, 50.0), (50.0, 65.0), (65.0, 73.0), (73.0, 100.0)]:
        idx = np.where((el >= ta) & (el <= tb))[0]
        k0, k1 = idx[0], idx[-1]
        int_drift = -np.sum(dbg_W_dps[idx, :2] * dt_arr[idx, None], axis=0)
        act = dth[k1] - dth[k0]
        rec = {
            "win": [ta, tb],
            "int_drift_deg": [float(int_drift[0]), float(int_drift[1])],
            "actual_ddth_deg": [float(act[0]), float(act[1])],
            "mean_dbg_body_dph": [float(np.mean(dbg_dps[idx, 0]) * 3600.0), float(np.mean(dbg_dps[idx, 1]) * 3600.0)],
        }
        out["gyro_drift_integral"].append(rec)
        print(f"  [{ta:5.1f},{tb:5.1f}]s: -int(R_W*dbg)dt = ({int_drift[0]:+.3f}, {int_drift[1]:+.3f})deg | "
              f"actual delta(dTheta) = ({act[0]:+.3f}, {act[1]:+.3f})deg | mean_dbg_body=({rec['mean_dbg_body_dph'][0]:+6.1f},{rec['mean_dbg_body_dph'][1]:+6.1f})dph")

    # 4. Sub-mechanism check inside A: What if IE3S (correlated P0 + B2) starts with sigma_bg = 5.5 dph (or freezes Q_theta on [0,5]s)?
    print("\n=== 4. Sub-mechanism check inside A (11-state EKF, sig_L=0.015 deg) ===")
    gt = load_gt_cache("ParkingGarage1")
    dR_cal = gt["dR_cal"]
    st2 = load_states_safe(REPO / "outputs/ie2/IE2_PG/rep1/states.csv")
    m300 = np.loadtxt(DATASET_ROOT / "ParkingGarage1/m300/imu.txt")
    imu_t, imu_gyr, imu_acc = m300[:, 0] * 1e-9, m300[:, 8:11], m300[:, 14:17]

    n = len(d2["t_end"])
    th2_real = np.column_stack([d2["theta_x"], d2["theta_y"]])
    Rth2 = np.array([R_theta(th2_real[k]) for k in range(n)])
    R_M_seq = np.einsum("nji,njk->nik", Rth2, RW2)
    R_M_cal = np.einsum("nij,jk->nik", R_M_seq, dR_cal)
    t_M_seq = np.column_stack([d2["t_M_x"], d2["t_M_y"], d2["t_M_z"]])
    chunks = precompute_imu_chunks(d2, st2, imu_t, imu_gyr, imu_acc)

    # Custom variant: IE3S (mode_A=1, mode_B=1), EXCEPT Q_theta = 0 on elapsed_s < 5.0 s!
    # Wait: let's simply zero out ds on elapsed_s < 5.0 in a copy of d2!
    d2_q0_5s = {k: v.copy() for k, v in d2.items()}
    d2_q0_5s["ds"] = np.where(d2["elapsed_s"] < 5.0, 0.0, d2["ds"])
    for lbl, mB in [("A1_Qth0_5s_B0", 0), ("A1_Qth0_5s_B1", 1)]:
        th, bg, ba, sbg, _ = run_reduced_ekf(d2_q0_5s, R_M_seq, t_M_seq, chunks, mode_A=1, mode_B=mB, sigma_lidar_deg=0.015)
        rpe, z_rmse, segs = eval_theta_metrics_t5(d2["t_end"], t_M_seq, R_M_cal, th, gt)
        k10 = int(np.argmin(np.abs(el - 10.0)))
        k73 = int(np.argmin(np.abs(el - 73.0)))
        out["submech_ekf"][lbl] = {
            "rpe_m": rpe, "z_rmse_m": z_rmse, "seg_rpes": segs,
            "sbg_t10_dph": [float(sbg[k10, 0]*DPH), float(sbg[k10, 1]*DPH)],
            "th_t73_deg": [float(th[k73, 0]*RAD2DEG), float(th[k73, 1]*RAD2DEG)],
            "bg_t73_dph": [float(bg[k73, 0]*DPH), float(bg[k73, 1]*DPH)],
        }
        print(f"  {lbl:15s}: RPE={rpe:.4f}m, Z={z_rmse:.4f}m, segs={[round(x,4) for x in segs]} | "
              f"sbg@10s=({sbg[k10,0]*DPH:.1f},{sbg[k10,1]*DPH:.1f})dph | th@73s=({th[k73,0]*RAD2DEG:+.3f},{th[k73,1]*RAD2DEG:+.3f})deg")

    with open(OUT_DIR / "part6_submech_check.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_DIR / 'part6_submech_check.json'}")


if __name__ == "__main__":
    main()
