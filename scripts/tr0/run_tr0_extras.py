#!/usr/bin/env python3
"""TR-0 supplementary analysis: E2-correlated R_lidar ablation (N_corr=30) & |b|/g theoretical bound check."""
import json
import math
import pathlib
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/tr0")
import run_tr0_sim as sim

OUT_DIR = pathlib.Path("/project/outputs/tr0")
G_ACC = 9.81
RAD2DEG = 180.0 / math.pi

def main():
    bw = sim.load_beltway1_data(300)
    st20 = sim.build_straight_20km_data(bw, seed=123)

    out = {
        "host": "9950x",
        "e2_corr_ablation_N30": {},
        "mems_theoretical_bound_vs_measured": {},
    }

    # 1. E2 temporal correlation ablation (N_corr = 30 from tau_int ~ 3 s)
    n_corr = 30.0
    for grp, data, split_d in [("beltway1", bw, False), ("straight_20km", st20, True)]:
        out["e2_corr_ablation_N30"][grp] = {}
        for scen in ["M300", "MEMS"]:
            p = sim.default_ekf_params(scen, bw["beta_rms_rad"] * math.sqrt(n_corr), bw["eps_std_rad"])
            r = sim.run_simulation(data, "ekf", scen, seed=42, ekf_params=p)
            out["e2_corr_ablation_N30"][grp][f"EKF_{scen}"] = sim.summarize_metrics(r, data["ds"], split_by_dist=split_d)

    # 2. Theoretical |b|/g vs measured tilt error in MEMS (seed=42)
    p_mems = sim.default_ekf_params("MEMS", bw["beta_rms_rad"], bw["eps_std_rad"])
    for grp, data in [("beltway1", bw), ("straight_20km", st20)]:
        r = sim.run_simulation(data, "ekf", "MEMS", seed=42, ekf_params=p_mems)
        b_true = r["b_true_mps2"]
        b_err = r["b_est_mps2"] - b_true
        phi_deg = r["phi_deg"]
        phi_norm = np.linalg.norm(phi_deg, axis=1)
        b_true_deg = np.linalg.norm(b_true, axis=1) / G_ACC * RAD2DEG
        b_err_deg = np.linalg.norm(b_err, axis=1) / G_ACC * RAD2DEG
        # Analytical initial |b0|/g = sqrt(2)*2mg/g = 0.1621 deg
        b0_bound_deg = math.sqrt(2.0) * 2.0e-3 * RAD2DEG
        # Analytical RW contribution over duration T: sqrt(2) * 1mg * sqrt(T/1000) / g
        T = float(data["dt"].sum())
        rw_end_deg = math.sqrt(2.0) * 1.0e-3 * math.sqrt(T / 1000.0) * RAD2DEG
        out["mems_theoretical_bound_vs_measured"][grp] = {
            "duration_s": T,
            "b0_theory_2d_deg": b0_bound_deg,
            "rw_end_theory_2d_deg": rw_end_deg,
            "total_unobs_theory_2d_deg": math.hypot(b0_bound_deg, rw_end_deg),
            "b_true_over_g_rms_deg": float(np.sqrt(np.mean(b_true_deg ** 2))),
            "b_err_over_g_rms_deg": float(np.sqrt(np.mean(b_err_deg ** 2))),
            "measured_phi_rms_deg": float(np.sqrt(np.mean(phi_norm ** 2))),
            "measured_phi_p95_deg": float(np.percentile(phi_norm, 95)),
            "measured_phi_end_deg": float(phi_norm[-1]),
            "ratio_phi_rms_to_b_true_over_g": float(np.sqrt(np.mean(phi_norm ** 2)) / np.sqrt(np.mean(b_true_deg ** 2))),
            "ratio_phi_rms_to_b_err_over_g": float(np.sqrt(np.mean(phi_norm ** 2)) / np.sqrt(np.mean(b_err_deg ** 2))),
        }

    out_path = OUT_DIR / "tr0_extras.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))

if __name__ == "__main__":
    main()
