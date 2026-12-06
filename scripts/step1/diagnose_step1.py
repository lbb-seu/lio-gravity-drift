#!/usr/bin/env python3
"""Inspect Step 1 internal states, segment RPE correlations, t=0 tilt offset, and eff_rate anomalies."""
import argparse
import json
import pathlib
import sys
import numpy as np

_ODYSSEY_DIR = str(pathlib.Path(__file__).resolve().parents[1] / "odyssey")
if _ODYSSEY_DIR not in sys.path:
    sys.path.insert(0, _ODYSSEY_DIR)
from eval_odyssey import load_gt_cal

from metrics_step1 import load_eg, compute_gt_level_rotation, DATA_DIR


def main():
    p = argparse.ArgumentParser(description="Inspect Step 1 diagnostics with optional GT extrinsic calibration.")
    p.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    p.add_argument("--cal-path", type=pathlib.Path, default=None)
    p.add_argument("--summary-json", type=pathlib.Path, default=pathlib.Path("/project/experiments/step1-lambda-sweep/summary.json"))
    p.add_argument("--out-root", type=pathlib.Path, default=pathlib.Path("/project/outputs/step1"))
    p.add_argument("--eval-root", type=pathlib.Path, default=None, help="Directory holding per-run eval.json (default: --out-root)")
    args = p.parse_args()

    dR_cal_by_seq = {_s: load_gt_cal(args.gt_cal, cal_path=args.cal_path, seq=_s)[0] for _s in ("ParkingGarage1", "Beltway1")}
    s = json.loads(args.summary_json.read_text())
    out_root = args.out_root
    eval_root = args.eval_root if args.eval_root is not None else out_root

    print("=== INTERNAL STATES (mean +- std) ===")
    for seq in ["ParkingGarage1", "Beltway1"]:
        print(f"\n--- {seq} ---")
        for cfg in s["configs"]:
            a = s["aggregated"][seq][cfg]
            be = a["ba_end_norm"]
            bm = a["ba_max_norm"]
            gd = a["g_tilt_drift_max_deg"]
            print("{:14s} ba_end={:.4f}+/-{:.4f}  ba_max={:.4f}+/-{:.4f}  g_drift_max={:.3f}+/-{:.3f}".format(
                cfg, be["mean"], be["std"], bm["mean"], bm["std"], gd["mean"], gd["std"]
            ))

    print("\n=== SEGMENT RPE CORRELATIONS (L050 vs C0_base) ===")
    for seq in ["ParkingGarage1", "Beltway1"]:
        for mode in ["non_overlapping", "sliding_stride20"]:
            d = s["segment_rpe_correlation"][seq]["L050"][mode]
            segs = d["segments"]
            mean_rpe_t = np.mean([x["rpe_target_m"] for x in segs])
            mean_rpe_b = np.mean([x["rpe_base_m"] for x in segs])
            mean_xy = np.mean([x["rpe_target_xy_m"] for x in segs])
            mean_z = np.mean([x["rpe_target_z_m"] for x in segs])
            print("\n[{} / {}, n={}] mean_rpe(L050)={:.3f} (xy={:.3f}, z={:.3f}) vs C0={:.3f}".format(
                seq, mode, d["n_segments"], mean_rpe_t, mean_xy, mean_z, mean_rpe_b
            ))
            for yk in ["rpe_target_m", "rpe_delta_m", "rpe_target_z_m", "rpe_target_xy_m"]:
                c = d["correlations"][yk]
                parts = []
                for xk in ["speed_mean", "a_long_rms", "a_dyn_rms", "a_lat_rms", "yaw_rate_rms_deg"]:
                    parts.append("{}: r={}, rho={}".format(xk, c[xk]["pearson_r"], c[xk]["spearman_rho"]))
                print("  {:15s} | ".format(yk) + " ; ".join(parts))

    print("\n=== ALL LAMBDAS SLIDING CORRELATIONS (rpe_delta_m) ===")
    for seq in ["ParkingGarage1", "Beltway1"]:
        for cfg in ["L002", "L005", "L015", "L050"]:
            c = s["segment_rpe_correlation"][seq][cfg]["sliding_stride20"]["correlations"]["rpe_delta_m"]
            parts = ["{}: r={}, rho={}".format(xk, c[xk]["pearson_r"], c[xk]["spearman_rho"]) for xk in ["speed_mean", "a_long_rms", "a_lat_rms", "yaw_rate_rms_deg"]]
            print("  {:14s} {:5s} | ".format(seq, cfg) + " ; ".join(parts))

    print("\n=== NON-OVERLAPPING SEGMENTS TABLE (L050 vs C0) ===")
    for seq in ["ParkingGarage1", "Beltway1"]:
        print("\n--- {} non-overlapping 100m segments ---".format(seq))
        for r in s["segment_rpe_correlation"][seq]["L050"]["non_overlapping"]["segments"]:
            print("  [{:6.1f}->{:6.1f}m] C0={:.3f} L050={:.3f} (d={:+.3f}, xy={:.3f}, z={:.3f}, rot={:.2f}deg) | v={:.2f} a_long={:.2f} a_lat={:.2f} wz={:.1f}deg/s".format(
                r["d_start_m"], r["d_end_m"], r["rpe_base_m"], r["rpe_target_m"], r["rpe_delta_m"],
                r["rpe_target_xy_m"], r["rpe_target_z_m"], r["rpe_rot_deg"],
                r["speed_mean"], r["a_long_rms"], r["a_lat_rms"], r["yaw_rate_rms_deg"]
            ))

    print("\n=== DIAGNOSTIC: ParkingGarage1 & Beltway1 t=0 INITIAL TILT & FIRST-10s EVOLUTION ===")
    for seq in ["ParkingGarage1", "Beltway1"]:
        print("\n--- {} t=0 tilt analysis ---".format(seq))
        for cfg in ["C0_base", "C4_baclamp", "L002", "L005", "L015", "L050"]:
            rdir = out_root / cfg / seq / "rep1"
            ev = json.loads((eval_root / cfg / seq / "rep1" / "eval.json").read_text())
            E, G, t_a, R_g0 = load_eg(seq, rdir / "trajectory.tum", gt_cal=args.gt_cal, cal_path=args.cal_path)
            # Relative rotation error over time from t=0: R_err(k) = G[k]^T E[k]
            R_err = np.einsum("nji,njk->nik", G[:, :3, :3], E[:, :3, :3])
            # Tilt error in gravity-leveled frame: compare E[k]^T u_g0 vs G[k]^T u_g0
            # Actually compare body-frame up vector: R_e_lvl[k]^T [0,0,1] vs R_g_lvl[k]^T [0,0,1]
            # Under t=0 alignment, world up is R_g0^T [0,0,1] in body0 frame!
            u_up_b0 = R_g0.T @ np.array([0.0, 0.0, 1.0])
            u_e = np.einsum("nji,j->ni", E[:, :3, :3], u_up_b0)
            u_g = np.einsum("nji,j->ni", G[:, :3, :3], u_up_b0)
            tilt_t0 = np.degrees(np.arccos(np.clip(np.sum(u_e * u_g, axis=1), -1.0, 1.0)))
            # Look at tilt_t0 at t=0, 1s, 2s, 5s, 10s, 30s, end
            t_rel = t_a - t_a[0]
            pts = []
            for ts in [0.0, 1.0, 2.0, 5.0, 10.0, 30.0, t_rel[-1]]:
                k = int(np.argmin(np.abs(t_rel - ts)))
                pts.append("t={:.0f}s:{:.2f}deg".format(t_rel[k], tilt_t0[k]))
            # Also compare g_init from states.csv against true refsys gravity in body-0 frame!
            # g_init is in L_0 frame; map to G_0 frame via dR_cal.T (since v^L = dR_cal @ v^G)
            g_init = np.array(ev["state_info"]["g_init"])
            u_init = -g_init / np.linalg.norm(g_init)
            dR_cal = dR_cal_by_seq[seq]
            if dR_cal is not None:
                u_init = dR_cal.T @ u_init
            init_g_err_deg = float(np.degrees(np.arccos(np.clip(np.dot(u_init, u_up_b0), -1.0, 1.0))))
            print("  {:10s} init_g_err={:.2f}deg | abs_rms={:.2f}deg drift_rms={:.2f}deg | tilt_t0: {}".format(
                cfg, init_g_err_deg, ev["tilt_abs_rms_deg"], ev["tilt_drift_rms_deg"], " ".join(pts)
            ))

    print("\n=== CHECK EFF_RATE < 1.50 RUNS ===")
    for seq in ["ParkingGarage1", "Beltway1"]:
        for cfg in s["configs"]:
            for r in s["raw_runs"][seq][cfg]:
                if r["eff_rate"] is None or r["eff_rate"] < 1.49 or r["coverage_pct"] < 99.7:
                    print("  ANOMALY:", seq, cfg, "rep" + str(r["rep"]), "eff=", r["eff_rate"], "cov=", r["coverage_pct"], "n_assoc=", r["n_assoc"], "z=", r["yaw4dof_z_rmse_m"], "rpe=", r["rpe_100m_m"])


if __name__ == "__main__":
    main()
