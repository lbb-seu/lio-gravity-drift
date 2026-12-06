#!/usr/bin/env python3
"""Offline replay validation for M-lite observer_lite.py vs legacy observer_core.py.

Inputs:
  - outputs/e3/C0_R/{Beltway1,ParkingGarage1}/rep1/states.csv
  - /mnt/sata/datasets/odyssey/{seq}/m300/imu.txt
  - Frozen final extrinsic (--gt-cal odyssey): configs/eval/odyssey_gt_cal.json
"""
from __future__ import annotations

import csv
import json
import pathlib
import sys
from typing import Any, Dict, List, Tuple
import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/e4")
sys.path.insert(0, "/project/wt_mlite/scripts/mlite")

from eval_odyssey import associate, load_gt_leveled
from e4_common import load_m300_imu, load_states_poses, EXTRINSIC_R_IL
import observer_lite
sys.path.insert(0, "/project/scripts/gauge")
import observer_core

DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
C0R_ROOT = pathlib.Path("/project/outputs/e3/C0_R")
GT_CAL_PATH = pathlib.Path("/project/configs/eval/odyssey_gt_cal.json")
OUT_DIR = pathlib.Path("/project/outputs/mlite")


def load_final_dR_cal(seq: str) -> np.ndarray:
    data = json.loads(GT_CAL_PATH.read_text())
    return np.array(data["per_seq"][seq]["dR_cal"], dtype=np.float64)


def run_incremental(obs_cls, cfg, imu_t, imu_acc, imu_gyr, pose_t, pose_R, pose_p):
    obs = obs_cls(cfg)
    ests = []
    n_imu = len(imu_t)
    imu_ptr = max(0, int(np.searchsorted(imu_t, pose_t[0] - 1.0, side="left"))) if len(pose_t) > 0 else 0
    for k in range(len(pose_t)):
        tk = float(pose_t[k])
        while imu_ptr < n_imu and imu_t[imu_ptr] <= tk + 1e-12:
            obs.push_imu(float(imu_t[imu_ptr]), imu_acc[imu_ptr], imu_gyr[imu_ptr])
            imu_ptr += 1
        est = obs.push_pose(tk, pose_R[k], pose_p[k])
        if est is not None:
            ests.append(est)
    return ests


def compute_theta_true_final(seq: str, pose_t: np.ndarray, pose_R_IM: np.ndarray):
    dR_cal = load_final_dR_cal(seq)
    gt_t, _p_gt, _R_gt, _p_lvl, R_lvl, _R_level, _g_w = load_gt_leveled(DATASET_ROOT / seq)
    ie, ig = associate(pose_t, gt_t, max_dt=0.05)
    e_z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    th = np.zeros((len(ie), 2), dtype=np.float64)
    for m in range(len(ie)):
        R_ML = pose_R_IM[ie[m]] @ EXTRINSIC_R_IL
        u = R_ML @ dR_cal @ (R_lvl[ig[m]].T @ e_z)
        u /= np.linalg.norm(u)
        th[m] = observer_lite.u_to_theta(u)
    return ie, pose_t[ie], th


def evaluate_ests(seq: str, ests, assoc_t: np.ndarray, th_true_all: np.ndarray) -> Dict[str, Any]:
    stamps = np.array([e.stamp for e in ests], dtype=np.float64)
    th_hat = np.array([e.theta for e in ests], dtype=np.float64)
    P_arr = np.array([e.P for e in ests], dtype=np.float64)
    b_arr = np.array([e.b for e in ests], dtype=np.float64)

    ia, ib = associate(stamps, assoc_t, max_dt=0.05)
    stamps = stamps[ia]
    th_hat = th_hat[ia]
    P_arr = P_arr[ia]
    b_arr = b_arr[ia]
    th_true = th_true_all[ib]
    err = th_hat - th_true

    nees_2d = np.array([float(err[i] @ np.linalg.inv(P_arr[i]) @ err[i]) / 2.0 for i in range(len(err))])
    t0 = stamps[0]
    m10 = (stamps - t0) <= 10.0
    if not np.any(m10):
        m10[0] = True
    err_dm = (th_hat - th_hat[m10].mean(axis=0)) - (th_true - th_true[m10].mean(axis=0))

    b_norm = np.linalg.norm(b_arr, axis=1)
    res: Dict[str, Any] = {
        "seq": seq,
        "n_windows": int(len(stamps)),
        "nees_2d_mean": float(np.mean(nees_2d)),
        "b_end_mps2": b_arr[-1].tolist(),
        "b_max_norm_mps2": float(np.max(b_norm)),
    }
    for k, ax in enumerate(("roll", "pitch")):
        rms_err_deg = float(np.rad2deg(np.sqrt(np.mean(err[:, k] ** 2))))
        rms_true_deg = float(np.rad2deg(np.sqrt(np.mean(th_true[:, k] ** 2))))
        end_err_deg = float(np.rad2deg(abs(err[-1, k])))
        nees_ax = err[:, k] ** 2 / np.maximum(P_arr[:, k, k], 1e-18)
        sigma_med_deg = float(np.rad2deg(np.sqrt(np.median(P_arr[:, k, k]))))
        rms_dm_deg = float(np.rad2deg(np.sqrt(np.mean(err_dm[:, k] ** 2))))
        res[ax] = {
            "rms_err_deg": rms_err_deg,
            "rms_true_deg": rms_true_deg,
            "end_err_deg": end_err_deg,
            "end_hat_deg": float(np.rad2deg(th_hat[-1, k])),
            "end_true_deg": float(np.rad2deg(th_true[-1, k])),
            "nees_mean": float(np.mean(nees_ax)),
            "sigma_med_deg": sigma_med_deg,
            "demean10s_rms_err_deg": rms_dm_deg,
        }
    return res, stamps, th_hat, th_true, P_arr, b_arr


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report: Dict[str, Any] = {
        "gt_cal": str(GT_CAL_PATH),
        "inputs": {},
        "variants": {},
    }
    for seq in ("Beltway1", "ParkingGarage1"):
        states_csv = C0R_ROOT / seq / "rep1/states.csv"
        report["inputs"][seq] = str(states_csv)
        pose_t, pose_R, pose_p = load_states_poses(states_csv)
        imu_t, imu_acc, imu_gyr = load_m300_imu(seq)
        _, assoc_t, th_true_all = compute_theta_true_final(seq, pose_t, pose_R)

        # Compute sequence speed stats for latency analysis
        dt_p = np.diff(pose_t)
        ds_p = np.linalg.norm(np.diff(pose_p, axis=0), axis=1)
        v_p = ds_p / np.maximum(dt_p, 1e-6)
        moving = v_p > 0.5
        speed_stats = {
            "total_dist_m": float(np.sum(ds_p)),
            "duration_s": float(pose_t[-1] - pose_t[0]),
            "v_mean_all_mps": float(np.mean(v_p)),
            "v_median_moving_mps": float(np.median(v_p[moving])) if np.any(moving) else 0.0,
            "v_mean_moving_mps": float(np.mean(v_p[moving])) if np.any(moving) else 0.0,
            "v_p75_moving_mps": float(np.percentile(v_p[moving], 75)) if np.any(moving) else 0.0,
            "v_p95_moving_mps": float(np.percentile(v_p[moving], 95)) if np.any(moving) else 0.0,
            "v_max_mps": float(np.max(v_p)),
        }

        variants = [
            ("legacy_e4_core", observer_core.Observer, observer_core.ObserverConfig()),
            ("lite_bugfix_only_qb1e4", observer_lite.Observer, observer_lite.ObserverConfig(q_b=1.0e-4)),
            ("mlite_default_qb1e8", observer_lite.Observer, observer_lite.ObserverConfig()),
        ]
        seq_res = {"speed_stats": speed_stats}
        for name, cls, cfg in variants:
            ests = run_incremental(cls, cfg, imu_t, imu_acc, imu_gyr, pose_t, pose_R, pose_p)
            metrics, stamps, th_hat, th_true, P_arr, b_arr = evaluate_ests(seq, ests, assoc_t, th_true_all)
            # Also record window midpoint-to-end latency
            lat = np.array([e.stamp - e.diag["t_c"] for e in ests], dtype=np.float64)
            metrics["mid_to_end_s"] = {
                "mean": float(np.mean(lat)),
                "median": float(np.median(lat)),
                "min": float(np.min(lat)),
                "max": float(np.max(lat)),
            }
            seq_res[name] = metrics
            if name == "mlite_default_qb1e8":
                csv_path = OUT_DIR / f"offline_{seq}_theta_hat.csv"
                with open(csv_path, "w", newline="") as f:
                    w = csv.writer(f)
                    w.writerow(["stamp", "theta_x_hat", "theta_y_hat", "theta_x_true", "theta_y_true", "P_xx", "P_xy", "P_yy", "b_x", "b_y"])
                    for i in range(len(stamps)):
                        w.writerow([
                            f"{stamps[i]:.6f}",
                            f"{th_hat[i, 0]:.10g}", f"{th_hat[i, 1]:.10g}",
                            f"{th_true[i, 0]:.10g}", f"{th_true[i, 1]:.10g}",
                            f"{P_arr[i, 0, 0]:.10g}", f"{P_arr[i, 0, 1]:.10g}", f"{P_arr[i, 1, 1]:.10g}",
                            f"{b_arr[i, 0]:.10g}", f"{b_arr[i, 1]:.10g}",
                        ])
        report["variants"][seq] = seq_res

    out_json = OUT_DIR / "offline_replay_eval.json"
    out_json.write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
