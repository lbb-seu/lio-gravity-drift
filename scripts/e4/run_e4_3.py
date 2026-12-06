#!/usr/bin/env python3
"""E4-3: Real-data tracking on Beltway1 (rep1-3) and ParkingGarage1 (rep1-3, report only).

Locked criteria (PRELOCK_E4.md):
  - Beltway1, 3 reps, absolute theta_hat vs absolute theta_true (with locked Delta_R_cal, no initial subtraction).
  - Per-axis (roll, pitch) simultaneously satisfy:
      1) RMS(theta_hat - theta_true) <= 0.15 deg AND <= RMS(theta_true) / 10
      2) Endpoint error <= 0.2 deg
      3) Mean normalized NEES in [1/3, 3]
    -> SUPPORT
  - RMS <= 0.3 deg on both axes but not all 3 met -> PARTIAL
  - Otherwise -> FAIL
  - Supplemental (not part of verdict): subtract each curve's own first-10s mean.
  - PG1: report only (GT attitude confounded on spiral ramps).
"""

from __future__ import annotations

import json
import sys
from typing import Dict, Any, Optional
import numpy as np

sys.path.insert(0, "/project/scripts/e4")
sys.path.insert(0, "/project/scripts/gauge")

from e4_common import (
    E3_C0_ROOT,
    OUT_E4_ROOT,
    compute_theta_true_series,
    load_m300_imu,
    load_states_poses,
    run_observer_offline,
)
from observer_core import ObserverConfig


def eval_single_run(
    seq: str,
    rep: int,
    imu_data: tuple,
    cfg: Optional[ObserverConfig] = None,
) -> Dict[str, Any]:
    imu_t, imu_acc, imu_gyr = imu_data
    states_csv = E3_C0_ROOT / seq / f"rep{rep}" / "states.csv"
    pose_t, pose_R, pose_p = load_states_poses(states_csv)

    ests = run_observer_offline(imu_t, imu_acc, imu_gyr, pose_t, pose_R, pose_p, cfg or ObserverConfig())
    _ie, assoc_t, th_true_all = compute_theta_true_series(seq, pose_t, pose_R)

    # Match each causal estimate timestamp to nearest associated GT pose (within 0.05 s)
    stamps = []
    th_hat_list = []
    th_true_list = []
    P_list = []
    b_list = []
    for e in ests:
        j = int(np.searchsorted(assoc_t, e.stamp))
        best_j = None
        best_dt = 1e9
        for cand in (j - 1, j):
            if 0 <= cand < len(assoc_t):
                dt = abs(assoc_t[cand] - e.stamp)
                if dt < best_dt:
                    best_dt = dt
                    best_j = cand
        if best_j is not None and best_dt <= 0.05:
            stamps.append(e.stamp)
            th_hat_list.append(e.theta)
            th_true_list.append(th_true_all[best_j])
            P_list.append(e.P)
            b_list.append(e.b)

    stamps = np.asarray(stamps, dtype=np.float64)
    th_hat = np.asarray(th_hat_list, dtype=np.float64)      # (M, 2) rad
    th_true = np.asarray(th_true_list, dtype=np.float64)    # (M, 2) rad
    P_arr = np.asarray(P_list, dtype=np.float64)            # (M, 2, 2) rad^2
    b_arr = np.asarray(b_list, dtype=np.float64)            # (M, 2) m/s^2

    err = th_hat - th_true
    nees_2d = np.array([
        0.5 * float(err[i] @ np.linalg.inv(P_arr[i]) @ err[i])
        for i in range(len(err))
    ])

    # Supplemental: subtract each curve's own first-10s mean
    m10 = (stamps - stamps[0]) <= 10.0
    if not np.any(m10):
        m10[0] = True
    err_dm = (th_hat - th_hat[m10].mean(axis=0)) - (th_true - th_true[m10].mean(axis=0))

    res: Dict[str, Any] = {
        "seq": seq,
        "rep": rep,
        "n_windows": len(stamps),
        "nees_2d_mean": float(np.mean(nees_2d)),
        "nees_2d_median": float(np.median(nees_2d)),
        "b_end_mps2": b_arr[-1].tolist(),
    }
    for k, ax in enumerate(("roll", "pitch")):
        rms_err_deg = float(np.rad2deg(np.sqrt(np.mean(err[:, k] ** 2))))
        rms_true_deg = float(np.rad2deg(np.sqrt(np.mean(th_true[:, k] ** 2))))
        end_err_deg = float(np.rad2deg(abs(err[-1, k])))
        end_true_deg = float(np.rad2deg(th_true[-1, k]))
        end_hat_deg = float(np.rad2deg(th_hat[-1, k]))
        nees_ax = err[:, k] ** 2 / np.maximum(P_arr[:, k, k], 1e-18)
        rms_dm_deg = float(np.rad2deg(np.sqrt(np.mean(err_dm[:, k] ** 2))))
        end_dm_deg = float(np.rad2deg(abs(err_dm[-1, k])))
        sigma_med_deg = float(np.rad2deg(np.sqrt(np.median(P_arr[:, k, k]))))
        res[ax] = {
            "rms_err_deg": rms_err_deg,
            "rms_true_deg": rms_true_deg,
            "rms_ratio_to_true": rms_err_deg / max(rms_true_deg, 1e-12),
            "end_err_deg": end_err_deg,
            "end_hat_deg": end_hat_deg,
            "end_true_deg": end_true_deg,
            "nees_mean": float(np.mean(nees_ax)),
            "nees_median": float(np.median(nees_ax)),
            "sigma_med_deg": sigma_med_deg,
            "demean10s_rms_err_deg": rms_dm_deg,
            "demean10s_end_err_deg": end_dm_deg,
        }
    return res


def judge_e4_3(bw_reps: list) -> Dict[str, Any]:
    summary = {}
    support_all = True
    partial_all = True
    for ax in ("roll", "pitch"):
        rms_err = float(np.mean([r[ax]["rms_err_deg"] for r in bw_reps]))
        rms_true = float(np.mean([r[ax]["rms_true_deg"] for r in bw_reps]))
        end_err = float(np.mean([r[ax]["end_err_deg"] for r in bw_reps]))
        nees_mean = float(np.mean([r[ax]["nees_mean"] for r in bw_reps]))
        dm_rms = float(np.mean([r[ax]["demean10s_rms_err_deg"] for r in bw_reps]))
        dm_end = float(np.mean([r[ax]["demean10s_end_err_deg"] for r in bw_reps]))

        ok_rms = (rms_err <= 0.15) and (rms_err <= rms_true / 10.0)
        ok_end = end_err <= 0.20
        ok_nees = (1.0 / 3.0) <= nees_mean <= 3.0
        ok_support = ok_rms and ok_end and ok_nees
        ok_partial = rms_err <= 0.30

        support_all = support_all and ok_support
        partial_all = partial_all and ok_partial
        summary[ax] = {
            "rms_err_deg_mean": rms_err,
            "rms_true_deg_mean": rms_true,
            "rms_ratio_to_true": rms_err / max(rms_true, 1e-12),
            "end_err_deg_mean": end_err,
            "nees_mean": nees_mean,
            "demean10s_rms_err_deg_mean": dm_rms,
            "demean10s_end_err_deg_mean": dm_end,
            "ok_rms": ok_rms,
            "ok_end": ok_end,
            "ok_nees": ok_nees,
            "ok_support": ok_support,
            "ok_partial": ok_partial,
        }
    verdict = "SUPPORT" if support_all else ("PARTIAL" if partial_all else "FAIL")
    return {"beltway1_mean": summary, "verdict": verdict}


def run_e4_3(cfg: Optional[ObserverConfig] = None) -> Dict[str, Any]:
    bw_imu = load_m300_imu("Beltway1")
    pg_imu = load_m300_imu("ParkingGarage1")
    bw_reps = [eval_single_run("Beltway1", r, bw_imu, cfg) for r in (1, 2, 3)]
    pg_reps = [eval_single_run("ParkingGarage1", r, pg_imu, cfg) for r in (1, 2, 3)]

    judged = judge_e4_3(bw_reps)
    pg_summary = {}
    for ax in ("roll", "pitch"):
        pg_summary[ax] = {
            "rms_err_deg_mean": float(np.mean([r[ax]["rms_err_deg"] for r in pg_reps])),
            "rms_true_deg_mean": float(np.mean([r[ax]["rms_true_deg"] for r in pg_reps])),
            "end_err_deg_mean": float(np.mean([r[ax]["end_err_deg"] for r in pg_reps])),
            "nees_mean": float(np.mean([r[ax]["nees_mean"] for r in pg_reps])),
            "demean10s_rms_err_deg_mean": float(np.mean([r[ax]["demean10s_rms_err_deg"] for r in pg_reps])),
        }

    return {
        "test": "E4-3",
        "Beltway1": {"reps": bw_reps, "mean": judged["beltway1_mean"]},
        "ParkingGarage1_report_only": {"reps": pg_reps, "mean": pg_summary},
        "verdict": judged["verdict"],
    }


def main() -> None:
    out = run_e4_3(ObserverConfig())
    out_path = OUT_E4_ROOT / "e4_3.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    summary_print = {
        "test": out["test"],
        "Beltway1_mean": out["Beltway1"]["mean"],
        "PG1_report_only_mean": out["ParkingGarage1_report_only"]["mean"],
        "verdict": out["verdict"],
    }
    print(json.dumps(summary_print, indent=2))


if __name__ == "__main__":
    main()
