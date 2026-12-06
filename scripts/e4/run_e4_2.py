#!/usr/bin/env python3
"""E4-2: First-order sensitivity to time-varying map gauge rotation (PRELOCK_E4.md).

Applies p'_k = R_G(t_k) p_k, R'_k = R_G(t_k) R_k with constant rate
omega_G in {0.001, 0.01} deg/s around x, y, z axes on Beltway1 C0/rep1.

Locked criterion:
  - Only moving windows with mean speed >= 0.5 m/s
  - Per-window obs deviation <= 1.1 * (2||v||||w_G|| + (T_w/2)||a||||w_G|| + ||w_G||^2||p||):
      >= 95% -> SUPPORT, < 80% -> FALSIFIED, else PARTIAL
  - Feedforward deduction with known w_G reduces median deviation by >= 10x
"""

from __future__ import annotations

import json
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/e4")
sys.path.insert(0, "/project/scripts/gauge")

from e4_common import E3_C0_ROOT, OUT_E4_ROOT, load_m300_imu, load_states_poses, run_observer_offline
from observer_core import ObserverConfig, exp_so3


def main() -> None:
    seq = "Beltway1"
    states_csv = E3_C0_ROOT / seq / "rep1" / "states.csv"
    imu_t, imu_acc, imu_gyr = load_m300_imu(seq)
    pose_t, pose_R, pose_p = load_states_poses(states_csv)

    cfg_base = ObserverConfig()
    T_w = cfg_base.window_s
    base_ests = run_observer_offline(imu_t, imu_acc, imu_gyr, pose_t, pose_R, pose_p, cfg_base)
    z_base = np.array([e.diag["z_body"] for e in base_ests])
    v_norms = np.array([e.diag["v_norm"] for e in base_ests])
    a_norms = np.array([e.diag["a_norm"] for e in base_ests])
    p_norms = np.array([e.diag["p_norm"] for e in base_ests])
    moving = v_norms >= 0.5

    t0 = pose_t[0]
    axes = {"x": np.array([1.0, 0.0, 0.0]), "y": np.array([0.0, 1.0, 0.0]), "z": np.array([0.0, 0.0, 1.0])}
    rates_deg_s = [0.001, 0.01]

    cases = {}
    all_pass_fracs = []
    all_ff_ratios = []

    for rate_deg in rates_deg_s:
        rate_rad = float(np.deg2rad(rate_deg))
        for ax_name, ax_vec in axes.items():
            wG = rate_rad * ax_vec
            R_pert = np.zeros_like(pose_R)
            p_pert = np.zeros_like(pose_p)
            for k in range(len(pose_t)):
                Rg = exp_so3(wG * (pose_t[k] - t0))
                R_pert[k] = Rg @ pose_R[k]
                p_pert[k] = Rg @ pose_p[k]

            pert_ests = run_observer_offline(imu_t, imu_acc, imu_gyr, pose_t, R_pert, p_pert, ObserverConfig())
            z_pert = np.array([e.diag["z_body"] for e in pert_ests])

            ff_cfg = ObserverConfig(feedforward_omega_G=wG)
            ff_ests = run_observer_offline(imu_t, imu_acc, imu_gyr, pose_t, R_pert, p_pert, ff_cfg)
            z_ff = np.array([e.diag["z_body"] for e in ff_ests])

            dev = np.linalg.norm(z_pert - z_base, axis=1)
            dev_ff = np.linalg.norm(z_ff - z_base, axis=1)
            bound = 2.0 * v_norms * rate_rad + 0.5 * T_w * a_norms * rate_rad + (rate_rad ** 2) * p_norms

            dev_m = dev[moving]
            dev_ff_m = dev_ff[moving]
            bound_m = bound[moving]

            frac_ok = float(np.mean(dev_m <= 1.1 * bound_m))
            med_raw = float(np.median(dev_m))
            med_ff = float(np.median(dev_ff_m))
            ff_ratio = med_raw / max(med_ff, 1e-15)

            all_pass_fracs.append(frac_ok)
            all_ff_ratios.append(ff_ratio)

            key = f"{ax_name}_{rate_deg:g}dps"
            cases[key] = {
                "axis": ax_name,
                "rate_deg_s": rate_deg,
                "n_moving": int(moving.sum()),
                "n_total": len(base_ests),
                "frac_within_1p1_bound": frac_ok,
                "max_ratio_to_bound": float(np.max(dev_m / np.maximum(bound_m, 1e-15))),
                "median_dev_raw": med_raw,
                "median_dev_ff": med_ff,
                "ff_reduction_factor": ff_ratio,
            }

    min_frac = float(min(all_pass_fracs))
    min_ff = float(min(all_ff_ratios))
    if min_frac >= 0.95 and min_ff >= 10.0:
        verdict = "SUPPORT"
    elif min_frac < 0.80 or min_ff < 10.0:
        verdict = "FALSIFIED" if min_frac < 0.80 else "PARTIAL"
    else:
        verdict = "PARTIAL"

    out = {
        "test": "E4-2",
        "seq": seq,
        "run": "C0/Beltway1/rep1",
        "n_moving_windows": int(moving.sum()),
        "n_total_windows": len(base_ests),
        "min_frac_within_1p1_bound": min_frac,
        "min_ff_reduction_factor": min_ff,
        "cases": cases,
        "verdict": verdict,
    }
    out_path = OUT_E4_ROOT / "e4_2.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
