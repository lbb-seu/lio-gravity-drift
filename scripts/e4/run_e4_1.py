#!/usr/bin/env python3
"""E4-1: Zero-order gauge invariance test (PRELOCK_E4.md).

Left-multiplies all LIO poses by 10 random constant rotations G (tilt <= 10 deg,
arbitrary yaw in [-pi, pi)). Checks:
  - relative diff of body-frame observation z_body <= 1e-9
  - relative diff of b_hat <= 1e-9
  - ||u_M'_k - G u_M_k|| <= 1e-6 for all windows k
"""

from __future__ import annotations

import json
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/e4")
sys.path.insert(0, "/project/scripts/gauge")

from e4_common import E3_C0_ROOT, OUT_E4_ROOT, load_m300_imu, load_states_poses, run_observer_offline
from observer_core import ObserverConfig, exp_so3


def random_gauge_rotation(rng: np.random.Generator, max_tilt_deg: float = 10.0) -> tuple:
    yaw = float(rng.uniform(-np.pi, np.pi))
    tilt_ang = float(np.deg2rad(rng.uniform(1.0, max_tilt_deg)))
    tilt_az = float(rng.uniform(0.0, 2.0 * np.pi))
    R_yaw = exp_so3(np.array([0.0, 0.0, yaw]))
    R_tilt = exp_so3(np.array([tilt_ang * np.cos(tilt_az), tilt_ang * np.sin(tilt_az), 0.0]))
    G = R_tilt @ R_yaw
    return G, float(np.rad2deg(tilt_ang)), float(np.rad2deg(yaw))


def main() -> None:
    seq = "Beltway1"
    states_csv = E3_C0_ROOT / seq / "rep1" / "states.csv"
    imu_t, imu_acc, imu_gyr = load_m300_imu(seq)
    pose_t, pose_R, pose_p = load_states_poses(states_csv)

    base_ests = run_observer_offline(imu_t, imu_acc, imu_gyr, pose_t, pose_R, pose_p, ObserverConfig())
    z_base = np.array([e.diag["z_body"] for e in base_ests])
    b_base = np.array([e.b for e in base_ests])
    u_base = np.array([e.u_M for e in base_ests])

    rng = np.random.default_rng(20261206)
    samples = []
    max_z_rel = 0.0
    max_b_rel = 0.0
    max_u_err = 0.0

    for idx in range(10):
        G, tilt_deg, yaw_deg = random_gauge_rotation(rng, max_tilt_deg=10.0)
        R_pert = np.einsum("ij,njk->nik", G, pose_R)
        p_pert = (G @ pose_p.T).T
        pert_ests = run_observer_offline(imu_t, imu_acc, imu_gyr, pose_t, R_pert, p_pert, ObserverConfig())

        z_pert = np.array([e.diag["z_body"] for e in pert_ests])
        b_pert = np.array([e.b for e in pert_ests])
        u_pert = np.array([e.u_M for e in pert_ests])
        u_expected = (G @ u_base.T).T

        z_rel = float(np.max(np.linalg.norm(z_pert - z_base, axis=1) / np.maximum(np.linalg.norm(z_base, axis=1), 1e-12)))
        b_abs = float(np.max(np.linalg.norm(b_pert - b_base, axis=1)))
        b_denom = np.maximum(np.linalg.norm(b_base, axis=1), 1e-6)
        b_rel = float(np.max(np.linalg.norm(b_pert - b_base, axis=1) / b_denom))
        u_err = float(np.max(np.linalg.norm(u_pert - u_expected, axis=1)))

        max_z_rel = max(max_z_rel, z_rel)
        max_b_rel = max(max_b_rel, b_rel)
        max_u_err = max(max_u_err, u_err)

        samples.append({
            "sample": idx,
            "tilt_deg": round(tilt_deg, 3),
            "yaw_deg": round(yaw_deg, 3),
            "max_z_rel_diff": z_rel,
            "max_b_abs_diff": b_abs,
            "max_b_rel_diff": b_rel,
            "max_u_equiv_err": u_err,
        })

    passed = (max_z_rel <= 1e-9) and (max_b_rel <= 1e-9) and (max_u_err <= 1e-6)
    out = {
        "test": "E4-1",
        "seq": seq,
        "run": "C0/Beltway1/rep1",
        "n_windows": len(base_ests),
        "n_samples": len(samples),
        "max_z_rel_diff": max_z_rel,
        "max_b_rel_diff": max_b_rel,
        "max_u_equiv_err": max_u_err,
        "thresholds": {"z_rel": 1e-9, "b_rel": 1e-9, "u_err": 1e-6},
        "samples": samples,
        "verdict": "SUPPORT" if passed else "FALSIFIED",
    }
    out_path = OUT_E4_ROOT / "e4_1.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "samples"}, indent=2))


if __name__ == "__main__":
    main()
