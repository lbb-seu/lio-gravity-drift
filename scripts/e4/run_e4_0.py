#!/usr/bin/env python3
"""E4-0: Synthetic self-test for T3 Gauge-Invariant Gravity Observer.

Generates a 3D trajectory with turns, road grades (pitch/roll), constant
accelerometer bias b_a, arc-length-drifting map tilt (D_theta = 1e-2 deg^2/m),
and IMU noise matching config scale. Feeds raw IMU and LIO poses through the
exact incremental API (`Observer.push_imu` / `Observer.push_pose`).

Locked criterion (PRELOCK_E4.md):
  - Mean normalized NEES of theta_hat and b_hat both in [1/3, 3]
  - Endpoint errors of theta_hat and b_hat within 3-sigma
"""

from __future__ import annotations

import json
import pathlib
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/gauge")
from observer_core import Observer, ObserverConfig, exp_so3, u_to_theta


def euler_zyx_to_R(roll: float, pitch: float, yaw: float) -> np.ndarray:
    cr, sr = np.cos(roll), np.sin(roll)
    cp, sp = np.cos(pitch), np.sin(pitch)
    cy, sy = np.cos(yaw), np.sin(yaw)
    return np.array([
        [cy * cp, cy * sp * sr - sy * cr, cy * sp * cr + sy * sr],
        [sy * cp, sy * sp * sr + cy * cr, sy * sp * cr - cy * sr],
        [-sp, cp * sr, cp * cr],
    ], dtype=np.float64)


def run_single_trial(seed: int = 42) -> dict:
    rng = np.random.default_rng(seed)

    # Simulation timing
    T_total = 180.0
    dt_imu = 0.004   # 250 Hz
    dt_lidar = 0.1   # 10 Hz
    n_imu = int(round(T_total / dt_imu)) + 1
    t_imu = np.arange(n_imu) * dt_imu

    # Smooth trajectory in inertial world W (+Z up):
    # Varying speed, multiple 90/180 deg turns, and gentle pitch/roll grades
    yaw = np.zeros(n_imu)
    yaw_rate = np.zeros(n_imu)
    for t0, dur, ang_deg in [
        (15.0, 10.0, 90.0),
        (45.0, 12.0, 180.0),
        (85.0, 10.0, -90.0),
        (120.0, 12.0, -180.0),
        (155.0, 10.0, 90.0),
    ]:
        mask = (t_imu >= t0) & (t_imu <= t0 + dur)
        phase = (t_imu[mask] - t0) / dur
        # Smooth raised-cosine angular rate profile
        yaw_rate[mask] += np.deg2rad(ang_deg) * (1.0 - np.cos(2.0 * np.pi * phase)) / dur
    yaw = np.cumsum(yaw_rate) * dt_imu

    pitch = np.deg2rad(3.5) * np.sin(2.0 * np.pi * t_imu / 70.0)
    roll = np.deg2rad(1.8) * np.sin(2.0 * np.pi * t_imu / 55.0 + 0.7)

    # Smooth forward speed v(t) in [5, 10] m/s
    speed = 7.5 + 2.5 * np.sin(2.0 * np.pi * t_imu / 40.0)

    # Integrate world position p_W(t)
    v_W = np.zeros((n_imu, 3))
    R_WI = np.zeros((n_imu, 3, 3))
    for k in range(n_imu):
        R_k = euler_zyx_to_R(roll[k], pitch[k], yaw[k])
        R_WI[k] = R_k
        v_W[k] = R_k @ np.array([speed[k], 0.0, 0.0])

    p_W = np.zeros((n_imu, 3))
    p_W[1:] = np.cumsum(0.5 * (v_W[:-1] + v_W[1:]) * dt_imu, axis=0)

    # Exact numerical world acceleration a_W and body angular velocity omega_I
    a_W = np.gradient(v_W, dt_imu, axis=0)
    omega_I = np.zeros((n_imu, 3))
    for k in range(n_imu - 1):
        dR = R_WI[k].T @ R_WI[k + 1]
        # log(dR) / dt
        w_vec = np.array([dR[2, 1] - dR[1, 2], dR[0, 2] - dR[2, 0], dR[1, 0] - dR[0, 1]]) * 0.5 / dt_imu
        omega_I[k] = w_vec
    omega_I[-1] = omega_I[-2]

    # Constant accelerometer bias (within P_b(0) = (0.2)^2)
    b_true = np.array([0.12, -0.09], dtype=np.float64)
    b_true_3d = np.array([b_true[0], b_true[1], 0.0], dtype=np.float64)

    # IMU noise (continuous PSD from config: acc_cov=0.1 -> S_a=0.1*(dt) or realistic 1e-3;
    # here use S_a = 1e-3 (m/s^2)^2/Hz => per-sample std = sqrt(S_a/dt) = 0.5 m/s^2,
    # gyr S_g = 1e-5 rad^2/s => per-sample std = 0.05 rad/s, plus LIO pos noise 0.005 m)
    g0 = 9.81
    e_z = np.array([0.0, 0.0, 1.0])
    # FAST-LIO2 config: acc_cov = 0.1, gyr_cov = 0.1 (discrete-equivalent stds)
    # Using S_a = 0.1 * dt_imu = 4e-4 (m/s^2)^2/Hz -> per-sample std = sqrt(0.1) = 0.316 m/s^2
    # Wait: per-sample std = sqrt(acc_cov) = 0.316 m/s^2 at 250 Hz corresponds to S_a = 0.1 * 0.004 = 4e-4
    sigma_acc_sample = np.sqrt(0.1)    # 0.316 m/s^2 per 250 Hz sample (config acc_cov=0.1)
    sigma_gyr_sample = np.sqrt(1e-4)   # 0.01 rad/s per 250 Hz sample (realistic MEMS gyro)
    sigma_pos_lio = 0.005              # 5 mm LIO position noise

    f_true = np.einsum("nji,nj->ni", R_WI, a_W + g0 * e_z[None, :])
    f_meas = f_true + b_true_3d[None, :] + rng.normal(0.0, sigma_acc_sample, size=(n_imu, 3))
    w_meas = omega_I + rng.normal(0.0, sigma_gyr_sample, size=(n_imu, 3))

    # Map gauge tilt drifting by arc length: D_theta = 1e-2 deg^2/m
    D_theta_rad2_per_m = (np.deg2rad(1.0) ** 2) * 1.0e-2
    lidar_idx = np.arange(0, n_imu, int(round(dt_lidar / dt_imu)))
    n_lidar = len(lidar_idx)

    # Initial tilt error within P_theta(0) = (0.5 deg)^2
    th_true = np.zeros((n_lidar, 2))
    th_true[0] = rng.normal(0.0, np.deg2rad(0.3), size=2)
    for j in range(1, n_lidar):
        ds = float(np.linalg.norm(p_W[lidar_idx[j]] - p_W[lidar_idx[j - 1]]))
        th_true[j] = th_true[j - 1] + rng.normal(0.0, np.sqrt(D_theta_rad2_per_m * ds), size=2)

    # Construct LIO poses in tilted map frame M:
    # u^M_true = Exp([-th_x, -th_y, 0]_x) e_z => theta(u^M_true) ≈ th_true
    # Let R_MW(j) = Exp([-th_x, -th_y, 0]_x), then R_MI = R_MW @ R_WI, p_MI = R_MW @ p_W
    # Wait: if R_MW varies slowly, we must integrate p_MI locally along the map frame
    # (just like a real LIO whose map tilts incrementally) so local relative displacements
    # match true local motion rotated by R_MW(j):
    R_MI = np.zeros((n_lidar, 3, 3))
    p_MI = np.zeros((n_lidar, 3))
    u_M_true = np.zeros((n_lidar, 3))
    for j in range(n_lidar):
        idx = lidar_idx[j]
        R_MW = exp_so3(np.array([-th_true[j, 0], -th_true[j, 1], 0.0]))
        R_MI[j] = R_MW @ R_WI[idx]
        u_M_true[j] = R_MW @ e_z
        if j > 0:
            dp_W = p_W[idx] - p_W[lidar_idx[j - 1]]
            p_MI[j] = p_MI[j - 1] + R_MW @ dp_W
    p_MI_noisy = p_MI + rng.normal(0.0, sigma_pos_lio, size=(n_lidar, 3))

    # Run Observer via exact incremental API
    obs = Observer(ObserverConfig())
    ests = []
    imu_ptr = 0
    for j in range(n_lidar):
        t_j = float(t_imu[lidar_idx[j]])
        while imu_ptr < n_imu and t_imu[imu_ptr] <= t_j + 1e-12:
            obs.push_imu(float(t_imu[imu_ptr]), f_meas[imu_ptr], w_meas[imu_ptr])
            imu_ptr += 1
        est = obs.push_pose(t_j, R_MI[j], p_MI_noisy[j])
        if est is not None:
            # True tilt at window midpoint (and at causal end)
            j_end = j
            j_c = int(np.argmin(np.abs(t_imu[lidar_idx] - est.diag["t_c"])))
            th_t_end = u_to_theta(u_M_true[j_end])
            th_t_c = u_to_theta(u_M_true[j_c])
            e_th = est.theta - th_t_end
            e_b = est.b - b_true
            nees_th = float(0.5 * e_th @ np.linalg.inv(est.P) @ e_th)
            nees_b = float(0.5 * e_b @ np.linalg.inv(est.Pb) @ e_b)
            ests.append({
                "stamp": est.stamp,
                "e_th_deg": np.rad2deg(e_th).tolist(),
                "sigma_th_deg": np.rad2deg(np.sqrt(np.diag(est.P))).tolist(),
                "e_b": e_b.tolist(),
                "sigma_b": np.sqrt(np.diag(est.Pb)).tolist(),
                "nees_th": nees_th,
                "nees_b": nees_b,
            })

    nees_th_arr = np.array([x["nees_th"] for x in ests])
    nees_b_arr = np.array([x["nees_b"] for x in ests])
    last = ests[-1]

    end_th_z = [abs(last["e_th_deg"][k]) / last["sigma_th_deg"][k] for k in range(2)]
    end_b_z = [abs(last["e_b"][k]) / last["sigma_b"][k] for k in range(2)]
    end_th_maha = float(np.sqrt(2.0 * last["nees_th"]))
    end_b_maha = float(np.sqrt(2.0 * last["nees_b"]))

    passed = (
        (1.0 / 3.0 <= float(np.mean(nees_th_arr)) <= 3.0)
        and (1.0 / 3.0 <= float(np.mean(nees_b_arr)) <= 3.0)
        and max(end_th_z) <= 3.0
        and max(end_b_z) <= 3.0
    )

    return {
        "seed": seed,
        "n_windows": len(ests),
        "nees_theta_mean": float(np.mean(nees_th_arr)),
        "nees_theta_median": float(np.median(nees_th_arr)),
        "nees_b_mean": float(np.mean(nees_b_arr)),
        "nees_b_median": float(np.median(nees_b_arr)),
        "rms_theta_deg": float(np.sqrt(np.mean([e["e_th_deg"][0]**2 + e["e_th_deg"][1]**2 for e in ests]) / 2.0)),
        "rms_b_mps2": float(np.sqrt(np.mean([e["e_b"][0]**2 + e["e_b"][1]**2 for e in ests]) / 2.0)),
        "end_theta_err_deg": last["e_th_deg"],
        "end_theta_sigma_deg": last["sigma_th_deg"],
        "end_theta_z": end_th_z,
        "end_theta_maha": end_th_maha,
        "end_b_err_mps2": last["e_b"],
        "end_b_sigma_mps2": last["sigma_b"],
        "end_b_z": end_b_z,
        "end_b_maha": end_b_maha,
        "passed": passed,
    }


def main() -> None:
    seeds = list(range(10))
    trials = [run_single_trial(s) for s in seeds]
    mean_nees_th = float(np.mean([t["nees_theta_mean"] for t in trials]))
    mean_nees_b = float(np.mean([t["nees_b_mean"] for t in trials]))
    end_th_z_max = max(max(t["end_theta_z"]) for t in trials)
    end_b_z_max = max(max(t["end_b_z"]) for t in trials)
    ensemble_pass = (
        (1.0 / 3.0 <= mean_nees_th <= 3.0)
        and (1.0 / 3.0 <= mean_nees_b <= 3.0)
        and end_th_z_max <= 3.0
        and end_b_z_max <= 3.0
    )
    out = {
        "test": "E4-0",
        "criterion": "mean normalized NEES in [1/3, 3] for theta and b, endpoint error within 3 sigma",
        "ensemble_10seeds": {
            "seeds": seeds,
            "mean_nees_theta": mean_nees_th,
            "mean_nees_b": mean_nees_b,
            "max_end_theta_z": end_th_z_max,
            "max_end_b_z": end_b_z_max,
            "pass_count": sum(t["passed"] for t in trials),
            "total": len(trials),
        },
        "primary_seed_0": trials[0],
        "trials": trials,
        "verdict": "PASS" if ensemble_pass else "FAIL",
    }
    out_path = pathlib.Path("/project/outputs/e4/e4_0.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "trials"}, indent=2))


if __name__ == "__main__":
    main()
