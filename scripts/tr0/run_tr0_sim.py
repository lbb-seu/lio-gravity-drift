#!/usr/bin/env python3
"""TR-0: Offline Closed-Loop Simulation of Consistently Redesigned LIO Filter.

Pure offline Python, zero LIO execution, zero C++ edits.
Host: 9950x (container lio-lab, /project).
Outputs: /project/outputs/tr0/
"""

import json
import math
import pathlib
import sys
from typing import Dict, List, Tuple

import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/analysis")
sys.path.insert(0, "/project/scripts/vsm")

from eval_odyssey import associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R
import e2_verdict as V
import e3_predict as e3p
import eval_matched_kernel as vsm

REPO = pathlib.Path("/project")
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
OUT_DIR = REPO / "outputs/tr0"
OUT_DIR.mkdir(parents=True, exist_ok=True)

G_ACC = 9.81
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
J_SKEW = np.array([[0.0, -1.0], [1.0, 0.0]], dtype=np.float64)


def Rz2(psi: float) -> np.ndarray:
    c, s = math.cos(psi), math.sin(psi)
    return np.array([[c, -s], [s, c]], dtype=np.float64)


def load_beltway1_data(start_frame: int = 300) -> dict:
    seq = "Beltway1"
    sd = DATASET_ROOT / seq
    e3_rd = REPO / "outputs/e3/C0/Beltway1/rep1"
    e2_csv = REPO / "outputs/e2/Beltway1/M_GT_step1_v6/registrations.csv"

    # 1. Ground truth
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    dR_cal, cal_sha = load_gt_cal("odyssey", seq=seq)

    # 2. E3 C0 states & measured C0 drift (exact e3_predict.py logic)
    st = e3p.load_states(e3_rd)
    ie, ig = associate(st[:, 1], gt_t, 0.05)
    fidx = ig - 1
    keep = fidx >= 0
    st_a, fidx, ig = st[ie][keep], fidx[keep], ig[keep]
    R_e = quat_xyzw_to_R(st_a[:, 38:42])
    X = e3p.hand_eye(R_e, R_lvl[ig])
    k0 = int(np.where(fidx >= start_frame)[0][0])
    Rt = np.einsum("ij,kj,lk,nlm,mo->nio", R_lvl[ig[k0]], X, R_e[k0], R_e, X)
    eps_meas = e3p.logR(np.einsum("nij,nkj->nik", Rt, R_lvl[ig]))[:, :2]
    meas_c0 = {int(f): eps_meas[i] for i, f in enumerate(fidx) if f >= start_frame}

    # 3. E2 offline beta_k
    D = V.load(str(e2_csv), "real", keep_low_speed=True)
    full = D[("FULL", "full")]
    beta_map = {
        int(f): np.array([float(r["e_roll"]), float(r["e_pitch"]), float(r["e_yaw"])], dtype=np.float64)
        for f, r in full.items()
    }

    # 4. E3 C0 age kernel w_k(a)
    A = e3p.load_ages(e3_rd)
    e2f = {round(float(st_a[i, 1]), 4): int(fidx[i]) for i in range(len(st_a))}
    w_map = {}
    for t, (a, c) in A.items():
        f = e2f.get(round(float(t), 4))
        if f is not None and c.sum() > 0:
            w_map[f] = (a.astype(int), (c / c.sum()).astype(np.float64))

    # 5. VS-M W=5 matched-kernel gravity error epsilon_k (LIO velocity)
    st_vsm = vsm.load_states_clean(e3_rd / "states.csv")
    ti, gyr, acc = vsm.load_m300_imu(sd / "m300/imu.txt")
    rec = vsm.reconstruct_scan_records(st_vsm, ti, gyr, acc)
    u_true, _, _, _, in_gt, speed_gt, _ = vsm.interp_gt_at_scans(
        rec["t_end"], gt_t, p_lvl, R_lvl, dR_cal
    )
    _, g_mat, _, valid_vsm = vsm.compute_observations(
        rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], rec["v_b"], rec["has_vel"], 5
    )
    # Map VS-M scan index to GT frame index fidx
    ie_v, ig_v = associate(rec["t_end"], gt_t, 0.05)
    eps_grav_map = {}
    valid_grav_map = {}
    for idx_s, idx_g in zip(ie_v, ig_v):
        f = int(idx_g) - 1
        if f < 0:
            continue
        if in_gt[idx_s] and valid_vsm[idx_s]:
            er, ep, _ = vsm.horizontal_dir_error_deg(
                g_mat[idx_s : idx_s + 1], u_true[idx_s : idx_s + 1], np.array([True])
            )
            eps_grav_map[f] = np.array([er[0] * DEG2RAD, ep[0] * DEG2RAD], dtype=np.float64)
            valid_grav_map[f] = True
        else:
            valid_grav_map[f] = False

    # Build aligned arrays for frames [start_frame .. f_end]
    f_end = max(meas_c0.keys())
    frames = np.arange(start_frame, f_end + 1, dtype=int)
    n = len(frames)

    R_lvl_arr = np.zeros((n, 3, 3), dtype=np.float64)
    psi_arr = np.zeros(n, dtype=np.float64)
    dt_arr = np.full(n, 0.1, dtype=np.float64)
    ds_arr = np.zeros(n, dtype=np.float64)
    dp_xy = np.zeros((n, 2), dtype=np.float64)
    beta_arr = np.zeros((n, 3), dtype=np.float64)
    has_beta = np.zeros(n, dtype=bool)
    eps_body = np.zeros((n, 2), dtype=np.float64)
    has_grav = np.zeros(n, dtype=bool)
    meas_arr = np.full((n, 2), np.nan, dtype=np.float64)

    lvl_lookup = {int(f): R_lvl[ig[i] - 1 if ig[i] > 0 else 0] for i, f in enumerate(fidx)}

    for k, f in enumerate(frames):
        Rw = lvl_lookup.get(int(f), R_lvl[min(int(f), len(R_lvl) - 1)])
        R_lvl_arr[k] = Rw
        psi_arr[k] = math.atan2(Rw[1, 0], Rw[0, 0])
        if f > 0 and f < len(gt_t):
            dt_arr[k] = max(float(gt_t[f] - gt_t[f - 1]), 1e-3)
            dxy = p_lvl[f, :2] - p_lvl[f - 1, :2]
            dp_xy[k] = dxy
            ds_arr[k] = float(np.linalg.norm(p_lvl[f] - p_lvl[f - 1]))
        if int(f) in beta_map:
            beta_arr[k] = beta_map[int(f)]
            has_beta[k] = True
        if valid_grav_map.get(int(f), False):
            eps_body[k] = eps_grav_map[int(f)]
            has_grav[k] = True
        if int(f) in meas_c0:
            meas_arr[k] = meas_c0[int(f)]

    # Statistics of beta and epsilon_k (for honest filter R setting)
    beta_rms = np.sqrt(np.mean(beta_arr[has_beta, :2] ** 2, axis=0))
    beta_std = np.std(beta_arr[has_beta, :2], axis=0)
    beta_mean = np.mean(beta_arr[has_beta, :2], axis=0)
    eps_std = np.std(eps_body[has_grav], axis=0)
    eps_rms = np.sqrt(np.mean(eps_body[has_grav] ** 2, axis=0))

    return {
        "frames": frames,
        "start_frame": start_frame,
        "R_lvl": R_lvl_arr,
        "psi": psi_arr,
        "dt": dt_arr,
        "ds": ds_arr,
        "dp_xy": dp_xy,
        "beta": beta_arr,
        "has_beta": has_beta,
        "w_map": w_map,
        "eps_body": eps_body,
        "has_grav": has_grav,
        "meas_c0": meas_arr,
        "stats": {
            "beta_mean_deg": (beta_mean * RAD2DEG).tolist(),
            "beta_std_deg": (beta_std * RAD2DEG).tolist(),
            "beta_rms_deg": (beta_rms * RAD2DEG).tolist(),
            "eps_std_deg": (eps_std * RAD2DEG).tolist(),
            "eps_rms_deg": (eps_rms * RAD2DEG).tolist(),
        },
        "beta_rms_rad": beta_rms,
        "eps_std_rad": eps_std,
        "gt_cal_sha256": cal_sha,
    }


def generate_bias_trajectory(n: int, dt: np.ndarray, scenario: str, seed: int = 42) -> np.ndarray:
    b_true = np.zeros((n, 2), dtype=np.float64)
    if scenario == "M300":
        return b_true
    elif scenario == "MEMS":
        rng = np.random.default_rng(seed)
        signs = rng.choice([-1.0, 1.0], size=2)
        b0 = signs * (2.0e-3 * G_ACC)
        sigma_rw = (1.0e-3 * G_ACC) / math.sqrt(1000.0)  # m/s^2 / sqrt(s)
        b_true[0] = b0
        for k in range(1, n):
            b_true[k] = b_true[k - 1] + rng.normal(0.0, sigma_rw * math.sqrt(dt[k]), size=2)
        return b_true
    else:
        raise ValueError(f"Unknown scenario: {scenario}")


def run_simulation(
    data: dict,
    mode: str,
    scenario: str,
    seed: int = 42,
    ekf_params: dict = None,
    vag_alpha: float = 0.05,
) -> dict:
    frames = data["frames"]
    start_frame = data["start_frame"]
    n = len(frames)
    R_lvl = data["R_lvl"]
    psi = data["psi"]
    dt = data["dt"]
    ds = data["ds"]
    dp_xy = data["dp_xy"]
    beta = data["beta"]
    has_beta = data["has_beta"]
    w_map = data["w_map"]
    eps_body = data["eps_body"]
    has_grav = data["has_grav"]

    b_true = generate_bias_trajectory(n, dt, scenario, seed=seed)

    # Plant gyro noise (only used for EKF prediction realism; zero in open_loop)
    rng_gyro = np.random.default_rng(seed + 10000)
    if ekf_params is None:
        ekf_params = default_ekf_params(scenario, data["beta_rms_rad"], data["eps_std_rad"])

    sigma_gyro = ekf_params["sigma_gyro_rad_sqrt_s"]

    # Inserted map tilt error history (indexed by frame number f)
    theta_ins: Dict[int, np.ndarray] = {}

    # Outputs
    phi_est = np.zeros((n, 2), dtype=np.float64)
    Theta_est = np.zeros((n, 2), dtype=np.float64)
    b_est = np.zeros((n, 2), dtype=np.float64)
    P_phi = np.zeros((n, 2, 2), dtype=np.float64)
    nees_raw = np.zeros(n, dtype=np.float64)
    nees_norm = np.zeros(n, dtype=np.float64)

    # EKF state x = [phi (2), Theta (2), b_xy (2)]
    x = np.zeros(6, dtype=np.float64)
    P = np.diag([
        ekf_params["sigma_phi0_rad"] ** 2,
        ekf_params["sigma_phi0_rad"] ** 2,
        ekf_params["sigma_Theta0_rad"] ** 2,
        ekf_params["sigma_Theta0_rad"] ** 2,
        ekf_params["sigma_b0_mps2"] ** 2,
        ekf_params["sigma_b0_mps2"] ** 2,
    ])
    H_lidar = np.array([
        [1.0, 0.0, -1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, -1.0, 0.0, 0.0],
    ], dtype=np.float64)
    I6 = np.eye(6, dtype=np.float64)

    q_Theta = ekf_params["q_Theta_rad2_per_m"]
    q_b = ekf_params["q_b_mps2_2_per_s"]
    R_lidar_body = np.diag(ekf_params["sigma_lidar_rad"] ** 2)
    R_grav_body = np.diag(ekf_params["sigma_grav_rad"] ** 2)

    for k in range(n):
        f = int(frames[k])
        # 1. Local map tilt from previously inserted points (E3 ratchet)
        if f in w_map:
            ages, weights = w_map[f]
            prev = np.array(
                [theta_ins.get(f - int(a), np.zeros(2)) if (f - int(a)) >= start_frame else np.zeros(2) for a in ages],
                dtype=np.float64,
            )
            map_pts_tilt = (weights[:, None] * prev).sum(axis=0)
        else:
            map_pts_tilt = theta_ins.get(f - 1, np.zeros(2))

        # Raw LiDAR registration pose error: map_pts_tilt + (R_lvl @ beta)[:2]
        if has_beta[k]:
            z_lidar = map_pts_tilt + (R_lvl[k] @ beta[k])[:2]
        else:
            z_lidar = map_pts_tilt.copy()

        # Gravity observation in world frame:
        # z_grav_W = phi_true - (1/g) Rz(psi) J b_true - Rz(psi) eps_body
        Rz = Rz2(psi[k])
        z_grav = -(1.0 / G_ACC) * (Rz @ (J_SKEW @ b_true[k])) - (Rz @ eps_body[k])

        if mode == "open_loop":
            theta_post = z_lidar
            theta_ins[f] = theta_post
            phi_est[k] = theta_post

        elif mode == "vag":
            if has_grav[k]:
                theta_post = (1.0 - vag_alpha) * z_lidar + vag_alpha * z_grav
            else:
                theta_post = z_lidar
            theta_ins[f] = theta_post
            phi_est[k] = theta_post

        elif mode == "ekf":
            # Predict
            if k > 0:
                w_gyro = rng_gyro.normal(0.0, sigma_gyro * math.sqrt(dt[k]), size=2)
                x[0:2] = x[0:2] + w_gyro
                Q = np.diag([
                    (sigma_gyro ** 2) * dt[k],
                    (sigma_gyro ** 2) * dt[k],
                    q_Theta * ds[k],
                    q_Theta * ds[k],
                    q_b * dt[k],
                    q_b * dt[k],
                ])
                P = P + Q

            # LiDAR update: z_lidar = phi - Theta + v_lidar
            if has_beta[k] or k > 0:
                R_l = Rz @ R_lidar_body @ Rz.T
                y_l = z_lidar - (H_lidar @ x)
                S_l = H_lidar @ P @ H_lidar.T + R_l
                K_l = P @ H_lidar.T @ np.linalg.inv(S_l)
                x = x + K_l @ y_l
                IKH = I6 - K_l @ H_lidar
                P = IKH @ P @ IKH.T + K_l @ R_l @ K_l.T

            # Gravity update: z_grav = phi - (1/g) Rz J b_xy + v_grav
            if has_grav[k]:
                H_g = np.zeros((2, 6), dtype=np.float64)
                H_g[:, 0:2] = np.eye(2)
                H_g[:, 4:6] = -(1.0 / G_ACC) * (Rz @ J_SKEW)
                R_g = Rz @ R_grav_body @ Rz.T
                y_g = z_grav - (H_g @ x)
                S_g = H_g @ P @ H_g.T + R_g
                K_g = P @ H_g.T @ np.linalg.inv(S_g)
                x = x + K_g @ y_g
                IKH = I6 - K_g @ H_g
                P = IKH @ P @ IKH.T + K_g @ R_g @ K_g.T

            P = 0.5 * (P + P.T)
            theta_post = x[0:2].copy()
            theta_ins[f] = theta_post
            phi_est[k] = theta_post
            Theta_est[k] = x[2:4].copy()
            b_est[k] = x[4:6].copy()
            P_phi[k] = P[0:2, 0:2].copy()
            e_phi = theta_post  # since phi_true = 0
            n2 = float(e_phi @ np.linalg.solve(P[0:2, 0:2], e_phi))
            nees_raw[k] = n2
            nees_norm[k] = 0.5 * n2
        else:
            raise ValueError(f"Unknown mode: {mode}")

    # Predicted Z drift by integrating tilt error along horizontal trajectory:
    # dz_k = phi_x * dy - phi_y * dx
    dz = phi_est[:, 0] * dp_xy[:, 1] - phi_est[:, 1] * dp_xy[:, 0]
    z_drift = np.cumsum(dz)

    return {
        "phi_deg": phi_est * RAD2DEG,
        "Theta_deg": Theta_est * RAD2DEG,
        "b_est_mps2": b_est,
        "b_true_mps2": b_true,
        "P_phi_deg2": P_phi * (RAD2DEG ** 2),
        "nees_raw": nees_raw,
        "nees_norm": nees_norm,
        "z_drift_m": z_drift,
        "ekf_params": ekf_params,
    }


def default_ekf_params(scenario: str, beta_rms_rad: np.ndarray, eps_std_rad: np.ndarray) -> dict:
    if scenario == "M300":
        sigma_gyro_deg = 0.01       # deg / sqrt(s), tactical/industrial M300
        sigma_b0_mg = 0.5           # mg, honest M300 residual prior
        sigma_brw_mg_1000s = 0.1    # mg / sqrt(1000 s)
    elif scenario == "MEMS":
        sigma_gyro_deg = 0.03       # deg / sqrt(s), automotive MEMS
        sigma_b0_mg = 2.0           # mg, matches injected +-2 mg spec
        sigma_brw_mg_1000s = 1.0    # mg / sqrt(1000 s), matches injected RW spec
    else:
        raise ValueError(scenario)

    # q_Theta from ballistic drift scale: mu^2 * L_corr = (0.0025 deg/m)^2 * 40 m = 2.5e-4 deg^2/m
    q_Theta_deg2_per_m = 2.5e-4

    return {
        "scenario": scenario,
        "sigma_gyro_deg_sqrt_s": sigma_gyro_deg,
        "sigma_gyro_rad_sqrt_s": sigma_gyro_deg * DEG2RAD,
        "q_Theta_deg2_per_m": q_Theta_deg2_per_m,
        "q_Theta_rad2_per_m": q_Theta_deg2_per_m * (DEG2RAD ** 2),
        "sigma_b0_mg": sigma_b0_mg,
        "sigma_b0_mps2": sigma_b0_mg * 1e-3 * G_ACC,
        "sigma_brw_mg_sqrt_1000s": sigma_brw_mg_1000s,
        "q_b_mps2_2_per_s": ((sigma_brw_mg_1000s * 1e-3 * G_ACC) ** 2) / 1000.0,
        "sigma_phi0_deg": 0.05,
        "sigma_phi0_rad": 0.05 * DEG2RAD,
        "sigma_Theta0_deg": 0.05,
        "sigma_Theta0_rad": 0.05 * DEG2RAD,
        "sigma_lidar_deg": (beta_rms_rad * RAD2DEG).tolist(),
        "sigma_lidar_rad": beta_rms_rad.copy(),
        "sigma_grav_deg": (eps_std_rad * RAD2DEG).tolist(),
        "sigma_grav_rad": eps_std_rad.copy(),
    }


def summarize_metrics(sim: dict, ds: np.ndarray, split_by_dist: bool = False) -> dict:
    phi = sim["phi_deg"]
    norm = np.linalg.norm(phi, axis=1)
    n = len(norm)
    if split_by_dist:
        s = np.cumsum(ds)
        mid = int(np.searchsorted(s, 0.5 * s[-1]))
    else:
        mid = n // 2
    p95_first = float(np.percentile(norm[:mid], 95))
    p95_second = float(np.percentile(norm[mid:], 95))
    z = sim["z_drift_m"]
    return {
        "n_frames": n,
        "rms_2d_deg": float(np.sqrt(np.mean(norm ** 2))),
        "rms_roll_deg": float(np.sqrt(np.mean(phi[:, 0] ** 2))),
        "rms_pitch_deg": float(np.sqrt(np.mean(phi[:, 1] ** 2))),
        "end_2d_deg": float(norm[-1]),
        "end_roll_deg": float(phi[-1, 0]),
        "end_pitch_deg": float(phi[-1, 1]),
        "p95_all_deg": float(np.percentile(norm, 95)),
        "p95_first_half_deg": p95_first,
        "p95_second_half_deg": p95_second,
        "growth_ratio_ok": bool(p95_second <= 1.2 * p95_first + 0.05),
        "growth_abs_ok": bool(p95_second <= p95_first + 0.05),
        "nees_raw_mean": float(np.mean(sim["nees_raw"])),
        "nees_norm_mean": float(np.mean(sim["nees_norm"])),
        "nees_raw_median": float(np.median(sim["nees_raw"])),
        "nees_norm_median": float(np.median(sim["nees_norm"])),
        "sigma_phi_mean_deg": float(np.mean(np.sqrt(sim["P_phi_deg2"][:, 0, 0] + sim["P_phi_deg2"][:, 1, 1]))),
        "z_rmse_m": float(np.sqrt(np.mean(z ** 2))),
        "z_end_m": float(z[-1]),
        "z_max_abs_m": float(np.max(np.abs(z))),
        "b_true_norm_mean_mg": float(np.mean(np.linalg.norm(sim["b_true_mps2"], axis=1)) / G_ACC * 1e3),
        "b_err_rms_mg": float(
            np.sqrt(np.mean(np.sum((sim["b_est_mps2"] - sim["b_true_mps2"]) ** 2, axis=1))) / G_ACC * 1e3
        ),
        "b_err_end_mg": float(
            np.linalg.norm(sim["b_est_mps2"][-1] - sim["b_true_mps2"][-1]) / G_ACC * 1e3
        ),
    }


def check_s0_gate(data: dict, sim_c0: dict) -> dict:
    P = sim_c0["phi_deg"]
    M = data["meas_c0"] * RAD2DEG
    valid = np.all(np.isfinite(M), axis=1)
    P, M = P[valid], M[valid]
    sm = lambda x: np.array([np.convolve(x[:, j], np.ones(100) / 100.0, "valid") for j in range(2)]).T
    Ps, Ms = sm(P), sm(M)

    out = {}
    ok_all = True
    for j, ax in enumerate(("roll", "pitch")):
        corr10s = float(np.corrcoef(Ps[:, j], Ms[:, j])[0, 1])
        corr_raw = float(np.corrcoef(P[:, j], M[:, j])[0, 1])
        ratio = float(P[-1, j] / M[-1, j])
        ok = (corr10s >= 0.9) and (0.5 <= ratio <= 2.0)
        ok_all = ok_all and ok
        out[ax] = {
            "pred_end_deg": float(P[-1, j]),
            "meas_end_deg": float(M[-1, j]),
            "ratio": ratio,
            "corr10s": corr10s,
            "corr_raw": corr_raw,
            "pass": ok,
        }
    norm_p = np.linalg.norm(P, axis=1)
    norm_m = np.linalg.norm(M, axis=1)
    out["norm_2d"] = {
        "pred_end_deg": float(norm_p[-1]),
        "meas_end_deg": float(norm_m[-1]),
        "ratio": float(norm_p[-1] / norm_m[-1]),
        "corr": float(np.corrcoef(norm_p, norm_m)[0, 1]),
    }
    out["pass"] = ok_all
    return out


def build_straight_20km_data(bw_data: dict, seed: int = 123) -> dict:
    rng = np.random.default_rng(seed)
    v = 15.0        # m/s
    dt_val = 0.1    # s
    ds_val = v * dt_val  # 1.5 m/frame
    n = int(math.ceil(20000.0 / ds_val)) + 1  # 13335 frames = 20001 m
    frames = np.arange(n, dtype=int)

    # 1. Empirical straight-road age kernel from Beltway1 highway straight segments
    straight_segs = [(259, 392), (425, 492), (724, 864), (912, 969)]
    age_accum: Dict[int, float] = {}
    n_k = 0
    for s0, s1 in straight_segs:
        for f in range(s0, s1):
            if f in bw_data["w_map"]:
                ages, weights = bw_data["w_map"][f]
                for a, w in zip(ages, weights):
                    if a >= 1:
                        age_accum[int(a)] = age_accum.get(int(a), 0.0) + float(w)
                n_k += 1
    ages_sorted = np.array(sorted(age_accum.keys()), dtype=int)
    w_emp = np.array([age_accum[int(a)] for a in ages_sorted], dtype=np.float64)
    w_emp /= w_emp.sum()
    mean_age = float((ages_sorted * w_emp).sum())
    w_map = {int(f): (ages_sorted, w_emp) for f in frames}

    # 2. Ballistic beta_k: mu = 0.0025 deg/m + E2 AR(1) noise
    mu_deg_per_m = 0.0025
    beta_mean_pitch_rad = (mu_deg_per_m * mean_age * ds_val) * DEG2RAD
    # E2 noise std & correlation time tau_int ~ 3.0 s (30 frames)
    sigma_b = np.array(bw_data["stats"]["beta_std_deg"]) * DEG2RAD
    phi_ar = math.exp(-dt_val / 3.0)
    innov_scale = math.sqrt(1.0 - phi_ar ** 2)
    beta_noise = np.zeros((n, 2), dtype=np.float64)
    beta_noise[0] = rng.normal(0.0, sigma_b)
    for k in range(1, n):
        beta_noise[k] = phi_ar * beta_noise[k - 1] + rng.normal(0.0, innov_scale * sigma_b)
    beta_arr = np.zeros((n, 3), dtype=np.float64)
    beta_arr[:, 0] = beta_noise[:, 0]
    beta_arr[:, 1] = beta_mean_pitch_rad + beta_noise[:, 1]

    # 3. Block-resample epsilon_k from Beltway1 straight moving segments
    bw_frames = bw_data["frames"]
    bw_eps = bw_data["eps_body"]
    bw_has = bw_data["has_grav"]
    straight_blocks: List[np.ndarray] = []
    block_len = 30  # 3.0 s blocks preserving W=5 autocorrelation
    for s0, s1 in [(259, 392), (425, 492), (724, 864), (912, 969), (1245, 1336)]:
        idx = np.where((bw_frames >= s0) & (bw_frames < s1) & bw_has)[0]
        if len(idx) >= block_len:
            seg = bw_eps[idx]
            for b0 in range(0, len(seg) - block_len + 1, block_len // 2):
                straight_blocks.append(seg[b0 : b0 + block_len])

    eps_body = np.zeros((n, 2), dtype=np.float64)
    pos = 0
    while pos < n:
        blk = straight_blocks[int(rng.integers(0, len(straight_blocks)))]
        take = min(len(blk), n - pos)
        eps_body[pos : pos + take] = blk[:take]
        pos += take

    R_lvl = np.broadcast_to(np.eye(3, dtype=np.float64), (n, 3, 3)).copy()
    psi = np.zeros(n, dtype=np.float64)
    dt = np.full(n, dt_val, dtype=np.float64)
    ds = np.full(n, ds_val, dtype=np.float64)
    ds[0] = 0.0
    dp_xy = np.zeros((n, 2), dtype=np.float64)
    dp_xy[1:, 0] = ds_val

    return {
        "frames": frames,
        "start_frame": 0,
        "R_lvl": R_lvl,
        "psi": psi,
        "dt": dt,
        "ds": ds,
        "dp_xy": dp_xy,
        "beta": beta_arr,
        "has_beta": np.ones(n, dtype=bool),
        "w_map": w_map,
        "eps_body": eps_body,
        "has_grav": np.ones(n, dtype=bool),
        "beta_rms_rad": np.sqrt(np.mean(beta_arr[:, :2] ** 2, axis=0)),
        "eps_std_rad": np.std(eps_body, axis=0),
        "meta": {
            "distance_m": float(ds.sum()),
            "duration_s": float(dt.sum()),
            "speed_mps": v,
            "mean_age_frames": mean_age,
            "mu_deg_per_m": mu_deg_per_m,
            "beta_mean_pitch_deg": beta_mean_pitch_rad * RAD2DEG,
            "n_straight_blocks": len(straight_blocks),
            "block_len_frames": block_len,
            "eps_resampled_mean_deg": (np.mean(eps_body, axis=0) * RAD2DEG).tolist(),
            "eps_resampled_std_deg": (np.std(eps_body, axis=0) * RAD2DEG).tolist(),
        },
    }


def main():
    print("=== TR-0: Loading Beltway1 data ===")
    bw = load_beltway1_data(start_frame=300)
    print("Beltway1 stats:", json.dumps(bw["stats"], indent=2))

    # --- S0 Sanity Gate ---
    print("\n=== S0: Open-loop Ratchet Sanity Gate ===")
    sim_bw_c0 = run_simulation(bw, mode="open_loop", scenario="M300")
    s0 = check_s0_gate(bw, sim_bw_c0)
    print(json.dumps(s0, indent=2))
    if not s0["pass"]:
        print("FATAL: S0 gate FAILED! Stopping as required.")
        (OUT_DIR / "tr0_s0_fail.json").write_text(json.dumps(s0, indent=2) + "\n", encoding="utf-8")
        sys.exit(1)
    print("S0 GATE: PASS")

    # --- Beltway1 Experiments (M300 & MEMS) ---
    results = {
        "host": "9950x",
        "beltway1_stats": bw["stats"],
        "gt_cal_sha256": bw["gt_cal_sha256"],
        "S0": s0,
        "beltway1": {},
        "straight_20km": {},
        "mems_mc_20seeds": {},
    }

    m_bw_c0 = summarize_metrics(sim_bw_c0, bw["ds"])
    results["beltway1"]["C0_open_loop"] = m_bw_c0

    for scen in ("M300", "MEMS"):
        sim_ekf = run_simulation(bw, mode="ekf", scenario=scen, seed=42)
        sim_vag = run_simulation(bw, mode="vag", scenario=scen, seed=42, vag_alpha=0.05)
        results["beltway1"][f"EKF_{scen}"] = summarize_metrics(sim_ekf, bw["ds"])
        results["beltway1"][f"VAG_{scen}"] = summarize_metrics(sim_vag, bw["ds"])
        if scen == "M300":
            results["ekf_params_M300"] = {
                k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in sim_ekf["ekf_params"].items()
            }
        else:
            results["ekf_params_MEMS"] = {
                k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in sim_ekf["ekf_params"].items()
            }

    # --- 20 km Straight Road Experiments ---
    print("\n=== Building 20 km Straight Road ===")
    st20 = build_straight_20km_data(bw, seed=123)
    results["straight_20km_meta"] = st20["meta"]
    print("20km meta:", json.dumps(st20["meta"], indent=2))

    sim_s20_c0 = run_simulation(st20, mode="open_loop", scenario="M300")
    results["straight_20km"]["C0_open_loop"] = summarize_metrics(sim_s20_c0, st20["ds"], split_by_dist=True)

    for scen in ("M300", "MEMS"):
        # Use Beltway1 honest R stats (not peeking at 20km!)
        p_honest = default_ekf_params(scen, bw["beta_rms_rad"], bw["eps_std_rad"])
        sim_ekf = run_simulation(st20, mode="ekf", scenario=scen, seed=42, ekf_params=p_honest)
        sim_vag = run_simulation(st20, mode="vag", scenario=scen, seed=42, vag_alpha=0.05)
        results["straight_20km"][f"EKF_{scen}"] = summarize_metrics(sim_ekf, st20["ds"], split_by_dist=True)
        results["straight_20km"][f"VAG_{scen}"] = summarize_metrics(sim_vag, st20["ds"], split_by_dist=True)

    # --- 20-seed Monte Carlo check for MEMS (Beltway1 & 20 km) ---
    mc_bw, mc_s20 = [], []
    p_mems = default_ekf_params("MEMS", bw["beta_rms_rad"], bw["eps_std_rad"])
    for s in range(42, 62):
        mc_bw.append(summarize_metrics(run_simulation(bw, mode="ekf", scenario="MEMS", seed=s, ekf_params=p_mems), bw["ds"]))
        mc_s20.append(summarize_metrics(run_simulation(st20, mode="ekf", scenario="MEMS", seed=s, ekf_params=p_mems), st20["ds"], split_by_dist=True))

    def agg_mc(lst):
        keys = ["rms_2d_deg", "end_2d_deg", "p95_first_half_deg", "p95_second_half_deg", "nees_raw_mean", "nees_norm_mean", "z_rmse_m"]
        return {
            k: {
                "mean": float(np.mean([x[k] for x in lst])),
                "std": float(np.std([x[k] for x in lst])),
                "min": float(np.min([x[k] for x in lst])),
                "max": float(np.max([x[k] for x in lst])),
            }
            for k in keys
        }

    results["mems_mc_20seeds"] = {
        "beltway1": agg_mc(mc_bw),
        "straight_20km": agg_mc(mc_s20),
    }

    # --- Evaluate G1-G4 Gates ---
    b_m300 = results["beltway1"]["EKF_M300"]
    b_mems = results["beltway1"]["EKF_MEMS"]
    v_m300 = results["beltway1"]["VAG_M300"]
    v_mems = results["beltway1"]["VAG_MEMS"]
    s_m300 = results["straight_20km"]["EKF_M300"]
    s_mems = results["straight_20km"]["EKF_MEMS"]

    g1 = {
        "rms_ok": b_m300["rms_2d_deg"] <= 0.15,
        "growth_ok": b_m300["p95_second_half_deg"] <= 1.2 * b_m300["p95_first_half_deg"] + 0.05,
        "nees_raw_ok": 0.5 <= b_m300["nees_raw_mean"] <= 2.5,
        "nees_norm_ok": 0.5 <= b_m300["nees_norm_mean"] <= 2.5,
    }
    g1["pass_raw_nees"] = g1["rms_ok"] and g1["growth_ok"] and g1["nees_raw_ok"]
    g1["pass_norm_nees"] = g1["rms_ok"] and g1["growth_ok"] and g1["nees_norm_ok"]

    g2 = {
        "rms_ok": b_mems["rms_2d_deg"] <= 0.30,
        "growth_ok": b_mems["p95_second_half_deg"] <= 1.2 * b_mems["p95_first_half_deg"] + 0.05,
        "nees_raw_ok": 0.5 <= b_mems["nees_raw_mean"] <= 2.5,
        "nees_norm_ok": 0.5 <= b_mems["nees_norm_mean"] <= 2.5,
    }
    g2["pass_raw_nees"] = g2["rms_ok"] and g2["growth_ok"] and g2["nees_raw_ok"]
    g2["pass_norm_nees"] = g2["rms_ok"] and g2["growth_ok"] and g2["nees_norm_ok"]

    g3 = {
        "m300_end_ok": s_m300["end_2d_deg"] <= 0.15,
        "mems_end_ok": s_mems["end_2d_deg"] <= 0.35,
        "m300_bounded_ok": s_m300["p95_second_half_deg"] <= s_m300["p95_first_half_deg"] + 0.05,
        "mems_bounded_ok": s_mems["p95_second_half_deg"] <= s_mems["p95_first_half_deg"] + 0.05,
    }
    g3["pass"] = all(g3.values())

    g4 = {
        "m300_rms_ok": b_m300["rms_2d_deg"] <= v_m300["rms_2d_deg"],
        "m300_z_ok": b_m300["z_rmse_m"] <= v_m300["z_rmse_m"],
        "mems_rms_ok": b_mems["rms_2d_deg"] <= v_mems["rms_2d_deg"],
        "mems_z_ok": b_mems["z_rmse_m"] <= v_mems["z_rmse_m"],
    }
    g4["pass"] = all(g4.values())

    results["gates"] = {"G1": g1, "G2": g2, "G3": g3, "G4": g4}

    out_json = OUT_DIR / "tr0_results.json"
    out_json.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nSaved full results to {out_json}")

    print("\n=== SUMMARY TABLE ===")
    for grp in ("beltway1", "straight_20km"):
        print("\n[" + grp + "]")
        for name, m in results[grp].items():
            print("  %-14s: RMS=%.4f deg (r=%.4f, p=%.4f) | End=%.4f | P95(1/2)=%.4f/%.4f | NEES(raw/norm)=%.3f/%.3f | Z_rmse=%.3fm (end=%.3fm)" % (name, m["rms_2d_deg"], m["rms_roll_deg"], m["rms_pitch_deg"], m["end_2d_deg"], m["p95_first_half_deg"], m["p95_second_half_deg"], m["nees_raw_mean"], m["nees_norm_mean"], m["z_rmse_m"], m["z_end_m"]))
    print("\n=== GATES ===")
    print(json.dumps(results["gates"], indent=2))

if __name__ == "__main__":
    main()
