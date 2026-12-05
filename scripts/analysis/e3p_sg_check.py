#!/usr/bin/env python3
"""E3+ SG check (locked criteria in experiments/e3-drift-law/prelock/ADDENDUM_SG.md).

Evaluates Carbon's finite-memory b_a window explanation for sigma_g scaling
on Beltway1 (C0, rep1..3) using existing states.csv files only.
"""

import json
import math
import pathlib
import sys
import warnings

import numpy as np
import yaml

REPO_ROOT = pathlib.Path("/project")
if not REPO_ROOT.exists():
    REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]

sys.path.insert(0, str(REPO_ROOT / "scripts" / "analysis"))
sys.path.insert(0, str(REPO_ROOT / "scripts" / "odyssey"))

from eval_odyssey import quat_xyzw_to_R  # noqa: E402


# Verified column layout from algorithms/vag-fast-lio2/FAST_LIO/src/laserMapping.cpp
# and include/use-ikfom.hpp:
#   0..8:    lidar_beg_time, lidar_end_time, imu.size, imu_front, imu_back,
#            last_timestamp_imu, callbacks, effct_feat_num, res_mean_last
#   9..34:   covariance_pre  (pos3, rot4_xyzw, vel3, bg3, ba3, grav3, offR4, offT3)
#   35..60:  covariance_post (pos3, rot4_xyzw, vel3, bg3, ba3, grav3, offR4, offT3)
#            -> post.rot (xyzw) = cols 38..41
#   61..83:  P_pre  diag (23): pos(0..2), rot(3..5), offR(6..8), offT(9..11),
#                              vel(12..14), bg(15..17), ba(18..20), grav(21..22)
#   84..106: P_post diag (23): same 23-DOF manifold order
#            -> ba = cols 84+18..84+20 (102..104)
#            -> grav = cols 84+21..84+22 (105..106)
#   107..109: covariance_delta (3)
COL_LIDAR_END = 1
COL_IMU_SIZE = 2
COL_Q_POST = slice(38, 42)
COL_PPRE_BA = slice(61 + 18, 61 + 21)
COL_PPOST_BA = slice(84 + 18, 84 + 21)
COL_PPOST_GRAV = slice(84 + 21, 84 + 23)
TOTAL_COLS = 110

P1_SEGMENTS = [(100, 500), (500, 1000), (1000, 1500), (1500, 2000)]
STRAIGHT_SLICE = slice(1500, 2001)  # Beltway1 straight segment (total |dpsi| ~ 9 deg)


def load_states_csv(run_dir: pathlib.Path) -> np.ndarray:
    """Load valid 110-column rows from states.csv (skipping truncated final line if any)."""
    csv_path = run_dir / "states.csv"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        st = np.genfromtxt(csv_path, delimiter=",", invalid_raise=False)
    if st.ndim == 1:
        st = st[None, :]
    valid = np.isfinite(st[:, TOTAL_COLS - 1])
    return st[valid]


def extract_yaw_unwrapped(q_xyzw: np.ndarray) -> np.ndarray:
    """Extract unwrapped yaw (rad) from posterior quaternion (xyzw)."""
    R = quat_xyzw_to_R(q_xyzw)
    yaw = np.arctan2(R[:, 1, 0], R[:, 0, 0])
    return np.unwrap(yaw)


def compute_windowed_excitation(psi: np.ndarray, tau: float, k0: int = 100):
    """Compute rho_j and cumulative Delta X_tau(k) = sum_{j=k0+1..k} |e^{i psi_j} - rho_{j-1}|^2.

    rho_0 = e^{i psi_0}
    rho_j = (1 - 1/tau) * rho_{j-1} + (1/tau) * e^{i psi_j}
    """
    z = np.exp(1j * psi)
    n = len(z)
    rho = np.empty(n, dtype=np.complex128)
    rho[0] = z[0]
    if math.isinf(tau):
        # Global Welford mean limit: rho_j = mean(z[:j+1])
        rho = np.cumsum(z) / (np.arange(n) + 1.0)
    else:
        alpha = 1.0 / float(tau)
        one_minus = 1.0 - alpha
        for j in range(1, n):
            rho[j] = one_minus * rho[j - 1] + alpha * z[j]
    inc = np.zeros(n, dtype=np.float64)
    inc[1:] = np.abs(z[1:] - rho[:-1]) ** 2
    cum_x = np.cumsum(inc)
    dx_from_k0 = cum_x - cum_x[k0]
    return rho, inc, cum_x, dx_from_k0


def evaluate_p1(Ig: np.ndarray, psi: np.ndarray, tau: float, k0: int = 100, k_fit_start: int = 200, k_fit_end: int = 2000):
    """Evaluate P1 locked criterion for a given tau."""
    _, _, cum_x, dx = compute_windowed_excitation(psi, tau, k0=k0)
    dI = Ig - Ig[k0]

    ks = np.arange(k_fit_start, k_fit_end + 1)
    mask = (dI[ks] > 0) & (dx[ks] > 0)
    ks_valid = ks[mask]
    log_x = np.log(dx[ks_valid])
    log_i = np.log(dI[ks_valid])
    slope, intercept = np.polyfit(log_x, log_i, 1)
    r_val = float(np.corrcoef(log_x, log_i)[0, 1])

    seg_results = []
    ratios = []
    for a, b in P1_SEGMENTS:
        seg_dI = float(Ig[b] - Ig[a])
        seg_dX = float(cum_x[b] - cum_x[a])
        ratio = seg_dI / seg_dX if seg_dX > 0 else float("nan")
        ratios.append(ratio)
        seg_results.append({
            "range": [a, b],
            "dI_g": seg_dI,
            "dX_tau": seg_dX,
            "ratio_dI_over_dX": ratio,
            "dpsi_deg": float(np.degrees(psi[b] - psi[a])),
        })

    ratio_max = float(np.max(ratios))
    ratio_min = float(np.min(ratios))
    ratio_spread = ratio_max / ratio_min if ratio_min > 0 else float("inf")

    # Locked P1 verdict:
    # Supported if slope in [0.92, 1.08] AND ratio_spread < 1.5
    # Falsified if slope outside [0.8, 1.2]
    # Otherwise inconclusive (gray zone / partial)
    if slope < 0.8 or slope > 1.2:
        verdict = "falsified"
    elif 0.92 <= slope <= 1.08 and ratio_spread < 1.5:
        verdict = "supported"
    else:
        verdict = "inconclusive"

    return {
        "tau_frames": float(tau),
        "n_fit_points": int(len(ks_valid)),
        "slope_log_dI_vs_log_dX": float(slope),
        "intercept": float(intercept),
        "r_log_log": r_val,
        "segments": seg_results,
        "segment_ratio_min": ratio_min,
        "segment_ratio_max": ratio_max,
        "segment_ratio_spread": float(ratio_spread),
        "slope_in_support_band": bool(0.92 <= slope <= 1.08),
        "slope_in_non_falsified_band": bool(0.8 <= slope <= 1.2),
        "spread_lt_1p5": bool(ratio_spread < 1.5),
        "verdict": verdict,
    }


def evaluate_p2(sg_deg: np.ndarray, Ig: np.ndarray, psi: np.ndarray,
                sg_thresh_deg: float = 0.014,
                dpsi_thresh_rad: float = 2.5e-3,
                min_len: int = 20):
    """Evaluate P2 locked criterion: turning segments after sigma_g <= 0.014 deg."""
    idx_le = np.where(sg_deg <= sg_thresh_deg)[0]
    if len(idx_le) == 0:
        return {
            "first_k_sg_le_0p014": None,
            "segments": [],
            "verdict": "untestable",
        }

    k_start = int(idx_le[0])
    dpsi = np.abs(np.diff(psi))  # dpsi[i] = |psi[i+1] - psi[i]|
    dI = np.diff(Ig)             # dI[i]   = Ig[i+1] - Ig[i]

    # Contiguous turning segments with frame index >= k_start and |dpsi| >= 2.5 mrad/frame
    mask = (np.arange(len(dpsi)) >= k_start) & (dpsi >= dpsi_thresh_rad)
    segments = []
    all_dI = []
    i = 0
    while i < len(mask):
        if mask[i]:
            j = i
            while j < len(mask) and mask[j]:
                j += 1
            if (j - i) >= min_len:
                seg_dI = dI[i:j]
                seg_dpsi = dpsi[i:j]
                all_dI.append(seg_dI)
                segments.append({
                    "k_start": int(i),
                    "k_end": int(j),
                    "n_frames": int(j - i),
                    "median_dIg_per_frame": float(np.median(seg_dI)),
                    "mean_dIg_per_frame": float(np.mean(seg_dI)),
                    "median_abs_dpsi_mrad": float(np.median(seg_dpsi) * 1e3),
                    "sg_deg_start": float(sg_deg[i]),
                    "sg_deg_end": float(sg_deg[j]),
                })
            i = j
        else:
            i += 1

    if not segments:
        return {
            "first_k_sg_le_0p014": k_start,
            "segments": [],
            "verdict": "untestable",
        }

    pooled_dI = np.concatenate(all_dI)
    pooled_median = float(np.median(pooled_dI))
    seg_medians = [s["median_dIg_per_frame"] for s in segments]
    first_seg_median = seg_medians[0]

    # Locked P2 verdict: >= 2.0 supported, <= 0.5 falsified
    if pooled_median >= 2.0 and all(m >= 2.0 for m in seg_medians):
        verdict = "supported"
    elif pooled_median <= 0.5:
        verdict = "falsified"
    elif pooled_median >= 2.0:
        verdict = "supported"
    else:
        verdict = "inconclusive"

    return {
        "first_k_sg_le_0p014": k_start,
        "first_sg_deg": float(sg_deg[k_start]),
        "n_segments": len(segments),
        "total_turning_frames": int(len(pooled_dI)),
        "pooled_median_dIg_per_frame": pooled_median,
        "first_segment_median_dIg_per_frame": float(first_seg_median),
        "min_segment_median_dIg_per_frame": float(min(seg_medians)),
        "max_segment_median_dIg_per_frame": float(max(seg_medians)),
        "segments": segments,
        "verdict": verdict,
    }


def derive_tau_zero_dof(st: np.ndarray, cfg_path: pathlib.Path):
    """Derive zero-DoF tau = sigma_ba^2 / q_ba_frame from config + FAST-LIO2 discretization."""
    with open(cfg_path, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    b_acc_cov = float(cfg["mapping"]["b_acc_cov"])

    dt_frame = float(np.median(np.diff(st[:, COL_LIDAR_END])))
    n_imu = float(np.median(st[:, COL_IMU_SIZE]))
    dt_imu = dt_frame / n_imu

    # FAST-LIO2 discretization (esekfom.hpp line 381):
    #   P_ = F_x1 * P_ * F_x1^T + (dt * f_w_final) * Q * (dt * f_w_final)^T
    # where df_dw block (18:21, 9:12) = I_3 (use-ikfom.hpp line 75) and
    # Q block (9:12, 9:12) = diag(b_acc_cov) (IMU_Processing.hpp line 285).
    # Over one LiDAR frame of N_imu steps with step dt_imu:
    #   q_ba_frame_theory = sum_{i=1}^{N_imu} b_acc_cov * dt_i^2 ~= b_acc_cov * dt_frame^2 / N_imu
    q_ba_frame_theory = b_acc_cov * (dt_frame ** 2) / n_imu

    # Empirical cross-check directly from states.csv: P_pre_ba[k] - P_post_ba[k-1]
    Ppre_ba = st[:, COL_PPRE_BA]
    Ppost_ba = st[:, COL_PPOST_BA]
    dq_emp_per_axis = np.median(Ppre_ba[1:] - Ppost_ba[:-1], axis=0)
    q_ba_frame_emp = float(np.mean(dq_emp_per_axis))

    # Straight-road steady-state P_post(ba) on Beltway1 k in [1500, 2000]
    pba_straight = Ppost_ba[STRAIGHT_SLICE]
    sigma2_ba_xy = float(np.median(np.mean(pba_straight[:, :2], axis=1)))
    sigma2_ba_xyz = float(np.median(np.mean(pba_straight, axis=1)))
    sigma2_ba_z = float(np.median(pba_straight[:, 2]))

    tau_xy_theory = sigma2_ba_xy / q_ba_frame_theory
    tau_xy_emp = sigma2_ba_xy / q_ba_frame_emp
    tau_xyz_theory = sigma2_ba_xyz / q_ba_frame_theory
    tau_z_theory = sigma2_ba_z / q_ba_frame_theory

    return {
        "config_source": str(cfg_path),
        "b_acc_cov": b_acc_cov,
        "dt_frame_median_s": dt_frame,
        "n_imu_median": n_imu,
        "dt_imu_s": dt_imu,
        "discretization_formula": "q_ba_frame = b_acc_cov * sum(dt_i^2) ~= b_acc_cov * dt_frame^2 / N_imu (from esekfom.hpp:381 (dt*f_w)*Q*(dt*f_w)^T)",
        "q_ba_frame_theory": float(q_ba_frame_theory),
        "q_ba_frame_empirical_Ppre_minus_Ppost": q_ba_frame_emp,
        "q_ba_emp_over_theory_ratio": float(q_ba_frame_emp / q_ba_frame_theory),
        "straight_segment_frames": [1500, 2000],
        "sigma2_ba_xy": sigma2_ba_xy,
        "sigma_ba_xy": float(math.sqrt(sigma2_ba_xy)),
        "sigma2_ba_xyz": sigma2_ba_xyz,
        "sigma2_ba_z": sigma2_ba_z,
        "tau_primary_xy_theory": float(tau_xy_theory),
        "tau_xy_empirical_q": float(tau_xy_emp),
        "tau_xyz_theory": float(tau_xyz_theory),
        "tau_z_theory": float(tau_z_theory),
    }


def run_synthetic_selftest():
    """Generate synthetic (psi, I_g) from known tau and verify slope ~= 1.0 recovery."""
    rng = np.random.default_rng(42)
    n = 2300
    tau_true = 250.0
    I0 = 58.0
    gain = 6.0  # deg^-2 per unit |e^{i psi} - rho|^2

    # Realistic heading rate profile: straight -> turn -> sharp turn -> moderate turn -> straight -> turn
    omega = np.zeros(n)
    omega[0:100] = 0.0005
    omega[100:500] = 0.0035
    omega[500:1000] = 0.0090
    omega[1000:1500] = 0.0035
    omega[1500:2000] = 0.0004
    omega[2000:2300] = 0.0080
    psi = np.cumsum(omega)

    _, inc, cum_x, _ = compute_windowed_excitation(psi, tau_true, k0=100)

    # Exact noiseless synthetic data
    Ig_exact = I0 + gain * cum_x
    sg_exact = Ig_exact ** (-0.5)
    p1_exact = evaluate_p1(Ig_exact, psi, tau_true)
    p2_exact = evaluate_p2(sg_exact, Ig_exact, psi)

    # Noisy synthetic data (2% multiplicative increment noise)
    noise = 1.0 + rng.normal(0.0, 0.02, size=n)
    noise = np.clip(noise, 0.5, 1.5)
    Ig_noisy = I0 + gain * np.cumsum(inc * noise)
    p1_noisy = evaluate_p1(Ig_noisy, psi, tau_true)

    # Negative control: evaluating exact finite-tau data with tau=inf should degrade slope < 1
    p1_inf = evaluate_p1(Ig_exact, psi, float("inf"))

    passed = (
        abs(p1_exact["slope_log_dI_vs_log_dX"] - 1.0) < 1e-6
        and abs(p1_exact["segment_ratio_spread"] - 1.0) < 1e-6
        and abs(p1_noisy["slope_log_dI_vs_log_dX"] - 1.0) < 0.02
        and p1_inf["slope_log_dI_vs_log_dX"] < 0.90
        and p2_exact["verdict"] == "supported"
    )

    return {
        "passed": bool(passed),
        "tau_true": tau_true,
        "exact_slope": p1_exact["slope_log_dI_vs_log_dX"],
        "exact_spread": p1_exact["segment_ratio_spread"],
        "exact_p2_median_dIg": p2_exact.get("pooled_median_dIg_per_frame"),
        "noisy_slope": p1_noisy["slope_log_dI_vs_log_dX"],
        "noisy_spread": p1_noisy["segment_ratio_spread"],
        "tau_inf_control_slope": p1_inf["slope_log_dI_vs_log_dX"],
    }


def main():
    selftest = run_synthetic_selftest()
    print(f"[SELFTEST] passed={selftest['passed']} exact_slope={selftest['exact_slope']:.6f} "
          f"noisy_slope={selftest['noisy_slope']:.4f} tau_inf_ctrl={selftest['tau_inf_control_slope']:.4f}")
    if not selftest["passed"]:
        raise RuntimeError(f"Synthetic self-test failed: {selftest}")

    base_dir = REPO_ROOT / "outputs" / "e3" / "C0" / "Beltway1"
    reps_out = {}

    for rep in ["rep1", "rep2", "rep3"]:
        run_dir = base_dir / rep
        st = load_states_csv(run_dir)
        psi = extract_yaw_unwrapped(st[:, COL_Q_POST])
        Pg = st[:, COL_PPOST_GRAV].mean(axis=1)
        sg_deg = np.degrees(np.sqrt(Pg))
        Ig = sg_deg ** -2

        tau_info = derive_tau_zero_dof(st, run_dir / "config_resolved.yaml")
        tau_primary = tau_info["tau_primary_xy_theory"]

        p1_primary = evaluate_p1(Ig, psi, tau_primary)
        p1_aux_215 = evaluate_p1(Ig, psi, 215.0)
        p1_sens_xy_emp = evaluate_p1(Ig, psi, tau_info["tau_xy_empirical_q"])
        p1_sens_xyz = evaluate_p1(Ig, psi, tau_info["tau_xyz_theory"])
        p1_sens_z = evaluate_p1(Ig, psi, tau_info["tau_z_theory"])
        p1_unwindowed = evaluate_p1(Ig, psi, float("inf"))
        p2 = evaluate_p2(sg_deg, Ig, psi)

        # Overall verdict per ADDENDUM_SG.md:
        # If either P1 or P2 is falsified -> SG explanation does not hold.
        # If both P1 (primary) and P2 are supported -> supported.
        # Otherwise -> partial / inconclusive (P1 not supported, neither falsified).
        if p1_primary["verdict"] == "falsified" or p2["verdict"] == "falsified":
            overall_primary = "falsified"
        elif p1_primary["verdict"] == "supported" and p2["verdict"] == "supported":
            overall_primary = "supported"
        else:
            overall_primary = "inconclusive_p1_not_supported"

        reps_out[rep] = {
            "states_csv": str(run_dir / "states.csv"),
            "n_frames": int(len(st)),
            "sg_deg_at_100": float(sg_deg[100]),
            "Ig_at_100": float(Ig[100]),
            "sg_deg_min": float(sg_deg.min()),
            "tau_derivation": tau_info,
            "P1_primary_zero_dof": p1_primary,
            "P1_aux_tau_215": p1_aux_215,
            "P1_sensitivity": {
                "tau_xy_empirical_q": p1_sens_xy_emp,
                "tau_xyz_theory": p1_sens_xyz,
                "tau_z_theory": p1_sens_z,
                "tau_inf_unwindowed": p1_unwindowed,
            },
            "P2_turn_reactivation": p2,
            "overall_verdict_primary": overall_primary,
        }

        print(
            f"[{rep}] tau_0dof={tau_primary:.1f} | "
            f"P1(0dof): slope={p1_primary['slope_log_dI_vs_log_dX']:.4f}, spread={p1_primary['segment_ratio_spread']:.3f} ({p1_primary['verdict']}) | "
            f"P1(215): slope={p1_aux_215['slope_log_dI_vs_log_dX']:.4f}, spread={p1_aux_215['segment_ratio_spread']:.3f} ({p1_aux_215['verdict']}) | "
            f"P2: med={p2['pooled_median_dIg_per_frame']:.2f} ({p2['verdict']})"
        )

    out_path = REPO_ROOT / "experiments" / "e3-drift-law" / "e3p_sg.json"
    payload = {
        "description": "E3+ SG check per prelock/ADDENDUM_SG.md on Beltway1 C0 rep1..3",
        "prelock_criteria": "experiments/e3-drift-law/prelock/ADDENDUM_SG.md",
        "column_verification": {
            "source_files": [
                "algorithms/vag-fast-lio2/FAST_LIO/src/laserMapping.cpp",
                "algorithms/vag-fast-lio2/FAST_LIO/include/use-ikfom.hpp",
                "algorithms/vag-fast-lio2/FAST_LIO/src/IMU_Processing.hpp",
                "algorithms/vag-fast-lio2/FAST_LIO/include/IKFoM_toolkit/esekfom/esekfom.hpp",
            ],
            "post_quat_xyzw_cols": [38, 39, 40, 41],
            "P_pre_ba_cols": [79, 80, 81],
            "P_post_start_col": 84,
            "P_post_state_order": ["pos(0..2)", "rot(3..5)", "offR(6..8)", "offT(9..11)", "vel(12..14)", "bg(15..17)", "ba(18..20)", "grav(21..22)"],
            "P_post_ba_cols": [102, 103, 104],
            "P_post_grav_cols": [105, 106],
            "total_cols": TOTAL_COLS,
        },
        "synthetic_selftest": selftest,
        "reps": reps_out,
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)
    print(f"[DONE] Wrote {out_path}")


if __name__ == "__main__":
    main()
