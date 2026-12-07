#!/usr/bin/env python3
"""IE-v2 T0c: Read-only feasibility check of horizontal gyro bias slow tracking.

Host: 9950x (container lio-lab, /project).
Read-only on all existing data; writes only outputs/ie_v2/t0c/t0c_results.json.

Reuses:
  - scripts/ie3s/rlg_ref.py: build_pure_rlg_ref, exp_so3, tilt_err_from_up
  - scripts/ie_v2/t0b_bg_optimism.py: calibrate_true_bg, compute_earth_rot_gtW,
      reconstruct_scenario_e_biases, load_ie_diag, E_SEEDS
  - B2 matched-kernel gravity observation formula from:
      wt_ie3s/algorithms/vag-fast-lio2/FAST_LIO/include/ie_gravity_obs.hpp
      scripts/ie3sd/part2_b2_grav_offline.py (replay_grav_obs, mode=post_b2, W=7)
"""
import json
import math
import os
import pathlib
import sys
from typing import Dict, List, Optional, Tuple

os.environ["OMP_NUM_THREADS"] = "8"

import numpy as np

sys.path.insert(0, "/project/scripts/ie3s")
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/ie_v2")

from eval_odyssey import align_vec_to_z, quat_xyzw_to_R
from rlg_ref import build_pure_rlg_ref, exp_so3, tilt_err_from_up
from calib_gt_extrinsic import log_so3
from t0b_bg_optimism import (
    DPH2RADS,
    E_SEEDS,
    RAD2DPH,
    calibrate_true_bg,
    compute_earth_rot_gtW,
    load_ie_diag,
    reconstruct_scenario_e_biases,
)

REPO = pathlib.Path("/project")
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
OUT_DIR = REPO / "outputs/ie_v2/t0c"

DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
G_MAG = 9.81
MPS2_TO_MG = 1000.0 / G_MAG

# Locked parameters from configs/ie2/{IE2_M_rep1,IE2_E_s11,IE2_PG_rep1}.yaml & IE_V2_DESIGN_FINAL2_carbon.md
LOCKED = {
    "M": {
        "Q_gyr": 1.9039e-9,        # rad^2/s
        "Q_bg": 1.40e-12,          # rad^2/s^3
        "Q_ba": 3.208e-9,          # m^2/s^5 (diagnostic 6D only)
        "init_sigma_ba_mg": 0.51,  # mg (diagnostic 6D only)
    },
    "E": {
        "Q_gyr": 5.2885e-9,        # rad^2/s
        "Q_bg": 1.45e-12,          # rad^2/s^3
        "Q_ba": 2.887e-6,          # m^2/s^5 (diagnostic 6D only)
        "init_sigma_ba_mg": 5.196, # mg (diagnostic 6D only)
    },
    "W": 7,
    "sigma_vsm_deg": 0.3182,
    "R_g_c": 2.159e-5,             # rad^2 * s
    "norm_gate_sigma": 0.6,        # m/s^2
    "init_sigma_phi_deg": 3.0,     # deg (common-mode tilt prior in IE3S/FINAL2)
    "static_T_bw1_s": 5.0,         # Beltway1 static start window [0, 5.0] s
    "pg1_a_err_dph": 10.0,         # PG1-A initial bias error magnitude
    "pg1_b_sigma_dph": 300.0,      # PG1-B cold-start sigma_bg
}
# Per-scan gravity angular variance: sigma_vsm_rad^2 * W = 2.15900e-4 rad^2 (= R_g_c / 0.1 s)
R_G_SCAN_RAD2 = (LOCKED["sigma_vsm_deg"] * DEG2RAD) ** 2 * LOCKED["W"]


def matched_kernel_weights(t_win: np.ndarray) -> np.ndarray:
    """Exact matched kernel weights from VagGravityAnchor::matchedKernelWeights / part2_b2_grav_offline.py."""
    W = len(t_win)
    w = np.zeros(W, dtype=np.float64)
    s = t_win - t_win[0]
    tau = s - np.mean(s)
    D = float(np.dot(tau, tau))
    if D <= 1e-12:
        w[W // 2] = 1.0
        return w
    w_tilde = np.zeros(W + 1, dtype=np.float64)
    for j in range(1, W):
        dt_j = t_win[j] - t_win[j - 1]
        w_tilde[j] = (dt_j / D) * float(np.sum(tau[j:]))
    for i in range(W):
        w[i] = 0.5 * (w_tilde[i] + w_tilde[i + 1])
    ws = float(np.sum(w))
    if ws > 1e-12:
        w /= ws
    return w


class B2GravityObs:
    """Exact Python implementation of IE3S B2 gravity observation (W=7).

    Source: wt_ie3s/algorithms/vag-fast-lio2/FAST_LIO/include/ie_gravity_obs.hpp
    and scripts/ie3sd/part2_b2_grav_offline.py (replay_grav_obs, mode=post_b2).
    """

    def __init__(self, W: int = 7, norm_gate_sigma: float = 0.6, g_mag: float = G_MAG):
        self.W = W
        self.norm_gate_sigma = norm_gate_sigma
        self.g_mag = g_mag
        self.reset()

    def reset(self):
        self.buf: List[dict] = []
        self.last_t_end = -1.0
        self.has_last_imu = False
        self.last_imu_t = -1.0
        self.last_imu_acc = np.zeros(3, dtype=np.float64)
        self.last_imu_gyr = np.zeros(3, dtype=np.float64)

    def prepare_scan(
        self,
        ts: np.ndarray,
        accs: np.ndarray,
        gyrs: np.ndarray,
        bg: np.ndarray,
        t_beg: float,
        t_end: float,
    ) -> Tuple[Optional[np.ndarray], float, Optional[np.ndarray], dict]:
        t_start = self.last_t_end if (self.last_t_end > 0.0 and t_end > self.last_t_end) else t_beg
        t_mid = 0.5 * (t_start + t_end)

        f_int = np.zeros(3, dtype=np.float64)
        w_int = np.zeros(3, dtype=np.float64)
        dt_int = 0.0
        dR_head = np.eye(3, dtype=np.float64)
        dR_tail = np.eye(3, dtype=np.float64)

        def integrate_trap(ta, fa, wa, tb, fb, wb):
            nonlocal f_int, w_int, dt_int, dR_head, dR_tail
            if tb <= ta:
                return
            s0 = max(ta, t_start)
            s1 = min(tb, t_end)
            if s1 <= s0 or (s1 - s0) > 0.05:
                return
            inv_span = 1.0 / (tb - ta)
            u0 = (s0 - ta) * inv_span
            u1 = (s1 - ta) * inv_span
            f0 = fa + u0 * (fb - fa)
            f1 = fa + u1 * (fb - fa)
            w0 = wa + u0 * (wb - wa)
            w1 = wa + u1 * (wb - wa)
            ds = s1 - s0
            f_int += 0.5 * (f0 + f1) * ds
            w_int += 0.5 * (w0 + w1) * ds
            dt_int += ds
            if s1 <= t_mid:
                dR_head = dR_head @ exp_so3(0.5 * (w0 + w1) * ds)
            elif s0 >= t_mid:
                dR_tail = dR_tail @ exp_so3(0.5 * (w0 + w1) * ds)
            else:
                frac = (t_mid - s0) / ds
                wm = w0 + frac * (w1 - w0)
                dR_head = dR_head @ exp_so3(0.5 * (w0 + wm) * (t_mid - s0))
                dR_tail = dR_tail @ exp_so3(0.5 * (wm + w1) * (s1 - t_mid))

        if len(ts) > 0:
            t_first = float(ts[0])
            f_first = accs[0]
            w_first = gyrs[0] - bg
            if self.has_last_imu and self.last_imu_t < t_first and (t_first - self.last_imu_t) < 0.05:
                integrate_trap(self.last_imu_t, self.last_imu_acc, self.last_imu_gyr - bg, t_first, f_first, w_first)
            elif t_start < t_first:
                integrate_trap(t_start, f_first, w_first, t_first, f_first, w_first)

            for j in range(len(ts) - 1):
                ti, tn = float(ts[j]), float(ts[j + 1])
                if tn > ti and (tn - ti) < 0.05:
                    integrate_trap(ti, accs[j], gyrs[j] - bg, tn, accs[j + 1], gyrs[j + 1] - bg)

            t_last = float(ts[-1])
            if t_end > t_last:
                integrate_trap(t_last, accs[-1], gyrs[-1] - bg, t_end, accs[-1], gyrs[-1] - bg)

            self.has_last_imu = True
            self.last_imu_t = t_last
            self.last_imu_acc = accs[-1].copy()
            self.last_imu_gyr = gyrs[-1].copy()

        if dt_int > 1e-6:
            f_b = f_int / dt_int
            w_b = w_int / dt_int
        elif len(ts) > 0:
            f_b = np.mean(accs, axis=0)
            w_b = np.mean(gyrs - bg[None, :], axis=0)
        else:
            f_b = np.array([0.0, 0.0, self.g_mag], dtype=np.float64)
            w_b = np.zeros(3, dtype=np.float64)

        dR = dR_head @ dR_tail
        pending = {
            "t_end": t_end,
            "t_mid": t_mid,
            "f_b": f_b,
            "omega_b": w_b,
            "dR_gyro": dR,
            "dR_head_half": dR_head,
            "dR_tail_half": dR_tail,
            "R_pose": np.eye(3, dtype=np.float64),
            "p_pose": np.zeros(3, dtype=np.float64),
            "v_b": np.zeros(3, dtype=np.float64),
            "has_vel": False,
        }

        z_k = None
        H_ba_k = None
        gate = 0.0
        N = len(self.buf)
        if N >= self.W:
            win_beg = N - self.W
            if all(self.buf[i]["has_vel"] for i in range(win_beg, N)):
                mid = N - (self.W + 1) // 2
                half = self.W // 2
                t_win = np.array([self.buf[win_beg + j]["t_mid"] for j in range(self.W)], dtype=np.float64)
                w_k = matched_kernel_weights(t_win)

                dR_mid = [np.eye(3, dtype=np.float64) for _ in range(self.W)]
                R_rel = np.eye(3, dtype=np.float64)
                for step in range(1, half + 1):
                    kk = half + step
                    dR_step = self.buf[win_beg + kk - 1]["dR_tail_half"] @ self.buf[win_beg + kk]["dR_head_half"]
                    R_rel = R_rel @ dR_step
                    dR_mid[kk] = R_rel.copy()
                R_rel = np.eye(3, dtype=np.float64)
                for step in range(1, half + 1):
                    kk = half - step
                    dR_step = self.buf[win_beg + kk]["dR_tail_half"] @ self.buf[win_beg + kk + 1]["dR_head_half"]
                    R_rel = dR_step @ R_rel
                    dR_mid[kk] = R_rel.T.copy()

                t_mean = float(np.mean(t_win))
                v_in_mid = np.array([dR_mid[j] @ self.buf[win_beg + j]["v_b"] for j in range(self.W)])
                v_mean = np.mean(v_in_mid, axis=0)
                tau = t_win - t_mean
                denom = float(np.dot(tau, tau))
                numer = np.sum(tau[:, None] * (v_in_mid - v_mean[None, :]), axis=0)
                a_dyn = numer / denom if denom > 1e-6 else np.zeros(3, dtype=np.float64)

                f_matched_mid = np.zeros(3, dtype=np.float64)
                H_ba_mid = np.zeros((3, 3), dtype=np.float64)
                for j in range(self.W):
                    f_matched_mid += w_k[j] * (dR_mid[j] @ self.buf[win_beg + j]["f_b"])
                    H_ba_mid += w_k[j] * dR_mid[j]
                g_raw_mid = f_matched_mid - a_dyn

                dR_fwd = self.buf[mid]["dR_tail_half"].copy()
                for i in range(mid + 1, N):
                    dR_fwd = dR_fwd @ self.buf[i]["dR_gyro"]
                dR_fwd = dR_fwd @ pending["dR_gyro"]

                z_k = dR_fwd.T @ g_raw_mid
                H_ba_k = dR_fwd.T @ H_ba_mid

                g_norm = float(np.linalg.norm(g_raw_mid))
                e_norm = abs(g_norm - self.g_mag)
                sig = max(0.05, self.norm_gate_sigma)
                gate = math.exp(-0.5 * (e_norm / sig) ** 2)
                if g_norm < 0.5 * self.g_mag or g_norm > 1.5 * self.g_mag:
                    gate = 0.0

        return z_k, gate, H_ba_k, pending

    def push_posterior(self, pending: dict, R_pose: np.ndarray, p_pose: np.ndarray):
        pending["R_pose"] = R_pose.copy()
        pending["p_pose"] = p_pose.copy()
        if len(self.buf) > 0:
            dt = pending["t_end"] - self.buf[-1]["t_end"]
            if 1e-3 < dt < 1.0:
                dp = p_pose - self.buf[-1]["p_pose"]
                R_prev = self.buf[-1]["R_pose"]
                R_mid = R_prev @ exp_so3(0.5 * log_so3(R_prev.T @ R_pose))
                pending["v_b"] = R_mid.T @ (dp / dt)
                pending["has_vel"] = True
        self.buf.append(pending)
        if len(self.buf) > self.W + 1:
            self.buf.pop(0)
        self.last_t_end = pending["t_end"]


def load_imu_txt(path: pathlib.Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    raw = np.loadtxt(path, dtype=np.float64)
    t = raw[:, 0] * 1e-9
    keep = np.concatenate([[True], np.diff(t) > 0.0])
    return t[keep], raw[keep, 8:11], raw[keep, 14:17]


def load_tum(path: pathlib.Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    a = np.loadtxt(path, dtype=np.float64)
    t = a[:, 0]
    p = a[:, 1:4]
    R = quat_xyzw_to_R(a[:, 4:8])
    return t, p, R


def propagate_rlg_to_exact_ts(
    t_queries: np.ndarray,
    gt_t: np.ndarray,
    R_rlg: np.ndarray,
    ref_t: np.ndarray,
    ref_gyr: np.ndarray,
    w_E_gtW: np.ndarray,
) -> np.ndarray:
    """Propagate pure RLG attitude from nearest gt_t[ig] to exact t_query using refsys/imu.txt (dt=0.000 ms)."""
    n_q = len(t_queries)
    R_out = np.zeros((n_q, 3, 3), dtype=np.float64)
    for k in range(n_q):
        tq = float(t_queries[k])
        ig = int(np.clip(np.searchsorted(gt_t, tq), 0, len(gt_t) - 1))
        if ig > 0 and abs(gt_t[ig - 1] - tq) < abs(gt_t[ig] - tq):
            ig -= 1
        tg = float(gt_t[ig])
        R0 = R_rlg[ig]
        if abs(tq - tg) < 1e-6:
            R_out[k] = R0
            continue
        w_E_b = R0.T @ w_E_gtW
        t_lo, t_hi = (tg, tq) if tq >= tg else (tq, tg)
        i0 = max(0, int(np.searchsorted(ref_t, t_lo)) - 1)
        i1 = min(len(ref_t) - 1, int(np.searchsorted(ref_t, t_hi)))
        dR = np.eye(3, dtype=np.float64)
        for i in range(i0, i1):
            ta, tb = float(ref_t[i]), float(ref_t[i + 1])
            s0 = max(ta, t_lo)
            s1 = min(tb, t_hi)
            if s1 <= s0 or (s1 - s0) > 0.05:
                continue
            inv_span = 1.0 / (tb - ta)
            u0 = (s0 - ta) * inv_span
            u1 = (s1 - ta) * inv_span
            w0 = (ref_gyr[i] + u0 * (ref_gyr[i + 1] - ref_gyr[i])) - w_E_b
            w1 = (ref_gyr[i] + u1 * (ref_gyr[i + 1] - ref_gyr[i])) - w_E_b
            dR = dR @ exp_so3(0.5 * (w0 + w1) * (s1 - s0))
        R_out[k] = (R0 @ dR) if tq >= tg else (R0 @ dR.T)
    return R_out


def steady_state_p22_rads2(Q_gyr: float, Q_bg: float, R_g_c: float) -> Tuple[float, float, float]:
    """Steady-state 4D filter parameters (omega_0, K_phi, P_22_inf) from continuous-time CARE."""
    omega_0 = (Q_bg / R_g_c) ** 0.25
    K_phi = math.sqrt(Q_gyr / R_g_c + 2.0 * omega_0 * omega_0)
    P22_inf = K_phi * (omega_0 ** 2) * R_g_c
    return omega_0, K_phi, P22_inf


def compute_100m_bend_z_exact_gt(
    R_at_gt: np.ndarray,
    valid_gt: np.ndarray,
    rlg: dict,
    R_opt: np.ndarray,
    t_start_s: float = 10.0,
    delta_m: float = 100.0,
) -> dict:
    """Compute 100 m segment vertical height bending |bend_z| at exact gt_t timestamps (dt=0.000 ms).

    Definition (consistent with ie3d/ie3sd/T0b & FINAL2 §2.1):
      At each exact timestamp gt_t[k], true m300 attitude is R_true(k) = R_rlg(k) @ R_opt^T.
      The pure world-frame tilt error of estimated R_est(k) in leveled GT world frame G is:
        phi_err_G(k) = tilt_err_from_up(R_true(k) @ R_est(k)^T @ e_z)
      Integrating true world displacement dp_gt(k) = p_lvl(k) - p_lvl(k-1) under the estimated tilted frame,
      relative to the rigid segment-start attitude at k_i, yields the pure vertical bending error:
        bend_z(k_i -> k_j) = [ sum_{k=k_i+1}^{k_j} (exp(phi_err_G(k)) - exp(phi_err_G(k_i))) @ dp_gt(k) ]_z
                           ≈ sum_{k=k_i+1}^{k_j} (dphi_x(k) * dp_y(k) - dphi_y(k) * dp_x(k))
      Computes BOTH non-overlapping 100 m segments (metrics_step1.py:rpe_100m style) and sliding 100 m windows.
    """
    t_rel_gt = rlg["t_rel"]
    p_lvl = rlg["p_lvl"]
    R_rlg = rlg["R_rlg"]

    mask = valid_gt & (t_rel_gt >= t_start_s)
    idxs = np.where(mask)[0]
    t_m = t_rel_gt[idxs]
    p_m = p_lvl[idxs]
    n = len(idxs)

    phi_err_G = np.zeros((n, 2), dtype=np.float64)
    R_tilt_G = np.zeros((n, 3, 3), dtype=np.float64)
    for k, ig in enumerate(idxs):
        R_true = R_rlg[ig] @ R_opt.T
        u_est_G = R_true @ R_at_gt[ig, 2, :]  # R_true @ R_est^T @ e_z
        pe = tilt_err_from_up(u_est_G)
        phi_err_G[k] = pe
        R_tilt_G[k] = exp_so3(np.array([pe[0], pe[1], 0.0], dtype=np.float64))

    dp = np.diff(p_m, axis=0)
    ds = np.linalg.norm(dp, axis=1)
    d_cum = np.r_[0.0, np.cumsum(ds)]

    step_z_rot = np.einsum("kij,kj->ki", R_tilt_G[1:], dp)[:, 2]
    cum_z_rot = np.r_[0.0, np.cumsum(step_z_rot)]

    step_lin_a = phi_err_G[1:, 0] * dp[:, 1] - phi_err_G[1:, 1] * dp[:, 0]
    cum_lin_a = np.r_[0.0, np.cumsum(step_lin_a)]

    def seg_bend(i: int, j: int) -> Tuple[float, float]:
        dp_tot = p_m[j] - p_m[i]
        bz_exact = float((cum_z_rot[j] - cum_z_rot[i]) - float((R_tilt_G[i] @ dp_tot)[2]))
        bz_lin = float((cum_lin_a[j] - cum_lin_a[i]) - (phi_err_G[i, 0] * dp_tot[1] - phi_err_G[i, 1] * dp_tot[0]))
        return bz_exact, bz_lin

    nonov_segs = []
    i = 0
    while True:
        j = int(np.searchsorted(d_cum, d_cum[i] + delta_m))
        if j >= n:
            break
        bz_ex, bz_ln = seg_bend(i, j)
        nonov_segs.append({
            "seg": len(nonov_segs),
            "t_start_s": round(float(t_m[i]), 2),
            "t_end_s": round(float(t_m[j]), 2),
            "dist_m": round(float(d_cum[j] - d_cum[i]), 2),
            "bend_z_m": round(bz_ex, 5),
            "bend_z_lin_m": round(bz_ln, 5),
        })
        i = j

    slid_vals = []
    slid_lin = []
    slid_t = []
    for i in range(n):
        j = int(np.searchsorted(d_cum, d_cum[i] + delta_m))
        if j >= n:
            break
        bz_ex, bz_ln = seg_bend(i, j)
        slid_vals.append(bz_ex)
        slid_lin.append(bz_ln)
        slid_t.append((float(t_m[i]), float(t_m[j])))
    slid_arr = np.array(slid_vals, dtype=np.float64)
    slid_lin_arr = np.array(slid_lin, dtype=np.float64)
    k_max_slid = int(np.argmax(np.abs(slid_arr))) if len(slid_arr) > 0 else 0

    nonov_abs = [abs(s["bend_z_m"]) for s in nonov_segs]
    return {
        "n_nonov_segs": len(nonov_segs),
        "nonov_max_abs_m": round(float(max(nonov_abs)) if nonov_abs else float("nan"), 5),
        "nonov_rms_m": round(float(math.sqrt(np.mean([s["bend_z_m"] ** 2 for s in nonov_segs]))) if nonov_segs else float("nan"), 5),
        "nonov_segs": nonov_segs,
        "n_sliding": int(len(slid_arr)),
        "sliding_max_abs_m": round(float(np.max(np.abs(slid_arr))) if len(slid_arr) > 0 else float("nan"), 5),
        "sliding_max_t_window_s": [round(slid_t[k_max_slid][0], 2), round(slid_t[k_max_slid][1], 2)] if len(slid_arr) > 0 else None,
        "sliding_p90_abs_m": round(float(np.percentile(np.abs(slid_arr), 90)) if len(slid_arr) > 0 else float("nan"), 5),
        "sliding_rms_m": round(float(math.sqrt(np.mean(slid_arr ** 2))) if len(slid_arr) > 0 else float("nan"), 5),
        "exact_vs_lin_max_diff_m": round(float(np.max(np.abs(slid_arr - slid_lin_arr))) if len(slid_arr) > 0 else float("nan"), 6),
    }


def run_offline_gravity_filter(
    imu_t: np.ndarray,
    imu_gyr: np.ndarray,
    imu_acc: np.ndarray,
    tum_t: np.ndarray,
    tum_p: np.ndarray,
    tum_R: np.ndarray,
    rlg: dict,
    truth: dict,
    Q_gyr: float,
    Q_bg: float,
    bg_init_xyz: np.ndarray,
    P_bg_init_rad2s2: float,
    e_ts: Optional[np.ndarray] = None,
    e_bias_rads: Optional[np.ndarray] = None,
    estimate_ba: bool = False,
    Q_ba: float = 0.0,
    init_sigma_ba_mg: float = 0.51,
) -> dict:
    """Run offline pure-gravity filter: 4D (phi_W,xy, b_g,xy) or diagnostic 6D (+ b_a,xy).

    Evaluates R_W at exact gt_t timestamps (dt=0.000 ms) inside the 250 Hz IMU propagation loop
    to completely eliminate nearest-neighbor timestamp-offset artifacts.
    """
    n_scan = len(tum_t)
    arr = truth["_arrays"]
    gt_t = arr["gt_t"]
    R_rlg = arr["R_rlg"]
    R_opt = arr["R_opt"]
    w_E_gt = arr["w_E_m_gt_rads"]
    b_full = arr["b_sensor_full_rads"]
    t0_seq = float(gt_t[0])

    # Initialize R_W(0) by leveling initial accel mean (first 0.5 s up to scan 0)
    t_init_end = float(tum_t[0])
    i_a0 = int(np.searchsorted(imu_t, max(float(imu_t[0]), t_init_end - 0.5)))
    i_a1 = int(np.searchsorted(imu_t, t_init_end))
    f0 = np.mean(imu_acc[max(0, i_a0) : max(i_a0 + 1, i_a1)], axis=0)
    ig0 = int(np.clip(np.searchsorted(gt_t, t_init_end), 0, len(gt_t) - 1))
    R_true0 = R_rlg[ig0] @ R_opt.T
    u0_W = R_true0 @ (f0 / np.linalg.norm(f0))
    R_W = align_vec_to_z(u0_W) @ R_true0

    bg = bg_init_xyz.astype(np.float64).copy()
    ba_xy = np.zeros(2, dtype=np.float64)

    dim = 6 if estimate_ba else 4
    P = np.zeros((dim, dim), dtype=np.float64)
    sig_phi0 = LOCKED["init_sigma_phi_deg"] * DEG2RAD
    P[0, 0] = P[1, 1] = sig_phi0 ** 2
    P[2, 2] = P[3, 3] = P_bg_init_rad2s2
    if estimate_ba:
        sig_ba0 = init_sigma_ba_mg * 1e-3 * G_MAG
        P[4, 4] = P[5, 5] = sig_ba0 ** 2

    b2 = B2GravityObs(W=LOCKED["W"], norm_gate_sigma=LOCKED["norm_gate_sigma"], g_mag=G_MAG)

    n_gt = len(gt_t)
    R_at_gt = np.zeros((n_gt, 3, 3), dtype=np.float64)
    valid_gt = np.zeros(n_gt, dtype=bool)
    k_gt = int(np.searchsorted(gt_t, t_init_end))

    bg_hist = np.zeros((n_scan, 3), dtype=np.float64)
    P_bg_hist = np.zeros((n_scan, 2), dtype=np.float64)
    z_hist = np.full((n_scan, 3), np.nan, dtype=np.float64)
    gate_hist = np.zeros(n_scan, dtype=np.float64)
    n_grav_updates = 0

    t_prev = t_init_end
    for k in range(n_scan):
        tk = float(tum_t[k])
        if k == 0:
            t_beg = max(float(imu_t[0]), tk - 0.1)
            i0 = int(np.searchsorted(imu_t, t_beg))
            i1 = int(np.searchsorted(imu_t, tk))
        else:
            t_beg = t_prev
            i0 = int(np.searchsorted(imu_t, t_prev))
            i1 = int(np.searchsorted(imu_t, tk))

        # 1) IMU propagation of R_W and P from t_prev to tk, sampling exact gt_t timestamps
        if k > 0 and i1 > i0:
            j_start = max(0, i0 - 1) if (i0 > 0 and (imu_t[i0] - imu_t[i0 - 1]) < 0.05) else i0
            for j in range(j_start, min(len(imu_t) - 1, i1)):
                ta, tb = float(imu_t[j]), float(imu_t[j + 1])
                s0 = max(ta, t_prev)
                s1 = min(tb, tk)
                if s1 <= s0 or (s1 - s0) > 0.05:
                    continue
                inv_span = 1.0 / (tb - ta)
                u0 = (s0 - ta) * inv_span
                u1 = (s1 - ta) * inv_span
                w0 = (imu_gyr[j] + u0 * (imu_gyr[j + 1] - imu_gyr[j])) - bg
                w1 = (imu_gyr[j] + u1 * (imu_gyr[j + 1] - imu_gyr[j])) - bg
                dt_i = s1 - s0
                w_mid = 0.5 * (w0 + w1)
                R_before = R_W

                # Record R_W at any exact gt_t falling in [s0, s1]
                while k_gt < n_gt and gt_t[k_gt] <= s1 + 1e-9:
                    if gt_t[k_gt] >= s0 - 1e-9:
                        dt_sub = max(0.0, min(dt_i, float(gt_t[k_gt]) - s0))
                        R_at_gt[k_gt] = R_before @ exp_so3(w_mid * dt_sub)
                        valid_gt[k_gt] = True
                    k_gt += 1

                R_mid = R_before @ exp_so3(0.5 * w_mid * dt_i)
                R_W = R_before @ exp_so3(w_mid * dt_i)

                R22 = R_mid[:2, :2]
                F = np.eye(dim, dtype=np.float64)
                F[0:2, 2:4] = -R22 * dt_i
                Q = np.zeros((dim, dim), dtype=np.float64)
                Q[0:2, 0:2] = (Q_gyr * dt_i) * np.eye(2) + (Q_bg * (dt_i ** 3) / 3.0) * (R22 @ R22.T)
                Q[0:2, 2:4] = -(0.5 * Q_bg * (dt_i ** 2)) * R22
                Q[2:4, 0:2] = Q[0:2, 2:4].T
                Q[2:4, 2:4] = (Q_bg * dt_i) * np.eye(2)
                if estimate_ba:
                    Q[4:6, 4:6] = (Q_ba * dt_i) * np.eye(2)
                P = F @ P @ F.T + Q
                P = 0.5 * (P + P.T)

        # 2) B2 gravity observation preparation (using current bg)
        ts_scan = imu_t[i0:i1]
        accs_scan = imu_acc[i0:i1]
        gyrs_scan = imu_gyr[i0:i1]
        z_k, gate, H_ba_k, pending = b2.prepare_scan(ts_scan, accs_scan, gyrs_scan, bg, t_beg, tk)

        # 3) Pure gravity measurement update (NO LiDAR)
        if z_k is not None and gate > 1e-4:
            z_hist[k] = z_k
            gate_hist[k] = gate
            R_meas = (R_G_SCAN_RAD2 / gate) * np.eye(2, dtype=np.float64)

            if not estimate_ba:
                z_W = R_W @ z_k
                y = tilt_err_from_up(z_W)
                H = np.zeros((2, 4), dtype=np.float64)
                H[0, 0] = 1.0
                H[1, 1] = 1.0
            else:
                ba3 = np.array([ba_xy[0], ba_xy[1], 0.0], dtype=np.float64)
                z_corr = z_k - H_ba_k @ ba3
                z_W = R_W @ z_corr
                y = tilt_err_from_up(z_W)
                M = (R_W @ H_ba_k[:, :2]) / G_MAG
                H = np.zeros((2, 6), dtype=np.float64)
                H[0, 0] = 1.0
                H[1, 1] = 1.0
                H[0, 4:6] = M[1, :]
                H[1, 4:6] = -M[0, :]

            S = H @ P @ H.T + R_meas
            K = np.linalg.solve(S, H @ P).T
            dx = K @ y
            R_W = exp_so3(np.array([dx[0], dx[1], 0.0], dtype=np.float64)) @ R_W
            bg[0] += dx[2]
            bg[1] += dx[3]
            if estimate_ba:
                ba_xy[0] += dx[4]
                ba_xy[1] += dx[5]
            I_KH = np.eye(dim) - K @ H
            P = I_KH @ P @ I_KH.T + K @ R_meas @ K.T
            P = 0.5 * (P + P.T)
            n_grav_updates += 1

        # 4) Push trajectory.tum pose into B2 buffer for velocity differentiation
        b2.push_posterior(pending, tum_R[k], tum_p[k])

        bg_hist[k] = bg
        P_bg_hist[k] = np.array([P[2, 2], P[3, 3]])
        t_prev = tk

    # Evaluate tilt error at exact gt_t timestamps (dt=0.000 ms)
    t_rel = rlg["t_rel"]
    spd = rlg["speed_gt"]
    eW_norm = np.full(n_gt, np.nan, dtype=np.float64)
    for ig in np.where(valid_gt)[0]:
        R_true = R_rlg[ig] @ R_opt.T
        eW_norm[ig] = float(np.linalg.norm(tilt_err_from_up(R_at_gt[ig] @ R_true[2, :]))) * RAD2DEG

    # True Earth-fixed b_g,xy at each scan timestamp
    wE_x = np.interp(tum_t, gt_t, w_E_gt[:, 0])
    wE_y = np.interp(tum_t, gt_t, w_E_gt[:, 1])
    inj_x = np.interp(tum_t, e_ts, e_bias_rads[:, 0]) if (e_ts is not None and e_bias_rads is not None) else np.zeros(n_scan)
    inj_y = np.interp(tum_t, e_ts, e_bias_rads[:, 1]) if (e_ts is not None and e_bias_rads is not None) else np.zeros(n_scan)

    true_bg_x_dph = (b_full[0] + wE_x + inj_x) * RAD2DPH
    true_bg_y_dph = (b_full[1] + wE_y + inj_y) * RAD2DPH
    err_bg_xy_dph = np.column_stack([bg_hist[:, 0] * RAD2DPH - true_bg_x_dph, bg_hist[:, 1] * RAD2DPH - true_bg_y_dph])
    err_bg_norm_dph = np.linalg.norm(err_bg_xy_dph, axis=1)
    t_scan_rel = tum_t - t0_seq

    m_t5 = valid_gt & (t_rel >= 5.0)
    m_mov = valid_gt & (spd >= 0.5)
    m_mov_t5 = valid_gt & (t_rel >= 5.0) & (spd >= 0.5)

    wz_scan = np.interp(tum_t, imu_t, imu_gyr[:, 2]) * RAD2DEG
    m_sp_8_60 = (t_scan_rel >= 8.0) & (t_scan_rel <= 60.0)
    m_sp_wz = np.abs(wz_scan) > 8.0

    bend = compute_100m_bend_z_exact_gt(R_at_gt, valid_gt, rlg, R_opt, t_start_s=10.0, delta_m=100.0)

    def bg_at_t(t_target: float) -> dict:
        idx = int(np.argmin(np.abs(t_scan_rel - t_target)))
        return {
            "t_rel_s": round(float(t_scan_rel[idx]), 3),
            "err_xy_dph": [round(float(err_bg_xy_dph[idx, 0]), 3), round(float(err_bg_xy_dph[idx, 1]), 3)],
            "err_norm_dph": round(float(err_bg_norm_dph[idx]), 3),
            "sig_xy_dph": [round(float(math.sqrt(P_bg_hist[idx, 0]) * RAD2DPH), 3), round(float(math.sqrt(P_bg_hist[idx, 1]) * RAD2DPH), 3)],
        }

    return {
        "n_scans": int(n_scan),
        "n_gt_eval": int(np.sum(valid_gt)),
        "n_grav_updates": int(n_grav_updates),
        "estimate_ba": bool(estimate_ba),
        "eW_t5_max_deg": round(float(np.max(eW_norm[m_t5])), 4),
        "eW_t5_p90_deg": round(float(np.percentile(eW_norm[m_t5], 90)), 4),
        "eW_t5_rms_deg": round(float(math.sqrt(np.mean(eW_norm[m_t5] ** 2))), 4),
        "eW_mov_p90_deg": round(float(np.percentile(eW_norm[m_mov], 90)), 4),
        "eW_mov_t5_p90_deg": round(float(np.percentile(eW_norm[m_mov_t5], 90)), 4),
        "eW_mov_rms_deg": round(float(math.sqrt(np.mean(eW_norm[m_mov] ** 2))), 4),
        "bg_all_p90_dph": round(float(np.percentile(err_bg_norm_dph, 90)), 3),
        "bg_all_rms_dph": round(float(math.sqrt(np.mean(err_bg_norm_dph ** 2))), 3),
        "bg_all_max_dph": round(float(np.max(err_bg_norm_dph)), 3),
        "bg_spiral_8_60_max_dph": round(float(np.max(err_bg_norm_dph[m_sp_8_60])), 3) if np.any(m_sp_8_60) else None,
        "bg_spiral_wz8_max_dph": round(float(np.max(err_bg_norm_dph[m_sp_wz])), 3) if np.any(m_sp_wz) else None,
        "bg_at_5s": bg_at_t(5.0),
        "bg_at_10s": bg_at_t(10.0),
        "bg_at_30s": bg_at_t(30.0),
        "bg_at_60s": bg_at_t(60.0),
        "bend_z_100m_t10": bend,
        "_arrays": {
            "t_scan_rel": t_scan_rel,
            "z_hist": z_hist,
            "gate_hist": gate_hist,
            "eW_norm": eW_norm,
            "err_bg_norm_dph": err_bg_norm_dph,
            "bg_hist": bg_hist,
        },
    }


def strip_arrays(obj):
    if isinstance(obj, dict):
        return {k: strip_arrays(v) for k, v in obj.items() if k != "_arrays"}
    if isinstance(obj, list):
        return [strip_arrays(v) for v in obj]
    return obj


def check2_pg1_spiral_b2_bias(
    pg_imu_t: np.ndarray,
    pg_imu_gyr: np.ndarray,
    pg_imu_acc: np.ndarray,
    pg_tum_t: np.ndarray,
    pg_tum_p: np.ndarray,
    pg_tum_R: np.ndarray,
    rlg_pg: dict,
    truth_pg: dict,
    pg1_b_res: dict,
) -> dict:
    """Check 2: B2 gravity bias in PG1 spiral t in [8, 60] s relative to exact-timestamp R_rlg^T g_W."""
    arr = truth_pg["_arrays"]
    gt_t = arr["gt_t"]
    R_rlg = arr["R_rlg"]
    R_opt = arr["R_opt"]
    b_full = arr["b_sensor_full_rads"]
    w_E_gt = arr["w_E_m_gt_rads"]
    t0_seq = float(gt_t[0])

    # Load refsys/imu.txt for exact-timestamp R_rlg propagation (eliminates ~12ms dt_assoc offset)
    ref_t, ref_gyr, _ = load_imu_txt(DATASET_ROOT / "ParkingGarage1/refsys/imu.txt")
    w_E_gtW, _ = compute_earth_rot_gtW(DATASET_ROOT / "ParkingGarage1", gt_t, rlg_pg["p_lvl"])

    # Static roof [111, 118] s m300 raw accelerometer bias vs R_rlg^T g_W
    m_roof = (pg_imu_t >= t0_seq + 111.0) & (pg_imu_t <= t0_seq + 118.0)
    k_roof = int(np.searchsorted(gt_t, t0_seq + 114.5))
    R_true_roof = R_rlg[k_roof] @ R_opt.T
    g_true_roof = R_true_roof.T @ np.array([0.0, 0.0, G_MAG], dtype=np.float64)
    ba_roof_mps2 = pg_imu_acc[m_roof].mean(axis=0) - g_true_roof

    # 1) Verify our B2GravityObs against IE3S_PG/rep1 logged z_g
    ie3s_diag = load_ie_diag(REPO / "outputs/ie3s/IE3S_PG/rep1/ie_diag.csv")
    b2_ver = B2GravityObs(W=LOCKED["W"], norm_gate_sigma=LOCKED["norm_gate_sigma"], g_mag=G_MAG)
    z_ver = np.full((len(ie3s_diag["t_end"]), 3), np.nan)
    t_prev = float(ie3s_diag["t_end"][0]) - 0.1
    for k in range(len(ie3s_diag["t_end"])):
        tk = float(ie3s_diag["t_end"][k])
        i0 = int(np.searchsorted(pg_imu_t, t_prev))
        i1 = int(np.searchsorted(pg_imu_t, tk))
        bg_k = np.array([ie3s_diag["b_gx"][k], ie3s_diag["b_gy"][k], ie3s_diag["b_gz"][k]])
        z_k, gate, _, pend = b2_ver.prepare_scan(pg_imu_t[i0:i1], pg_imu_acc[i0:i1], pg_imu_gyr[i0:i1], bg_k, t_prev, tk)
        if z_k is not None:
            z_ver[k] = z_k
        q_k = np.array([ie3s_diag["q_x"][k], ie3s_diag["q_y"][k], ie3s_diag["q_z"][k], ie3s_diag["q_w"][k]])
        R_W_k = quat_xyzw_to_R(q_k[None, :])[0]
        R_th_k = exp_so3(np.array([ie3s_diag["theta_x"][k], ie3s_diag["theta_y"][k], 0.0]))
        R_M_k = R_th_k.T @ R_W_k
        t_M_k = np.array([ie3s_diag["t_M_x"][k], ie3s_diag["t_M_y"][k], ie3s_diag["t_M_z"][k]])
        b2_ver.push_posterior(pend, R_M_k, t_M_k)
        t_prev = tk
    z_log = np.column_stack([ie3s_diag["z_gx"], ie3s_diag["z_gy"], ie3s_diag["z_gz"]])
    mv = (ie3s_diag["ready"] > 0.5) & np.all(np.isfinite(z_ver), axis=1)
    ver_diff_mg = (z_ver[mv] - z_log[mv]) * MPS2_TO_MG

    # 2) B2 on IE2_PG/rep1/trajectory.tum with true effective b_g (primary)
    b2_truebg = B2GravityObs(W=LOCKED["W"], norm_gate_sigma=LOCKED["norm_gate_sigma"], g_mag=G_MAG)
    z_ie2_truebg = np.full((len(pg_tum_t), 3), np.nan)
    t_prev = float(pg_tum_t[0]) - 0.1
    for k in range(len(pg_tum_t)):
        tk = float(pg_tum_t[k])
        i0 = int(np.searchsorted(pg_imu_t, t_prev))
        i1 = int(np.searchsorted(pg_imu_t, tk))
        wE_k = np.array([np.interp(tk, gt_t, w_E_gt[:, j]) for j in range(3)])
        bg_k = b_full + wE_k
        z_k, gate, _, pend = b2_truebg.prepare_scan(pg_imu_t[i0:i1], pg_imu_acc[i0:i1], pg_imu_gyr[i0:i1], bg_k, t_prev, tk)
        if z_k is not None:
            z_ie2_truebg[k] = z_k
        b2_truebg.push_posterior(pend, pg_tum_R[k], pg_tum_p[k])
        t_prev = tk

    def eval_z_series(t_series: np.ndarray, z_series: np.ndarray, label: str) -> dict:
        t_rel = t_series - t0_seq
        ok = (t_rel >= 8.0) & (t_rel <= 60.0) & np.all(np.isfinite(z_series), axis=1)
        ts_ok = t_series[ok]
        t_s = t_rel[ok]
        z_ok = z_series[ok]
        R_rlg_exact = propagate_rlg_to_exact_ts(ts_ok, gt_t, R_rlg, ref_t, ref_gyr, w_E_gtW)

        df_b_raw = np.zeros((len(ts_ok), 3), dtype=np.float64)
        df_b_nobias = np.zeros((len(ts_ok), 3), dtype=np.float64)
        df_w_raw = np.zeros((len(ts_ok), 3), dtype=np.float64)
        df_w_nobias = np.zeros((len(ts_ok), 3), dtype=np.float64)
        ang_raw_deg = np.zeros(len(ts_ok), dtype=np.float64)
        ang_nobias_deg = np.zeros(len(ts_ok), dtype=np.float64)

        for idx_k in range(len(ts_ok)):
            R_true = R_rlg_exact[idx_k] @ R_opt.T
            g_b = R_true.T @ np.array([0.0, 0.0, G_MAG], dtype=np.float64)
            zk = z_ok[idx_k]
            zk_nb = zk - ba_roof_mps2
            df_b_raw[idx_k] = zk - g_b
            df_b_nobias[idx_k] = zk_nb - g_b
            df_w_raw[idx_k] = R_true @ zk - np.array([0.0, 0.0, G_MAG], dtype=np.float64)
            df_w_nobias[idx_k] = R_true @ zk_nb - np.array([0.0, 0.0, G_MAG], dtype=np.float64)
            ang_raw_deg[idx_k] = float(np.linalg.norm(tilt_err_from_up(R_true @ zk))) * RAD2DEG
            ang_nobias_deg[idx_k] = float(np.linalg.norm(tilt_err_from_up(R_true @ zk_nb))) * RAD2DEG

        def slide_5s(vec_xy: np.ndarray) -> dict:
            norms_rad = []
            t_wins = []
            for idx0 in range(len(t_s)):
                t0 = t_s[idx0]
                if t0 + 5.0 > 60.0 + 1e-6:
                    break
                m = (t_s >= t0) & (t_s <= t0 + 5.0)
                if np.sum(m) < 20:
                    continue
                mu = np.mean(vec_xy[m], axis=0)
                nrm = float(np.linalg.norm(mu)) / G_MAG
                norms_rad.append(nrm)
                t_wins.append((float(t0), float(t0 + 5.0)))
            arr_rad = np.array(norms_rad, dtype=np.float64)
            arr_deg = arr_rad * RAD2DEG
            arr_mg = arr_rad * 1000.0
            kmax = int(np.argmax(arr_deg))
            return {
                "n_windows": int(len(arr_deg)),
                "max_deg": round(float(arr_deg[kmax]), 4),
                "max_mg": round(float(arr_mg[kmax]), 3),
                "max_window_s": [round(t_wins[kmax][0], 2), round(t_wins[kmax][1], 2)],
                "p90_deg": round(float(np.percentile(arr_deg, 90)), 4),
                "p90_mg": round(float(np.percentile(arr_mg, 90)), 3),
                "rms_deg": round(float(math.sqrt(np.mean(arr_deg ** 2))), 4),
                "rms_mg": round(float(math.sqrt(np.mean(arr_mg ** 2))), 3),
                "mean_deg": round(float(np.mean(arr_deg)), 4),
                "mean_mg": round(float(np.mean(arr_mg)), 3),
                "full_8_60_mean_xy_mg": [
                    round(float(np.mean(vec_xy[:, 0]) * MPS2_TO_MG), 3),
                    round(float(np.mean(vec_xy[:, 1]) * MPS2_TO_MG), 3),
                ],
                "full_8_60_mean_norm_deg": round(float(np.linalg.norm(np.mean(vec_xy, axis=0)) / G_MAG * RAD2DEG), 4),
                "full_8_60_mean_norm_mg": round(float(np.linalg.norm(np.mean(vec_xy, axis=0)) * MPS2_TO_MG), 3),
            }

        return {
            "label": label,
            "n_frames_8_60": int(len(ts_ok)),
            "body_xy_raw_5s": slide_5s(df_b_raw[:, :2]),
            "body_xy_ba_sub_5s": slide_5s(df_b_nobias[:, :2]),
            "world_xy_raw_5s": slide_5s(df_w_raw[:, :2]),
            "world_xy_ba_sub_5s": slide_5s(df_w_nobias[:, :2]),
            "frame_tilt_raw_rms_deg": round(float(math.sqrt(np.mean(ang_raw_deg ** 2))), 4),
            "frame_tilt_ba_sub_rms_deg": round(float(math.sqrt(np.mean(ang_nobias_deg ** 2))), 4),
        }

    t_ie3s_rel = ie3s_diag["elapsed_s"]
    wE_ie3s_x = np.interp(ie3s_diag["t_end"], gt_t, w_E_gt[:, 0])
    wE_ie3s_y = np.interp(ie3s_diag["t_end"], gt_t, w_E_gt[:, 1])
    err_ie3s_x = (ie3s_diag["b_gx"] - (b_full[0] + wE_ie3s_x)) * RAD2DPH
    err_ie3s_y = (ie3s_diag["b_gy"] - (b_full[1] + wE_ie3s_y)) * RAD2DPH
    err_ie3s_n = np.hypot(err_ie3s_x, err_ie3s_y)
    k10 = int(np.argmin(np.abs(t_ie3s_rel - 10.0)))
    k30 = int(np.argmin(np.abs(t_ie3s_rel - 30.0)))

    return {
        "b2_replay_verification_vs_ie3s_logged_zg": {
            "n_frames": int(np.sum(mv)),
            "rms_xyz_mg": [round(float(math.sqrt(np.mean(ver_diff_mg[:, j] ** 2))), 4) for j in range(3)],
            "max_abs_mg": round(float(np.max(np.abs(ver_diff_mg))), 4),
        },
        "m300_roof_static_ba_111_118s_mg": [round(float(v * MPS2_TO_MG), 3) for v in ba_roof_mps2],
        "m300_roof_static_ba_xy_deg": round(float(math.hypot(ba_roof_mps2[0], ba_roof_mps2[1]) / G_MAG * RAD2DEG), 4),
        "ie2_tum_truebg": eval_z_series(pg_tum_t, z_ie2_truebg, "B2(IE2_PG/rep1 trajectory.tum, true bg)"),
        "ie2_tum_pg1b_bg": eval_z_series(pg_tum_t, pg1_b_res["_arrays"]["z_hist"], "B2(IE2_PG/rep1 trajectory.tum, PG1-B online bg)"),
        "ie3s_pg_logged_zg": eval_z_series(ie3s_diag["t_end"], z_log, "IE3S_PG/rep1 logged z_g"),
        "pg1b_vs_ie3s_pg_bg_error": {
            "pg1b_at_10s_dph": pg1_b_res["bg_at_10s"]["err_norm_dph"],
            "pg1b_at_30s_dph": pg1_b_res["bg_at_30s"]["err_norm_dph"],
            "ie3s_pg_at_10s_dph": round(float(err_ie3s_n[k10]), 3),
            "ie3s_pg_at_30s_dph": round(float(err_ie3s_n[k30]), 3),
            "pg1b_share_of_ie3s_at_30s_pct": round(float(pg1_b_res["bg_at_30s"]["err_norm_dph"] / err_ie3s_n[k30] * 100.0), 2),
        },
    }


def check3_cruise_30_150s(truth_bw: dict, e_ts: np.ndarray, e_biases: Dict[int, np.ndarray]) -> dict:
    """Check 3: IE3S_M, IE3S_E (15 seeds), IE3S_noTheta_E (15 seeds) cruise segment t in [30, 150] s."""
    arr = truth_bw["_arrays"]
    gt_t = arr["gt_t"]
    w_E_gt = arr["w_E_m_gt_rads"]
    b_full = arr["b_sensor_full_rads"]

    def extract_cruise(diag_path: pathlib.Path, seed: Optional[int] = None, include_wE: bool = True) -> dict:
        d = load_ie_diag(diag_path)
        t_end = d["t_end"]
        el = d["elapsed_s"]
        m = (el >= 30.0) & (el <= 150.0)
        te = t_end[m]
        el_m = el[m]
        wE_x = np.interp(te, gt_t, w_E_gt[:, 0]) if include_wE else np.zeros_like(te)
        wE_y = np.interp(te, gt_t, w_E_gt[:, 1]) if include_wE else np.zeros_like(te)
        if seed is not None:
            inj_x = np.interp(te, e_ts, e_biases[seed][:, 0])
            inj_y = np.interp(te, e_ts, e_biases[seed][:, 1])
        else:
            inj_x = np.zeros_like(te)
            inj_y = np.zeros_like(te)

        ex = (d["b_gx"][m] - (b_full[0] + wE_x + inj_x)) * RAD2DPH
        ey = (d["b_gy"][m] - (b_full[1] + wE_y + inj_y)) * RAD2DPH
        en = np.hypot(ex, ey)
        sx = np.sqrt(np.maximum(d["P_15"][m], 1e-30)) * RAD2DPH
        sy = np.sqrt(np.maximum(d["P_16"][m], 1e-30)) * RAD2DPH
        return {"t_end": te, "elapsed_s": el_m, "ex": ex, "ey": ey, "en": en, "sx": sx, "sy": sy}

    m_reps = {}
    for rep in ("rep1", "rep2", "rep3"):
        p = REPO / f"outputs/ie3s/IE3S_M/{rep}/ie_diag.csv"
        if not p.exists():
            continue
        r = extract_cruise(p, seed=None, include_wE=True)
        r_in = extract_cruise(p, seed=None, include_wE=False)
        m_reps[rep] = {
            "n_frames": int(len(r["en"])),
            "rms_dph": round(float(math.sqrt(np.mean(r["en"] ** 2))), 3),
            "rms_xy_dph": [
                round(float(math.sqrt(np.mean(r["ex"] ** 2))), 3),
                round(float(math.sqrt(np.mean(r["ey"] ** 2))), 3),
            ],
            "max_dph": round(float(np.max(r["en"])), 3),
            "p90_dph": round(float(np.percentile(r["en"], 90)), 3),
            "mean_dph": round(float(np.mean(r["en"])), 3),
            "sig_rep_mean_xy_dph": [round(float(np.mean(r["sx"])), 3), round(float(np.mean(r["sy"])), 3)],
            "inertial_rms_dph": round(float(math.sqrt(np.mean(r_in["en"] ** 2))), 3),
            "inertial_max_dph": round(float(np.max(r_in["en"])), 3),
        }

    def eval_e_group(group_name: str, include_wE: bool = True) -> dict:
        per_seed = {}
        ref_t = None
        ex_mat, ey_mat, sx_mat, sy_mat = [], [], [], []
        for s in E_SEEDS:
            p = REPO / f"outputs/ie3s/{group_name}/seed_{s}/ie_diag.csv"
            r = extract_cruise(p, seed=s, include_wE=include_wE)
            if ref_t is None:
                ref_t = r["elapsed_s"]
                ex_i, ey_i, sx_i, sy_i = r["ex"], r["ey"], r["sx"], r["sy"]
            else:
                ex_i = np.interp(ref_t, r["elapsed_s"], r["ex"])
                ey_i = np.interp(ref_t, r["elapsed_s"], r["ey"])
                sx_i = np.interp(ref_t, r["elapsed_s"], r["sx"])
                sy_i = np.interp(ref_t, r["elapsed_s"], r["sy"])
            ex_mat.append(ex_i)
            ey_mat.append(ey_i)
            sx_mat.append(sx_i)
            sy_mat.append(sy_i)
            per_seed[f"seed_{s}"] = {
                "rms_dph": round(float(math.sqrt(np.mean(r["en"] ** 2))), 3),
                "max_dph": round(float(np.max(r["en"])), 3),
                "p90_dph": round(float(np.percentile(r["en"], 90)), 3),
            }

        EX = np.array(ex_mat)
        EY = np.array(ey_mat)
        SX = np.array(sx_mat)
        SY = np.array(sy_mat)

        mu_x = np.mean(EX, axis=0)
        mu_y = np.mean(EY, axis=0)
        mu_norm = np.hypot(mu_x, mu_y)

        std_x = np.std(EX, axis=0, ddof=1)
        std_y = np.std(EY, axis=0, ddof=1)
        srep_x = np.mean(SX, axis=0)
        srep_y = np.mean(SY, axis=0)

        rat_x = std_x / srep_x
        rat_y = std_y / srep_y
        rat_2d = np.sqrt((std_x ** 2 + std_y ** 2) / (srep_x ** 2 + srep_y ** 2))

        all_norms = np.hypot(EX, EY)
        return {
            "n_seeds": len(E_SEEDS),
            "n_frames": int(len(ref_t)),
            "per_seed_rms_mean_dph": round(float(np.mean([v["rms_dph"] for v in per_seed.values()])), 3),
            "per_seed_max_mean_dph": round(float(np.mean([v["max_dph"] for v in per_seed.values()])), 3),
            "per_seed_max_worst_dph": round(float(np.max([v["max_dph"] for v in per_seed.values()])), 3),
            "pooled_rms_dph": round(float(math.sqrt(np.mean(all_norms ** 2))), 3),
            "common_mode_mu_rms_dph": round(float(math.sqrt(np.mean(mu_norm ** 2))), 3),
            "common_mode_mu_max_dph": round(float(np.max(mu_norm)), 3),
            "common_mode_mu_mean_dph": round(float(np.mean(mu_norm)), 3),
            "std_over_sigma_rep": {
                "x_mean": round(float(np.mean(rat_x)), 4),
                "x_min_max": [round(float(np.min(rat_x)), 4), round(float(np.max(rat_x)), 4)],
                "y_mean": round(float(np.mean(rat_y)), 4),
                "y_min_max": [round(float(np.min(rat_y)), 4), round(float(np.max(rat_y)), 4)],
                "2d_mean": round(float(np.mean(rat_2d)), 4),
                "2d_rms": round(float(math.sqrt(np.mean(rat_2d ** 2))), 4),
                "2d_min_max": [round(float(np.min(rat_2d)), 4), round(float(np.max(rat_2d)), 4)],
                "std_xy_mean_dph": [round(float(np.mean(std_x)), 3), round(float(np.mean(std_y)), 3)],
                "sigma_rep_xy_mean_dph": [round(float(np.mean(srep_x)), 3), round(float(np.mean(srep_y)), 3)],
            },
            "per_seed": per_seed,
        }

    ie3s_e = eval_e_group("IE3S_E", include_wE=True)
    ie3s_nt_e = eval_e_group("IE3S_noTheta_E", include_wE=True)
    ie3s_e_in = eval_e_group("IE3S_E", include_wE=False)
    ie3s_nt_e_in = eval_e_group("IE3S_noTheta_E", include_wE=False)
    atten_ratio = ie3s_nt_e["common_mode_mu_rms_dph"] / max(ie3s_e["common_mode_mu_rms_dph"], 1e-12)
    atten_ratio_in = ie3s_nt_e_in["common_mode_mu_rms_dph"] / max(ie3s_e_in["common_mode_mu_rms_dph"], 1e-12)

    return {
        "window_s": [30.0, 150.0],
        "IE3S_M": m_reps,
        "IE3S_E": ie3s_e,
        "IE3S_noTheta_E": ie3s_nt_e,
        "mu_rms_attenuation_noTheta_over_IE3S": round(float(atten_ratio), 3),
        "inertial_sensitivity": {
            "IE3S_E_mu_rms_dph": ie3s_e_in["common_mode_mu_rms_dph"],
            "IE3S_noTheta_E_mu_rms_dph": ie3s_nt_e_in["common_mode_mu_rms_dph"],
            "mu_rms_attenuation": round(float(atten_ratio_in), 3),
        },
    }


def main():
    print("Loading RLG references and T0b truth calibrations...")
    cal_cfg = json.loads((REPO / "configs/eval/odyssey_gt_cal.json").read_text())
    rlg_bw = build_pure_rlg_ref("Beltway1")
    rlg_pg = build_pure_rlg_ref("ParkingGarage1")
    truth_bw = calibrate_true_bg("Beltway1", cal_cfg)
    truth_pg = calibrate_true_bg("ParkingGarage1", cal_cfg)
    e_ts, e_biases, e_verify = reconstruct_scenario_e_biases()

    bw_imu_t, bw_imu_gyr, bw_imu_acc = load_imu_txt(DATASET_ROOT / "Beltway1/m300/imu.txt")
    pg_imu_t, pg_imu_gyr, pg_imu_acc = load_imu_txt(DATASET_ROOT / "ParkingGarage1/m300/imu.txt")
    bw_tum_t, bw_tum_p, bw_tum_R = load_tum(REPO / "outputs/ie2/IE2_M/rep1/trajectory.tum")
    pg_tum_t, pg_tum_p, pg_tum_R = load_tum(REPO / "outputs/ie2/IE2_PG/rep1/trajectory.tum")

    om0_M, kphi_M, p22_M = steady_state_p22_rads2(LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"], LOCKED["R_g_c"])
    om0_E, kphi_E, p22_E = steady_state_p22_rads2(LOCKED["E"]["Q_gyr"], LOCKED["E"]["Q_bg"], LOCKED["R_g_c"])
    T_stat = LOCKED["static_T_bw1_s"]
    P_bg0_bw_M = p22_M + LOCKED["M"]["Q_gyr"] / T_stat
    P_bg0_bw_E = p22_E + LOCKED["E"]["Q_gyr"] / T_stat

    print(
        f"Steady-state sigma_bg (1D CARE): M={math.sqrt(p22_M)*RAD2DPH:.2f} dph (P0_stat={math.sqrt(P_bg0_bw_M)*RAD2DPH:.2f} dph), "
        f"E={math.sqrt(p22_E)*RAD2DPH:.2f} dph (P0_stat={math.sqrt(P_bg0_bw_E)*RAD2DPH:.2f} dph)"
    )

    # Precompute Earth-rotation-compensated gyro arrays for diagnostic ablation
    bw_arr = truth_bw["_arrays"]
    pg_arr = truth_pg["_arrays"]
    bw_wE_imu = np.column_stack([np.interp(bw_imu_t, bw_arr["gt_t"], bw_arr["w_E_m_gt_rads"][:, j]) for j in range(3)])
    pg_wE_imu = np.column_stack([np.interp(pg_imu_t, pg_arr["gt_t"], pg_arr["w_E_m_gt_rads"][:, j]) for j in range(3)])
    truth_bw_nw = {**truth_bw, "_arrays": {**bw_arr, "w_E_m_gt_rads": np.zeros_like(bw_arr["w_E_m_gt_rads"])}}
    truth_pg_nw = {**truth_pg, "_arrays": {**pg_arr, "w_E_m_gt_rads": np.zeros_like(pg_arr["w_E_m_gt_rads"])}}

    # =========================================================================
    # CHECK 1: Offline 4D pure-gravity filter (primary) + diagnostics (6D, no-wE)
    # =========================================================================
    print("\n=== Running Check 1: Offline 4D Pure-Gravity Filter (exact gt_t alignment) ===")
    bw_t0 = float(rlg_bw["gt_t"][0])
    m_stat_bw = (bw_imu_t >= bw_t0) & (bw_imu_t <= bw_t0 + T_stat)
    bg_init_bw_M = bw_imu_gyr[m_stat_bw].mean(axis=0)

    res_bw1_m_4d = run_offline_gravity_filter(
        bw_imu_t, bw_imu_gyr, bw_imu_acc, bw_tum_t, bw_tum_p, bw_tum_R,
        rlg_bw, truth_bw, LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"],
        bg_init_bw_M, P_bg0_bw_M, estimate_ba=False,
    )
    res_bw1_m_6d = run_offline_gravity_filter(
        bw_imu_t, bw_imu_gyr, bw_imu_acc, bw_tum_t, bw_tum_p, bw_tum_R,
        rlg_bw, truth_bw, LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"],
        bg_init_bw_M, P_bg0_bw_M, estimate_ba=True,
        Q_ba=LOCKED["M"]["Q_ba"], init_sigma_ba_mg=LOCKED["M"]["init_sigma_ba_mg"],
    )
    bw_gyr_nw = bw_imu_gyr - bw_wE_imu
    res_bw1_m_4d_nw = run_offline_gravity_filter(
        bw_imu_t, bw_gyr_nw, bw_imu_acc, bw_tum_t, bw_tum_p, bw_tum_R,
        rlg_bw, truth_bw_nw, LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"],
        bw_gyr_nw[m_stat_bw].mean(axis=0), P_bg0_bw_M, estimate_ba=False,
    )

    bw1_e_4d_seeds = {}
    bw1_e_6d_seeds = {}
    bw1_e_4d_noaccinj_seeds = {}
    bw1_e_6d_nw_seeds = {}
    for s in E_SEEDS:
        data_root = REPO / ("outputs/tr/data" if s <= 55 else "outputs/ie2/data")
        inj_path = data_root / f"seed_{s}/Beltway1/m300/imu.txt"
        st_imu, sgyr, sacc = load_imu_txt(inj_path)
        m_st_s = (st_imu >= bw_t0) & (st_imu <= bw_t0 + T_stat)
        bg_init_s = sgyr[m_st_s].mean(axis=0)

        bw1_e_4d_seeds[f"seed_{s}"] = run_offline_gravity_filter(
            st_imu, sgyr, sacc, bw_tum_t, bw_tum_p, bw_tum_R,
            rlg_bw, truth_bw, LOCKED["E"]["Q_gyr"], LOCKED["E"]["Q_bg"],
            bg_init_s, P_bg0_bw_E, e_ts=e_ts, e_bias_rads=e_biases[s], estimate_ba=False,
        )
        bw1_e_6d_seeds[f"seed_{s}"] = run_offline_gravity_filter(
            st_imu, sgyr, sacc, bw_tum_t, bw_tum_p, bw_tum_R,
            rlg_bw, truth_bw, LOCKED["E"]["Q_gyr"], LOCKED["E"]["Q_bg"],
            bg_init_s, P_bg0_bw_E, e_ts=e_ts, e_bias_rads=e_biases[s], estimate_ba=True,
            Q_ba=LOCKED["E"]["Q_ba"], init_sigma_ba_mg=LOCKED["E"]["init_sigma_ba_mg"],
        )
        bw1_e_4d_noaccinj_seeds[f"seed_{s}"] = run_offline_gravity_filter(
            st_imu, sgyr, bw_imu_acc, bw_tum_t, bw_tum_p, bw_tum_R,
            rlg_bw, truth_bw, LOCKED["E"]["Q_gyr"], LOCKED["E"]["Q_bg"],
            bg_init_s, P_bg0_bw_E, e_ts=e_ts, e_bias_rads=e_biases[s], estimate_ba=False,
        )
        s_wE = np.column_stack([np.interp(st_imu, bw_arr["gt_t"], bw_arr["w_E_m_gt_rads"][:, j]) for j in range(3)])
        sgyr_nw = sgyr - s_wE
        bw1_e_6d_nw_seeds[f"seed_{s}"] = run_offline_gravity_filter(
            st_imu, sgyr_nw, sacc, bw_tum_t, bw_tum_p, bw_tum_R,
            rlg_bw, truth_bw_nw, LOCKED["E"]["Q_gyr"], LOCKED["E"]["Q_bg"],
            sgyr_nw[m_st_s].mean(axis=0), P_bg0_bw_E, e_ts=e_ts, e_bias_rads=e_biases[s], estimate_ba=True,
            Q_ba=LOCKED["E"]["Q_ba"], init_sigma_ba_mg=LOCKED["E"]["init_sigma_ba_mg"],
        )

    def summarize_seed_dict(d: Dict[str, dict]) -> dict:
        vals = list(d.values())
        return {
            "n_seeds": len(vals),
            "eW_t5_max_mean_deg": round(float(np.mean([v["eW_t5_max_deg"] for v in vals])), 4),
            "eW_t5_max_worst_deg": round(float(np.max([v["eW_t5_max_deg"] for v in vals])), 4),
            "eW_mov_p90_mean_deg": round(float(np.mean([v["eW_mov_p90_deg"] for v in vals])), 4),
            "eW_mov_p90_worst_deg": round(float(np.max([v["eW_mov_p90_deg"] for v in vals])), 4),
            "bg_all_p90_mean_dph": round(float(np.mean([v["bg_all_p90_dph"] for v in vals])), 3),
            "bg_all_p90_worst_dph": round(float(np.max([v["bg_all_p90_dph"] for v in vals])), 3),
            "bg_all_rms_mean_dph": round(float(np.mean([v["bg_all_rms_dph"] for v in vals])), 3),
            "bend_z_nonov_max_mean_m": round(float(np.mean([v["bend_z_100m_t10"]["nonov_max_abs_m"] for v in vals])), 5),
            "bend_z_nonov_max_worst_m": round(float(np.max([v["bend_z_100m_t10"]["nonov_max_abs_m"] for v in vals])), 5),
            "bend_z_sliding_max_mean_m": round(float(np.mean([v["bend_z_100m_t10"]["sliding_max_abs_m"] for v in vals])), 5),
            "bend_z_sliding_max_worst_m": round(float(np.max([v["bend_z_100m_t10"]["sliding_max_abs_m"] for v in vals])), 5),
        }

    t_pg0 = float(pg_tum_t[0])
    wE_pg0 = np.array([np.interp(t_pg0, pg_arr["gt_t"], pg_arr["w_E_m_gt_rads"][:, j]) for j in range(3)])
    bg_true_pg0 = pg_arr["b_sensor_full_rads"] + wE_pg0
    pg_gyr_nw = pg_imu_gyr - pg_wE_imu

    pg1_a_dirs_4d = {}
    pg1_a_dirs_ss = {}
    pg1_a_dirs_6d = {}
    pg1_a_dirs_4d_nw = {}
    for ang_deg in range(0, 360, 45):
        rad = ang_deg * DEG2RAD
        db0 = np.array([math.cos(rad), math.sin(rad), 0.0]) * (LOCKED["pg1_a_err_dph"] * DPH2RADS)
        bg0 = bg_true_pg0 + db0
        key = f"deg_{ang_deg:03d}"
        pg1_a_dirs_4d[key] = run_offline_gravity_filter(
            pg_imu_t, pg_imu_gyr, pg_imu_acc, pg_tum_t, pg_tum_p, pg_tum_R,
            rlg_pg, truth_pg, LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"],
            bg0, (LOCKED["pg1_a_err_dph"] * DPH2RADS) ** 2, estimate_ba=False,
        )
        pg1_a_dirs_ss[key] = run_offline_gravity_filter(
            pg_imu_t, pg_imu_gyr, pg_imu_acc, pg_tum_t, pg_tum_p, pg_tum_R,
            rlg_pg, truth_pg, LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"],
            bg0, p22_M, estimate_ba=False,
        )
        pg1_a_dirs_6d[key] = run_offline_gravity_filter(
            pg_imu_t, pg_imu_gyr, pg_imu_acc, pg_tum_t, pg_tum_p, pg_tum_R,
            rlg_pg, truth_pg, LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"],
            bg0, (LOCKED["pg1_a_err_dph"] * DPH2RADS) ** 2, estimate_ba=True,
            Q_ba=LOCKED["M"]["Q_ba"], init_sigma_ba_mg=LOCKED["M"]["init_sigma_ba_mg"],
        )
        pg1_a_dirs_4d_nw[key] = run_offline_gravity_filter(
            pg_imu_t, pg_gyr_nw, pg_imu_acc, pg_tum_t, pg_tum_p, pg_tum_R,
            rlg_pg, truth_pg_nw, LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"],
            pg_arr["b_sensor_full_rads"] + db0, (LOCKED["pg1_a_err_dph"] * DPH2RADS) ** 2, estimate_ba=False,
        )

    def summarize_pg1a(d: Dict[str, dict]) -> dict:
        vals = list(d.values())
        return {
            "n_dirs": len(vals),
            "eW_t5_max_mean_deg": round(float(np.mean([v["eW_t5_max_deg"] for v in vals])), 4),
            "eW_t5_max_worst_deg": round(float(np.max([v["eW_t5_max_deg"] for v in vals])), 4),
            "eW_mov_p90_mean_deg": round(float(np.mean([v["eW_mov_p90_deg"] for v in vals])), 4),
            "eW_mov_p90_worst_deg": round(float(np.max([v["eW_mov_p90_deg"] for v in vals])), 4),
            "eW_mov_t5_p90_worst_deg": round(float(np.max([v["eW_mov_t5_p90_deg"] for v in vals])), 4),
            "bg_all_p90_mean_dph": round(float(np.mean([v["bg_all_p90_dph"] for v in vals])), 3),
            "bg_all_p90_worst_dph": round(float(np.max([v["bg_all_p90_dph"] for v in vals])), 3),
            "bg_spiral_8_60_max_mean_dph": round(float(np.mean([v["bg_spiral_8_60_max_dph"] for v in vals])), 3),
            "bg_spiral_8_60_max_worst_dph": round(float(np.max([v["bg_spiral_8_60_max_dph"] for v in vals])), 3),
            "bg_spiral_wz8_max_worst_dph": round(float(np.max([v["bg_spiral_wz8_max_dph"] for v in vals])), 3),
            "bend_z_nonov_max_mean_m": round(float(np.mean([v["bend_z_100m_t10"]["nonov_max_abs_m"] for v in vals])), 5),
            "bend_z_nonov_max_worst_m": round(float(np.max([v["bend_z_100m_t10"]["nonov_max_abs_m"] for v in vals])), 5),
            "bend_z_sliding_max_mean_m": round(float(np.mean([v["bend_z_100m_t10"]["sliding_max_abs_m"] for v in vals])), 5),
            "bend_z_sliding_max_worst_m": round(float(np.max([v["bend_z_100m_t10"]["sliding_max_abs_m"] for v in vals])), 5),
        }

    res_pg1_b_4d = run_offline_gravity_filter(
        pg_imu_t, pg_imu_gyr, pg_imu_acc, pg_tum_t, pg_tum_p, pg_tum_R,
        rlg_pg, truth_pg, LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"],
        np.zeros(3, dtype=np.float64), (LOCKED["pg1_b_sigma_dph"] * DPH2RADS) ** 2, estimate_ba=False,
    )
    res_pg1_b_6d = run_offline_gravity_filter(
        pg_imu_t, pg_imu_gyr, pg_imu_acc, pg_tum_t, pg_tum_p, pg_tum_R,
        rlg_pg, truth_pg, LOCKED["M"]["Q_gyr"], LOCKED["M"]["Q_bg"],
        np.zeros(3, dtype=np.float64), (LOCKED["pg1_b_sigma_dph"] * DPH2RADS) ** 2, estimate_ba=True,
        Q_ba=LOCKED["M"]["Q_ba"], init_sigma_ba_mg=LOCKED["M"]["init_sigma_ba_mg"],
    )

    # =========================================================================
    # CHECK 2: B2 bias in PG1 spiral [8, 60] s + PG1-B 30 s error
    # =========================================================================
    print("\n=== Running Check 2: PG1 Spiral B2 Bias (exact timestamp R_rlg) ===")
    c2 = check2_pg1_spiral_b2_bias(
        pg_imu_t, pg_imu_gyr, pg_imu_acc, pg_tum_t, pg_tum_p, pg_tum_R,
        rlg_pg, truth_pg, res_pg1_b_4d,
    )

    # =========================================================================
    # CHECK 3: Cruise segment t in [30, 150] s
    # =========================================================================
    print("\n=== Running Check 3: Cruise Segment [30, 150] s ===")
    c3 = check3_cruise_30_150s(truth_bw, e_ts, e_biases)

    # =========================================================================
    # VERDICT EVALUATION AGAINST LOCKED PRELOCK THRESHOLDS
    # =========================================================================
    bw1_e_sum_4d = summarize_seed_dict(bw1_e_4d_seeds)
    bw1_e_sum_6d = summarize_seed_dict(bw1_e_6d_seeds)
    bw1_e_sum_noacc = summarize_seed_dict(bw1_e_4d_noaccinj_seeds)
    bw1_e_sum_6d_nw = summarize_seed_dict(bw1_e_6d_nw_seeds)
    pg1_a_sum_4d = summarize_pg1a(pg1_a_dirs_4d)
    pg1_a_sum_ss = summarize_pg1a(pg1_a_dirs_ss)
    pg1_a_sum_6d = summarize_pg1a(pg1_a_dirs_6d)
    pg1_a_sum_4d_nw = summarize_pg1a(pg1_a_dirs_4d_nw)

    def eval_c1_group(name: str, ew_max: float, ew_mov_p90: float, bg_p90: float, bend_nonov: float, bend_slid: float, bg_sp_max: Optional[float] = None) -> dict:
        checks = {
            "eW_t5_max_le_0.50": bool(ew_max <= 0.50),
            "eW_mov_p90_le_0.25": bool(ew_mov_p90 <= 0.25),
            "bg_all_p90_le_12.0": bool(bg_p90 <= 12.0),
            "bend_z_t10_nonov_le_0.05": bool(bend_nonov <= 0.05),
            "bend_z_t10_sliding_le_0.05": bool(bend_slid <= 0.05),
        }
        if bg_sp_max is not None:
            checks["pg1_spiral_max_le_20.0"] = bool(bg_sp_max <= 20.0)
        return {"group": name, "pass": all(checks.values()), "checks": checks}

    v_bw1_m = eval_c1_group(
        "BW1-M (4D)",
        res_bw1_m_4d["eW_t5_max_deg"],
        res_bw1_m_4d["eW_mov_p90_deg"],
        res_bw1_m_4d["bg_all_p90_dph"],
        res_bw1_m_4d["bend_z_100m_t10"]["nonov_max_abs_m"],
        res_bw1_m_4d["bend_z_100m_t10"]["sliding_max_abs_m"],
    )
    v_bw1_e = eval_c1_group(
        "BW1-E 15-seed mean (4D)",
        bw1_e_sum_4d["eW_t5_max_mean_deg"],
        bw1_e_sum_4d["eW_mov_p90_mean_deg"],
        bw1_e_sum_4d["bg_all_p90_mean_dph"],
        bw1_e_sum_4d["bend_z_nonov_max_mean_m"],
        bw1_e_sum_4d["bend_z_sliding_max_mean_m"],
    )
    v_pg1_a_worst = eval_c1_group(
        "PG1-A worst-dir (4D)",
        pg1_a_sum_4d["eW_t5_max_worst_deg"],
        pg1_a_sum_4d["eW_mov_p90_worst_deg"],
        pg1_a_sum_4d["bg_all_p90_worst_dph"],
        pg1_a_sum_4d["bend_z_nonov_max_worst_m"],
        pg1_a_sum_4d["bend_z_sliding_max_worst_m"],
        bg_sp_max=pg1_a_sum_4d["bg_spiral_8_60_max_worst_dph"],
    )
    v_pg1_a_mean = eval_c1_group(
        "PG1-A mean-dir (4D)",
        pg1_a_sum_4d["eW_t5_max_mean_deg"],
        pg1_a_sum_4d["eW_mov_p90_mean_deg"],
        pg1_a_sum_4d["bg_all_p90_mean_dph"],
        pg1_a_sum_4d["bend_z_nonov_max_mean_m"],
        pg1_a_sum_4d["bend_z_sliding_max_mean_m"],
        bg_sp_max=pg1_a_sum_4d["bg_spiral_8_60_max_mean_dph"],
    )
    pg1_b_cold_flag = bool(
        res_pg1_b_4d["eW_t5_max_deg"] > 1.0
        or res_pg1_b_4d["bend_z_100m_t10"]["nonov_max_abs_m"] > 0.15
        or res_pg1_b_4d["bend_z_100m_t10"]["sliding_max_abs_m"] > 0.15
    )

    c2_body_raw_max = c2["ie2_tum_truebg"]["body_xy_raw_5s"]["max_deg"]
    c2_body_nb_max = c2["ie2_tum_truebg"]["body_xy_ba_sub_5s"]["max_deg"]
    c2_world_raw_max = c2["ie2_tum_truebg"]["world_xy_raw_5s"]["max_deg"]
    c2_pg1b_30s = c2["pg1b_vs_ie3s_pg_bg_error"]["pg1b_at_30s_dph"]
    v_c2 = {
        "body_raw_5s_max_le_0.15": bool(c2_body_raw_max <= 0.15),
        "body_ba_sub_5s_max_le_0.15": bool(c2_body_nb_max <= 0.15),
        "world_raw_5s_max_le_0.15": bool(c2_world_raw_max <= 0.15),
        "pg1b_30s_lt_70": bool(c2_pg1b_30s < 70.0),
        "pass_raw_body": bool(c2_body_raw_max <= 0.15 and c2_pg1b_30s < 70.0),
        "pass_ba_sub_body": bool(c2_body_nb_max <= 0.15 and c2_pg1b_30s < 70.0),
    }

    c3_m = c3["IE3S_M"]["rep1"]
    c3_e_mu = c3["IE3S_E"]["common_mode_mu_rms_dph"]
    c3_att = c3["mu_rms_attenuation_noTheta_over_IE3S"]
    c3_rat_x = c3["IE3S_E"]["std_over_sigma_rep"]["x_mean"]
    c3_rat_y = c3["IE3S_E"]["std_over_sigma_rep"]["y_mean"]
    c3_rat_2d = c3["IE3S_E"]["std_over_sigma_rep"]["2d_mean"]
    v_c3 = {
        "ie3s_m_rms_le_8.0": bool(c3_m["rms_dph"] <= 8.0),
        "ie3s_m_max_le_15.0": bool(c3_m["max_dph"] <= 15.0),
        "ie3s_e_mu_rms_le_6.0": bool(c3_e_mu <= 6.0),
        "ie3s_e_atten_ge_5x": bool(c3_att >= 5.0),
        "ie3s_e_std_over_sig_in_0.7_1.4": bool(
            0.7 <= c3_rat_x <= 1.4 and 0.7 <= c3_rat_y <= 1.4 and 0.7 <= c3_rat_2d <= 1.4
        ),
    }
    v_c3["pass"] = all(v_c3.values())

    out = {
        "host": "9950x",
        "locked_params": LOCKED,
        "R_g_scan_rad2": R_G_SCAN_RAD2,
        "steady_state_4d": {
            "M": {
                "omega_0_s": round(om0_M, 6),
                "K_phi_s": round(kphi_M, 6),
                "sigma_bg_inf_1d_dph": round(math.sqrt(p22_M) * RAD2DPH, 3),
                "sigma_bg0_stat5s_dph": round(math.sqrt(P_bg0_bw_M) * RAD2DPH, 3),
            },
            "E": {
                "omega_0_s": round(om0_E, 6),
                "K_phi_s": round(kphi_E, 6),
                "sigma_bg_inf_1d_dph": round(math.sqrt(p22_E) * RAD2DPH, 3),
                "sigma_bg0_stat5s_dph": round(math.sqrt(P_bg0_bw_E) * RAD2DPH, 3),
            },
        },
        "check1": {
            "BW1_M_4D": strip_arrays(res_bw1_m_4d),
            "BW1_E_4D_summary": bw1_e_sum_4d,
            "BW1_E_4D_seeds": strip_arrays(bw1_e_4d_seeds),
            "PG1_A_4D_summary": pg1_a_sum_4d,
            "PG1_A_4D_dirs": strip_arrays(pg1_a_dirs_4d),
            "PG1_A_4D_steady_prior_summary": pg1_a_sum_ss,
            "PG1_B_4D": strip_arrays(res_pg1_b_4d),
            "diagnostics": {
                "BW1_M_6D": strip_arrays(res_bw1_m_6d),
                "BW1_M_4D_no_wE": strip_arrays(res_bw1_m_4d_nw),
                "BW1_E_6D_summary": bw1_e_sum_6d,
                "BW1_E_4D_no_acc_inj_summary": bw1_e_sum_noacc,
                "BW1_E_6D_no_wE_summary": bw1_e_sum_6d_nw,
                "PG1_A_6D_summary": pg1_a_sum_6d,
                "PG1_A_4D_no_wE_summary": pg1_a_sum_4d_nw,
                "PG1_B_6D": strip_arrays(res_pg1_b_6d),
            },
            "verdicts": {
                "BW1_M": v_bw1_m,
                "BW1_E": v_bw1_e,
                "PG1_A_worst_dir": v_pg1_a_worst,
                "PG1_A_mean_dir": v_pg1_a_mean,
                "check1_primary_pass": bool(v_bw1_m["pass"] and v_bw1_e["pass"] and v_pg1_a_worst["pass"]),
                "PG1_B_cold_start_requires_static_or_warm": pg1_b_cold_flag,
            },
        },
        "check2": {**c2, "verdict": v_c2},
        "check3": {**c3, "verdict": v_c3},
    }

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "t0c_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")

    print("\n================ T0c SUMMARY (EXACT TIMESTAMP ALIGNMENT) ================")
    print("[Check 1: 4D Pure-Gravity Slow Tracking]")
    print(
        f"  BW1-M (4D): max_eW(t>=5)={res_bw1_m_4d['eW_t5_max_deg']:.4f} deg, mov_P90={res_bw1_m_4d['eW_mov_p90_deg']:.4f} deg, "
        f"bg_P90={res_bw1_m_4d['bg_all_p90_dph']:.2f} dph, "
        f"bend_z(nonov/slid)={res_bw1_m_4d['bend_z_100m_t10']['nonov_max_abs_m']:.4f}/{res_bw1_m_4d['bend_z_100m_t10']['sliding_max_abs_m']:.4f} m -> PASS={v_bw1_m['pass']}"
    )
    print(
        f"    [Diag BW1-M 4D no-wE]: max_eW={res_bw1_m_4d_nw['eW_t5_max_deg']:.4f} deg, mov_P90={res_bw1_m_4d_nw['eW_mov_p90_deg']:.4f} deg, "
        f"bg_P90={res_bw1_m_4d_nw['bg_all_p90_dph']:.2f} dph, "
        f"bend_z(nonov/slid)={res_bw1_m_4d_nw['bend_z_100m_t10']['nonov_max_abs_m']:.4f}/{res_bw1_m_4d_nw['bend_z_100m_t10']['sliding_max_abs_m']:.4f} m"
    )
    print(
        f"  BW1-E (4D, 15-seed mean): max_eW={bw1_e_sum_4d['eW_t5_max_mean_deg']:.4f} deg, mov_P90={bw1_e_sum_4d['eW_mov_p90_mean_deg']:.4f} deg, "
        f"bg_P90={bw1_e_sum_4d['bg_all_p90_mean_dph']:.2f} dph, "
        f"bend_z(nonov/slid)={bw1_e_sum_4d['bend_z_nonov_max_mean_m']:.4f}/{bw1_e_sum_4d['bend_z_sliding_max_mean_m']:.4f} m -> PASS={v_bw1_e['pass']}"
    )
    print(
        f"    [Diag BW1-E 6D +ba]: max_eW={bw1_e_sum_6d['eW_t5_max_mean_deg']:.4f} deg, mov_P90={bw1_e_sum_6d['eW_mov_p90_mean_deg']:.4f} deg, "
        f"bg_P90={bw1_e_sum_6d['bg_all_p90_mean_dph']:.2f} dph, "
        f"bend_z(nonov/slid)={bw1_e_sum_6d['bend_z_nonov_max_mean_m']:.4f}/{bw1_e_sum_6d['bend_z_sliding_max_mean_m']:.4f} m"
    )
    print(
        f"    [Diag BW1-E 6D +ba no-wE]: max_eW={bw1_e_sum_6d_nw['eW_t5_max_mean_deg']:.4f} deg, mov_P90={bw1_e_sum_6d_nw['eW_mov_p90_mean_deg']:.4f} deg, "
        f"bg_P90={bw1_e_sum_6d_nw['bg_all_p90_mean_dph']:.2f} dph, "
        f"bend_z(nonov/slid)={bw1_e_sum_6d_nw['bend_z_nonov_max_mean_m']:.4f}/{bw1_e_sum_6d_nw['bend_z_sliding_max_mean_m']:.4f} m"
    )
    print(
        f"    [Diag BW1-E 4D no-acc-inj]: max_eW={bw1_e_sum_noacc['eW_t5_max_mean_deg']:.4f} deg, mov_P90={bw1_e_sum_noacc['eW_mov_p90_mean_deg']:.4f} deg, "
        f"bg_P90={bw1_e_sum_noacc['bg_all_p90_mean_dph']:.2f} dph, "
        f"bend_z(nonov/slid)={bw1_e_sum_noacc['bend_z_nonov_max_mean_m']:.4f}/{bw1_e_sum_noacc['bend_z_sliding_max_mean_m']:.4f} m"
    )
    print(
        f"  PG1-A (4D, 8-dir mean/worst): max_eW={pg1_a_sum_4d['eW_t5_max_mean_deg']:.4f}/{pg1_a_sum_4d['eW_t5_max_worst_deg']:.4f} deg, "
        f"mov_P90={pg1_a_sum_4d['eW_mov_p90_mean_deg']:.4f}/{pg1_a_sum_4d['eW_mov_p90_worst_deg']:.4f} deg, "
        f"bg_P90={pg1_a_sum_4d['bg_all_p90_mean_dph']:.2f}/{pg1_a_sum_4d['bg_all_p90_worst_dph']:.2f} dph, "
        f"sp_peak={pg1_a_sum_4d['bg_spiral_8_60_max_mean_dph']:.2f}/{pg1_a_sum_4d['bg_spiral_8_60_max_worst_dph']:.2f} dph, "
        f"bend_z(nonov/slid worst)={pg1_a_sum_4d['bend_z_nonov_max_worst_m']:.4f}/{pg1_a_sum_4d['bend_z_sliding_max_worst_m']:.4f} m -> PASS(worst)={v_pg1_a_worst['pass']}"
    )
    print(
        f"    [Diag PG1-A 4D no-wE mean/worst]: max_eW={pg1_a_sum_4d_nw['eW_t5_max_mean_deg']:.4f}/{pg1_a_sum_4d_nw['eW_t5_max_worst_deg']:.4f} deg, "
        f"mov_P90={pg1_a_sum_4d_nw['eW_mov_p90_mean_deg']:.4f}/{pg1_a_sum_4d_nw['eW_mov_p90_worst_deg']:.4f} deg, "
        f"bg_P90={pg1_a_sum_4d_nw['bg_all_p90_mean_dph']:.2f}/{pg1_a_sum_4d_nw['bg_all_p90_worst_dph']:.2f} dph, "
        f"sp_peak={pg1_a_sum_4d_nw['bg_spiral_8_60_max_mean_dph']:.2f}/{pg1_a_sum_4d_nw['bg_spiral_8_60_max_worst_dph']:.2f} dph, "
        f"bend_z(nonov/slid worst)={pg1_a_sum_4d_nw['bend_z_nonov_max_worst_m']:.4f}/{pg1_a_sum_4d_nw['bend_z_sliding_max_worst_m']:.4f} m"
    )
    print(
        f"  PG1-B (4D cold): max_eW(t>=5)={res_pg1_b_4d['eW_t5_max_deg']:.4f} deg, mov_P90={res_pg1_b_4d['eW_mov_p90_deg']:.4f} deg, "
        f"bg@10s={res_pg1_b_4d['bg_at_10s']['err_norm_dph']:.2f}, bg@30s={res_pg1_b_4d['bg_at_30s']['err_norm_dph']:.2f} dph, "
        f"bend_z(nonov/slid)={res_pg1_b_4d['bend_z_100m_t10']['nonov_max_abs_m']:.4f}/{res_pg1_b_4d['bend_z_100m_t10']['sliding_max_abs_m']:.4f} m -> cold_flag={pg1_b_cold_flag}"
    )

    print("\n[Check 2: PG1 Spiral [8,60]s B2 Bias (exact timestamp R_rlg)]")
    print(f"  B2 replay verify vs IE3S logged z_g: rms={c2['b2_replay_verification_vs_ie3s_logged_zg']['rms_xyz_mg']} mg")
    print(f"  m300 static roof ba [111,118]s: {c2['m300_roof_static_ba_111_118s_mg']} mg (xy={c2['m300_roof_static_ba_xy_deg']:.4f} deg)")
    for ksrc in ("ie2_tum_truebg", "ie2_tum_pg1b_bg", "ie3s_pg_logged_zg"):
        s2 = c2[ksrc]
        print(
            f"  {ksrc}: body_raw_5s_max={s2['body_xy_raw_5s']['max_deg']:.4f} deg ({s2['body_xy_raw_5s']['max_mg']:.2f} mg), "
            f"body_ba_sub_5s_max={s2['body_xy_ba_sub_5s']['max_deg']:.4f} deg ({s2['body_xy_ba_sub_5s']['max_mg']:.2f} mg), "
            f"world_raw_5s_max={s2['world_xy_raw_5s']['max_deg']:.4f} deg ({s2['world_xy_raw_5s']['max_mg']:.2f} mg), "
            f"world_ba_sub_5s_max={s2['world_xy_ba_sub_5s']['max_deg']:.4f} deg ({s2['world_xy_ba_sub_5s']['max_mg']:.2f} mg)"
        )
    p2 = c2["pg1b_vs_ie3s_pg_bg_error"]
    print(
        f"  PG1-B vs IE3S_PG bg err: @10s {p2['pg1b_at_10s_dph']:.2f} vs {p2['ie3s_pg_at_10s_dph']:.2f} dph | "
        f"@30s {p2['pg1b_at_30s_dph']:.2f} vs {p2['ie3s_pg_at_30s_dph']:.2f} dph ({p2['pg1b_share_of_ie3s_at_30s_pct']:.1f}%)"
    )

    print("\n[Check 3: Cruise [30,150]s]")
    for rep, rv in c3["IE3S_M"].items():
        print(f"  IE3S_M/{rep}: RMS={rv['rms_dph']:.3f} dph (inert={rv['inertial_rms_dph']:.3f}), Max={rv['max_dph']:.3f} dph, P90={rv['p90_dph']:.3f} dph")
    print(
        f"  IE3S_E (15 seeds): RMS(|mu|)={c3_e_mu:.3f} dph (max={c3['IE3S_E']['common_mode_mu_max_dph']:.3f}), "
        f"IE3S_noTheta_E RMS(|mu|)={c3['IE3S_noTheta_E']['common_mode_mu_rms_dph']:.3f} dph -> atten={c3_att:.2f}x"
    )
    r3 = c3["IE3S_E"]["std_over_sigma_rep"]
    print(
        f"  IE3S_E std/sigma_rep: x={r3['x_mean']:.3f} {r3['x_min_max']}, y={r3['y_mean']:.3f} {r3['y_min_max']}, "
        f"2d={r3['2d_mean']:.3f} {r3['2d_min_max']} -> PASS={v_c3['pass']}"
    )
    print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
