#!/usr/bin/env python3
"""IE-v2 T0b: Read-only audit of startup gyro bias b_g self-reported uncertainty optimism.

Host: 9950x (container lio-lab, /project).
Inputs (all read-only):
  - /mnt/sata/datasets/odyssey/{Beltway1,ParkingGarage1}/{m300/imu.txt,refsys/imu.txt,refsys/navsatfix.txt,metadata/lidar_timestamps.txt}
  - scripts/ie3s/rlg_ref.py (pure Earth-rotation-compensated RLG attitude reference)
  - configs/eval/odyssey_gt_cal.json
  - outputs/tr/data/seed_{11..55}/Beltway1/m300/imu.txt & outputs/ie2/data/seed_{66..165}/Beltway1/m300/imu.txt
  - outputs/ie2/{IE2_M,IE2_PG,IE2_E,IE2_noTheta_M,IE2_noTheta_E}/*/ie_diag.csv
  - outputs/ie3s/{IE3S_M,IE3S_PG,IE3S_E,IE3S_noTheta_M,IE3S_noTheta_E}/*/ie_diag.csv

Outputs:
  - outputs/ie_v2/t0b/t0b_results.json
"""
import csv
import json
import math
import os
import pathlib
import sys
from typing import Any, Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "8")

import numpy as np

sys.path.insert(0, "/project/scripts/ie3s")
sys.path.insert(0, "/project/scripts/odyssey")

from rlg_ref import build_pure_rlg_ref, exp_so3, tilt_err_from_up
from calib_gt_extrinsic import integrate_gyro_window, log_so3

REPO = pathlib.Path("/project")
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
OUT_DIR = REPO / "outputs/ie_v2/t0b"

DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
RAD2DPH = (180.0 / math.pi) * 3600.0
DPH2RADS = DEG2RAD / 3600.0

EVAL_TIMES = [2.0, 5.0, 8.0, 10.0, 15.0, 20.0, 30.0]
E_SEEDS = [11, 22, 33, 44, 55, 66, 77, 88, 99, 110, 121, 132, 143, 154, 165]
REPS = ["rep1", "rep2", "rep3"]

# Scenario E injection parameters (from scripts/tr/inject_imu.py & scripts/ie2/inject_imu_ie2.py)
G_ACC = 9.81
ARW_RAD_SQRTS = (0.2 * DEG2RAD) / 60.0
ACC_CONST_MAG = 6.0e-3 * G_ACC
ACC_OU_SIGMA = 3.0e-3 * G_ACC
ACC_OU_TAU = 600.0
GYR_CONST_SIGMA = 5.0 * DPH2RADS
GYR_OU_SIGMA = 3.0 * DPH2RADS
GYR_OU_TAU = 300.0


def generate_ou(rng: np.random.Generator, dt: np.ndarray, sigma: float, tau: float, dim: int) -> np.ndarray:
    n = len(dt)
    b = np.zeros((n, dim), dtype=np.float64)
    b[0] = rng.normal(0.0, sigma, size=dim)
    phi = np.exp(-dt / tau)
    scale = sigma * np.sqrt(np.maximum(0.0, 1.0 - phi * phi))
    xi = rng.normal(0.0, 1.0, size=(n, dim))
    for k in range(1, n):
        b[k] = phi[k] * b[k - 1] + scale[k] * xi[k]
    return b


def compute_earth_rot_gtW(sd: pathlib.Path, gt_t: np.ndarray, p_lvl: np.ndarray) -> Tuple[np.ndarray, float]:
    """Reconstruct Earth rotation vector in leveled GT world frame (identical to rlg_ref.py)."""
    nav = np.loadtxt(sd / "refsys/navsatfix.txt")
    lat0, lon0 = float(nav[0, 1]), float(nav[0, 2])
    nav_t = nav[:, 0] * 1e-9
    idx_n = np.clip(np.searchsorted(nav_t, gt_t), 0, len(nav_t) - 1)
    dE = (nav[idx_n, 2] - lon0) * DEG2RAD * 6378137.0 * math.cos(lat0 * DEG2RAD)
    dN = (nav[idx_n, 1] - lat0) * DEG2RAD * 6378137.0
    P_xy = p_lvl[:, :2] - p_lvl[:, :2].mean(0)
    G_en = np.column_stack([dE - dE.mean(), dN - dN.mean()])
    U2, _, Vt2 = np.linalg.svd(P_xy.T @ G_en)
    R_gt_to_enu = Vt2.T @ U2.T
    if np.linalg.det(R_gt_to_enu) < 0:
        Vt2[-1, :] *= -1
        R_gt_to_enu = Vt2.T @ U2.T
    omega_E = 7.2921159e-5
    w_E_enu = np.array([0.0, omega_E * math.cos(lat0 * DEG2RAD), omega_E * math.sin(lat0 * DEG2RAD)], dtype=np.float64)
    R3 = np.eye(3)
    R3[:2, :2] = R_gt_to_enu
    return R3.T @ w_E_enu, lat0


def calibrate_true_bg(seq: str, cal_cfg: dict) -> dict:
    """Estimate true m300 gyro bias (inertial + Earth-fixed effective) using pure RLG reference."""
    rlg = build_pure_rlg_ref(seq)
    sd = DATASET_ROOT / seq

    m300_raw = np.loadtxt(sd / "m300/imu.txt", dtype=np.float64)
    mt = m300_raw[:, 0] * 1e-9
    km = np.concatenate([[True], np.diff(mt) > 0.0])
    mt, mgyr = mt[km], m300_raw[km, 8:11]

    ref_raw = np.loadtxt(sd / "refsys/imu.txt", dtype=np.float64)
    rt = ref_raw[:, 0] * 1e-9
    kr = np.concatenate([[True], np.diff(rt) > 0.0])
    rt, rgyr = rt[kr], ref_raw[kr, 8:11]

    gt_t = rlg["gt_t"]
    t_rel = rlg["t_rel"]
    R_rlg = rlg["R_rlg"]
    w_E_gtW, lat0 = compute_earth_rot_gtW(sd, gt_t, rlg["p_lvl"])

    # Build non-overlapping 1.0 s windows across full sequence
    t_a = max(mt[0], rt[0], gt_t[0]) + 0.05
    t_b = min(mt[-1], rt[-1], gt_t[-1]) - 0.05
    edges = np.arange(t_a, t_b, 1.0)
    dR_r_list, win_ts = [], []
    for t0, t1 in zip(edges[:-1], edges[1:]):
        dRr = integrate_gyro_window(rt, rgyr, t0, t1)
        if dRr is not None:
            dR_r_list.append(dRr)
            win_ts.append((float(t0), float(t1)))

    R_cal = np.array(cal_cfg["per_seq"][seq]["r_seq_m300_from_pose"]["dR"], dtype=np.float64)
    R_rig_O_M = np.array(cal_cfg["per_seq"][seq]["r_rig_ouster_from_m300"]["dR_rig"], dtype=np.float64)
    b_init = np.array(cal_cfg["per_seq"][seq]["r_seq_m300_from_pose"]["est_bias_deg_s"], dtype=np.float64) * DEG2RAD

    slices = []
    for t0, t1 in win_ts:
        i0 = int(np.searchsorted(mt, t0, side="right"))
        i1 = int(np.searchsorted(mt, t1, side="left"))

        def interp_m(t: float, ir: int) -> np.ndarray:
            ta, tb = mt[ir - 1], mt[ir]
            al = (t - ta) / (tb - ta)
            return (1.0 - al) * mgyr[ir - 1] + al * mgyr[ir]

        w0, w1 = interp_m(t0, i0), interp_m(t1, i1)
        ts = np.concatenate([[t0], mt[i0:i1], [t1]])
        ws = np.vstack([w0[None, :], mgyr[i0:i1], w1[None, :]])
        dts = np.diff(ts)
        wmid = 0.5 * (ws[:-1] + ws[1:])
        slices.append((dts, wmid, t1 - t0))

    def int_slice(dts: np.ndarray, wmid: np.ndarray, b: np.ndarray) -> np.ndarray:
        R = np.eye(3)
        for dt_i, w in zip(dts, wmid - b[None, :]):
            R = R @ exp_so3(w * dt_i)
        return R

    def residuals(params: np.ndarray) -> np.ndarray:
        phi = params[:3]
        b = params[3:6]
        R_mr = exp_so3(phi) @ R_cal
        res = np.empty(len(slices) * 3, dtype=np.float64)
        for k, ((dts, wmid, T), dRr) in enumerate(zip(slices, dR_r_list)):
            dRm_ref = R_mr @ dRr @ R_mr.T
            dRm = int_slice(dts, wmid, b)
            res[3 * k : 3 * k + 3] = log_so3(dRm_ref.T @ dRm) / T
        return res

    x = np.concatenate([np.zeros(3), b_init])
    for it in range(6):
        r0 = residuals(x)
        J = np.zeros((len(r0), 6), dtype=np.float64)
        eps = 1e-6
        for j in range(6):
            dx = np.zeros(6)
            dx[j] = eps
            J[:, j] = (residuals(x + dx) - r0) / eps
        step = np.linalg.solve(J.T @ J, -J.T @ r0)
        x += step
        if np.linalg.norm(step) < 1e-10:
            break

    r0 = residuals(x)
    R_opt = exp_so3(x[:3]) @ R_cal
    b_opt = x[3:6]  # rad/s, constant inertial sensor bias in m300 frame
    res_mat_dph = r0.reshape(-1, 3) * RAD2DPH

    # Per-axis 1s window SE and 20s block SE (captures slow thermal drift)
    se_1s_axis = res_mat_dph.std(axis=0, ddof=1) / math.sqrt(len(res_mat_dph))
    block_means = []
    for k0 in range(0, len(res_mat_dph) - 19, 20):
        block_means.append(b_opt * RAD2DPH + res_mat_dph[k0 : k0 + 20].mean(0))
    block_means = np.array(block_means)
    block_std = block_means.std(axis=0, ddof=1)
    se_20s_blk = block_std / math.sqrt(len(block_means))

    # Piecewise estimates
    t_mids = np.array([0.5 * (a + b) - gt_t[0] for a, b in win_ts])
    piecewise = {}
    for ta, tb in [(0, 10), (0, 30), (30, 100), (100, 170), (170, 235)]:
        m = (t_mids >= ta) & (t_mids < tb)
        if np.sum(m) >= 3:
            bm = b_opt * RAD2DPH + res_mat_dph[m].mean(0)
            bse = res_mat_dph[m].std(axis=0, ddof=1) / math.sqrt(int(np.sum(m)))
            piecewise[f"{ta}_{tb}s"] = {
                "n_win": int(np.sum(m)),
                "b_sensor_xy_dph": [round(float(bm[0]), 3), round(float(bm[1]), 3)],
                "se_xy_dph": [round(float(bse[0]), 3), round(float(bse[1]), 3)],
            }

    b_local_0_30_rads = np.array(
        piecewise["0_30s"]["b_sensor_xy_dph"] + [float(b_opt[2] * RAD2DPH)], dtype=np.float64
    ) * DPH2RADS

    # Static window direct check
    valid = (mt >= rt[0]) & (mt <= rt[-1])
    mt_v, mgyr_v = mt[valid], mgyr[valid]
    rgyr_interp = np.column_stack([np.interp(mt_v, rt, rgyr[:, j]) for j in range(3)])
    rgyr_in_m = (R_opt @ rgyr_interp.T).T
    ig_v = np.clip(np.searchsorted(gt_t, mt_v), 0, len(gt_t) - 1)
    w_E_m_all = np.einsum("ij,njk,k->ni", R_opt, np.swapaxes(R_rlg[ig_v], 1, 2), w_E_gtW)

    static_checks = {}
    st_wins = [("start_0_5s", 0.0, 5.0), ("roof_155_180s", 155.0, 180.0)] if seq == "Beltway1" else [("roof_111_118s", 111.0, 118.0)]
    for wname, ta, tb in st_wins:
        mm = (mt_v >= gt_t[0] + ta) & (mt_v <= gt_t[0] + tb)
        rm = mgyr_v[mm].mean(0) * RAD2DPH
        rf = rgyr_in_m[mm].mean(0) * RAD2DPH
        we = w_E_m_all[mm].mean(0) * RAD2DPH
        static_checks[wname] = {
            "n_samples": int(np.sum(mm)),
            "raw_m300_xyz_dph": [round(float(v), 3) for v in rm],
            "ref_in_m_xyz_dph": [round(float(v), 3) for v in rf],
            "wE_m_xyz_dph": [round(float(v), 3) for v in we],
            "raw_minus_ref_xy_dph": [round(float(rm[0] - rf[0]), 3), round(float(rm[1] - rf[1]), 3)],
            "ref_minus_wE_xy_dph": [round(float(rf[0] - we[0]), 3), round(float(rf[1] - we[1]), 3)],
        }

    # 230s open-loop strapdown closure test against R_rlg
    n_gt = len(gt_t)
    R_m_est = np.zeros_like(R_rlg)
    R_m_est[0] = R_rlg[0] @ R_opt.T
    for k in range(n_gt - 1):
        i0 = int(np.searchsorted(mt, gt_t[k]))
        i1 = int(np.searchsorted(mt, gt_t[k + 1]))
        w_E_m = R_opt @ (R_rlg[k].T @ w_E_gtW)
        dR = np.eye(3)
        for i in range(max(0, i0), min(len(mt) - 1, i1)):
            dti = mt[i + 1] - mt[i]
            if 0.0 < dti < 0.05:
                wc = 0.5 * (mgyr[i] + mgyr[i + 1]) - b_opt - w_E_m
                dR = dR @ exp_so3(wc * dti)
        R_m_est[k + 1] = R_m_est[k] @ dR
    e_tilt = np.array([tilt_err_from_up((R_m_est[k] @ R_opt) @ R_rlg[k, 2, :]) * RAD2DEG for k in range(n_gt)])
    e_norm = np.linalg.norm(e_tilt, axis=1)
    k30 = int(np.searchsorted(t_rel, 30.0))

    # Earth rotation in m300 frame at each gt_t timestamp
    w_E_m_gt = np.einsum("ij,njk,k->ni", R_opt, np.swapaxes(R_rlg, 1, 2), w_E_gtW)

    # Also compute instantaneous RLG Earth-fixed angular velocity in m300 frame (1s window around t)
    # to quantify Ouster-m300 rig leakage (I - R_O_M) @ omega_M_earth
    rig_leak_gt = np.zeros((n_gt, 3), dtype=np.float64)
    rgyr_in_m_rt = (R_opt @ rgyr.T).T
    for k in range(n_gt):
        tk = gt_t[k]
        j0 = int(np.searchsorted(rt, tk - 0.25))
        j1 = int(np.searchsorted(rt, tk + 0.25))
        if j1 > j0:
            w_m_earth = rgyr_in_m_rt[j0:j1].mean(0) - w_E_m_gt[k]
            rig_leak_gt[k] = (np.eye(3) - R_rig_O_M) @ w_m_earth

    return {
        "seq": seq,
        "sources": {
            "m300_imu": str(sd / "m300/imu.txt"),
            "refsys_imu": str(sd / "refsys/imu.txt"),
            "navsatfix": str(sd / "refsys/navsatfix.txt"),
            "rlg_ref_script": "scripts/ie3s/rlg_ref.py",
            "gt_cal": "configs/eval/odyssey_gt_cal.json",
        },
        "lat0_deg": round(lat0, 6),
        "omega_E_horiz_dph": round(7.2921159e-5 * math.cos(lat0 * DEG2RAD) * RAD2DPH, 3),
        "n_windows_1s": len(slices),
        "dR_opt_vs_Rcal_deg": [round(float(v * RAD2DEG), 4) for v in x[:3]],
        "b_sensor_full_xyz_dph": [round(float(v * RAD2DPH), 3) for v in b_opt],
        "se_1s_axis_xyz_dph": [round(float(v), 3) for v in se_1s_axis],
        "se_20s_block_xyz_dph": [round(float(v), 3) for v in se_20s_blk],
        "block_20s_std_xy_dph": [round(float(block_std[0]), 3), round(float(block_std[1]), 3)],
        "window_1s_std_xy_dph": [round(float(res_mat_dph[:, 0].std(ddof=1)), 2), round(float(res_mat_dph[:, 1].std(ddof=1)), 2)],
        "piecewise": piecewise,
        "static_checks": static_checks,
        "closure_230s_vs_R_rlg": {
            "tilt_rms_deg": round(float(math.sqrt(np.mean(e_norm ** 2))), 4),
            "tilt_max_deg": round(float(e_norm.max()), 4),
            "tilt_end_deg": round(float(e_norm[-1]), 4),
            "tilt_at_30s_deg": round(float(e_norm[k30]), 4),
        },
        "_arrays": {
            "gt_t": gt_t,
            "t_rel": t_rel,
            "lidar_t0": rlg["lidar_t0"],
            "R_rlg": R_rlg,
            "R_opt": R_opt,
            "b_sensor_full_rads": b_opt,
            "b_sensor_0_30_rads": b_local_0_30_rads,
            "w_E_m_gt_rads": w_E_m_gt,
            "rig_leak_gt_rads": rig_leak_gt,
            "speed_gt": rlg["speed_gt"],
        },
    }


def reconstruct_scenario_e_biases() -> Tuple[np.ndarray, Dict[int, np.ndarray], dict]:
    """Reconstruct exact noiseless injected gyro bias (const + OU) for all 15 E seeds and verify against files."""
    src_imu = DATASET_ROOT / "Beltway1/m300/imu.txt"
    ts_ns_list, base_gyr_list = [], []
    with open(src_imu, "r") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = s.split()
            ts_ns_list.append(int(parts[0]))
            base_gyr_list.append([float(parts[8]), float(parts[9]), float(parts[10])])
    ts_ns = np.array(ts_ns_list, dtype=np.int64)
    ts_s = ts_ns * 1e-9
    base_gyr = np.array(base_gyr_list, dtype=np.float64)
    n = len(ts_ns)
    dt = np.empty(n, dtype=np.float64)
    diffs = np.diff(ts_ns) * 1e-9
    med_dt = float(np.median(diffs[diffs > 0]))
    dt[0] = med_dt
    dt[1:] = np.where(diffs > 1e-6, diffs, med_dt)

    seed_biases: Dict[int, np.ndarray] = {}
    verify_info = {}
    for seed in E_SEEDS:
        rng = np.random.default_rng(seed)
        _az = float(rng.uniform(0.0, 2.0 * math.pi))
        _b_a_ou = generate_ou(rng, dt, ACC_OU_SIGMA, ACC_OU_TAU, 2)
        b_g_const = rng.normal(0.0, GYR_CONST_SIGMA, size=3)
        b_g_ou = generate_ou(rng, dt, GYR_OU_SIGMA, GYR_OU_TAU, 3)
        gyr_white = (ARW_RAD_SQRTS / np.sqrt(dt))[:, None] * rng.normal(0.0, 1.0, size=(n, 3))
        b_inj = b_g_const[None, :] + b_g_ou  # exact noiseless bias (rad/s)
        seed_biases[seed] = b_inj

        # Cross-verify exact bit-level match on seed 11 (outputs/tr/data) and seed 66 (outputs/ie2/data)
        if seed in (11, 66):
            data_root = REPO / ("outputs/tr/data" if seed <= 55 else "outputs/ie2/data")
            inj_path = data_root / f"seed_{seed}/Beltway1/m300/imu.txt"
            inj_gyr = np.loadtxt(inj_path, usecols=(8, 9, 10), dtype=np.float64)
            diff_max = float(np.max(np.abs(inj_gyr - (base_gyr + b_inj + gyr_white))))
            verify_info[f"seed_{seed}"] = {
                "file": str(inj_path.relative_to(REPO)),
                "max_abs_diff_rads": diff_max,
                "b_g_const_xy_dph": [round(float(b_g_const[0] * RAD2DPH), 4), round(float(b_g_const[1] * RAD2DPH), 4)],
                "b_g_inj_t0_xy_dph": [round(float(b_inj[0, 0] * RAD2DPH), 4), round(float(b_inj[0, 1] * RAD2DPH), 4)],
            }
    return ts_s, seed_biases, verify_info


def load_ie_diag(path: pathlib.Path) -> Dict[str, np.ndarray]:
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def eval_single_run(
    diag_path: pathlib.Path,
    truth: dict,
    e_ts: Optional[np.ndarray] = None,
    e_bias_rads: Optional[np.ndarray] = None,
) -> dict:
    d = load_ie_diag(diag_path)
    arr = truth["_arrays"]
    gt_t = arr["gt_t"]
    w_E_gt = arr["w_E_m_gt_rads"]
    rig_leak_gt = arr["rig_leak_gt_rads"]
    b_full = arr["b_sensor_full_rads"]
    b_loc = arr["b_sensor_0_30_rads"]

    t_end = d["t_end"]
    elapsed = d["elapsed_s"]
    bg_x = d["b_gx"]
    bg_y = d["b_gy"]
    p15 = np.maximum(d["P_15"], 1e-30)
    p16 = np.maximum(d["P_16"], 1e-30)
    sig_x = np.sqrt(p15) * RAD2DPH
    sig_y = np.sqrt(p16) * RAD2DPH
    sig_max = np.maximum(sig_x, sig_y)
    sig_2d = np.sqrt(p15 + p16) * RAD2DPH
    v_norm = np.sqrt(d["v_x"] ** 2 + d["v_y"] ** 2 + d["v_z"] ** 2)
    ds_cum = np.cumsum(d["ds"])

    # Interpolate Earth rotation & E-injection at each scan timestamp t_end
    wE_x = np.interp(t_end, gt_t, w_E_gt[:, 0])
    wE_y = np.interp(t_end, gt_t, w_E_gt[:, 1])
    rl_x = np.interp(t_end, gt_t, rig_leak_gt[:, 0])
    rl_y = np.interp(t_end, gt_t, rig_leak_gt[:, 1])

    inj_x = np.zeros_like(t_end)
    inj_y = np.zeros_like(t_end)
    if e_ts is not None and e_bias_rads is not None:
        inj_x = np.interp(t_end, e_ts, e_bias_rads[:, 0])
        inj_y = np.interp(t_end, e_ts, e_bias_rads[:, 1])

    # True effective bias (primary: full-seq sensor + Earth rot + E inj) in dph
    true_eff_x = (b_full[0] + wE_x + inj_x) * RAD2DPH
    true_eff_y = (b_full[1] + wE_y + inj_y) * RAD2DPH
    # Sensitivity 1: local [0, 30]s sensor + Earth rot + E inj
    true_loc_x = (b_loc[0] + wE_x + inj_x) * RAD2DPH
    true_loc_y = (b_loc[1] + wE_y + inj_y) * RAD2DPH
    # Sensitivity 2: inertial constant (no Earth rot) + E inj
    true_inert_x = (b_full[0] + inj_x) * RAD2DPH
    true_inert_y = (b_full[1] + inj_y) * RAD2DPH

    est_x = bg_x * RAD2DPH
    est_y = bg_y * RAD2DPH

    def metrics_at_idx(idx: int) -> dict:
        ex, ey = float(est_x[idx] - true_eff_x[idx]), float(est_y[idx] - true_eff_y[idx])
        en = math.hypot(ex, ey)
        sx, sy = float(sig_x[idx]), float(sig_y[idx])
        sm, s2 = float(sig_max[idx]), float(sig_2d[idx])
        rn = math.sqrt(0.5 * ((ex / sx) ** 2 + (ey / sy) ** 2))

        ex_l, ey_l = float(est_x[idx] - true_loc_x[idx]), float(est_y[idx] - true_loc_y[idx])
        en_l = math.hypot(ex_l, ey_l)
        ex_i, ey_i = float(est_x[idx] - true_inert_x[idx]), float(est_y[idx] - true_inert_y[idx])
        en_i = math.hypot(ex_i, ey_i)

        return {
            "elapsed_s": round(float(elapsed[idx]), 3),
            "v_mps": round(float(v_norm[idx]), 3),
            "ds_cum_m": round(float(ds_cum[idx]), 3),
            "ready": int(d["ready"][idx]),
            "ba_frozen": int(d["ba_frozen"][idx]),
            "est_xy_dph": [round(float(est_x[idx]), 2), round(float(est_y[idx]), 2)],
            "true_eff_xy_dph": [round(float(true_eff_x[idx]), 2), round(float(true_eff_y[idx]), 2)],
            "err_xy_dph": [round(ex, 2), round(ey, 2)],
            "err_norm_dph": round(en, 2),
            "err_norm_local030_dph": round(en_l, 2),
            "err_norm_inertial_dph": round(en_i, 2),
            "sig_xy_dph": [round(sx, 2), round(sy, 2)],
            "sig_max_dph": round(sm, 2),
            "sig_2d_dph": round(s2, 2),
            "ratio_max": round(en / sm, 3),
            "ratio_2d": round(en / s2, 3),
            "root_nees_2d": round(rn, 3),
            "ratio_max_local030": round(en_l / sm, 3),
            "ratio_max_inertial": round(en_i / sm, 3),
            "rig_leak_xy_dph": [round(float(rl_x[idx] * RAD2DPH), 2), round(float(rl_y[idx] * RAD2DPH), 2)],
        }

    by_time = {}
    for tq in EVAL_TIMES:
        idx = int(np.argmin(np.abs(elapsed - tq)))
        by_time[f"{int(tq)}s"] = metrics_at_idx(idx)

    # First crossing of sig_max <= 6.0 dph (ignore nothing; check full sequence)
    cross_idx = np.where(sig_max <= 6.0)[0]
    if len(cross_idx) > 0:
        c0 = int(cross_idx[0])
        cross_6 = {"crossed": True, **metrics_at_idx(c0)}
    else:
        min_idx_30 = int(np.argmin(sig_max[elapsed <= 30.5])) if np.any(elapsed <= 30.5) else 0
        min_idx_all = int(np.argmin(sig_max))
        cross_6 = {
            "crossed": False,
            "min_sig_max_30s_dph": round(float(sig_max[min_idx_30]), 2),
            "t_min_sig_30s_s": round(float(elapsed[min_idx_30]), 2),
            "min_sig_max_all_dph": round(float(sig_max[min_idx_all]), 2),
            "t_min_sig_all_s": round(float(elapsed[min_idx_all]), 2),
            "at_min_30s": metrics_at_idx(min_idx_30),
        }

    return {
        "source": str(diag_path.relative_to(REPO)),
        "by_time": by_time,
        "cross_6dph": cross_6,
    }


def summarize_group(runs: Dict[str, dict]) -> dict:
    summary_by_time = {}
    for tq in EVAL_TIMES:
        tk = f"{int(tq)}s"
        vals = [r["by_time"][tk] for r in runs.values()]
        err_n = np.array([v["err_norm_dph"] for v in vals])
        err_l = np.array([v["err_norm_local030_dph"] for v in vals])
        err_i = np.array([v["err_norm_inertial_dph"] for v in vals])
        sm = np.array([v["sig_max_dph"] for v in vals])
        s2 = np.array([v["sig_2d_dph"] for v in vals])
        rm = np.array([v["ratio_max"] for v in vals])
        r2 = np.array([v["ratio_2d"] for v in vals])
        rn = np.array([v["root_nees_2d"] for v in vals])
        rl = np.array([v["ratio_max_local030"] for v in vals])
        ri = np.array([v["ratio_max_inertial"] for v in vals])
        summary_by_time[tk] = {
            "n": len(vals),
            "err_norm_mean_dph": round(float(err_n.mean()), 2),
            "err_norm_med_dph": round(float(np.median(err_n)), 2),
            "err_norm_rms_dph": round(float(math.sqrt(np.mean(err_n ** 2))), 2),
            "err_norm_local030_mean_dph": round(float(err_l.mean()), 2),
            "err_norm_inertial_mean_dph": round(float(err_i.mean()), 2),
            "sig_max_mean_dph": round(float(sm.mean()), 2),
            "sig_2d_mean_dph": round(float(s2.mean()), 2),
            "ratio_max_mean": round(float(rm.mean()), 2),
            "ratio_max_med": round(float(np.median(rm)), 2),
            "ratio_max_min": round(float(rm.min()), 2),
            "ratio_max_max": round(float(rm.max()), 2),
            "ratio_2d_mean": round(float(r2.mean()), 2),
            "root_nees_2d_mean": round(float(rn.mean()), 2),
            "root_nees_2d_rms": round(float(math.sqrt(np.mean(rn ** 2))), 2),
            "ratio_max_local030_mean": round(float(rl.mean()), 2),
            "ratio_max_inertial_mean": round(float(ri.mean()), 2),
        }

    crossed = [r["cross_6dph"] for r in runs.values() if r["cross_6dph"]["crossed"]]
    n_tot = len(runs)
    if crossed:
        ts = np.array([c["elapsed_s"] for c in crossed])
        ds = np.array([c["ds_cum_m"] for c in crossed])
        en = np.array([c["err_norm_dph"] for c in crossed])
        el = np.array([c["err_norm_local030_dph"] for c in crossed])
        ei = np.array([c["err_norm_inertial_dph"] for c in crossed])
        sm = np.array([c["sig_max_dph"] for c in crossed])
        rm = np.array([c["ratio_max"] for c in crossed])
        rn = np.array([c["root_nees_2d"] for c in crossed])
        cross_summary = {
            "n_crossed": len(crossed),
            "n_total": n_tot,
            "t_cross_mean_s": round(float(ts.mean()), 2),
            "t_cross_min_s": round(float(ts.min()), 2),
            "t_cross_max_s": round(float(ts.max()), 2),
            "ds_mean_m": round(float(ds.mean()), 2),
            "sig_max_mean_dph": round(float(sm.mean()), 2),
            "err_norm_mean_dph": round(float(en.mean()), 2),
            "err_norm_med_dph": round(float(np.median(en)), 2),
            "err_norm_max_dph": round(float(en.max()), 2),
            "err_norm_local030_mean_dph": round(float(el.mean()), 2),
            "err_norm_inertial_mean_dph": round(float(ei.mean()), 2),
            "ratio_max_mean": round(float(rm.mean()), 2),
            "ratio_max_med": round(float(np.median(rm)), 2),
            "ratio_max_max": round(float(rm.max()), 2),
            "root_nees_2d_rms": round(float(math.sqrt(np.mean(rn ** 2))), 2),
        }
    else:
        mins30 = [r["cross_6dph"]["min_sig_max_30s_dph"] for r in runs.values()]
        minsall = [r["cross_6dph"]["min_sig_max_all_dph"] for r in runs.values()]
        cross_summary = {
            "n_crossed": 0,
            "n_total": n_tot,
            "min_sig_max_30s_mean_dph": round(float(np.mean(mins30)), 2),
            "min_sig_max_all_mean_dph": round(float(np.mean(minsall)), 2),
        }
    return {"by_time": summary_by_time, "cross_6dph": cross_summary}


def main():
    cal_cfg = json.loads((REPO / "configs/eval/odyssey_gt_cal.json").read_text())
    truths = {
        "Beltway1": calibrate_true_bg("Beltway1", cal_cfg),
        "ParkingGarage1": calibrate_true_bg("ParkingGarage1", cal_cfg),
    }
    e_ts, e_biases, e_verify = reconstruct_scenario_e_biases()

    groups_spec = [
        ("IE2_M", REPO / "outputs/ie2/IE2_M", "Beltway1", REPS, False),
        ("IE2_PG", REPO / "outputs/ie2/IE2_PG", "ParkingGarage1", REPS, False),
        ("IE2_E", REPO / "outputs/ie2/IE2_E", "Beltway1", [f"seed_{s}" for s in E_SEEDS], True),
        ("IE2_noTheta_M", REPO / "outputs/ie2/IE2_noTheta_M", "Beltway1", REPS, False),
        ("IE2_noTheta_E", REPO / "outputs/ie2/IE2_noTheta_E", "Beltway1", [f"seed_{s}" for s in E_SEEDS], True),
        ("IE3S_M", REPO / "outputs/ie3s/IE3S_M", "Beltway1", REPS, False),
        ("IE3S_PG", REPO / "outputs/ie3s/IE3S_PG", "ParkingGarage1", REPS, False),
        ("IE3S_E", REPO / "outputs/ie3s/IE3S_E", "Beltway1", [f"seed_{s}" for s in E_SEEDS], True),
        ("IE3S_noTheta_M", REPO / "outputs/ie3s/IE3S_noTheta_M", "Beltway1", REPS, False),
        ("IE3S_noTheta_E", REPO / "outputs/ie3s/IE3S_noTheta_E", "Beltway1", [f"seed_{s}" for s in E_SEEDS], True),
    ]

    results_groups = {}
    for gname, gdir, seq, items, is_e in groups_spec:
        runs = {}
        for item in items:
            diag = gdir / item / "ie_diag.csv"
            if not diag.exists():
                continue
            if is_e:
                seed = int(item.split("_")[1])
                runs[item] = eval_single_run(diag, truths[seq], e_ts, e_biases[seed])
            else:
                runs[item] = eval_single_run(diag, truths[seq])
        results_groups[gname] = {
            "seq": seq,
            "is_e": is_e,
            "summary": summarize_group(runs),
            "runs": runs,
        }

    # Claude prediction sigma_beta / T table
    sigma_beta_pred = {}
    for T in EVAL_TIMES:
        sigma_beta_pred[f"{int(T)}s"] = {
            "outdoor_1d_dph": round(0.022 * 3600.0 / T, 2),
            "outdoor_2d_dph": round(math.sqrt(2.0) * 0.022 * 3600.0 / T, 2),
            "indoor_1d_dph": round(0.054 * 3600.0 / T, 2),
            "indoor_2d_dph": round(math.sqrt(2.0) * 0.054 * 3600.0 / T, 2),
        }

    # Strip numpy arrays before JSON dump
    truths_json = {k: {kk: vv for kk, vv in v.items() if kk != "_arrays"} for k, v in truths.items()}
    out = {
        "host": "9950x",
        "eval_times_s": EVAL_TIMES,
        "truth_calibration": truths_json,
        "scenario_e_verification": e_verify,
        "claude_sigma_beta_over_T": sigma_beta_pred,
        "groups": results_groups,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "t0b_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")

    # Print concise readable summary to stdout
    print("=== Scenario E Injection Bit-Verification ===")
    for k, v in e_verify.items():
        print(f"  {k}: max_abs_diff={v['max_abs_diff_rads']:.3e} rad/s, b_const_xy={v['b_g_const_xy_dph']} dph")

    print("\n=== True b_g,xy Calibration Summary (dph) ===")
    for seq, tr in truths_json.items():
        print(f"  {seq}: b_sensor_full={tr['b_sensor_full_xyz_dph'][:2]} +/- {tr['se_20s_block_xyz_dph'][:2]} (20s-blk SE), "
              f"[0,30]s={tr['piecewise']['0_30s']['b_sensor_xy_dph']}, 230s_closure_RMS={tr['closure_230s_vs_R_rlg']['tilt_rms_deg']} deg")

    print("\n=== Startup Ratio Summary (err_norm / sig_max, and root_NEES_2D) ===")
    hdr = f"{'Group':15s} | " + " | ".join([f"{int(t):2d}s (err/sig=rat)" for t in EVAL_TIMES])
    print(hdr)
    for gname, gdata in results_groups.items():
        bt = gdata["summary"]["by_time"]
        cells = []
        for t in EVAL_TIMES:
            v = bt[f"{int(t)}s"]
            cells.append(f"{v['err_norm_mean_dph']:5.1f}/{v['sig_max_mean_dph']:5.1f}={v['ratio_max_mean']:4.2f}")
        print(f"{gname:15s} | " + " | ".join(cells))

    print("\n=== Root-NEES-2D (ideal=1.0) & Sensitivity (local030 / inertial ratio_max) at 5s, 10s, 20s ===")
    for gname, gdata in results_groups.items():
        bt = gdata["summary"]["by_time"]
        parts = []
        for tk in ["5s", "10s", "20s"]:
            v = bt[tk]
            parts.append(f"{tk}: rNEES={v['root_nees_2d_rms']:.2f} (loc={v['ratio_max_local030_mean']:.2f}, ine={v['ratio_max_inertial_mean']:.2f})")
        print(f"  {gname:15s}: " + " ; ".join(parts))

    print("\n=== First Crossing of sig_max <= 6.0 dph ===")
    for gname, gdata in results_groups.items():
        c = gdata["summary"]["cross_6dph"]
        if c["n_crossed"] > 0:
            print(f"  {gname:15s}: {c['n_crossed']}/{c['n_total']} crossed at t={c['t_cross_mean_s']:.2f}s [{c['t_cross_min_s']:.2f},{c['t_cross_max_s']:.2f}]s, "
                  f"ds={c['ds_mean_m']:.2f}m, err={c['err_norm_mean_dph']:.2f} dph (med={c['err_norm_med_dph']:.2f}, max={c['err_norm_max_dph']:.2f}, "
                  f"loc={c['err_norm_local030_mean_dph']:.2f}, ine={c['err_norm_inertial_mean_dph']:.2f}), "
                  f"sig={c['sig_max_mean_dph']:.2f} dph, ratio={c['ratio_max_mean']:.2f}x (rNEES={c['root_nees_2d_rms']:.2f}x)")
        else:
            print(f"  {gname:15s}: 0/{c['n_total']} crossed! min_sig_30s={c['min_sig_max_30s_mean_dph']:.2f} dph, min_sig_all={c['min_sig_max_all_mean_dph']:.2f} dph")

    print("\n=== Claude sigma_beta / T prediction (dph) ===")
    for T in EVAL_TIMES:
        p = sigma_beta_pred[f"{int(T)}s"]
        print(f"  T={int(T):2d}s: outdoor 1D={p['outdoor_1d_dph']:5.1f} (2D={p['outdoor_2d_dph']:5.1f}), indoor 1D={p['indoor_1d_dph']:5.1f} (2D={p['indoor_2d_dph']:5.1f})")
    print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
