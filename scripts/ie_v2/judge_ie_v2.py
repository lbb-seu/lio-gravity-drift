#!/usr/bin/env python3
"""IE-v2 verdict judge (experiments/ieskf-redesign/prelock/PRELOCK_IEV2.md).

Host: 9950x (container lio-lab, /project).
Strictly preserves IE3S evaluation conventions (scripts/ie3s/judge_ie3s.py):
- yaw-4DOF alignment (eval_odyssey.py)
- 100 m RPE (metrics_step1.py)
- t >= 5 s slice (PG1 G4)
- tilt_drift_max (eval.json)
- pure RLG strapdown attitude reference R_rlg (scripts/ie3s/rlg_ref.py)

Hard verdict gates (PRELOCK_IEV2.md, single verdict using trajectory.tum):
- P0: Offline unit tests all_pass=True; same-batch C0_ie_M vs C0_main_M Z diff <= 3%, XY diff <= 8%.
- G1 (Beltway1-M, 3-rep mean): Z <= 1.30 m, tilt_drift_max <= 1.0 deg, 100m RPE <= 1.05x C0_ie, XY <= 1.10x C0_ie.
- G2 (Beltway1-E, 15-seed mean): moving tilt P90 <= 0.60 deg, Z <= 1.50 m.
- G4 (PG1, warm start, t >= 5 s slice, 3-rep mean):
    Conservative baseline = min(C0_ie_PG, C0_ie_warm_PG) per metric (Z, RPE, seg0 RPE).
    max||drot||(t>=10s) <= 1.0 deg, Z <= 1.05x base, 100m RPE <= 1.15x base, seg0 0-100m RPE <= 2.0x base.
- G5 (PG1 revisit double-layer gate, scripts/ie_v2/g5_revisit.py):
    Split thickness <= 0.10 m AND revisit 100m RPE <= 1.15x C0 baseline;
    FAIL ONLY when BOTH exceed thresholds simultaneously.

Report-only outputs (not verdict gates, per PRELOCK_IEV2.md):
- Moving tilt P90 and max|e_W| (PG1 uses pure RLG R_rlg reference)
- Beltway1-E per-seed peaks (Z, XY, RPE, moving P90, max|e_W|, tilt_drift_max)
- ||delta b_g,eff|| (truth read from outputs/ie_v2/t0b/t0b_results.json, preserving T0b convention)
- 100 m |bend_z| with PG1 segment 2 (0-indexed segs[2], t>=5s) singled out
- NEES (both NEES_eval matching IE3S and NEES_raw; PG1 with R_rlg)
- w_E_hat trajectory (timeline & convergence vs Omega_E cos(lat))
- Cold-start stress test (IEV2_cold_M, IEV2_cold_PG)
- noTheta pre-commitment audit (whether IEV2_noTheta passes all G1+G2+G4 gates)
- VF reference metrics read from outputs/ie3s/verdict.json (not rerun)
"""
import argparse
import csv
import hashlib
import json
import math
import os
import pathlib
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie3s")
sys.path.insert(0, "/project/scripts/ie_v2")

from eval_odyssey import (
    align_vec_to_z,
    align_yaw_xyz,
    associate,
    load_gt_cal,
    load_gt_leveled,
    load_states_csv_safe,
    quat_xyzw_to_R,
)
from metrics_step1 import dist_cum, load_eg, rpe_100m
from rlg_ref import build_pure_rlg_ref, compute_rlg_nees, compute_rlg_rpe_t5, exp_so3, tilt_err_from_up
from g5_revisit import evaluate_g5_group, judge_g5_gate, load_gt_bundle

REPO = pathlib.Path("/project")
DEFAULT_IN_ROOT = REPO / "outputs/ie_v2"
DEFAULT_PRELOCK_MD = REPO / "experiments/ieskf-redesign/prelock/PRELOCK_IEV2.md"
DEFAULT_PRELOCK_SHA = REPO / "experiments/ieskf-redesign/prelock/PRELOCK_IEV2.sha256"
DEFAULT_T0B_JSON = REPO / "outputs/ie_v2/t0b/t0b_results.json"
DEFAULT_VF_VERDICT = REPO / "outputs/ie3s/verdict.json"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")

SEEDS_15 = [11, 22, 33, 44, 55, 66, 77, 88, 99, 110, 121, 132, 143, 154, 165]
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
RAD2DPH = RAD2DEG * 3600.0
DPH2RADS = DEG2RAD / 3600.0
OMEGA_E = 7.2921159e-5

# Scenario E injection parameters (identical to scripts/ie_v2/t0b_bg_optimism.py)
G_ACC = 9.81
ARW_RAD_SQRTS = (0.2 * DEG2RAD) / 60.0
ACC_OU_SIGMA = 3.0e-3 * G_ACC
ACC_OU_TAU = 600.0
GYR_CONST_SIGMA = 5.0 * DPH2RADS
GYR_OU_SIGMA = 3.0 * DPH2RADS
GYR_OU_TAU = 300.0


def sha256_file(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _generate_ou(rng: np.random.Generator, dt: np.ndarray, sigma: float, tau: float, dim: int) -> np.ndarray:
    n = len(dt)
    b = np.zeros((n, dim), dtype=np.float64)
    b[0] = rng.normal(0.0, sigma, size=dim)
    phi = np.exp(-dt / tau)
    scale = sigma * np.sqrt(np.maximum(0.0, 1.0 - phi * phi))
    xi = rng.normal(0.0, 1.0, size=(n, dim))
    for k in range(1, n):
        b[k] = phi[k] * b[k - 1] + scale[k] * xi[k]
    return b


def reconstruct_scenario_e_biases() -> Tuple[np.ndarray, Dict[int, np.ndarray]]:
    """Reconstruct exact noiseless injected gyro bias (const + OU) for all 15 E seeds (T0b convention)."""
    src_imu = DATASET_ROOT / "Beltway1/m300/imu.txt"
    ts_ns_list = []
    with open(src_imu, "r") as f:
        for line in f:
            s = line.strip()
            if s:
                ts_ns_list.append(int(s.split()[0]))
    ts_ns = np.array(ts_ns_list, dtype=np.int64)
    ts_s = ts_ns * 1e-9
    n = len(ts_ns)
    dt = np.empty(n, dtype=np.float64)
    diffs = np.diff(ts_ns) * 1e-9
    med_dt = float(np.median(diffs[diffs > 0]))
    dt[0] = med_dt
    dt[1:] = np.where(diffs > 1e-6, diffs, med_dt)

    seed_biases: Dict[int, np.ndarray] = {}
    for seed in SEEDS_15:
        rng = np.random.default_rng(seed)
        _az = float(rng.uniform(0.0, 2.0 * math.pi))
        _b_a_ou = _generate_ou(rng, dt, ACC_OU_SIGMA, ACC_OU_TAU, 2)
        b_g_const = rng.normal(0.0, GYR_CONST_SIGMA, size=3)
        b_g_ou = _generate_ou(rng, dt, GYR_OU_SIGMA, GYR_OU_TAU, 3)
        _gyr_white = (ARW_RAD_SQRTS / np.sqrt(dt))[:, None] * rng.normal(0.0, 1.0, size=(n, 3))
        seed_biases[seed] = b_g_const[None, :] + b_g_ou
    return ts_s, seed_biases


def compute_earth_rot_gtW(sd: pathlib.Path, gt_t: np.ndarray, p_lvl: np.ndarray) -> Tuple[np.ndarray, float]:
    """Reconstruct Earth rotation vector in leveled GT world frame (identical to rlg_ref.py & t0b)."""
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
    w_E_enu = np.array([0.0, OMEGA_E * math.cos(lat0 * DEG2RAD), OMEGA_E * math.sin(lat0 * DEG2RAD)], dtype=np.float64)
    R3 = np.eye(3)
    R3[:2, :2] = R_gt_to_enu
    return R3.T @ w_E_enu, lat0


def load_gt_cache(seq: str, t0b_data: dict, rlg: Optional[dict] = None) -> dict:
    sd = DATASET_ROOT / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    lt = np.loadtxt(sd / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    dR_cal, cal_sha = load_gt_cal("odyssey", seq=seq)
    dt = np.diff(gt_t)
    dp = np.linalg.norm(np.diff(p_lvl, axis=0), axis=1)
    spd = np.zeros(len(gt_t), dtype=np.float64)
    valid_dt = dt > 1e-6
    spd[1:][valid_dt] = dp[valid_dt] / dt[valid_dt]
    spd[0] = spd[1] if len(spd) > 1 else 0.0

    if rlg is None:
        rlg = build_pure_rlg_ref(seq)

    w_E_gtW, lat0 = compute_earth_rot_gtW(sd, gt_t, p_lvl)
    t0b_seq = t0b_data.get("truth_calibration", {}).get(seq, {})
    b_sens_dph = np.array(t0b_seq["b_sensor_full_xyz_dph"], dtype=np.float64) if "b_sensor_full_xyz_dph" in t0b_seq else None
    dR_opt_deg = np.array(t0b_seq.get("dR_opt_vs_Rcal_deg", [0.0, 0.0, 0.0]), dtype=np.float64)
    R_opt = dR_cal @ exp_so3(dR_opt_deg * DEG2RAD)
    w_E_m_gt = np.einsum("ij,njk,k->ni", R_opt, np.swapaxes(rlg["R_rlg"], 1, 2), w_E_gtW)

    return {
        "seq": seq,
        "gt_t": gt_t,
        "t0": float(gt_t[0]),
        "lidar_t0": float(lt[0]),
        "p_lvl": p_lvl,
        "R_lvl": R_lvl,
        "R_rlg": rlg["R_rlg"],
        "dR_cal": dR_cal,
        "R_opt": R_opt,
        "speed_gt": spd,
        "cal_sha": cal_sha,
        "w_E_gtW": w_E_gtW,
        "w_E_m_gt": w_E_m_gt,
        "lat0_deg": lat0,
        "b_sensor_full_xyz_dph": b_sens_dph,
        "rlg": rlg,
    }


def extract_grav_traj(run_dir: pathlib.Path) -> Tuple[Optional[np.ndarray], Optional[np.ndarray]]:
    st_path = run_dir / "states.csv"
    if not st_path.exists():
        return None, None
    st = load_states_csv_safe(st_path)
    if st is None or len(st) == 0:
        return None, None
    g_cols = []
    for c in range(0, st.shape[1] - 2):
        blk = st[: min(20, len(st)), c : c + 3]
        norms = np.linalg.norm(blk, axis=1)
        if np.all((norms > 9.0) & (norms < 10.6)) and np.all(np.abs(blk[:, 2]) > 8.5):
            g_cols.append(c)
    if not g_cols:
        return None, None
    gc = g_cols[-1]
    return st[:, 1], st[:, gc : gc + 3]


def compute_odom_tilt_metrics(run_dir: pathlib.Path, gt: dict, seq: str) -> dict:
    """Moving tilt P90 & max|e_W| from trajectory.tum against GT R_lvl (and pure R_rlg for PG1)."""
    odom = np.loadtxt(run_dir / "trajectory.tum")
    if odom.ndim == 1:
        odom = odom[None, :]
    t_e = odom[:, 0]
    R_e = quat_xyzw_to_R(odom[:, 4:8])
    t_st, g_st = extract_grav_traj(run_dir)
    if t_st is None:
        return {
            "moving_tilt_p90_deg": None,
            "moving_tilt_max_deg": None,
            "post60_tilt_max_deg": None,
            "moving_tilt_rlg_p90_deg": None,
            "moving_tilt_rlg_max_deg": None,
        }

    ie, ig = associate(t_e, gt["gt_t"], 0.05)
    dR_cal = gt["dR_cal"]
    R_lvl = gt["R_lvl"]
    R_rlg = gt["R_rlg"]
    tilt_gt = np.zeros(len(ie), dtype=np.float64)
    tilt_rlg = np.zeros(len(ie), dtype=np.float64)
    t_rel = np.zeros(len(ie), dtype=np.float64)
    spd = np.zeros(len(ie), dtype=np.float64)

    g0 = g_st[0]
    up0 = (-g0 if g0[2] < 0 else g0)
    up0 = up0 / np.linalg.norm(up0)
    R_level_est = align_vec_to_z(up0)

    for k, (i_e, i_g) in enumerate(zip(ie, ig)):
        R_e_lvl = R_level_est @ (R_e[i_e] @ dR_cal)
        gb_est = R_e_lvl[2, :]
        c_gt = float(np.clip(np.dot(gb_est, R_lvl[i_g, 2, :]), -1.0, 1.0))
        c_rlg = float(np.clip(np.dot(gb_est, R_rlg[i_g, 2, :]), -1.0, 1.0))
        tilt_gt[k] = math.degrees(math.acos(c_gt))
        tilt_rlg[k] = math.degrees(math.acos(c_rlg))
        t_rel[k] = float(gt["gt_t"][i_g] - gt["t0"])
        spd[k] = float(gt["speed_gt"][i_g])

    mask = (spd >= 0.5) & (t_rel >= 10.0)
    if seq == "Beltway1":
        mask &= ~((t_rel >= 42.9) & (t_rel <= 44.9))
    mask60 = (t_rel >= 60.0) & (spd >= 0.5)
    if seq == "Beltway1":
        mask60 &= ~((t_rel >= 42.9) & (t_rel <= 44.9))

    return {
        "moving_tilt_p90_deg": round(float(np.percentile(tilt_gt[mask], 90)), 4) if np.any(mask) else None,
        "moving_tilt_max_deg": round(float(np.max(tilt_gt[mask])), 4) if np.any(mask) else None,
        "post60_tilt_max_deg": round(float(np.max(tilt_gt[mask60])), 4) if np.any(mask60) else None,
        "moving_tilt_rlg_p90_deg": round(float(np.percentile(tilt_rlg[mask], 90)), 4) if np.any(mask) else None,
        "moving_tilt_rlg_max_deg": round(float(np.max(tilt_rlg[mask])), 4) if np.any(mask) else None,
        "n_moving_samples": int(np.sum(mask)),
    }


def _compute_100m_bend_z_from_eg(
    E_s: np.ndarray,
    G_s: np.ndarray,
    R_g_lvl_s: np.ndarray,
    t_rel_s: np.ndarray,
    delta: float = 100.0,
) -> dict:
    """Compute non-overlapping 100 m segment vertical height bending |bend_z| from trajectory SE(3) poses.

    For each 100 m segment (i -> j):
      dE = inv(E_s[i]) @ E_s[j], dG = inv(G_s[i]) @ G_s[j].
      Relative displacement error in segment-start gravity-leveled world frame:
        err_lvl = R_g_lvl[i] @ (dE[:3, 3] - dG[:3, 3])
      bend_z = err_lvl[2] (zero for constant rigid tilt offset; measures pure vertical bending over 100 m).
    """
    d = dist_cum(G_s)
    i = 0
    segs = []
    while True:
        j = int(np.searchsorted(d, d[i] + delta))
        if j >= len(d):
            break
        dE = np.linalg.inv(E_s[i]) @ E_s[j]
        dG = np.linalg.inv(G_s[i]) @ G_s[j]
        err_lvl = R_g_lvl_s[i] @ (dE[:3, 3] - dG[:3, 3])
        rpe_e = float(np.linalg.norm((np.linalg.inv(dG) @ dE)[:3, 3]))
        segs.append({
            "seg": len(segs),
            "t_start_s": round(float(t_rel_s[i]), 2),
            "t_end_s": round(float(t_rel_s[j]), 2),
            "dist_m": round(float(d[j] - d[i]), 2),
            "bend_z_m": round(float(err_lvl[2]), 4),
            "abs_bend_z_m": round(abs(float(err_lvl[2])), 4),
            "rpe_m": round(rpe_e, 4),
        })
        i = j

    abs_vals = [s["abs_bend_z_m"] for s in segs]
    return {
        "n_segs": len(segs),
        "max_abs_bend_z_m": round(float(np.max(abs_vals)), 4) if abs_vals else None,
        "rms_bend_z_m": round(float(math.sqrt(np.mean(np.square(abs_vals)))), 4) if abs_vals else None,
        "seg2_bend_z_m": segs[2]["bend_z_m"] if len(segs) > 2 else None,
        "seg2_abs_bend_z_m": segs[2]["abs_bend_z_m"] if len(segs) > 2 else None,
        "segs": segs,
    }


def compute_rpe_t5_and_bend_metrics(
    run_dir: pathlib.Path,
    gt: dict,
    seq: str,
    t_init_s: float = 5.0,
) -> dict:
    """Compute full-span 100m RPE + seg0, t>=5s slice Z/XY/RPE/seg0 (exact IE3S), and 100m |bend_z|."""
    tum = run_dir / "trajectory.tum"
    E, G, t_assoc, _ = load_eg(seq, tum, data_dir=DATASET_ROOT, gt_cal="odyssey")
    val_full, segs_full = rpe_100m(E, G, delta=100.0)
    seg0_full = float(segs_full[0][4]) if segs_full else float("nan")

    t_cut = gt["lidar_t0"] + t_init_s
    m_eg = t_assoc >= t_cut
    if np.sum(m_eg) >= 20:
        E_s = np.linalg.inv(E[m_eg][0]) @ E[m_eg]
        G_s = np.linalg.inv(G[m_eg][0]) @ G[m_eg]
        val_t5, segs_t5 = rpe_100m(E_s, G_s, delta=100.0)
        seg0_t5 = float(segs_t5[0][4]) if segs_t5 else float("nan")
    else:
        val_t5, segs_t5, seg0_t5 = float("nan"), [], float("nan")

    odom = np.loadtxt(tum)
    if odom.ndim == 1:
        odom = odom[None, :]
    t_e = odom[:, 0]
    p_e = odom[:, 1:4]
    ie, ig = associate(t_e, gt["gt_t"], 0.05)
    t_a = t_e[ie]
    m_a = t_a >= t_cut
    t_st, g_st = extract_grav_traj(run_dir)
    if t_st is not None and len(g_st) > 0:
        idx_cut = int(np.clip(np.searchsorted(t_st, t_cut), 0, len(g_st) - 1))
        g_cut = g_st[idx_cut]
        up_cut = (-g_cut if g_cut[2] < 0 else g_cut)
        up_cut = up_cut / np.linalg.norm(up_cut)
        R_level_est = align_vec_to_z(up_cut)
    else:
        R_level_est = np.eye(3)

    if np.sum(m_a) >= 20:
        p_e_lvl = (R_level_est @ p_e[ie[m_a]].T).T
        p_g_lvl = gt["p_lvl"][ig[m_a]]
        R_yaw, t_yaw, _ = align_yaw_xyz(p_e_lvl, p_g_lvl)
        err_4dof = (R_yaw @ p_e_lvl.T).T + t_yaw - p_g_lvl
        z_t5 = float(np.sqrt(np.mean(err_4dof[:, 2] ** 2)))
        xy_t5 = float(np.sqrt(np.mean(err_4dof[:, 0] ** 2 + err_4dof[:, 1] ** 2)))
    else:
        z_t5, xy_t5 = float("nan"), float("nan")

    # 100 m |bend_z| using exact matched timestamps (t >= 5s for PG1, full for Beltway1)
    gt_t = gt["gt_t"]
    idx_b = np.clip(np.searchsorted(gt_t, odom[:, 0]), 1, len(gt_t) - 1)
    idx_b = np.where(np.abs(gt_t[idx_b - 1] - odom[:, 0]) < np.abs(gt_t[idx_b] - odom[:, 0]), idx_b - 1, idx_b)
    ok_b = np.abs(gt_t[idx_b] - odom[:, 0]) < 0.02
    T_b = odom[ok_b]
    ig_b = idx_b[ok_b]
    if seq == "ParkingGarage1":
        mb = gt_t[ig_b] >= t_cut
        T_b, ig_b = T_b[mb], ig_b[mb]

    def _to_se3(R_arr: np.ndarray, p_arr: np.ndarray) -> np.ndarray:
        H = np.repeat(np.eye(4)[None, :, :], len(p_arr), axis=0)
        H[:, :3, :3] = R_arr
        H[:, :3, 3] = p_arr
        return H

    if len(T_b) >= 20:
        R_e_b = np.einsum("nij,jk->nik", quat_xyzw_to_R(T_b[:, 4:8]), gt["dR_cal"])
        E_b = _to_se3(R_e_b, T_b[:, 1:4])
        G_gt_b = _to_se3(gt["R_lvl"][ig_b], gt["p_lvl"][ig_b])
        G_rlg_b = _to_se3(gt["R_rlg"][ig_b], gt["p_lvl"][ig_b])
        t_rel_b = gt_t[ig_b] - gt["t0"]
        bend_gt = _compute_100m_bend_z_from_eg(E_b, G_gt_b, gt["R_lvl"][ig_b], t_rel_b)
        bend_rlg = _compute_100m_bend_z_from_eg(E_b, G_rlg_b, gt["R_rlg"][ig_b], t_rel_b)
    else:
        empty_b = {"n_segs": 0, "max_abs_bend_z_m": None, "rms_bend_z_m": None, "seg2_bend_z_m": None, "seg2_abs_bend_z_m": None, "segs": []}
        bend_gt, bend_rlg = empty_b, empty_b

    return {
        "rpe_100m_full_calc_m": round(val_full, 4),
        "rpe_seg0_full_m": round(seg0_full, 4),
        "rpe_segs_full_m": [round(float(s[4]), 4) for s in segs_full],
        "yaw4dof_z_t5_rmse_m": round(z_t5, 4),
        "yaw4dof_xy_t5_rmse_m": round(xy_t5, 4),
        "rpe_100m_t5_m": round(val_t5, 4),
        "rpe_seg0_t5_m": round(seg0_t5, 4),
        "rpe_segs_t5_m": [round(float(s[4]), 4) for s in segs_t5],
        "bend_z_gt": bend_gt,
        "bend_z_rlg": bend_rlg,
        "bend_z_max_abs_m": bend_rlg["max_abs_bend_z_m"] if seq == "ParkingGarage1" else bend_gt["max_abs_bend_z_m"],
        "pg1_seg2_bend_z_rlg_m": bend_rlg["seg2_bend_z_m"] if seq == "ParkingGarage1" else None,
        "pg1_seg2_bend_z_gt_m": bend_gt["seg2_bend_z_m"] if seq == "ParkingGarage1" else None,
    }


def _find_wE_columns(header: List[str]) -> Optional[Tuple[str, str]]:
    hset = set(header)
    for cx, cy in [("w_Ex", "w_Ey"), ("w_E_x", "w_E_y"), ("we_x", "we_y"), ("wE_x", "wE_y"), ("w_e_x", "w_e_y")]:
        if cx in hset and cy in hset:
            return cx, cy
    return None


def compute_ie_diag_metrics(
    run_dir: pathlib.Path,
    gt: dict,
    seq: str,
    e_ts: Optional[np.ndarray] = None,
    e_bias_rads: Optional[np.ndarray] = None,
) -> dict:
    """Compute NEES (eval & raw), ||delta b_g,eff|| (T0b truth), and w_E_hat trajectory from ie_diag.csv."""
    diag_path = run_dir / "ie_diag.csv"
    if not diag_path.exists():
        return {}
    with open(diag_path, "r") as f:
        reader = csv.DictReader(f)
        header = list(reader.fieldnames or [])
        rows = list(reader)
    if not rows:
        return {}

    t_d = np.array([float(r["t_end"]) for r in rows], dtype=np.float64)
    el = np.array([float(r["elapsed_s"]) for r in rows], dtype=np.float64) if "elapsed_s" in header else (t_d - gt["lidar_t0"])
    ie, ig = associate(t_d, gt["gt_t"], 0.05)

    dR_cal = gt["dR_cal"]
    R_lvl = gt["R_lvl"]
    R_rlg = gt["R_rlg"]
    r_eval_floor = (0.05 * DEG2RAD) ** 2

    nees_eval_gt, nees_raw_gt = [], []
    nees_eval_rlg, nees_raw_rlg = [], []
    eW_gt_mov, eW_rlg_mov = [], []

    for i_e, i_g in zip(ie, ig):
        t_rel = float(gt["gt_t"][i_g] - gt["t0"])
        if seq == "Beltway1" and (42.9 <= t_rel <= 44.9):
            continue
        spd = float(gt["speed_gt"][i_g])

        r = rows[i_e]
        q = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])]], dtype=np.float64)
        R_est = quat_xyzw_to_R(q)[0]
        R_est_cal = R_est @ dR_cal
        ew_gt = tilt_err_from_up(R_est_cal @ R_lvl[i_g, 2, :])
        ew_rlg = tilt_err_from_up(R_est_cal @ R_rlg[i_g, 2, :])

        if spd >= 0.5 and t_rel >= 10.0:
            eW_gt_mov.append(float(np.linalg.norm(ew_gt)) * RAD2DEG)
            eW_rlg_mov.append(float(np.linalg.norm(ew_rlg)) * RAD2DEG)

        if spd < 0.5 or t_rel < 30.0:
            continue

        P3 = np.array([
            [float(r["P_3"]), float(r["P_rot_34"]), float(r["P_rot_35"])],
            [float(r["P_rot_34"]), float(r["P_4"]), float(r["P_rot_45"])],
            [float(r["P_rot_35"]), float(r["P_rot_45"]), float(r["P_5"])],
        ], dtype=np.float64)
        P_th = (R_est @ P3 @ R_est.T)[:2, :2]
        R2 = R_est[:2, :2]
        wx = float(r["omega_x"])
        wy = float(r["omega_y"])
        W_body = np.diag([(0.004 * wx) ** 2, (0.004 * wy) ** 2])
        R_eval = r_eval_floor * np.eye(2) + R2 @ W_body @ R2.T
        S_eval = P_th + R_eval
        S_raw = P_th + 1e-18 * np.eye(2)

        nees_eval_gt.append(0.5 * float(ew_gt @ np.linalg.solve(S_eval, ew_gt)))
        nees_raw_gt.append(0.5 * float(ew_gt @ np.linalg.solve(S_raw, ew_gt)))
        nees_eval_rlg.append(0.5 * float(ew_rlg @ np.linalg.solve(S_eval, ew_rlg)))
        nees_raw_rlg.append(0.5 * float(ew_rlg @ np.linalg.solve(S_raw, ew_rlg)))

    # ||delta b_g,eff|| (T0b truth convention) + w_E trajectory
    wE_cols = _find_wE_columns(header)
    n_rows = len(rows)
    bg_arr = np.array([[float(r["b_gx"]), float(r["b_gy"]), float(r["b_gz"])] for r in rows], dtype=np.float64)
    q_all = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])] for r in rows], dtype=np.float64)
    R_all = quat_xyzw_to_R(q_all)

    wE_est_rads = None
    wE_report = {"has_wE_columns": False}
    if wE_cols is not None:
        cx, cy = wE_cols
        wE_est_rads = np.array([[float(r[cx]), float(r[cy])] for r in rows], dtype=np.float64)
        wE_vert = OMEGA_E * math.sin(gt["lat0_deg"] * DEG2RAD)
        wE_W_est = np.column_stack([wE_est_rads[:, 0], wE_est_rads[:, 1], np.full(n_rows, wE_vert)])
        # Effective gyro bias = b_g + R_W^T @ w_E_W (exact t0d_narrow_replay.py convention)
        b_eff_est_rads = bg_arr + np.einsum("nji,nj->ni", R_all, wE_W_est)

        # True w_E in filter world frame (yaw-aligned to GT)
        wE_true_W_dph = np.full((n_rows, 2), np.nan)
        for i_e, i_g in zip(ie, ig):
            R_WG = (R_all[i_e] @ dR_cal) @ R_rlg[i_g].T
            yaw_WG = math.atan2(float(R_WG[1, 0]), float(R_WG[0, 0]))
            Rz = exp_so3(np.array([0.0, 0.0, yaw_WG]))
            wE_true_W_dph[i_e] = (Rz @ gt["w_E_gtW"])[:2] * RAD2DPH

        wE_dph = wE_est_rads * RAD2DPH
        wE_norm_dph = np.linalg.norm(wE_dph, axis=1)
        wE_horiz_true_norm = OMEGA_E * math.cos(gt["lat0_deg"] * DEG2RAD) * RAD2DPH

        timeline = []
        for ts in [10, 30, 60, 90, 120, 150, 180, 210]:
            if ts > float(el[-1]) + 0.5:
                continue
            k = int(np.argmin(np.abs(el - ts)))
            wt = wE_true_W_dph[k]
            err = float(np.linalg.norm(wE_dph[k] - wt)) if np.all(np.isfinite(wt)) else None
            timeline.append({
                "t_s": round(float(el[k]), 2),
                "wE_est_dph": [round(float(wE_dph[k, 0]), 3), round(float(wE_dph[k, 1]), 3)],
                "wE_norm_dph": round(float(wE_norm_dph[k]), 3),
                "wE_true_dph": [round(float(wt[0]), 3), round(float(wt[1]), 3)] if np.all(np.isfinite(wt)) else None,
                "wE_err_dph": round(err, 3) if err is not None else None,
            })

        wt_end = wE_true_W_dph[-1]
        err_end = float(np.linalg.norm(wE_dph[-1] - wt_end)) if np.all(np.isfinite(wt_end)) else None
        wE_report = {
            "has_wE_columns": True,
            "columns": list(wE_cols),
            "omega_E_horiz_true_dph": round(wE_horiz_true_norm, 3),
            "final_wE_dph": [round(float(wE_dph[-1, 0]), 3), round(float(wE_dph[-1, 1]), 3)],
            "final_wE_norm_dph": round(float(wE_norm_dph[-1]), 3),
            "final_wE_err_dph": round(err_end, 3) if err_end is not None else None,
            "max_wE_norm_dph": round(float(np.max(wE_norm_dph)), 3),
            "timeline": timeline,
        }
    else:
        b_eff_est_rads = bg_arr

    bg_truth_report = {}
    if gt["b_sensor_full_xyz_dph"] is not None:
        b_full_rads = gt["b_sensor_full_xyz_dph"] * DPH2RADS
        wE_x = np.interp(t_d, gt["gt_t"], gt["w_E_m_gt"][:, 0])
        wE_y = np.interp(t_d, gt["gt_t"], gt["w_E_m_gt"][:, 1])
        inj_x = np.interp(t_d, e_ts, e_bias_rads[:, 0]) if (e_ts is not None and e_bias_rads is not None) else np.zeros_like(t_d)
        inj_y = np.interp(t_d, e_ts, e_bias_rads[:, 1]) if (e_ts is not None and e_bias_rads is not None) else np.zeros_like(t_d)

        true_eff_xy_dph = np.column_stack([
            (b_full_rads[0] + wE_x + inj_x) * RAD2DPH,
            (b_full_rads[1] + wE_y + inj_y) * RAD2DPH,
        ])
        est_eff_xy_dph = b_eff_est_rads[:, :2] * RAD2DPH
        err_eff_norm = np.linalg.norm(est_eff_xy_dph - true_eff_xy_dph, axis=1)

        m_t10 = el >= 10.0
        arr_t10 = err_eff_norm[m_t10] if np.any(m_t10) else err_eff_norm
        snaps = {}
        for ts in (5, 10, 30, 60):
            if ts <= float(el[-1]) + 0.5:
                k = int(np.argmin(np.abs(el - ts)))
                snaps[f"t{ts}s_dph"] = round(float(err_eff_norm[k]), 3)

        bg_truth_report = {
            "bg_eff_err_p50_dph": round(float(np.median(arr_t10)), 3),
            "bg_eff_err_p90_dph": round(float(np.percentile(arr_t10, 90)), 3),
            "bg_eff_err_max_dph": round(float(np.max(arr_t10)), 3),
            "bg_eff_err_end_dph": round(float(err_eff_norm[-1]), 3),
            "bg_eff_err_snaps": snaps,
        }
        if wE_cols is not None:
            true_sens_xy_dph = np.column_stack([
                (b_full_rads[0] + inj_x) * RAD2DPH,
                (b_full_rads[1] + inj_y) * RAD2DPH,
            ])
            err_sens_norm = np.linalg.norm(bg_arr[:, :2] * RAD2DPH - true_sens_xy_dph, axis=1)
            arr_s10 = err_sens_norm[m_t10] if np.any(m_t10) else err_sens_norm
            bg_truth_report["bg_sens_err_p90_dph"] = round(float(np.percentile(arr_s10, 90)), 3)
            bg_truth_report["bg_sens_err_max_dph"] = round(float(np.max(arr_s10)), 3)

    bg0_dph = bg_arr[0] * RAD2DPH
    bg_end_dph = bg_arr[-1] * RAD2DPH

    return {
        "nees_median": round(float(np.median(nees_eval_gt)), 4) if nees_eval_gt else None,
        "nees_mean": round(float(np.mean(nees_eval_gt)), 4) if nees_eval_gt else None,
        "nees_raw_median": round(float(np.median(nees_raw_gt)), 4) if nees_raw_gt else None,
        "nees_raw_mean": round(float(np.mean(nees_raw_gt)), 4) if nees_raw_gt else None,
        "nees_rlg_median": round(float(np.median(nees_eval_rlg)), 4) if nees_eval_rlg else None,
        "nees_rlg_mean": round(float(np.mean(nees_eval_rlg)), 4) if nees_eval_rlg else None,
        "nees_rlg_raw_median": round(float(np.median(nees_raw_rlg)), 4) if nees_raw_rlg else None,
        "nees_rlg_raw_mean": round(float(np.mean(nees_raw_rlg)), 4) if nees_raw_rlg else None,
        "nees_n": int(len(nees_eval_gt)),
        "diag_eW_gt_mov_p90_deg": round(float(np.percentile(eW_gt_mov, 90)), 4) if eW_gt_mov else None,
        "diag_eW_gt_mov_max_deg": round(float(np.max(eW_gt_mov)), 4) if eW_gt_mov else None,
        "diag_eW_rlg_mov_p90_deg": round(float(np.percentile(eW_rlg_mov, 90)), 4) if eW_rlg_mov else None,
        "diag_eW_rlg_mov_max_deg": round(float(np.max(eW_rlg_mov)), 4) if eW_rlg_mov else None,
        "final_theta_deg": [round(float(rows[-1]["theta_x"]) * RAD2DEG, 4), round(float(rows[-1]["theta_y"]) * RAD2DEG, 4)],
        "final_ba_mg": [round(float(rows[-1]["b_ax"]) / 9.81e-3, 3), round(float(rows[-1]["b_ay"]) / 9.81e-3, 3), round(float(rows[-1]["b_az"]) / 9.81e-3, 3)],
        "final_dbg_dph": [round(float(x), 2) for x in (bg_end_dph - bg0_dph)],
        "final_sigma_rot_xy_deg": [round(math.sqrt(max(0.0, float(rows[-1]["P_3"]))) * RAD2DEG, 4), round(math.sqrt(max(0.0, float(rows[-1]["P_4"]))) * RAD2DEG, 4)],
        **bg_truth_report,
        "wE_report": wE_report,
    }


def compute_drot_max_after_10s(run_dir: pathlib.Path, gt: dict) -> float:
    """Compute max||drot|| (deg) for t >= 10 s moving (uses trailing 3 cols of states.csv; 107:110 for 23D)."""
    st = load_states_csv_safe(run_dir / "states.csv")
    if st is None or len(st) == 0 or st.shape[1] < 110:
        return float("nan")
    t_st = st[:, 1]
    v_st = np.interp(t_st, gt["gt_t"], gt["speed_gt"])
    in_gt = (t_st >= gt["gt_t"][0] - 0.06) & (t_st <= gt["gt_t"][-1] + 0.06)
    moving = (v_st >= 0.5) & in_gt
    t_rel = t_st - t_st[0]
    mask = moving & (t_rel >= 10.0)
    drot_deg = np.degrees(np.linalg.norm(st[:, -3:], axis=1))
    return round(float(drot_deg[mask].max()), 6) if np.any(mask) else float("nan")


def load_run_record(
    in_root: pathlib.Path,
    group: str,
    tag: str,
    seq: str,
    gt: dict,
    e_ts: Optional[np.ndarray] = None,
    e_bias_rads: Optional[np.ndarray] = None,
) -> dict:
    rd = in_root / group / tag
    ev = json.loads((rd / "eval.json").read_text())
    off = json.loads((rd / "official_metrics.json").read_text())
    rec = {
        "group": group,
        "tag": tag,
        "seq": seq,
        "out_dir": str(rd),
        "yaw4dof_z_rmse_m": float(ev["yaw4dof_z_rmse_m"]),
        "yaw4dof_xy_rmse_m": float(ev["yaw4dof_xy_rmse_m"]),
        "tilt_drift_max_deg": float(ev["tilt_drift_max_deg"]),
        "tilt_abs_rms_deg": float(ev["tilt_abs_rms_deg"]),
        "rpe_100m_m": float(off["rpe_100m_m"]),
        "drot_max_after_10s_deg": compute_drot_max_after_10s(rd, gt),
        "coverage_pct": float(ev["coverage_pct"]),
    }
    rec.update(compute_rpe_t5_and_bend_metrics(rd, gt, seq))
    rec.update(compute_odom_tilt_metrics(rd, gt, seq))
    if (rd / "ie_diag.csv").exists():
        rec.update(compute_ie_diag_metrics(rd, gt, seq, e_ts=e_ts, e_bias_rads=e_bias_rads))
    return rec


def mean_of(recs: List[dict], key: str) -> Optional[float]:
    vals = [r[key] for r in recs if r.get(key) is not None and math.isfinite(float(r[key]))]
    return round(float(np.mean(vals)), 5) if vals else None


def max_of(recs: List[dict], key: str) -> Optional[float]:
    vals = [r[key] for r in recs if r.get(key) is not None and math.isfinite(float(r[key]))]
    return round(float(np.max(vals)), 5) if vals else None


def abs_max_of(recs: List[dict], key: str) -> Optional[float]:
    vals = [abs(float(r[key])) for r in recs if r.get(key) is not None and math.isfinite(float(r[key]))]
    return round(float(np.max(vals)), 5) if vals else None


def peak_seed_of(recs: List[dict], key: str) -> Optional[dict]:
    valid = [(float(r[key]), r["tag"]) for r in recs if r.get(key) is not None and math.isfinite(float(r[key]))]
    if not valid:
        return None
    val, tag = max(valid, key=lambda x: x[0])
    return {"value": round(val, 5), "tag": tag}


def summarize_recs(recs: List[dict], seq: str) -> dict:
    wE_norms = [
        r["wE_report"]["final_wE_norm_dph"]
        for r in recs
        if isinstance(r.get("wE_report"), dict) and r["wE_report"].get("final_wE_norm_dph") is not None
    ]
    wE_errs = [
        r["wE_report"]["final_wE_err_dph"]
        for r in recs
        if isinstance(r.get("wE_report"), dict) and r["wE_report"].get("final_wE_err_dph") is not None
    ]
    return {
        "n": len(recs),
        "seq": seq,
        "yaw4dof_z_rmse_m": mean_of(recs, "yaw4dof_z_rmse_m"),
        "yaw4dof_xy_rmse_m": mean_of(recs, "yaw4dof_xy_rmse_m"),
        "rpe_100m_m": mean_of(recs, "rpe_100m_m"),
        "rpe_seg0_full_m": mean_of(recs, "rpe_seg0_full_m"),
        "yaw4dof_z_t5_rmse_m": mean_of(recs, "yaw4dof_z_t5_rmse_m"),
        "yaw4dof_xy_t5_rmse_m": mean_of(recs, "yaw4dof_xy_t5_rmse_m"),
        "rpe_100m_t5_m": mean_of(recs, "rpe_100m_t5_m"),
        "rpe_seg0_t5_m": mean_of(recs, "rpe_seg0_t5_m"),
        "tilt_drift_max_deg_mean": mean_of(recs, "tilt_drift_max_deg"),
        "tilt_drift_max_deg_max": max_of(recs, "tilt_drift_max_deg"),
        "tilt_abs_rms_deg_mean": mean_of(recs, "tilt_abs_rms_deg"),
        "moving_tilt_p90_deg": mean_of(recs, "moving_tilt_p90_deg"),
        "moving_tilt_max_deg": mean_of(recs, "moving_tilt_max_deg"),
        "moving_tilt_rlg_p90_deg": mean_of(recs, "moving_tilt_rlg_p90_deg"),
        "moving_tilt_rlg_max_deg": mean_of(recs, "moving_tilt_rlg_max_deg"),
        "post60_tilt_max_deg": mean_of(recs, "post60_tilt_max_deg"),
        "drot_max_after_10s_deg_max": max_of(recs, "drot_max_after_10s_deg"),
        "nees_median_mean": mean_of(recs, "nees_median"),
        "nees_mean_mean": mean_of(recs, "nees_mean"),
        "nees_raw_median_mean": mean_of(recs, "nees_raw_median"),
        "nees_raw_mean_mean": mean_of(recs, "nees_raw_mean"),
        "nees_rlg_median_mean": mean_of(recs, "nees_rlg_median"),
        "nees_rlg_mean_mean": mean_of(recs, "nees_rlg_mean"),
        "nees_rlg_raw_median_mean": mean_of(recs, "nees_rlg_raw_median"),
        "bg_eff_err_p50_dph_mean": mean_of(recs, "bg_eff_err_p50_dph"),
        "bg_eff_err_p90_dph_mean": mean_of(recs, "bg_eff_err_p90_dph"),
        "bg_eff_err_max_dph_mean": mean_of(recs, "bg_eff_err_max_dph"),
        "bg_eff_err_max_dph_max": max_of(recs, "bg_eff_err_max_dph"),
        "bg_eff_err_end_dph_mean": mean_of(recs, "bg_eff_err_end_dph"),
        "bend_z_max_abs_m_mean": mean_of(recs, "bend_z_max_abs_m"),
        "pg1_seg2_bend_z_rlg_m_mean": mean_of(recs, "pg1_seg2_bend_z_rlg_m"),
        "pg1_seg2_bend_z_gt_m_mean": mean_of(recs, "pg1_seg2_bend_z_gt_m"),
        "wE_final_norm_dph_mean": round(float(np.mean(wE_norms)), 3) if wE_norms else None,
        "wE_final_err_dph_mean": round(float(np.mean(wE_errs)), 3) if wE_errs else None,
    }


def build_pg1_rlg_report(in_root: pathlib.Path, pg_groups: List[str], ie_pg: str, rlg: dict) -> dict:
    """Compute PG1 NEES, moving tilt P90 / max|e_W|, & t>=5s 100m RPE with pure RLG reference."""
    tags = ["rep1", "rep2", "rep3"]
    per_group = {}
    for grp in pg_groups:
        if not (in_root / grp).exists():
            continue
        reps_main = []
        for tag in tags:
            rd = in_root / grp / tag
            if not (rd / "trajectory.tum").exists():
                continue
            r_main = {"tag": tag}
            r_main.update(compute_rlg_rpe_t5(rd / "trajectory.tum", rlg))
            if (rd / "ie_diag.csv").exists():
                r_main.update(compute_rlg_nees(rd, rlg))
            reps_main.append(r_main)
        if not reps_main:
            continue
        per_group[grp] = {
            "n": len(reps_main),
            "rpe_100m_t5_rlg_m": mean_of(reps_main, "rpe_100m_t5_rlg_m"),
            "rpe_seg0_t5_rlg_m": mean_of(reps_main, "rpe_seg0_t5_rlg_m"),
            "rpe_100m_t5_gt_m": mean_of(reps_main, "rpe_100m_t5_gt_m"),
            "nees_rlg_median_mean": mean_of(reps_main, "nees_rlg_median"),
            "nees_rlg_mean_mean": mean_of(reps_main, "nees_rlg_mean"),
            "eW_rlg_med_deg_mean": mean_of(reps_main, "eW_rlg_med_deg"),
            "eW_rlg_rms_deg_mean": mean_of(reps_main, "eW_rlg_rms_deg"),
            "eW_rlg_max_deg_mean": mean_of(reps_main, "eW_rlg_max_deg"),
            "per_rep": reps_main,
        }

    # Conservative RLG RPE baseline: min(C0_ie_PG, C0_ie_warm_PG) if both exist
    c0_cands = []
    for cg in ("C0_ie_PG", "C0_ie_warm_PG"):
        if cg in per_group and per_group[cg]["rpe_100m_t5_rlg_m"] is not None:
            c0_cands.append((per_group[cg]["rpe_100m_t5_rlg_m"], cg))
    base_rlg_rpe, base_rlg_src = min(c0_cands, key=lambda x: x[0]) if c0_cands else (None, None)
    ie_rpe = per_group.get(ie_pg, {}).get("rpe_100m_t5_rlg_m")
    ratio_main = round(ie_rpe / base_rlg_rpe, 4) if (base_rlg_rpe and ie_rpe) else None

    return {
        "note": "Report-only PG1 evaluation using pure RLG strapdown attitude reference (scripts/ie3s/rlg_ref.py)",
        "gt_vs_rlg_rms_deg": rlg["gt_vs_rlg_rms_deg"],
        "gt_vs_rlg_med_deg": rlg["gt_vs_rlg_med_deg"],
        "gt_vs_rlg_max_deg": rlg["gt_vs_rlg_max_deg"],
        "baseline_rlg_source": base_rlg_src,
        "ie_vs_c0_rpe_t5_rlg_ratio": ratio_main,
        "groups": per_group,
    }


def select_pg1_conservative_baseline(summary: dict) -> dict:
    """PRELOCK_IEV2.md: PG1 G4 baseline = min(C0_ie_PG, C0_ie_warm_PG) per metric (Z, RPE, seg0)."""
    has_warm = "C0_ie_warm_PG" in summary
    c0_cold = summary["C0_ie_PG"]
    c0_warm = summary["C0_ie_warm_PG"] if has_warm else None

    out = {"has_c0_ie_warm": has_warm, "metrics": {}}
    for key in ("yaw4dof_z_t5_rmse_m", "rpe_100m_t5_m", "rpe_seg0_t5_m"):
        v_cold = c0_cold[key]
        if has_warm and c0_warm[key] is not None and (v_cold is None or c0_warm[key] < v_cold):
            out["metrics"][key] = {"value": c0_warm[key], "source": "C0_ie_warm_PG", "c0_ie": v_cold, "c0_ie_warm": c0_warm[key]}
        else:
            out["metrics"][key] = {"value": v_cold, "source": "C0_ie_PG", "c0_ie": v_cold, "c0_ie_warm": c0_warm[key] if has_warm else None}
    return out


def format_unit_test_measured(unit_res: Optional[dict]) -> str:
    if not unit_res:
        return "MISSING unit_test_results.json"
    parts = []
    if "jacobian_fd_check" in unit_res:
        jres = unit_res["jacobian_fd_check"]
        errs = [float(v) for k, v in jres.items() if k.endswith("_err") and isinstance(v, (int, float))]
        if errs:
            parts.append(f"max_jac={max(errs):.2e}")
    if "off_path_bit_identical_check" in unit_res:
        parts.append(f"bit_id={unit_res['off_path_bit_identical_check'].get('bit_identical')}")
    for extra_k in (
        "subspace_decoupling_check",
        "decoupling_check",
        "b2_analytic_check",
        "b2_gauge_invariance_check",
        "unified_prior_check",
        "p0_correlated_prior_check",
    ):
        if extra_k in unit_res and isinstance(unit_res[extra_k], dict):
            parts.append(f"{extra_k}={unit_res[extra_k].get('pass')}")
    return ", ".join(parts) if parts else f"all_pass={unit_res.get('all_pass')}"


def evaluate_notheta_precommitment(
    summary: dict,
    ie_prefix: str,
    pg1_base: dict,
) -> dict:
    """PRELOCK_IEV2.md: check if noTheta passes ALL G1, G2, G4 hard gates (withdraw Theta necessity if so)."""
    nt_m = summary.get(f"{ie_prefix}_noTheta_M")
    nt_e = summary.get(f"{ie_prefix}_noTheta_E")
    nt_pg = summary.get(f"{ie_prefix}_noTheta_PG")
    c0m = summary.get("C0_ie_M")
    checks = {}
    if nt_m and c0m:
        checks["G1_Z"] = nt_m["yaw4dof_z_rmse_m"] <= 1.30
        checks["G1_tilt"] = nt_m["tilt_drift_max_deg_mean"] <= 1.0
        checks["G1_RPE"] = nt_m["rpe_100m_m"] <= 1.05 * c0m["rpe_100m_m"]
        checks["G1_XY"] = nt_m["yaw4dof_xy_rmse_m"] <= 1.10 * c0m["yaw4dof_xy_rmse_m"]
    if nt_e:
        checks["G2_P90"] = nt_e["moving_tilt_p90_deg"] <= 0.60
        checks["G2_Z"] = nt_e["yaw4dof_z_rmse_m"] <= 1.50
    if nt_pg:
        bm = pg1_base["metrics"]
        checks["G4_drot"] = nt_pg["drot_max_after_10s_deg_max"] <= 1.0
        checks["G4_Z_t5"] = nt_pg["yaw4dof_z_t5_rmse_m"] <= 1.05 * bm["yaw4dof_z_t5_rmse_m"]["value"]
        checks["G4_RPE_t5"] = nt_pg["rpe_100m_t5_m"] <= 1.15 * bm["rpe_100m_t5_m"]["value"]
        checks["G4_RPE_seg0_t5"] = nt_pg["rpe_seg0_t5_m"] <= 2.0 * bm["rpe_seg0_t5_m"]["value"]

    all_present = bool(nt_m and nt_e and nt_pg)
    passes_all = all_present and all(checks.values())
    return {
        "all_groups_present": all_present,
        "checks": checks,
        "passes_all_G1_G2_G4": passes_all,
        "withdraw_theta_necessity": passes_all,
    }


def main() -> None:
    p = argparse.ArgumentParser(description="IE-v2 verdict judge (PRELOCK_IEV2.md)")
    p.add_argument("--in-root", type=pathlib.Path, default=DEFAULT_IN_ROOT)
    p.add_argument("--out-dir", type=pathlib.Path, default=None)
    p.add_argument("--ie-prefix", default="IEV2", help="Group name prefix (IEV2 for IE-v2; IE3S for selftest)")
    p.add_argument("--prelock-md", type=pathlib.Path, default=DEFAULT_PRELOCK_MD)
    p.add_argument("--prelock-sha", type=pathlib.Path, default=DEFAULT_PRELOCK_SHA)
    p.add_argument("--t0b-json", type=pathlib.Path, default=DEFAULT_T0B_JSON)
    p.add_argument("--vf-verdict", type=pathlib.Path, default=DEFAULT_VF_VERDICT)
    p.add_argument("--g5-scan-stride", type=int, default=5, help="Scan stride for G5 revisit evaluation (5=2Hz)")
    p.add_argument("--g5-report-only", action="store_true", help="Compute G5 trial numbers without adding G5 to hard gates")
    p.add_argument("--skip-g5", action="store_true", help="Skip G5 map reconstruction (not for final verdict)")
    args = p.parse_args()

    in_root = args.in_root
    out_dir = args.out_dir if args.out_dir is not None else in_root
    out_dir.mkdir(parents=True, exist_ok=True)
    ie_prefix = args.ie_prefix

    ie_m = f"{ie_prefix}_M"
    ie_nt_m = f"{ie_prefix}_noTheta_M"
    ie_cold_m = f"{ie_prefix}_cold_M"
    ie_pg = f"{ie_prefix}_PG"
    ie_nt_pg = f"{ie_prefix}_noTheta_PG"
    ie_cold_pg = f"{ie_prefix}_cold_PG"
    ie_e = f"{ie_prefix}_E"
    ie_nt_e = f"{ie_prefix}_noTheta_E"

    actual_sha = sha256_file(args.prelock_md) if args.prelock_md.exists() else ""
    if args.prelock_sha.exists():
        expected_sha = [ln for ln in args.prelock_sha.read_text().splitlines() if ln.strip()][-1].split()[0]
        prelock_match = (actual_sha == expected_sha)
    else:
        expected_sha = None
        prelock_match = False

    unit_path = in_root / "unit_tests" / "unit_test_results.json"
    unit_res = json.loads(unit_path.read_text()) if unit_path.exists() else None
    bin_sha = (in_root / "binary.sha256").read_text().strip() if (in_root / "binary.sha256").exists() else ""
    pg1_warm_sha = (in_root / "pg1_warm.sha256").read_text().strip() if (in_root / "pg1_warm.sha256").exists() else ""
    t0b_data = json.loads(args.t0b_json.read_text()) if args.t0b_json.exists() else {}
    vf_verdict = json.loads(args.vf_verdict.read_text()) if args.vf_verdict.exists() else {}

    rlg_bw = build_pure_rlg_ref("Beltway1")
    rlg_pg = build_pure_rlg_ref("ParkingGarage1")
    gt_bw = load_gt_cache("Beltway1", t0b_data, rlg=rlg_bw)
    gt_pg = load_gt_cache("ParkingGarage1", t0b_data, rlg=rlg_pg)
    e_ts, e_seed_biases = reconstruct_scenario_e_biases()

    # Required & optional groups (gracefully skips absent optional groups, e.g. in IE3S selftest)
    groups_spec = [
        ("C0_main_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw, False, True),
        ("C0_ie_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw, False, True),
        (ie_m, [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw, False, True),
        (ie_nt_m, [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw, False, False),
        (ie_cold_m, [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw, False, False),
        ("C0_main_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg, False, False),
        ("C0_ie_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg, False, True),
        ("C0_ie_warm_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg, False, False),
        (ie_pg, [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg, False, True),
        (ie_nt_pg, [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg, False, False),
        (ie_cold_pg, [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg, False, False),
        ("C0_ie_E", [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw, True, True),
        (ie_e, [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw, True, True),
        (ie_nt_e, [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw, True, False),
    ]

    data: Dict[str, List[dict]] = {}
    summary: Dict[str, dict] = {}
    for gname, tags, seq, gt, is_e, required in groups_spec:
        gdir = in_root / gname
        if not gdir.exists():
            if required:
                raise FileNotFoundError(f"Missing required group directory: {gdir}")
            continue
        recs = []
        for t in tags:
            seed_bias = e_seed_biases[int(t.split("_")[1])] if is_e else None
            recs.append(load_run_record(in_root, gname, t, seq, gt, e_ts=e_ts if is_e else None, e_bias_rads=seed_bias))
        data[gname] = recs
        summary[gname] = summarize_recs(recs, seq)

    # ---- G5 Revisit Double-Layer Evaluation on PG1 ----
    g5_report: dict = {"skipped": bool(args.skip_g5), "report_only": bool(args.g5_report_only)}
    g5_gate_res: Optional[dict] = None
    if not args.skip_g5:
        gt_pg_g5 = load_gt_bundle("ParkingGarage1")
        g5_groups = {}
        for grp in ("C0_ie_PG", "C0_ie_warm_PG", ie_pg, ie_nt_pg, ie_cold_pg):
            if (in_root / grp).exists():
                g5_groups[grp] = evaluate_g5_group(
                    in_root / grp,
                    ["rep1", "rep2", "rep3"],
                    "ParkingGarage1",
                    gt=gt_pg_g5,
                    rlg=rlg_pg,
                    scan_stride=args.g5_scan_stride,
                )
        # Conservative C0 revisit RPE baseline: min(C0_ie_PG, C0_ie_warm_PG)
        c0_rev_cands = []
        for cg in ("C0_ie_PG", "C0_ie_warm_PG"):
            if cg in g5_groups and g5_groups[cg].get("revisit_rpe_100m_mean_m") is not None:
                c0_rev_cands.append((g5_groups[cg]["revisit_rpe_100m_mean_m"], cg))
        if c0_rev_cands:
            _, best_c0_g5 = min(c0_rev_cands, key=lambda x: x[0])
        else:
            best_c0_g5 = "C0_ie_PG"
        g5_gate_res = judge_g5_gate(g5_groups[ie_pg], g5_groups[best_c0_g5])
        g5_gate_res["c0_baseline_source"] = best_c0_g5
        g5_report.update({
            "c0_baseline_source": best_c0_g5,
            "gate_eval": g5_gate_res,
            "groups": g5_groups,
        })

    in_rel = str(in_root.relative_to(REPO)) if str(in_root).startswith(str(REPO)) else str(in_root)

    # ---- Hard Verdict Gates (PRELOCK_IEV2.md) ----
    gates: List[dict] = []

    def add_gate(gid: str, group: str, desc: str, val_str: str, thresh_str: str, passed: bool, source: str):
        gates.append({
            "id": gid, "group": group, "desc": desc,
            "measured": val_str, "threshold": thresh_str,
            "pass": bool(passed), "source": source,
        })

    # P0: Unit tests + same-batch C0_ie_M vs C0_main_M
    add_gate(
        "P0_unit", "P0", "离线单测（25D 流形/ω_E 雅可比 + 子空间解耦 + B2 规范不变 + 统一先验 + 关闭路径逐位一致）",
        format_unit_test_measured(unit_res),
        "all_pass=True",
        bool(unit_res and unit_res.get("all_pass")),
        f"{in_rel}/unit_test_results.json",
    )
    for metric, label, lim in [("yaw4dof_z_rmse_m", "Z", 0.03), ("yaw4dof_xy_rmse_m", "XY", 0.08)]:
        v_ie = summary["C0_ie_M"][metric]
        v_main = summary["C0_main_M"][metric]
        rel = abs(v_ie - v_main) / max(1e-9, v_main)
        add_gate(
            f"P0_C0_ie_M_{label}", "P0", f"同批 C0_ie_M vs C0_main_M {label}",
            f"{v_ie:.4f} vs {v_main:.4f} ({rel*100:.2f}%)",
            f"<= {lim*100:.2f}%",
            rel <= lim,
            f"{in_rel}/{{C0_ie_M,C0_main_M}}/",
        )

    # P0 diagnostic (PG1 C0_ie vs C0_main, report-only in PRELOCK_IEV2)
    p0_pg_diag = {}
    if "C0_ie_PG" in summary and "C0_main_PG" in summary:
        for metric, label in [("yaw4dof_z_rmse_m", "Z"), ("yaw4dof_xy_rmse_m", "XY")]:
            v_ie = summary["C0_ie_PG"][metric]
            v_main = summary["C0_main_PG"][metric]
            rel = abs(v_ie - v_main) / max(1e-9, v_main)
            p0_pg_diag[label] = {
                "c0_ie": v_ie, "c0_main": v_main, "rel_pct": round(rel * 100.0, 4),
            }

    # G1: Beltway1-M (3-rep mean)
    c0m, iem = summary["C0_ie_M"], summary[ie_m]
    add_gate("G1_Z", "G1", f"Beltway1-M {ie_prefix} Z <= 1.30 m",
             f"{iem['yaw4dof_z_rmse_m']:.4f} m", "<= 1.3000 m",
             iem["yaw4dof_z_rmse_m"] <= 1.30, f"{in_rel}/{ie_m}/")
    add_gate("G1_tilt", "G1", f"Beltway1-M {ie_prefix} tilt_drift_max <= 1.0 deg",
             f"{iem['tilt_drift_max_deg_mean']:.4f} deg", "<= 1.0000 deg",
             iem["tilt_drift_max_deg_mean"] <= 1.0, f"{in_rel}/{ie_m}/")
    add_gate("G1_RPE", "G1", f"Beltway1-M {ie_prefix} RPE <= 1.05 x C0_ie",
             f"{iem['rpe_100m_m']:.4f} m ({iem['rpe_100m_m']/c0m['rpe_100m_m']:.4f}x)",
             f"<= {1.05*c0m['rpe_100m_m']:.4f} m (1.05x)",
             iem["rpe_100m_m"] <= 1.05 * c0m["rpe_100m_m"], f"{in_rel}/{{{ie_m},C0_ie_M}}/")
    add_gate("G1_XY", "G1", f"Beltway1-M {ie_prefix} XY <= 1.10 x C0_ie",
             f"{iem['yaw4dof_xy_rmse_m']:.4f} m ({iem['yaw4dof_xy_rmse_m']/c0m['yaw4dof_xy_rmse_m']:.4f}x)",
             f"<= {1.10*c0m['yaw4dof_xy_rmse_m']:.4f} m (1.10x)",
             iem["yaw4dof_xy_rmse_m"] <= 1.10 * c0m["yaw4dof_xy_rmse_m"], f"{in_rel}/{{{ie_m},C0_ie_M}}/")

    # G2: Beltway1-E (15-seed mean)
    iee = summary[ie_e]
    add_gate("G2_P90", "G2", f"Beltway1-E (15 seeds) {ie_prefix} moving tilt P90 mean <= 0.60 deg",
             f"{iee['moving_tilt_p90_deg']:.4f} deg", "<= 0.6000 deg",
             iee["moving_tilt_p90_deg"] <= 0.60, f"{in_rel}/{ie_e}/")
    add_gate("G2_Z", "G2", f"Beltway1-E (15 seeds) {ie_prefix} Z mean <= 1.50 m",
             f"{iee['yaw4dof_z_rmse_m']:.4f} m", "<= 1.5000 m",
             iee["yaw4dof_z_rmse_m"] <= 1.50, f"{in_rel}/{ie_e}/")

    # G4: PG1 (warm start, t >= 5 s slice, conservative baseline = min(C0_ie_PG, C0_ie_warm_PG))
    pg1_base = select_pg1_conservative_baseline(summary)
    bm = pg1_base["metrics"]
    iep = summary[ie_pg]
    b_z = bm["yaw4dof_z_t5_rmse_m"]["value"]
    b_z_src = bm["yaw4dof_z_t5_rmse_m"]["source"]
    b_rpe = bm["rpe_100m_t5_m"]["value"]
    b_rpe_src = bm["rpe_100m_t5_m"]["source"]
    b_seg0 = bm["rpe_seg0_t5_m"]["value"]
    b_seg0_src = bm["rpe_seg0_t5_m"]["source"]

    add_gate("G4_drot", "G4", f"PG1 {ie_prefix} max||drot||(t>=10s) <= 1.0 deg",
             f"{iep['drot_max_after_10s_deg_max']:.4f} deg", "<= 1.0000 deg",
             iep["drot_max_after_10s_deg_max"] <= 1.0, f"{in_rel}/{ie_pg}/")
    add_gate("G4_Z_t5", "G4", f"PG1 (t>=5s) {ie_prefix} Z <= 1.05 x {b_z_src}",
             f"{iep['yaw4dof_z_t5_rmse_m']:.4f} m ({iep['yaw4dof_z_t5_rmse_m']/b_z:.4f}x)",
             f"<= {1.05*b_z:.4f} m (1.05x)",
             iep["yaw4dof_z_t5_rmse_m"] <= 1.05 * b_z, f"{in_rel}/{{{ie_pg},{b_z_src}}}/")
    add_gate("G4_RPE_t5", "G4", f"PG1 (t>=5s) {ie_prefix} 100m RPE <= 1.15 x {b_rpe_src}",
             f"{iep['rpe_100m_t5_m']:.4f} m ({iep['rpe_100m_t5_m']/b_rpe:.4f}x)",
             f"<= {1.15*b_rpe:.4f} m (1.15x)",
             iep["rpe_100m_t5_m"] <= 1.15 * b_rpe, f"{in_rel}/{{{ie_pg},{b_rpe_src}}}/")
    add_gate("G4_RPE_seg0_t5", "G4", f"PG1 (t>=5s) {ie_prefix} 首段 0-100m RPE <= 2.0 x {b_seg0_src} 首段",
             f"{iep['rpe_seg0_t5_m']:.4f} m ({iep['rpe_seg0_t5_m']/b_seg0:.4f}x)",
             f"<= {2.0*b_seg0:.4f} m (2.00x)",
             iep["rpe_seg0_t5_m"] <= 2.0 * b_seg0, f"{in_rel}/{{{ie_pg},{b_seg0_src}}}/")

    # G5: Revisit double-layer gate (FAIL only when BOTH split > 0.10 m AND revisit RPE > 1.15x C0)
    if (not args.skip_g5) and (not args.g5_report_only) and g5_gate_res is not None:
        sp_s = f"{g5_gate_res['split_m']:.4f} m" if g5_gate_res["split_m"] is not None else "—"
        rr_s = (
            f"{g5_gate_res['ie_revisit_rpe_m']:.4f} m ({g5_gate_res['rpe_ratio']:.4f}x {g5_gate_res['c0_baseline_source']})"
            if g5_gate_res["ie_revisit_rpe_m"] is not None and g5_gate_res["rpe_ratio"] is not None
            else "—"
        )
        add_gate(
            "G5_revisit", "G5", "PG1 回访双层门（分裂厚度<=0.10m 且 重访100m RPE<=1.15x C0；两项同超才 FAIL）",
            f"split={sp_s} (ex={g5_gate_res['split_exceeded']}), rev_RPE={rr_s} (ex={g5_gate_res['rpe_exceeded']})",
            "not (split > 0.10m and rev_RPE > 1.15x C0)",
            bool(g5_gate_res["pass"]),
            f"{in_rel}/{{{ie_pg},{g5_gate_res['c0_baseline_source']}}}/ + g5_revisit.py",
        )

    # ---- Overall verdict & stopping rule (PRELOCK_IEV2.md) ----
    failed = [g["id"] for g in gates if not g["pass"]]
    notheta_precommit = evaluate_notheta_precommitment(summary, ie_prefix, pg1_base)

    if not prelock_match:
        conclusion = "预锁 sha256 不一致（判定无效，须核查预锁文件）"
    elif not failed:
        conclusion = "全部通过：冻结二进制并记录 sha256，进入盲测预锁"
    elif failed == ["G4_RPE_t5"]:
        conclusion = "仅 G4_RPE_t5 未通过：按停止规则冻结进入盲测，论文中如实写为局限"
    else:
        conclusion = "存在其他未通过项：只做只读诊断（实现 bug 准修一次重跑；原理问题汇报退守 M-lite）"

    if notheta_precommit["withdraw_theta_necessity"]:
        conclusion += " | 预承诺触发：noTheta 通过 G1+G2+G4，撤回 Θ 必要论断"

    # ---- Report-only sections ----
    pg1_rlg_report = build_pg1_rlg_report(
        in_root,
        ["C0_main_PG", "C0_ie_PG", "C0_ie_warm_PG", ie_pg, ie_nt_pg, ie_cold_pg],
        ie_pg,
        rlg_pg,
    )

    e_seed_peaks = {}
    for gname in ("C0_ie_E", ie_e, ie_nt_e):
        if gname not in data:
            continue
        recs = data[gname]
        e_seed_peaks[gname] = {
            "n_seeds": len(recs),
            "z_rmse_peak": peak_seed_of(recs, "yaw4dof_z_rmse_m"),
            "xy_rmse_peak": peak_seed_of(recs, "yaw4dof_xy_rmse_m"),
            "rpe_100m_peak": peak_seed_of(recs, "rpe_100m_m"),
            "moving_tilt_p90_peak": peak_seed_of(recs, "moving_tilt_p90_deg"),
            "moving_tilt_max_peak": peak_seed_of(recs, "moving_tilt_max_deg"),
            "tilt_drift_max_peak": peak_seed_of(recs, "tilt_drift_max_deg"),
            "bg_eff_err_max_peak": peak_seed_of(recs, "bg_eff_err_max_dph"),
        }

    # VF reference from IE3S verdict (not rerun per PRELOCK_IEV2.md)
    vf_ref = {}
    if vf_verdict and "summary" in vf_verdict:
        for vk in ("VF_M", "VF_PG", "VF_E"):
            if vk in vf_verdict["summary"]:
                vf_ref[vk] = vf_verdict["summary"][vk]

    # w_E trajectory summary for IE groups
    wE_trajectories = {}
    for gname in (ie_m, ie_pg, ie_e, ie_cold_m, ie_cold_pg):
        if gname not in data:
            continue
        rep_w = {}
        for r in data[gname]:
            if isinstance(r.get("wE_report"), dict) and r["wE_report"].get("has_wE_columns"):
                rep_w[r["tag"]] = r["wE_report"]
        wE_trajectories[gname] = {
            "n_with_wE": len(rep_w),
            "final_norm_dph_mean": summary[gname]["wE_final_norm_dph_mean"],
            "final_err_dph_mean": summary[gname]["wE_final_err_dph_mean"],
            "sample_run": rep_w.get("rep1") or rep_w.get("seed_11"),
        }

    prelock_rel = str(args.prelock_md.relative_to(REPO)) if str(args.prelock_md).startswith(str(REPO)) else str(args.prelock_md)
    verdict = {
        "host": "9950x",
        "prelock_spec": prelock_rel,
        "prelock_sha256": actual_sha,
        "prelock_expected_sha256": expected_sha,
        "prelock_match": prelock_match,
        "binary_sha256": bin_sha,
        "pg1_warm_sha256": pg1_warm_sha,
        "t0b_truth_source": str(args.t0b_json.relative_to(REPO)) if str(args.t0b_json).startswith(str(REPO)) else str(args.t0b_json),
        "gt_cal": "odyssey",
        "ie_prefix": ie_prefix,
        "overall_verdict": "PASS" if (not failed and prelock_match) else "FAIL",
        "conclusion": conclusion,
        "failed_gates": failed,
        "gates": gates,
        "p0_pg1_diag": p0_pg_diag,
        "pg1_conservative_baseline": pg1_base,
        "g5_revisit_report": g5_report,
        "notheta_precommitment": notheta_precommit,
        "pg1_pure_rlg_report": pg1_rlg_report,
        "e_seed_peaks": e_seed_peaks,
        "wE_trajectories": wE_trajectories,
        "vf_ie3s_reference": vf_ref,
        "summary": summary,
        "runs": data,
    }
    (out_dir / "verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")

    # ---- Write verdict_summary.md (IE3S format extended for PRELOCK_IEV2.md) ----
    fmt = lambda x, n=4: f"{x:.{n}f}" if x is not None else "—"

    lines = [
        f"# {ie_prefix} 判定报告（{args.prelock_md.name} 口径）",
        "",
        "- **主机**: 9950x（容器 `lio-lab`，`/project`）",
        f"- **预锁校验**: `{actual_sha}` (match={prelock_match})",
        f"- **二进制**: `{bin_sha.splitlines()[0] if bin_sha else '—'}`",
        f"- **PG1 温启动初值**: `{pg1_warm_sha or '—'}`",
        f"- **总判定**: **{verdict['overall_verdict']}** | **结论**: **{conclusion}**",
        f"- **未通过项**: {', '.join(failed) if failed else '无'}",
        f"- **noTheta 预承诺（通过 G1+G2+G4 则撤回 Θ 必要）**: `passes_all={notheta_precommit['passes_all_G1_G2_G4']}`",
        "",
        "## 判定表（单一判定，`trajectory.tum`）",
        "",
        "| 组 | 判据 | 实测值 | 阈值 | 结果 | 来源 |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for g in gates:
        lines.append(
            f"| {g['group']} | {g['desc']} | {g['measured']} | {g['threshold']} | **{'PASS' if g['pass'] else 'FAIL'}** | `{g['source']}` |"
        )

    lines += [
        "",
        "### PG1 G4 保守基准选择（min(C0_ie_PG, C0_ie_warm_PG)）",
        "",
        "| 指标 | C0_ie_PG | C0_ie_warm_PG | 选用基准 | 来源 |",
        "| --- | ---: | ---: | ---: | --- |",
    ]
    for mk, mv in pg1_base["metrics"].items():
        lines.append(
            f"| {mk} | {fmt(mv['c0_ie'])} | {fmt(mv['c0_ie_warm'])} | {fmt(mv['value'])} | `{mv['source']}` |"
        )

    lines += [
        "",
        "## 各配置汇总（含冷启动压力测试及 IE3S VF 参考）",
        "",
        "| 配置 | 序列 | n | Z (m) | XY (m) | 100m RPE (m) | t>=5s Z (m) | t>=5s RPE (m) | t>=5s 首段 (m) | tilt_max (°) | 运动段 P90 (°) | 运动段 max\\|e_W\\| (°) | max‖Δrot‖(t≥10s, °) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for gname, s in summary.items():
        p90 = s["moving_tilt_rlg_p90_deg"] if s["seq"] == "ParkingGarage1" else s["moving_tilt_p90_deg"]
        mmax = s["moving_tilt_rlg_max_deg"] if s["seq"] == "ParkingGarage1" else s["moving_tilt_max_deg"]
        lines.append(
            f"| {gname} | {s['seq']} | {s['n']} | {fmt(s['yaw4dof_z_rmse_m'])} | {fmt(s['yaw4dof_xy_rmse_m'])} | "
            f"{fmt(s['rpe_100m_m'])} | {fmt(s['yaw4dof_z_t5_rmse_m'])} | {fmt(s['rpe_100m_t5_m'])} | "
            f"{fmt(s['rpe_seg0_t5_m'])} | {fmt(s['tilt_drift_max_deg_mean'], 3)} | {fmt(p90, 3)} | {fmt(mmax, 3)} | "
            f"{fmt(s['drot_max_after_10s_deg_max'])} |"
        )
    for vk, vs in vf_ref.items():
        lines.append(
            f"| {vk} *(IE3S ref)* | {vs['seq']} | {vs['n']} | {fmt(vs.get('yaw4dof_z_rmse_m'))} | {fmt(vs.get('yaw4dof_xy_rmse_m'))} | "
            f"{fmt(vs.get('rpe_100m_m'))} | {fmt(vs.get('yaw4dof_z_t5_rmse_m'))} | {fmt(vs.get('rpe_100m_t5_m'))} | "
            f"{fmt(vs.get('rpe_seg0_t5_m'))} | {fmt(vs.get('tilt_drift_max_deg_mean'), 3)} | {fmt(vs.get('moving_tilt_p90_deg'), 3)} | — | "
            f"{fmt(vs.get('drot_max_after_10s_deg_max'))} |"
        )

    lines += [
        "",
        "## 只报告诊断项（不作为通过门）",
        "",
        "### 1. ‖δb_g,eff‖（T0b 真值口径）、100 m |bend_z|、NEES 与 ŵ_E",
        "",
        "| 配置 | ‖δb_g,eff‖ P50/P90/Max (°/h) | 100m max\\|bend_z\\| (m) | PG1 Seg2 bend_z RLG (GT) (m) | NEES_eval 中位 (均值) | NEES_raw 中位 | ŵ_E 终值模长 / 误差 (°/h) |",
        "| --- | --- | ---: | --- | --- | ---: | --- |",
    ]
    for gname, s in summary.items():
        bg_s = (
            f"{s['bg_eff_err_p50_dph_mean']:.2f} / {s['bg_eff_err_p90_dph_mean']:.2f} / {s['bg_eff_err_max_dph_mean']:.2f}"
            if s["bg_eff_err_p50_dph_mean"] is not None else "—"
        )
        s2_s = (
            f"{s['pg1_seg2_bend_z_rlg_m_mean']:+.4f} ({s['pg1_seg2_bend_z_gt_m_mean']:+.4f})"
            if s["pg1_seg2_bend_z_rlg_m_mean"] is not None else "—"
        )
        if s["seq"] == "ParkingGarage1":
            ne_s = f"{s['nees_rlg_median_mean']:.3f} ({s['nees_rlg_mean_mean']:.3f}) [RLG]" if s["nees_rlg_median_mean"] is not None else "—"
            nr_s = fmt(s["nees_rlg_raw_median_mean"], 3)
        else:
            ne_s = f"{s['nees_median_mean']:.3f} ({s['nees_mean_mean']:.3f})" if s["nees_median_mean"] is not None else "—"
            nr_s = fmt(s["nees_raw_median_mean"], 3)
        we_s = (
            f"{s['wE_final_norm_dph_mean']:.2f} / {fmt(s['wE_final_err_dph_mean'], 2)}"
            if s["wE_final_norm_dph_mean"] is not None else "—"
        )
        lines.append(
            f"| {gname} | {bg_s} | {fmt(s['bend_z_max_abs_m_mean'])} | {s2_s} | {ne_s} | {nr_s} | {we_s} |"
        )

    lines += [
        "",
        "### 2. Beltway1-E 单种子峰值（15 种子）",
        "",
        "| 配置 | Z 峰值 (m) | XY 峰值 (m) | 100m RPE 峰值 (m) | 运动 P90 峰值 (°) | 运动 max\\|e_W\\| 峰值 (°) | tilt_max 峰值 (°) | ‖δb_g,eff‖ 峰值 (°/h) |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    fmt_pk = lambda d, n=4: f"{d['value']:.{n}f} (`{d['tag']}`)" if d else "—"
    for gname, pk in e_seed_peaks.items():
        lines.append(
            f"| {gname} | {fmt_pk(pk['z_rmse_peak'])} | {fmt_pk(pk['xy_rmse_peak'])} | {fmt_pk(pk['rpe_100m_peak'])} | "
            f"{fmt_pk(pk['moving_tilt_p90_peak'], 3)} | {fmt_pk(pk['moving_tilt_max_peak'], 3)} | "
            f"{fmt_pk(pk['tilt_drift_max_peak'], 3)} | {fmt_pk(pk['bg_eff_err_max_peak'], 2)} |"
        )

    lines += [
        "",
        "### 3. PG1 纯 RLG 姿态参考评测（只报告，不作为判定）",
        "",
        f"- GT vs 纯 RLG 倾角差: RMS=`{pg1_rlg_report['gt_vs_rlg_rms_deg']:.4f}°`, "
        f"med=`{pg1_rlg_report['gt_vs_rlg_med_deg']:.4f}°`, max=`{pg1_rlg_report['gt_vs_rlg_max_deg']:.4f}°`",
        f"- `{ie_pg}` vs `{pg1_rlg_report['baseline_rlg_source']}` t>=5s 100m RPE 比值（纯 RLG 姿态）: `{pg1_rlg_report['ie_vs_c0_rpe_t5_rlg_ratio']}x`",
        "",
        "| 配置 | t>=5s RPE (RLG, m) | t>=5s 首段 (RLG, m) | t>=5s RPE (GT, m) | 运动 P90 (RLG, °) | max\\|e_W\\| (RLG, °) | NEES 中位 (RLG) | NEES 均值 (RLG) |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for grp, ginfo in pg1_rlg_report["groups"].items():
        s_g = summary.get(grp, {})
        lines.append(
            f"| {grp} | {fmt(ginfo['rpe_100m_t5_rlg_m'])} | {fmt(ginfo['rpe_seg0_t5_rlg_m'])} | "
            f"{fmt(ginfo['rpe_100m_t5_gt_m'])} | {fmt(s_g.get('moving_tilt_rlg_p90_deg'), 3)} | "
            f"{fmt(s_g.get('moving_tilt_rlg_max_deg'), 3)} | {fmt(ginfo['nees_rlg_median_mean'])} | {fmt(ginfo['nees_rlg_mean_mean'])} |"
        )

    if not args.skip_g5 and "groups" in g5_report:
        lines += [
            "",
            f"### 4. G5 回访双层详情（PG1，{'只报告/试算' if args.g5_report_only else '硬门判定'}）",
            "",
            "| 配置 | 重访窗 (s) | 重叠地面体素数 | 分裂厚度中位 (m) | 分裂厚度均值 (m) | 分裂厚度 P90 (m) | 重访 100m RPE (m) | 重访 RPE (RLG, m) |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
        for grp, ginfo in g5_report["groups"].items():
            r1 = ginfo["per_run"].get("rep1") or (next(iter(ginfo["per_run"].values())) if ginfo["per_run"] else {})
            win = r1.get("revisit_rpe", {}).get("window_rel_s")
            win_s = f"[{win[0]:.1f}, {win[1]:.1f}]" if win else "—"
            lines.append(
                f"| {grp} | {win_s} | {fmt(ginfo['n_overlap_voxels_mean'], 1)} | "
                f"{fmt(ginfo['split_thickness_median_mean_m'])} | {fmt(ginfo['split_thickness_mean_mean_m'])} | "
                f"{fmt(ginfo['split_thickness_p90_mean_m'])} | {fmt(ginfo['revisit_rpe_100m_mean_m'])} | "
                f"{fmt(ginfo['revisit_rpe_100m_rlg_mean_m'])} |"
            )

    (out_dir / "verdict_summary.md").write_text("\n".join(lines) + "\n")
    print(f"Wrote {out_dir / 'verdict.json'} and {out_dir / 'verdict_summary.md'}")
    print(f"VERDICT: {verdict['overall_verdict']} | CONCLUSION: {conclusion} | FAILED: {failed}")


if __name__ == "__main__":
    main()
