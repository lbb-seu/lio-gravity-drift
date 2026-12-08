#!/usr/bin/env python3
"""G5 Revisit Double-Layer Gate Evaluator (PRELOCK_IEV2.md).

Host: 9950x (container lio-lab, /project).

Specification (PRELOCK_IEV2.md & IE_V2_DESIGN_FINAL2_carbon.md):
- Revisit zone definition:
  1) Sustained low map-novelty rate: eta_k < 0.15 sustained for >= 15 s; OR
  2) Spatial / inter-pass overlap zone (voxels observed by two passes separated by
     dt >= 15 s and cumulative path length ds >= 30 m, excluding stationary waiting).
  Note on eta_k definition:
  IE_V2_DESIGN_FINAL2_carbon.md references eta_k < 0.15 without writing an explicit formula.
  Consistent with experiments/vag-xy-degradation/reviews/04_neon_theory.md ("新体素入图接收率")
  and IE_V2_DESIGN_FINAL_carbon.md ("新点入图率"), we define eta_k at FAST-LIO2 map voxel
  resolution (v_map = 0.5 m, range [2.0, 30.0] m) as the fraction of scan k's occupied voxels
  NOT already mapped by an earlier pass (first seen at dt >= 15.0 s and path separation
  ds >= 30.0 m):
      eta_k = 1 - |{v in V_k : v in M_old(t_k - 15 s, s_k - 30 m)}| / |V_k|.
  A 3-sample median filter is applied only to reject single-scan occlusion blips when extracting
  contiguous eta_k < 0.15 spans >= 15 s (both raw and smoothed eta_k summaries are reported).
- Map reconstruction:
  Reconstructs the 3D point cloud map from LIO `trajectory.tum` + raw Ouster `.bin` scans
  (using scan-midpoint interpolated LIO pose from trajectory.tum), then aligns the entire map
  rigidly to gravity-leveled GT using the exact IE3S yaw-4DOF alignment (R_level_est from
  states.csv + align_yaw_xyz from eval_odyssey.py).
- Double-layer ground split thickness:
  On the GT-aligned reconstructed map, extracts ground-band points (sensor-frame horizontal
  radius in [2.0, 15.0] m, z_lidar in [-2.5, -0.8] m), bins them into 1.0 m x 1.0 m XY columns,
  and clusters distinct floors along Z with a 1.5 m gap threshold (avoiding Z-voxel boundary
  splitting while keeping distinct parking-garage floors ~3 m apart separated).
  For each overlapping ground cell containing >= 15 old-pass points and >= 15 new-pass points
  (separated by dt >= 15 s and ds >= 30 m), fits a local upward plane normal n_v to the old-pass
  points (requiring planarity: n_v[2] >= 0.85, rms <= 0.08 m, eig0/eig1 <= 0.05), and computes
  normal split thickness |median(d_new) - median(d_old)|.
- Revisit segment 100 m RPE:
  Evaluates 100 m RPE (exact metrics_step1.py:load_eg + rpe_100m口径) restricted to the
  detected revisit time window [t_rev_start, t_rev_end] (plus pure-RLG attitude reference RPE
  for PG1 diagnostics).
- Gate decision (PRELOCK_IEV2.md):
  Split thickness threshold: <= 0.10 m (using median across overlapping ground voxels;
  mean, P90, P95, max are also reported).
  Revisit 100 m RPE threshold: <= 1.15 x C0_revisit_RPE.
  G5 FAILS ONLY WHEN BOTH EXCEED THEIR THRESHOLDS SIMULTANEOUSLY.
"""
import argparse
import json
import math
import os
import pathlib
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, "/project/scripts/common")
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie3s")

from scan_io import load_scan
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
from rlg_ref import build_pure_rlg_ref, exp_so3

DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}

# Locked G5 analysis parameters
V_MAP_M = 0.5          # FAST-LIO2 map voxel resolution for eta_k
V_XY_GROUND_M = 1.0    # XY column size for ground double-layer thickness
Z_FLOOR_GAP_M = 1.5    # Z gap separating distinct floors (< ~3 m garage floor height)
MIN_DT_REV_S = 15.0    # Minimum time separation for revisit pass
MIN_DS_REV_M = 30.0    # Minimum cumulative path separation (excludes stationary waiting)
ETA_THRESH = 0.15      # Revisit novelty rate threshold
ETA_MIN_DUR_S = 15.0   # Minimum sustained duration for eta_k < 0.15
SPLIT_THRESH_M = 0.10  # Double-layer ground split threshold
RPE_RATIO_THRESH = 1.15


def log_so3(R: np.ndarray) -> np.ndarray:
    tr = float(np.clip(0.5 * (np.trace(R) - 1.0), -1.0, 1.0))
    ang = math.acos(tr)
    if ang < 1e-8:
        return 0.5 * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]], dtype=np.float64)
    s = ang / (2.0 * math.sin(ang))
    return s * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]], dtype=np.float64)


def interp_pose(t_query: float, t_e: np.ndarray, p_e: np.ndarray, R_e: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    if t_query <= t_e[0]:
        return p_e[0], R_e[0]
    if t_query >= t_e[-1]:
        return p_e[-1], R_e[-1]
    j = int(np.searchsorted(t_e, t_query))
    i = j - 1
    dt = t_e[j] - t_e[i]
    if dt <= 1e-9:
        return p_e[i], R_e[i]
    alpha = (t_query - t_e[i]) / dt
    p = (1.0 - alpha) * p_e[i] + alpha * p_e[j]
    w = log_so3(R_e[i].T @ R_e[j])
    R = R_e[i] @ exp_so3(alpha * w)
    return p, R


def extract_grav_level_rot(run_dir: pathlib.Path) -> np.ndarray:
    st_path = run_dir / "states.csv"
    if not st_path.exists():
        return np.eye(3, dtype=np.float64)
    st = load_states_csv_safe(st_path)
    if st is None or len(st) == 0:
        return np.eye(3, dtype=np.float64)
    g_cols = []
    for c in range(0, st.shape[1] - 2):
        blk = st[: min(20, len(st)), c : c + 3]
        norms = np.linalg.norm(blk, axis=1)
        if np.all((norms > 9.0) & (norms < 10.6)) and np.all(np.abs(blk[:, 2]) > 8.5):
            g_cols.append(c)
    if not g_cols:
        return np.eye(3, dtype=np.float64)
    g0 = st[0, g_cols[-1] : g_cols[-1] + 3]
    up0 = -g0 if g0[2] < 0 else g0
    up0 = up0 / np.linalg.norm(up0)
    return align_vec_to_z(up0)


def median_filter_1d(x: np.ndarray, k: int = 3) -> np.ndarray:
    if len(x) < k or k <= 1:
        return x.copy()
    half = k // 2
    out = np.empty_like(x)
    for i in range(len(x)):
        lo = max(0, i - half)
        hi = min(len(x), i + half + 1)
        out[i] = float(np.median(x[lo:hi]))
    return out


def find_sustained_intervals(
    t_arr: np.ndarray,
    mask: np.ndarray,
    min_dur_s: float = ETA_MIN_DUR_S,
) -> List[Tuple[float, float]]:
    intervals: List[Tuple[float, float]] = []
    n = len(t_arr)
    i = 0
    while i < n:
        if not mask[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and mask[j + 1]:
            j += 1
        dur = float(t_arr[j] - t_arr[i])
        if dur >= min_dur_s:
            intervals.append((float(t_arr[i]), float(t_arr[j])))
        i = j + 1
    return intervals


def load_gt_bundle(seq: str, dataset_root: pathlib.Path = DATASET_ROOT) -> dict:
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Disallowed sequence: {seq}")
    sd = dataset_root / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    lt_ns = np.loadtxt(sd / "metadata/lidar_timestamps.txt", dtype=np.int64)
    dR_cal, cal_sha = load_gt_cal("odyssey", seq=seq)
    ds_gt = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p_lvl, axis=0), axis=1))]
    return {
        "seq": seq,
        "seq_dir": sd,
        "gt_t": gt_t,
        "t0": float(gt_t[0]),
        "lt_ns": lt_ns,
        "lt_s": lt_ns * 1e-9,
        "p_lvl": p_lvl,
        "R_lvl": R_lvl,
        "dR_cal": dR_cal,
        "ds_gt": ds_gt,
    }


def compute_revisit_rpe(
    run_dir: pathlib.Path,
    seq: str,
    window_rel_s: Tuple[float, float],
    gt: dict,
    rlg: Optional[dict] = None,
    delta_m: float = 100.0,
) -> dict:
    """Compute 100 m RPE on the revisit segment [t0_rel, t1_rel] using metrics_step1.py convention."""
    tum = run_dir / "trajectory.tum"
    E, G, t_assoc, _ = load_eg(seq, tum, data_dir=gt["seq_dir"].parent, gt_cal="odyssey")
    t_rel = t_assoc - gt["t0"]
    t_start, t_end = window_rel_s
    m = (t_rel >= t_start) & (t_rel <= t_end)
    if int(np.sum(m)) < 20:
        return {
            "window_rel_s": [round(t_start, 2), round(t_end, 2)],
            "n_poses": int(np.sum(m)),
            "dist_m": 0.0,
            "rpe_100m_m": None,
            "n_segs": 0,
            "segs_m": [],
            "rpe_100m_rlg_m": None,
        }

    E_s = np.linalg.inv(E[m][0]) @ E[m]
    G_s = np.linalg.inv(G[m][0]) @ G[m]
    dist_m = float(dist_cum(G_s)[-1])

    if dist_m < delta_m:
        rpe_gt, segs_gt = None, []
    else:
        val, segs = rpe_100m(E_s, G_s, delta=delta_m)
        rpe_gt = round(float(val), 4)
        segs_gt = [round(float(s[4]), 4) for s in segs]

    rpe_rlg = None
    if rlg is not None and dist_m >= delta_m:
        odom = np.loadtxt(tum)
        if odom.ndim == 1:
            odom = odom[None, :]
        gt_t = rlg["gt_t"]
        n_gt = len(gt_t)
        idx = np.clip(np.searchsorted(gt_t, odom[:, 0]), 1, n_gt - 1)
        idx = np.where(np.abs(gt_t[idx - 1] - odom[:, 0]) < np.abs(gt_t[idx] - odom[:, 0]), idx - 1, idx)
        ok = np.abs(gt_t[idx] - odom[:, 0]) < 0.02
        T_ok = odom[ok]
        idx_ok = idx[ok]
        t_rel_r = gt_t[idx_ok] - rlg["t0"]
        mr = (t_rel_r >= t_start) & (t_rel_r <= t_end)
        if int(np.sum(mr)) >= 20:
            T_r = T_ok[mr]
            idx_r = idx_ok[mr]
            R_e = np.einsum("nij,jk->nik", quat_xyzw_to_R(T_r[:, 4:8]), rlg["dR_cal"])
            p_e = T_r[:, 1:4]
            E_r = np.repeat(np.eye(4)[None, :, :], len(T_r), axis=0)
            E_r[:, :3, :3] = R_e
            E_r[:, :3, 3] = p_e
            G_r = np.repeat(np.eye(4)[None, :, :], len(idx_r), axis=0)
            G_r[:, :3, :3] = rlg["R_rlg"][idx_r]
            G_r[:, :3, 3] = rlg["p_lvl"][idx_r]
            E_r = np.linalg.inv(E_r[0]) @ E_r
            G_r = np.linalg.inv(G_r[0]) @ G_r
            if float(dist_cum(G_r)[-1]) >= delta_m:
                v_rlg, _ = rpe_100m(E_r, G_r, delta=delta_m)
                rpe_rlg = round(float(v_rlg), 4)

    return {
        "window_rel_s": [round(t_start, 2), round(t_end, 2)],
        "n_poses": int(np.sum(m)),
        "dist_m": round(dist_m, 2),
        "rpe_100m_m": rpe_gt,
        "n_segs": len(segs_gt),
        "segs_m": segs_gt,
        "rpe_100m_rlg_m": rpe_rlg,
    }


def compute_gt_canonical_revisit_window(
    gt: dict,
    scan_stride: int = 5,
    pt_stride: int = 2,
) -> dict:
    """Compute canonical physical revisit zone (eta_k < 0.15 for >= 15 s) on GT poses + raw scans.

    This ensures IE and C0 are compared on the exact same physical revisit segment even if an
    algorithm suffers severe double-layer map splitting (>0.3 m) that would inflate its own 0.5 m voxel eta_k.
    """
    cache_key = (scan_stride, pt_stride)
    if cache_key in gt.setdefault("_gt_revisit_cache", {}):
        return gt["_gt_revisit_cache"][cache_key]

    sd = gt["seq_dir"]
    lt_ns = gt["lt_ns"]
    lt_s = gt["lt_s"]
    t0 = gt["t0"]
    p_lvl = gt["p_lvl"]
    R_lvl = gt["R_lvl"]
    ds_gt = gt["ds_gt"]

    first_seen: Dict[int, Tuple[float, float]] = {}
    eta_t_list: List[float] = []
    eta_raw_list: List[float] = []

    n = min(len(lt_ns), len(p_lvl))
    for k in range(0, n, scan_stride):
        t_rel = float(lt_s[k]) - t0
        s_k = float(ds_gt[k])
        raw = load_scan(sd, int(lt_ns[k]))
        xyz = raw[::pt_stride, :3].astype(np.float64, copy=False)
        ok = np.all(np.isfinite(xyz), axis=1)
        xyz = xyz[ok]
        if len(xyz) == 0:
            continue
        r2 = xyz[:, 0] ** 2 + xyz[:, 1] ** 2 + xyz[:, 2] ** 2
        xyz = xyz[(r2 >= 4.0) & (r2 <= 900.0)]
        if len(xyz) == 0:
            continue
        pw = (R_lvl[k] @ xyz.T).T + p_lvl[k][None, :]
        vox = np.floor(pw / V_MAP_M).astype(np.int32)
        keys = (
            ((vox[:, 0].astype(np.int64) + 100000) << 40)
            | ((vox[:, 1].astype(np.int64) + 100000) << 20)
            | (vox[:, 2].astype(np.int64) + 100000)
        )
        ukeys = np.unique(keys)
        n_tot = len(ukeys)
        n_old = 0
        for key in ukeys.tolist():
            prev = first_seen.get(key)
            if prev is None:
                first_seen[key] = (t_rel, s_k)
            elif (t_rel - prev[0] >= MIN_DT_REV_S) and (s_k - prev[1] >= MIN_DS_REV_M):
                n_old += 1
        eta_t_list.append(t_rel)
        eta_raw_list.append(1.0 - n_old / max(1, n_tot))

    eta_t = np.array(eta_t_list, dtype=np.float64)
    eta_raw = np.array(eta_raw_list, dtype=np.float64)
    eta_smooth = median_filter_1d(eta_raw, k=5)
    iv_smooth = find_sustained_intervals(eta_t, eta_smooth < ETA_THRESH, min_dur_s=ETA_MIN_DUR_S)
    iv_raw = find_sustained_intervals(eta_t, eta_raw < ETA_THRESH, min_dur_s=ETA_MIN_DUR_S)
    best_iv = max(iv_smooth, key=lambda iv: iv[1] - iv[0]) if iv_smooth else None
    out = {
        "has_gt_eta_revisit": best_iv is not None,
        "window_rel_s": best_iv,
        "intervals_smooth_s": [[round(a, 2), round(b, 2)] for a, b in iv_smooth],
        "intervals_raw_s": [[round(a, 2), round(b, 2)] for a, b in iv_raw],
        "min_eta_raw": round(float(np.min(eta_raw)), 4) if len(eta_raw) else None,
        "min_eta_smooth": round(float(np.min(eta_smooth)), 4) if len(eta_smooth) else None,
    }
    gt["_gt_revisit_cache"][cache_key] = out
    return out


def evaluate_g5_run(
    run_dir: pathlib.Path,
    seq: str,
    gt: Optional[dict] = None,
    rlg: Optional[dict] = None,
    scan_stride: int = 5,
    pt_stride: int = 2,
    fixed_rpe_window_rel_s: Optional[Tuple[float, float]] = None,
) -> dict:
    """Reconstruct GT-aligned map from trajectory.tum + raw scans and compute G5 revisit metrics."""
    run_dir = pathlib.Path(run_dir)
    if gt is None:
        gt = load_gt_bundle(seq)
    sd = gt["seq_dir"]
    gt_rev = compute_gt_canonical_revisit_window(gt, scan_stride=scan_stride, pt_stride=pt_stride)

    tum = np.loadtxt(run_dir / "trajectory.tum")
    if tum.ndim == 1:
        tum = tum[None, :]
    t_e = tum[:, 0]
    p_e = tum[:, 1:4]
    R_e = quat_xyzw_to_R(tum[:, 4:8])

    # Global rigid yaw-4DOF alignment to gravity-leveled GT (exact eval_odyssey.py convention)
    R_level_est = extract_grav_level_rot(run_dir)
    ie, ig = associate(t_e, gt["gt_t"], 0.05)
    p_e_lvl = (R_level_est @ p_e[ie].T).T
    p_g_lvl = gt["p_lvl"][ig]
    R_yaw, t_yaw, yaw_deg = align_yaw_xyz(p_e_lvl, p_g_lvl)
    R_align = R_yaw @ R_level_est
    t_align = t_yaw

    # Cumulative arc length along estimated trajectory
    ds_e = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p_e, axis=0), axis=1))]

    lt_ns = gt["lt_ns"]
    lt_s = gt["lt_s"]
    t0 = gt["t0"]

    # Step 1: Sequentially process scans to compute eta_k (0.5 m map voxels) & collect ground-band points
    first_seen: Dict[Tuple[int, int, int], Tuple[float, float]] = {}
    eta_t_list: List[float] = []
    eta_raw_list: List[float] = []
    scan_old_frac_list: List[float] = []

    ground_pts_list: List[np.ndarray] = []
    ground_t_list: List[np.ndarray] = []
    ground_s_list: List[np.ndarray] = []

    t_e_min, t_e_max = float(t_e[0]), float(t_e[-1])

    for k in range(0, len(lt_ns), scan_stride):
        # Scan midpoint timestamp (raw scan spans [lt_s[k], lt_s[k] + 0.1s])
        t_mid = float(lt_s[k]) + 0.05
        if t_mid < t_e_min or t_mid > t_e_max:
            continue
        t_rel = t_mid - t0
        p_k, R_k = interp_pose(t_mid, t_e, p_e, R_e)
        s_k = float(np.interp(t_mid, t_e, ds_e))

        # Transform from scan body frame directly to GT-aligned world frame
        R_w = R_align @ R_k
        t_w = R_align @ p_k + t_align

        raw = load_scan(sd, int(lt_ns[k]))
        xyz = raw[::pt_stride, :3].astype(np.float64, copy=False)
        ok = np.all(np.isfinite(xyz), axis=1)
        xyz = xyz[ok]
        if len(xyz) == 0:
            continue
        r2 = xyz[:, 0] ** 2 + xyz[:, 1] ** 2 + xyz[:, 2] ** 2
        m_map = (r2 >= 4.0) & (r2 <= 900.0)
        xyz_map = xyz[m_map]
        if len(xyz_map) == 0:
            continue

        pw_map = (R_w @ xyz_map.T).T + t_w[None, :]

        # Map-voxel occupancy for eta_k (0.5 m voxels, FAST-LIO2 map resolution)
        vox = np.floor(pw_map / V_MAP_M).astype(np.int32)
        # Pack (vx, vy, vz) into int64 key for fast unique
        keys = (
            ((vox[:, 0].astype(np.int64) + 100000) << 40)
            | ((vox[:, 1].astype(np.int64) + 100000) << 20)
            | (vox[:, 2].astype(np.int64) + 100000)
        )
        ukeys = np.unique(keys)
        n_tot = len(ukeys)
        n_old = 0
        for key in ukeys.tolist():
            prev = first_seen.get(key)
            if prev is None:
                first_seen[key] = (t_rel, s_k)
            else:
                if (t_rel - prev[0] >= MIN_DT_REV_S) and (s_k - prev[1] >= MIN_DS_REV_M):
                    n_old += 1

        f_old = n_old / max(1, n_tot)
        eta_k = 1.0 - f_old
        eta_t_list.append(t_rel)
        eta_raw_list.append(eta_k)
        scan_old_frac_list.append(f_old)

        # Ground-band points (Ouster mounted ~1.75 m above road -> z_lidar in [-2.5, -0.8] m, r_xy in [2, 15] m)
        rxy2 = xyz_map[:, 0] ** 2 + xyz_map[:, 1] ** 2
        m_gnd = (rxy2 >= 4.0) & (rxy2 <= 225.0) & (xyz_map[:, 2] >= -2.5) & (xyz_map[:, 2] <= -0.8)
        if np.any(m_gnd):
            pg = pw_map[m_gnd]
            ground_pts_list.append(pg.astype(np.float32))
            ground_t_list.append(np.full(len(pg), t_rel, dtype=np.float32))
            ground_s_list.append(np.full(len(pg), s_k, dtype=np.float32))

    eta_t = np.array(eta_t_list, dtype=np.float64)
    eta_raw = np.array(eta_raw_list, dtype=np.float64)
    eta_smooth = median_filter_1d(eta_raw, k=5)

    # Sustained revisit intervals: eta_k < 0.15 for >= 15 s
    eta_intervals_smooth = find_sustained_intervals(eta_t, eta_smooth < ETA_THRESH, min_dur_s=ETA_MIN_DUR_S)
    eta_intervals_raw = find_sustained_intervals(eta_t, eta_raw < ETA_THRESH, min_dur_s=ETA_MIN_DUR_S)

    # Step 2: Double-layer ground split thickness in overlapping ground voxels
    splits_all: List[float] = []
    signed_all: List[float] = []
    combined_p90_all: List[float] = []
    splits_in_canonical: List[float] = []
    signed_in_canonical: List[float] = []
    overlap_new_times: List[float] = []

    # Canonical revisit intervals: prefer GT-pose eta_k < 0.15 (>=15s) so IE and C0 share identical physical revisit span;
    # fall back to run's own eta_k < 0.15 (>=15s) if GT has none.
    canonical_intervals: List[Tuple[float, float]] = []
    if gt_rev["window_rel_s"] is not None:
        canonical_intervals = [tuple(iv) for iv in gt_rev["intervals_smooth_s"]]
    elif eta_intervals_smooth:
        canonical_intervals = list(eta_intervals_smooth)

    if ground_pts_list:
        G_pts = np.concatenate(ground_pts_list, axis=0)
        G_t = np.concatenate(ground_t_list, axis=0)
        G_s = np.concatenate(ground_s_list, axis=0)

        ix = np.floor(G_pts[:, 0] / V_XY_GROUND_M).astype(np.int64)
        iy = np.floor(G_pts[:, 1] / V_XY_GROUND_M).astype(np.int64)
        col_key = ((ix + 100000) << 24) | (iy + 100000)

        order = np.argsort(col_key, kind="mergesort")
        col_sorted = col_key[order]
        pts_sorted = G_pts[order]
        t_sorted = G_t[order]
        s_sorted = G_s[order]

        change_idx = np.flatnonzero(np.diff(col_sorted)) + 1
        starts = np.r_[0, change_idx]
        ends = np.r_[change_idx, len(col_sorted)]

        def in_canonical_intervals(tv: float) -> bool:
            for ta, tb in canonical_intervals:
                if ta <= tv <= tb:
                    return True
            return False

        for st_i, en_i in zip(starts.tolist(), ends.tolist()):
            if en_i - st_i < 30:
                continue
            pts_c = pts_sorted[st_i:en_i]
            t_c = t_sorted[st_i:en_i]
            s_c = s_sorted[st_i:en_i]

            # Split column into distinct floor clusters along Z (gap > Z_FLOOR_GAP_M = 1.5 m)
            z_ord = np.argsort(pts_c[:, 2])
            z_s = pts_c[z_ord, 2]
            gaps = np.flatnonzero(np.diff(z_s) > Z_FLOOR_GAP_M) + 1
            f_starts = np.r_[0, gaps]
            f_ends = np.r_[gaps, len(z_ord)]

            for fs, fe in zip(f_starts.tolist(), f_ends.tolist()):
                if fe - fs < 30:
                    continue
                idx_f = z_ord[fs:fe]
                pf = pts_c[idx_f].astype(np.float64)
                tf = t_c[idx_f].astype(np.float64)
                sf = s_c[idx_f].astype(np.float64)

                # Separate old pass (earliest visit) vs revisit pass (dt >= 15s and ds >= 30m)
                k_min = int(np.argmin(tf))
                t_first = float(tf[k_min])
                s_first = float(sf[k_min])

                m_old = (tf - t_first) <= 10.0
                m_new = ((tf - t_first) >= MIN_DT_REV_S) & ((sf - s_first) >= MIN_DS_REV_M)
                if int(np.sum(m_old)) < 15 or int(np.sum(m_new)) < 15:
                    continue

                p_old = pf[m_old]
                p_new = pf[m_new]

                # Fit local ground plane normal from old pass
                c_old = p_old.mean(axis=0)
                d_old_xyz = p_old - c_old[None, :]
                cov = (d_old_xyz.T @ d_old_xyz) / max(1, len(p_old) - 1)
                eigvals, eigvecs = np.linalg.eigh(cov)
                # eigvals ascending: eigvals[0] is normal variance
                n_v = eigvecs[:, 0]
                if n_v[2] < 0.0:
                    n_v = -n_v
                # Planarity & ground-normal checks
                if n_v[2] < 0.85:
                    continue
                if eigvals[0] > 0.08 ** 2:
                    continue
                if eigvals[1] < 1e-6 or (eigvals[0] / eigvals[1]) > 0.05:
                    continue

                proj_old = (p_old - c_old[None, :]) @ n_v
                proj_new = (p_new - c_old[None, :]) @ n_v
                signed_sep = float(np.median(proj_new) - np.median(proj_old))
                split_abs = abs(signed_sep)
                proj_both = np.concatenate([proj_old, proj_new])
                span_90 = float(np.percentile(proj_both, 95) - np.percentile(proj_both, 5))

                splits_all.append(split_abs)
                signed_all.append(signed_sep)
                combined_p90_all.append(span_90)
                t_new_med = float(np.median(tf[m_new]))
                overlap_new_times.append(t_new_med)
                if in_canonical_intervals(t_new_med):
                    splits_in_canonical.append(split_abs)
                    signed_in_canonical.append(signed_sep)

    # Determine primary revisit window for 100 m RPE (apples-to-apples across methods):
    if gt_rev["window_rel_s"] is not None:
        best_iv = gt_rev["window_rel_s"]
        revisit_source = "gt_canonical_eta_k_lt_0.15_ge_15s"
        has_revisit = True
    elif eta_intervals_smooth:
        best_iv = max(eta_intervals_smooth, key=lambda iv: iv[1] - iv[0])
        revisit_source = "run_eta_k_lt_0.15_ge_15s"
        has_revisit = True
    elif len(overlap_new_times) >= 20:
        t_lo = float(np.percentile(overlap_new_times, 2))
        t_hi = float(np.percentile(overlap_new_times, 98))
        best_iv = (t_lo, t_hi) if (t_hi - t_lo) >= 15.0 else None
        revisit_source = "spatial_overlap_zone" if best_iv else "none"
        has_revisit = best_iv is not None
    else:
        best_iv = None
        revisit_source = "none"
        has_revisit = False

    def summarize_splits(arr_abs: List[float], arr_sgn: List[float]) -> dict:
        if not arr_abs:
            return {
                "n_voxels": 0,
                "median_m": None,
                "mean_m": None,
                "p90_m": None,
                "p95_m": None,
                "max_m": None,
                "signed_median_m": None,
                "frac_gt_0.10m": None,
            }
        a = np.array(arr_abs, dtype=np.float64)
        s = np.array(arr_sgn, dtype=np.float64)
        return {
            "n_voxels": int(len(a)),
            "median_m": round(float(np.median(a)), 4),
            "mean_m": round(float(np.mean(a)), 4),
            "p90_m": round(float(np.percentile(a, 90)), 4),
            "p95_m": round(float(np.percentile(a, 95)), 4),
            "max_m": round(float(np.max(a)), 4),
            "signed_median_m": round(float(np.median(s)), 4),
            "frac_gt_0.10m": round(float(np.mean(a > SPLIT_THRESH_M)), 4),
        }

    split_all_stats = summarize_splits(splits_all, signed_all)
    split_eta_stats = summarize_splits(splits_in_canonical, signed_in_canonical)

    # Primary split metric: inside canonical eta_k revisit zone if available (>= 20 voxels), else all spatial overlap ground voxels
    primary_split = split_eta_stats if split_eta_stats["n_voxels"] >= 20 else split_all_stats
    primary_split_scope = "canonical_eta_k_revisit_zone" if split_eta_stats["n_voxels"] >= 20 else "all_overlap_ground_voxels"

    rpe_win = fixed_rpe_window_rel_s if fixed_rpe_window_rel_s is not None else best_iv
    rpe_res = (
        compute_revisit_rpe(run_dir, seq, rpe_win, gt, rlg=rlg, delta_m=100.0)
        if rpe_win is not None
        else {"window_rel_s": None, "n_poses": 0, "dist_m": 0.0, "rpe_100m_m": None, "n_segs": 0, "segs_m": [], "rpe_100m_rlg_m": None}
    )

    return {
        "run_dir": str(run_dir),
        "seq": seq,
        "params": {
            "v_map_m": V_MAP_M,
            "v_xy_ground_m": V_XY_GROUND_M,
            "z_floor_gap_m": Z_FLOOR_GAP_M,
            "min_dt_rev_s": MIN_DT_REV_S,
            "min_ds_rev_m": MIN_DS_REV_M,
            "eta_thresh": ETA_THRESH,
            "eta_min_dur_s": ETA_MIN_DUR_S,
            "scan_stride": scan_stride,
            "pt_stride": pt_stride,
        },
        "yaw4dof_align_yaw_deg": round(yaw_deg, 4),
        "has_revisit": has_revisit,
        "revisit_source": revisit_source,
        "gt_canonical_eta_k": {
            "has_gt_eta_revisit": gt_rev["has_gt_eta_revisit"],
            "intervals_smooth_s": gt_rev["intervals_smooth_s"],
            "intervals_raw_s": gt_rev["intervals_raw_s"],
            "min_eta_raw": gt_rev["min_eta_raw"],
            "min_eta_smooth": gt_rev["min_eta_smooth"],
        },
        "eta_k_summary": {
            "n_scans_eval": int(len(eta_t)),
            "min_eta_raw": round(float(np.min(eta_raw)), 4) if len(eta_raw) else None,
            "min_eta_smooth": round(float(np.min(eta_smooth)), 4) if len(eta_smooth) else None,
            "frac_eta_raw_lt_0.15": round(float(np.mean(eta_raw < ETA_THRESH)), 4) if len(eta_raw) else None,
            "frac_eta_smooth_lt_0.15": round(float(np.mean(eta_smooth < ETA_THRESH)), 4) if len(eta_smooth) else None,
            "intervals_smooth_s": [[round(a, 2), round(b, 2)] for a, b in eta_intervals_smooth],
            "intervals_raw_s": [[round(a, 2), round(b, 2)] for a, b in eta_intervals_raw],
            "primary_window_rel_s": [round(best_iv[0], 2), round(best_iv[1], 2)] if best_iv else None,
        },
        "primary_split_scope": primary_split_scope,
        "split_thickness_m": primary_split["median_m"],
        "split_thickness_mean_m": primary_split["mean_m"],
        "split_thickness_p90_m": primary_split["p90_m"],
        "split_in_eta_zone": split_eta_stats,
        "split_all_overlap_voxels": split_all_stats,
        "combined_normal_p95_p05_median_m": round(float(np.median(combined_p90_all)), 4) if combined_p90_all else None,
        "revisit_rpe": rpe_res,
    }


def evaluate_g5_group(
    group_dir: pathlib.Path,
    tags: List[str],
    seq: str,
    gt: Optional[dict] = None,
    rlg: Optional[dict] = None,
    scan_stride: int = 5,
    pt_stride: int = 2,
    fixed_rpe_window_rel_s: Optional[Tuple[float, float]] = None,
) -> dict:
    if gt is None:
        gt = load_gt_bundle(seq)
    per_run = {}
    for tag in tags:
        rd = group_dir / tag
        if not (rd / "trajectory.tum").exists():
            continue
        per_run[tag] = evaluate_g5_run(
            rd,
            seq,
            gt=gt,
            rlg=rlg,
            scan_stride=scan_stride,
            pt_stride=pt_stride,
            fixed_rpe_window_rel_s=fixed_rpe_window_rel_s,
        )

    def _mean(vals: List[Optional[float]]) -> Optional[float]:
        ok = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
        return round(float(np.mean(ok)), 4) if ok else None

    runs = list(per_run.values())
    return {
        "group_dir": str(group_dir),
        "seq": seq,
        "n": len(runs),
        "has_revisit": any(r["has_revisit"] for r in runs),
        "split_thickness_median_mean_m": _mean([r["split_thickness_m"] for r in runs]),
        "split_thickness_mean_mean_m": _mean([r["split_thickness_mean_m"] for r in runs]),
        "split_thickness_p90_mean_m": _mean([r["split_thickness_p90_m"] for r in runs]),
        "revisit_rpe_100m_mean_m": _mean([r["revisit_rpe"]["rpe_100m_m"] for r in runs]),
        "revisit_rpe_100m_rlg_mean_m": _mean([r["revisit_rpe"]["rpe_100m_rlg_m"] for r in runs]),
        "n_overlap_voxels_mean": _mean([r["split_all_overlap_voxels"]["n_voxels"] for r in runs]),
        "per_run": per_run,
    }


def judge_g5_gate(
    ie_group_res: dict,
    c0_group_res: dict,
    split_thresh_m: float = SPLIT_THRESH_M,
    rpe_ratio_thresh: float = RPE_RATIO_THRESH,
) -> dict:
    """Apply PRELOCK_IEV2.md G5 double-layer gate: FAIL only if BOTH split > 0.10m AND revisit RPE > 1.15x C0."""
    split_m = ie_group_res.get("split_thickness_median_mean_m")
    ie_rpe = ie_group_res.get("revisit_rpe_100m_mean_m")
    c0_rpe = c0_group_res.get("revisit_rpe_100m_mean_m")

    if not ie_group_res.get("has_revisit"):
        return {
            "applicable": False,
            "pass": True,
            "split_m": split_m,
            "split_exceeded": False,
            "ie_revisit_rpe_m": ie_rpe,
            "c0_revisit_rpe_m": c0_rpe,
            "rpe_ratio": None,
            "rpe_exceeded": False,
            "both_exceeded": False,
            "note": "No revisit zone detected",
        }

    split_exceeded = (split_m is not None) and (split_m > split_thresh_m)
    rpe_ratio = round(ie_rpe / c0_rpe, 4) if (ie_rpe is not None and c0_rpe and c0_rpe > 1e-9) else None
    rpe_exceeded = (rpe_ratio is not None) and (rpe_ratio > rpe_ratio_thresh)
    both_exceeded = bool(split_exceeded and rpe_exceeded)

    return {
        "applicable": True,
        "pass": not both_exceeded,
        "split_m": split_m,
        "split_thresh_m": split_thresh_m,
        "split_exceeded": bool(split_exceeded),
        "ie_revisit_rpe_m": ie_rpe,
        "c0_revisit_rpe_m": c0_rpe,
        "rpe_ratio": rpe_ratio,
        "rpe_ratio_thresh": rpe_ratio_thresh,
        "rpe_exceeded": bool(rpe_exceeded),
        "both_exceeded": both_exceeded,
        "rule": "FAIL only if both split_thickness > 0.10 m AND revisit_rpe_100m > 1.15 x C0",
    }


def main() -> None:
    p = argparse.ArgumentParser(description="G5 revisit double-layer evaluator (PRELOCK_IEV2.md)")
    p.add_argument("--seq", default="ParkingGarage1", choices=sorted(ALLOWED_SEQS))
    p.add_argument("--run-dir", type=pathlib.Path, default=None, help="Single run directory containing trajectory.tum")
    p.add_argument("--group-dir", type=pathlib.Path, default=None, help="Group directory containing rep1,rep2,rep3")
    p.add_argument("--c0-group-dir", type=pathlib.Path, default=None, help="Optional C0 group dir for ratio / gate eval")
    p.add_argument("--tags", default="rep1,rep2,rep3", help="Comma-separated run tags under --group-dir")
    p.add_argument("--scan-stride", type=int, default=5, help="Scan stride (5 = 2 Hz, 1 = 10 Hz)")
    p.add_argument("--pt-stride", type=int, default=2, help="Point stride within each scan")
    p.add_argument("--no-rlg", action="store_true", help="Skip pure RLG revisit RPE diagnostic")
    p.add_argument("--out-json", type=pathlib.Path, default=None)
    args = p.parse_args()

    gt = load_gt_bundle(args.seq)
    rlg = None if args.no_rlg else build_pure_rlg_ref(args.seq)

    if args.run_dir is not None:
        res = evaluate_g5_run(args.run_dir, args.seq, gt=gt, rlg=rlg, scan_stride=args.scan_stride, pt_stride=args.pt_stride)
    elif args.group_dir is not None:
        tags = [t.strip() for t in args.tags.split(",") if t.strip()]
        ie_res = evaluate_g5_group(args.group_dir, tags, args.seq, gt=gt, rlg=rlg, scan_stride=args.scan_stride, pt_stride=args.pt_stride)
        res = {"host": "9950x", "target": ie_res}
        if args.c0_group_dir is not None:
            # Match revisit window from target rep1 if available for apples-to-apples revisit RPE
            c0_res = evaluate_g5_group(args.c0_group_dir, tags, args.seq, gt=gt, rlg=rlg, scan_stride=args.scan_stride, pt_stride=args.pt_stride)
            res["c0"] = c0_res
            res["gate"] = judge_g5_gate(ie_res, c0_res)
    else:
        p.error("Provide either --run-dir or --group-dir")
        return

    txt = json.dumps(res, indent=2, ensure_ascii=False) + "\n"
    if args.out_json is not None:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(txt)
        print(f"Wrote {args.out_json}")
    else:
        print(txt)


if __name__ == "__main__":
    main()
