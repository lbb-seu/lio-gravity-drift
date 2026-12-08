#!/usr/bin/env python3
"""Blind-test per-sequence verdict judge (and dev-set selftest reproducer).

Host: 9950x (container lio-lab, /project).
Template: scripts/ie_v2/judge_ie_v2.py + scripts/final/eval_final.py.

Per-sequence verdict gates (no cross-sequence averaging; any single sequence failure fails overall):
  Baseline per metric:
    - Group A (static start >= 2s) and Group C (default A): same-batch C0.
    - Group B (warm start) and Group C (< 2s static start): min(C0, C0_warm) per metric.
  Gates (IEV2 vs baseline):
    1. tilt_drift_max <= 1.0 deg (Group A: eval.json tilt_drift_max_deg;
       Group B: configurable via --b-tilt-gate: drot_t10 [default, matching G4], tilt_t5, or tilt_full)
    2. 100 m RPE:
       - Group A: <= 1.05 x C0
       - Group B / <2s static start: t >= 5 s slice <= 1.15 x base AND seg0 (0-100m) <= 2.00 x base
    3. XY <= 1.10 x base (Group A: full-span; Group B: t >= 5 s slice)
    4. Z  <= 1.00 x base (Group A: full-span; Group B: t >= 5 s slice)

Report-only (not verdict gates):
  - IEV2_noTheta (plus hypothetical gate audit), IEV2_cold (Group A 1x & Group D Suburb1 3x),
    NEES (eval & raw), w_E_hat trajectory, moving tilt P90 / max|e_W|, 100 m |bend_z|.

Evaluation extrinsics:
  - Odyssey: scripts/odyssey/calib_gt_extrinsic.py --version final; if qualified == false,
    apply experiments/eval-calibration/README.md fallback rule (report only extrinsic-invariant
    4-DoF Z/XY, SE(3) ATE, and raw --gt-cal none official RPE; omit calibrated local attitude metrics).
  - Boreas: VAG-final convention (gt_cal="none", gravity_up.txt).
  - Newer College: official extrinsic (from BLIND-B sequences.json / nc_gt_cal.json, or view-aligned).

Dev-set self-test mode (--selftest-dev):
  - Evaluates outputs/ie_v2/ Beltway1-M (Group A) and PG1 (Group B) read-only,
    reproducing outputs/ie_v2/judge/verdict_summary.md numbers with zero discrepancy.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import pathlib
import sys
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import yaml

os.environ.setdefault("OMP_NUM_THREADS", "4")

REPO = pathlib.Path("/project")
DEFAULT_MATRIX = REPO / "configs/blind/matrix.yaml"
DEFAULT_IN_ROOT = REPO / "outputs/blind"
DEFAULT_OUT_DIR = REPO / "outputs/blind/judge"
DEFAULT_GT_FALLBACK_DIR = pathlib.Path(
    os.environ.get("ODYSSEY_GT_FALLBACK_DIR", "/workspace/work/paper-odyssey/gt_reconstructed")
)

sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie3s")

from eval_odyssey import (  # noqa: E402
    align_vec_to_z,
    align_yaw_xyz,
    associate,
    load_gt_cal,
    quat_xyzw_to_R,
    rot_to_rpy_deg,
    umeyama_se3,
)
from metrics_step1 import dist_cum, rpe_100m  # noqa: E402
import official_metrics_ref as omr  # noqa: E402

DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
RAD2DPH = RAD2DEG * 3600.0
OMEGA_E = 7.2921159e-5


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_prelock_sha(
    prelock_md: Optional[pathlib.Path],
    prelock_sha: Optional[pathlib.Path],
) -> dict:
    if prelock_md is None or prelock_sha is None:
        return {
            "status": "pending_prelock",
            "prelock_md": str(prelock_md) if prelock_md else None,
            "prelock_sha_file": str(prelock_sha) if prelock_sha else None,
            "actual_sha256": None,
            "expected_sha256": None,
            "match": None,
        }
    actual = sha256_file(prelock_md) if prelock_md.exists() else ""
    if prelock_sha.exists():
        lines = [ln.strip() for ln in prelock_sha.read_text().splitlines() if ln.strip()]
        expected = lines[-1].split()[0] if lines else ""
        matched = (actual == expected) and bool(actual)
    else:
        expected = None
        matched = False
    return {
        "status": "verified" if matched else "mismatch",
        "prelock_md": str(prelock_md),
        "prelock_sha_file": str(prelock_sha),
        "actual_sha256": actual,
        "expected_sha256": expected,
        "match": matched,
    }


def load_states_csv_safe(path: pathlib.Path) -> Optional[np.ndarray]:
    if not path.exists():
        return None
    rows = []
    counts: Dict[int, int] = {}
    with open(path, "r") as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) < 30:
                continue
            counts[len(parts)] = counts.get(len(parts), 0) + 1
            rows.append(parts)
    if not counts:
        return None
    modal_n = max(counts, key=counts.get)
    clean = []
    for parts in rows:
        if len(parts) == modal_n:
            try:
                clean.append([float(x) for x in parts])
            except ValueError:
                pass
    return np.array(clean, dtype=np.float64) if clean else None


def extract_grav_traj(run_dir: pathlib.Path) -> Tuple[Optional[np.ndarray], Optional[np.ndarray]]:
    st = load_states_csv_safe(run_dir / "states.csv")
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


def _exp_so3(w: np.ndarray) -> np.ndarray:
    ang2 = float(np.dot(w, w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]], dtype=np.float64)
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def _tilt_err_from_up(u_W: np.ndarray) -> np.ndarray:
    u = u_W / np.linalg.norm(u_W)
    horiz = math.hypot(float(u[0]), float(u[1]))
    if horiz < 1e-12:
        return np.zeros(2, dtype=np.float64)
    ang = math.atan2(horiz, float(u[2]))
    s = ang / horiz
    return np.array([float(u[1]) * s, -float(u[0]) * s], dtype=np.float64)


def load_gt_leveled_generic(
    seq_dir: pathlib.Path,
    gt_fallback_dir: pathlib.Path = DEFAULT_GT_FALLBACK_DIR,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load GT poses and gravity-leveled frames for Odyssey, Boreas views, and Newer College views."""
    lt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    gt_file = seq_dir / "refsys/lidar_poses_ref.txt"
    if not gt_file.exists():
        fb = gt_fallback_dir / f"{seq_dir.name}_lidar_poses_ref.txt"
        if fb.exists():
            gt_file = fb
    if gt_file.exists():
        gt_raw = np.loadtxt(gt_file)
        T_gt = gt_raw.reshape(-1, 3, 4)
        R_gt = T_gt[:, :, :3]
        p_gt = T_gt[:, :, 3]
        n = min(len(lt), len(p_gt))
        ts = lt[:n]
        R_gt = R_gt[:n]
        p_gt = p_gt[:n]
    else:
        # Fallback for Newer College if ground_truth_tum/*.tum is used directly
        tum_cands = sorted(seq_dir.glob("ground_truth_tum/*.tum")) + sorted(seq_dir.glob("refsys/*.tum"))
        if not tum_cands:
            raise FileNotFoundError(f"No GT file found under {seq_dir}")
        arr = np.loadtxt(tum_cands[0])
        if arr.ndim == 1:
            arr = arr[None, :]
        ts = arr[:, 0]
        p_gt = arr[:, 1:4]
        R_gt = quat_xyzw_to_R(arr[:, 4:8])

    g_file = seq_dir / "refsys/gravity_up.txt"
    ref_imu_file = seq_dir / "refsys/imu.txt"
    if g_file.exists():
        g_world_gt = np.loadtxt(g_file).reshape(3)
        R_level_gt = align_vec_to_z(g_world_gt)
    elif ref_imu_file.exists():
        ref_imu = np.loadtxt(ref_imu_file)
        ref_t = ref_imu[:, 0] * 1e-9
        ref_acc = ref_imu[:, 14:17]
        v_gt = np.gradient(p_gt, ts, axis=0)
        a_gt = np.gradient(v_gt, ts, axis=0)
        idx = np.clip(np.searchsorted(ref_t, ts), 0, len(ref_t) - 1)
        g_world_gt = (np.einsum("nij,nj->ni", R_gt, ref_acc[idx]) - a_gt).mean(0)
        R_level_gt = align_vec_to_z(g_world_gt)
    else:
        # Already gravity-leveled (+Z up)
        g_world_gt = np.array([0.0, 0.0, 9.81], dtype=np.float64)
        R_level_gt = np.eye(3, dtype=np.float64)

    p_gt_lvl = (R_level_gt @ p_gt.T).T
    R_gt_lvl = np.einsum("ij,njk->nik", R_level_gt, R_gt)
    return ts, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, g_world_gt


def resolve_extrinsic_for_sequence(
    seq_cfg: dict,
    ds_cfg: dict,
    calib_dir: pathlib.Path,
) -> dict:
    """Resolve evaluation extrinsic dR_cal (v^L = dR_cal @ v^G) per dataset policy."""
    seq = seq_cfg["seq"]
    seq_id = seq_cfg["seq_id"]
    ds_name = seq_cfg["dataset"]
    seq_dir = pathlib.Path(ds_cfg["data_dir"]) / seq
    gt_cal_mode = ds_cfg.get("gt_cal_mode", "none")

    if gt_cal_mode == "odyssey_dev":
        dR_cal, cal_sha = load_gt_cal("odyssey", seq=seq)
        return {
            "gt_cal": "odyssey",
            "qualified": True,
            "dR_cal": dR_cal,
            "cal_sha256": cal_sha,
            "source": "configs/eval/odyssey_gt_cal.json",
        }

    if gt_cal_mode == "odyssey_final":
        cal_json = calib_dir / f"{seq_id}_eval_cal.json"
        if cal_json.exists():
            cal = json.loads(cal_json.read_text())
        else:
            from calib_gt_extrinsic import calibrate_sequence_final  # noqa: E402
            cal = calibrate_sequence_final(seq_dir, seq_name=seq)
            cal_json.parent.mkdir(parents=True, exist_ok=True)
            cal_json.write_text(json.dumps(cal, indent=2, ensure_ascii=False) + "\n")
        cal_sha = sha256_file(cal_json)
        qualified = bool(cal.get("qualified") is True)
        if qualified:
            return {
                "gt_cal": "odyssey_final",
                "qualified": True,
                "dR_cal": np.array(cal["dR_cal"], dtype=np.float64),
                "cal_sha256": cal_sha,
                "cal_report": cal,
                "source": str(cal_json),
            }
        return {
            "gt_cal": "none_fallback",
            "qualified": False,
            "dR_cal": None,
            "cal_sha256": cal_sha,
            "cal_report": cal,
            "failed_gates": cal.get("failed_gates", []),
            "source": str(cal_json),
        }

    if gt_cal_mode == "none":
        return {
            "gt_cal": "none",
            "qualified": True,
            "dR_cal": None,
            "cal_sha256": None,
            "source": "Boreas view (gravity_up.txt, VAG-final convention)",
        }

    if gt_cal_mode == "newer_college_official":
        # Check matrix override first, then BLIND-B sequences.json, else view-aligned (None)
        if seq_cfg.get("dR_cal") is not None:
            dR = np.array(seq_cfg["dR_cal"], dtype=np.float64)
            return {
                "gt_cal": "nc_official",
                "qualified": True,
                "dR_cal": dR,
                "cal_sha256": None,
                "source": "matrix.yaml dR_cal",
            }
        nc_json_p = ds_cfg.get("nc_sequences_json")
        if nc_json_p and pathlib.Path(nc_json_p).exists():
            nc_data = json.loads(pathlib.Path(nc_json_p).read_text())
            nc_sha = sha256_file(pathlib.Path(nc_json_p))
            entry = None
            seqs_obj = nc_data.get("sequences", nc_data)
            if isinstance(seqs_obj, dict):
                entry = seqs_obj.get(seq)
            elif isinstance(seqs_obj, list):
                for item in seqs_obj:
                    if isinstance(item, dict) and item.get("sequence", item.get("seq")) == seq:
                        entry = item
                        break
            if isinstance(entry, dict) and entry.get("dR_cal") is not None:
                return {
                    "gt_cal": "nc_official",
                    "qualified": True,
                    "dR_cal": np.array(entry["dR_cal"], dtype=np.float64),
                    "cal_sha256": nc_sha,
                    "source": str(nc_json_p),
                }
        return {
            "gt_cal": "nc_view",
            "qualified": True,
            "dR_cal": None,
            "cal_sha256": None,
            "source": "Newer College view (official extrinsic applied in view or identity)",
        }

    raise ValueError(f"Unknown gt_cal_mode: {gt_cal_mode}")


def compute_earth_rot_gtW(sd: pathlib.Path, gt_t: np.ndarray, p_lvl: np.ndarray, lat_fallback: float) -> Tuple[Optional[np.ndarray], float]:
    nav_path = sd / "refsys/navsatfix.txt"
    if not nav_path.exists():
        return None, lat_fallback
    nav = np.loadtxt(nav_path)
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


def load_gt_cache_generic(
    seq_cfg: dict,
    ds_cfg: dict,
    ext_info: dict,
    with_rlg: bool = False,
) -> dict:
    seq = seq_cfg["seq"]
    seq_dir = pathlib.Path(ds_cfg["data_dir"]) / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled_generic(seq_dir)
    lt_path = seq_dir / "metadata/lidar_timestamps.txt"
    lt = np.loadtxt(lt_path, dtype=np.int64) * 1e-9 if lt_path.exists() else gt_t

    dt = np.diff(gt_t)
    dp = np.linalg.norm(np.diff(p_lvl, axis=0), axis=1)
    spd = np.zeros(len(gt_t), dtype=np.float64)
    valid_dt = dt > 1e-6
    spd[1:][valid_dt] = dp[valid_dt] / dt[valid_dt]
    spd[0] = spd[1] if len(spd) > 1 else 0.0

    rlg = None
    if with_rlg and seq in ("Beltway1", "ParkingGarage1"):
        from rlg_ref import build_pure_rlg_ref  # noqa: E402
        rlg = build_pure_rlg_ref(seq)

    lat_cfg = float(seq_cfg.get("latitude_deg", 0.0))
    w_E_gtW, lat0 = compute_earth_rot_gtW(seq_dir, gt_t, p_lvl, lat_cfg)

    return {
        "seq": seq,
        "seq_id": seq_cfg["seq_id"],
        "seq_dir": seq_dir,
        "gt_t": gt_t,
        "t0": float(gt_t[0]),
        "lidar_t0": float(lt[0]),
        "lt": lt,
        "p_gt": p_gt,
        "R_gt": R_gt,
        "p_lvl": p_lvl,
        "R_lvl": R_lvl,
        "R_level": R_level,
        "g_w": g_w,
        "R_rlg": rlg["R_rlg"] if rlg is not None else None,
        "rlg": rlg,
        "dR_cal": ext_info["dR_cal"],
        "qualified": bool(ext_info["qualified"]),
        "gt_cal": ext_info["gt_cal"],
        "speed_gt": spd,
        "w_E_gtW": w_E_gtW,
        "lat0_deg": lat0 if lat0 else lat_cfg,
    }


def load_eg_generic(gt: dict, tum_file: pathlib.Path, dR_cal: Optional[np.ndarray]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    lt = gt["lt"]
    n = min(len(lt), len(gt["p_gt"]))
    lt_n = lt[:n]
    R_gt = gt["R_gt"][:n]
    p_gt = gt["p_gt"][:n]

    T = np.loadtxt(tum_file)
    if T.ndim == 1:
        T = T[None, :]
    idx = np.clip(np.searchsorted(lt_n, T[:, 0]), 1, n - 1)
    idx = np.where(np.abs(lt_n[idx - 1] - T[:, 0]) < np.abs(lt_n[idx] - T[:, 0]), idx - 1, idx)
    ok = np.abs(lt_n[idx] - T[:, 0]) < 0.02
    T = T[ok]
    idx = idx[ok]

    def H(R: np.ndarray, p: np.ndarray) -> np.ndarray:
        M = np.eye(4)
        M[:3, :3] = R
        M[:3, 3] = p
        return M

    if dR_cal is not None:
        E = np.array([H(omr.q2R(t[4:8]) @ dR_cal, t[1:4]) for t in T])
    else:
        E = np.array([H(omr.q2R(t[4:8]), t[1:4]) for t in T])
    G = np.array([H(R_gt[i], p_gt[i]) for i in idx])
    E = np.linalg.inv(E[0]) @ E
    G = np.linalg.inv(G[0]) @ G
    return E, G, lt_n[idx]


def eval_run_inmem(run_dir: pathlib.Path, gt: dict) -> dict:
    """Compute eval.json and official_metrics.json metrics matching eval_odyssey.py & eval_final.py."""
    ev_path = run_dir / "eval.json"
    off_path = run_dir / "official_metrics.json"
    if ev_path.exists() and off_path.exists():
        ev = json.loads(ev_path.read_text())
        off = json.loads(off_path.read_text())
        return ev, off

    tum = np.loadtxt(run_dir / "trajectory.tum")
    if tum.ndim == 1:
        tum = tum[None, :]
    est_t = tum[:, 0]
    p_est = tum[:, 1:4]
    R_est = quat_xyzw_to_R(tum[:, 4:8])

    ie, ig = associate(est_t, gt["gt_t"], max_dt=0.06)
    p_e = p_est[ie]
    R_e = R_est[ie]
    dR_cal = gt["dR_cal"]
    R_e_cal = np.einsum("nij,jk->nik", R_e, dR_cal) if dR_cal is not None else R_e
    p_g_lvl = gt["p_lvl"][ig]
    R_g_lvl = gt["R_lvl"][ig]

    R_se3, t_se3 = umeyama_se3(p_e, p_g_lvl)
    err_se3 = (R_se3 @ p_e.T).T + t_se3 - p_g_lvl
    se3_ate_rmse = float(np.sqrt(np.mean(np.sum(err_se3 ** 2, axis=1))))

    t_st, g_st = extract_grav_traj(run_dir)
    if t_st is not None and len(g_st) > 0:
        g0 = g_st[0]
        up_init = -g0 if g0[2] < 0 else g0
        R_level_est = align_vec_to_z(up_init)
    else:
        R_level_est = gt["R_level"]

    p_e_lvl = (R_level_est @ p_e.T).T
    R_e_lvl = np.einsum("ij,njk->nik", R_level_est, R_e_cal)

    R_yaw, t_yaw, _ = align_yaw_xyz(p_e_lvl, p_g_lvl)
    err_4dof = (R_yaw @ p_e_lvl.T).T + t_yaw - p_g_lvl
    z_rmse_4dof = float(np.sqrt(np.mean(err_4dof[:, 2] ** 2)))
    xy_rmse_4dof = float(np.sqrt(np.mean(err_4dof[:, 0] ** 2 + err_4dof[:, 1] ** 2)))

    if gt["qualified"]:
        R_t0 = R_g_lvl[0] @ R_e_lvl[0].T
        R_e_aligned = np.einsum("ij,njk->nik", R_t0, R_e_lvl)
        gb_gt = R_g_lvl[:, 2, :]
        tilt_abs_deg = np.degrees(np.arccos(np.clip(np.sum(gb_gt * R_e_lvl[:, 2, :], axis=1), -1.0, 1.0)))
        tilt_err_deg = np.degrees(np.arccos(np.clip(np.sum(gb_gt * R_e_aligned[:, 2, :], axis=1), -1.0, 1.0)))
        tilt_abs_rms = round(float(np.sqrt(np.mean(tilt_abs_deg ** 2))), 3)
        tilt_drift_max = round(float(tilt_err_deg.max()), 3)
        tilt_drift_rms = round(float(np.sqrt(np.mean(tilt_err_deg ** 2))), 3)
        tilt_drift_end = round(float(tilt_err_deg[-1]), 3)
    else:
        tilt_abs_rms = None
        tilt_drift_max = None
        tilt_drift_rms = None
        tilt_drift_end = None

    ev = {
        "n_assoc": int(len(ie)),
        "n_gt": int(len(gt["gt_t"])),
        "coverage_pct": round(100.0 * len(ie) / len(gt["gt_t"]), 1),
        "se3_ate_rmse_m": round(se3_ate_rmse, 3),
        "yaw4dof_xy_rmse_m": round(xy_rmse_4dof, 3),
        "yaw4dof_z_rmse_m": round(z_rmse_4dof, 3),
        "tilt_abs_rms_deg": tilt_abs_rms,
        "tilt_drift_rms_deg": tilt_drift_rms,
        "tilt_drift_max_deg": tilt_drift_max,
        "tilt_drift_end_deg": tilt_drift_end,
    }

    E, G, _ = load_eg_generic(gt, run_dir / "trajectory.tum", dR_cal=dR_cal)
    rpe_val, _ = rpe_100m(E, G, delta=100.0)
    off = {
        "n_assoc": int(len(E)),
        "origin_aligned_ape_m": round(float(omr.ape(E, G)), 4),
        "rpe_100m_m": round(float(rpe_val), 4),
        "kitti_pct": round(float(omr.kitti(E, G)), 4),
    }
    return ev, off


def _compute_100m_bend_z_from_eg(
    E_s: np.ndarray,
    G_s: np.ndarray,
    R_g_lvl_s: np.ndarray,
    t_rel_s: np.ndarray,
    delta: float = 100.0,
) -> dict:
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
        segs.append({
            "seg": len(segs),
            "bend_z_m": round(float(err_lvl[2]), 4),
            "abs_bend_z_m": round(abs(float(err_lvl[2])), 4),
        })
        i = j
    abs_vals = [s["abs_bend_z_m"] for s in segs]
    return {
        "n_segs": len(segs),
        "max_abs_bend_z_m": round(float(np.max(abs_vals)), 4) if abs_vals else None,
        "seg2_bend_z_m": segs[2]["bend_z_m"] if len(segs) > 2 else None,
    }


def compute_rpe_t5_and_bend_metrics(run_dir: pathlib.Path, gt: dict, t_init_s: float = 5.0) -> dict:
    tum = run_dir / "trajectory.tum"
    dR_cal = gt["dR_cal"]
    E, G, t_assoc = load_eg_generic(gt, tum, dR_cal=dR_cal)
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
        val_t5, seg0_t5 = float("nan"), float("nan")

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
        up_cut = -g_cut if g_cut[2] < 0 else g_cut
        R_level_est = align_vec_to_z(up_cut / np.linalg.norm(up_cut))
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

    # t >= 5s tilt drift (only when extrinsic is qualified)
    tilt_t5_max = None
    bend_max_abs = None
    pg1_seg2_rlg = None
    pg1_seg2_gt = None
    if gt["qualified"]:
        if np.sum(m_a) >= 20:
            R_e_sub = quat_xyzw_to_R(odom[ie[m_a], 4:8])
            if dR_cal is not None:
                R_e_sub = np.einsum("nij,jk->nik", R_e_sub, dR_cal)
            R_e_t5_lvl = np.einsum("ij,njk->nik", R_level_est, R_e_sub)
            R_g_t5_lvl = gt["R_lvl"][ig[m_a]]
            R_t5 = R_g_t5_lvl[0] @ R_e_t5_lvl[0].T
            R_e_t5_al = np.einsum("ij,njk->nik", R_t5, R_e_t5_lvl)
            tilt_t5 = np.degrees(np.arccos(np.clip(np.sum(R_g_t5_lvl[:, 2, :] * R_e_t5_al[:, 2, :], axis=1), -1.0, 1.0)))
            tilt_t5_max = round(float(tilt_t5.max()), 3)

        # 100 m |bend_z|
        gt_t = gt["gt_t"]
        idx_b = np.clip(np.searchsorted(gt_t, odom[:, 0]), 1, len(gt_t) - 1)
        idx_b = np.where(np.abs(gt_t[idx_b - 1] - odom[:, 0]) < np.abs(gt_t[idx_b] - odom[:, 0]), idx_b - 1, idx_b)
        ok_b = np.abs(gt_t[idx_b] - odom[:, 0]) < 0.02
        T_b = odom[ok_b]
        ig_b = idx_b[ok_b]
        if gt["seq"] == "ParkingGarage1":
            mb = gt_t[ig_b] >= t_cut
            T_b, ig_b = T_b[mb], ig_b[mb]

        def _to_se3(R_arr: np.ndarray, p_arr: np.ndarray) -> np.ndarray:
            H = np.repeat(np.eye(4)[None, :, :], len(p_arr), axis=0)
            H[:, :3, :3] = R_arr
            H[:, :3, 3] = p_arr
            return H

        if len(T_b) >= 20:
            R_e_b = quat_xyzw_to_R(T_b[:, 4:8])
            if dR_cal is not None:
                R_e_b = np.einsum("nij,jk->nik", R_e_b, dR_cal)
            E_b = _to_se3(R_e_b, T_b[:, 1:4])
            G_gt_b = _to_se3(gt["R_lvl"][ig_b], gt["p_lvl"][ig_b])
            t_rel_b = gt_t[ig_b] - gt["t0"]
            bend_gt = _compute_100m_bend_z_from_eg(E_b, G_gt_b, gt["R_lvl"][ig_b], t_rel_b)
            bend_max_abs = bend_gt["max_abs_bend_z_m"]
            if gt["R_rlg"] is not None:
                G_rlg_b = _to_se3(gt["R_rlg"][ig_b], gt["p_lvl"][ig_b])
                bend_rlg = _compute_100m_bend_z_from_eg(E_b, G_rlg_b, gt["R_rlg"][ig_b], t_rel_b)
                if gt["seq"] == "ParkingGarage1":
                    bend_max_abs = bend_rlg["max_abs_bend_z_m"]
                    pg1_seg2_rlg = bend_rlg["seg2_bend_z_m"]
                    pg1_seg2_gt = bend_gt["seg2_bend_z_m"]

    return {
        "rpe_100m_full_calc_m": round(val_full, 4),
        "rpe_seg0_full_m": round(seg0_full, 4),
        "yaw4dof_z_t5_rmse_m": round(z_t5, 4),
        "yaw4dof_xy_t5_rmse_m": round(xy_t5, 4),
        "rpe_100m_t5_m": round(val_t5, 4),
        "rpe_seg0_t5_m": round(seg0_t5, 4),
        "tilt_drift_max_t5_deg": tilt_t5_max,
        "bend_z_max_abs_m": bend_max_abs,
        "pg1_seg2_bend_z_rlg_m": pg1_seg2_rlg,
        "pg1_seg2_bend_z_gt_m": pg1_seg2_gt,
    }


def compute_odom_tilt_metrics(run_dir: pathlib.Path, gt: dict) -> dict:
    if not gt["qualified"]:
        return {
            "moving_tilt_p90_deg": None,
            "moving_tilt_max_deg": None,
            "moving_tilt_rlg_p90_deg": None,
            "moving_tilt_rlg_max_deg": None,
        }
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
    up0 = -g0 if g0[2] < 0 else g0
    R_level_est = align_vec_to_z(up0 / np.linalg.norm(up0))

    for k, (i_e, i_g) in enumerate(zip(ie, ig)):
        R_e_c = (R_e[i_e] @ dR_cal) if dR_cal is not None else R_e[i_e]
        R_e_lvl = R_level_est @ R_e_c
        gb_est = R_e_lvl[2, :]
        c_gt = float(np.clip(np.dot(gb_est, R_lvl[i_g, 2, :]), -1.0, 1.0))
        tilt_gt[k] = math.degrees(math.acos(c_gt))
        if R_rlg is not None:
            c_rlg = float(np.clip(np.dot(gb_est, R_rlg[i_g, 2, :]), -1.0, 1.0))
            tilt_rlg[k] = math.degrees(math.acos(c_rlg))
        t_rel[k] = float(gt["gt_t"][i_g] - gt["t0"])
        spd[k] = float(gt["speed_gt"][i_g])

    mask = (spd >= 0.5) & (t_rel >= 10.0)
    if gt["seq"] == "Beltway1":
        mask &= ~((t_rel >= 42.9) & (t_rel <= 44.9))

    return {
        "moving_tilt_p90_deg": round(float(np.percentile(tilt_gt[mask], 90)), 4) if np.any(mask) else None,
        "moving_tilt_max_deg": round(float(np.max(tilt_gt[mask])), 4) if np.any(mask) else None,
        "moving_tilt_rlg_p90_deg": round(float(np.percentile(tilt_rlg[mask], 90)), 4) if (R_rlg is not None and np.any(mask)) else None,
        "moving_tilt_rlg_max_deg": round(float(np.max(tilt_rlg[mask])), 4) if (R_rlg is not None and np.any(mask)) else None,
    }


def _find_wE_columns(header: List[str]) -> Optional[Tuple[str, str]]:
    hset = set(header)
    for cx, cy in [("w_Ex", "w_Ey"), ("w_E_x", "w_E_y"), ("we_x", "we_y"), ("wE_x", "wE_y"), ("w_e_x", "w_e_y")]:
        if cx in hset and cy in hset:
            return cx, cy
    return None


def compute_ie_diag_metrics(run_dir: pathlib.Path, gt: dict) -> dict:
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

    if gt["qualified"]:
        for i_e, i_g in zip(ie, ig):
            t_rel = float(gt["gt_t"][i_g] - gt["t0"])
            if gt["seq"] == "Beltway1" and (42.9 <= t_rel <= 44.9):
                continue
            spd = float(gt["speed_gt"][i_g])
            if spd < 0.5 or t_rel < 30.0:
                continue

            r = rows[i_e]
            q = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])]], dtype=np.float64)
            R_est = quat_xyzw_to_R(q)[0]
            R_est_cal = (R_est @ dR_cal) if dR_cal is not None else R_est
            ew_gt = _tilt_err_from_up(R_est_cal @ R_lvl[i_g, 2, :])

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
            S_eval = P_th + r_eval_floor * np.eye(2) + R2 @ W_body @ R2.T
            S_raw = P_th + 1e-18 * np.eye(2)

            nees_eval_gt.append(0.5 * float(ew_gt @ np.linalg.solve(S_eval, ew_gt)))
            nees_raw_gt.append(0.5 * float(ew_gt @ np.linalg.solve(S_raw, ew_gt)))
            if R_rlg is not None:
                ew_rlg = _tilt_err_from_up(R_est_cal @ R_rlg[i_g, 2, :])
                nees_eval_rlg.append(0.5 * float(ew_rlg @ np.linalg.solve(S_eval, ew_rlg)))
                nees_raw_rlg.append(0.5 * float(ew_rlg @ np.linalg.solve(S_raw, ew_rlg)))

    wE_cols = _find_wE_columns(header)
    wE_report: Dict[str, Any] = {"has_wE_columns": False}
    if wE_cols is not None:
        cx, cy = wE_cols
        wE_est_rads = np.array([[float(r[cx]), float(r[cy])] for r in rows], dtype=np.float64)
        wE_dph = wE_est_rads * RAD2DPH
        wE_norm_dph = np.linalg.norm(wE_dph, axis=1)
        wE_horiz_true_norm = OMEGA_E * math.cos(gt["lat0_deg"] * DEG2RAD) * RAD2DPH

        err_end = None
        if gt["qualified"] and gt["w_E_gtW"] is not None:
            q_all = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])] for r in rows], dtype=np.float64)
            R_all = quat_xyzw_to_R(q_all)
            ref_R = R_rlg if R_rlg is not None else R_lvl
            wE_true_W_dph = np.full((len(rows), 2), np.nan)
            for i_e, i_g in zip(ie, ig):
                R_est_cal = (R_all[i_e] @ dR_cal) if dR_cal is not None else R_all[i_e]
                R_WG = R_est_cal @ ref_R[i_g].T
                yaw_WG = math.atan2(float(R_WG[1, 0]), float(R_WG[0, 0]))
                Rz = _exp_so3(np.array([0.0, 0.0, yaw_WG]))
                wE_true_W_dph[i_e] = (Rz @ gt["w_E_gtW"])[:2] * RAD2DPH
            wt_end = wE_true_W_dph[-1]
            if np.all(np.isfinite(wt_end)):
                err_end = float(np.linalg.norm(wE_dph[-1] - wt_end))

        wE_report = {
            "has_wE_columns": True,
            "columns": list(wE_cols),
            "omega_E_horiz_true_dph": round(wE_horiz_true_norm, 3),
            "final_wE_dph": [round(float(wE_dph[-1, 0]), 3), round(float(wE_dph[-1, 1]), 3)],
            "final_wE_norm_dph": round(float(wE_norm_dph[-1]), 3),
            "final_wE_norm_diff_dph": round(abs(float(wE_norm_dph[-1]) - wE_horiz_true_norm), 3),
            "final_wE_err_dph": round(err_end, 3) if err_end is not None else None,
            "max_wE_norm_dph": round(float(np.max(wE_norm_dph)), 3),
        }

    return {
        "nees_median": round(float(np.median(nees_eval_gt)), 4) if nees_eval_gt else None,
        "nees_mean": round(float(np.mean(nees_eval_gt)), 4) if nees_eval_gt else None,
        "nees_raw_median": round(float(np.median(nees_raw_gt)), 4) if nees_raw_gt else None,
        "nees_raw_mean": round(float(np.mean(nees_raw_gt)), 4) if nees_raw_gt else None,
        "nees_rlg_median": round(float(np.median(nees_eval_rlg)), 4) if nees_eval_rlg else None,
        "nees_rlg_mean": round(float(np.mean(nees_eval_rlg)), 4) if nees_eval_rlg else None,
        "nees_rlg_raw_median": round(float(np.median(nees_raw_rlg)), 4) if nees_raw_rlg else None,
        "nees_n": int(len(nees_eval_gt)),
        "wE_report": wE_report,
    }


def compute_drot_max_after_10s(run_dir: pathlib.Path, gt: dict) -> Optional[float]:
    st = load_states_csv_safe(run_dir / "states.csv")
    if st is None or len(st) == 0 or st.shape[1] < 110:
        return None
    t_st = st[:, 1]
    v_st = np.interp(t_st, gt["gt_t"], gt["speed_gt"])
    in_gt = (t_st >= gt["gt_t"][0] - 0.06) & (t_st <= gt["gt_t"][-1] + 0.06)
    moving = (v_st >= 0.5) & in_gt
    t_rel = t_st - t_st[0]
    mask = moving & (t_rel >= 10.0)
    drot_deg = np.degrees(np.linalg.norm(st[:, -3:], axis=1))
    return round(float(drot_deg[mask].max()), 6) if np.any(mask) else None


def load_run_record(run_dir: pathlib.Path, tag: str, mode: str, gt: dict) -> dict:
    ev, off = eval_run_inmem(run_dir, gt)
    rec = {
        "tag": tag,
        "mode": mode,
        "seq": gt["seq"],
        "seq_id": gt["seq_id"],
        "out_dir": str(run_dir),
        "yaw4dof_z_rmse_m": float(ev["yaw4dof_z_rmse_m"]),
        "yaw4dof_xy_rmse_m": float(ev["yaw4dof_xy_rmse_m"]),
        "se3_ate_rmse_m": float(ev["se3_ate_rmse_m"]),
        "tilt_drift_max_deg": float(ev["tilt_drift_max_deg"]) if (gt["qualified"] and ev.get("tilt_drift_max_deg") is not None) else None,
        "tilt_abs_rms_deg": float(ev["tilt_abs_rms_deg"]) if (gt["qualified"] and ev.get("tilt_abs_rms_deg") is not None) else None,
        "rpe_100m_m": float(off["rpe_100m_m"]),
        "drot_max_after_10s_deg": compute_drot_max_after_10s(run_dir, gt) if gt["qualified"] else None,
        "coverage_pct": float(ev["coverage_pct"]),
    }
    rec.update(compute_rpe_t5_and_bend_metrics(run_dir, gt))
    rec.update(compute_odom_tilt_metrics(run_dir, gt))
    if (run_dir / "ie_diag.csv").exists():
        rec.update(compute_ie_diag_metrics(run_dir, gt))
    return rec


def mean_of(recs: List[dict], key: str) -> Optional[float]:
    vals = [float(r[key]) for r in recs if r.get(key) is not None and math.isfinite(float(r[key]))]
    return round(float(np.mean(vals)), 5) if vals else None


def max_of(recs: List[dict], key: str) -> Optional[float]:
    vals = [float(r[key]) for r in recs if r.get(key) is not None and math.isfinite(float(r[key]))]
    return round(float(np.max(vals)), 5) if vals else None


def summarize_recs(recs: List[dict], seq_id: str, seq: str, mode: str) -> dict:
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
    wE_true = next(
        (r["wE_report"]["omega_E_horiz_true_dph"] for r in recs
         if isinstance(r.get("wE_report"), dict) and r["wE_report"].get("omega_E_horiz_true_dph") is not None),
        None,
    )
    return {
        "n": len(recs),
        "seq_id": seq_id,
        "seq": seq,
        "mode": mode,
        "yaw4dof_z_rmse_m": mean_of(recs, "yaw4dof_z_rmse_m"),
        "yaw4dof_xy_rmse_m": mean_of(recs, "yaw4dof_xy_rmse_m"),
        "se3_ate_rmse_m": mean_of(recs, "se3_ate_rmse_m"),
        "rpe_100m_m": mean_of(recs, "rpe_100m_m"),
        "rpe_seg0_full_m": mean_of(recs, "rpe_seg0_full_m"),
        "yaw4dof_z_t5_rmse_m": mean_of(recs, "yaw4dof_z_t5_rmse_m"),
        "yaw4dof_xy_t5_rmse_m": mean_of(recs, "yaw4dof_xy_t5_rmse_m"),
        "rpe_100m_t5_m": mean_of(recs, "rpe_100m_t5_m"),
        "rpe_seg0_t5_m": mean_of(recs, "rpe_seg0_t5_m"),
        "tilt_drift_max_deg_mean": mean_of(recs, "tilt_drift_max_deg"),
        "tilt_drift_max_deg_max": max_of(recs, "tilt_drift_max_deg"),
        "tilt_drift_max_t5_deg_mean": mean_of(recs, "tilt_drift_max_t5_deg"),
        "tilt_abs_rms_deg_mean": mean_of(recs, "tilt_abs_rms_deg"),
        "moving_tilt_p90_deg": mean_of(recs, "moving_tilt_p90_deg"),
        "moving_tilt_max_deg": mean_of(recs, "moving_tilt_max_deg"),
        "moving_tilt_rlg_p90_deg": mean_of(recs, "moving_tilt_rlg_p90_deg"),
        "moving_tilt_rlg_max_deg": mean_of(recs, "moving_tilt_rlg_max_deg"),
        "drot_max_after_10s_deg_max": max_of(recs, "drot_max_after_10s_deg"),
        "nees_median_mean": mean_of(recs, "nees_median"),
        "nees_mean_mean": mean_of(recs, "nees_mean"),
        "nees_raw_median_mean": mean_of(recs, "nees_raw_median"),
        "nees_raw_mean_mean": mean_of(recs, "nees_raw_mean"),
        "nees_rlg_median_mean": mean_of(recs, "nees_rlg_median"),
        "nees_rlg_mean_mean": mean_of(recs, "nees_rlg_mean"),
        "nees_rlg_raw_median_mean": mean_of(recs, "nees_rlg_raw_median"),
        "bend_z_max_abs_m_mean": mean_of(recs, "bend_z_max_abs_m"),
        "pg1_seg2_bend_z_rlg_m_mean": mean_of(recs, "pg1_seg2_bend_z_rlg_m"),
        "pg1_seg2_bend_z_gt_m_mean": mean_of(recs, "pg1_seg2_bend_z_gt_m"),
        "wE_horiz_true_dph": wE_true,
        "wE_final_norm_dph_mean": round(float(np.mean(wE_norms)), 3) if wE_norms else None,
        "wE_final_err_dph_mean": round(float(np.mean(wE_errs)), 3) if wE_errs else None,
    }


def select_conservative_baseline(seq_summaries: Dict[str, dict], eval_protocol: str) -> dict:
    """For warm-start (protocol B), pick min(C0, C0_warm) per metric; otherwise C0."""
    c0 = seq_summaries["C0"]
    c0_w = seq_summaries.get("C0_warm") if eval_protocol == "B" else None

    keys = (
        ("yaw4dof_z_t5_rmse_m", "yaw4dof_xy_t5_rmse_m", "rpe_100m_t5_m", "rpe_seg0_t5_m")
        if eval_protocol == "B"
        else ("yaw4dof_z_rmse_m", "yaw4dof_xy_rmse_m", "rpe_100m_m")
    )
    metrics = {}
    for k in keys:
        vc = c0.get(k)
        vw = c0_w.get(k) if c0_w is not None else None
        if vw is not None and (vc is None or vw < vc):
            metrics[k] = {"value": vw, "source": "C0_warm", "c0": vc, "c0_warm": vw}
        else:
            metrics[k] = {"value": vc, "source": "C0", "c0": vc, "c0_warm": vw}
    return {"has_c0_warm": c0_w is not None, "metrics": metrics}


def evaluate_sequence_gates(
    seq_cfg: dict,
    seq_summaries: Dict[str, dict],
    ext_info: dict,
    candidate_mode: str = "IEV2",
    b_tilt_gate: str = "drot_t10",
) -> Tuple[List[dict], dict]:
    """Evaluate the 4 per-sequence blind verdict gates for candidate_mode (IEV2 or diagnostic noTheta)."""
    seq_id = seq_cfg["seq_id"]
    group = seq_cfg["group"]
    proto = seq_cfg["eval_protocol"]
    qualified = bool(ext_info["qualified"])
    cand = seq_summaries[candidate_mode]
    base_info = select_conservative_baseline(seq_summaries, proto)
    bm = base_info["metrics"]

    gates: List[dict] = []

    def add_gate(gid: str, desc: str, measured: str, threshold: str, passed: Optional[bool], source: str):
        gates.append({
            "seq_id": seq_id,
            "group": group,
            "protocol": proto,
            "id": gid,
            "desc": desc,
            "measured": measured,
            "threshold": threshold,
            "pass": passed,
            "source": source,
        })

    # Gate 1: tilt <= 1.0 deg (skipped if Odyssey extrinsic failed qualification)
    if not qualified:
        add_gate(
            f"{seq_id}_tilt",
            f"{seq_id} {candidate_mode} tilt_drift_max <= 1.0 deg",
            "SKIP_FALLBACK (extrinsic unqualified)",
            "<= 1.0000 deg",
            None,
            ext_info["source"],
        )
    elif proto == "B":
        if b_tilt_gate == "drot_t10":
            val = cand.get("drot_max_after_10s_deg_max")
            label = "max||Δrot||(t>=10s)"
        elif b_tilt_gate == "tilt_t5":
            val = cand.get("tilt_drift_max_t5_deg_mean")
            label = "tilt_drift_max(t>=5s)"
        else:
            val = cand.get("tilt_drift_max_deg_mean")
            label = "tilt_drift_max"
        ok = (val is not None and val <= 1.0)
        add_gate(
            f"{seq_id}_tilt",
            f"{seq_id} (B) {candidate_mode} {label} <= 1.0 deg",
            f"{val:.4f} deg" if val is not None else "MISSING",
            "<= 1.0000 deg",
            ok,
            f"{seq_id}/{candidate_mode}/",
        )
    else:
        val = cand.get("tilt_drift_max_deg_mean")
        ok = (val is not None and val <= 1.0)
        add_gate(
            f"{seq_id}_tilt",
            f"{seq_id} (A) {candidate_mode} tilt_drift_max <= 1.0 deg",
            f"{val:.4f} deg" if val is not None else "MISSING",
            "<= 1.0000 deg",
            ok,
            f"{seq_id}/{candidate_mode}/",
        )

    # Gate 2: 100 m RPE
    if proto == "B":
        b_rpe = bm["rpe_100m_t5_m"]["value"]
        b_rpe_src = bm["rpe_100m_t5_m"]["source"]
        v_rpe = cand["rpe_100m_t5_m"]
        add_gate(
            f"{seq_id}_RPE_t5",
            f"{seq_id} (B, t>=5s) {candidate_mode} 100m RPE <= 1.15 x {b_rpe_src}",
            f"{v_rpe:.4f} m ({v_rpe / b_rpe:.4f}x)",
            f"<= {1.15 * b_rpe:.4f} m (1.15x)",
            v_rpe <= 1.15 * b_rpe,
            f"{seq_id}/{{{candidate_mode},{b_rpe_src}}}/",
        )
        b_seg0 = bm["rpe_seg0_t5_m"]["value"]
        b_seg0_src = bm["rpe_seg0_t5_m"]["source"]
        v_seg0 = cand["rpe_seg0_t5_m"]
        add_gate(
            f"{seq_id}_RPE_seg0_t5",
            f"{seq_id} (B, t>=5s) {candidate_mode} 首段 0-100m RPE <= 2.00 x {b_seg0_src}",
            f"{v_seg0:.4f} m ({v_seg0 / b_seg0:.4f}x)",
            f"<= {2.0 * b_seg0:.4f} m (2.00x)",
            v_seg0 <= 2.0 * b_seg0,
            f"{seq_id}/{{{candidate_mode},{b_seg0_src}}}/",
        )
        # Gate 3: XY (t>=5s)
        b_xy = bm["yaw4dof_xy_t5_rmse_m"]["value"]
        b_xy_src = bm["yaw4dof_xy_t5_rmse_m"]["source"]
        v_xy = cand["yaw4dof_xy_t5_rmse_m"]
        add_gate(
            f"{seq_id}_XY_t5",
            f"{seq_id} (B, t>=5s) {candidate_mode} XY <= 1.10 x {b_xy_src}",
            f"{v_xy:.4f} m ({v_xy / b_xy:.4f}x)",
            f"<= {1.10 * b_xy:.4f} m (1.10x)",
            v_xy <= 1.10 * b_xy,
            f"{seq_id}/{{{candidate_mode},{b_xy_src}}}/",
        )
        # Gate 4: Z (t>=5s)
        b_z = bm["yaw4dof_z_t5_rmse_m"]["value"]
        b_z_src = bm["yaw4dof_z_t5_rmse_m"]["source"]
        v_z = cand["yaw4dof_z_t5_rmse_m"]
        add_gate(
            f"{seq_id}_Z_t5",
            f"{seq_id} (B, t>=5s) {candidate_mode} Z <= 1.00 x {b_z_src}",
            f"{v_z:.4f} m ({v_z / b_z:.4f}x)",
            f"<= {1.00 * b_z:.4f} m (1.00x)",
            v_z <= 1.00 * b_z,
            f"{seq_id}/{{{candidate_mode},{b_z_src}}}/",
        )
    else:
        b_rpe = bm["rpe_100m_m"]["value"]
        v_rpe = cand["rpe_100m_m"]
        add_gate(
            f"{seq_id}_RPE",
            f"{seq_id} (A) {candidate_mode} 100m RPE <= 1.05 x C0",
            f"{v_rpe:.4f} m ({v_rpe / b_rpe:.4f}x)",
            f"<= {1.05 * b_rpe:.4f} m (1.05x)",
            v_rpe <= 1.05 * b_rpe,
            f"{seq_id}/{{{candidate_mode},C0}}/",
        )
        b_xy = bm["yaw4dof_xy_rmse_m"]["value"]
        v_xy = cand["yaw4dof_xy_rmse_m"]
        add_gate(
            f"{seq_id}_XY",
            f"{seq_id} (A) {candidate_mode} XY <= 1.10 x C0",
            f"{v_xy:.4f} m ({v_xy / b_xy:.4f}x)",
            f"<= {1.10 * b_xy:.4f} m (1.10x)",
            v_xy <= 1.10 * b_xy,
            f"{seq_id}/{{{candidate_mode},C0}}/",
        )
        b_z = bm["yaw4dof_z_rmse_m"]["value"]
        v_z = cand["yaw4dof_z_rmse_m"]
        add_gate(
            f"{seq_id}_Z",
            f"{seq_id} (A) {candidate_mode} Z <= 1.00 x C0",
            f"{v_z:.4f} m ({v_z / b_z:.4f}x)",
            f"<= {1.00 * b_z:.4f} m (1.00x)",
            v_z <= 1.00 * b_z,
            f"{seq_id}/{{{candidate_mode},C0}}/",
        )

    return gates, base_info


def build_dev_selftest_spec(in_root: pathlib.Path) -> dict:
    """Dev-set selftest spec mapping outputs/ie_v2/ Beltway1-M (A) and PG1 (B)."""
    return {
        "version": "dev_selftest_iev2",
        "host": "9950x",
        "in_root": str(in_root),
        "prelock": {
            "md_path": str(REPO / "experiments/ieskf-redesign/prelock/PRELOCK_IEV2.md"),
            "sha_path": str(REPO / "experiments/ieskf-redesign/prelock/PRELOCK_IEV2.sha256"),
        },
        "datasets": {
            "odyssey": {
                "data_dir": "/mnt/sata/datasets/odyssey",
                "gt_cal_mode": "odyssey_dev",
            }
        },
        "sequences": [
            {
                "seq_id": "Beltway1_M",
                "seq": "Beltway1",
                "group": "A",
                "dataset": "odyssey",
                "latitude_deg": 49.24,
                "eval_protocol": "A",
                "mode_dirs": {
                    "C0": ("C0_ie_M", ["rep1", "rep2", "rep3"]),
                    "IEV2": ("IEV2_M", ["rep1", "rep2", "rep3"]),
                    "IEV2_noTheta": ("IEV2_noTheta_M", ["rep1", "rep2", "rep3"]),
                    "IEV2_cold": ("IEV2_cold_M", ["rep1", "rep2", "rep3"]),
                },
            },
            {
                "seq_id": "ParkingGarage1",
                "seq": "ParkingGarage1",
                "group": "B",
                "dataset": "odyssey",
                "latitude_deg": 49.2333,
                "eval_protocol": "B",
                "mode_dirs": {
                    "C0": ("C0_ie_PG", ["rep1", "rep2", "rep3"]),
                    "C0_warm": ("C0_ie_warm_PG", ["rep1", "rep2", "rep3"]),
                    "IEV2": ("IEV2_PG", ["rep1", "rep2", "rep3"]),
                    "IEV2_noTheta": ("IEV2_noTheta_PG", ["rep1", "rep2", "rep3"]),
                    "IEV2_cold": ("IEV2_cold_PG", ["rep1", "rep2", "rep3"]),
                },
            },
        ],
    }


def main() -> None:
    p = argparse.ArgumentParser(description="Blind-test per-sequence verdict judge")
    p.add_argument("--matrix", type=pathlib.Path, default=DEFAULT_MATRIX)
    p.add_argument("--in-root", type=pathlib.Path, default=DEFAULT_IN_ROOT)
    p.add_argument("--out-dir", type=pathlib.Path, default=DEFAULT_OUT_DIR)
    p.add_argument("--prelock-md", type=pathlib.Path, default=None)
    p.add_argument("--prelock-sha", type=pathlib.Path, default=None)
    p.add_argument("--b-tilt-gate", choices=["drot_t10", "tilt_t5", "tilt_full"], default="drot_t10",
                   help="Tilt gate metric for Group B / <2s static start sequences (default: drot_t10)")
    p.add_argument("--selftest-dev", action="store_true",
                   help="Self-test mode on dev-set outputs/ie_v2/ Beltway1-M (A) and PG1 (B)")
    p.add_argument("--seq", nargs="*", default=None, help="Optional seq_id filter")
    args = p.parse_args()

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    calib_dir = out_dir / "calib"

    if args.selftest_dev:
        in_root = args.in_root if args.in_root != DEFAULT_IN_ROOT else (REPO / "outputs/ie_v2")
        spec = build_dev_selftest_spec(in_root)
    else:
        in_root = args.in_root
        spec = yaml.safe_load(args.matrix.read_text())

    pre_cfg = spec.get("prelock") or {}
    pre_md = args.prelock_md or (pathlib.Path(pre_cfg["md_path"]) if pre_cfg.get("md_path") else None)
    pre_sha = args.prelock_sha or (pathlib.Path(pre_cfg["sha_path"]) if pre_cfg.get("sha_path") else None)
    prelock_info = verify_prelock_sha(pre_md, pre_sha)

    datasets = spec["datasets"]
    all_runs: Dict[str, Dict[str, List[dict]]] = {}
    all_summaries: Dict[str, Dict[str, dict]] = {}
    extrinsics_out: Dict[str, dict] = {}
    seq_verdicts: Dict[str, dict] = {}
    all_gates: List[dict] = []
    notheta_audits: Dict[str, dict] = {}
    baselines_out: Dict[str, dict] = {}

    for seq_cfg in spec["sequences"]:
        seq_id = seq_cfg["seq_id"]
        if args.seq and seq_id not in args.seq and seq_cfg["seq"] not in args.seq:
            continue
        ds_cfg = datasets[seq_cfg["dataset"]]
        ext_info = resolve_extrinsic_for_sequence(seq_cfg, ds_cfg, calib_dir)
        gt = load_gt_cache_generic(seq_cfg, ds_cfg, ext_info, with_rlg=args.selftest_dev)
        extrinsics_out[seq_id] = {
            "dataset": seq_cfg["dataset"],
            "seq": seq_cfg["seq"],
            "gt_cal": ext_info["gt_cal"],
            "qualified": ext_info["qualified"],
            "source": ext_info["source"],
            "cal_sha256": ext_info.get("cal_sha256"),
            "failed_gates": ext_info.get("failed_gates", []),
        }

        all_runs[seq_id] = {}
        all_summaries[seq_id] = {}

        if "mode_dirs" in seq_cfg:
            mode_iter = [
                (mode, in_root / sub_dir, tags)
                for mode, (sub_dir, tags) in seq_cfg["mode_dirs"].items()
            ]
        else:
            mode_iter = [
                (mode, in_root / seq_id / mode, [f"rep{r}" for r in range(1, int(n_reps) + 1)])
                for mode, n_reps in seq_cfg["runs"].items()
            ]

        for mode, base_dir, tags in mode_iter:
            if not base_dir.exists():
                continue
            recs = []
            for tag in tags:
                rd = base_dir / tag
                if not (rd / "trajectory.tum").exists():
                    continue
                recs.append(load_run_record(rd, tag, mode, gt))
            if not recs:
                continue
            all_runs[seq_id][mode] = recs
            all_summaries[seq_id][mode] = summarize_recs(recs, seq_id, seq_cfg["seq"], mode)

        # Judge Groups A, B, C; Group D (D_stress) is report-only
        if seq_cfg.get("eval_protocol") != "D_stress" and "C0" in all_summaries[seq_id] and "IEV2" in all_summaries[seq_id]:
            seq_gates, base_info = evaluate_sequence_gates(
                seq_cfg, all_summaries[seq_id], ext_info, candidate_mode="IEV2", b_tilt_gate=args.b_tilt_gate
            )
            all_gates.extend(seq_gates)
            baselines_out[seq_id] = base_info
            seq_failed = [g["id"] for g in seq_gates if g["pass"] is False]
            seq_verdicts[seq_id] = {
                "group": seq_cfg["group"],
                "eval_protocol": seq_cfg["eval_protocol"],
                "extrinsic_qualified": ext_info["qualified"],
                "pass": len(seq_failed) == 0,
                "failed_gates": seq_failed,
                "gates": seq_gates,
            }
            if "IEV2_noTheta" in all_summaries[seq_id]:
                nt_gates, _ = evaluate_sequence_gates(
                    seq_cfg, all_summaries[seq_id], ext_info, candidate_mode="IEV2_noTheta", b_tilt_gate=args.b_tilt_gate
                )
                nt_failed = [g["id"] for g in nt_gates if g["pass"] is False]
                notheta_audits[seq_id] = {
                    "pass_all_gates": len(nt_failed) == 0,
                    "failed_gates": nt_failed,
                    "gates": nt_gates,
                }

    failed_seqs = [sid for sid, sv in seq_verdicts.items() if not sv["pass"]]
    failed_gates = [g["id"] for g in all_gates if g["pass"] is False]
    overall_ok = (len(failed_seqs) == 0) and (prelock_info["match"] is not False) and bool(seq_verdicts)

    verdict = {
        "host": spec.get("host", "9950x"),
        "selftest_dev": bool(args.selftest_dev),
        "b_tilt_gate": args.b_tilt_gate,
        "prelock_check": prelock_info,
        "overall_verdict": "PASS" if overall_ok else "FAIL",
        "n_judged_sequences": len(seq_verdicts),
        "n_passed_sequences": sum(1 for sv in seq_verdicts.values() if sv["pass"]),
        "failed_sequences": failed_seqs,
        "failed_gates": failed_gates,
        "sequence_verdicts": seq_verdicts,
        "baselines": baselines_out,
        "extrinsics": extrinsics_out,
        "notheta_report_only_audit": notheta_audits,
        "gates": all_gates,
        "summary": all_summaries,
        "runs": all_runs,
    }
    (out_dir / "verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")

    # ---- Write verdict_summary.md ----
    fmt = lambda x, n=4: f"{x:.{n}f}" if x is not None else "—"
    lines = [
        f"# BLIND 逐序列判定报告（{'开发集自测' if args.selftest_dev else '盲测'}）",
        "",
        "- **主机**: 9950x（容器 `lio-lab`，`/project`）",
        f"- **预锁校验**: `{prelock_info['status']}`" + (f" (`{prelock_info['actual_sha256']}`, match={prelock_info['match']})" if prelock_info['actual_sha256'] else ""),
        f"- **B组倾角门限口径**: `{args.b_tilt_gate}`",
        f"- **总判定（零容忍：任一序列失败即 FAIL）**: **{verdict['overall_verdict']}** "
        f"({verdict['n_passed_sequences']}/{verdict['n_judged_sequences']} 序列通过)",
        f"- **未通过序列**: {', '.join(failed_seqs) if failed_seqs else '无'}",
        "",
        "## 1. 逐序列判定总表",
        "",
        "| 序列 | 组 | 口径 | 外参资格 | 结果 | 未通过门 |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for sid, sv in seq_verdicts.items():
        lines.append(
            f"| {sid} | {sv['group']} | {sv['eval_protocol']} | "
            f"{'PASS' if sv['extrinsic_qualified'] else 'FALLBACK(none)'} | "
            f"**{'PASS' if sv['pass'] else 'FAIL'}** | "
            f"{', '.join(sv['failed_gates']) if sv['failed_gates'] else '无'} |"
        )

    lines += [
        "",
        "## 2. 逐序列逐项门限明细",
        "",
        "| 序列 | 组 | 判据 | 实测值 | 阈值 | 结果 | 来源 |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for g in all_gates:
        res_s = "**PASS**" if g["pass"] is True else ("**FAIL**" if g["pass"] is False else "SKIP(fallback)")
        lines.append(
            f"| {g['seq_id']} | {g['group']} | {g['desc']} | {g['measured']} | {g['threshold']} | {res_s} | `{g['source']}` |"
        )

    if baselines_out:
        lines += [
            "",
            "## 3. 逐序列基准选择（B 组 / <2s 起步取 min(C0, C0_warm)）",
            "",
            "| 序列 | 口径 | 指标 | C0 | C0_warm | 选用基准 | 来源 |",
            "| --- | --- | --- | ---: | ---: | ---: | --- |",
        ]
        for sid, binfo in baselines_out.items():
            for mk, mv in binfo["metrics"].items():
                lines.append(
                    f"| {sid} | {'B' if binfo['has_c0_warm'] else 'A'} | {mk} | "
                    f"{fmt(mv['c0'])} | {fmt(mv['c0_warm'])} | {fmt(mv['value'])} | `{mv['source']}` |"
                )

    lines += [
        "",
        "## 4. 全配置汇总（含只报告项：noTheta、cold）",
        "",
        "| 序列 | 配置 | n | Z (m) | XY (m) | 100m RPE (m) | t>=5s Z (m) | t>=5s XY (m) | t>=5s RPE (m) | t>=5s 首段 (m) | tilt_max (°) | tilt_t5 (°) | 运动段 P90 (°) | 运动段 max\\|e_W\\| (°) | max‖Δrot‖(t≥10s, °) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for sid, modes_map in all_summaries.items():
        for mode, s in modes_map.items():
            p90 = s["moving_tilt_rlg_p90_deg"] if (s["seq"] == "ParkingGarage1" and s["moving_tilt_rlg_p90_deg"] is not None) else s["moving_tilt_p90_deg"]
            mmax = s["moving_tilt_rlg_max_deg"] if (s["seq"] == "ParkingGarage1" and s["moving_tilt_rlg_max_deg"] is not None) else s["moving_tilt_max_deg"]
            lines.append(
                f"| {sid} | {mode} | {s['n']} | {fmt(s['yaw4dof_z_rmse_m'])} | {fmt(s['yaw4dof_xy_rmse_m'])} | "
                f"{fmt(s['rpe_100m_m'])} | {fmt(s['yaw4dof_z_t5_rmse_m'])} | {fmt(s['yaw4dof_xy_t5_rmse_m'])} | "
                f"{fmt(s['rpe_100m_t5_m'])} | {fmt(s['rpe_seg0_t5_m'])} | {fmt(s['tilt_drift_max_deg_mean'], 3)} | "
                f"{fmt(s['tilt_drift_max_t5_deg_mean'], 3)} | {fmt(p90, 3)} | {fmt(mmax, 3)} | "
                f"{fmt(s['drot_max_after_10s_deg_max'])} |"
            )

    lines += [
        "",
        "## 5. 只报告诊断项（NEES、ŵ_E、100 m |bend_z|、noTheta 旁证）",
        "",
        "| 序列 | 配置 | NEES_eval 中位 (均值) | NEES_raw 中位 | ŵ_E 终值模长 / 真值‖ω_E,h‖ / 误差 (°/h) | 100m max\\|bend_z\\| (m) | noTheta 假设过门 |",
        "| --- | --- | --- | ---: | --- | ---: | --- |",
    ]
    for sid, modes_map in all_summaries.items():
        for mode, s in modes_map.items():
            if s["seq"] == "ParkingGarage1" and s["nees_rlg_median_mean"] is not None:
                ne_s = f"{s['nees_rlg_median_mean']:.3f} ({s['nees_rlg_mean_mean']:.3f}) [RLG]"
                nr_s = fmt(s["nees_rlg_raw_median_mean"], 3)
            elif s["nees_median_mean"] is not None:
                ne_s = f"{s['nees_median_mean']:.3f} ({s['nees_mean_mean']:.3f})"
                nr_s = fmt(s["nees_raw_median_mean"], 3)
            else:
                ne_s, nr_s = "—", "—"

            if s["wE_final_norm_dph_mean"] is not None:
                we_s = f"{s['wE_final_norm_dph_mean']:.2f} / {fmt(s['wE_horiz_true_dph'], 2)} / {fmt(s['wE_final_err_dph_mean'], 2)}"
            else:
                we_s = "—"

            nt_s = "—"
            if mode == "IEV2_noTheta" and sid in notheta_audits:
                nt_a = notheta_audits[sid]
                nt_s = "PASS" if nt_a["pass_all_gates"] else f"FAIL({', '.join(nt_a['failed_gates'])})"

            lines.append(
                f"| {sid} | {mode} | {ne_s} | {nr_s} | {we_s} | {fmt(s['bend_z_max_abs_m_mean'])} | {nt_s} |"
            )

    (out_dir / "verdict_summary.md").write_text("\n".join(lines) + "\n")
    print(f"Wrote {out_dir / 'verdict.json'} and {out_dir / 'verdict_summary.md'}")
    print(f"VERDICT: {verdict['overall_verdict']} ({verdict['n_passed_sequences']}/{verdict['n_judged_sequences']} sequences PASS) | FAILED: {failed_seqs}")


if __name__ == "__main__":
    main()
