#!/usr/bin/env python3
"""IE-3S verdict judge (experiments/ieskf-redesign/prelock/PRELOCK_IE3S.md).

Host: 9950x (container lio-lab, /project).
Based on scripts/ie3/judge_ie3.py (v1 single-verdict sha 54184712638af7ddddc05ae3f304a8ffb0d1916e0ef6392a66fc84ff5492d50d),
simplified to single trajectory.tum and extended with PG1 convergence diagnostics.
- Verdict gates (P0, G1, G2, G4) are identical to IE-2 and strictly use trajectory.tum / eval.json.
- Additional report-only outputs (not verdict gates):
  1. Diff between IE-3S and IE-2 (reading outputs/ie2/verdict.json).
  2. PG1 NEES and 100m RPE (t >= 5s) with pure RLG strapdown attitude reference (scripts/ie3s/rlg_ref.py).
  3. PG1 convergence diagnostics at t = 1, 2, 5, 10 s: tilt error (vs GT and pure RLG) and Theta,
     compared against outputs/ie2/IE2_PG.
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

from eval_odyssey import (
    align_vec_to_z,
    align_yaw_xyz,
    associate,
    load_gt_cal,
    load_gt_leveled,
    load_states_csv_safe,
    quat_xyzw_to_R,
)
from metrics_step1 import load_eg, rpe_100m
from rlg_ref import build_pure_rlg_ref, compute_rlg_nees, compute_rlg_rpe_t5

REPO = pathlib.Path("/project")
DEFAULT_IN_ROOT = REPO / "outputs/ie3s"
DEFAULT_IE2_ROOT = REPO / "outputs/ie2"
DEFAULT_IE2_VERDICT = REPO / "outputs/ie2/verdict.json"
DEFAULT_PRELOCK_MD = REPO / "experiments/ieskf-redesign/prelock/PRELOCK_IE3S.md"
DEFAULT_PRELOCK_SHA = REPO / "experiments/ieskf-redesign/prelock/PRELOCK_IE3S.sha256"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")

SEEDS_5 = [11, 22, 33, 44, 55]
SEEDS_15 = [11, 22, 33, 44, 55, 66, 77, 88, 99, 110, 121, 132, 143, 154, 165]
CONVERGENCE_TIMES_S = (1.0, 2.0, 5.0, 10.0)
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi


def sha256_file(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def tilt_err_from_up(u_W: np.ndarray) -> np.ndarray:
    u = u_W / np.linalg.norm(u_W)
    horiz = math.hypot(float(u[0]), float(u[1]))
    if horiz < 1e-12:
        return np.zeros(2, dtype=np.float64)
    ang = math.atan2(horiz, float(u[2]))
    s = ang / horiz
    return np.array([float(u[1]) * s, -float(u[0]) * s], dtype=np.float64)


def load_gt_cache(seq: str) -> dict:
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
    return {
        "gt_t": gt_t,
        "t0": float(gt_t[0]),
        "lidar_t0": float(lt[0]),
        "p_lvl": p_lvl,
        "R_lvl": R_lvl,
        "dR_cal": dR_cal,
        "speed_gt": spd,
        "cal_sha": cal_sha,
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


def compute_odom_tilt_metrics(
    run_dir: pathlib.Path,
    gt: dict,
    seq: str,
) -> dict:
    odom = np.loadtxt(run_dir / "trajectory.tum")
    t_e = odom[:, 0]
    R_e = quat_xyzw_to_R(odom[:, 4:8])
    t_st, g_st = extract_grav_traj(run_dir)
    if t_st is None:
        return {"moving_tilt_p90_deg": None, "post60_tilt_max_deg": None}

    ie, ig = associate(t_e, gt["gt_t"], 0.05)
    dR_cal = gt["dR_cal"]
    R_lvl = gt["R_lvl"]
    tilt_deg = np.zeros(len(ie), dtype=np.float64)
    t_rel = np.zeros(len(ie), dtype=np.float64)
    spd = np.zeros(len(ie), dtype=np.float64)

    g0 = g_st[0]
    up0 = (-g0 if g0[2] < 0 else g0)
    up0 = up0 / np.linalg.norm(up0)
    R_level_est = align_vec_to_z(up0)

    for k, (i_e, i_g) in enumerate(zip(ie, ig)):
        R_e_lvl = R_level_est @ (R_e[i_e] @ dR_cal)
        gb_est = R_e_lvl[2, :]
        gb_gt = R_lvl[i_g, 2, :]
        c = float(np.clip(np.dot(gb_est, gb_gt), -1.0, 1.0))
        tilt_deg[k] = math.degrees(math.acos(c))
        t_rel[k] = float(gt["gt_t"][i_g] - gt["t0"])
        spd[k] = float(gt["speed_gt"][i_g])

    mask = (spd >= 0.5) & (t_rel >= 10.0)
    if seq == "Beltway1":
        mask &= ~((t_rel >= 42.9) & (t_rel <= 44.9))
    p90 = float(np.percentile(tilt_deg[mask], 90)) if np.any(mask) else None
    mask60 = (t_rel >= 60.0) & (spd >= 0.5)
    if seq == "Beltway1":
        mask60 &= ~((t_rel >= 42.9) & (t_rel <= 44.9))
    max60 = float(np.max(tilt_deg[mask60])) if np.any(mask60) else None
    return {
        "moving_tilt_p90_deg": round(p90, 4) if p90 is not None else None,
        "post60_tilt_max_deg": round(max60, 4) if max60 is not None else None,
        "n_moving_samples": int(np.sum(mask)),
    }


def compute_rpe_and_t5_metrics(
    run_dir: pathlib.Path,
    gt: dict,
    seq: str,
    t_init_s: float = 5.0,
) -> dict:
    """Compute full-span 100m RPE + seg0, and unified t >= T_init=5s slice Z/XY/RPE/seg0."""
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

    return {
        "rpe_100m_full_calc_m": round(val_full, 4),
        "rpe_seg0_full_m": round(seg0_full, 4),
        "rpe_segs_full_m": [round(float(s[4]), 4) for s in segs_full],
        "yaw4dof_z_t5_rmse_m": round(z_t5, 4),
        "yaw4dof_xy_t5_rmse_m": round(xy_t5, 4),
        "rpe_100m_t5_m": round(val_t5, 4),
        "rpe_seg0_t5_m": round(seg0_t5, 4),
        "rpe_segs_t5_m": [round(float(s[4]), 4) for s in segs_t5],
    }


def compute_ie_nees_and_diag(run_dir: pathlib.Path, gt: dict, seq: str) -> dict:
    diag_path = run_dir / "ie_diag.csv"
    if not diag_path.exists():
        return {}
    with open(diag_path, "r") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}

    t_d = np.array([float(r["t_end"]) for r in rows], dtype=np.float64)
    ie, ig = associate(t_d, gt["gt_t"], 0.05)

    dR_cal = gt["dR_cal"]
    R_lvl = gt["R_lvl"]
    r_eval_floor = (0.05 * DEG2RAD) ** 2
    nees_list = []

    for i_e, i_g in zip(ie, ig):
        t_rel = float(gt["gt_t"][i_g] - gt["t0"])
        if seq == "Beltway1" and (42.9 <= t_rel <= 44.9):
            continue
        if float(gt["speed_gt"][i_g]) < 0.5:
            continue
        if t_rel < 30.0:
            continue

        r = rows[i_e]
        q = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])]], dtype=np.float64)
        R_est = quat_xyzw_to_R(q)[0]
        R_est_cal = R_est @ dR_cal
        u_true_W = R_est_cal @ R_lvl[i_g, 2, :]
        e_W = tilt_err_from_up(u_true_W)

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
        S = P_th + R_eval
        n2 = float(e_W @ np.linalg.solve(S, e_W))
        nees_list.append(0.5 * n2)

    nees_arr = np.array(nees_list, dtype=np.float64)
    dph = RAD2DEG * 3600.0
    bg0 = np.array([float(rows[0]["b_gx"]), float(rows[0]["b_gy"]), float(rows[0]["b_gz"])]) * dph
    bg_end = np.array([float(rows[-1]["b_gx"]), float(rows[-1]["b_gy"]), float(rows[-1]["b_gz"])]) * dph
    return {
        "nees_median": round(float(np.median(nees_arr)), 4) if len(nees_arr) > 0 else None,
        "nees_mean": round(float(np.mean(nees_arr)), 4) if len(nees_arr) > 0 else None,
        "nees_n": int(len(nees_arr)),
        "final_theta_deg": [round(float(rows[-1]["theta_x"]) * RAD2DEG, 4), round(float(rows[-1]["theta_y"]) * RAD2DEG, 4)],
        "final_ba_mg": [round(float(rows[-1]["b_ax"]) / 9.81e-3, 3), round(float(rows[-1]["b_ay"]) / 9.81e-3, 3), round(float(rows[-1]["b_az"]) / 9.81e-3, 3)],
        "final_dbg_dph": [round(float(x), 2) for x in (bg_end - bg0)],
        "final_sigma_rot_xy_deg": [round(math.sqrt(float(rows[-1]["P_3"])) * RAD2DEG, 4), round(math.sqrt(float(rows[-1]["P_4"])) * RAD2DEG, 4)],
    }


def compute_drot_max_after_10s(run_dir: pathlib.Path, gt: dict) -> float:
    st = load_states_csv_safe(run_dir / "states.csv")
    if st is None or len(st) == 0 or st.shape[1] < 110:
        return float("nan")
    t_st = st[:, 1]
    v_st = np.interp(t_st, gt["gt_t"], gt["speed_gt"])
    in_gt = (t_st >= gt["gt_t"][0] - 0.06) & (t_st <= gt["gt_t"][-1] + 0.06)
    moving = (v_st >= 0.5) & in_gt
    t_rel = t_st - t_st[0]
    mask = moving & (t_rel >= 10.0)
    drot_deg = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
    return round(float(drot_deg[mask].max()), 6) if np.any(mask) else float("nan")


def load_run_record(in_root: pathlib.Path, group: str, tag: str, seq: str, gt: dict) -> dict:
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
    rec.update(compute_rpe_and_t5_metrics(rd, gt, seq))
    rec.update(compute_odom_tilt_metrics(rd, gt, seq))
    if (rd / "ie_diag.csv").exists():
        rec.update(compute_ie_nees_and_diag(rd, gt, seq))
    return rec


def mean_of(recs: List[dict], key: str) -> Optional[float]:
    vals = [r[key] for r in recs if r.get(key) is not None and math.isfinite(float(r[key]))]
    return round(float(np.mean(vals)), 5) if vals else None


def max_of(recs: List[dict], key: str) -> Optional[float]:
    vals = [r[key] for r in recs if r.get(key) is not None and math.isfinite(float(r[key]))]
    return round(float(np.max(vals)), 5) if vals else None


def summarize_recs(recs: List[dict], seq: str) -> dict:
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
        "post60_tilt_max_deg": mean_of(recs, "post60_tilt_max_deg"),
        "drot_max_after_10s_deg_max": max_of(recs, "drot_max_after_10s_deg"),
        "nees_median_mean": mean_of(recs, "nees_median"),
        "nees_mean_mean": mean_of(recs, "nees_mean"),
    }


def build_pg1_rlg_report(in_root: pathlib.Path, ie_prefix: str, rlg: dict) -> dict:
    """Compute PG1 NEES & t>=5s 100m RPE with pure RLG strapdown attitude reference (report-only)."""
    ie_pg = f"{ie_prefix}_PG"
    groups = ["C0_main_PG", "C0_ie_PG", "VF_PG", ie_pg]
    tags = ["rep1", "rep2", "rep3"]

    per_group = {}
    for grp in groups:
        reps_main = []
        for tag in tags:
            rd = in_root / grp / tag
            r_main = {"tag": tag}
            r_main.update(compute_rlg_rpe_t5(rd / "trajectory.tum", rlg))
            if (rd / "ie_diag.csv").exists():
                r_main.update(compute_rlg_nees(rd, rlg))
            reps_main.append(r_main)

        per_group[grp] = {
            "n": len(reps_main),
            "rpe_100m_t5_rlg_m": mean_of(reps_main, "rpe_100m_t5_rlg_m"),
            "rpe_seg0_t5_rlg_m": mean_of(reps_main, "rpe_seg0_t5_rlg_m"),
            "rpe_100m_t5_gt_m": mean_of(reps_main, "rpe_100m_t5_gt_m"),
            "nees_rlg_median_mean": mean_of(reps_main, "nees_rlg_median"),
            "nees_rlg_mean_mean": mean_of(reps_main, "nees_rlg_mean"),
            "eW_rlg_med_deg_mean": mean_of(reps_main, "eW_rlg_med_deg"),
            "eW_rlg_rms_deg_mean": mean_of(reps_main, "eW_rlg_rms_deg"),
            "per_rep": reps_main,
        }

    c0_rpe = per_group["C0_ie_PG"]["rpe_100m_t5_rlg_m"]
    ie_rpe = per_group[ie_pg]["rpe_100m_t5_rlg_m"]
    ratio_main = round(ie_rpe / c0_rpe, 4) if (c0_rpe and ie_rpe) else None

    return {
        "note": "Report-only PG1 evaluation using pure RLG strapdown attitude reference (scripts/ie3s/rlg_ref.py)",
        "gt_vs_rlg_rms_deg": rlg["gt_vs_rlg_rms_deg"],
        "gt_vs_rlg_med_deg": rlg["gt_vs_rlg_med_deg"],
        "gt_vs_rlg_max_deg": rlg["gt_vs_rlg_max_deg"],
        "ie_vs_c0_rpe_t5_rlg_ratio": ratio_main,
        "groups": per_group,
    }


def compute_run_convergence_snapshots(
    run_dir: pathlib.Path,
    rlg: dict,
    times_s: Tuple[float, ...] = CONVERGENCE_TIMES_S,
) -> dict:
    """Extract tilt error (vs GT and pure RLG) and Theta at target times after lidar_t0."""
    diag_path = run_dir / "ie_diag.csv"
    if not diag_path.exists():
        return {}
    with open(diag_path, "r") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}

    t_d = np.array([float(r["t_end"]) for r in rows], dtype=np.float64)
    gt_t = rlg["gt_t"]
    R_lvl = rlg["R_lvl"]
    R_rlg = rlg["R_rlg"]
    dR_cal = rlg["dR_cal"]
    lidar_t0 = rlg["lidar_t0"]

    snaps = {}
    for target in times_s:
        key = f"t{int(target)}s" if float(target).is_integer() else f"t{target}s"
        t_want = lidar_t0 + target
        i_e = int(np.argmin(np.abs(t_d - t_want)))
        dt_diag = float(t_d[i_e] - t_want)
        if abs(dt_diag) > 0.25:
            snaps[key] = {"missing": True, "dt_diag_s": round(dt_diag, 4)}
            continue

        i_g = int(np.argmin(np.abs(gt_t - t_d[i_e])))
        dt_gt = float(gt_t[i_g] - t_d[i_e])
        if abs(dt_gt) > 0.05:
            snaps[key] = {"missing": True, "dt_gt_s": round(dt_gt, 4)}
            continue

        r = rows[i_e]
        q = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])]], dtype=np.float64)
        R_est = quat_xyzw_to_R(q)[0]
        R_est_cal = R_est @ dR_cal

        ew_gt = tilt_err_from_up(R_est_cal @ R_lvl[i_g, 2, :]) * RAD2DEG
        ew_rlg = tilt_err_from_up(R_est_cal @ R_rlg[i_g, 2, :]) * RAD2DEG
        tx_deg = float(r["theta_x"]) * RAD2DEG
        ty_deg = float(r["theta_y"]) * RAD2DEG
        th_norm = math.hypot(tx_deg, ty_deg)

        sig_x = math.sqrt(max(0.0, float(r["P_3"]))) * RAD2DEG if "P_3" in r else None
        sig_y = math.sqrt(max(0.0, float(r["P_4"]))) * RAD2DEG if "P_4" in r else None

        snaps[key] = {
            "t_target_s": float(target),
            "t_rel_s": round(float(t_d[i_e] - lidar_t0), 4),
            "tilt_err_gt_deg": round(float(np.linalg.norm(ew_gt)), 4),
            "tilt_err_gt_xy_deg": [round(float(ew_gt[0]), 4), round(float(ew_gt[1]), 4)],
            "tilt_err_rlg_deg": round(float(np.linalg.norm(ew_rlg)), 4),
            "tilt_err_rlg_xy_deg": [round(float(ew_rlg[0]), 4), round(float(ew_rlg[1]), 4)],
            "theta_norm_deg": round(th_norm, 4),
            "theta_x_deg": round(tx_deg, 4),
            "theta_y_deg": round(ty_deg, 4),
            "sigma_rot_xy_deg": [round(sig_x, 4), round(sig_y, 4)] if (sig_x is not None and sig_y is not None) else None,
        }
    return snaps


def summarize_convergence_group(
    group_dir: pathlib.Path,
    rlg: dict,
    tags: Tuple[str, ...] = ("rep1", "rep2", "rep3"),
    times_s: Tuple[float, ...] = CONVERGENCE_TIMES_S,
) -> dict:
    """Summarize PG1 convergence snapshots across reps."""
    per_rep = {}
    for tag in tags:
        rd = group_dir / tag
        if (rd / "ie_diag.csv").exists():
            per_rep[tag] = compute_run_convergence_snapshots(rd, rlg, times_s=times_s)

    by_time = {}
    for target in times_s:
        key = f"t{int(target)}s" if float(target).is_integer() else f"t{target}s"
        recs = [per_rep[t][key] for t in per_rep if key in per_rep[t] and not per_rep[t][key].get("missing")]
        by_time[key] = {
            "t_target_s": float(target),
            "n": len(recs),
            "tilt_err_gt_deg_mean": mean_of(recs, "tilt_err_gt_deg"),
            "tilt_err_rlg_deg_mean": mean_of(recs, "tilt_err_rlg_deg"),
            "theta_norm_deg_mean": mean_of(recs, "theta_norm_deg"),
            "theta_x_deg_mean": mean_of(recs, "theta_x_deg"),
            "theta_y_deg_mean": mean_of(recs, "theta_y_deg"),
        }
    return {
        "group_dir": str(group_dir),
        "n_reps": len(per_rep),
        "by_time": by_time,
        "per_rep": per_rep,
    }


def build_pg1_convergence_diag(
    in_root: pathlib.Path,
    ie_prefix: str,
    ie2_root: pathlib.Path,
    rlg: dict,
    times_s: Tuple[float, ...] = CONVERGENCE_TIMES_S,
) -> dict:
    """Build PG1 convergence diagnostic at t=1,2,5,10s comparing current run vs outputs/ie2/IE2_PG."""
    ie_pg = f"{ie_prefix}_PG"
    cur_summary = summarize_convergence_group(in_root / ie_pg, rlg, times_s=times_s)
    ie2_pg_dir = ie2_root / "IE2_PG"
    ie2_summary = summarize_convergence_group(ie2_pg_dir, rlg, times_s=times_s) if ie2_pg_dir.exists() else None

    comparison = {}
    for target in times_s:
        key = f"t{int(target)}s" if float(target).is_integer() else f"t{target}s"
        c = cur_summary["by_time"][key]
        r = ie2_summary["by_time"][key] if ie2_summary else None

        def _delta(field: str) -> Optional[float]:
            if r is None or c.get(field) is None or r.get(field) is None:
                return None
            return round(c[field] - r[field], 5)

        comparison[key] = {
            "t_target_s": float(target),
            "current": c,
            "ie2_pg": r,
            "delta_tilt_err_gt_deg": _delta("tilt_err_gt_deg_mean"),
            "delta_tilt_err_rlg_deg": _delta("tilt_err_rlg_deg_mean"),
            "delta_theta_norm_deg": _delta("theta_norm_deg_mean"),
        }

    return {
        "note": "Report-only PG1 startup convergence diagnostic at t=1,2,5,10s after lidar_t0 vs outputs/ie2/IE2_PG",
        "times_s": list(times_s),
        "current_group": ie_pg,
        "reference_group": "IE2_PG",
        "comparison": comparison,
        "current": cur_summary,
        "ie2_pg": ie2_summary,
    }


def build_diff_vs_ie2(
    summary: dict,
    ie2_verdict: dict,
    ie_prefix: str,
) -> dict:
    """Compute IE3S minus IE-2 diff for key metrics (single trajectory.tum)."""
    if not ie2_verdict or "summary" not in ie2_verdict:
        return {}
    ie2_s = ie2_verdict["summary"]
    mapping = [
        (f"{ie_prefix}_M", "IE2_M", ["yaw4dof_z_rmse_m", "yaw4dof_xy_rmse_m", "rpe_100m_m", "tilt_drift_max_deg_mean", "nees_median_mean"]),
        (f"{ie_prefix}_noTheta_M", "IE2_noTheta_M", ["yaw4dof_z_rmse_m", "yaw4dof_xy_rmse_m", "rpe_100m_m", "tilt_drift_max_deg_mean", "nees_median_mean"]),
        (f"{ie_prefix}_PG", "IE2_PG", ["yaw4dof_z_t5_rmse_m", "rpe_100m_t5_m", "rpe_seg0_t5_m", "drot_max_after_10s_deg_max", "yaw4dof_z_rmse_m", "rpe_100m_m"]),
        (f"{ie_prefix}_E", "IE2_E", ["yaw4dof_z_rmse_m", "moving_tilt_p90_deg", "nees_median_mean", "rpe_100m_m"]),
        (f"{ie_prefix}_noTheta_E", "IE2_noTheta_E", ["yaw4dof_z_rmse_m", "moving_tilt_p90_deg", "nees_median_mean"]),
        ("C0_ie_M", "C0_ie_M", ["yaw4dof_z_rmse_m", "yaw4dof_xy_rmse_m", "rpe_100m_m"]),
        ("C0_ie_PG", "C0_ie_PG", ["yaw4dof_z_t5_rmse_m", "rpe_100m_t5_m", "rpe_seg0_t5_m"]),
        ("VF_M", "VF_M", ["yaw4dof_z_rmse_m", "tilt_drift_max_deg_mean", "rpe_100m_m"]),
        ("VF_PG", "VF_PG", ["yaw4dof_z_t5_rmse_m", "rpe_100m_t5_m"]),
        ("VF_E", "VF_E", ["yaw4dof_z_rmse_m", "moving_tilt_p90_deg"]),
    ]
    diff = {}
    for g3, g2, keys in mapping:
        if g3 not in summary or g2 not in ie2_s:
            continue
        s3 = summary[g3]
        s2 = ie2_s[g2]
        entry = {}
        for k in keys:
            v3 = s3.get(k)
            v2 = s2.get(k)
            d = round(v3 - v2, 5) if (v3 is not None and v2 is not None) else None
            entry[k] = {
                "current": v3,
                "ie2": v2,
                "delta_vs_ie2": d,
            }
        diff[f"{g3}_vs_{g2}"] = entry
    return diff


def format_unit_test_measured(unit_res: dict) -> str:
    parts = []
    if "jacobian_fd_check" in unit_res:
        jres = unit_res["jacobian_fd_check"]
        max_jac_err = max(
            jres["df_dx_rel_err"], jres["df_dw_rel_err"],
            jres["p2p_full_rel_err"], jres["p2p_theta_rel_err"],
            jres["grav_rot_rel_err"], jres["grav_ba_rel_err"],
        )
        parts.append(f"max_jac={max_jac_err:.2e}")
    if "relevel_consistency_check" in unit_res:
        parts.append(f"pm_err={unit_res['relevel_consistency_check']['relevel_pm_max_err']:.2e}")
    if "off_path_bit_identical_check" in unit_res:
        parts.append(f"bit_id={unit_res['off_path_bit_identical_check']['bit_identical']}")
    for extra_k in ("p0_cov_check", "p0_nullspace_check", "b2_helix_adyn_check", "static_bg_conv_check"):
        if extra_k in unit_res and isinstance(unit_res[extra_k], dict):
            parts.append(f"{extra_k}={unit_res[extra_k].get('pass')}")
    return ", ".join(parts) if parts else f"all_pass={unit_res.get('all_pass')}"


def main():
    p = argparse.ArgumentParser(description="IE-3S verdict judge (PRELOCK_IE3S.md)")
    p.add_argument("--in-root", type=pathlib.Path, default=DEFAULT_IN_ROOT)
    p.add_argument("--out-dir", type=pathlib.Path, default=None)
    p.add_argument("--ie-prefix", default="IE3S", help="Group name prefix (IE3S for IE-3S; IE2 for selftest)")
    p.add_argument("--prelock-md", type=pathlib.Path, default=DEFAULT_PRELOCK_MD)
    p.add_argument("--prelock-sha", type=pathlib.Path, default=DEFAULT_PRELOCK_SHA)
    p.add_argument("--ie2-root", type=pathlib.Path, default=DEFAULT_IE2_ROOT)
    p.add_argument("--ie2-verdict", type=pathlib.Path, default=DEFAULT_IE2_VERDICT)
    p.add_argument("--conv-diag-only", action="store_true", help="Only run PG1 convergence diagnostic and write pg1_conv_diag.json")
    args = p.parse_args()

    in_root = args.in_root
    out_dir = args.out_dir if args.out_dir is not None else in_root
    out_dir.mkdir(parents=True, exist_ok=True)
    ie_prefix = args.ie_prefix

    if args.conv_diag_only:
        rlg_pg = build_pure_rlg_ref("ParkingGarage1")
        conv_diag = build_pg1_convergence_diag(in_root, ie_prefix, args.ie2_root, rlg_pg)
        out_p = out_dir / "pg1_conv_diag.json"
        out_p.write_text(json.dumps(conv_diag, indent=2, ensure_ascii=False) + "\n")
        print(f"Wrote {out_p}")
        for k, entry in conv_diag["comparison"].items():
            c = entry["current"]
            print(
                f"  {k}: tilt_gt={c['tilt_err_gt_deg_mean']} deg, "
                f"tilt_rlg={c['tilt_err_rlg_deg_mean']} deg, "
                f"|Theta|={c['theta_norm_deg_mean']} deg "
                f"({c['theta_x_deg_mean']}, {c['theta_y_deg_mean']})"
            )
        return

    ie_m = f"{ie_prefix}_M"
    ie_nt_m = f"{ie_prefix}_noTheta_M"
    ie_pg = f"{ie_prefix}_PG"
    ie_e = f"{ie_prefix}_E"
    ie_nt_e = f"{ie_prefix}_noTheta_E"

    actual_sha = sha256_file(args.prelock_md)
    if args.prelock_sha.exists():
        expected_sha = args.prelock_sha.read_text().strip().split()[0]
        prelock_match = (actual_sha == expected_sha)
    else:
        expected_sha = None
        prelock_match = False

    unit_res = json.loads((in_root / "unit_test_results.json").read_text())
    bin_sha = (in_root / "binary.sha256").read_text().strip() if (in_root / "binary.sha256").exists() else ""
    ie2_verdict = json.loads(args.ie2_verdict.read_text()) if args.ie2_verdict.exists() else {}

    gt_bw = load_gt_cache("Beltway1")
    gt_pg = load_gt_cache("ParkingGarage1")

    groups_spec = [
        ("C0_main_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("C0_ie_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("VF_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        (ie_m, [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        (ie_nt_m, [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("C0_main_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("C0_ie_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("VF_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        (ie_pg, [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("C0_ie_E", [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw),
        ("VF_E", [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw),
        (ie_e, [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw),
        (ie_nt_e, [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw),
    ]

    data = {}
    summary = {}
    for gname, tags, seq, gt in groups_spec:
        recs = [load_run_record(in_root, gname, t, seq, gt) for t in tags]
        data[gname] = recs
        summary[gname] = summarize_recs(recs, seq)

    summary_e5 = {}
    for gname in ("C0_ie_E", "VF_E", ie_e, ie_nt_e):
        summary_e5[gname] = summarize_recs(data[gname][:5], "Beltway1")

    in_rel = str(in_root.relative_to(REPO)) if str(in_root).startswith(str(REPO)) else str(in_root)

    gates = []

    def add_gate(gid: str, group: str, desc: str, val_str: str, thresh_str: str, passed: bool, source: str):
        gates.append({
            "id": gid, "group": group, "desc": desc,
            "measured": val_str, "threshold": thresh_str,
            "pass": bool(passed), "source": source,
        })

    # ---- P0: Offline unit tests + Same-batch C0_ie vs C0_main ----
    add_gate(
        "P0_unit", "P0", "离线单测（原雅可比单测 + P0/B2/静态起步单测 + 关闭路径逐位一致）",
        format_unit_test_measured(unit_res),
        "all_pass=True",
        bool(unit_res["all_pass"]),
        f"{in_rel}/unit_test_results.json",
    )
    for ie_g, main_g in [("C0_ie_M", "C0_main_M"), ("C0_ie_PG", "C0_main_PG")]:
        for metric, label, lim in [("yaw4dof_z_rmse_m", "Z", 0.03), ("yaw4dof_xy_rmse_m", "XY", 0.08)]:
            v_ie = summary[ie_g][metric]
            v_main = summary[main_g][metric]
            rel = abs(v_ie - v_main) / max(1e-9, v_main)
            add_gate(
                f"P0_{ie_g}_{label}", "P0", f"同批 {ie_g} vs {main_g} {label}",
                f"{v_ie:.4f} vs {v_main:.4f} ({rel*100:.2f}%)",
                f"<= {lim*100:.2f}%",
                rel <= lim,
                f"{in_rel}/{{{ie_g},{main_g}}}/",
            )

    # ---- G1: Beltway1-M (3-rep mean) ----
    c0m, vfm, iem = summary["C0_ie_M"], summary["VF_M"], summary[ie_m]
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
    g1_nees = iem["nees_median_mean"]
    add_gate("G1_NEES", "G1", f"Beltway1-M {ie_prefix} NEES median in [0.5, 2.0]",
             f"med={g1_nees:.4f} (mean={iem['nees_mean_mean']:.4f})", "[0.5, 2.0]",
             g1_nees is not None and (0.5 <= g1_nees <= 2.0), f"{in_rel}/{ie_m}/*/ie_diag.csv")

    # ---- G2: Beltway1-E (ALL 15 seeds) ----
    vfe, iee = summary["VF_E"], summary[ie_e]
    add_gate("G2_P90", "G2", f"Beltway1-E (15 seeds) {ie_prefix} moving tilt P90 mean <= 0.6 deg",
             f"{iee['moving_tilt_p90_deg']:.4f} deg", "<= 0.6000 deg",
             iee["moving_tilt_p90_deg"] <= 0.6, f"{in_rel}/{ie_e}/")
    add_gate("G2_Z", "G2", f"Beltway1-E (15 seeds) {ie_prefix} Z mean <= 1.5 m",
             f"{iee['yaw4dof_z_rmse_m']:.4f} m", "<= 1.5000 m",
             iee["yaw4dof_z_rmse_m"] <= 1.5, f"{in_rel}/{ie_e}/")
    g2_nees = iee["nees_median_mean"]
    add_gate("G2_NEES", "G2", f"Beltway1-E (15 seeds) {ie_prefix} NEES median in [0.5, 2.0]",
             f"med={g2_nees:.4f} (mean={iee['nees_mean_mean']:.4f})", "[0.5, 2.0]",
             g2_nees is not None and (0.5 <= g2_nees <= 2.0), f"{in_rel}/{ie_e}/*/ie_diag.csv")

    # ---- G4: PG1-M (3-rep mean, UNIFIED t >= T_init = 5 s time slice) ----
    c0p, iep = summary["C0_ie_PG"], summary[ie_pg]
    add_gate("G4_drot", "G4", f"PG1-M {ie_prefix} max||drot||(t>=10s) <= 1.0 deg",
             f"{iep['drot_max_after_10s_deg_max']:.4f} deg", "<= 1.0000 deg",
             iep["drot_max_after_10s_deg_max"] <= 1.0, f"{in_rel}/{ie_pg}/")
    add_gate("G4_Z_t5", "G4", f"PG1-M (t>=5s) {ie_prefix} Z <= 1.05 x C0_PG",
             f"{iep['yaw4dof_z_t5_rmse_m']:.4f} m ({iep['yaw4dof_z_t5_rmse_m']/c0p['yaw4dof_z_t5_rmse_m']:.4f}x)",
             f"<= {1.05*c0p['yaw4dof_z_t5_rmse_m']:.4f} m (1.05x)",
             iep["yaw4dof_z_t5_rmse_m"] <= 1.05 * c0p["yaw4dof_z_t5_rmse_m"], f"{in_rel}/{{{ie_pg},C0_ie_PG}}/")
    add_gate("G4_RPE_t5", "G4", f"PG1-M (t>=5s) {ie_prefix} 100m RPE <= 1.15 x C0_PG",
             f"{iep['rpe_100m_t5_m']:.4f} m ({iep['rpe_100m_t5_m']/c0p['rpe_100m_t5_m']:.4f}x)",
             f"<= {1.15*c0p['rpe_100m_t5_m']:.4f} m (1.15x)",
             iep["rpe_100m_t5_m"] <= 1.15 * c0p["rpe_100m_t5_m"], f"{in_rel}/{{{ie_pg},C0_ie_PG}}/")
    add_gate("G4_RPE_seg0_t5", "G4", f"PG1-M (t>=5s) {ie_prefix} 首段 0-100m RPE <= 2.0 x C0_PG 首段",
             f"{iep['rpe_seg0_t5_m']:.4f} m ({iep['rpe_seg0_t5_m']/c0p['rpe_seg0_t5_m']:.4f}x)",
             f"<= {2.0*c0p['rpe_seg0_t5_m']:.4f} m (2.00x)",
             iep["rpe_seg0_t5_m"] <= 2.0 * c0p["rpe_seg0_t5_m"], f"{in_rel}/{{{ie_pg},C0_ie_PG}}/")

    # ---- G3 (Report-only comparison vs VF & noTheta) ----
    ntm, nte = summary[ie_nt_m], summary[ie_nt_e]
    ie_beats_vf_e = (iee["moving_tilt_p90_deg"] < vfe["moving_tilt_p90_deg"]) and (iee["yaw4dof_z_rmse_m"] < vfe["yaw4dof_z_rmse_m"])
    ie_beats_nt_e = (iee["moving_tilt_p90_deg"] < nte["moving_tilt_p90_deg"]) and (iee["yaw4dof_z_rmse_m"] < nte["yaw4dof_z_rmse_m"])

    p0_pass = all(g["pass"] for g in gates if g["group"] == "P0")
    g1_pass = all(g["pass"] for g in gates if g["group"] == "G1")
    g2_pass = all(g["pass"] for g in gates if g["group"] == "G2")
    g4_pass = all(g["pass"] for g in gates if g["group"] == "G4")
    failed = [g["id"] for g in gates if not g["pass"]]

    if (not g1_pass) or (not g2_pass) or (not p0_pass) or (not g4_pass) or (not prelock_match):
        conclusion = "IE 原型不成立"
    elif ie_beats_vf_e and ie_beats_nt_e:
        conclusion = "IE 值得作为 T-RO 主体"
    elif not ie_beats_nt_e:
        conclusion = "Θ 无净收益"
    else:
        conclusion = "IE 过门但 E 场景未全面优于 VF（建议进一步分析）"

    # ---- Report-only additions for IE-3S ----
    rlg_pg = build_pure_rlg_ref("ParkingGarage1")
    pg1_rlg_report = build_pg1_rlg_report(in_root, ie_prefix, rlg_pg)
    pg1_conv_diag = build_pg1_convergence_diag(in_root, ie_prefix, args.ie2_root, rlg_pg)
    diff_vs_ie2 = build_diff_vs_ie2(summary, ie2_verdict, ie_prefix)

    g3_report = {
        f"M_{ie_prefix}_vs_VF": {
            "Z_m": [iem["yaw4dof_z_rmse_m"], vfm["yaw4dof_z_rmse_m"]],
            "tilt_drift_max_deg": [iem["tilt_drift_max_deg_mean"], vfm["tilt_drift_max_deg_mean"]],
            "moving_tilt_p90_deg": [iem["moving_tilt_p90_deg"], vfm["moving_tilt_p90_deg"]],
        },
        f"M_{ie_prefix}_vs_{ie_prefix}_noTheta": {
            "Z_m": [iem["yaw4dof_z_rmse_m"], ntm["yaw4dof_z_rmse_m"]],
            "tilt_drift_max_deg": [iem["tilt_drift_max_deg_mean"], ntm["tilt_drift_max_deg_mean"]],
            "moving_tilt_p90_deg": [iem["moving_tilt_p90_deg"], ntm["moving_tilt_p90_deg"]],
        },
        f"E15_{ie_prefix}_vs_VF": {
            "Z_m": [iee["yaw4dof_z_rmse_m"], vfe["yaw4dof_z_rmse_m"]],
            "moving_tilt_p90_deg": [iee["moving_tilt_p90_deg"], vfe["moving_tilt_p90_deg"]],
            "ie_strictly_better_both": ie_beats_vf_e,
        },
        f"E15_{ie_prefix}_vs_{ie_prefix}_noTheta": {
            "Z_m": [iee["yaw4dof_z_rmse_m"], nte["yaw4dof_z_rmse_m"]],
            "moving_tilt_p90_deg": [iee["moving_tilt_p90_deg"], nte["moving_tilt_p90_deg"]],
            "ie_strictly_better_both": ie_beats_nt_e,
        },
        "E5_subsummary": summary_e5,
    }

    prelock_rel = str(args.prelock_md.relative_to(REPO)) if str(args.prelock_md).startswith(str(REPO)) else str(args.prelock_md)
    verdict = {
        "host": "9950x",
        "prelock_spec": prelock_rel,
        "prelock_sha256": actual_sha,
        "prelock_expected_sha256": expected_sha,
        "prelock_match": prelock_match,
        "binary_sha256": bin_sha,
        "gt_cal": "odyssey",
        "ie_prefix": ie_prefix,
        "overall_verdict": "PASS" if (not failed and prelock_match) else "FAIL",
        "conclusion": conclusion,
        "failed_gates": failed,
        "gates": gates,
        "g3_report": g3_report,
        "pg1_pure_rlg_report": pg1_rlg_report,
        "pg1_convergence_diag": pg1_conv_diag,
        "diff_vs_ie2": diff_vs_ie2,
        "summary": summary,
        "summary_e5": summary_e5,
        "runs": data,
    }
    (out_dir / "verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")

    fmt = lambda x: f"{x:.4f}" if x is not None else "—"
    fmt_d = lambda x: f"{x:+.4f}" if x is not None else "—"

    lines = [
        f"# {ie_prefix} 判定报告（{args.prelock_md.name} 口径）",
        "",
        "- **主机**: 9950x（容器 `lio-lab`，`/project`）",
        f"- **预锁校验**: `{actual_sha}` (match={prelock_match})",
        f"- **二进制**: `{bin_sha}`",
        f"- **总判定**: **{verdict['overall_verdict']}** | **结论**: **{conclusion}**",
        f"- **未通过项**: {', '.join(failed) if failed else '无'}",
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
        "## 各配置汇总（同批交错 87 路）",
        "",
        "| 配置 | 序列 | n | Z (m) | XY (m) | 100m RPE (m) | t>=5s Z (m) | t>=5s RPE (m) | t>=5s 首段 (m) | tilt_max (°) | 运动段 P90 (°) | NEES 中位 (均值) | max‖Δrot‖(t≥10s, °) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |",
    ]
    for gname, s in summary.items():
        nees_s = f"{s['nees_median_mean']:.3f} ({s['nees_mean_mean']:.3f})" if s["nees_median_mean"] is not None else "—"
        p90_s = f"{s['moving_tilt_p90_deg']:.3f}" if s["moving_tilt_p90_deg"] is not None else "—"
        lines.append(
            f"| {gname} | {s['seq']} | {s['n']} | {s['yaw4dof_z_rmse_m']:.4f} | {s['yaw4dof_xy_rmse_m']:.4f} | "
            f"{s['rpe_100m_m']:.4f} | {s['yaw4dof_z_t5_rmse_m']:.4f} | {s['rpe_100m_t5_m']:.4f} | "
            f"{s['rpe_seg0_t5_m']:.4f} | {s['tilt_drift_max_deg_mean']:.3f} | {p90_s} | {nees_s} | {s['drot_max_after_10s_deg_max']:.4f} |"
        )

    lines += [
        "",
        "## PG1 纯 RLG 姿态参考评测（只报告，不作为判定）",
        "",
        f"- GT vs 纯 RLG 倾角差: RMS=`{pg1_rlg_report['gt_vs_rlg_rms_deg']:.4f}°`, "
        f"med=`{pg1_rlg_report['gt_vs_rlg_med_deg']:.4f}°`, max=`{pg1_rlg_report['gt_vs_rlg_max_deg']:.4f}°`",
        f"- `{ie_pg}` vs `C0_ie_PG` t>=5s 100m RPE 比值（纯 RLG 姿态）: `{pg1_rlg_report['ie_vs_c0_rpe_t5_rlg_ratio']}x`",
        "",
        "| 配置 | t>=5s RPE (RLG, m) | t>=5s 首段 (RLG, m) | t>=5s RPE (GT, m) | NEES 中位 (RLG) | NEES 均值 (RLG) |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for grp, ginfo in pg1_rlg_report["groups"].items():
        nm = f"{ginfo['nees_rlg_median_mean']:.4f}" if ginfo["nees_rlg_median_mean"] is not None else "—"
        na = f"{ginfo['nees_rlg_mean_mean']:.4f}" if ginfo["nees_rlg_mean_mean"] is not None else "—"
        lines.append(
            f"| {grp} | {ginfo['rpe_100m_t5_rlg_m']:.4f} | {ginfo['rpe_seg0_t5_rlg_m']:.4f} | "
            f"{ginfo['rpe_100m_t5_gt_m']:.4f} | {nm} | {na} |"
        )

    lines += [
        "",
        f"## PG1 起步收敛诊断（t = 1、2、5、10 s，{ie_pg} vs `outputs/ie2/IE2_PG`，只报告）",
        "",
        f"| t (s) | {ie_pg} 倾角误差 GT (°) | IE2_PG 倾角误差 GT (°) | {ie_pg} 倾角误差 RLG (°) | IE2_PG 倾角误差 RLG (°) | {ie_pg} ‖Θ‖ (°) (Θx, Θy) | IE2_PG ‖Θ‖ (°) (Θx, Θy) |",
        "| ---: | ---: | ---: | ---: | ---: | --- | --- |",
    ]
    for t_s in CONVERGENCE_TIMES_S:
        key = f"t{int(t_s)}s"
        comp = pg1_conv_diag["comparison"][key]
        c = comp["current"]
        r = comp["ie2_pg"]
        c_th = f"{fmt(c['theta_norm_deg_mean'])} ({fmt(c['theta_x_deg_mean'])}, {fmt(c['theta_y_deg_mean'])})"
        r_th = f"{fmt(r['theta_norm_deg_mean'])} ({fmt(r['theta_x_deg_mean'])}, {fmt(r['theta_y_deg_mean'])})" if r else "—"
        lines.append(
            f"| {t_s:g} | {fmt(c['tilt_err_gt_deg_mean'])} | {fmt(r['tilt_err_gt_deg_mean']) if r else '—'} | "
            f"{fmt(c['tilt_err_rlg_deg_mean'])} | {fmt(r['tilt_err_rlg_deg_mean']) if r else '—'} | "
            f"{c_th} | {r_th} |"
        )

    lines += [
        "",
        f"## {ie_prefix} 与 IE-2 差值对比（来源 `outputs/ie2/verdict.json`，只报告）",
        "",
        f"| 对比项 | 指标 | {ie_prefix} | IE-2 | Δ({ie_prefix}-IE2) |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for pair_k, metrics in diff_vs_ie2.items():
        for mk, mv in metrics.items():
            lines.append(
                f"| {pair_k} | {mk} | {fmt(mv['current'])} | {fmt(mv['ie2'])} | {fmt_d(mv['delta_vs_ie2'])} |"
            )

    (out_dir / "verdict_summary.md").write_text("\n".join(lines) + "\n")
    print(f"Wrote {out_dir / 'verdict.json'} and {out_dir / 'verdict_summary.md'}")
    print(f"VERDICT: {verdict['overall_verdict']} | CONCLUSION: {conclusion} | FAILED: {failed}")


if __name__ == "__main__":
    main()
