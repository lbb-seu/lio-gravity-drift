#!/usr/bin/env python3
"""IE-2 locked verdict judge (experiments/ieskf-redesign/prelock/PRELOCK_IE2.md, LOCKED v2).

Host: 9950x (container lio-lab, /project).
Reads:
  - experiments/ieskf-redesign/prelock/PRELOCK_IE2.md & PRELOCK_IE2.sha256
  - outputs/ie2/unit_test_results.json
  - outputs/ie2/binary.sha256
  - outputs/ie2/smoke_pg1_30s/smoke_summary.json
  - outputs/ie/verdict.json (IE-1 reference for Beltway1 regression & 5-seed comparison)
  - outputs/ie2/<group>/<tag>/{eval.json, official_metrics.json, trajectory.tum, states.csv, ie_diag.csv}
Writes:
  - outputs/ie2/verdict.json
  - outputs/ie2/verdict_summary.md
"""
import csv
import hashlib
import json
import math
import os
import pathlib
import sys
from typing import List, Optional, Tuple

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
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

REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/ie2"
IE1_VERDICT = REPO / "outputs/ie/verdict.json"
PRELOCK_MD = REPO / "experiments/ieskf-redesign/prelock/PRELOCK_IE2.md"
PRELOCK_SHA = REPO / "experiments/ieskf-redesign/prelock/PRELOCK_IE2.sha256"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")

SEEDS_5 = [11, 22, 33, 44, 55]
SEEDS_15 = [11, 22, 33, 44, 55, 66, 77, 88, 99, 110, 121, 132, 143, 154, 165]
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


def compute_odom_tilt_metrics(run_dir: pathlib.Path, gt: dict, seq: str) -> dict:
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


def compute_rpe_and_t5_metrics(run_dir: pathlib.Path, gt: dict, seq: str, t_init_s: float = 5.0) -> dict:
    """Compute full-span 100m RPE + seg0, and unified t >= T_init=5s slice Z/XY/RPE/seg0 (PRELOCK_IE2 G4)."""
    tum = run_dir / "trajectory.tum"
    E, G, t_assoc, _ = load_eg(seq, tum, data_dir=DATASET_ROOT, gt_cal="odyssey")
    val_full, segs_full = rpe_100m(E, G, delta=100.0)
    seg0_full = float(segs_full[0][4]) if segs_full else float("nan")

    # Unified t >= T_init slice using sequence lidar_t0 + 5.0s (identical across IE2, C0_PG, VF_PG!)
    t_cut = gt["lidar_t0"] + t_init_s
    m_eg = t_assoc >= t_cut
    if np.sum(m_eg) >= 20:
        E_s = np.linalg.inv(E[m_eg][0]) @ E[m_eg]
        G_s = np.linalg.inv(G[m_eg][0]) @ G[m_eg]
        val_t5, segs_t5 = rpe_100m(E_s, G_s, delta=100.0)
        seg0_t5 = float(segs_t5[0][4]) if segs_t5 else float("nan")
    else:
        val_t5, segs_t5, seg0_t5 = float("nan"), [], float("nan")

    # Unified t >= T_init yaw4dof Z/XY RMSE (matching eval_odyssey.py causal leveling at slice start)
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
    rows = list(csv.DictReader(open(diag_path, "r")))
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


def load_run_record(group: str, tag: str, seq: str, gt: dict) -> dict:
    rd = OUT_ROOT / group / tag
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


def main():
    actual_sha = sha256_file(PRELOCK_MD)
    if PRELOCK_SHA.exists():
        expected_sha = PRELOCK_SHA.read_text().strip().split()[0]
        prelock_match = (actual_sha == expected_sha)
    else:
        expected_sha = None
        prelock_match = False

    unit_res = json.loads((OUT_ROOT / "unit_test_results.json").read_text())
    bin_sha = (OUT_ROOT / "binary.sha256").read_text().strip()
    ie1_verdict = json.loads(IE1_VERDICT.read_text()) if IE1_VERDICT.exists() else {}

    gt_bw = load_gt_cache("Beltway1")
    gt_pg = load_gt_cache("ParkingGarage1")

    groups_spec = [
        ("C0_main_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("C0_ie_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("VF_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("IE2_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("IE2_noTheta_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("C0_main_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("C0_ie_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("VF_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("IE2_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("C0_ie_E", [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw),
        ("VF_E", [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw),
        ("IE2_E", [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw),
        ("IE2_noTheta_E", [f"seed_{s}" for s in SEEDS_15], "Beltway1", gt_bw),
    ]

    data = {}
    summary = {}
    for gname, tags, seq, gt in groups_spec:
        recs = [load_run_record(gname, t, seq, gt) for t in tags]
        data[gname] = recs
        summary[gname] = summarize_recs(recs, seq)

    # First-5-seed sub-summary for IE-1 comparison (PRELOCK_IE2.md)
    summary_e5 = {}
    for gname in ("C0_ie_E", "VF_E", "IE2_E", "IE2_noTheta_E"):
        summary_e5[gname] = summarize_recs(data[gname][:5], "Beltway1")

    gates = []

    def add_gate(gid: str, group: str, desc: str, val_str: str, thresh_str: str, passed: bool, source: str):
        gates.append({
            "id": gid, "group": group, "desc": desc,
            "measured": val_str, "threshold": thresh_str,
            "pass": bool(passed), "source": source,
        })

    # ---- P0: Offline unit tests + Same-batch C0_ie vs C0_main ----
    jres = unit_res["jacobian_fd_check"]
    max_jac_err = max(
        jres["df_dx_rel_err"], jres["df_dw_rel_err"],
        jres["p2p_full_rel_err"], jres["p2p_theta_rel_err"],
        jres["grav_rot_rel_err"], jres["grav_ba_rel_err"],
    )
    rel_pm = unit_res["relevel_consistency_check"]["relevel_pm_max_err"]
    add_gate(
        "P0_unit", "P0", "离线单测（雅可比 + 重调平p_m不变 + 秩2协方差 + 关闭路径逐位一致）",
        f"max_jac={max_jac_err:.2e}, pm_err={rel_pm:.2e}, bit_id={unit_res['off_path_bit_identical_check']['bit_identical']}",
        "all_pass=True",
        bool(unit_res["all_pass"]),
        "outputs/ie2/unit_test_results.json",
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
                f"outputs/ie2/{{{ie_g},{main_g}}}/",
            )

    # ---- G1: Beltway1-M (3-rep mean) ----
    c0m, vfm, iem = summary["C0_ie_M"], summary["VF_M"], summary["IE2_M"]
    add_gate("G1_Z", "G1", "Beltway1-M IE2 Z <= 1.30 m",
             f"{iem['yaw4dof_z_rmse_m']:.4f} m", "<= 1.3000 m",
             iem["yaw4dof_z_rmse_m"] <= 1.30, "outputs/ie2/IE2_M/")
    add_gate("G1_tilt", "G1", "Beltway1-M IE2 tilt_drift_max <= 1.0 deg",
             f"{iem['tilt_drift_max_deg_mean']:.4f} deg", "<= 1.0000 deg",
             iem["tilt_drift_max_deg_mean"] <= 1.0, "outputs/ie2/IE2_M/")
    add_gate("G1_RPE", "G1", "Beltway1-M IE2 RPE <= 1.05 x C0_ie",
             f"{iem['rpe_100m_m']:.4f} m ({iem['rpe_100m_m']/c0m['rpe_100m_m']:.4f}x)",
             f"<= {1.05*c0m['rpe_100m_m']:.4f} m (1.05x)",
             iem["rpe_100m_m"] <= 1.05 * c0m["rpe_100m_m"], "outputs/ie2/{IE2_M,C0_ie_M}/")
    add_gate("G1_XY", "G1", "Beltway1-M IE2 XY <= 1.10 x C0_ie",
             f"{iem['yaw4dof_xy_rmse_m']:.4f} m ({iem['yaw4dof_xy_rmse_m']/c0m['yaw4dof_xy_rmse_m']:.4f}x)",
             f"<= {1.10*c0m['yaw4dof_xy_rmse_m']:.4f} m (1.10x)",
             iem["yaw4dof_xy_rmse_m"] <= 1.10 * c0m["yaw4dof_xy_rmse_m"], "outputs/ie2/{IE2_M,C0_ie_M}/")
    g1_nees = iem["nees_median_mean"]
    add_gate("G1_NEES", "G1", "Beltway1-M IE2 NEES median in [0.5, 2.0]",
             f"med={g1_nees:.4f} (mean={iem['nees_mean_mean']:.4f})", "[0.5, 2.0]",
             g1_nees is not None and (0.5 <= g1_nees <= 2.0), "outputs/ie2/IE2_M/*/ie_diag.csv")

    # ---- G2: Beltway1-E (ALL 15 seeds!) ----
    vfe, iee = summary["VF_E"], summary["IE2_E"]
    add_gate("G2_P90", "G2", "Beltway1-E (15 seeds) IE2 moving tilt P90 mean <= 0.6 deg",
             f"{iee['moving_tilt_p90_deg']:.4f} deg", "<= 0.6000 deg",
             iee["moving_tilt_p90_deg"] <= 0.6, "outputs/ie2/IE2_E/")
    add_gate("G2_Z", "G2", "Beltway1-E (15 seeds) IE2 Z mean <= 1.5 m",
             f"{iee['yaw4dof_z_rmse_m']:.4f} m", "<= 1.5000 m",
             iee["yaw4dof_z_rmse_m"] <= 1.5, "outputs/ie2/IE2_E/")
    g2_nees = iee["nees_median_mean"]
    add_gate("G2_NEES", "G2", "Beltway1-E (15 seeds) IE2 NEES median in [0.5, 2.0]",
             f"med={g2_nees:.4f} (mean={iee['nees_mean_mean']:.4f})", "[0.5, 2.0]",
             g2_nees is not None and (0.5 <= g2_nees <= 2.0), "outputs/ie2/IE2_E/*/ie_diag.csv")

    # ---- G4: PG1-M (3-rep mean, UNIFIED t >= T_init = 5 s time slice!) ----
    c0p, iep = summary["C0_ie_PG"], summary["IE2_PG"]
    add_gate("G4_drot", "G4", "PG1-M IE2 max||drot||(t>=10s) <= 1.0 deg",
             f"{iep['drot_max_after_10s_deg_max']:.4f} deg", "<= 1.0000 deg",
             iep["drot_max_after_10s_deg_max"] <= 1.0, "outputs/ie2/IE2_PG/")
    add_gate("G4_Z_t5", "G4", "PG1-M (t>=5s) IE2 Z <= 1.05 x C0_PG",
             f"{iep['yaw4dof_z_t5_rmse_m']:.4f} m ({iep['yaw4dof_z_t5_rmse_m']/c0p['yaw4dof_z_t5_rmse_m']:.4f}x)",
             f"<= {1.05*c0p['yaw4dof_z_t5_rmse_m']:.4f} m (1.05x)",
             iep["yaw4dof_z_t5_rmse_m"] <= 1.05 * c0p["yaw4dof_z_t5_rmse_m"], "outputs/ie2/{IE2_PG,C0_ie_PG}/")
    add_gate("G4_RPE_t5", "G4", "PG1-M (t>=5s) IE2 100m RPE <= 1.15 x C0_PG",
             f"{iep['rpe_100m_t5_m']:.4f} m ({iep['rpe_100m_t5_m']/c0p['rpe_100m_t5_m']:.4f}x)",
             f"<= {1.15*c0p['rpe_100m_t5_m']:.4f} m (1.15x)",
             iep["rpe_100m_t5_m"] <= 1.15 * c0p["rpe_100m_t5_m"], "outputs/ie2/{IE2_PG,C0_ie_PG}/")
    add_gate("G4_RPE_seg0_t5", "G4", "PG1-M (t>=5s) IE2 首段 0-100m RPE <= 2.0 x C0_PG 首段",
             f"{iep['rpe_seg0_t5_m']:.4f} m ({iep['rpe_seg0_t5_m']/c0p['rpe_seg0_t5_m']:.4f}x)",
             f"<= {2.0*c0p['rpe_seg0_t5_m']:.4f} m (2.00x)",
             iep["rpe_seg0_t5_m"] <= 2.0 * c0p["rpe_seg0_t5_m"], "outputs/ie2/{IE2_PG,C0_ie_PG}/")

    # ---- G3 (Report-only comparison vs VF & IE2_noTheta) ----
    ntm, nte = summary["IE2_noTheta_M"], summary["IE2_noTheta_E"]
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

    # ---- Regression vs IE-1 (report-only) ----
    reg_report = {}
    if ie1_verdict and "summary" in ie1_verdict:
        ie1_s = ie1_verdict["summary"]
        pairs = [
            ("IE2_M", summary["IE2_M"], "IE_M", ie1_s["IE_M"], "tilt_drift_max_deg_mean"),
            ("IE2_E_first5", summary_e5["IE2_E"], "IE_E", ie1_s["IE_E"], "moving_tilt_p90_deg"),
            ("IE2_E_all15", summary["IE2_E"], "IE_E", ie1_s["IE_E"], "moving_tilt_p90_deg"),
            ("IE2_PG_full", summary["IE2_PG"], "IE_PG", ie1_s["IE_PG"], "rpe_100m_m"),
        ]
        for label, s2, g1_k, s1, m2_k in pairs:
            z2, z1 = s2["yaw4dof_z_rmse_m"], s1["yaw4dof_z_rmse_m"]
            t2, t1 = s2[m2_k], s1[m2_k]
            reg_report[f"{label}_vs_{g1_k}"] = {
                "Z_ie2_m": z2, "Z_ie1_m": z1,
                "Z_rel_diff_pct": round(abs(z2 - z1) / max(1e-9, z1) * 100.0, 2),
                f"{m2_k}_ie2": t2, f"{m2_k}_ie1": t1,
                f"{m2_k}_rel_diff_pct": round(abs(t2 - t1) / max(1e-9, t1) * 100.0, 2),
                "within_5pct": (abs(z2 - z1) / max(1e-9, z1) <= 0.05) and (abs(t2 - t1) / max(1e-9, t1) <= 0.05),
            }

    g3_report = {
        "M_IE2_vs_VF": {
            "Z_m": [iem["yaw4dof_z_rmse_m"], vfm["yaw4dof_z_rmse_m"]],
            "tilt_drift_max_deg": [iem["tilt_drift_max_deg_mean"], vfm["tilt_drift_max_deg_mean"]],
            "moving_tilt_p90_deg": [iem["moving_tilt_p90_deg"], vfm["moving_tilt_p90_deg"]],
        },
        "M_IE2_vs_IE2_noTheta": {
            "Z_m": [iem["yaw4dof_z_rmse_m"], ntm["yaw4dof_z_rmse_m"]],
            "tilt_drift_max_deg": [iem["tilt_drift_max_deg_mean"], ntm["tilt_drift_max_deg_mean"]],
            "moving_tilt_p90_deg": [iem["moving_tilt_p90_deg"], ntm["moving_tilt_p90_deg"]],
        },
        "E15_IE2_vs_VF": {
            "Z_m": [iee["yaw4dof_z_rmse_m"], vfe["yaw4dof_z_rmse_m"]],
            "moving_tilt_p90_deg": [iee["moving_tilt_p90_deg"], vfe["moving_tilt_p90_deg"]],
            "ie_strictly_better_both": ie_beats_vf_e,
        },
        "E15_IE2_vs_IE2_noTheta": {
            "Z_m": [iee["yaw4dof_z_rmse_m"], nte["yaw4dof_z_rmse_m"]],
            "moving_tilt_p90_deg": [iee["moving_tilt_p90_deg"], nte["moving_tilt_p90_deg"]],
            "ie_strictly_better_both": ie_beats_nt_e,
        },
        "E5_subsummary": summary_e5,
    }

    verdict = {
        "host": "9950x",
        "prelock_spec": "experiments/ieskf-redesign/prelock/PRELOCK_IE2.md",
        "prelock_sha256": actual_sha,
        "prelock_expected_sha256": expected_sha,
        "prelock_match": prelock_match,
        "binary_sha256": bin_sha,
        "gt_cal": "odyssey",
        "overall_verdict": "PASS" if (not failed and prelock_match) else "FAIL",
        "conclusion": conclusion,
        "failed_gates": failed,
        "gates": gates,
        "g3_report": g3_report,
        "regression_vs_ie1": reg_report,
        "summary": summary,
        "summary_e5": summary_e5,
        "runs": data,
    }
    (OUT_ROOT / "verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")

    lines = [
        "# IE-2 判定报告（PRELOCK_IE2.md 锁定口径 v2）",
        "",
        f"- **主机**: 9950x（容器 `lio-lab`，`/project`）",
        f"- **预锁校验**: `{actual_sha}` (match={prelock_match})",
        f"- **二进制**: `{bin_sha}`",
        f"- **总判定**: **{verdict['overall_verdict']}** | **结论**: **{conclusion}**",
        f"- **未通过项**: {', '.join(failed) if failed else '无'}",
        "",
        "## 判定表",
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
        "## 各配置汇总（同批交错，87 路）",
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
        "## PG1 全时段 [0, end] 另报（不作为判定依据）",
        "",
        "| 配置 | 全时段 Z (m) | 全时段 XY (m) | 全时段 100m RPE (m) | 全时段首段 0-100m RPE (m) |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for gname in ("C0_main_PG", "C0_ie_PG", "VF_PG", "IE2_PG"):
        s = summary[gname]
        lines.append(
            f"| {gname} | {s['yaw4dof_z_rmse_m']:.4f} | {s['yaw4dof_xy_rmse_m']:.4f} | {s['rpe_100m_m']:.4f} | {s['rpe_seg0_full_m']:.4f} |"
        )

    lines += [
        "",
        "## Beltway1-E 15 种子明细（Z / 运动段倾角 P90 / NEES 中位）",
        "",
        "| Seed | C0_ie Z / P90 | VF Z / P90 | IE2 Z / P90 / NEES_med | IE2_noTheta Z / P90 / NEES_med |",
        "| --- | --- | --- | --- | --- |",
    ]
    for i, seed in enumerate(SEEDS_15):
        c0r, vfr, ier, ntr = data["C0_ie_E"][i], data["VF_E"][i], data["IE2_E"][i], data["IE2_noTheta_E"][i]
        lines.append(
            f"| {seed} | {c0r['yaw4dof_z_rmse_m']:.3f}m / {c0r['moving_tilt_p90_deg']:.3f}° | "
            f"{vfr['yaw4dof_z_rmse_m']:.3f}m / {vfr['moving_tilt_p90_deg']:.3f}° | "
            f"{ier['yaw4dof_z_rmse_m']:.3f}m / {ier['moving_tilt_p90_deg']:.3f}° / {ier['nees_median']:.3f} | "
            f"{ntr['yaw4dof_z_rmse_m']:.3f}m / {ntr['moving_tilt_p90_deg']:.3f}° / {ntr['nees_median']:.3f} |"
        )

    e5_ie2 = summary_e5["IE2_E"]
    e5_vf = summary_e5["VF_E"]
    e5_nt = summary_e5["IE2_noTheta_E"]
    lines += [
        "",
        "## Beltway1-E 前 5 种子（11..55）另报（用于与 IE-1 直接对比）",
        "",
        f"- **IE2_E (前5种子)**: Z=`{e5_ie2['yaw4dof_z_rmse_m']:.4f} m`, P90=`{e5_ie2['moving_tilt_p90_deg']:.4f}°`, NEES_med=`{e5_ie2['nees_median_mean']:.4f}` (mean=`{e5_ie2['nees_mean_mean']:.4f}`)",
        f"- **VF_E (前5种子)**: Z=`{e5_vf['yaw4dof_z_rmse_m']:.4f} m`, P90=`{e5_vf['moving_tilt_p90_deg']:.4f}°`",
        f"- **IE2_noTheta_E (前5种子)**: Z=`{e5_nt['yaw4dof_z_rmse_m']:.4f} m`, P90=`{e5_nt['moving_tilt_p90_deg']:.4f}°`, NEES_med=`{e5_nt['nees_median_mean']:.4f}`",
        "",
        "## G3 相对 VF 与消融对比（只报告）",
        "",
        f"- **Beltway1-M**：IE2 Z=`{iem['yaw4dof_z_rmse_m']:.4f} m` vs VF `{vfm['yaw4dof_z_rmse_m']:.4f} m` vs IE2_noTheta `{ntm['yaw4dof_z_rmse_m']:.4f} m`；"
        f"IE2 tilt_max=`{iem['tilt_drift_max_deg_mean']:.3f}°` (P90=`{iem['moving_tilt_p90_deg']:.3f}°`) vs VF `{vfm['tilt_drift_max_deg_mean']:.3f}°` (`{vfm['moving_tilt_p90_deg']:.3f}°`) vs IE2_noTheta `{ntm['tilt_drift_max_deg_mean']:.3f}°` (`{ntm['moving_tilt_p90_deg']:.3f}°`)。",
        f"- **Beltway1-E (15 seeds)**：IE2 Z=`{iee['yaw4dof_z_rmse_m']:.4f} m` vs VF `{vfe['yaw4dof_z_rmse_m']:.4f} m` vs IE2_noTheta `{nte['yaw4dof_z_rmse_m']:.4f} m`；"
        f"IE2 P90=`{iee['moving_tilt_p90_deg']:.3f}°` vs VF `{vfe['moving_tilt_p90_deg']:.3f}°` vs IE2_noTheta `{nte['moving_tilt_p90_deg']:.3f}°`；"
        f"IE2 全面优于 VF={ie_beats_vf_e}，全面优于 IE2_noTheta={ie_beats_nt_e}。",
        "",
        "## 回归对比（IE-2 vs IE-1，来源 `outputs/ie2/verdict.json` vs `outputs/ie/verdict.json`）",
        "",
    ]
    for k, v in reg_report.items():
        lines.append(f"- **{k}**: `{json.dumps(v, ensure_ascii=False)}`")

    (OUT_ROOT / "verdict_summary.md").write_text("\n".join(lines) + "\n")
    print(f"Wrote {OUT_ROOT / 'verdict.json'} and {OUT_ROOT / 'verdict_summary.md'}")
    print(f"VERDICT: {verdict['overall_verdict']} | CONCLUSION: {conclusion} | FAILED: {failed}")


if __name__ == "__main__":
    main()
