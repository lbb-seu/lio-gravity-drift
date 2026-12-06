#!/usr/bin/env python3
"""TR-R locked verdict judge (PRELOCK_TR.md).

Host: 9950x (container lio-lab, /project).
Reads:
  - experiments/tr-prototype/prelock/PRELOCK_TR.md & PRELOCK_TR.sha256
  - outputs/tr/unit_test_results.json
  - outputs/tr/binary.sha256
  - outputs/vs3/verdict.json (for P0 equivalence)
  - outputs/tr/<group>/<tag>/{eval.json, official_metrics.json, odom.txt, states.csv, ctf_diag.csv}
Writes:
  - outputs/tr/verdict.json
  - outputs/tr/verdict_summary.md
"""
import csv
import hashlib
import json
import math
import os
import pathlib
import sys
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import (
    align_vec_to_z,
    associate,
    load_gt_cal,
    load_gt_leveled,
    load_states_csv_safe,
    quat_xyzw_to_R,
)

REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/tr"
VS3_VERDICT = REPO / "outputs/vs3/verdict.json"
PRELOCK_MD = REPO / "experiments/tr-prototype/prelock/PRELOCK_TR.md"
PRELOCK_SHA = REPO / "experiments/tr-prototype/prelock/PRELOCK_TR.sha256"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")

SEEDS = [11, 22, 33, 44, 55]
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi


def sha256_file(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def tilt_err_from_up(u_L: np.ndarray) -> np.ndarray:
    """Map up-vector in leveled frame L to 2D tilt error [dtheta_x, dtheta_y] (rad)."""
    u = u_L / np.linalg.norm(u_L)
    horiz = math.hypot(float(u[0]), float(u[1]))
    if horiz < 1e-12:
        return np.zeros(2, dtype=np.float64)
    ang = math.atan2(horiz, float(u[2]))
    s = ang / horiz
    return np.array([float(u[1]) * s, -float(u[0]) * s], dtype=np.float64)


def load_gt_cache(seq: str) -> dict:
    sd = DATASET_ROOT / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    dR_cal, cal_sha = load_gt_cal("odyssey", seq=seq)
    # Apply odyssey GT extrinsic calibration to R_lvl: R_g_cal = R_lvl @ dR_cal
    R_g_cal = np.einsum("nij,jk->nik", R_lvl, dR_cal)
    # GT speed for moving segment detection (speed >= 0.5 m/s)
    dt = np.diff(gt_t)
    dp = np.linalg.norm(np.diff(p_lvl, axis=0), axis=1)
    spd = np.zeros(len(gt_t), dtype=np.float64)
    valid_dt = dt > 1e-6
    spd[1:][valid_dt] = dp[valid_dt] / dt[valid_dt]
    spd[0] = spd[1] if len(spd) > 1 else 0.0
    return {
        "gt_t": gt_t,
        "t0": float(gt_t[0]),
        "R_g_cal": R_g_cal,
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
    """Compute moving-segment tilt error P90 and post-60s max on odom.txt (fair across C0/V2/CTF)."""
    odom = np.loadtxt(run_dir / "odom.txt")
    t_e = odom[:, 0]
    R_e = quat_xyzw_to_R(odom[:, 4:8])
    t_st, g_st = extract_grav_traj(run_dir)
    if t_st is None:
        return {"moving_tilt_p90_deg": None, "post60_tilt_max_deg": None}

    # For each odom timestamp, find nearest states.csv gravity vector
    idx_g = np.clip(np.searchsorted(t_st, t_e), 0, len(t_st) - 1)
    ie, ig = associate(t_e, gt["gt_t"], 0.05)

    tilt_deg = np.zeros(len(ie), dtype=np.float64)
    t_rel = np.zeros(len(ie), dtype=np.float64)
    spd = np.zeros(len(ie), dtype=np.float64)
    for k, (i_e, i_g) in enumerate(zip(ie, ig)):
        g_vec = g_st[idx_g[i_e]]
        u_w_est = (-g_vec if g_vec[2] < 0 else g_vec)
        u_w_est = u_w_est / np.linalg.norm(u_w_est)
        u_b_est = R_e[i_e].T @ u_w_est
        u_b_gt = gt["R_g_cal"][i_g, 2, :]
        c = float(np.clip(np.dot(u_b_est, u_b_gt), -1.0, 1.0))
        tilt_deg[k] = math.degrees(math.acos(c))
        t_rel[k] = float(gt["gt_t"][i_g] - gt["t0"])
        spd[k] = float(gt["speed_gt"][i_g])

    mask = (spd >= 0.5) & (t_rel >= 10.0)
    if seq == "Beltway1":
        mask &= ~((t_rel >= 42.9) & (t_rel <= 44.9))  # exclude 43.9s +/- 1s GT jump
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


def compute_ctf_nees_and_tilt(run_dir: pathlib.Path, gt: dict, seq: str) -> dict:
    """Compute exact 2D normalized NEES and R_ctf tilt stats from ctf_diag.csv + states.csv."""
    diag_path = run_dir / "ctf_diag.csv"
    if not diag_path.exists():
        return {}
    rows = []
    with open(diag_path, "r") as f:
        reader = csv.DictReader(f)
        for r in reader:
            rows.append(r)
    if not rows:
        return {}

    t_d = np.array([float(r["t_end"]) for r in rows], dtype=np.float64)
    ready = np.array([int(float(r["ready"])) for r in rows], dtype=int)
    q_ctf = np.array([[float(r["q_ctf_x"]), float(r["q_ctf_y"]), float(r["q_ctf_z"]), float(r["q_ctf_w"])] for r in rows], dtype=np.float64)
    R_ctf = quat_xyzw_to_R(q_ctf)
    P00 = np.array([float(r["P00"]) for r in rows], dtype=np.float64)
    P01 = np.array([float(r["P01"]) for r in rows], dtype=np.float64)
    P11 = np.array([float(r["P11"]) for r in rows], dtype=np.float64)
    wx = np.array([float(r["omega_x"]) for r in rows], dtype=np.float64)
    wy = np.array([float(r["omega_y"]) for r in rows], dtype=np.float64)

    t_st, g_st = extract_grav_traj(run_dir)
    if t_st is None:
        return {}
    idx_g = np.clip(np.searchsorted(t_st, t_d), 0, len(t_st) - 1)
    ie, ig = associate(t_d, gt["gt_t"], 0.05)

    r_eval_floor = (0.05 * DEG2RAD) ** 2
    nees_list = []
    tilt_moving = []
    tilt_post60 = []
    for i_e, i_g in zip(ie, ig):
        if ready[i_e] != 1:
            continue
        t_rel = float(gt["gt_t"][i_g] - gt["t0"])
        if seq == "Beltway1" and (42.9 <= t_rel <= 44.9):
            continue
        spd = float(gt["speed_gt"][i_g])
        if spd < 0.5:
            continue

        g_vec = g_st[idx_g[i_e]]
        u_w_est = (-g_vec if g_vec[2] < 0 else g_vec)
        u_w_est = u_w_est / np.linalg.norm(u_w_est)
        R_lvl_est = align_vec_to_z(u_w_est)
        R_ctf_L = R_lvl_est @ R_ctf[i_e]
        u_b_gt = gt["R_g_cal"][i_g, 2, :]
        u_true_L = R_ctf_L @ u_b_gt
        e_L = tilt_err_from_up(u_true_L)
        err_deg = float(np.linalg.norm(e_L) * RAD2DEG)

        if t_rel >= 10.0:
            tilt_moving.append(err_deg)
        if t_rel >= 60.0:
            tilt_post60.append(err_deg)

        # G1/G2 NEES: only moving segment with t >= 30 s
        if t_rel >= 30.0:
            P_th = np.array([[P00[i_e], P01[i_e]], [P01[i_e], P11[i_e]]], dtype=np.float64)
            # R_eval = (0.05 deg)^2 I + (4 ms * omega_xy)^2 rotated into frame L
            R2 = R_ctf_L[:2, :2]
            W_body = np.diag([(0.004 * wx[i_e]) ** 2, (0.004 * wy[i_e]) ** 2])
            R_eval = r_eval_floor * np.eye(2) + R2 @ W_body @ R2.T
            S = P_th + R_eval
            n2 = float(e_L @ np.linalg.solve(S, e_L))
            nees_list.append(0.5 * n2)

    nees_arr = np.array(nees_list, dtype=np.float64)
    return {
        "nees_median": round(float(np.median(nees_arr)), 4) if len(nees_arr) > 0 else None,
        "nees_mean": round(float(np.mean(nees_arr)), 4) if len(nees_arr) > 0 else None,
        "nees_n": int(len(nees_arr)),
        "ctf_moving_tilt_p90_deg": round(float(np.percentile(tilt_moving, 90)), 4) if tilt_moving else None,
        "ctf_post60_tilt_max_deg": round(float(np.max(tilt_post60)), 4) if tilt_post60 else None,
        "final_Theta_deg": [round(float(rows[-1]["Theta_x"]) * RAD2DEG, 4), round(float(rows[-1]["Theta_y"]) * RAD2DEG, 4)],
        "final_b_xy_mg": [round(float(rows[-1]["b_ax"]) / 9.81e-3, 3), round(float(rows[-1]["b_ay"]) / 9.81e-3, 3)],
        "final_b_g_dph": [round(float(rows[-1]["b_gx"]) / (DEG2RAD / 3600.0), 3), round(float(rows[-1]["b_gy"]) / (DEG2RAD / 3600.0), 3)],
    }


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
        "drot_max_after_10s_deg": float(off["drot_max_after_10s_deg"]),
        "coverage_pct": float(ev["coverage_pct"]),
    }
    rec.update(compute_odom_tilt_metrics(rd, gt, seq))
    if (rd / "ctf_diag.csv").exists():
        rec.update(compute_ctf_nees_and_tilt(rd, gt, seq))
    return rec


def mean_of(recs: List[dict], key: str) -> Optional[float]:
    vals = [r[key] for r in recs if r.get(key) is not None]
    return round(float(np.mean(vals)), 5) if vals else None


def max_of(recs: List[dict], key: str) -> Optional[float]:
    vals = [r[key] for r in recs if r.get(key) is not None]
    return round(float(np.max(vals)), 5) if vals else None


def main():
    # 1. Prelock sha256 check
    actual_sha = sha256_file(PRELOCK_MD)
    expected_sha = PRELOCK_SHA.read_text().strip().split()[0]
    prelock_match = (actual_sha == expected_sha)

    unit_res = json.loads((OUT_ROOT / "unit_test_results.json").read_text())
    bin_sha = (OUT_ROOT / "binary.sha256").read_text().strip()
    vs3 = json.loads(VS3_VERDICT.read_text())
    vs3_map = {row["name"]: row for row in vs3["summary_table"]}

    gt_bw = load_gt_cache("Beltway1")
    gt_pg = load_gt_cache("ParkingGarage1")

    groups_spec = [
        ("C0_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("V2_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("CTF_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("ABL_noTheta_M", [f"rep{i}" for i in (1, 2, 3)], "Beltway1", gt_bw),
        ("ABL_E3C_M", ["rep1"], "Beltway1", gt_bw),
        ("C0_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("V2_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("CTF_PG", [f"rep{i}" for i in (1, 2, 3)], "ParkingGarage1", gt_pg),
        ("C0_E", [f"seed_{s}" for s in SEEDS], "Beltway1", gt_bw),
        ("V2_E", [f"seed_{s}" for s in SEEDS], "Beltway1", gt_bw),
        ("CTF_E", [f"seed_{s}" for s in SEEDS], "Beltway1", gt_bw),
        ("ABL_noTheta_E", [f"seed_{s}" for s in SEEDS], "Beltway1", gt_bw),
    ]

    data = {}
    summary = {}
    for gname, tags, seq, gt in groups_spec:
        recs = [load_run_record(gname, t, seq, gt) for t in tags]
        data[gname] = recs
        summary[gname] = {
            "n": len(recs),
            "seq": seq,
            "yaw4dof_z_rmse_m": mean_of(recs, "yaw4dof_z_rmse_m"),
            "yaw4dof_xy_rmse_m": mean_of(recs, "yaw4dof_xy_rmse_m"),
            "rpe_100m_m": mean_of(recs, "rpe_100m_m"),
            "tilt_drift_max_deg_mean": mean_of(recs, "tilt_drift_max_deg"),
            "tilt_drift_max_deg_max": max_of(recs, "tilt_drift_max_deg"),
            "moving_tilt_p90_deg": mean_of(recs, "moving_tilt_p90_deg"),
            "post60_tilt_max_deg": mean_of(recs, "post60_tilt_max_deg"),
            "drot_max_after_10s_deg_max": max_of(recs, "drot_max_after_10s_deg"),
            "nees_median_mean": mean_of(recs, "nees_median"),
            "nees_mean_mean": mean_of(recs, "nees_mean"),
            "ctf_moving_tilt_p90_deg": mean_of(recs, "ctf_moving_tilt_p90_deg"),
            "ctf_post60_tilt_max_deg": mean_of(recs, "ctf_post60_tilt_max_deg"),
        }

    gates = []
    def add_gate(gid: str, group: str, desc: str, val_str: str, thresh_str: str, passed: bool, source: str):
        gates.append({
            "id": gid, "group": group, "desc": desc,
            "measured": val_str, "threshold": thresh_str,
            "pass": bool(passed), "source": source,
        })

    # ---- P0: Equivalence ----
    add_gate(
        "P0_off_path", "P0", "关闭路径 diff 核验 + EKF 单测",
        f"diff_ok={unit_res['off_path_diff_check']['pass']}, ekf_max={unit_res['ekf_numerical_check']['overall_max_abs_diff']:.2e}",
        "diff_ok & <1e-9",
        bool(unit_res["all_pass"]),
        "outputs/tr/unit_test_results.json",
    )
    for tr_g, vs3_k in [("C0_M", "C0"), ("V2_M", "V2"), ("C0_PG", "C0_PG"), ("V2_PG", "V2_PG")]:
        for metric, label in [("yaw4dof_z_rmse_m", "Z"), ("yaw4dof_xy_rmse_m", "XY")]:
            v_tr = summary[tr_g][metric]
            v_v3 = float(vs3_map[vs3_k][metric])
            rel = abs(v_tr - v_v3) / max(1e-9, v_v3)
            add_gate(
                f"P0_{tr_g}_{label}", "P0", f"{tr_g} vs VS-3 {vs3_k} {label}",
                f"{v_tr:.4f} vs {v_v3:.4f} ({rel*100:.2f}%)",
                "<= 3.00%",
                rel <= 0.03,
                f"outputs/tr/{tr_g}/, outputs/vs3/verdict.json",
            )

    # ---- G1: Beltway1-M (3-rep mean) ----
    c0m, v2m, ctfm = summary["C0_M"], summary["V2_M"], summary["CTF_M"]
    add_gate("G1_Z", "G1", "Beltway1-M CTF Z <= V2 Z",
             f"{ctfm['yaw4dof_z_rmse_m']:.4f} m", f"<= {v2m['yaw4dof_z_rmse_m']:.4f} m",
             ctfm["yaw4dof_z_rmse_m"] <= v2m["yaw4dof_z_rmse_m"], "outputs/tr/{CTF_M,V2_M}/")
    add_gate("G1_tilt", "G1", "Beltway1-M CTF tilt_drift_max <= V2",
             f"{ctfm['tilt_drift_max_deg_mean']:.4f} deg", f"<= {v2m['tilt_drift_max_deg_mean']:.4f} deg",
             ctfm["tilt_drift_max_deg_mean"] <= v2m["tilt_drift_max_deg_mean"], "outputs/tr/{CTF_M,V2_M}/")
    add_gate("G1_RPE", "G1", "Beltway1-M CTF RPE <= 1.05 x C0",
             f"{ctfm['rpe_100m_m']:.4f} m ({ctfm['rpe_100m_m']/c0m['rpe_100m_m']:.4f}x)",
             f"<= {1.05*c0m['rpe_100m_m']:.4f} m (1.05x)",
             ctfm["rpe_100m_m"] <= 1.05 * c0m["rpe_100m_m"], "outputs/tr/{CTF_M,C0_M}/")
    add_gate("G1_XY", "G1", "Beltway1-M CTF XY <= 1.10 x C0",
             f"{ctfm['yaw4dof_xy_rmse_m']:.4f} m ({ctfm['yaw4dof_xy_rmse_m']/c0m['yaw4dof_xy_rmse_m']:.4f}x)",
             f"<= {1.10*c0m['yaw4dof_xy_rmse_m']:.4f} m (1.10x)",
             ctfm["yaw4dof_xy_rmse_m"] <= 1.10 * c0m["yaw4dof_xy_rmse_m"], "outputs/tr/{CTF_M,C0_M}/")
    g1_nees_med = ctfm["nees_median_mean"]
    add_gate("G1_NEES", "G1", "Beltway1-M CTF NEES median in [0.5, 2.0]",
             f"med={g1_nees_med:.4f} (mean={ctfm['nees_mean_mean']:.4f})", "[0.5, 2.0]",
             g1_nees_med is not None and (0.5 <= g1_nees_med <= 2.0), "outputs/tr/CTF_M/*/ctf_diag.csv")

    # ---- G2: Beltway1-E (5 seeds) ----
    v2e, ctfe = summary["V2_E"], summary["CTF_E"]
    add_gate("G2_P90", "G2", "Beltway1-E CTF moving tilt P90 mean <= 0.6 deg",
             f"{ctfe['moving_tilt_p90_deg']:.4f} deg (R_ctf={ctfe['ctf_moving_tilt_p90_deg']:.4f})",
             "<= 0.6000 deg",
             ctfe["moving_tilt_p90_deg"] <= 0.6, "outputs/tr/CTF_E/")
    wins_vs_v2 = sum(
        1 for c_r, v_r in zip(data["CTF_E"], data["V2_E"])
        if c_r["moving_tilt_p90_deg"] <= v_r["moving_tilt_p90_deg"]
    )
    add_gate("G2_seeds_vs_V2", "G2", "Beltway1-E CTF P90 <= V2 on >= 4/5 seeds",
             f"{wins_vs_v2}/5 seeds", ">= 4/5",
             wins_vs_v2 >= 4, "outputs/tr/{CTF_E,V2_E}/")
    add_gate("G2_Z", "G2", "Beltway1-E CTF Z mean <= V2 Z mean",
             f"{ctfe['yaw4dof_z_rmse_m']:.4f} m", f"<= {v2e['yaw4dof_z_rmse_m']:.4f} m",
             ctfe["yaw4dof_z_rmse_m"] <= v2e["yaw4dof_z_rmse_m"], "outputs/tr/{CTF_E,V2_E}/")
    g2_nees_med = ctfe["nees_median_mean"]
    add_gate("G2_NEES", "G2", "Beltway1-E CTF NEES median in [0.5, 2.0]",
             f"med={g2_nees_med:.4f} (mean={ctfe['nees_mean_mean']:.4f})", "[0.5, 2.0]",
             g2_nees_med is not None and (0.5 <= g2_nees_med <= 2.0), "outputs/tr/CTF_E/*/ctf_diag.csv")

    # ---- G3: Net benefit of Theta (CTF vs ABL_noTheta on G1 & G2 Z and tilt) ----
    ntm, nte = summary["ABL_noTheta_M"], summary["ABL_noTheta_E"]
    g3_m_z = ctfm["yaw4dof_z_rmse_m"] < ntm["yaw4dof_z_rmse_m"]
    g3_m_t = ctfm["tilt_drift_max_deg_mean"] < ntm["tilt_drift_max_deg_mean"]
    g3_e_z = ctfe["yaw4dof_z_rmse_m"] < nte["yaw4dof_z_rmse_m"]
    g3_e_t = ctfe["moving_tilt_p90_deg"] < nte["moving_tilt_p90_deg"]
    g3_pass = g3_m_z and g3_m_t and g3_e_z and g3_e_t
    add_gate(
        "G3_net_benefit", "G3", "CTF outperforms ABL_noTheta on G1 & G2 (Z & tilt)",
        f"M: Z {ctfm['yaw4dof_z_rmse_m']:.3f} vs {ntm['yaw4dof_z_rmse_m']:.3f}, tilt {ctfm['tilt_drift_max_deg_mean']:.3f} vs {ntm['tilt_drift_max_deg_mean']:.3f}; "
        f"E: Z {ctfe['yaw4dof_z_rmse_m']:.3f} vs {nte['yaw4dof_z_rmse_m']:.3f}, P90 {ctfe['moving_tilt_p90_deg']:.3f} vs {nte['moving_tilt_p90_deg']:.3f}",
        "all 4 strictly better",
        g3_pass,
        "outputs/tr/{CTF_M,ABL_noTheta_M,CTF_E,ABL_noTheta_E}/",
    )

    # ---- G4: PG1-M (3-rep mean) ----
    c0p, ctfp = summary["C0_PG"], summary["CTF_PG"]
    add_gate("G4_drot", "G4", "PG1-M CTF max||drot||(t>=10s) <= 1.0 deg",
             f"{ctfp['drot_max_after_10s_deg_max']:.4f} deg", "<= 1.0000 deg",
             ctfp["drot_max_after_10s_deg_max"] <= 1.0, "outputs/tr/CTF_PG/")
    add_gate("G4_Z", "G4", "PG1-M CTF Z <= 1.05 x C0_PG",
             f"{ctfp['yaw4dof_z_rmse_m']:.4f} m ({ctfp['yaw4dof_z_rmse_m']/c0p['yaw4dof_z_rmse_m']:.4f}x)",
             f"<= {1.05*c0p['yaw4dof_z_rmse_m']:.4f} m (1.05x)",
             ctfp["yaw4dof_z_rmse_m"] <= 1.05 * c0p["yaw4dof_z_rmse_m"], "outputs/tr/{CTF_PG,C0_PG}/")
    add_gate("G4_RPE", "G4", "PG1-M CTF RPE <= 1.15 x C0_PG",
             f"{ctfp['rpe_100m_m']:.4f} m ({ctfp['rpe_100m_m']/c0p['rpe_100m_m']:.4f}x)",
             f"<= {1.15*c0p['rpe_100m_m']:.4f} m (1.15x)",
             ctfp["rpe_100m_m"] <= 1.15 * c0p["rpe_100m_m"], "outputs/tr/{CTF_PG,C0_PG}/")

    # ---- Overall Conclusion (3-way) ----
    p0_pass = all(g["pass"] for g in gates if g["group"] == "P0")
    g1_pass = all(g["pass"] for g in gates if g["group"] == "G1")
    g2_pass = all(g["pass"] for g in gates if g["group"] == "G2")
    g4_pass = all(g["pass"] for g in gates if g["group"] == "G4")
    failed = [g["id"] for g in gates if not g["pass"]]

    if p0_pass and g1_pass and g2_pass and g3_pass and g4_pass:
        conclusion = "值得做 T-RO 级重设计"
    elif p0_pass and g1_pass and g2_pass and g4_pass and (not g3_pass):
        conclusion = "Θ 无净收益（主线 VAG 即可）"
    else:
        conclusion = "原型不成立"

    verdict = {
        "host": "9950x",
        "prelock_spec": "experiments/tr-prototype/prelock/PRELOCK_TR.md",
        "prelock_sha256": actual_sha,
        "prelock_match": prelock_match,
        "binary_sha256": bin_sha,
        "gt_cal": "odyssey",
        "overall_verdict": "PASS" if not failed else "FAIL",
        "conclusion": conclusion,
        "failed_gates": failed,
        "gates": gates,
        "summary": summary,
        "runs": data,
    }
    (OUT_ROOT / "verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")

    # Write concise markdown summary
    lines = [
        "# TR-R 判定报告（PRELOCK_TR.md 锁定口径）",
        "",
        f"- **主机**: 9950x（容器 `lio-lab`，`/project`）",
        f"- **预锁校验**: `{actual_sha}` (match={prelock_match})",
        f"- **二进制**: `{bin_sha}`",
        f"- **总判定**: **{verdict['overall_verdict']}** | **结论三选一**: **{conclusion}**",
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
        "## 各配置汇总",
        "",
        "| 配置 | 序列 | n | Z (m) | XY (m) | 100m RPE (m) | tilt_drift_max (°) | 运动段 P90 (°) | t≥60s max (°) | NEES 中位 (均值) | max‖Δrot‖(t≥10s, °) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |",
    ]
    for gname, s in summary.items():
        nees_s = f"{s['nees_median_mean']:.3f} ({s['nees_mean_mean']:.3f})" if s["nees_median_mean"] is not None else "—"
        p90_s = f"{s['moving_tilt_p90_deg']:.3f}" if s["moving_tilt_p90_deg"] is not None else "—"
        m60_s = f"{s['post60_tilt_max_deg']:.3f}" if s["post60_tilt_max_deg"] is not None else "—"
        lines.append(
            f"| {gname} | {s['seq']} | {s['n']} | {s['yaw4dof_z_rmse_m']:.4f} | {s['yaw4dof_xy_rmse_m']:.4f} | "
            f"{s['rpe_100m_m']:.4f} | {s['tilt_drift_max_deg_mean']:.3f} | {p90_s} | {m60_s} | {nees_s} | {s['drot_max_after_10s_deg_max']:.4f} |"
        )

    lines += [
        "",
        "## Beltway1-E 逐种子对比（P90 / Z / NEES 中位 / t≥60s max）",
        "",
        "| Seed | C0 Z / P90 | V2 Z / P90 | CTF Z / P90 / NEES_med / t≥60 max | ABL_noTheta Z / P90 / NEES_med |",
        "| --- | --- | --- | --- | --- |",
    ]
    for i, seed in enumerate(SEEDS):
        c0r, v2r, ctfr, ntr = data["C0_E"][i], data["V2_E"][i], data["CTF_E"][i], data["ABL_noTheta_E"][i]
        lines.append(
            f"| {seed} | {c0r['yaw4dof_z_rmse_m']:.3f}m / {c0r['moving_tilt_p90_deg']:.3f}° | "
            f"{v2r['yaw4dof_z_rmse_m']:.3f}m / {v2r['moving_tilt_p90_deg']:.3f}° | "
            f"{ctfr['yaw4dof_z_rmse_m']:.3f}m / {ctfr['moving_tilt_p90_deg']:.3f}° / {ctfr['nees_median']:.3f} / {ctfr['post60_tilt_max_deg']:.3f}° | "
            f"{ntr['yaw4dof_z_rmse_m']:.3f}m / {ntr['moving_tilt_p90_deg']:.3f}° / {ntr['nees_median']:.3f} |"
        )

    (OUT_ROOT / "verdict_summary.md").write_text("\n".join(lines) + "\n")
    print(f"Wrote {OUT_ROOT / 'verdict.json'} and {OUT_ROOT / 'verdict_summary.md'}")
    print(f"VERDICT: {verdict['overall_verdict']} | CONCLUSION: {conclusion} | FAILED: {failed}")


if __name__ == "__main__":
    main()
