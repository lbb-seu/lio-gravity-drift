#!/usr/bin/env python3
"""Offline NEES diagnosis for IE-1 automotive scenario (IE2-C).

Read-only analysis of outputs/ie/{IE_E,IE_M}, GT, and outputs/tr/data.
Matches NEES definition in scripts/ie/judge_ie.py.
"""
import csv
import json
import math
import os
import pathlib
import sys
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R

REPO = pathlib.Path("/project")
OUT_IE = REPO / "outputs/ie"
OUT_DIR = REPO / "outputs/ie2c"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
SEEDS = [11, 22, 33, 44, 55]

G_ACC = 9.81
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
DPH2RADS = DEG2RAD / 3600.0
RADS2DPH = 1.0 / DPH2RADS
MPS2_TO_MG = 1.0 / (G_ACC * 1e-3)


def tilt_err_from_up(u_W: np.ndarray) -> np.ndarray:
    u = u_W / np.linalg.norm(u_W)
    horiz = math.hypot(float(u[0]), float(u[1]))
    if horiz < 1e-12:
        return np.zeros(2, dtype=np.float64)
    ang = math.atan2(horiz, float(u[2]))
    s = ang / horiz
    return np.array([float(u[1]) * s, -float(u[0]) * s], dtype=np.float64)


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


def reproduce_injected_biases() -> Tuple[np.ndarray, Dict[int, dict]]:
    """Exact reproduction of inject_imu.py noiseless b_a(t) and b_g(t) per seed."""
    src_imu = DATASET_ROOT / "Beltway1/m300/imu.txt"
    ts_ns = []
    with open(src_imu, "r") as f:
        for line in f:
            s = line.strip()
            if s:
                ts_ns.append(int(s.split()[0]))
    ts_ns = np.array(ts_ns, dtype=np.int64)
    ts_s = ts_ns * 1e-9
    n = len(ts_ns)
    dt = np.empty(n, dtype=np.float64)
    diffs = np.diff(ts_ns) * 1e-9
    med_dt = float(np.median(diffs[diffs > 0]))
    dt[0] = med_dt
    dt[1:] = np.where(diffs > 1e-6, diffs, med_dt)

    ACC_CONST_MAG = 6.0e-3 * G_ACC
    ACC_OU_SIGMA = 3.0e-3 * G_ACC
    ACC_OU_TAU = 600.0
    GYR_CONST_SIGMA = 5.0 * DPH2RADS
    GYR_OU_SIGMA = 3.0 * DPH2RADS
    GYR_OU_TAU = 300.0
    ARW_RAD_SQRTS = (0.2 * DEG2RAD) / 60.0

    biases = {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        az = float(rng.uniform(0.0, 2.0 * math.pi))
        b_a_const = np.array([ACC_CONST_MAG * math.cos(az), ACC_CONST_MAG * math.sin(az), 0.0], dtype=np.float64)
        b_a_ou_2 = generate_ou(rng, dt, ACC_OU_SIGMA, ACC_OU_TAU, 2)
        b_a_ou = np.column_stack([b_a_ou_2, np.zeros(n)])
        b_a_tot = b_a_const[None, :] + b_a_ou

        b_g_const = rng.normal(0.0, GYR_CONST_SIGMA, size=3)
        b_g_ou = generate_ou(rng, dt, GYR_OU_SIGMA, GYR_OU_TAU, 3)
        b_g_tot = b_g_const[None, :] + b_g_ou
        _ = (ARW_RAD_SQRTS / np.sqrt(dt))[:, None] * rng.normal(0.0, 1.0, size=(n, 3))

        biases[seed] = {
            "az_deg": math.degrees(az),
            "b_a_const": b_a_const,
            "b_a_ou": b_a_ou,
            "b_a_tot": b_a_tot,
            "b_g_const": b_g_const,
            "b_g_ou": b_g_ou,
            "b_g_tot": b_g_tot,
        }
    return ts_s, biases


def load_gt() -> dict:
    sd = DATASET_ROOT / "Beltway1"
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    dR_cal, cal_sha = load_gt_cal("odyssey", seq="Beltway1")
    dt = np.diff(gt_t)
    dp = np.linalg.norm(np.diff(p_lvl, axis=0), axis=1)
    spd = np.zeros(len(gt_t), dtype=np.float64)
    valid_dt = dt > 1e-6
    spd[1:][valid_dt] = dp[valid_dt] / dt[valid_dt]
    spd[0] = spd[1] if len(spd) > 1 else 0.0
    yaw = np.arctan2(R_lvl[:, 1, 0], R_lvl[:, 0, 0])
    return {
        "gt_t": gt_t,
        "t0": float(gt_t[0]),
        "p_lvl": p_lvl,
        "R_lvl": R_lvl,
        "dR_cal": dR_cal,
        "speed_gt": spd,
        "yaw_gt": yaw,
    }


def spearman(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 5 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return float("nan")
    rx = np.argsort(np.argsort(x)).astype(np.float64)
    ry = np.argsort(np.argsort(y)).astype(np.float64)
    return float(np.corrcoef(rx, ry)[0, 1])


def pearson(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 5 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def analyze_run(run_dir: pathlib.Path, gt: dict, ts_imu: np.ndarray = None, inj: dict = None) -> List[dict]:
    rows = list(csv.DictReader(open(run_dir / "ie_diag.csv", "r")))
    t_d = np.array([float(r["t_end"]) for r in rows], dtype=np.float64)
    ie, ig = associate(t_d, gt["gt_t"], 0.05)

    dR_cal = gt["dR_cal"]
    R_lvl = gt["R_lvl"]
    r_eval_floor = (0.05 * DEG2RAD) ** 2

    recs = []
    bg_hat_0 = np.array([float(rows[0]["b_gx"]), float(rows[0]["b_gy"]), float(rows[0]["b_gz"])])

    for i_e, i_g in zip(ie, ig):
        t_rel = float(gt["gt_t"][i_g] - gt["t0"])
        if 42.9 <= t_rel <= 44.9:
            continue
        r = rows[i_e]
        spd = float(gt["speed_gt"][i_g])
        q = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])]], dtype=np.float64)
        R_est = quat_xyzw_to_R(q)[0]
        R_est_cal = R_est @ dR_cal
        u_true_W = R_est_cal @ R_lvl[i_g, 2, :]
        e_W = tilt_err_from_up(u_true_W)
        e_B3 = R_est.T @ np.array([e_W[0], e_W[1], 0.0])

        P3 = np.array([
            [float(r["P_3"]), float(r["P_rot_34"]), float(r["P_rot_35"])],
            [float(r["P_rot_34"]), float(r["P_4"]), float(r["P_rot_45"])],
            [float(r["P_rot_35"]), float(r["P_rot_45"]), float(r["P_5"])],
        ], dtype=np.float64)
        P_th = (R_est @ P3 @ R_est.T)[:2, :2]
        R2 = R_est[:2, :2]
        wx = float(r["omega_x"])
        wy = float(r["omega_y"])
        wz = float(r["omega_z"])
        W_body = np.diag([(0.004 * wx) ** 2, (0.004 * wy) ** 2])
        R_eval = r_eval_floor * np.eye(2) + R2 @ W_body @ R2.T
        S = P_th + R_eval

        nees = 0.5 * float(e_W @ np.linalg.solve(S, e_W))
        nees_no_reval = 0.5 * float(e_W @ np.linalg.solve(P_th, e_W))

        ba_hat = np.array([float(r["b_ax"]), float(r["b_ay"]), float(r["b_az"])])
        bg_hat = np.array([float(r["b_gx"]), float(r["b_gy"]), float(r["b_gz"])])
        theta = np.array([float(r["theta_x"]), float(r["theta_y"])])
        P_ba = np.array([float(r["P_18"]), float(r["P_19"]), float(r["P_20"])])
        P_bg = np.array([float(r["P_15"]), float(r["P_16"]), float(r["P_17"])])
        P_theta = np.array([float(r["P_21"]), float(r["P_22"])])
        innov_pre = np.array([float(r["innov_pre_x"]), float(r["innov_pre_y"]), float(r["innov_pre_z"])])
        innov_post = np.array([float(r["innov_post_x"]), float(r["innov_post_y"]), float(r["innov_post_z"])])
        gate = float(r["gate"])
        ready = int(r["ready"])
        yaw_est = math.atan2(R_est[1, 0], R_est[0, 0])

        if inj is not None and ts_imu is not None:
            k_imu = int(np.clip(np.searchsorted(ts_imu, float(r["t_end"])), 0, len(ts_imu) - 1))
            ba_inj = inj["b_a_tot"][k_imu]
            bg_inj = inj["b_g_tot"][k_imu]
            bg_inj_0 = inj["b_g_tot"][0]
        else:
            ba_inj = np.zeros(3)
            bg_inj = np.zeros(3)
            bg_inj_0 = np.zeros(3)

        db_a = ba_inj - ba_hat
        db_a_W = R_est @ db_a
        e_W_from_ba = np.array([-db_a_W[1] / G_ACC, db_a_W[0] / G_ACC])

        recs.append({
            "t_rel": t_rel,
            "spd": spd,
            "wz": wz,
            "yaw_est": yaw_est,
            "yaw_gt": float(gt["yaw_gt"][i_g]),
            "e_W": e_W,
            "e_B": e_B3[:2],
            "e_W_from_ba": e_W_from_ba,
            "P_th": P_th,
            "R_eval": R_eval,
            "S": S,
            "nees": nees,
            "nees_no_reval": nees_no_reval,
            "ba_hat": ba_hat,
            "ba_inj": ba_inj,
            "db_a": db_a,
            "bg_hat": bg_hat,
            "bg_inj": bg_inj,
            "bg_hat_0": bg_hat_0,
            "bg_inj_0": bg_inj_0,
            "theta": theta,
            "P_ba": P_ba,
            "P_bg": P_bg,
            "P_theta": P_theta,
            "innov_pre": innov_pre,
            "innov_post": innov_post,
            "gate": gate,
            "ready": ready,
        })
    return recs


def summarize_recs(name: str, recs: List[dict], is_E: bool) -> dict:
    m = np.array([r["t_rel"] >= 30.0 and r["spd"] >= 0.5 for r in recs])
    m_stat = np.array([r["t_rel"] >= 30.0 and r["spd"] < 0.5 for r in recs])

    t = np.array([r["t_rel"] for r in recs])
    spd = np.array([r["spd"] for r in recs])
    wz = np.array([r["wz"] for r in recs])
    nees = np.array([r["nees"] for r in recs])
    nees_nr = np.array([r["nees_no_reval"] for r in recs])
    e_W = np.array([r["e_W"] for r in recs])
    e_B = np.array([r["e_B"] for r in recs])
    e_W_ba = np.array([r["e_W_from_ba"] for r in recs])
    e_norm = np.linalg.norm(e_W, axis=1)
    e_ba_norm = np.linalg.norm(e_W_ba, axis=1)
    e_res = e_W - e_W_ba
    e_res_norm = np.linalg.norm(e_res, axis=1)

    tr_P = np.array([np.trace(r["P_th"]) for r in recs])
    tr_R = np.array([np.trace(r["R_eval"]) for r in recs])
    tr_S = np.array([np.trace(r["S"]) for r in recs])
    sig_P_deg = np.sqrt(0.5 * tr_P) * RAD2DEG
    sig_R_deg = np.sqrt(0.5 * tr_R) * RAD2DEG
    sig_S_deg = np.sqrt(0.5 * tr_S) * RAD2DEG

    ba_hat = np.array([r["ba_hat"] for r in recs])
    ba_inj = np.array([r["ba_inj"] for r in recs])
    db_a = np.array([r["db_a"] for r in recs])
    bg_hat = np.array([r["bg_hat"] for r in recs])
    bg_inj = np.array([r["bg_inj"] for r in recs])
    # Also compute bg error relative to t=0 (removes m300 native bg)
    bg_hat_rel = bg_hat - recs[0]["bg_hat_0"][None, :]
    bg_inj_rel = bg_inj - recs[0]["bg_inj_0"][None, :]
    bg_err_rel = bg_hat_rel - bg_inj_rel

    theta = np.array([r["theta"] for r in recs])
    P_ba = np.array([r["P_ba"] for r in recs])
    P_bg = np.array([r["P_bg"] for r in recs])
    P_theta = np.array([r["P_theta"] for r in recs])
    innov_pre = np.array([r["innov_pre"] for r in recs])
    gate = np.array([r["gate"] for r in recs])
    ready = np.array([r["ready"] for r in recs])

    nees_res = np.array([0.5 * float(e_res[i] @ np.linalg.solve(recs[i]["S"], e_res[i])) for i in range(len(recs))])
    nees_ba = 0.5 * ((db_a[:, 0] ** 2) / P_ba[:, 0] + (db_a[:, 1] ** 2) / P_ba[:, 1])

    sigma_vsm_rad = 0.3182 * DEG2RAD
    R_g_xy_base = (G_ACC * sigma_vsm_rad) ** 2 * 7.0
    m_grav = m & (ready == 1) & (gate > 0.1)
    if np.any(m_grav):
        R_g_xy = R_g_xy_base / gate[m_grav]
        innov_xy_rms = float(np.sqrt(np.mean(np.sum(innov_pre[m_grav, :2] ** 2, axis=1) / 2.0)))
        nis_grav_med = float(np.median(0.5 * np.sum(innov_pre[m_grav, :2] ** 2, axis=1) / R_g_xy))
        nis_grav_mean = float(np.mean(0.5 * np.sum(innov_pre[m_grav, :2] ** 2, axis=1) / R_g_xy))
    else:
        innov_xy_rms = nis_grav_med = nis_grav_mean = float("nan")

    win_edges = [(5, 30), (30, 60), (60, 90), (90, 120), (120, 150), (150, 180), (180, 250)]
    windows = []
    for a, b in win_edges:
        mw = (t >= a) & (t < b) & (spd >= 0.5)
        if np.any(mw):
            windows.append({
                "win": f"{a}-{b}s",
                "n": int(np.sum(mw)),
                "nees_med": round(float(np.median(nees[mw])), 3),
                "e_rms_deg": round(float(np.sqrt(np.mean(e_norm[mw] ** 2)) * RAD2DEG), 4),
                "sig_S_deg": round(float(np.mean(sig_S_deg[mw])), 4),
                "sig_P_deg": round(float(np.mean(sig_P_deg[mw])), 4),
                "db_a_rms_mg": round(float(np.sqrt(np.mean(np.sum(db_a[mw, :2] ** 2, axis=1))) * MPS2_TO_MG), 3),
                "ba_hat_xy_mg": [round(float(np.mean(ba_hat[mw, 0]) * MPS2_TO_MG), 2), round(float(np.mean(ba_hat[mw, 1]) * MPS2_TO_MG), 2)],
                "ba_inj_xy_mg": [round(float(np.mean(ba_inj[mw, 0]) * MPS2_TO_MG), 2), round(float(np.mean(ba_inj[mw, 1]) * MPS2_TO_MG), 2)],
                "sig_ba_mg": round(float(np.mean(np.sqrt(0.5 * (P_ba[mw, 0] + P_ba[mw, 1]))) * MPS2_TO_MG), 3),
                "theta_rms_deg": round(float(np.sqrt(np.mean(np.sum(theta[mw] ** 2, axis=1))) * RAD2DEG), 3),
                "nees_res_med": round(float(np.median(nees_res[mw])), 3),
            })

    m_turn = m & (np.abs(wz) >= 0.05)
    m_straight = m & (np.abs(wz) < 0.05)
    m_fast = m & (spd >= 8.0)
    m_slow = m & (spd < 8.0)

    corrs = {
        "abs_wz": round(spearman(nees[m], np.abs(wz[m])), 3),
        "speed": round(spearman(nees[m], spd[m]), 3),
        "db_a_norm": round(spearman(nees[m], np.linalg.norm(db_a[m, :2], axis=1)), 3),
        "bg_err_rel_xy": round(spearman(nees[m], np.linalg.norm(bg_err_rel[m, :2], axis=1)), 3),
        "theta_norm": round(spearman(nees[m], np.linalg.norm(theta[m], axis=1)), 3),
        "sig_P": round(spearman(nees[m], sig_P_deg[m]), 3),
        "gate": round(spearman(nees[m], gate[m]), 3),
        "t_rel": round(spearman(nees[m], t[m]), 3),
    }

    if is_E:
        r2_ba_x = pearson(e_W[m, 0], e_W_ba[m, 0])
        r2_ba_y = pearson(e_W[m, 1], e_W_ba[m, 1])
        var_tot = float(np.mean(np.sum(e_W[m] ** 2, axis=1)))
        var_res = float(np.mean(np.sum(e_res[m] ** 2, axis=1)))
        frac_explained_by_ba = 1.0 - var_res / max(var_tot, 1e-18)
    else:
        r2_ba_x = r2_ba_y = frac_explained_by_ba = float("nan")

    return {
        "name": name,
        "n_judge": int(np.sum(m)),
        "nees_med": round(float(np.median(nees[m])), 4),
        "nees_mean": round(float(np.mean(nees[m])), 4),
        "nees_no_reval_med": round(float(np.median(nees_nr[m])), 4),
        "nees_res_no_ba_med": round(float(np.median(nees_res[m])), 4),
        "nees_stat_med": round(float(np.median(nees[m_stat])), 4) if np.any(m_stat) else None,
        "nees_turn_med": round(float(np.median(nees[m_turn])), 4) if np.any(m_turn) else None,
        "nees_straight_med": round(float(np.median(nees[m_straight])), 4) if np.any(m_straight) else None,
        "nees_fast_med": round(float(np.median(nees[m_fast])), 4) if np.any(m_fast) else None,
        "nees_slow_med": round(float(np.median(nees[m_slow])), 4) if np.any(m_slow) else None,
        "e_rms_deg": round(float(np.sqrt(np.mean(e_norm[m] ** 2)) * RAD2DEG), 4),
        "e_ba_rms_deg": round(float(np.sqrt(np.mean(e_ba_norm[m] ** 2)) * RAD2DEG), 4),
        "e_res_rms_deg": round(float(np.sqrt(np.mean(e_res_norm[m] ** 2)) * RAD2DEG), 4),
        "e_B_mean_deg": [round(float(np.mean(e_B[m, 0]) * RAD2DEG), 4), round(float(np.mean(e_B[m, 1]) * RAD2DEG), 4)],
        "e_B_std_deg": [round(float(np.std(e_B[m, 0]) * RAD2DEG), 4), round(float(np.std(e_B[m, 1]) * RAD2DEG), 4)],
        "sig_P_1axis_deg": round(float(np.sqrt(np.mean(0.5 * tr_P[m])) * RAD2DEG), 4),
        "sig_R_1axis_deg": round(float(np.sqrt(np.mean(0.5 * tr_R[m])) * RAD2DEG), 4),
        "sig_S_1axis_deg": round(float(np.sqrt(np.mean(0.5 * tr_S[m])) * RAD2DEG), 4),
        "reval_frac_of_S": round(float(np.mean(tr_R[m] / tr_S[m])), 4),
        "ba_err_rms_mg": round(float(np.sqrt(np.mean(np.sum(db_a[m, :2] ** 2, axis=1))) * MPS2_TO_MG), 3),
        "ba_err_mean_mg": [round(float(np.mean(db_a[m, 0]) * MPS2_TO_MG), 3), round(float(np.mean(db_a[m, 1]) * MPS2_TO_MG), 3)],
        "sig_ba_1axis_mg": round(float(np.sqrt(np.mean(0.5 * (P_ba[m, 0] + P_ba[m, 1]))) * MPS2_TO_MG), 3),
        "nees_ba_med": round(float(np.median(nees_ba[m])), 3),
        "bg_err_rel_rms_dph": round(float(np.sqrt(np.mean(np.sum(bg_err_rel[m, :2] ** 2, axis=1))) * RADS2DPH), 2),
        "sig_bg_1axis_dph": round(float(np.sqrt(np.mean(0.5 * (P_bg[m, 0] + P_bg[m, 1]))) * RADS2DPH), 2),
        "theta_rms_deg": round(float(np.sqrt(np.mean(np.sum(theta[m] ** 2, axis=1))) * RAD2DEG), 3),
        "sig_theta_1axis_deg": round(float(np.sqrt(np.mean(0.5 * (P_theta[m, 0] + P_theta[m, 1]))) * RAD2DEG), 4),
        "innov_xy_rms_mps2": round(innov_xy_rms, 4),
        "Rg_xy_base_std_mps2": round(math.sqrt(R_g_xy_base), 4),
        "nis_grav_med": round(nis_grav_med, 4),
        "nis_grav_mean": round(nis_grav_mean, 4),
        "corr_eW_ba_x": round(r2_ba_x, 3) if not math.isnan(r2_ba_x) else None,
        "corr_eW_ba_y": round(r2_ba_y, 3) if not math.isnan(r2_ba_y) else None,
        "frac_var_explained_by_ba": round(frac_explained_by_ba, 3) if not math.isnan(frac_explained_by_ba) else None,
        "spearman_nees": corrs,
        "windows": windows,
    }


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    gt = load_gt()
    ts_imu, biases = reproduce_injected_biases()

    results = {"IE_M": {}, "IE_E": {}}

    print("=== IE_M ===")
    for rep in (1, 2, 3):
        recs = analyze_run(OUT_IE / f"IE_M/rep{rep}", gt)
        s = summarize_recs(f"IE_M_rep{rep}", recs, is_E=False)
        results["IE_M"][f"rep{rep}"] = s
        print(
            f"rep{rep}: NEES_med={s['nees_med']:.4f} (no_Reval={s['nees_no_reval_med']:.4f}) | "
            f"e_rms={s['e_rms_deg']:.4f}deg | sig_P={s['sig_P_1axis_deg']:.4f}deg "
            f"sig_R={s['sig_R_1axis_deg']:.4f}deg sig_S={s['sig_S_1axis_deg']:.4f}deg | "
            f"NIS_grav_med={s['nis_grav_med']:.3f}"
        )

    print("\n=== IE_E ===")
    for seed in SEEDS:
        recs = analyze_run(OUT_IE / f"IE_E/seed_{seed}", gt, ts_imu, biases[seed])
        s = summarize_recs(f"IE_E_s{seed}", recs, is_E=True)
        results["IE_E"][str(seed)] = s
        print(
            f"seed {seed}: NEES_med={s['nees_med']:.4f} (no_Reval={s['nees_no_reval_med']:.4f}, "
            f"no_ba_err={s['nees_res_no_ba_med']:.4f}) | e_rms={s['e_rms_deg']:.4f} "
            f"e_ba={s['e_ba_rms_deg']:.4f} e_res={s['e_res_rms_deg']:.4f} deg | "
            f"sig_P={s['sig_P_1axis_deg']:.4f} sig_S={s['sig_S_1axis_deg']:.4f} deg | "
            f"ba_err_rms={s['ba_err_rms_mg']:.2f}mg (sig_ba={s['sig_ba_1axis_mg']:.2f}mg, "
            f"NEES_ba={s['nees_ba_med']:.2f}) | corr(eW,ba)=({s['corr_eW_ba_x']},{s['corr_eW_ba_y']}) "
            f"R2_ba={s['frac_var_explained_by_ba']}"
        )

    print("\n=== Regimes (IE_E) ===")
    for seed in SEEDS:
        s = results["IE_E"][str(seed)]
        print(
            f"seed {seed}: turn={s['nees_turn_med']} straight={s['nees_straight_med']} "
            f"stat={s['nees_stat_med']} fast={s['nees_fast_med']} slow={s['nees_slow_med']} | "
            f"NIS_grav_med={s['nis_grav_med']} (innov_rms={s['innov_xy_rms_mps2']}, Rg_std={s['Rg_xy_base_std_mps2']})"
        )

    print("\n=== Spearman corr with NEES (IE_E) ===")
    for seed in SEEDS:
        s = results["IE_E"][str(seed)]
        print(f"seed {seed}: {s['spearman_nees']}")

    print("\n=== Time Windows (IE_E) ===")
    for seed in SEEDS:
        print(f"--- seed {seed} ---")
        for w in results["IE_E"][str(seed)]["windows"]:
            print(
                f"  {w['win']:8s} n={w['n']:3d} NEES={w['nees_med']:6.2f} (res={w['nees_res_med']:5.2f}) "
                f"e={w['e_rms_deg']:.3f}deg sigP={w['sig_P_deg']:.3f}deg db_a={w['db_a_rms_mg']:4.2f}mg "
                f"sig_ba={w['sig_ba_mg']:.2f}mg ba_hat={w['ba_hat_xy_mg']} ba_inj={w['ba_inj_xy_mg']} "
                f"th={w['theta_rms_deg']:.2f}deg"
            )

    (OUT_DIR / "diag_summary.json").write_text(json.dumps(results, indent=2) + "\n")
    print("\nSaved /project/outputs/ie2c/diag_summary.json")


if __name__ == "__main__":
    main()
