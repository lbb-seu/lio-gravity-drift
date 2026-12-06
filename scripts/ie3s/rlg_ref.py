#!/usr/bin/env python3
"""Reusable Pure RLG Strapdown Attitude Reference for PG1 (and Beltway1).

Copied from scripts/ie3/rlg_ref.py (sha 72cfc7f1431dff0fff716db9f70940fe03845afed1814b29510f5023f4bf02ce).
Host: 9950x (container lio-lab, /project).
Zero-bias-subtraction Earth-rotation-compensated RLG strapdown integration,
anchored at open-sky static roof window ([111, 118]s for ParkingGarage1, [155, 180]s for Beltway1).
Report-only reference for PG1 NEES, 100m RPE, and convergence diagnostics (not a verdict gate).
"""
import argparse
import csv
import json
import math
import os
import pathlib
import sys
from typing import Dict, Optional

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")

from eval_odyssey import align_vec_to_z, associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R
from metrics_step1 import rpe_100m

ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}
REPO = pathlib.Path("/project")
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi


def exp_so3(w: np.ndarray) -> np.ndarray:
    ang2 = float(np.dot(w, w))
    K = np.array([
        [0.0, -w[2], w[1]],
        [w[2], 0.0, -w[0]],
        [-w[1], w[0], 0.0],
    ], dtype=np.float64)
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def tilt_err_from_up(u_W: np.ndarray) -> np.ndarray:
    u = u_W / np.linalg.norm(u_W)
    horiz = math.hypot(float(u[0]), float(u[1]))
    if horiz < 1e-12:
        return np.zeros(2, dtype=np.float64)
    ang = math.atan2(horiz, float(u[2]))
    s = ang / horiz
    return np.array([float(u[1]) * s, -float(u[0]) * s], dtype=np.float64)


def _load_ie_diag_dict(path: pathlib.Path) -> Dict[str, np.ndarray]:
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def build_pure_rlg_ref(
    seq: str = "ParkingGarage1",
    dataset_root: pathlib.Path = DATASET_ROOT,
) -> dict:
    """Construct pure zero-bias-subtraction Earth-rotation-compensated RLG attitude reference."""
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Disallowed sequence: {seq}")
    sd = pathlib.Path(dataset_root) / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    lt = np.loadtxt(sd / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    dR_cal, cal_sha = load_gt_cal("odyssey", seq=seq)
    t_rel = gt_t - gt_t[0]

    dt = np.diff(gt_t)
    dp = np.linalg.norm(np.diff(p_lvl, axis=0), axis=1)
    spd = np.zeros(len(gt_t), dtype=np.float64)
    valid_dt = dt > 1e-6
    spd[1:][valid_dt] = dp[valid_dt] / dt[valid_dt]
    spd[0] = spd[1] if len(spd) > 1 else 0.0

    ref_imu = np.loadtxt(sd / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_gyr = ref_imu[:, 8:11]
    ref_acc = ref_imu[:, 14:17]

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
    w_E_enu = np.array([0.0, omega_E * math.cos(lat0 * DEG2RAD), omega_E * math.sin(lat0 * DEG2RAD)])
    R3 = np.eye(3)
    R3[:2, :2] = R_gt_to_enu
    w_E_gtW = R3.T @ w_E_enu

    # Anchor at static open-sky frame (leveling anchor using ref_acc gravity)
    k_anc = int(np.searchsorted(t_rel, 160.0 if seq == "Beltway1" else 114.5))
    t0_s, t1_s = (155.0, 180.0) if seq == "Beltway1" else (111.0, 118.0)
    m_st = (t_rel >= t0_s) & (t_rel <= t1_s)
    ks_st = np.where(m_st)[0]
    mr = (ref_t >= gt_t[ks_st[0]]) & (ref_t <= gt_t[ks_st[-1]])
    f_st = ref_acc[mr].mean(0)
    u_st_W = R_lvl[k_anc] @ (f_st / np.linalg.norm(f_st))
    R_anc_fix = align_vec_to_z(u_st_W)
    R_anc = R_anc_fix @ R_lvl[k_anc]

    n = len(gt_t)
    dR_comp = np.repeat(np.eye(3)[None, :, :], n - 1, axis=0)
    for k in range(n - 1):
        i0 = int(np.searchsorted(ref_t, gt_t[k]))
        i1 = int(np.searchsorted(ref_t, gt_t[k + 1]))
        w_E_b = R_lvl[k].T @ w_E_gtW
        dR = np.eye(3)
        for i in range(max(0, i0), min(len(ref_t) - 1, i1)):
            dt_i = ref_t[i + 1] - ref_t[i]
            if 0 < dt_i < 0.05:
                w_c = 0.5 * (ref_gyr[i] + ref_gyr[i + 1]) - w_E_b
                dR = dR @ exp_so3(w_c * dt_i)
        dR_comp[k] = dR

    R_rlg = np.zeros_like(R_lvl)
    R_rlg[k_anc] = R_anc
    for k in range(k_anc, n - 1):
        R_rlg[k + 1] = R_rlg[k] @ dR_comp[k]
    for k in range(k_anc - 1, -1, -1):
        R_rlg[k] = R_rlg[k + 1] @ dR_comp[k].T

    e_gt_vs_rlg = np.array([tilt_err_from_up(R_lvl[k] @ R_rlg[k, 2, :]) * RAD2DEG for k in range(n)])
    return {
        "seq": seq,
        "gt_t": gt_t,
        "t0": float(gt_t[0]),
        "t_rel": t_rel,
        "lidar_t0": float(lt[0]),
        "p_lvl": p_lvl,
        "R_lvl": R_lvl,
        "R_rlg": R_rlg,
        "dR_cal": dR_cal,
        "cal_sha": cal_sha,
        "speed_gt": spd,
        "gt_vs_rlg_rms_deg": round(float(math.sqrt(np.mean(np.sum(e_gt_vs_rlg ** 2, axis=1)))), 4),
        "gt_vs_rlg_med_deg": round(float(np.median(np.linalg.norm(e_gt_vs_rlg, axis=1))), 4),
        "gt_vs_rlg_max_deg": round(float(np.linalg.norm(e_gt_vs_rlg, axis=1).max()), 4),
    }


def compute_rlg_nees(
    run_dir: pathlib.Path,
    rlg_ref: dict,
    t_min_s: float = 30.0,
    v_min: float = 0.5,
) -> dict:
    """Compute IE NEES and tilt error against pure RLG attitude reference (and GT for comparison)."""
    diag_path = pathlib.Path(run_dir) / "ie_diag.csv"
    if not diag_path.exists():
        return {}
    diag = _load_ie_diag_dict(diag_path)
    if not diag:
        return {}

    gt_t = rlg_ref["gt_t"]
    R_lvl = rlg_ref["R_lvl"]
    R_rlg = rlg_ref["R_rlg"]
    dR_cal = rlg_ref["dR_cal"]
    t_d = diag["t_end"]
    ie, ig = associate(t_d, gt_t, 0.05)
    t_rel = gt_t[ig] - gt_t[0]
    spd = rlg_ref["speed_gt"][ig]

    q = np.column_stack([diag["q_x"][ie], diag["q_y"][ie], diag["q_z"][ie], diag["q_w"][ie]])
    R_est = quat_xyzw_to_R(q)
    R_est_cal = np.einsum("nij,jk->nik", R_est, dR_cal)

    r_eval_floor = (0.05 * DEG2RAD) ** 2
    eW_gt = np.zeros((len(ie), 2), dtype=np.float64)
    eW_rlg = np.zeros((len(ie), 2), dtype=np.float64)
    nees_gt = np.zeros(len(ie), dtype=np.float64)
    nees_rlg = np.zeros(len(ie), dtype=np.float64)

    for k in range(len(ie)):
        i_e, i_g = ie[k], ig[k]
        ew1 = tilt_err_from_up(R_est_cal[k] @ R_lvl[i_g, 2, :])
        ew2 = tilt_err_from_up(R_est_cal[k] @ R_rlg[i_g, 2, :])
        eW_gt[k] = ew1 * RAD2DEG
        eW_rlg[k] = ew2 * RAD2DEG
        P3 = np.array([
            [diag["P_3"][i_e], diag["P_rot_34"][i_e], diag["P_rot_35"][i_e]],
            [diag["P_rot_34"][i_e], diag["P_4"][i_e], diag["P_rot_45"][i_e]],
            [diag["P_rot_35"][i_e], diag["P_rot_45"][i_e], diag["P_5"][i_e]],
        ], dtype=np.float64)
        P_th = (R_est[k] @ P3 @ R_est[k].T)[:2, :2]
        R2 = R_est[k, :2, :2]
        W_body = np.diag([(0.004 * diag["omega_x"][i_e]) ** 2, (0.004 * diag["omega_y"][i_e]) ** 2])
        R_eval = r_eval_floor * np.eye(2) + R2 @ W_body @ R2.T
        S = P_th + R_eval
        nees_gt[k] = 0.5 * float(ew1 @ np.linalg.solve(S, ew1))
        nees_rlg[k] = 0.5 * float(ew2 @ np.linalg.solve(S, ew2))

    mask = (t_rel >= t_min_s) & (spd >= v_min)
    if rlg_ref["seq"] == "Beltway1":
        mask &= ~((t_rel >= 42.9) & (t_rel <= 44.9))

    if not np.any(mask):
        return {
            "nees_rlg_median": None,
            "nees_rlg_mean": None,
            "nees_rlg_n": 0,
        }

    return {
        "nees_rlg_median": round(float(np.median(nees_rlg[mask])), 4),
        "nees_rlg_mean": round(float(np.mean(nees_rlg[mask])), 4),
        "nees_rlg_n": int(np.sum(mask)),
        "eW_rlg_med_deg": round(float(np.median(np.linalg.norm(eW_rlg[mask], axis=1))), 4),
        "eW_rlg_rms_deg": round(float(math.sqrt(np.mean(np.sum(eW_rlg[mask] ** 2, axis=1)))), 4),
        "eW_rlg_max_deg": round(float(np.linalg.norm(eW_rlg[mask], axis=1).max()), 4),
        "nees_gt_median": round(float(np.median(nees_gt[mask])), 4),
        "nees_gt_mean": round(float(np.mean(nees_gt[mask])), 4),
    }


def _to_se3(R_arr: np.ndarray, p_arr: np.ndarray) -> np.ndarray:
    n = len(p_arr)
    H = np.repeat(np.eye(4)[None, :, :], n, axis=0)
    H[:, :3, :3] = R_arr
    H[:, :3, 3] = p_arr
    return H


def compute_rlg_rpe_t5(
    tum_path: pathlib.Path,
    rlg_ref: dict,
    t_init_s: float = 5.0,
    delta: float = 100.0,
) -> dict:
    """Compute t >= T_init 100m RPE using pure RLG attitude + GT position (and GT attitude for cross-check)."""
    tum_path = pathlib.Path(tum_path)
    if not tum_path.exists():
        return {}
    T = np.loadtxt(tum_path)
    if T.ndim == 1:
        T = T[None, :]
    gt_t = rlg_ref["gt_t"]
    n = len(gt_t)
    idx = np.clip(np.searchsorted(gt_t, T[:, 0]), 1, n - 1)
    idx = np.where(np.abs(gt_t[idx - 1] - T[:, 0]) < np.abs(gt_t[idx] - T[:, 0]), idx - 1, idx)
    ok = np.abs(gt_t[idx] - T[:, 0]) < 0.02
    T = T[ok]
    idx = idx[ok]

    t_assoc = gt_t[idx]
    t_cut = rlg_ref["lidar_t0"] + t_init_s
    m = t_assoc >= t_cut
    if int(np.sum(m)) < 20:
        return {
            "rpe_100m_t5_rlg_m": float("nan"),
            "rpe_seg0_t5_rlg_m": float("nan"),
            "rpe_segs_t5_rlg_m": [],
            "rpe_100m_t5_gt_m": float("nan"),
            "rpe_segs_t5_gt_m": [],
        }

    T_s = T[m]
    idx_s = idx[m]
    dR_cal = rlg_ref["dR_cal"]
    R_e = np.einsum("nij,jk->nik", quat_xyzw_to_R(T_s[:, 4:8]), dR_cal)
    p_e = T_s[:, 1:4]
    E = _to_se3(R_e, p_e)
    G_gt = _to_se3(rlg_ref["R_lvl"][idx_s], rlg_ref["p_lvl"][idx_s])
    G_rlg = _to_se3(rlg_ref["R_rlg"][idx_s], rlg_ref["p_lvl"][idx_s])

    E = np.linalg.inv(E[0]) @ E
    G_gt = np.linalg.inv(G_gt[0]) @ G_gt
    G_rlg = np.linalg.inv(G_rlg[0]) @ G_rlg

    val_rlg, segs_rlg = rpe_100m(E, G_rlg, delta=delta)
    val_gt, segs_gt = rpe_100m(E, G_gt, delta=delta)
    seg0_rlg = float(segs_rlg[0][4]) if segs_rlg else float("nan")
    return {
        "rpe_100m_t5_rlg_m": round(val_rlg, 4),
        "rpe_seg0_t5_rlg_m": round(seg0_rlg, 4),
        "rpe_segs_t5_rlg_m": [round(float(s[4]), 4) for s in segs_rlg],
        "rpe_100m_t5_gt_m": round(val_gt, 4),
        "rpe_segs_t5_gt_m": [round(float(s[4]), 4) for s in segs_gt],
    }


def self_test(ie2_root: pathlib.Path = REPO / "outputs/ie2", out_json: Optional[pathlib.Path] = None) -> dict:
    """Self-test on IE-2 IE2_PG & C0_ie_PG outputs against outputs/ie3d/part6b_pure_rlg_audit.json."""
    rlg = build_pure_rlg_ref("ParkingGarage1")

    per_rep = {"IE2_PG": {}, "C0_ie_PG": {}, "VF_PG": {}}
    for grp in ("IE2_PG", "C0_ie_PG", "VF_PG"):
        for rep in ("rep1", "rep2", "rep3"):
            rd = ie2_root / grp / rep
            rpe = compute_rlg_rpe_t5(rd / "trajectory.tum", rlg)
            rec = {**rpe}
            if grp == "IE2_PG":
                rec.update(compute_rlg_nees(rd, rlg))
            per_rep[grp][rep] = rec

    ie2_rep1 = per_rep["IE2_PG"]["rep1"]
    c0_rep1 = per_rep["C0_ie_PG"]["rep1"]
    ratio_rep1 = round(ie2_rep1["rpe_100m_t5_rlg_m"] / c0_rep1["rpe_100m_t5_rlg_m"], 4)

    ie2_rpe_mean = round(float(np.mean([per_rep["IE2_PG"][r]["rpe_100m_t5_rlg_m"] for r in ("rep1", "rep2", "rep3")])), 4)
    c0_rpe_mean = round(float(np.mean([per_rep["C0_ie_PG"][r]["rpe_100m_t5_rlg_m"] for r in ("rep1", "rep2", "rep3")])), 4)
    ratio_3rep = round(ie2_rpe_mean / c0_rpe_mean, 4)
    ie2_nees_med_3rep = round(float(np.mean([per_rep["IE2_PG"][r]["nees_rlg_median"] for r in ("rep1", "rep2", "rep3")])), 4)

    audit_path = REPO / "outputs/ie3d/part6b_pure_rlg_audit.json"
    audit = json.loads(audit_path.read_text()) if audit_path.exists() else {}
    audit_ratio = None
    if "rpe_cmp" in audit:
        audit_ratio = round(audit["rpe_cmp"]["IE2_W"]["rlg"] / audit["rpe_cmp"]["C0_ie_PG"]["rlg"], 4)

    res = {
        "host": "9950x",
        "seq": "ParkingGarage1",
        "gt_vs_rlg_rms_deg": rlg["gt_vs_rlg_rms_deg"],
        "gt_vs_rlg_med_deg": rlg["gt_vs_rlg_med_deg"],
        "gt_vs_rlg_max_deg": rlg["gt_vs_rlg_max_deg"],
        "rep1": {
            "ie2_rpe_100m_t5_rlg_m": ie2_rep1["rpe_100m_t5_rlg_m"],
            "c0_rpe_100m_t5_rlg_m": c0_rep1["rpe_100m_t5_rlg_m"],
            "rpe_ratio_vs_c0": ratio_rep1,
            "ie2_nees_rlg_median": ie2_rep1["nees_rlg_median"],
            "ie2_nees_rlg_mean": ie2_rep1["nees_rlg_mean"],
        },
        "mean_3rep": {
            "ie2_rpe_100m_t5_rlg_m": ie2_rpe_mean,
            "c0_rpe_100m_t5_rlg_m": c0_rpe_mean,
            "rpe_ratio_vs_c0": ratio_3rep,
            "ie2_nees_rlg_median": ie2_nees_med_3rep,
        },
        "ie3d_part6b_reference": {
            "source": "outputs/ie3d/part6b_pure_rlg_audit.json",
            "ie2_rpe_rlg_m": audit.get("rpe_cmp", {}).get("IE2_W", {}).get("rlg"),
            "c0_rpe_rlg_m": audit.get("rpe_cmp", {}).get("C0_ie_PG", {}).get("rlg"),
            "rpe_ratio_vs_c0": audit_ratio,
            "ie2_nees_rlg_median": audit.get("ie2_vs_rlg_nees_med"),
        },
        "per_rep": per_rep,
    }
    if out_json is not None:
        out_json = pathlib.Path(out_json)
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(res, indent=2) + "\n")
    return res


def main():
    p = argparse.ArgumentParser(description="Pure RLG strapdown attitude reference for PG1")
    p.add_argument("--self-test", action="store_true", help="Run self-test against IE-2 PG1 outputs")
    p.add_argument("--ie2-root", type=pathlib.Path, default=REPO / "outputs/ie2")
    p.add_argument("--out", type=pathlib.Path, default=None)
    args = p.parse_args()
    if args.self_test:
        res = self_test(args.ie2_root, args.out)
        print(json.dumps({
            "gt_vs_rlg_rms_deg": res["gt_vs_rlg_rms_deg"],
            "rep1": res["rep1"],
            "mean_3rep": res["mean_3rep"],
            "ie3d_part6b_reference": res["ie3d_part6b_reference"],
        }, indent=2))
    else:
        rlg = build_pure_rlg_ref("ParkingGarage1")
        print(json.dumps({
            "seq": rlg["seq"],
            "gt_vs_rlg_rms_deg": rlg["gt_vs_rlg_rms_deg"],
            "gt_vs_rlg_med_deg": rlg["gt_vs_rlg_med_deg"],
            "gt_vs_rlg_max_deg": rlg["gt_vs_rlg_max_deg"],
        }, indent=2))


if __name__ == "__main__":
    main()
