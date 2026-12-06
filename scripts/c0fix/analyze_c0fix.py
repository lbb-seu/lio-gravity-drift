#!/usr/bin/env python3
"""Comprehensive analysis for IE2-D: C0_main (ws_final) vs C0_fix (ws_c0fix).

Computes:
1. Accuracy: Z RMSE, XY RMSE (eval.json), RPE 100m, tilt_drift_deg (official_metrics.json).
2. State covariance P_pre / P_post diagonals from states.csv (110 cols verified):
   - pos(84:87), rot(87:90), offR(90:93), offT(93:96), vel(96:99), bg(99:102), ba(102:105), grav_S2(105:107)
   - gravity S2 sigma_g(t) = sqrt(0.5*(P_post[105]+P_post[106])) time evolution
   - P_pre rot(64:67) & kappa_rot = 0.5*(P_post[87]/P_pre[64] + P_post[88]/P_pre[65])
3. Tilt NEES:
   - e2-common-mode口径 (e2_g2_nees.py): roll & pitch raw NEES and HP NEES (20s rolling median), t > 30s
   - e3_nees_g口径: gravity-tilt angle^2 / (P_g + P_rot_tilt)
   - judge_ie口径 (diag P3 approx + R_eval floor): 2D normalized tilt NEES on t >= 30s, v >= 0.5 m/s
Outputs: /project/outputs/c0fix/analysis.json
"""
import json
import math
import pathlib
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import associate, quat_xyzw_to_R

REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/c0fix"
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
RAD2DEG = 180.0 / math.pi
DEG2RAD = math.pi / 180.0


def logR(R):
    c = np.clip((np.trace(R, axis1=1, axis2=2) - 1.0) / 2.0, -1.0, 1.0)
    th = np.arccos(c)
    v = np.stack([R[:, 2, 1] - R[:, 1, 2], R[:, 0, 2] - R[:, 2, 0], R[:, 1, 0] - R[:, 0, 1]], 1)
    s = np.where(th < 1e-9, 0.5, th / (2.0 * np.sin(np.maximum(th, 1e-12))))
    return v * s[:, None]


def rollmed(x, w):
    h = w // 2
    return np.array([np.median(x[max(0, i - h):i + h + 1]) for i in range(len(x))])


def load_states(path: pathlib.Path) -> np.ndarray:
    st = np.genfromtxt(path, delimiter=",", invalid_raise=False)
    if st.ndim != 2 or st.shape[1] != 110:
        raise ValueError(f"{path}: expected 110 cols, got {st.shape}")
    st = st[np.isfinite(st[:, 109])]
    return st


def align_vec_to_z(v):
    v = v / np.linalg.norm(v)
    z = np.array([0.0, 0.0, 1.0])
    c = float(np.clip(np.dot(v, z), -1.0, 1.0))
    if c > 1.0 - 1e-12:
        return np.eye(3)
    axis = np.cross(v, z)
    s = np.linalg.norm(axis)
    axis = axis / s
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + s * K + (1.0 - c) * (K @ K)


def analyze_run(seq: str, variant: str, rep: int, gt_cache: dict) -> dict:
    rd = OUT_ROOT / seq / variant / f"rep{rep}"
    ev = json.loads((rd / "eval.json").read_text())
    off = json.loads((rd / "official_metrics.json").read_text())
    st = load_states(rd / "states.csv")

    t_abs = st[:, 1]
    t_rel = t_abs - t_abs[0]
    keep = t_rel > 30.0

    # Covariance diagonals
    Ppre_rot = st[:, 64:67]
    Ppre_grav = st[:, 82:84]
    Ppost_pos = st[:, 84:87]
    Ppost_rot = st[:, 87:90]
    Ppost_vel = st[:, 96:99]
    Ppost_bg = st[:, 99:102]
    Ppost_ba = st[:, 102:105]
    Ppost_grav = st[:, 105:107]

    sigma_g_deg = np.degrees(np.sqrt(0.5 * (Ppost_grav[:, 0] + Ppost_grav[:, 1])))
    sigma_g_pre_deg = np.degrees(np.sqrt(0.5 * (Ppre_grav[:, 0] + Ppre_grav[:, 1])))
    sigma_rot_post_deg = np.degrees(np.sqrt(Ppost_rot))
    sigma_rot_pre_deg = np.degrees(np.sqrt(Ppre_rot))
    kappa_rot = 0.5 * (Ppost_rot[:, 0] / np.maximum(Ppre_rot[:, 0], 1e-30) + Ppost_rot[:, 1] / np.maximum(Ppre_rot[:, 1], 1e-30))

    # Time evolution checkpoints for sigma_g and sigma_rot
    checkpoints_s = [0, 5, 10, 30, 60, 120, 180, 240]
    evo = {}
    for ts in checkpoints_s:
        if ts <= t_rel[-1] + 0.5:
            idx = int(np.argmin(np.abs(t_rel - ts)))
            evo[f"t{ts}s"] = {
                "t_actual_s": round(float(t_rel[idx]), 2),
                "sigma_g_deg": float(sigma_g_deg[idx]),
                "sigma_roll_deg": float(sigma_rot_post_deg[idx, 0]),
                "sigma_pitch_deg": float(sigma_rot_post_deg[idx, 1]),
                "sigma_yaw_deg": float(sigma_rot_post_deg[idx, 2]),
            }
    evo["end"] = {
        "t_actual_s": round(float(t_rel[-1]), 2),
        "sigma_g_deg": float(sigma_g_deg[-1]),
        "sigma_roll_deg": float(sigma_rot_post_deg[-1, 0]),
        "sigma_pitch_deg": float(sigma_rot_post_deg[-1, 1]),
        "sigma_yaw_deg": float(sigma_rot_post_deg[-1, 2]),
    }

    # Gravity norm / tilt drift of estimated g_world from t=0 to end
    g_est = st[:, 51:54]
    g0_u = g_est[0] / np.linalg.norm(g_est[0])
    g_u = g_est / np.linalg.norm(g_est, axis=1, keepdims=True)
    g_drift_deg = np.degrees(np.arccos(np.clip(g_u @ g0_u, -1.0, 1.0)))

    # GT association & NEES (e2_g2_nees.py exact methodology)
    gt_R, gt_t, gt_p, gt_spd = gt_cache[seq]
    ie, ig = associate(st[:, 1], gt_t, 0.05)
    st_a, Rg = st[ie], gt_R[ig]
    R = quat_xyzw_to_R(st_a[:, 38:42])
    t_a = st_a[:, 0] - st_a[0, 0]
    keep_a = t_a > 30.0

    j = np.arange(0, len(R) - 10, 2)
    aI = logR(np.einsum("nji,njk->nik", R[j], R[j + 10]))
    aG = logR(np.einsum("nji,njk->nik", Rg[j], Rg[j + 10]))
    m = np.linalg.norm(aG, axis=1) > np.radians(2.0)
    U, _, Vt = np.linalg.svd(aI[m].T @ aG[m])
    D = np.diag([1.0, 1.0, np.linalg.det(U @ Vt)])
    X = U @ D @ Vt
    res_he_deg = float(np.degrees(np.median(np.linalg.norm(aI[m] - aG[m] @ X.T, axis=1))))

    dG = np.einsum("ij,njk,lk->nil", X, np.einsum("ji,njk->nik", Rg[0], Rg), X)
    dE = np.einsum("ji,njk->nik", R[0], R)
    e = logR(np.einsum("nji,njk->nik", dG, dE))
    P_a = st_a[:, 87:90]

    e2_nees = {"hand_eye_res_deg": res_he_deg}
    for ax, k in (("roll", 0), ("pitch", 1), ("yaw", 2)):
        hp = e[:, k] - rollmed(e[:, k], 200)
        nr = e[keep_a, k] ** 2 / P_a[keep_a, k]
        nh = hp[keep_a] ** 2 / P_a[keep_a, k]
        e2_nees[ax] = {
            "nees_raw_med": float(np.median(nr)),
            "nees_raw_mean": float(np.mean(nr)),
            "nees_hp_med": float(np.median(nh)),
            "nees_hp_mean": float(np.mean(nh)),
            "sigma_P_deg_med": float(np.degrees(np.sqrt(np.median(P_a[keep_a, k])))),
            "rms_err_raw_deg": float(np.degrees(np.sqrt(np.mean(e[keep_a, k] ** 2)))),
            "rms_err_hp_deg": float(np.degrees(np.sqrt(np.mean(hp[keep_a] ** 2)))),
        }

    # E3-style gravity-tilt NEES: angle(g_b_est, g_b_true)^2 / (P_g + P_rot_tilt)
    # Using initial g0 aligned with GT world z via X:
    # In IMU body frame, true up at frame k is R_e_true^T @ z_W; relative to start, dG_k = R_true0^T R_true_k
    # g_b_true_k = dG_k^T @ g_b_0, where g_b_0 = R[0]^T @ (-g0_u)
    gb0 = R[0].T @ (-g_est[0] / np.linalg.norm(g_est[0]))
    gb_true = np.einsum("nji,j->ni", dG, gb0)
    gb_est = np.einsum("nji,nj->ni", R, -st_a[:, 51:54] / np.linalg.norm(st_a[:, 51:54], axis=1, keepdims=True))
    ang_gb = np.arccos(np.clip(np.sum(gb_est * gb_true, axis=1), -1.0, 1.0))
    P_g_a = 0.5 * (st_a[:, 105] + st_a[:, 106])
    P_rot_tilt_a = 0.5 * (st_a[:, 87] + st_a[:, 88])
    nees_gb = (ang_gb ** 2) / (P_g_a + P_rot_tilt_a)

    # Judge-IE style 2D normalized tilt NEES (diagonal P3 approx + R_eval floor (0.05 deg)^2)
    r_eval_floor = (0.05 * DEG2RAD) ** 2
    t_gt_rel = gt_t[ig] - gt_t[0]
    spd_a = gt_spd[ig]
    nees_2d_list = []
    for k_i in range(len(ie)):
        if t_gt_rel[k_i] < 30.0 or spd_a[k_i] < 0.5:
            continue
        if seq == "Beltway1" and (42.9 <= t_gt_rel[k_i] <= 44.9):
            continue
        # 2D tilt error in body frame from e[k_i, :2]
        e2 = e[k_i, :2]
        S = np.diag([P_a[k_i, 0] + r_eval_floor, P_a[k_i, 1] + r_eval_floor])
        nees_2d_list.append(0.5 * float(e2 @ np.linalg.solve(S, e2)))
    nees_2d_arr = np.array(nees_2d_list)

    return {
        "run_dir": str(rd),
        "n_states": int(len(st)),
        "duration_s": round(float(t_rel[-1]), 2),
        "accuracy": {
            "z_rmse_m": float(ev["yaw4dof_z_rmse_m"]),
            "xy_rmse_m": float(ev["yaw4dof_xy_rmse_m"]),
            "ate_3d_rmse_m": float(ev.get("yaw4dof_3d_rmse_m", float("nan"))),
            "rpe_100m_m": float(off["rpe_100m_m"]),
            "tilt_drift_rms_deg": float(ev["tilt_drift_rms_deg"]), "tilt_drift_end_deg": float(ev["tilt_drift_end_deg"]), "tilt_drift_max_deg": float(ev["tilt_drift_max_deg"]), "g_tilt_drift_end_deg": float(ev["state_info"]["g_tilt_drift_end_deg"]),
            "coverage_pct": float(ev["coverage_pct"]),
        },
        "covariance": {
            "sigma_g_init_deg": float(sigma_g_deg[0]),
            "sigma_g_med_t30_deg": float(np.median(sigma_g_deg[keep])),
            "sigma_g_end_deg": float(sigma_g_deg[-1]),
            "sigma_g_min_deg": float(np.min(sigma_g_deg)),
            "sigma_g_pre_med_t30_deg": float(np.median(sigma_g_pre_deg[keep])),
            "sigma_rot_post_med_t30_deg": [float(np.median(sigma_rot_post_deg[keep, c])) for c in range(3)],
            "sigma_rot_pre_med_t30_deg": [float(np.median(sigma_rot_pre_deg[keep, c])) for c in range(3)],
            "sigma_rot_post_end_deg": [float(sigma_rot_post_deg[-1, c]) for c in range(3)],
            "kappa_rot_med_t30": float(np.median(kappa_rot[keep])),
            "sigma_pos_med_t30_m": [float(np.median(np.sqrt(Ppost_pos[keep, c]))) for c in range(3)],
            "sigma_vel_med_t30_mps": [float(np.median(np.sqrt(Ppost_vel[keep, c]))) for c in range(3)],
            "sigma_bg_med_t30_rads": [float(np.median(np.sqrt(Ppost_bg[keep, c]))) for c in range(3)],
            "sigma_ba_med_t30_mps2": [float(np.median(np.sqrt(Ppost_ba[keep, c]))) for c in range(3)],
            "g_world_drift_end_deg": float(g_drift_deg[-1]),
            "g_world_drift_max_deg": float(np.max(g_drift_deg)),
            "evolution": evo,
        },
        "nees": {
            "e2_body_frame": e2_nees,
            "e3_gb_nees_med_t30": float(np.median(nees_gb[keep_a])),
            "e3_gb_ang_end_deg": float(np.degrees(ang_gb[-1])),
            "e3_gb_ang_med_t30_deg": float(np.degrees(np.median(ang_gb[keep_a]))),
            "ie_style_2d_nees_med": float(np.median(nees_2d_arr)) if len(nees_2d_arr) else None,
            "ie_style_2d_nees_mean": float(np.mean(nees_2d_arr)) if len(nees_2d_arr) else None,
        },
    }


def main():
    gt_cache = {}
    for seq in ("Beltway1", "ParkingGarage1"):
        sd = DATA_DIR / seq
        poses = np.loadtxt(sd / "refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
        gt_R = poses[:, :, :3]
        gt_p = poses[:, :, 3]
        gt_t = np.loadtxt(sd / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
        dp = np.diff(gt_p, axis=0, prepend=gt_p[:1])
        dt = np.diff(gt_t, prepend=gt_t[0] - 0.1)
        gt_spd = np.linalg.norm(dp, axis=1) / np.maximum(dt, 1e-6)
        gt_cache[seq] = (gt_R, gt_t, gt_p, gt_spd)

    runs = {}
    specs = [
        ("Beltway1", "C0_main", 1), ("Beltway1", "C0_fix", 1),
        ("Beltway1", "C0_main", 2), ("Beltway1", "C0_fix", 2),
        ("Beltway1", "C0_main", 3), ("Beltway1", "C0_fix", 3),
        ("ParkingGarage1", "C0_main", 1), ("ParkingGarage1", "C0_fix", 1),
    ]
    for seq, variant, rep in specs:
        key = f"{seq}/{variant}/rep{rep}"
        runs[key] = analyze_run(seq, variant, rep, gt_cache)

    # Aggregate Beltway1 mean/std and paired deltas
    def agg_bw(variant):
        items = [runs[f"Beltway1/{variant}/rep{r}"] for r in (1, 2, 3)]
        return {
            "z_rmse_m": [float(np.mean([x["accuracy"]["z_rmse_m"] for x in items])), float(np.std([x["accuracy"]["z_rmse_m"] for x in items]))],
            "xy_rmse_m": [float(np.mean([x["accuracy"]["xy_rmse_m"] for x in items])), float(np.std([x["accuracy"]["xy_rmse_m"] for x in items]))],
            "rpe_100m_m": [float(np.mean([x["accuracy"]["rpe_100m_m"] for x in items])), float(np.std([x["accuracy"]["rpe_100m_m"] for x in items]))],
            "tilt_drift_rms_deg": [float(np.mean([x["accuracy"]["tilt_drift_rms_deg"] for x in items])), float(np.std([x["accuracy"]["tilt_drift_rms_deg"] for x in items]))], "tilt_drift_end_deg": [float(np.mean([x["accuracy"]["tilt_drift_end_deg"] for x in items])), float(np.std([x["accuracy"]["tilt_drift_end_deg"] for x in items]))], "g_tilt_drift_end_deg": [float(np.mean([x["accuracy"]["g_tilt_drift_end_deg"] for x in items])), float(np.std([x["accuracy"]["g_tilt_drift_end_deg"] for x in items]))],
            "sigma_g_end_deg": [float(np.mean([x["covariance"]["sigma_g_end_deg"] for x in items])), float(np.std([x["covariance"]["sigma_g_end_deg"] for x in items]))],
            "sigma_g_med_t30_deg": [float(np.mean([x["covariance"]["sigma_g_med_t30_deg"] for x in items])), float(np.std([x["covariance"]["sigma_g_med_t30_deg"] for x in items]))],
            "sigma_roll_med_deg": [float(np.mean([x["covariance"]["sigma_rot_post_med_t30_deg"][0] for x in items])), float(np.std([x["covariance"]["sigma_rot_post_med_t30_deg"][0] for x in items]))],
            "sigma_pitch_med_deg": [float(np.mean([x["covariance"]["sigma_rot_post_med_t30_deg"][1] for x in items])), float(np.std([x["covariance"]["sigma_rot_post_med_t30_deg"][1] for x in items]))],
            "sigma_yaw_med_deg": [float(np.mean([x["covariance"]["sigma_rot_post_med_t30_deg"][2] for x in items])), float(np.std([x["covariance"]["sigma_rot_post_med_t30_deg"][2] for x in items]))],
            "roll_nees_raw_med": [float(np.mean([x["nees"]["e2_body_frame"]["roll"]["nees_raw_med"] for x in items])), float(np.std([x["nees"]["e2_body_frame"]["roll"]["nees_raw_med"] for x in items]))],
            "pitch_nees_raw_med": [float(np.mean([x["nees"]["e2_body_frame"]["pitch"]["nees_raw_med"] for x in items])), float(np.std([x["nees"]["e2_body_frame"]["pitch"]["nees_raw_med"] for x in items]))],
            "roll_nees_hp_med": [float(np.mean([x["nees"]["e2_body_frame"]["roll"]["nees_hp_med"] for x in items])), float(np.std([x["nees"]["e2_body_frame"]["roll"]["nees_hp_med"] for x in items]))],
            "pitch_nees_hp_med": [float(np.mean([x["nees"]["e2_body_frame"]["pitch"]["nees_hp_med"] for x in items])), float(np.std([x["nees"]["e2_body_frame"]["pitch"]["nees_hp_med"] for x in items]))],
            "e3_gb_nees_med_t30": [float(np.mean([x["nees"]["e3_gb_nees_med_t30"] for x in items])), float(np.std([x["nees"]["e3_gb_nees_med_t30"] for x in items]))],
            "ie_style_2d_nees_med": [float(np.mean([x["nees"]["ie_style_2d_nees_med"] for x in items])), float(np.std([x["nees"]["ie_style_2d_nees_med"] for x in items]))],
        }

    out = {
        "runs": runs,
        "beltway1_summary": {
            "C0_main": agg_bw("C0_main"),
            "C0_fix": agg_bw("C0_fix"),
        },
    }
    (OUT_ROOT / "analysis.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out["beltway1_summary"], indent=2))
    print("=== PG1 ===")
    for v in ("C0_main", "C0_fix"):
        r = runs[f"ParkingGarage1/{v}/rep1"]
        print(v, "acc:", r["accuracy"], "sig_g_end:", r["covariance"]["sigma_g_end_deg"],
              "sig_rot_med:", r["covariance"]["sigma_rot_post_med_t30_deg"],
              "hp_nees:", r["nees"]["e2_body_frame"]["roll"]["nees_hp_med"], r["nees"]["e2_body_frame"]["pitch"]["nees_hp_med"])


if __name__ == "__main__":
    main()
