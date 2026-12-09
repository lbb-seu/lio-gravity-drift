#!/usr/bin/env python3
"""Hydrogen-PGCAL: ParkingGarage1 extrinsic consistency check (read-only on existing data).

Host: 9950x
Outputs: /project/outputs/eval_fix/pgcal/pgcal.json
"""
import ast
import json
import pathlib
import re
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_leveled, associate, quat_xyzw_to_R, rot_to_rpy_deg

REPO = pathlib.Path("/project")
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
CAL_FILE = REPO / "experiments/e5-insertion-hook/prelock/CAL_APPEND.md"
OUT_JSON = REPO / "outputs/eval_fix/pgcal/pgcal.json"


def logR(R: np.ndarray) -> np.ndarray:
    c = np.clip((np.trace(R, axis1=-2, axis2=-1) - 1.0) / 2.0, -1.0, 1.0)
    th = np.arccos(c)
    v = np.stack([
        R[..., 2, 1] - R[..., 1, 2],
        R[..., 0, 2] - R[..., 2, 0],
        R[..., 1, 0] - R[..., 0, 1],
    ], -1)
    s = np.where(th < 1e-9, 0.5, th / (2.0 * np.sin(np.maximum(th, 1e-12))))
    return v * s[..., None]


def rpy_deg_to_R(roll_deg: float, pitch_deg: float, yaw_deg: float) -> np.ndarray:
    r, p, y = np.radians([roll_deg, pitch_deg, yaw_deg])
    Rx = np.array([[1.0, 0.0, 0.0], [0.0, np.cos(r), -np.sin(r)], [0.0, np.sin(r), np.cos(r)]])
    Ry = np.array([[np.cos(p), 0.0, np.sin(p)], [0.0, 1.0, 0.0], [-np.sin(p), 0.0, np.cos(p)]])
    Rz = np.array([[np.cos(y), -np.sin(y), 0.0], [np.sin(y), np.cos(y), 0.0], [0.0, 0.0, 1.0]])
    return Rz @ Ry @ Rx


def load_states(rd: pathlib.Path) -> np.ndarray:
    st = np.genfromtxt(rd / "states.csv", delimiter=",", invalid_raise=False)
    return st[np.isfinite(st[:, 109])]


def hand_eye(R_imu: np.ndarray, R_gt: np.ndarray):
    j = np.arange(0, len(R_imu) - 10, 2)
    aI = logR(np.einsum("nji,njk->nik", R_imu[j], R_imu[j + 10]))
    aG = logR(np.einsum("nji,njk->nik", R_gt[j], R_gt[j + 10]))
    m = np.linalg.norm(aG, axis=1) > np.radians(2.0)
    U, _, Vt = np.linalg.svd(aI[m].T @ aG[m])
    X = U @ np.diag([1.0, 1.0, np.linalg.det(U @ Vt)]) @ Vt
    return X, int(m.sum()), len(j)


def load_delta_r_cal() -> np.ndarray:
    text = CAL_FILE.read_text()
    for blk in re.findall(r"```[^\n]*\n(.*?)```", text, flags=re.S):
        s = blk.strip()
        if s.startswith("[["):
            mat = np.array(ast.literal_eval(s), dtype=np.float64)
            if mat.shape == (3, 3):
                return mat
    raise ValueError("dR_cal not found")


def calibrate_seq(seq: str, rep: str):
    sd = DATA_DIR / seq
    rd = REPO / "outputs/e3/C0" / seq / rep
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    st = load_states(rd)
    ie, ig = associate(st[:, 1], gt_t, 0.05)
    fidx = ig - 1
    keep = fidx >= 0
    st, fidx, ig = st[ie][keep], fidx[keep], ig[keep]
    R_e = quat_xyzw_to_R(st[:, 38:42])
    R_g = R_lvl[ig]
    X, n_pairs, n_total = hand_eye(R_e, R_g)
    mid = len(R_e) // 2
    X_h1, n1, tot1 = hand_eye(R_e[:mid], R_g[:mid])
    X_h2, n2, tot2 = hand_eye(R_e[mid:], R_g[mid:])
    return {
        "X": X,
        "rpy_deg": rot_to_rpy_deg(X).tolist(),
        "rotvec_deg": np.degrees(logR(X[None])[0]).tolist(),
        "n_turn_pairs": n_pairs,
        "n_total_pairs": n_total,
        "half1": {
            "X": X_h1,
            "rpy_deg": rot_to_rpy_deg(X_h1).tolist(),
            "rotvec_deg": np.degrees(logR(X_h1[None])[0]).tolist(),
            "n_turn_pairs": n1,
            "n_total_pairs": tot1,
        },
        "half2": {
            "X": X_h2,
            "rpy_deg": rot_to_rpy_deg(X_h2).tolist(),
            "rotvec_deg": np.degrees(logR(X_h2[None])[0]).tolist(),
            "n_turn_pairs": n2,
            "n_total_pairs": tot2,
        },
    }


def rot_diff_info(R_a: np.ndarray, R_b: np.ndarray):
    rpy_a = rot_to_rpy_deg(R_a)
    rpy_b = rot_to_rpy_deg(R_b)
    rel = R_b.T @ R_a
    rv = np.degrees(logR(rel[None])[0])
    return {
        "rpy_diff_deg": [round(float(x), 4) for x in (rpy_a - rpy_b)],
        "rel_rotvec_deg": [round(float(x), 4) for x in rv],
        "total_angle_deg": round(float(np.linalg.norm(rv)), 4),
    }


def static_specific_force_check(seq: str, matrices: dict):
    sd = DATA_DIR / seq
    gt_t, p_gt, R_gt, p_lvl, R_lvl, R_level, g_w = load_gt_leveled(sd)
    imu = np.loadtxt(sd / "m300/imu.txt")
    sp = np.r_[0.0, np.linalg.norm(np.diff(p_gt, axis=0), axis=1) / np.diff(gt_t)]
    still = np.convolve(sp < 0.02, np.ones(11), "same") == 11
    idx_still = np.where(still)[0]

    ez = np.array([0.0, 0.0, 1.0])
    results = {}

    # 1) Actual stationary segment (sp < 0.02 for >= 1.1 s)
    if len(idx_still) > 0:
        ti = imu[:, 0] * 1e-9
        tst = gt_t[idx_still]
        j = np.clip(np.searchsorted(tst, ti), 1, max(len(tst) - 1, 1))
        near = np.minimum(np.abs(tst[j] - ti), np.abs(tst[j - 1] - ti)) < 0.06
        f_samples = imu[near, 14:17]
        u_imu = (f_samples / np.linalg.norm(f_samples, axis=1, keepdims=True)).mean(0)
        u_imu /= np.linalg.norm(u_imu)

        k_gt = np.clip(np.searchsorted(gt_t, ti[near]), 1, len(gt_t) - 1)
        k_gt = np.where(np.abs(gt_t[k_gt - 1] - ti[near]) < np.abs(gt_t[k_gt] - ti[near]), k_gt - 1, k_gt)
        u_gt_avg = np.einsum("nij,j->ni", R_lvl[k_gt].transpose(0, 2, 1), ez).mean(0)
        u_gt_avg /= np.linalg.norm(u_gt_avg)

        seg_res = {
            "n_gt_frames": int(len(idx_still)),
            "gt_idx_range": [int(idx_still[0]), int(idx_still[-1])],
            "t_rel_range_s": [round(float(gt_t[idx_still[0]] - gt_t[0]), 2), round(float(gt_t[idx_still[-1]] - gt_t[0]), 2)],
            "n_imu_samples": int(near.sum()),
            "u_imu": u_imu.tolist(),
            "matrices": {},
        }
        for name, M in matrices.items():
            u_pred = M @ u_gt_avg
            u_pred /= np.linalg.norm(u_pred)
            ang = float(np.degrees(np.arccos(np.clip(np.dot(u_imu, u_pred), -1.0, 1.0))))
            p_imu = float(np.degrees(np.arctan2(-u_imu[0], u_imu[2])))
            p_pred = float(np.degrees(np.arctan2(-u_pred[0], u_pred[2])))
            r_imu = float(np.degrees(np.arctan2(u_imu[1], u_imu[2])))
            r_pred = float(np.degrees(np.arctan2(u_pred[1], u_pred[2])))
            seg_res["matrices"][name] = {
                "total_angle_deg": round(ang, 4),
                "pitch_residual_deg": round(p_imu - p_pred, 4),
                "roll_residual_deg": round(r_imu - r_pred, 4),
            }
        results["true_stationary_segment"] = seg_res

    # 2) First 500 IMU samples (for comparison with Beltway1 CAL_APPEND method)
    f500 = imu[:500, 14:17].mean(0)
    u500 = f500 / np.linalg.norm(f500)
    u_gt0 = R_lvl[0].T @ ez
    first_still_end = int(np.where(sp >= 0.05)[0][0])
    s500 = {
        "n_imu_samples": 500,
        "first_moving_gt_idx": first_still_end,
        "first_moving_t_rel_s": round(float(gt_t[first_still_end] - gt_t[0]), 3),
        "speed_at_2p5s_mps": round(float(sp[min(25, len(sp) - 1)]), 3),
        "matrices": {},
    }
    for name, M in matrices.items():
        u_pred = M @ u_gt0
        u_pred /= np.linalg.norm(u_pred)
        ang = float(np.degrees(np.arccos(np.clip(np.dot(u500, u_pred), -1.0, 1.0))))
        p_imu = float(np.degrees(np.arctan2(-u500[0], u500[2])))
        p_pred = float(np.degrees(np.arctan2(-u_pred[0], u_pred[2])))
        r_imu = float(np.degrees(np.arctan2(u500[1], u500[2])))
        r_pred = float(np.degrees(np.arctan2(u_pred[1], u_pred[2])))
        s500["matrices"][name] = {
            "total_angle_deg": round(ang, 4),
            "pitch_residual_deg": round(p_imu - p_pred, 4),
            "roll_residual_deg": round(r_imu - r_pred, 4),
        }
    results["first_500_samples"] = s500
    return results


def eval_pg1_rpe(matrices: dict):
    sys.path.insert(0, "/project/outputs/eval_fix/rpe_only")
    import rpe_cal_e3 as R

    gt_data = R.load_gt_seq("ParkingGarage1")
    out = {}
    for name, M in matrices.items():
        apply_cal = M is not None
        M_use = np.eye(3) if M is None else M
        rep_res = {}
        for rep in ("rep1", "rep2", "rep3"):
            rd = REPO / "outputs/e3/C0/ParkingGarage1" / rep
            res = R.analyze_run("ParkingGarage1", gt_data, M_use, rd, apply_cal=apply_cal)
            rep_res[rep] = res
        agg = R.aggregate_reps(rep_res)
        out[name] = {
            "summary": agg["summary"],
            "reps": {
                rep: {
                    "n_segs": rep_res[rep]["n_segs"],
                    "rpe_rmse_m": rep_res[rep]["all_segs_stats"]["rpe_rmse_m"],
                    "horiz_rmse_m": rep_res[rep]["all_segs_stats"]["horiz_rmse_m"],
                    "vert_rmse_m": rep_res[rep]["all_segs_stats"]["vert_rmse_m"],
                    "vert_signed_mean_m": rep_res[rep]["all_segs_stats"]["vert_signed_mean_m"],
                    "official_rpe_100m_m": rep_res[rep]["official_rpe_100m_m"],
                }
                for rep in ("rep1", "rep2", "rep3")
            },
        }
    return out


def main():
    dR_cal_locked = load_delta_r_cal()

    # Step 1: Reproduce Beltway1 dR_cal
    bw1_rep1 = calibrate_seq("Beltway1", "rep1")
    repro_max_diff = float(np.max(np.abs(bw1_rep1["X"] - dR_cal_locked)))

    # Step 2: PG1 hand-eye calibration + half-split stability
    pg1_reps = {rep: calibrate_seq("ParkingGarage1", rep) for rep in ("rep1", "rep2", "rep3")}
    dR_pg1 = pg1_reps["rep1"]["X"]

    # Step 2b: dR_cal with yaw=0
    rpy_cal = rot_to_rpy_deg(dR_cal_locked)
    dR_cal_no_yaw = rpy_deg_to_R(rpy_cal[0], rpy_cal[1], 0.0)

    # Step 3: Stationary specific force check
    static_bw1 = static_specific_force_check("Beltway1", {
        "I": np.eye(3),
        "dR_cal": dR_cal_locked,
    })
    static_pg1 = static_specific_force_check("ParkingGarage1", {
        "I": np.eye(3),
        "dR_cal": dR_cal_locked,
        "dR_PG1": dR_pg1,
    })

    # Step 4: RPE comparison on C0/ParkingGarage1 rep1..3
    rpe_pg1 = eval_pg1_rpe({
        "a_none": None,
        "b_dR_cal": dR_cal_locked,
        "c_dR_PG1": dR_pg1,
        "d_dR_cal_no_yaw": dR_cal_no_yaw,
    })

    def _clean_cal(c):
        return {
            "matrix": c["X"].tolist(),
            "rpy_deg": [round(x, 4) for x in c["rpy_deg"]],
            "rotvec_deg": [round(x, 4) for x in c["rotvec_deg"]],
            "n_turn_pairs": c["n_turn_pairs"],
            "n_total_pairs": c["n_total_pairs"],
            "half1": {
                "rpy_deg": [round(x, 4) for x in c["half1"]["rpy_deg"]],
                "rotvec_deg": [round(x, 4) for x in c["half1"]["rotvec_deg"]],
                "n_turn_pairs": c["half1"]["n_turn_pairs"],
            },
            "half2": {
                "rpy_deg": [round(x, 4) for x in c["half2"]["rpy_deg"]],
                "rotvec_deg": [round(x, 4) for x in c["half2"]["rotvec_deg"]],
                "n_turn_pairs": c["half2"]["n_turn_pairs"],
            },
            "half1_vs_half2": rot_diff_info(c["half1"]["X"], c["half2"]["X"]),
        }

    out = {
        "host": "9950x",
        "step1_beltway1_repro": {
            "max_abs_diff_vs_CAL_APPEND": repro_max_diff,
            "CAL_APPEND_rpy_deg": [round(float(x), 4) for x in rpy_cal],
            "rep1": _clean_cal(bw1_rep1),
        },
        "step2_pg1_calibration": {
            "dR_PG1_source": "outputs/e3/C0/ParkingGarage1/rep1",
            "rep1": _clean_cal(pg1_reps["rep1"]),
            "rep2": _clean_cal(pg1_reps["rep2"]),
            "rep3": _clean_cal(pg1_reps["rep3"]),
            "dR_PG1_vs_dR_cal": rot_diff_info(dR_pg1, dR_cal_locked),
            "dR_cal_no_yaw_rpy_deg": [round(float(x), 4) for x in rot_to_rpy_deg(dR_cal_no_yaw)],
        },
        "step3_static_specific_force": {
            "Beltway1": static_bw1,
            "ParkingGarage1": static_pg1,
        },
        "step4_pg1_rpe_C0": rpe_pg1,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}")


if __name__ == "__main__":
    main()
