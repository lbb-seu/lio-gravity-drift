#!/usr/bin/env python3
"""IE3-D Deep RPE & Theta Bending / Frame-Consistency Diagnostic on PG1."""
import csv
import json
import math
import os
import pathlib
import sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "4"
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie2")

from eval_odyssey import align_vec_to_z, align_yaw_xyz, quat_xyzw_to_R
from judge_ie2 import load_gt_cache, extract_grav_traj

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2"
OUT_IE3D = REPO / "outputs/ie3d"
RAD2DEG = 180.0 / math.pi


def exp_so3(w):
    ang2 = float(np.dot(w, w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def R_theta(th):
    return exp_so3(np.array([th[0], th[1], 0.0], dtype=np.float64))


def load_ie_diag(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def main():
    gt = load_gt_cache("ParkingGarage1")
    diag = load_ie_diag(OUT_IE2 / "IE2_PG/rep1/ie_diag.csv")
    t0_lid = gt["lidar_t0"]
    t_d = diag["t_end"]
    t_rel = t_d - t0_lid

    lt = gt["gt_t"]
    idx = np.clip(np.searchsorted(lt, t_d), 1, len(lt) - 1)
    idx = np.where(np.abs(lt[idx - 1] - t_d) < np.abs(lt[idx] - t_d), idx - 1, idx)
    ok = np.abs(lt[idx] - t_d) < 0.02
    d_idx = np.where(ok)[0]
    g_idx = idx[ok]
    t_ok = lt[g_idx]

    th_d = np.column_stack([diag["theta_x"], diag["theta_y"]])
    R_th_all = np.array([R_theta(th) for th in th_d])
    p_W_d = np.column_stack([diag["p_W_x"], diag["p_W_y"], diag["p_W_z"]])
    t_M_d = np.column_stack([diag["t_M_x"], diag["t_M_y"], diag["t_M_z"]])
    q_d = np.column_stack([diag["q_x"], diag["q_y"], diag["q_z"], diag["q_w"]])
    R_W_d = quat_xyzw_to_R(q_d)
    R_M_d = np.einsum("nji,njk->nik", R_th_all, R_W_d)

    print("=== Detailed rows t_rel in [4.75, 5.55]s ===")
    for k in range(len(t_d)):
        if 4.75 <= t_rel[k] <= 5.55:
            v = np.array([diag["v_x"][k], diag["v_y"][k], diag["v_z"][k]])
            inn_pre = np.array([diag["innov_pre_x"][k], diag["innov_pre_y"][k], diag["innov_pre_z"][k]])
            ba = np.array([diag["b_ax"][k], diag["b_ay"][k], diag["b_az"][k]]) / 9.81e-3
            s_rot = np.sqrt([diag["P_3"][k], diag["P_4"][k], diag["P_5"][k]]) * RAD2DEG
            s_th = np.sqrt([diag["P_21"][k], diag["P_22"][k]]) * RAD2DEG
            s_ba = np.sqrt([diag["P_18"][k], diag["P_19"][k], diag["P_20"][k]]) / 9.81e-3
            print(
                f"t={t_rel[k]:5.3f} rdy={int(diag['ready'][k])} fz={int(diag['ba_frozen'][k])} gate={diag['gate'][k]:.3f} "
                f"th=({th_d[k,0]*RAD2DEG:+.3f},{th_d[k,1]*RAD2DEG:+.3f})d "
                f"s_rot=({s_rot[0]:.4f},{s_rot[1]:.4f},{s_rot[2]:.4f})d "
                f"s_th=({s_th[0]:.4f},{s_th[1]:.4f})d "
                f"s_ba=({s_ba[0]:.3f},{s_ba[1]:.3f},{s_ba[2]:.3f})mg "
                f"ba=({ba[0]:+.2f},{ba[1]:+.2f},{ba[2]:+.2f})mg "
                f"inn_pre=({inn_pre[0]:+.3f},{inn_pre[1]:+.3f},{inn_pre[2]:+.3f}) "
                f"v=({v[0]:+.2f},{v[1]:+.2f},{v[2]:+.2f})"
            )

    part1 = json.loads((OUT_IE3D / "part1_rpe_theta.json").read_text())
    segs = part1["runs"]["IE2_PG"]["rep1"]["segs_t5"]
    m = t_ok >= (t0_lid + 5.0)
    d_idx_s = d_idx[m]
    g_idx_s = g_idx[m]
    dR_cal = gt["dR_cal"]

    R_W_s = np.einsum("nij,jk->nik", R_W_d[d_idx_s], dR_cal)
    p_W_s = p_W_d[d_idx_s]
    R_M_s = np.einsum("nij,jk->nik", R_M_d[d_idx_s], dR_cal)
    t_M_s = t_M_d[d_idx_s]
    R_g_s = gt["R_lvl"][g_idx_s]
    p_g_s = gt["p_lvl"][g_idx_s]

    R_th0 = R_th_all[d_idx_s[0]]
    R_M0_s = np.einsum("ij,njk->nik", R_th0, R_M_s)
    t_M0_s = (R_th0 @ t_M_s.T).T

    R_yaw_W, t_yaw_W, _ = align_yaw_xyz(p_W_s, p_g_s)
    p_W_al = (R_yaw_W @ p_W_s.T).T + t_yaw_W
    R_W_al = np.einsum("ij,njk->nik", R_yaw_W, R_W_s)

    R_yaw_M, t_yaw_M, _ = align_yaw_xyz(t_M0_s, p_g_s)
    t_M_al = (R_yaw_M @ t_M0_s.T).T + t_yaw_M
    R_M_al = np.einsum("ij,njk->nik", R_yaw_M, R_M0_s)

    print("\n=== Segment-by-Segment Bending vs Direct Map Error (IE2_PG rep1) ===")
    deep_out = {"ie2_segs": [], "other_groups": {}}
    for s_obj in segs:
        s = s_obj["seg"]
        i, j = s_obj["i"], s_obj["j"]
        ki, kj = d_idx_s[i], d_idx_s[j]
        t_dG = R_g_s[i].T @ (p_g_s[j] - p_g_s[i])
        t_dW = R_W_al[i].T @ (p_W_al[j] - p_W_al[i])
        t_dM = R_M_al[i].T @ (t_M_al[j] - t_M_al[i])
        e_W_w = R_g_s[i] @ (t_dW - t_dG)
        e_M_w = R_g_s[i] @ (t_dM - t_dG)
        diff_w = R_g_s[i] @ (t_dW - t_dM)

        dp_W_err = (p_W_al[j] - p_W_al[i]) - (p_g_s[j] - p_g_s[i])
        dp_M_err = (t_M_al[j] - t_M_al[i]) - (p_g_s[j] - p_g_s[i])
        dR_W_i = R_W_al[i] @ R_g_s[i].T
        dR_M_i = R_M_al[i] @ R_g_s[i].T
        rot_W_err = (dR_W_i.T - np.eye(3)) @ (p_g_s[j] - p_g_s[i])
        rot_M_err = (dR_M_i.T - np.eye(3)) @ (p_g_s[j] - p_g_s[i])

        th_seg = th_d[ki:kj+1] * RAD2DEG
        dth_seg = th_seg - th_seg[0]
        th_span_x = float(th_seg[:, 0].max() - th_seg[:, 0].min())
        th_span_y = float(th_seg[:, 1].max() - th_seg[:, 1].min())
        dth_rms = float(np.sqrt(np.mean(np.sum(dth_seg ** 2, axis=1))))
        bend_xy = math.hypot(diff_w[0], diff_w[1])
        bend_z = float(diff_w[2])

        chord = p_g_s[j] - p_g_s[i]
        print(
            f"Seg {s} ({s_obj['t_start_s']:5.1f}-{s_obj['t_end_s']:5.1f}s, dz={s_obj['dz_net_m']:+5.1f}m, "
            f"chord=({chord[0]:+5.1f},{chord[1]:+5.1f},{chord[2]:+4.1f})):"
        )
        print(
            f"  RPE_W={np.linalg.norm(e_W_w):.4f}m vec_w=({e_W_w[0]:+.3f},{e_W_w[1]:+.3f},{e_W_w[2]:+.3f}) | "
            f"RPE_M={np.linalg.norm(e_M_w):.4f}m vec_w=({e_M_w[0]:+.3f},{e_M_w[1]:+.3f},{e_M_w[2]:+.3f})"
        )
        print(
            f"  diff(W-M)=bend: norm={np.linalg.norm(diff_w):.4f}m vec_w=({diff_w[0]:+.3f},{diff_w[1]:+.3f},{diff_w[2]:+.3f}) "
            f"[XY={bend_xy:.4f}m, Z={bend_z:+.4f}m]"
        )
        print(
            f"  IE2_W decomp: rot=({rot_W_err[0]:+.3f},{rot_W_err[1]:+.3f},{rot_W_err[2]:+.3f})[{np.linalg.norm(rot_W_err):.3f}] | "
            f"dp=({dp_W_err[0]:+.3f},{dp_W_err[1]:+.3f},{dp_W_err[2]:+.3f})[{np.linalg.norm(dp_W_err):.3f}]"
        )
        print(
            f"  IE2_M decomp: rot=({rot_M_err[0]:+.3f},{rot_M_err[1]:+.3f},{rot_M_err[2]:+.3f})[{np.linalg.norm(rot_M_err):.3f}] | "
            f"dp=({dp_M_err[0]:+.3f},{dp_M_err[1]:+.3f},{dp_M_err[2]:+.3f})[{np.linalg.norm(dp_M_err):.3f}]"
        )
        print(
            f"  theta_i=({th_seg[0,0]:+.3f},{th_seg[0,1]:+.3f})d span=({th_span_x:.3f},{th_span_y:.3f})d "
            f"dth_rms={dth_rms:.3f}d dth_max={np.linalg.norm(dth_seg, axis=1).max():.3f}d"
        )

        # Also check why bend_z is ~0.11m: correlate dth_x/dth_y with dx/dy of dt_M
        R_ti_T = R_th_all[ki].T
        bend_M = np.zeros(3)
        for k in range(ki + 1, kj + 1):
            dt_M = t_M_d[k] - t_M_d[k - 1]
            bend_M += (R_ti_T @ R_th_all[k] - np.eye(3)) @ dt_M
        dp_W_z = float(p_W_d[kj, 2] - p_W_d[ki, 2])
        dp_M0_z = float((R_th_all[ki] @ (t_M_d[kj] - t_M_d[ki]))[2])
        dp_g_z = float(p_g_s[j, 2] - p_g_s[i, 2])
        print(
            f"  Z-check: dp_g_z={dp_g_z:+.3f}m | dp_W_z={dp_W_z:+.3f}m (err={dp_W_z-dp_g_z:+.3f}m) | "
            f"dp_M(th_i)_z={dp_M0_z:+.3f}m (err={dp_M0_z-dp_g_z:+.3f}m) | "
            f"bend_M=({bend_M[0]:+.3f},{bend_M[1]:+.3f},{bend_M[2]:+.3f})"
        )
        deep_out["ie2_segs"].append({
            "seg": s,
            "e_W_w": [round(float(x), 4) for x in e_W_w],
            "e_M_w": [round(float(x), 4) for x in e_M_w],
            "diff_w": [round(float(x), 4) for x in diff_w],
            "rot_W_err": [round(float(x), 4) for x in rot_W_err],
            "dp_W_err": [round(float(x), 4) for x in dp_W_err],
            "rot_M_err": [round(float(x), 4) for x in rot_M_err],
            "dp_M_err": [round(float(x), 4) for x in dp_M_err],
            "dp_g_z": round(dp_g_z, 4),
            "dp_W_z": round(dp_W_z, 4),
            "dp_M0_z": round(dp_M0_z, 4),
            "th_span_deg": [round(th_span_x, 4), round(th_span_y, 4)],
            "dth_rms_deg": round(dth_rms, 4),
        })

    print("\n=== C0_ie_PG & VF_PG Segment Errors in World Frame (rep1) ===")
    for grp in ("C0_ie_PG", "VF_PG"):
        rd = OUT_IE2 / grp / "rep1"
        odom = np.loadtxt(rd / "trajectory.tum")
        t_e, p_e, R_e = odom[:, 0], odom[:, 1:4], quat_xyzw_to_R(odom[:, 4:8])
        R_e_cal = np.einsum("nij,jk->nik", R_e, dR_cal)
        t_s = t_ok[m]
        ie_s = np.clip(np.searchsorted(t_e, t_s), 1, len(t_e) - 1)
        ie_s = np.where(np.abs(t_e[ie_s - 1] - t_s) < np.abs(t_e[ie_s] - t_s), ie_s - 1, ie_s)
        t_st, g_st = extract_grav_traj(rd)
        idx_cut = int(np.clip(np.searchsorted(t_st, t0_lid + 5.0), 0, len(g_st) - 1))
        g_cut = g_st[idx_cut]
        up_cut = (-g_cut if g_cut[2] < 0 else g_cut)
        R_lvl_est = align_vec_to_z(up_cut / np.linalg.norm(up_cut))
        p_lvl = (R_lvl_est @ p_e[ie_s].T).T
        R_lvl = np.einsum("ij,njk->nik", R_lvl_est, R_e_cal[ie_s])
        R_yaw, t_yaw, _ = align_yaw_xyz(p_lvl, p_g_s)
        p_al = (R_yaw @ p_lvl.T).T + t_yaw
        R_al = np.einsum("ij,njk->nik", R_yaw, R_lvl)
        print(f"--- {grp} ---")
        deep_out["other_groups"][grp] = []
        for s_obj in segs:
            s, i, j = s_obj["seg"], s_obj["i"], s_obj["j"]
            t_dG = R_g_s[i].T @ (p_g_s[j] - p_g_s[i])
            t_dE = R_al[i].T @ (p_al[j] - p_al[i])
            e_w = R_g_s[i] @ (t_dE - t_dG)
            dp_err = (p_al[j] - p_al[i]) - (p_g_s[j] - p_g_s[i])
            dR_i = R_al[i] @ R_g_s[i].T
            rot_err = (dR_i.T - np.eye(3)) @ (p_g_s[j] - p_g_s[i])
            print(
                f"  Seg {s}: RPE={np.linalg.norm(e_w):.4f}m vec_w=({e_w[0]:+.3f},{e_w[1]:+.3f},{e_w[2]:+.3f}) | "
                f"rot=({rot_err[0]:+.3f},{rot_err[1]:+.3f},{rot_err[2]:+.3f})[{np.linalg.norm(rot_err):.3f}] | "
                f"dp=({dp_err[0]:+.3f},{dp_err[1]:+.3f},{dp_err[2]:+.3f})[{np.linalg.norm(dp_err):.3f}]"
            )
            deep_out["other_groups"][grp].append({
                "seg": s,
                "e_w": [round(float(x), 4) for x in e_w],
                "rot_err": [round(float(x), 4) for x in rot_err],
                "dp_err": [round(float(x), 4) for x in dp_err],
            })

    (OUT_IE3D / "part1_deep.json").write_text(json.dumps(deep_out, indent=2))


if __name__ == "__main__":
    main()
