#!/usr/bin/env python3
"""IE3S-D Part 2: Exact offline replay & ablation of B2 gravity observation (pre-B2 vs post-B2)
using IE-2 states (IE2_PG/rep1) and raw m300 IMU (/mnt/sata/datasets/odyssey/ParkingGarage1/m300/imu.txt).
Also verifies exact reproduction of logged z_g in both IE2_PG/rep1 and IE3S_PG/rep1.
Host: 9950x (container lio-lab, /project). Read-only on existing data.
"""
import csv
import json
import math
import os
import pathlib
import sys
import numpy as np

os.environ["OMP_NUM_THREADS"] = "8"
sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
sys.path.insert(0, "/project/scripts/ie2")

from eval_odyssey import associate, quat_xyzw_to_R
from judge_ie2 import load_gt_cache

REPO = pathlib.Path("/project")
OUT_IE2 = REPO / "outputs/ie2/IE2_PG/rep1"
OUT_IE3S = REPO / "outputs/ie3s/IE3S_PG/rep1"
OUT_DIR = REPO / "outputs/ie3sd"
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")

RAD2DEG = 180.0 / math.pi
DEG2RAD = math.pi / 180.0
G_MAG = 9.81
MPS2_TO_MG = 1000.0 / G_MAG


def exp_so3(w):
    ang2 = float(np.dot(w, w))
    K = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
    if ang2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    ang = math.sqrt(ang2)
    return np.eye(3) + (math.sin(ang) / ang) * K + ((1.0 - math.cos(ang)) / ang2) * (K @ K)


def log_so3(R):
    c = max(-1.0, min(1.0, 0.5 * (float(np.trace(R)) - 1.0)))
    ang = math.acos(c)
    if ang < 1e-8:
        return 0.5 * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    return (ang / (2.0 * math.sin(ang))) * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])


def matched_kernel_weights(t_win):
    W = len(t_win)
    w = np.zeros(W, dtype=np.float64)
    t0 = t_win[0]
    s = t_win - t0
    tau = s - np.mean(s)
    D = float(np.dot(tau, tau))
    if D <= 1e-12:
        w[W // 2] = 1.0
        return w
    w_tilde = np.zeros(W + 1, dtype=np.float64)
    for j in range(1, W):
        dt_j = t_win[j] - t_win[j - 1]
        w_tilde[j] = (dt_j / D) * float(np.sum(tau[j:]))
    for i in range(W):
        w[i] = 0.5 * (w_tilde[i] + w_tilde[i + 1])
    ws = float(np.sum(w))
    if ws > 1e-12:
        w /= ws
    return w


def load_csv_dict(path):
    with open(path, "r") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def load_states_safe(st_path):
    rows = []
    with open(st_path, "r") as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) >= 107:
                try:
                    rows.append([float(x) for x in parts[:107]])
                except ValueError:
                    pass
    return np.array(rows, dtype=np.float64)


def replay_grav_obs(diag, st, imu_t, imu_gyr, imu_acc, mode="pre_b2", W=7):
    """Exact replay of ie_gravity_obs.hpp.
    Modes:
      - 'pre_b2'  : exact IE-2 formula
      - 'post_b2' : exact IE3S B2 formula
      - 'ab_gap'  : pre_b2 + gap-filled trapezoidal prepareScan (f_b, omega_b, dR_gyro) only
      - 'ab_midv' : pre_b2 + midpoint R_mid in v_b only
      - 'ab_adyn' : pre_b2 + fixed-frame v_in_mid slope a_dyn (with full dR_mid)
      - 'ab_half' : pre_b2 + midpoint dR_mid & dR_tail_half in dR_fwd (keeping pre_b2 v_b & a_dyn)
    """
    n = len(diag["t_end"])
    t_st = st[:, 1]
    idx_st = np.clip(np.searchsorted(t_st, diag["t_end"]), 0, len(t_st) - 1)

    th = np.column_stack([diag["theta_x"], diag["theta_y"]])
    q = np.column_stack([diag["q_x"], diag["q_y"], diag["q_z"], diag["q_w"]])
    R_W = quat_xyzw_to_R(q)
    R_th = np.array([exp_so3(np.array([th[k, 0], th[k, 1], 0.0])) for k in range(n)])
    R_M = np.einsum("nji,njk->nik", R_th, R_W)
    t_M = np.column_stack([diag["t_M_x"], diag["t_M_y"], diag["t_M_z"]])

    use_trap = mode in ("post_b2", "ab_gap", "ab_half")
    use_mid_vb = mode in ("post_b2", "ab_midv")
    use_mid_rot = mode in ("post_b2", "ab_half")
    use_fixed_adyn = mode in ("post_b2", "ab_adyn")

    z_out = np.full((n, 3), np.nan)
    adyn_out = np.full((n, 3), np.nan)
    fmid_out = np.full((n, 3), np.nan)
    gate_out = np.full(n, np.nan)

    buf = []
    last_t_end = -1.0
    has_last_imu = False
    last_imu_t = -1.0
    last_imu_acc = np.zeros(3)
    last_imu_gyr = np.zeros(3)

    for k in range(n):
        t_end = float(diag["t_end"][k])
        row = st[idx_st[k]]
        if abs(row[1] - t_end) < 1e-4:
            t_beg = float(row[0])
            t_imu_first = float(row[3])
            t_imu_last = float(row[4])
            bg = row[19:22].copy()
            i0 = int(np.searchsorted(imu_t, t_imu_first - 1e-6))
            i1 = int(np.searchsorted(imu_t, t_imu_last + 1e-6))
        else:
            t_beg = last_t_end if last_t_end > 0 else t_end - 0.1
            bg = np.array([diag["b_gx"][k], diag["b_gy"][k], diag["b_gz"][k]])
            i0 = int(np.searchsorted(imu_t, t_beg))
            i1 = int(np.searchsorted(imu_t, t_end))

        if i1 <= i0:
            last_t_end = t_end
            continue

        ts = imu_t[i0:i1]
        accs = imu_acc[i0:i1]
        gyrs = imu_gyr[i0:i1]
        n_imu = len(ts)

        t_start = last_t_end if (last_t_end > 0.0 and t_end > last_t_end) else t_beg
        t_mid = 0.5 * (t_start + t_end)

        if not use_trap:
            # Exact IE-2 prepareScan
            f_b = np.mean(accs, axis=0)
            w_b = np.mean(gyrs - bg[None, :], axis=0)
            dR = np.eye(3)
            for j in range(n_imu - 1):
                dt_i = ts[j + 1] - ts[j]
                if 0.0 < dt_i < 0.05:
                    w_mid = 0.5 * ((gyrs[j] - bg) + (gyrs[j + 1] - bg))
                    dR = dR @ exp_so3(w_mid * dt_i)
            dR_head = exp_so3(0.5 * log_so3(dR))
            dR_tail = dR_head.T @ dR
        else:
            # Exact IE3S B2 trapezoidal prepareScan
            f_int = np.zeros(3)
            w_int = np.zeros(3)
            dt_int = 0.0
            dR_head = np.eye(3)
            dR_tail = np.eye(3)

            def integrate_trap(ta, fa, wa, tb, fb, wb):
                nonlocal f_int, w_int, dt_int, dR_head, dR_tail
                if tb <= ta:
                    return
                s0 = max(ta, t_start)
                s1 = min(tb, t_end)
                if s1 <= s0 or (s1 - s0) > 0.05:
                    return
                inv_span = 1.0 / (tb - ta)
                u0 = (s0 - ta) * inv_span
                u1 = (s1 - ta) * inv_span
                f0 = fa + u0 * (fb - fa)
                f1 = fa + u1 * (fb - fa)
                w0 = wa + u0 * (wb - wa)
                w1 = wa + u1 * (wb - wa)
                ds = s1 - s0
                f_int += 0.5 * (f0 + f1) * ds
                w_int += 0.5 * (w0 + w1) * ds
                dt_int += ds
                if s1 <= t_mid:
                    dR_head = dR_head @ exp_so3(0.5 * (w0 + w1) * ds)
                elif s0 >= t_mid:
                    dR_tail = dR_tail @ exp_so3(0.5 * (w0 + w1) * ds)
                else:
                    frac = (t_mid - s0) / ds
                    wm = w0 + frac * (w1 - w0)
                    dR_head = dR_head @ exp_so3(0.5 * (w0 + wm) * (t_mid - s0))
                    dR_tail = dR_tail @ exp_so3(0.5 * (wm + w1) * (s1 - t_mid))

            t_first = ts[0]
            f_first = accs[0]
            w_first = gyrs[0] - bg
            if has_last_imu and last_imu_t < t_first and (t_first - last_imu_t) < 0.05:
                integrate_trap(last_imu_t, last_imu_acc, last_imu_gyr - bg, t_first, f_first, w_first)
            elif t_start < t_first:
                integrate_trap(t_start, f_first, w_first, t_first, f_first, w_first)

            for j in range(n_imu - 1):
                ti, tn = ts[j], ts[j + 1]
                if tn > ti and (tn - ti) < 0.05:
                    integrate_trap(ti, accs[j], gyrs[j] - bg, tn, accs[j + 1], gyrs[j + 1] - bg)

            t_last = ts[-1]
            if t_end > t_last:
                integrate_trap(t_last, accs[-1], gyrs[-1] - bg, t_end, accs[-1], gyrs[-1] - bg)

            has_last_imu = True
            last_imu_t = t_last
            last_imu_acc = accs[-1].copy()
            last_imu_gyr = gyrs[-1].copy()

            if dt_int > 1e-6:
                f_b = f_int / dt_int
                w_b = w_int / dt_int
            else:
                f_b = np.mean(accs, axis=0)
                w_b = np.mean(gyrs - bg[None, :], axis=0)
            dR = dR_head @ dR_tail

        pending = {
            "t_end": t_end,
            "t_mid": t_mid,
            "f_b": f_b,
            "omega_b": w_b,
            "dR_gyro": dR,
            "dR_head_half": dR_head,
            "dR_tail_half": dR_tail,
            "R_map_body": R_M[k],
            "t_M": t_M[k],
            "v_b": np.zeros(3),
            "has_vel": False,
        }

        # Compute z_k using current buf (previous scans) and pending.dR_gyro
        N = len(buf)
        if N >= W:
            win_beg = N - W
            if all(buf[i]["has_vel"] for i in range(win_beg, N)):
                mid = N - (W + 1) // 2
                half = W // 2

                if use_mid_rot:
                    t_win = np.array([buf[win_beg + j]["t_mid"] for j in range(W)])
                else:
                    t_win = np.array([buf[win_beg + j]["t_end"] for j in range(W)])
                w_k = matched_kernel_weights(t_win)

                dR_mid = [np.eye(3) for _ in range(W)]
                R_rel = np.eye(3)
                for step in range(1, half + 1):
                    kk = half + step
                    if use_mid_rot:
                        dR_step = buf[win_beg + kk - 1]["dR_tail_half"] @ buf[win_beg + kk]["dR_head_half"]
                    else:
                        dR_step = buf[win_beg + kk]["dR_gyro"]
                    R_rel = R_rel @ dR_step
                    dR_mid[kk] = R_rel.copy()
                R_rel = np.eye(3)
                for step in range(1, half + 1):
                    kk = half - step
                    if use_mid_rot:
                        dR_step = buf[win_beg + kk]["dR_tail_half"] @ buf[win_beg + kk + 1]["dR_head_half"]
                    else:
                        dR_step = buf[win_beg + kk + 1]["dR_gyro"]
                    R_rel = dR_step @ R_rel
                    dR_mid[kk] = R_rel.T.copy()

                if use_fixed_adyn:
                    t_mean = float(np.mean(t_win))
                    v_in_mid = np.array([dR_mid[j] @ buf[win_beg + j]["v_b"] for j in range(W)])
                    v_mean = np.mean(v_in_mid, axis=0)
                    tau = t_win - t_mean
                    denom = float(np.dot(tau, tau))
                    numer = np.sum(tau[:, None] * (v_in_mid - v_mean[None, :]), axis=0)
                    a_dyn = numer / denom if denom > 1e-6 else np.zeros(3)
                else:
                    t_mean = float(np.mean(t_win))
                    vs = np.array([buf[win_beg + j]["v_b"] for j in range(W)])
                    v_mean = np.mean(vs, axis=0)
                    tau = t_win - t_mean
                    denom = float(np.dot(tau, tau))
                    numer = np.sum(tau[:, None] * (vs - v_mean[None, :]), axis=0)
                    dv_b = numer / denom if denom > 1e-6 else np.zeros(3)
                    a_dyn = dv_b + np.cross(buf[mid]["omega_b"], v_mean)

                f_matched_mid = np.zeros(3)
                for j in range(W):
                    f_matched_mid += w_k[j] * (dR_mid[j] @ buf[win_beg + j]["f_b"])
                g_raw_mid = f_matched_mid - a_dyn

                if use_mid_rot:
                    dR_fwd = buf[mid]["dR_tail_half"].copy()
                    for i in range(mid + 1, N):
                        dR_fwd = dR_fwd @ buf[i]["dR_gyro"]
                    dR_fwd = dR_fwd @ pending["dR_gyro"]
                else:
                    dR_fwd = buf[mid + 1]["dR_gyro"].copy()
                    for i in range(mid + 2, N):
                        dR_fwd = dR_fwd @ buf[i]["dR_gyro"]
                    dR_fwd = dR_fwd @ pending["dR_gyro"]

                z_k = dR_fwd.T @ g_raw_mid
                z_out[k] = z_k
                adyn_out[k] = a_dyn
                fmid_out[k] = f_matched_mid
                g_norm = float(np.linalg.norm(g_raw_mid))
                e_norm = abs(g_norm - G_MAG)
                gate = math.exp(-0.5 * (e_norm / 0.6) ** 2)
                if g_norm < 0.5 * G_MAG or g_norm > 1.5 * G_MAG:
                    gate = 0.0
                gate_out[k] = gate

        # pushPosterior
        if len(buf) > 0:
            dt = t_end - buf[-1]["t_end"]
            if 1e-3 < dt < 1.0:
                dp_m = t_M[k] - buf[-1]["t_M"]
                if use_mid_vb:
                    R_prev = buf[-1]["R_map_body"]
                    R_mid = R_prev @ exp_so3(0.5 * log_so3(R_prev.T @ R_M[k]))
                    pending["v_b"] = R_mid.T @ (dp_m / dt)
                else:
                    pending["v_b"] = R_M[k].T @ (dp_m / dt)
                pending["has_vel"] = True
        buf.append(pending)
        if len(buf) > W + 4:
            buf.pop(0)
        last_t_end = t_end

    return z_out, adyn_out, fmid_out, gate_out


def stats_arr(x):
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return {}
    return {
        "n": int(len(x)),
        "mean": float(np.mean(x)),
        "std": float(np.std(x)),
        "median": float(np.median(x)),
        "p90": float(np.percentile(x, 90)),
        "rms": float(np.sqrt(np.mean(x * x))),
        "max_abs": float(np.max(np.abs(x))),
    }


def main():
    m300 = np.loadtxt(DATASET_ROOT / "ParkingGarage1/m300/imu.txt")
    imu_t = m300[:, 0] * 1e-9
    imu_gyr = m300[:, 8:11]
    imu_acc = m300[:, 14:17]

    d2 = load_csv_dict(OUT_IE2 / "ie_diag.csv")
    st2 = load_states_safe(OUT_IE2 / "states.csv")
    d3 = load_csv_dict(OUT_IE3S / "ie_diag.csv")
    st3 = load_states_safe(OUT_IE3S / "states.csv")

    # 1. Verify exact reproduction of logged z_g
    z2_rep, _, _, _ = replay_grav_obs(d2, st2, imu_t, imu_gyr, imu_acc, mode="pre_b2")
    z3_rep, _, _, _ = replay_grav_obs(d3, st3, imu_t, imu_gyr, imu_acc, mode="post_b2")

    z2_log = np.column_stack([d2["z_gx"], d2["z_gy"], d2["z_gz"]])
    z3_log = np.column_stack([d3["z_gx"], d3["z_gy"], d3["z_gz"]])

    m2 = (d2["ready"] > 0.5) & np.all(np.isfinite(z2_rep), axis=1)
    m3 = (d3["ready"] > 0.5) & np.all(np.isfinite(z3_rep), axis=1)

    err2_mg = (z2_rep[m2] - z2_log[m2]) * MPS2_TO_MG
    err3_mg = (z3_rep[m3] - z3_log[m3]) * MPS2_TO_MG
    print("=== 1. Verification of offline replay vs C++ logged z_g ===")
    print(f"  IE2  pre_b2  replay err (n={np.sum(m2)}): rms=({np.sqrt(np.mean(err2_mg[:,0]**2)):.4f}, {np.sqrt(np.mean(err2_mg[:,1]**2)):.4f}, {np.sqrt(np.mean(err2_mg[:,2]**2)):.4f}) mg, max={np.max(np.abs(err2_mg)):.4f} mg")
    print(f"  IE3S post_b2 replay err (n={np.sum(m3)}): rms=({np.sqrt(np.mean(err3_mg[:,0]**2)):.4f}, {np.sqrt(np.mean(err3_mg[:,1]**2)):.4f}, {np.sqrt(np.mean(err3_mg[:,2]**2)):.4f}) mg, max={np.max(np.abs(err3_mg)):.4f} mg")

    # 2. Compute post_b2 & ablations on THE EXACT SAME IE-2 states!
    modes = ["post_b2", "ab_gap", "ab_midv", "ab_adyn", "ab_half"]
    replays = {"pre_b2": z2_rep}
    for md in modes:
        replays[md], _, _, _ = replay_grav_obs(d2, st2, imu_t, imu_gyr, imu_acc, mode=md)

    # Align d2 & d3 for ba comparison
    i2, i3 = associate(d2["t_end"], d3["t_end"], 0.01)
    el = d2["elapsed_s"][i2]
    omega2 = np.column_stack([d2["omega_x"][i2], d2["omega_y"][i2], d2["omega_z"][i2]]) * RAD2DEG
    ba2 = np.column_stack([d2["b_ax"][i2], d2["b_ay"][i2], d2["b_az"][i2]]) * MPS2_TO_MG
    ba3 = np.column_stack([d3["b_ax"][i3], d3["b_ay"][i3], d3["b_az"][i3]]) * MPS2_TO_MG
    dba = ba3 - ba2

    # Masks
    m10 = (el >= 10.0) & np.all(np.isfinite(replays["pre_b2"][i2]), axis=1) & np.all(np.isfinite(replays["post_b2"][i2]), axis=1)
    spiral = m10 & (np.abs(omega2[:, 2]) > 8.0)
    spiral_up = m10 & (omega2[:, 2] > 8.0)    # ascending spiral (+wz)
    spiral_dn = m10 & (omega2[:, 2] < -8.0)   # descending spiral (-wz)
    straight = m10 & (np.abs(omega2[:, 2]) <= 8.0)

    out = {
        "verification": {
            "ie2_pre_b2_rms_mg": [float(np.sqrt(np.mean(err2_mg[:, j]**2))) for j in range(3)],
            "ie2_pre_b2_max_mg": float(np.max(np.abs(err2_mg))),
            "ie3s_post_b2_rms_mg": [float(np.sqrt(np.mean(err3_mg[:, j]**2))) for j in range(3)],
            "ie3s_post_b2_max_mg": float(np.max(np.abs(err3_mg))),
        },
        "b2_diff_on_ie2_states": {},
        "ablations_spiral": {},
        "vs_gt_gravity": {},
        "windows_20s": [],
    }

    dz_b2 = (replays["post_b2"][i2] - replays["pre_b2"][i2]) * MPS2_TO_MG
    print("\n=== 2. Offline B2 effect on IE-2 states: dz_k = z_postB2 - z_preB2 (mg) vs actual dba = ba_IE3S - ba_IE2 (mg) ===")
    for lbl, mk in [("all_t10", m10), ("spiral_all", spiral), ("spiral_up(+wz)", spiral_up), ("spiral_dn(-wz)", spiral_dn), ("straight_t10", straight)]:
        res = {
            "n": int(np.sum(mk)),
            "wz_mean_dps": float(np.mean(omega2[mk, 2])),
            "dz_x_mg": stats_arr(dz_b2[mk, 0]),
            "dz_y_mg": stats_arr(dz_b2[mk, 1]),
            "dz_z_mg": stats_arr(dz_b2[mk, 2]),
            "dz_xy_norm_mg": stats_arr(np.linalg.norm(dz_b2[mk, :2], axis=1)),
            "dba_x_mg": stats_arr(dba[mk, 0]),
            "dba_y_mg": stats_arr(dba[mk, 1]),
            "dba_z_mg": stats_arr(dba[mk, 2]),
        }
        out["b2_diff_on_ie2_states"][lbl] = res
        print(f"  [{lbl:14s}] n={res['n']:4d} wz={res['wz_mean_dps']:+6.1f}dps | "
              f"dz_B2 mean=({res['dz_x_mg']['mean']:+6.3f}, {res['dz_y_mg']['mean']:+6.3f}, {res['dz_z_mg']['mean']:+6.3f}) rms_xy=({res['dz_x_mg']['rms']:5.2f},{res['dz_y_mg']['rms']:5.2f}) mg | "
              f"actual dba mean=({res['dba_x_mg']['mean']:+6.3f}, {res['dba_y_mg']['mean']:+6.3f}) mg")

    print("\n=== 3. B2 Sub-component ablation on IE-2 states (mg, spiral_all & straight_t10) ===")
    for md in modes:
        dz = (replays[md][i2] - replays["pre_b2"][i2]) * MPS2_TO_MG
        out["ablations_spiral"][md] = {
            "spiral_mean_mg": [float(np.mean(dz[spiral, j])) for j in range(3)],
            "spiral_rms_mg": [float(np.sqrt(np.mean(dz[spiral, j]**2))) for j in range(3)],
            "spiral_up_mean_mg": [float(np.mean(dz[spiral_up, j])) for j in range(3)],
            "spiral_dn_mean_mg": [float(np.mean(dz[spiral_dn, j])) for j in range(3)],
            "straight_mean_mg": [float(np.mean(dz[straight, j])) for j in range(3)],
            "straight_rms_mg": [float(np.sqrt(np.mean(dz[straight, j]**2))) for j in range(3)],
        }
        a = out["ablations_spiral"][md]
        print(f"  {md:8s} | spiral mean=({a['spiral_mean_mg'][0]:+6.3f}, {a['spiral_mean_mg'][1]:+6.3f}) rms=({a['spiral_rms_mg'][0]:5.2f},{a['spiral_rms_mg'][1]:5.2f}) | "
              f"up=({a['spiral_up_mean_mg'][0]:+6.3f},{a['spiral_up_mean_mg'][1]:+6.3f}) dn=({a['spiral_dn_mean_mg'][0]:+6.3f},{a['spiral_dn_mean_mg'][1]:+6.3f}) | "
              f"straight mean=({a['straight_mean_mg'][0]:+6.3f},{a['straight_mean_mg'][1]:+6.3f}) rms=({a['straight_rms_mg'][0]:5.2f},{a['straight_rms_mg'][1]:5.2f})")

    # 4. Compare z_preB2 and z_postB2 against TRUE gravity vector from GT (R_gt_imu^T * [0, 0, g])!
    gt = load_gt_cache("ParkingGarage1")
    gt_t, R_lvl, dR_cal = gt["gt_t"], gt["R_lvl"], gt["dR_cal"]
    im, ig = associate(d2["t_end"][i2], gt_t, 0.05)
    R_gt_imu = np.einsum("nij,kj->nik", R_lvl[ig], dR_cal)
    g_true_b = np.einsum("nji,j->ni", R_gt_imu, np.array([0.0, 0.0, G_MAG])) * MPS2_TO_MG

    z_pre_m = replays["pre_b2"][i2[im]] * MPS2_TO_MG
    z_post_m = replays["post_b2"][i2[im]] * MPS2_TO_MG
    el_m = el[im]
    om_m = omega2[im]
    m10_m = (el_m >= 10.0) & np.all(np.isfinite(z_pre_m), axis=1)
    sp_m = m10_m & (np.abs(om_m[:, 2]) > 8.0)
    st_m = m10_m & (np.abs(om_m[:, 2]) <= 8.0)

    print("\n=== 4. Accuracy of z_preB2 vs z_postB2 against GT gravity g_true_b (mg, note includes true ba!) ===")
    for lbl, mk in [("all_t10", m10_m), ("spiral_t10", sp_m), ("straight_t10", st_m)]:
        e_pre = z_pre_m[mk] - g_true_b[mk]
        e_post = z_post_m[mk] - g_true_b[mk]
        # Note: if true ba is constant across spiral & straight, then (spiral_mean - straight_mean) cancels true ba!
        out["vs_gt_gravity"][lbl] = {
            "pre_mean_mg": [float(np.mean(e_pre[:, j])) for j in range(3)],
            "pre_std_mg": [float(np.std(e_pre[:, j])) for j in range(3)],
            "pre_rms_xy_mg": float(np.sqrt(np.mean(e_pre[:, 0]**2 + e_pre[:, 1]**2))),
            "post_mean_mg": [float(np.mean(e_post[:, j])) for j in range(3)],
            "post_std_mg": [float(np.std(e_post[:, j])) for j in range(3)],
            "post_rms_xy_mg": float(np.sqrt(np.mean(e_post[:, 0]**2 + e_post[:, 1]**2))),
        }
        v = out["vs_gt_gravity"][lbl]
        print(f"  [{lbl:12s}] preB2 : mean=({v['pre_mean_mg'][0]:+6.2f},{v['pre_mean_mg'][1]:+6.2f}) std=({v['pre_std_mg'][0]:5.2f},{v['pre_std_mg'][1]:5.2f}) rms_xy={v['pre_rms_xy_mg']:5.2f} mg")
        print(f"                 postB2: mean=({v['post_mean_mg'][0]:+6.2f},{v['post_mean_mg'][1]:+6.2f}) std=({v['post_std_mg'][0]:5.2f},{v['post_std_mg'][1]:5.2f}) rms_xy={v['post_rms_xy_mg']:5.2f} mg")

    # Spiral-minus-straight bias difference (cancels constant true b_a!)
    sp_minus_st_pre = np.array(out["vs_gt_gravity"]["spiral_t10"]["pre_mean_mg"]) - np.array(out["vs_gt_gravity"]["straight_t10"]["pre_mean_mg"])
    sp_minus_st_post = np.array(out["vs_gt_gravity"]["spiral_t10"]["post_mean_mg"]) - np.array(out["vs_gt_gravity"]["straight_t10"]["post_mean_mg"])
    out["vs_gt_gravity"]["spiral_minus_straight_pre_mg"] = [float(x) for x in sp_minus_st_pre]
    out["vs_gt_gravity"]["spiral_minus_straight_post_mg"] = [float(x) for x in sp_minus_st_post]
    print(f"  [spiral - straight] preB2 =({sp_minus_st_pre[0]:+6.2f}, {sp_minus_st_pre[1]:+6.2f}) mg | postB2=({sp_minus_st_post[0]:+6.2f}, {sp_minus_st_post[1]:+6.2f}) mg")

    # 5. 20s windows of dz_B2 vs actual logged dz_g & actual dba
    print("\n=== 5. 20-second window breakdown: offline dz_B2 vs logged dz_g vs dba (mg) ===")
    dz_log = (np.column_stack([d3["z_gx"][i3], d3["z_gy"][i3], d3["z_gz"][i3]]) -
              np.column_stack([d2["z_gx"][i2], d2["z_gy"][i2], d2["z_gz"][i2]])) * MPS2_TO_MG
    for t0 in range(0, 220, 20):
        t1 = t0 + 20
        mk = (el >= t0) & (el < t1) & np.all(np.isfinite(dz_b2), axis=1)
        if np.sum(mk) == 0:
            continue
        r = {
            "t_win": [t0, t1],
            "wz_mean_dps": float(np.mean(omega2[mk, 2])),
            "dz_b2_mean_mg": [float(np.mean(dz_b2[mk, j])) for j in range(3)],
            "dz_b2_rms_mg": [float(np.sqrt(np.mean(dz_b2[mk, j]**2))) for j in range(3)],
            "dz_log_mean_mg": [float(np.mean(dz_log[mk, j])) for j in range(3)],
            "dba_mean_mg": [float(np.mean(dba[mk, j])) for j in range(3)],
        }
        out["windows_20s"].append(r)
        print(f"  [{t0:3d},{t1:3d})s wz={r['wz_mean_dps']:+6.1f} | dz_B2=({r['dz_b2_mean_mg'][0]:+5.2f},{r['dz_b2_mean_mg'][1]:+5.2f}) rms=({r['dz_b2_rms_mg'][0]:4.2f},{r['dz_b2_rms_mg'][1]:4.2f}) | "
              f"dz_log=({r['dz_log_mean_mg'][0]:+5.2f},{r['dz_log_mean_mg'][1]:+5.2f}) | dba=({r['dba_mean_mg'][0]:+5.2f},{r['dba_mean_mg'][1]:+5.2f}) mg")

    out_path = OUT_DIR / "part2_b2_grav_offline.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
