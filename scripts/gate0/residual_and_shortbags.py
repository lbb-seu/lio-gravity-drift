#!/usr/bin/env python3
"""Deep-dive into attitude-reintegration residuals (+113.5m / 34m RMSE) AND extend reintegration to KISS-ICP + 2 short Bunker bags."""
import csv
import glob
import json
import math
import pathlib
import numpy as np
import rosbag

OUT_DIR = pathlib.Path("/workspace/work/paper-gate0/residual-analysis")
OUT_DIR.mkdir(parents=True, exist_ok=True)

REINT_DIR = pathlib.Path("/workspace/work/bunker-diagnosis/attitude-reintegration")
GT_DIR = pathlib.Path("/workspace/results/bunker/ground_truth")
BAGS = {
    "20260719_230230_15": "/mnt/nvme/Bunker/20260719_230230_15.bag",
    "20260720_092125_104": "/mnt/nvme/Bunker/20260720_092125_104.bag",
    "20260720_151037": "/mnt/nvme/Bunker/20260720_151037.bag",
}


def quat_to_rot(q):
    # q = [qx, qy, qz, qw]
    x, y, z, w = q
    n = math.sqrt(x*x + y*y + z*z + w*w)
    x, y, z, w = x/n, y/n, z/n, w/n
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ], dtype=float)


def rot_to_zyx(R):
    # Returns roll, pitch, yaw in radians
    sy = -R[2, 0]
    sy = max(-1.0, min(1.0, sy))
    pitch = math.asin(sy)
    if abs(math.cos(pitch)) > 1e-9:
        roll = math.atan2(R[2, 1], R[2, 2])
        yaw = math.atan2(R[1, 0], R[0, 0])
    else:
        roll = math.atan2(-R[1, 2], R[1, 1])
        yaw = 0.0
    return roll, pitch, yaw


def zyx_to_rot(roll, pitch, yaw):
    cr, sr = math.cos(roll), math.sin(roll)
    cp, sp = math.cos(pitch), math.sin(pitch)
    cy, sy = math.cos(yaw), math.sin(yaw)
    return np.array([
        [cy*cp, cy*sp*sr - sy*cr, cy*sp*cr + sy*sr],
        [sy*cp, sy*sp*sr + cy*cr, sy*sp*cr - cy*sr],
        [-sp,   cp*sr,            cp*cr],
    ], dtype=float)


def load_tum(path):
    arr = np.loadtxt(path, dtype=float)
    if arr.ndim == 1:
        arr = arr.reshape(1, -1)
    return arr


def load_gt(bag_name):
    p = GT_DIR / f"{bag_name}-enu-positions.txt"
    arr = np.loadtxt(p, dtype=float)
    # cols: t, x, y, z (or tum 8 cols)
    return arr[:, :4]


def associate_nearest(est_t, gt_t, max_dt=0.05):
    # unique nearest <= max_dt
    idx = np.searchsorted(gt_t, est_t)
    pairs = []
    for i, t in enumerate(est_t):
        best_j = None
        best_dt = max_dt + 1.0
        for cand in (idx[i] - 1, idx[i]):
            if 0 <= cand < len(gt_t):
                dt = abs(gt_t[cand] - t)
                if dt < best_dt:
                    best_dt = dt
                    best_j = cand
        if best_j is not None and best_dt <= max_dt:
            pairs.append((best_dt, i, best_j))
    pairs.sort(key=lambda x: x[0])
    used_i, used_j = set(), set()
    matched = []
    for dt, i, j in pairs:
        if i not in used_i and j not in used_j:
            used_i.add(i)
            used_j.add(j)
            matched.append((i, j))
    matched.sort(key=lambda x: x[0])
    ei = np.array([m[0] for m in matched], dtype=int)
    gi = np.array([m[1] for m in matched], dtype=int)
    return ei, gi


def eval_yaw_and_se3(est_t, est_p, gt_t, gt_p):
    ei, gi = associate_nearest(est_t, gt_t, 0.05)
    P = est_p[ei]
    Q = gt_p[gi]
    # Yaw-only + XYZ translation
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H2 = Pc[:, :2].T @ Qc[:, :2]
    U, _, Vt = np.linalg.svd(H2)
    R2 = Vt.T @ U.T
    if np.linalg.det(R2) < 0:
        Vt[-1, :] *= -1
        R2 = Vt.T @ U.T
    P_yaw = np.empty_like(P)
    P_yaw[:, :2] = (R2 @ Pc[:, :2].T).T + Q[:, :2].mean(axis=0)
    P_yaw[:, 2] = Pc[:, 2] + Q[:, 2].mean()
    diff_yaw = P_yaw - Q
    z_err = diff_yaw[:, 2]
    h_err = np.linalg.norm(diff_yaw[:, :2], axis=1)
    # SE3 Umeyama (no scale)
    H3 = Pc.T @ Qc
    U3, _, Vt3 = np.linalg.svd(H3)
    R3 = Vt3.T @ U3.T
    if np.linalg.det(R3) < 0:
        Vt3[-1, :] *= -1
        R3 = Vt3.T @ U3.T
    P_se3 = (R3 @ Pc.T).T + Q.mean(axis=0)
    ate = np.linalg.norm(P_se3 - Q, axis=1)
    path_s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))])
    return {
        "matched": int(len(ei)),
        "path_m": float(path_s[-1]),
        "z_rmse_m": float(np.sqrt(np.mean(z_err**2))),
        "z_end_minus_start_err_m": float((P[-1, 2] - P[0, 2]) - (Q[-1, 2] - Q[0, 2])),
        "h_rmse_m": float(np.sqrt(np.mean(h_err**2))),
        "se3_ate_m": float(np.sqrt(np.mean(ate**2))),
        "ei": ei,
        "gi": gi,
        "z_err": z_err,
        "path_s": path_s,
    }


def load_or_extract_imu(bag_name):
    if bag_name == "20260720_151037":
        npz = np.load("/workspace/work/bunker-diagnosis/stage1-leveling/imu-raw.npz")
        arr = npz["imu"].astype(float)
        # cols: header_s, record_s, ax, ay, az, gx, gy, gz
        return arr[:, 0], arr[:, 2:5]
    cache = OUT_DIR / f"imu-{bag_name}.npz"
    if cache.exists():
        npz = np.load(cache)
        return npz["t"], npz["acc"]
    ts, accs = [], []
    with rosbag.Bag(BAGS[bag_name], "r") as bag:
        for _, msg, _ in bag.read_messages(topics=["/os_cloud_node/imu"]):
            ts.append(msg.header.stamp.to_sec())
            accs.append([msg.linear_acceleration.x, msg.linear_acceleration.y, msg.linear_acceleration.z])
    t = np.asarray(ts, dtype=float)
    acc = np.asarray(accs, dtype=float)
    np.savez(cache, t=t, acc=acc)
    return t, acc


def window_mean_acc(imu_t, imu_acc, query_t, win_s):
    # Centered moving average via cumulative trapezoid integral for exact piecewise linear integration
    dt = np.diff(imu_t)
    mid = 0.5 * (imu_acc[:-1] + imu_acc[1:])
    cum = np.vstack([np.zeros((1, 3)), np.cumsum(mid * dt[:, None], axis=0)])
    half = 0.5 * win_s
    t_lo = np.clip(query_t - half, imu_t[0], imu_t[-1])
    t_hi = np.clip(query_t + half, imu_t[0], imu_t[-1])
    out = np.empty((len(query_t), 3), dtype=float)
    for c in range(3):
        v_lo = np.interp(t_lo, imu_t, cum[:, c])
        v_hi = np.interp(t_hi, imu_t, cum[:, c])
        out[:, c] = (v_hi - v_lo) / np.maximum(t_hi - t_lo, 1e-6)
    return out


def reintegrate_with_acc(tum, imu_t, imu_acc, win_s, delta_roll_rad=0.0, delta_pitch_rad=0.0):
    t = tum[:, 0]
    p = tum[:, 1:4]
    q = tum[:, 4:8]
    mean_f = window_mean_acc(imu_t, imu_acc, t, win_s)
    # R_ext applies constant small rotation from sensor to IMU (delta_roll, delta_pitch)
    R_corr = zyx_to_rot(delta_roll_rad, delta_pitch_rad, 0.0)
    p_new = np.zeros_like(p)
    p_new[0] = p[0]
    R_orig_list = [quat_to_rot(q[i]) for i in range(len(t))]
    for i in range(len(t) - 1):
        R_i = R_orig_list[i]
        ds = R_i.T @ (p[i + 1] - p[i])
        _, _, yaw = rot_to_zyx(R_i)
        f = R_corr @ mean_f[i]
        roll = math.atan2(f[1], f[2])
        pitch = math.atan2(-f[0], math.hypot(f[1], f[2]))
        R_new = zyx_to_rot(roll, pitch, yaw)
        p_new[i + 1] = p_new[i] + R_new @ ds
    return p_new


def fit_constant_extrinsic_offset(tum, imu_t, imu_acc, win_s, gt_t, gt_p):
    # Pure-NumPy coarse-to-fine coordinate search over constant (delta_roll, delta_pitch)
    best_r, best_p = 0.0, 0.0
    best_m = eval_yaw_and_se3(tum[:, 0], reintegrate_with_acc(tum, imu_t, imu_acc, win_s, 0.0, 0.0), gt_t, gt_p)
    best_val = best_m["z_rmse_m"]
    for step_deg in (0.5, 0.15, 0.04, 0.01):
        step = math.radians(step_deg)
        improved = True
        while improved:
            improved = False
            for dr, dp in ((step, 0), (-step, 0), (0, step), (0, -step), (step, step), (step, -step), (-step, step), (-step, -step)):
                cr, cp = best_r + dr, best_p + dp
                m = eval_yaw_and_se3(tum[:, 0], reintegrate_with_acc(tum, imu_t, imu_acc, win_s, cr, cp), gt_t, gt_p)
                if m["z_rmse_m"] < best_val - 1e-4:
                    best_val = m["z_rmse_m"]
                    best_r, best_p = cr, cp
                    best_m = m
                    improved = True
    return {
        "delta_roll_deg": float(math.degrees(best_r)),
        "delta_pitch_deg": float(math.degrees(best_p)),
        "z_rmse_m": best_m["z_rmse_m"],
        "z_end_minus_start_err_m": best_m["z_end_minus_start_err_m"],
        "h_rmse_m": best_m["h_rmse_m"],
        "se3_ate_m": best_m["se3_ate_m"],
    }


def find_trajectories():
    found = {}
    for bag in BAGS:
        found[bag] = {}
        for alg in ("dlio", "fastlio2", "bievr-lio"):
            cands = sorted(glob.glob(f"/workspace/results/bunker/*-{alg}-{bag}/trajectory.tum"))
            if cands:
                found[bag][alg] = cands[-1]
        # KISS-ICP
        kcands = sorted(glob.glob(f"/workspace/results/kiss-icp/*{bag}*/trajectory.tum"))
        if not kcands:
            kcands = sorted(glob.glob(f"/workspace/results/kiss-icp/*{bag}*/*.tum"))
        if kcands:
            found[bag]["kiss-icp"] = kcands[-1]
    return found


def main():
    report = {"part1_existing_reintegration_deepdive": {}, "part2_constant_offset_fit": {}, "part3_all_bags_reintegration": {}}

    # Part 1: Deep-dive existing attitude-reintegration summary + linear fit vs distance
    reint_summary = json.loads((REINT_DIR / "summary.json").read_text())
    gt_long = load_gt("20260720_151037")
    gt_t, gt_p = gt_long[:, 0], gt_long[:, 1:4]

    # Also load RTK derivatives for correlation analysis
    rtk_csv = pathlib.Path("/workspace/work/bunker-diagnosis/stage1-leveling/rtk-derivatives.csv")
    rtk_deriv = None
    if rtk_csv.exists():
        with open(rtk_csv) as f:
            reader = csv.DictReader(f)
            rows = list(reader)
        rtk_deriv = {
            "cols": reader.fieldnames,
            "t": np.array([float(r[reader.fieldnames[0]]) for r in rows]),
            "rows": rows,
        }

    for run in reint_summary["runs"]:
        alg = run["algorithm"]
        alg_res = {"baseline": run["baseline"], "variants": {}}
        for vname in ("A_meanacc_3s", "A_meanacc_5s", "B_RTK_assisted_originalR_singlepass_3s"):
            if vname not in run["variants"]:
                continue
            vdata = run["variants"][vname]
            tum_path = REINT_DIR / f"{alg}-{vname}.tum"
            tum = load_tum(tum_path)
            m = eval_yaw_and_se3(tum[:, 0], tum[:, 1:4], gt_t, gt_p)
            s = m["path_s"]
            z = m["z_err"]
            # Linear fit z(s) = a * s + b
            slope, intercept = np.polyfit(s, z, 1)
            z_pred = slope * s + intercept
            ss_res = np.sum((z - z_pred) ** 2)
            ss_tot = np.sum((z - np.mean(z)) ** 2)
            r2 = 1.0 - ss_res / max(ss_tot, 1e-12)
            detrended_rmse = float(np.sqrt(np.mean((z - z_pred) ** 2)))
            alg_res["variants"][vname] = {
                "z_rmse_m": m["z_rmse_m"],
                "z_end_minus_start_err_m": m["z_end_minus_start_err_m"],
                "h_rmse_m": m["h_rmse_m"],
                "se3_ate_m": m["se3_ate_m"],
                "linear_slope_m_per_m": float(slope),
                "linear_slope_deg": float(math.degrees(math.asin(max(-1.0, min(1.0, slope))))),
                "linear_r2": float(r2),
                "post_linear_detrend_z_rmse_m": detrended_rmse,
            }
        report["part1_existing_reintegration_deepdive"][alg] = alg_res

    # Part 2: Optimize single constant (delta_roll, delta_pitch) on long bag for DLIO, FAST-LIO2, BIEVR-LIO, KISS-ICP
    trajs = find_trajectories()
    report["discovered_trajectories"] = trajs
    imu_t_long, imu_acc_long = load_or_extract_imu("20260720_151037")
    for alg, tpath in trajs["20260720_151037"].items():
        tum = load_tum(tpath)
        report["part2_constant_offset_fit"][alg] = fit_constant_extrinsic_offset(
            tum, imu_t_long, imu_acc_long, 3.0, gt_t, gt_p
        )

    # Part 3: Reintegrate all 3 bags x 4 algorithms (baseline vs A_3s vs A_5s)
    for bag in ("20260719_230230_15", "20260720_092125_104", "20260720_151037"):
        gt = load_gt(bag)
        g_t, g_p = gt[:, 0], gt[:, 1:4]
        imu_t, imu_acc = load_or_extract_imu(bag)
        bag_res = {}
        for alg, tpath in trajs[bag].items():
            tum = load_tum(tpath)
            m0 = eval_yaw_and_se3(tum[:, 0], tum[:, 1:4], g_t, g_p)
            p3 = reintegrate_with_acc(tum, imu_t, imu_acc, 3.0)
            m3 = eval_yaw_and_se3(tum[:, 0], p3, g_t, g_p)
            p5 = reintegrate_with_acc(tum, imu_t, imu_acc, 5.0)
            m5 = eval_yaw_and_se3(tum[:, 0], p5, g_t, g_p)
            # Also test applying the long-bag calibrated constant pitch/roll offset on short bags!
            opt_long = report["part2_constant_offset_fit"].get(alg)
            m3_cal = None
            if opt_long is not None:
                p3c = reintegrate_with_acc(
                    tum, imu_t, imu_acc, 3.0,
                    math.radians(opt_long["delta_roll_deg"]),
                    math.radians(opt_long["delta_pitch_deg"]),
                )
                m3_cal = eval_yaw_and_se3(tum[:, 0], p3c, g_t, g_p)
            def strip(m):
                return {k: m[k] for k in ("matched", "path_m", "z_rmse_m", "z_end_minus_start_err_m", "h_rmse_m", "se3_ate_m")}
            bag_res[alg] = {
                "baseline": strip(m0),
                "A_meanacc_3s": strip(m3),
                "A_meanacc_5s": strip(m5),
                "A_meanacc_3s_with_longbag_const_offset": strip(m3_cal) if m3_cal else None,
            }
        report["part3_all_bags_reintegration"][bag] = bag_res

    (OUT_DIR / "summary.json").write_text(json.dumps(report, indent=2) + "\n")

    # Build clean markdown report
    lines = ["# 离线重积分残差拆解与全数据包扩展报告", ""]
    lines += [
        "## 1. 长包离线重积分残差线性拟合（A 原始均值 vs B RTK 动态加速度补偿）",
        "| 算法 | 方案 | Z RMSE (m) | 终点净 Z 误差 (m) | 线性斜率 (deg) | 线性 R² | 去线性趋势后 Z RMSE (m) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for alg, d in report["part1_existing_reintegration_deepdive"].items():
        for vn, v in d["variants"].items():
            lines.append(
                f"| {alg} | {vn} | {v['z_rmse_m']:.2f} | {v['z_end_minus_start_err_m']:.2f} | "
                f"{v['linear_slope_deg']:.3f}° | {v['linear_r2']:.4f} | {v['post_linear_detrend_z_rmse_m']:.2f} |"
            )

    lines += [
        "",
        "## 2. 长包单个常值 (delta_roll, delta_pitch) 外参/偏置拟合（3s 均值重积分）",
        "| 算法 | 最优 delta_roll | 最优 delta_pitch | 补偿后 Z RMSE (m) | 补偿后终点 Z 误差 (m) |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for alg, v in report["part2_constant_offset_fit"].items():
        lines.append(
            f"| {alg} | {v['delta_roll_deg']:.3f}° | {v['delta_pitch_deg']:.3f}° | {v['z_rmse_m']:.2f} | {v['z_end_minus_start_err_m']:.2f} |"
        )

    lines += [
        "",
        "## 3. 全三包 × 四算法离线重积分对照（Z RMSE, m）",
        "| 数据包 | 算法 | 原始 Z RMSE | A_3s Z RMSE | A_5s Z RMSE | A_3s + 长包常值偏置 | 原始终点 Z 误差 | A_3s 终点 Z 误差 |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for bag, algs in report["part3_all_bags_reintegration"].items():
        for alg, v in algs.items():
            cal_z = f"{v['A_meanacc_3s_with_longbag_const_offset']['z_rmse_m']:.2f}" if v["A_meanacc_3s_with_longbag_const_offset"] else "N/A"
            lines.append(
                f"| {bag} | {alg} | {v['baseline']['z_rmse_m']:.2f} | {v['A_meanacc_3s']['z_rmse_m']:.2f} | "
                f"{v['A_meanacc_5s']['z_rmse_m']:.2f} | {cal_z} | {v['baseline']['z_end_minus_start_err_m']:.2f} | "
                f"{v['A_meanacc_3s']['z_end_minus_start_err_m']:.2f} |"
            )

    (OUT_DIR / "REPORT.md").write_text("\n".join(lines) + "\n")
    print("[residual_and_shortbags] DONE", flush=True)


if __name__ == "__main__":
    main()
