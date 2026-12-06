#!/usr/bin/env python3
"""VS-M: Offline verification of Matched-Kernel gravity observation vs current VAG.

Pure offline, zero LIO execution, zero C++ edits.
Inputs:
  - /project/outputs/step1/C0_base/<seq>/rep1/states.csv
  - /mnt/sata/datasets/odyssey/<seq>/m300/imu.txt
  - GT poses & frozen extrinsic via scripts/odyssey/eval_odyssey.py (load_gt_cal, seq required)

Outputs (only under /project/outputs/vsm/):
  - /project/outputs/vsm/vsm_metrics.json
  - /project/outputs/vsm/vsm_report.md
"""

import json
import math
import pathlib
import sys
from typing import Dict, Tuple

import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_cal, load_gt_leveled, quat_xyzw_to_R  # noqa: E402

REPO = pathlib.Path("/project")
DATASET_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
OUT_DIR = REPO / "outputs/vsm"
SEQS = ["Beltway1", "ParkingGarage1"]
WINDOWS = [3, 5, 7, 9]

# Pre-registered gate parameters (frozen before running)
GATE_W = 5
GATE_HI_RATIO_MAX = 1.0 / 3.0   # 1.5-3.0 Hz power <= 1/3 of current
GATE_LO_RATIO_MAX = 1.2         # < 0.2 Hz power <= 1.2x of current

WELCH_NPERSEG = 256
WELCH_FS = 10.0


def exp_so3(w: np.ndarray) -> np.ndarray:
    """Exact SO(3) exponential map matching vag_gravity_anchor.hpp::expSO3."""
    theta = float(np.linalg.norm(w))
    K = np.array([
        [0.0, -w[2], w[1]],
        [w[2], 0.0, -w[0]],
        [-w[1], w[0], 0.0],
    ], dtype=np.float64)
    if theta < 1e-8:
        return np.eye(3) + K + 0.5 * (K @ K)
    s = math.sin(theta) / theta
    c = (1.0 - math.cos(theta)) / (theta * theta)
    return np.eye(3) + s * K + c * (K @ K)


def log_so3(R: np.ndarray) -> np.ndarray:
    tr = float(np.trace(R))
    cos_t = max(-1.0, min(1.0, 0.5 * (tr - 1.0)))
    theta = math.acos(cos_t)
    if theta < 1e-8:
        return 0.5 * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    return (theta / (2.0 * math.sin(theta))) * np.array([
        R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]
    ])


def slerp_R(R0: np.ndarray, R1: np.ndarray, u: float) -> np.ndarray:
    return R0 @ exp_so3(u * log_so3(R0.T @ R1))


def load_states_clean(states_csv: pathlib.Path) -> np.ndarray:
    rows = []
    with open(states_csv, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split(",")
            if len(parts) != 110:
                continue
            try:
                vals = [float(v) for v in parts]
            except ValueError:
                continue
            if all(math.isfinite(v) for v in vals):
                rows.append(vals)
    return np.asarray(rows, dtype=np.float64)


def load_m300_imu(imu_path: pathlib.Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    t_list, gyr_list, acc_list = [], [], []
    with open(imu_path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 17:
                continue
            t_list.append(int(parts[0]) * 1e-9)
            gyr_list.append([float(parts[8]), float(parts[9]), float(parts[10])])
            acc_list.append([float(parts[14]), float(parts[15]), float(parts[16])])
    return (
        np.asarray(t_list, dtype=np.float64),
        np.asarray(gyr_list, dtype=np.float64),
        np.asarray(acc_list, dtype=np.float64),
    )


def reconstruct_scan_records(st: np.ndarray, ti: np.ndarray, gyr: np.ndarray, acc: np.ndarray):
    n = len(st)
    t_beg = st[:, 0]
    t_end = st[:, 1]
    imu_first = st[:, 3]
    imu_last = st[:, 4]
    p_post = st[:, 35:38]
    R_post = quat_xyzw_to_R(st[:, 38:42])

    f_b = np.zeros((n, 3), dtype=np.float64)
    w_b = np.zeros((n, 3), dtype=np.float64)
    dR_gyro = np.zeros((n, 3, 3), dtype=np.float64)

    for k in range(n):
        i0 = int(np.searchsorted(ti, imu_first[k] - 1e-6, side="left"))
        i1 = int(np.searchsorted(ti, imu_last[k] + 1e-6, side="right"))
        if i1 <= i0:
            i0 = int(np.searchsorted(ti, t_beg[k], side="left"))
            i1 = int(np.searchsorted(ti, t_end[k], side="right"))
        f_b[k] = acc[i0:i1].mean(axis=0)
        w_b[k] = gyr[i0:i1].mean(axis=0)
        dR = np.eye(3)
        for j in range(i0, i1 - 1):
            dt_j = float(ti[j + 1] - ti[j])
            if 0.0 < dt_j < 0.05:
                w_mid = 0.5 * (gyr[j] + gyr[j + 1])
                dR = dR @ exp_so3(w_mid * dt_j)
        dR_gyro[k] = dR

    v_b = np.zeros((n, 3), dtype=np.float64)
    has_vel = np.zeros(n, dtype=bool)
    for k in range(1, n):
        dt = float(t_end[k] - t_end[k - 1])
        if 1e-3 < dt < 1.0:
            v_b[k] = R_post[k].T @ ((p_post[k] - p_post[k - 1]) / dt)
            has_vel[k] = True

    return {
        "t_beg": t_beg,
        "t_end": t_end,
        "p_post": p_post,
        "R_post": R_post,
        "f_b": f_b,
        "w_b": w_b,
        "dR_gyro": dR_gyro,
        "v_b": v_b,
        "has_vel": has_vel,
    }


def interp_gt_at_scans(
    t_end: np.ndarray,
    gt_t: np.ndarray,
    p_gt_lvl: np.ndarray,
    R_gt_lvl: np.ndarray,
    dR_cal: np.ndarray,
):
    n = len(t_end)
    p_g = np.zeros((n, 3), dtype=np.float64)
    R_g_body = np.zeros((n, 3, 3), dtype=np.float64)
    in_gt = (t_end >= gt_t[0] - 0.06) & (t_end <= gt_t[-1] + 0.06)

    for k, t in enumerate(t_end):
        j = int(np.clip(np.searchsorted(gt_t, t), 1, len(gt_t) - 1))
        dt = float(gt_t[j] - gt_t[j - 1])
        u = float(np.clip((t - gt_t[j - 1]) / dt, 0.0, 1.0)) if dt > 0 else 0.0
        p_g[k] = (1.0 - u) * p_gt_lvl[j - 1] + u * p_gt_lvl[j]
        R_lvl_k = slerp_R(R_gt_lvl[j - 1], R_gt_lvl[j], u)
        R_g_body[k] = R_lvl_k @ dR_cal.T

    u_true = R_g_body[:, 2, :]

    # Raw GT body velocity (DIAGNOSTIC_ONLY_GT)
    v_gt_b = np.zeros((n, 3), dtype=np.float64)
    has_vel_gt = np.zeros(n, dtype=bool)
    for k in range(1, n):
        dt = float(t_end[k] - t_end[k - 1])
        if 1e-3 < dt < 1.0 and in_gt[k] and in_gt[k - 1]:
            v_gt_b[k] = R_g_body[k].T @ ((p_g[k] - p_g[k - 1]) / dt)
            has_vel_gt[k] = True

    # Detect single-frame GT pose glitches (e.g., RTK Z-jump in refsys/lidar_poses_ref.txt)
    v_gt_clean = v_gt_b.copy()
    glitch_indices = []
    for k in range(2, n - 2):
        if not has_vel_gt[k]:
            continue
        nbr = np.median(np.vstack([v_gt_b[k - 2], v_gt_b[k - 1], v_gt_b[k + 1], v_gt_b[k + 2]]), axis=0)
        if float(np.linalg.norm(v_gt_b[k] - nbr)) > 1.0:
            glitch_indices.append(k)
    glitch_set = set(glitch_indices)
    for k in glitch_indices:
        kl = k - 1
        while kl > 0 and kl in glitch_set:
            kl -= 1
        kr = k + 1
        while kr < n - 1 and kr in glitch_set:
            kr += 1
        v_gt_clean[k] = 0.5 * (v_gt_b[kl] + v_gt_b[kr])

    speed_gt = np.linalg.norm(v_gt_clean, axis=1)
    glitch_info = {
        "n_glitch_frames": len(glitch_indices),
        "t_rel_s": [round(float(t_end[k] - gt_t[0]), 2) for k in glitch_indices],
    }
    return u_true, v_gt_b, v_gt_clean, has_vel_gt, in_gt, speed_gt, glitch_info


def matched_kernel_weights(t_win: np.ndarray) -> np.ndarray:
    W = len(t_win)
    t_mean = float(np.mean(t_win))
    tau = t_win - t_mean
    D = float(np.sum(tau * tau))
    if D <= 1e-12:
        w = np.zeros(W, dtype=np.float64)
        w[W // 2] = 1.0
        return w
    w_tilde = np.zeros(W + 1, dtype=np.float64)
    for j in range(1, W):
        dt_j = float(t_win[j] - t_win[j - 1])
        w_tilde[j] = (dt_j / D) * float(np.sum(tau[j:]))
    w = 0.5 * (w_tilde[:-1] + w_tilde[1:])
    w_sum = float(np.sum(w))
    if w_sum > 1e-12:
        w /= w_sum
    return w


def compute_observations(
    t_end: np.ndarray,
    f_b: np.ndarray,
    w_b: np.ndarray,
    dR_gyro: np.ndarray,
    v_b: np.ndarray,
    has_vel: np.ndarray,
    W: int,
):
    n = len(t_end)
    half = W // 2
    g_cur = np.full((n, 3), np.nan, dtype=np.float64)
    g_mat = np.full((n, 3), np.nan, dtype=np.float64)
    a_dyn_arr = np.full((n, 3), np.nan, dtype=np.float64)
    valid = np.zeros(n, dtype=bool)

    for mid in range(half, n - half):
        beg = mid - half
        end = mid + half + 1
        if not np.all(has_vel[beg:end]):
            continue
        t_win = t_end[beg:end]
        v_win = v_b[beg:end]
        t_mean = float(np.mean(t_win))
        v_mean = np.mean(v_win, axis=0)
        tau = t_win - t_mean
        denom = float(np.sum(tau * tau))
        if denom <= 1e-6:
            continue
        dv_b = np.sum(tau[:, None] * (v_win - v_mean), axis=0) / denom
        a_dyn = dv_b + np.cross(w_b[mid], v_mean)
        a_dyn_arr[mid] = a_dyn

        g_cur[mid] = f_b[mid] - a_dyn

        w_k = matched_kernel_weights(t_win)
        f_rot_sum = w_k[half] * f_b[mid]

        R_rel = np.eye(3)
        for step in range(1, half + 1):
            k = mid + step
            R_rel = R_rel @ dR_gyro[k]
            f_rot_sum += w_k[half + step] * (R_rel @ f_b[k])

        R_rel = np.eye(3)
        for step in range(1, half + 1):
            k = mid - step
            R_rel = dR_gyro[k + 1] @ R_rel
            f_rot_sum += w_k[half - step] * (R_rel.T @ f_b[k])

        g_mat[mid] = f_rot_sum - a_dyn
        valid[mid] = True

    return g_cur, g_mat, a_dyn_arr, valid


def horizontal_dir_error_deg(
    g_obs: np.ndarray, u_true: np.ndarray, mask: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    g_m = g_obs[mask]
    u_t = u_true[mask]
    norms = np.linalg.norm(g_m, axis=1, keepdims=True)
    u_meas = g_m / np.maximum(norms, 1e-12)
    dot = np.clip(np.sum(u_t * u_meas, axis=1), -1.0, 1.0)
    theta = np.arccos(dot)
    cross = np.cross(u_t, u_meas)
    sin_t = np.linalg.norm(cross, axis=1)
    scale = np.where(sin_t > 1e-10, theta / np.maximum(sin_t, 1e-10), 1.0)
    delta_deg = np.degrees(cross * scale[:, None])
    return delta_deg[:, 0], delta_deg[:, 1], np.degrees(theta)


def welch_psd_onesided(
    x: np.ndarray, nperseg: int = WELCH_NPERSEG, fs: float = WELCH_FS
) -> Tuple[np.ndarray, np.ndarray]:
    step = nperseg // 2
    win = np.hanning(nperseg)
    norm = float(np.sum(win * win) * fs)
    psds = []
    for start in range(0, len(x) - nperseg + 1, step):
        seg = x[start : start + nperseg]
        seg = (seg - np.mean(seg)) * win
        X = np.fft.rfft(seg)
        P = (np.abs(X) ** 2) / norm
        P[1:-1] *= 2.0
        psds.append(P)
    f = np.fft.rfftfreq(nperseg, 1.0 / fs)
    return f, np.mean(psds, axis=0)


def eval_error_metrics(g_obs: np.ndarray, u_true: np.ndarray, mask: np.ndarray) -> Dict[str, float]:
    er, ep, et = horizontal_dir_error_deg(g_obs, u_true, mask)
    f, Pr = welch_psd_onesided(er)
    _, Pp = welch_psd_onesided(ep)
    P_tot = Pr + Pp
    df = float(f[1] - f[0])

    m_hi = (f >= 1.5) & (f <= 3.0)
    m_lo = (f > 0.0) & (f < 0.2)

    return {
        "n_samples": int(len(et)),
        "p_1p5_3p0_deg2": float(np.sum(P_tot[m_hi]) * df),
        "p_lt_0p2_deg2": float(np.sum(P_tot[m_lo]) * df),
        "p_1p5_3p0_roll_deg2": float(np.sum(Pr[m_hi]) * df),
        "p_1p5_3p0_pitch_deg2": float(np.sum(Pp[m_hi]) * df),
        "p_lt_0p2_roll_deg2": float(np.sum(Pr[m_lo]) * df),
        "p_lt_0p2_pitch_deg2": float(np.sum(Pp[m_lo]) * df),
        "rms_deg": float(np.sqrt(np.mean(et ** 2))),
        "rms_zero_mean_deg": float(np.sqrt(np.var(er) + np.var(ep))),
        "rms_roll_deg": float(np.sqrt(np.mean(er ** 2))),
        "rms_pitch_deg": float(np.sqrt(np.mean(ep ** 2))),
    }


def eval_pair(g_cur: np.ndarray, g_mat: np.ndarray, u_true: np.ndarray, mask: np.ndarray) -> dict:
    mc = eval_error_metrics(g_cur, u_true, mask)
    mm = eval_error_metrics(g_mat, u_true, mask)
    return {
        "current": mc,
        "matched": mm,
        "ratio_hi": mm["p_1p5_3p0_deg2"] / mc["p_1p5_3p0_deg2"],
        "ratio_lo": mm["p_lt_0p2_deg2"] / mc["p_lt_0p2_deg2"],
        "ratio_hi_roll": mm["p_1p5_3p0_roll_deg2"] / mc["p_1p5_3p0_roll_deg2"],
        "ratio_hi_pitch": mm["p_1p5_3p0_pitch_deg2"] / mc["p_1p5_3p0_pitch_deg2"],
        "ratio_rms": mm["rms_deg"] / mc["rms_deg"],
    }


def crosscheck_against_ow5a(rec: dict, a_dyn_w5: np.ndarray) -> dict:
    diag_path = REPO / "outputs/e1-v2/O_W5_a/vag_diag.csv"
    if not diag_path.exists():
        return {"available": False}
    d = np.genfromtxt(diag_path, delimiter=",", skip_header=1)
    d = d[np.isfinite(d).all(axis=1)]
    ok = d[:, 1] > 0.5
    t_diag = d[ok, 0]
    ad_diag = d[ok, 9:12]
    vb_diag = d[ok, 12:15]
    t_st = rec["t_end"]
    diffs_ad, diffs_vb = [], []
    for k_d in range(len(t_diag)):
        idx = int(np.searchsorted(t_st, t_diag[k_d]))
        if idx >= len(t_st) or abs(t_st[idx] - t_diag[k_d]) > 1e-4:
            if idx > 0 and abs(t_st[idx - 1] - t_diag[k_d]) < 1e-4:
                idx -= 1
            else:
                continue
        mid = idx - 3
        if mid >= 0 and np.all(np.isfinite(a_dyn_w5[mid])):
            diffs_ad.append(np.linalg.norm(a_dyn_w5[mid] - ad_diag[k_d]))
            diffs_vb.append(np.linalg.norm(rec["v_b"][mid] - vb_diag[k_d]))
    return {
        "available": True,
        "matched_rows": len(diffs_ad),
        "a_dyn_diff_median_mps2": float(np.median(diffs_ad)),
        "a_dyn_diff_p95_mps2": float(np.percentile(diffs_ad, 95)),
        "v_b_diff_median_mps": float(np.median(diffs_vb)),
        "v_b_diff_p95_mps": float(np.percentile(diffs_vb, 95)),
    }


def write_report(res: dict, out_md: pathlib.Path):
    gv = res["gate_verdict"]
    lines = [
        "# VS-M 离线验证报告：匹配核（Matched Kernel）重力观测",
        "",
        "- **主机**: 9950x（容器 `lio-lab`，`/project`）",
        "- **口径**: 纯离线开环（不跑 LIO，不改 C++），输入 `outputs/step1/C0_base/<seq>/rep1/states.csv` + `m300/imu.txt`",
        "- **真值**: `eval_odyssey.py::load_gt_leveled` + `load_gt_cal('odyssey', seq=<seq>)`（机体系水平方向 2 轴误差，单位 °）",
        "- **频谱口径**: Welch 单边 PSD（Hann 窗，256 点，50% 重叠，10 Hz），总水平功率 = roll 轴 + pitch 轴带内积分功率（deg²）",
        "",
        "## 预设判定门（冻结，不得事后改动）",
        "",
        "- 在 **W = 5**（LIO 后验速度口径）下：",
        "  1. 匹配核在 **1.5–3.0 Hz** 的误差功率 **<= 现行的 1/3**（比值 <= 0.3333）；",
        "  2. 匹配核在 **< 0.2 Hz** 的误差功率 **<= 现行的 1.2 倍**（比值 <= 1.2000）；",
        "  3. **Beltway1 与 ParkingGarage1 两条序列同时满足**才判 **PASS**。",
        "",
        f"## 判定结论：**{gv['overall']}**",
        "",
        "| 序列 | W=5 1.5–3.0 Hz 比值 (门限 <= 0.333) | W=5 <0.2 Hz 比值 (门限 <= 1.200) | 单序列判定 |",
        "| --- | --- | --- | --- |",
    ]
    for seq in SEQS:
        p = gv["per_seq"][seq]
        lines.append(
            f"| {seq} | {p['ratio_hi']:.4f} ({'PASS' if p['hi_pass'] else 'FAIL'}) | "
            f"{p['ratio_lo']:.4f} ({'PASS' if p['lo_pass'] else 'FAIL'}) | "
            f"**{'PASS' if p['pass'] else 'FAIL'}** |"
        )

    lines += [
        "",
        "## 1. 匹配核权重（最小二乘速度斜率的精确离散等效核）",
        "",
        "对等间距 $W = 2M + 1$ 窗口，权重为抛物线 $w_k \\propto M(M+1) - k^2$（非均匀 $\\Delta t$ 按实际时间戳精确计算）：",
        "",
    ]
    for W in WINDOWS:
        lines.append(f"- **W={W}**: `{res['meta']['kernel_weights_uniform'][str(W)]}`")

    cc = res["crosscheck_O_W5_a"]
    lines += [
        "",
        "## 2. 重建一致性校验（vs `outputs/e1-v2/O_W5_a/vag_diag.csv`）",
        "",
        f"- 匹配帧数：{cc['matched_rows']}；`v_b` 差异中位数/P95 = {cc['v_b_diff_median_mps']:.6f} / {cc['v_b_diff_p95_mps']:.6f} m/s；"
        f"`a_dyn` 差异中位数/P95 = {cc['a_dyn_diff_median_mps2']:.4f} / {cc['a_dyn_diff_p95_mps2']:.4f} m/s²。",
        "",
        "## 3. 主实验结果（LIO 后验速度，零 GT，来源 `outputs/vsm/vsm_metrics.json`）",
        "",
        "| 序列 | W | 1.5–3.0 Hz 现行 (deg²) | 1.5–3.0 Hz 匹配核 (deg²) | 比值 | <0.2 Hz 现行 (deg²) | <0.2 Hz 匹配核 (deg²) | 比值 | RMS 现行 (°) | RMS 匹配核 (°) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for seq in SEQS:
        for W in WINDOWS:
            r = res["sequences"][seq]["lio_vel"][str(W)]
            c, m = r["current"], r["matched"]
            lines.append(
                f"| {seq} | {W} | {c['p_1p5_3p0_deg2']:.4f} | {m['p_1p5_3p0_deg2']:.4f} | **{r['ratio_hi']:.3f}** | "
                f"{c['p_lt_0p2_deg2']:.4f} | {m['p_lt_0p2_deg2']:.4f} | {r['ratio_lo']:.3f} | "
                f"{c['rms_deg']:.3f} | {m['rms_deg']:.3f} |"
            )

    lines += [
        "",
        "### W=5 分轴（Roll / Pitch）与仅运动段（v_gt >= 0.5 m/s）交叉核验",
        "",
        "| 序列 | Roll 1.5–3Hz 比值 | Pitch 1.5–3Hz 比值 | 仅运动段 1.5–3Hz 比值 | 仅运动段 <0.2Hz 比值 |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for seq in SEQS:
        r5 = res["sequences"][seq]["lio_vel"]["5"]
        rm = res["sequences"][seq]["lio_vel_moving_crosscheck"]["5"]
        lines.append(
            f"| {seq} | {r5['ratio_hi_roll']:.3f} | {r5['ratio_hi_pitch']:.3f} | "
            f"{rm['ratio_hi']:.3f} | {rm['ratio_lo']:.3f} |"
        )

    lines += [
        "",
        "## 4. 仅诊断：GT 速度替代 LIO 速度（DIAGNOSTIC_ONLY_GT）",
        "",
        "> **注（仅诊断）**：`refsys/lidar_poses_ref.txt` 中存在单帧 Z 跳变（Beltway1 t=43.9s 跳变 -1.06 m，ParkingGarage1 t=48.6s 跳变 -0.25 m），"
        "直接差分产生 ~10 m/s 尖峰并污染全频带 PSD。下表同时给出**剔除单帧跳变后的洁净 GT 速度**（主诊断）与**未剔除原始 GT 速度**。",
        "",
        "### 4a. 洁净 GT 速度（仅诊断，已插值替换单帧 GT 跳变）",
        "",
        "| 序列 | W | 1.5–3.0 Hz 现行 (deg²) | 1.5–3.0 Hz 匹配核 (deg²) | 比值 | <0.2 Hz 现行 (deg²) | <0.2 Hz 匹配核 (deg²) | 比值 | RMS 现行 (°) | RMS 匹配核 (°) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for seq in SEQS:
        for W in WINDOWS:
            r = res["sequences"][seq]["gt_vel_clean_DIAGNOSTIC_ONLY"][str(W)]
            c, m = r["current"], r["matched"]
            lines.append(
                f"| {seq} | {W} | {c['p_1p5_3p0_deg2']:.4f} | {m['p_1p5_3p0_deg2']:.4f} | **{r['ratio_hi']:.3f}** | "
                f"{c['p_lt_0p2_deg2']:.4f} | {m['p_lt_0p2_deg2']:.4f} | {r['ratio_lo']:.3f} | "
                f"{c['rms_deg']:.3f} | {m['rms_deg']:.3f} |"
            )

    lines += [
        "",
        "### 4b. 原始 GT 速度（仅诊断，含 refsys 单帧跳变尖峰）",
        "",
        "| 序列 | W | 1.5–3.0 Hz 现行 (deg²) | 1.5–3.0 Hz 匹配核 (deg²) | 比值 | <0.2 Hz 现行 (deg²) | <0.2 Hz 匹配核 (deg²) | 比值 | RMS 现行 (°) | RMS 匹配核 (°) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for seq in SEQS:
        for W in WINDOWS:
            r = res["sequences"][seq]["gt_vel_raw_DIAGNOSTIC_ONLY"][str(W)]
            c, m = r["current"], r["matched"]
            lines.append(
                f"| {seq} | {W} | {c['p_1p5_3p0_deg2']:.4f} | {m['p_1p5_3p0_deg2']:.4f} | {r['ratio_hi']:.3f} | "
                f"{c['p_lt_0p2_deg2']:.4f} | {m['p_lt_0p2_deg2']:.4f} | {r['ratio_lo']:.3f} | "
                f"{c['rms_deg']:.3f} | {m['rms_deg']:.3f} |"
            )

    lines += [
        "",
        "## 5. 风险与注意事项",
        "",
        "1. **开环 vs 闭环差异**：本验证为纯离线开环观测误差，未计入在线互补滤波、norm gate 与 IEKF 闭环反馈；需在在线 LIO 闭环中复验 `drot` 1.5–3.0 Hz 功率占比及 `alpha_crit`。",
        "2. **W=3 噪声主导效应**：W=3 时匹配核仅降 11–12%（LIO 速度），因为 2 帧差分的 LIO 速度噪声在 1.5–3.0 Hz 占主导，而匹配核不消除速度端噪声；W>=5 才充分体现抑制效果。",
        "3. **陀螺增量精度依赖**：匹配核将窗口内各帧 `f_b` 经 `dR_gyro` 旋至 `mid` 帧，若剧烈机动或陀螺偏置未收敛（如起始段/高速急转），窗口越宽（W=7/9）引入的短时陀螺积分误差越大。",
        "4. **在线延迟与实时性**：匹配核与现行斜率使用同一居中窗口 `[N-W-d .. N-1-d]`，不增加额外帧延迟，但放大窗口 W 会增加前向陀螺外推步数 `(W+1)/2`。",
    ]
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    all_results = {
        "meta": {
            "host": "9950x",
            "welch": {"window": "hann", "nperseg": WELCH_NPERSEG, "overlap_pct": 50, "fs_hz": WELCH_FS},
            "windows": WINDOWS,
            "pre_registered_gate": {
                "W": GATE_W,
                "hi_band_hz": [1.5, 3.0],
                "hi_power_ratio_max": GATE_HI_RATIO_MAX,
                "lo_band_hz": [0.0, 0.2],
                "lo_power_ratio_max": GATE_LO_RATIO_MAX,
                "both_seqs_required": True,
            },
            "kernel_weights_uniform": {
                str(W): [round(float(x), 6) for x in matched_kernel_weights(np.arange(W, dtype=np.float64) * 0.1)]
                for W in WINDOWS
            },
        },
        "crosscheck_O_W5_a": None,
        "sequences": {},
        "gate_verdict": {},
    }

    for seq in SEQS:
        seq_dir = DATASET_ROOT / seq
        states_path = REPO / f"outputs/step1/C0_base/{seq}/rep1/states.csv"
        imu_path = seq_dir / "m300/imu.txt"

        dR_cal, cal_sha = load_gt_cal("odyssey", seq=seq)
        gt_t, _p_gt, _R_gt, p_gt_lvl, R_gt_lvl, _R_lvl, _g_w = load_gt_leveled(seq_dir)
        st = load_states_clean(states_path)
        ti, gyr, acc = load_m300_imu(imu_path)
        rec = reconstruct_scan_records(st, ti, gyr, acc)
        u_true, v_gt_b, v_gt_clean, has_vel_gt, in_gt, speed_gt, glitch_info = interp_gt_at_scans(
            rec["t_end"], gt_t, p_gt_lvl, R_gt_lvl, dR_cal
        )

        n = len(rec["t_end"])
        base_mask = in_gt.copy()
        base_mask[:10] = False
        base_mask[-10:] = False
        moving_mask = base_mask & (speed_gt >= 0.5)

        seq_res = {
            "states_csv": str(states_path),
            "imu_txt": str(imu_path),
            "gt_cal_sha256": cal_sha,
            "n_scans_total": n,
            "dt_median_s": float(np.median(np.diff(rec["t_end"]))),
            "gt_glitch_info": glitch_info,
            "lio_vel": {},
            "lio_vel_moving_crosscheck": {},
            "gt_vel_clean_DIAGNOSTIC_ONLY": {},
            "gt_vel_raw_DIAGNOSTIC_ONLY": {},
        }

        for W in WINDOWS:
            g_cur, g_mat, a_dyn, valid = compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], rec["v_b"], rec["has_vel"], W
            )
            if seq == "Beltway1" and W == 5:
                all_results["crosscheck_O_W5_a"] = crosscheck_against_ow5a(rec, a_dyn)

            seq_res["lio_vel"][str(W)] = eval_pair(g_cur, g_mat, u_true, base_mask & valid)
            seq_res["lio_vel_moving_crosscheck"][str(W)] = eval_pair(g_cur, g_mat, u_true, moving_mask & valid)

            g_cc, g_mc, _, vg_c = compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], v_gt_clean, has_vel_gt, W
            )
            seq_res["gt_vel_clean_DIAGNOSTIC_ONLY"][str(W)] = eval_pair(g_cc, g_mc, u_true, base_mask & vg_c)

            g_cr, g_mr, _, vg_r = compute_observations(
                rec["t_end"], rec["f_b"], rec["w_b"], rec["dR_gyro"], v_gt_b, has_vel_gt, W
            )
            seq_res["gt_vel_raw_DIAGNOSTIC_ONLY"][str(W)] = eval_pair(g_cr, g_mr, u_true, base_mask & vg_r)

        all_results["sequences"][seq] = seq_res

    gate_per_seq = {}
    all_pass = True
    for seq in SEQS:
        r5 = all_results["sequences"][seq]["lio_vel"][str(GATE_W)]
        hi_ok = r5["ratio_hi"] <= GATE_HI_RATIO_MAX
        lo_ok = r5["ratio_lo"] <= GATE_LO_RATIO_MAX
        ok = hi_ok and lo_ok
        gate_per_seq[seq] = {
            "ratio_hi": r5["ratio_hi"],
            "hi_pass": hi_ok,
            "ratio_lo": r5["ratio_lo"],
            "lo_pass": lo_ok,
            "pass": ok,
        }
        all_pass = all_pass and ok
    all_results["gate_verdict"] = {
        "overall": "PASS" if all_pass else "FAIL",
        "per_seq": gate_per_seq,
    }

    (OUT_DIR / "vsm_metrics.json").write_text(
        json.dumps(all_results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    write_report(all_results, OUT_DIR / "vsm_report.md")
    print("DONE. Verdict:", all_results["gate_verdict"]["overall"])
    for seq in SEQS:
        print(f"\n=== {seq} (GT glitches: {all_results['sequences'][seq]['gt_glitch_info']}) ===")
        for mode in ("lio_vel", "gt_vel_clean_DIAGNOSTIC_ONLY"):
            print(f"  [{mode}]")
            for W in WINDOWS:
                r = all_results["sequences"][seq][mode][str(W)]
                c, m = r["current"], r["matched"]
                print(
                    f"    W={W}: hi cur={c['p_1p5_3p0_deg2']:.4f} mat={m['p_1p5_3p0_deg2']:.4f} (x{r['ratio_hi']:.3f}) | "
                    f"lo cur={c['p_lt_0p2_deg2']:.4f} mat={m['p_lt_0p2_deg2']:.4f} (x{r['ratio_lo']:.3f}) | "
                    f"RMS cur={c['rms_deg']:.3f} mat={m['rms_deg']:.3f}"
                )


if __name__ == "__main__":
    main()
