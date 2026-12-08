#!/usr/bin/env python3
"""IEV3-D1 任务 A1：Boreas 起步静止段 IMU 统计 vs IE-v2 纯 IMU 判静三门阈值。

在容器内 /project 下运行：python3 scripts/ie_v3/a1_static.py
只读取 Boreas_skyway / Boreas_freeway（盲测已判定，可用 GT）。
复刻 ie_imu_processing.hpp::checkImuStaticDetail 的三门（按 lidar 帧窗口），
并给出整段静止统计与 warm_bg（静止段原始陀螺均值，rad/s）。
"""
import json, math, pathlib, sys
import numpy as np

ROOT = pathlib.Path("/project")
DATA = pathlib.Path("/mnt/sata/datasets/boreas-rt-view")
SEQS = {"Boreas_skyway": "boreas-2024-12-04-11-45", "Boreas_freeway": "boreas-2025-07-18-16-24"}
OUT = ROOT / "outputs/ie_v3/diag/a1_static.json"

# IE-v2 锁定参数（configs/blind/_configs/*IEV2*.yaml，dmu41 组）
GYR_COV = 3.385e-11
SIG_BA0_MG = 1.7
G_MAG = 9.81
OMEGA_E = 7.2921159e-5
LAT = 43.7
SIG_VSM = 0.3182 * math.pi / 180
W_EFF = 7
R_GC = SIG_VSM ** 2 * W_EFF * 0.1
DPH = 180 / math.pi * 3600
MAX_INI_COUNT = 10  # FAST-LIO 默认（待确认：use-ikfom/common_lib）


def analyse(sid, seq):
    sd = DATA / seq
    imu = np.loadtxt(sd / "m300/imu.txt", max_rows=60000)
    ti = imu[:, 0] * 1e-9
    gyr = imu[:, 8:11]
    acc = imu[:, 14:17]
    lt = np.loadtxt(sd / "metadata/lidar_timestamps.txt", dtype=np.int64)[:3000] * 1e-9
    P = np.loadtxt(sd / "refsys/lidar_poses_ref.txt", max_rows=3000).reshape(-1, 3, 4)
    n = min(len(lt), len(P))
    lt, P = lt[:n], P[:n]
    p = P[:, :, 3]
    disp = np.linalg.norm(p - p[0], axis=1)
    # 起步时刻：GT 位移首次 > 0.05 m（取帧时刻）
    k_move = int(np.argmax(disp > 0.05))
    t_move = lt[k_move]
    # GT 姿态变化（静止段内是否有转动）
    R0 = P[0, :, :3]
    rot_dev = [math.degrees(math.acos(np.clip((np.trace(R0.T @ P[k, :, :3]) - 1) / 2, -1, 1))) for k in range(k_move)]
    t0 = ti[0]
    # 静止段：[t0, t_move-1.0]（陀螺在 GT 位移>5cm 前约 0.5 s 已开始转动，见 a1_frames_*.csv）
    ms = (ti >= t0) & (ti <= t_move - 1.0)
    fs = 1.0 / np.median(np.diff(ti))
    seg = {
        "t_move_rel_s": float(t_move - t0),
        "lidar_first_rel_s": float(lt[0] - t0),
        "n_imu_static": int(ms.sum()),
        "fs_hz": float(fs),
        "gt_rot_dev_max_deg_in_static": float(max(rot_dev) if rot_dev else 0.0),
        "gt_disp_at_tmove_m": float(disp[k_move]),
        "gyr_mean_rad_s": gyr[ms].mean(0).tolist(),
        "gyr_mean_dph": (gyr[ms].mean(0) * DPH).tolist(),
        "gyr_std_rad_s": gyr[ms].std(0).tolist(),
        "acc_mean": acc[ms].mean(0).tolist(),
        "acc_norm_mean": float(np.linalg.norm(acc[ms].mean(0))),
        "acc_std": acc[ms].std(0).tolist(),
    }
    # 静止段中值 1 s 窗陀螺均值的稳定性（零偏可重复性）
    tt = ti[ms]
    wins = []
    for a in np.arange(tt[0], tt[-1] - 1.0, 1.0):
        m = (tt >= a) & (tt < a + 1.0)
        wins.append(gyr[ms][m].mean(0) * DPH)
    seg["gyr_1s_means_dph"] = np.array(wins).round(1).tolist()
    # 白噪声 PSD 一致性：静止段 1 s 均值标准差 vs 白噪声预测
    seg["white_pred_std_per_sample_rad_s"] = math.sqrt(GYR_COV * fs)
    seg["white_pred_std_1s_mean_dph"] = math.sqrt(GYR_COV / 1.0) * DPH
    # PSD 估计：样本方差/fs（等效白噪声 PSD），与手册 gyr_cov 比
    seg["equiv_white_psd_rad2_s"] = (np.array(seg["gyr_std_rad_s"]) ** 2 / fs).tolist()
    seg["equiv_psd_over_manual"] = (np.array(seg["gyr_std_rad_s"]) ** 2 / fs / GYR_COV).tolist()
    # Allan-like：1 s 均值方差 × 1 s → 有效 PSD（低频）
    if len(wins) >= 3:
        w1 = np.array(wins) / DPH
        seg["psd_from_1s_means_rad2_s"] = (w1.var(0) * 1.0).tolist()

    # 逐 lidar 帧复刻三门
    frames = []
    for k in range(1, n):
        if lt[k] > t_move + 3.0:
            break
        m = (ti > lt[k - 1]) & (ti <= lt[k])
        if m.sum() < 2:
            continue
        g = gyr[m]; f = acc[m]
        nn = len(g)
        span = ti[m][-1] - ti[m][0]
        fsw = max(50.0, min(1000.0, (nn - 1) / span)) if span > 1e-4 else 250.0
        dtw = max(1e-3, nn / fsw)
        std_max = float(np.sqrt(g.var(0).max()))
        thr_std = 3 * math.sqrt(GYR_COV * fsw)
        gn = float(np.linalg.norm(g.mean(0)))
        thr_gn = 3 * 300 / DPH + OMEGA_E
        an = abs(float(np.linalg.norm(f.mean(0))) - G_MAG)
        s_ba0 = SIG_BA0_MG * 9.81e-3
        thr_an = 3 * math.sqrt(s_ba0 ** 2 + G_MAG ** 2 * R_GC / dtw)
        frames.append({
            "t_rel": float(lt[k] - t0), "n": nn, "static_gt": bool(lt[k] < t_move),
            "gyr_std_max": std_max, "thr_std": thr_std, "ratio_std": std_max / thr_std,
            "gyr_norm": gn, "thr_norm": thr_gn, "ratio_norm": gn / thr_gn,
            "acc_err": an, "thr_acc": thr_an, "ratio_acc": an / thr_an,
        })
    st = [fr for fr in frames if fr["static_gt"]]
    summ = {}
    for key in ["ratio_std", "ratio_norm", "ratio_acc", "gyr_std_max", "gyr_norm", "acc_err"]:
        v = np.array([fr[key] for fr in st])
        summ[key] = {"min": float(v.min()), "median": float(np.median(v)), "max": float(v.max())}
    summ["thr_std"] = st[0]["thr_std"]; summ["thr_norm"] = st[0]["thr_norm"]; summ["thr_acc"] = st[0]["thr_acc"]
    summ["frac_frames_pass_std"] = float(np.mean([fr["ratio_std"] <= 1 for fr in st]))
    summ["frac_frames_pass_norm"] = float(np.mean([fr["ratio_norm"] <= 1 for fr in st]))
    summ["frac_frames_pass_acc"] = float(np.mean([fr["ratio_acc"] <= 1 for fr in st]))
    summ["first_frame"] = st[0] if st else None
    # 若阈值改用实测噪声底（静止段样本 std 的 3 倍）会怎样：
    seg["frame_gate_summary_static"] = summ
    seg["warm_bg_rad_s"] = seg["gyr_mean_rad_s"]
    return seg, frames


def main():
    res = {}
    for sid, seq in SEQS.items():
        seg, frames = analyse(sid, seq)
        res[sid] = seg
        np.savetxt(ROOT / f"outputs/ie_v3/diag/a1_frames_{sid}.csv",
                   np.array([[fr["t_rel"], fr["static_gt"], fr["gyr_std_max"], fr["thr_std"], fr["gyr_norm"], fr["thr_norm"], fr["acc_err"], fr["thr_acc"]] for fr in frames]),
                   delimiter=",", header="t_rel,static_gt,gyr_std_max,thr_std,gyr_norm,thr_norm,acc_err,thr_acc", fmt="%.6g")
    OUT.write_text(json.dumps(res, indent=1, ensure_ascii=False))
    for sid, s in res.items():
        g = s["frame_gate_summary_static"]
        print(f"== {sid}: t_move={s['t_move_rel_s']:.2f}s (lidar0 {s['lidar_first_rel_s']:.2f}s) gt_rot_dev={s['gt_rot_dev_max_deg_in_static']:.3f}deg")
        print(f"   gyr_mean dph={np.round(s['gyr_mean_dph'],1)} std rad/s={np.array(s['gyr_std_rad_s'])}  white_pred={s['white_pred_std_per_sample_rad_s']:.2e}")
        print(f"   equiv PSD/manual={np.round(s['equiv_psd_over_manual'],1)}  psd_1s={s.get('psd_from_1s_means_rad2_s')}")
        print(f"   acc_norm={s['acc_norm_mean']:.4f}")
        print(f"   1s means dph: {s['gyr_1s_means_dph']}")
        for key in ["ratio_std", "ratio_norm", "ratio_acc"]:
            print(f"   {key}: {g[key]}")
        print(f"   thr std={g['thr_std']:.3e} norm={g['thr_norm']:.3e} acc={g['thr_acc']:.3f}; pass frac std/norm/acc = {g['frac_frames_pass_std']:.2f}/{g['frac_frames_pass_norm']:.2f}/{g['frac_frames_pass_acc']:.2f}")
        print(f"   warm_bg_rad_s = {s['warm_bg_rad_s']}")


if __name__ == "__main__":
    main()
