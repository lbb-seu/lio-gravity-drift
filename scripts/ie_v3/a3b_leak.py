#!/usr/bin/env python3
"""IEV3-D1 任务 A3b：b_gz 误差 → 航向漂移的"泄漏系数"。
LIO 中偏航每帧被 LiDAR 观测，零偏误差并非开环积分。逐 60 s 窗回归：
  Δψ_meas(窗) = -s · ∫ δb_z dt(窗) + c，s 即泄漏系数（开环 s=1）。
python3 scripts/ie_v3/a3b_leak.py （依赖 a3_bgz.bias_truth）"""
import sys
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
from common import *  # noqa
from a3_bgz import bias_truth, win_mean

yaw = lambda R: np.arctan2(R[:, 1, 0], R[:, 0, 0])
res = {}
allx = {}; ally = {}
for sid in ["CountryRoad1", "ForestRoad1", "Highway1", "InnerCity1"]:
    gt, tb, b, dts, wEb = bias_truth(sid)
    t0 = gt["lidar_t0"]
    wm = win_mean(tb, b, dts, 30.0)
    for mode in ["IEV2", "IEV2_cold", "IEV2_noTheta", "C0"]:
        rd = run_dir(sid, mode, 1)
        if not rd.exists():
            continue
        if mode.startswith("IEV2"):
            D = load_diag(rd); te = D["t_end"]; bz = D["b_gz"]; ref_off = 0.0
        else:
            S = J.load_states_csv_safe(rd / "states.csv"); te = S[:, 1]; bz = S[:, 47]; ref_off = wEb[:, 2].mean()
        E, Gm, ta = J.load_eg_generic(gt, rd / "trajectory.tum", dR_cal=gt["dR_cal"])
        dy = np.unwrap(yaw(E[:, :3, :3]) - yaw(Gm[:, :3, :3]))
        tt = ta - t0
        bt = np.interp(te - t0, wm[:, 0], wm[:, 3]) + ref_off
        err = bz - bt
        cum = np.cumsum(err * np.r_[0, np.diff(te)])
        X = []; Y = []
        for a in np.arange(10, tt[-1] - 30, 30.0):
            i0, i1 = np.searchsorted(tt, a), np.searchsorted(tt, a + 30)
            j0, j1 = np.searchsorted(te - t0, a), np.searchsorted(te - t0, a + 30)
            if i1 >= len(tt) or j1 >= len(te):
                break
            X.append(-(cum[j1] - cum[j0])); Y.append(dy[i1] - dy[i0])
        X = np.degrees(np.array(X)); Y = np.degrees(np.array(Y))
        s = float(np.dot(X, Y) / max(np.dot(X, X), 1e-12))
        r = float(np.corrcoef(X, Y)[0, 1]) if len(X) > 2 and X.std() > 1e-9 else float("nan")
        res[f"{sid}/{mode}"] = {"slope_leak": s, "corr": r, "n_win": len(X),
                                "openloop_yaw_end_deg": float(np.degrees(-cum[-1])), "meas_yaw_end_deg": float(np.degrees(dy[-1])),
                                "meas_yaw_absmax_deg": float(np.degrees(np.abs(dy).max())),
                                "bgz_err_mean_dph": float(err[(te - t0) > 5].mean() * DPH)}
        allx.setdefault(mode, []).extend(X.tolist()); ally.setdefault(mode, []).extend(Y.tolist())
        v = res[f"{sid}/{mode}"]
        print(f"{sid:13s} {mode:13s} δb_z mean {v['bgz_err_mean_dph']:+7.2f}°/h  open-loop ψ_end {v['openloop_yaw_end_deg']:+6.2f}°  meas ψ_end {v['meas_yaw_end_deg']:+6.2f}° (|max| {v['meas_yaw_absmax_deg']:.2f})  leak slope {s:+.3f} r={r:+.2f} n={len(X)}")
for mode in allx:
    X = np.array(allx[mode]); Y = np.array(ally[mode])
    s = float(np.dot(X, Y) / np.dot(X, X)); r = float(np.corrcoef(X, Y)[0, 1])
    res[f"pooled/{mode}"] = {"slope_leak": s, "corr": r, "n_win": len(X)}
    print(f"pooled {mode:13s} leak slope {s:+.3f} r={r:+.2f} n={len(X)}")
write_json("a3b_leak.json", res)
