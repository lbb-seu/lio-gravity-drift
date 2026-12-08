#!/usr/bin/env python3
"""IEV3-D1 任务 A3：用 GT 反推真实陀螺零偏（特别是 b_gz），与 IE-v2 / C0 估计对比，
并估算 b_gz 误差对航向漂移与 XY 的贡献（离线航向修正后重算 4DoF XY）。
python3 scripts/ie_v3/a3_bgz.py [seq ...]（容器内 /project）

真值：r_k = Log(ΔR_gt,k^T · ΔR_imu,k) / dt_k，其中 ΔR_imu 为原始陀螺在 GT 相邻两帧之间的积分，
ΔR_gt 为 GT 体系（估计体系 = R_gt·dR_cal^T）相对旋转；再扣除地球自转在体系的投影
R_b^T ω_E（ω_E 用 judge_blind.compute_earth_rot_gtW 的 GT 水平系值，需 navsatfix）。
窗口均值 b = Σ r_k dt_k / Σ dt_k。"""
import sys, math
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
from common import *  # noqa


def expm(w):
    th = np.linalg.norm(w)
    K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    if th < 1e-12:
        return np.eye(3) + K
    return np.eye(3) + math.sin(th) / th * K + (1 - math.cos(th)) / th ** 2 * K @ K


def logm(R):
    c = np.clip((np.trace(R) - 1) / 2, -1, 1)
    th = math.acos(c)
    v = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]) / 2
    if th < 1e-9:
        return v
    return v * th / math.sin(th)


def bias_truth(sid):
    gt = gt_of(sid)
    sd = gt["seq_dir"]
    imu = np.loadtxt(sd / "m300/imu.txt", usecols=(0, 8, 9, 10))
    ti = imu[:, 0] * 1e-9; w = imu[:, 1:4]
    tg = gt["gt_t"]
    R_gt = gt["R_gt"]
    dR = gt["dR_cal"]
    R_b = np.einsum("nij,kj->nik", R_gt, dR) if dR is not None else R_gt  # R_gt·dR^T
    wE_lvl = gt["w_E_gtW"]
    if wE_lvl is None:
        lat = gt["lat0_deg"] * D2R
        wE_lvl = None
    wE_gt = gt["R_level"].T @ wE_lvl if wE_lvl is not None else None
    n = len(tg)
    r = np.full((n - 1, 3), np.nan); dts = np.zeros(n - 1); wEb = np.zeros((n - 1, 3))
    j = np.searchsorted(ti, tg[0])
    for k in range(n - 1):
        a, b = tg[k], tg[k + 1]
        if b - a <= 1e-4 or b - a > 0.3:
            continue
        # 积分 [a,b] 内陀螺（线性插值端点）
        i0 = np.searchsorted(ti, a); i1 = np.searchsorted(ti, b)
        if i0 < 1 or i1 >= len(ti):
            continue
        ts = np.r_[a, ti[i0:i1], b]
        ws = np.vstack([w[i0 - 1] + (w[i0] - w[i0 - 1]) * (a - ti[i0 - 1]) / (ti[i0] - ti[i0 - 1]), w[i0:i1],
                        w[i1 - 1] + (w[i1] - w[i1 - 1]) * (b - ti[i1 - 1]) / (ti[i1] - ti[i1 - 1])])
        R = np.eye(3)
        for q in range(len(ts) - 1):
            R = R @ expm(0.5 * (ws[q] + ws[q + 1]) * (ts[q + 1] - ts[q]))
        dRg = R_b[k].T @ R_b[k + 1]
        dt = b - a
        r[k] = logm(dRg.T @ R) / dt
        if wE_gt is not None:
            wEb[k] = R_b[k].T @ wE_gt
        dts[k] = dt
    ok = np.isfinite(r[:, 0]) & (dts > 0)
    bias = r - wEb  # 传感器零偏（体系）
    return gt, tg[:-1][ok], bias[ok], dts[ok], wEb[ok]


def win_mean(t, x, dt, T):
    t0 = t[0]; res = []
    for a in np.arange(t0, t[-1], T):
        m = (t >= a) & (t < a + T)
        if dt[m].sum() > 0.5 * T:
            res.append([a - t0 + T / 2] + list((x[m] * dt[m, None]).sum(0) / dt[m].sum()))
    return np.array(res)


def yaw4dof_xy(p_e, p_g):
    R_yaw, t_yaw, _ = J.align_yaw_xyz(p_e, p_g)
    e = (R_yaw @ p_e.T).T + t_yaw - p_g
    return float(np.sqrt(np.mean(e[:, 0] ** 2 + e[:, 1] ** 2)))


def main(seqs):
    out = {}
    for sid in seqs:
        gt, tb, b, dts, wEb = bias_truth(sid)
        t0 = gt["lidar_t0"]
        wm = win_mean(tb, b, dts, 60.0)
        tot = (b * dts[:, None]).sum(0) / dts.sum()
        rec = {"bias_true_mean_dph": (tot * DPH).tolist(), "bias_true_60s_dph": (wm[:, 1:] * DPH).round(2).tolist(),
               "bias_true_60s_tmid": wm[:, 0].round(0).tolist(), "wE_body_mean_dph": (wEb.mean(0) * DPH).tolist(),
               "bias_true_std60_dph": (wm[:, 1:].std(0) * DPH).tolist()}
        # 估计值
        est = {}
        for mode in ["IEV2", "IEV2_cold", "IEV2_noTheta", "C0"]:
            for rep in [1, 2, 3]:
                rd = run_dir(sid, mode, rep)
                if not rd.exists():
                    continue
                if mode.startswith("IEV2"):
                    D = load_diag(rd)
                    te = D["t_end"]; bz = np.c_[D["b_gx"], D["b_gy"], D["b_gz"]]
                    sz = np.sqrt(np.maximum(D["P_17"], 0))
                    ref = np.interp(te, tb, b[:, 2])
                else:
                    S = J.load_states_csv_safe(rd / "states.csv")
                    te = S[:, 1]; bz = S[:, 45:48]; sz = np.sqrt(np.maximum(S[:, 84 + 17], 0))
                    # C0 不建模地球自转：其 b_g 吸收 b + R^T ω_E
                    ref = np.interp(te, tb, b[:, 2] + wEb[:, 2])
                trel = te - t0
                # 60 s 窗真值与估计 z 分量
                tb_rel = tb - t0
                bt60 = np.interp(trel, wm[:, 0], wm[:, 3] + (0 if mode.startswith("IEV2") else wEb[:, 2].mean()))
                err = bz[:, 2] - bt60
                # 预测航向漂移（零偏误差积分；车体近水平时 δψ̇ ≈ -δb_z）
                dte = np.r_[0, np.diff(te)]
                dpsi = -np.cumsum(err * dte)
                pts = [5, 30, 60, 120, 300, trel[-1] * 0.5, trel[-1]]
                key = f"{mode}_r{rep}"
                est[key] = {
                    "bgz_est_dph@t": {f"{x:.0f}": round(float(np.interp(x, trel, bz[:, 2]) * DPH), 2) for x in pts},
                    "sig_bgz_dph@t": {f"{x:.0f}": round(float(np.interp(x, trel, sz) * DPH), 2) for x in pts},
                    "bgz_ref60_dph@t": {f"{x:.0f}": round(float(np.interp(x, trel, bt60) * DPH), 2) for x in pts},
                    "bgz_err_mean_dph(t>=5)": float(err[trel >= 5].mean() * DPH),
                    "bgz_err_rms_dph(t>=5)": float(np.sqrt(np.mean(err[trel >= 5] ** 2)) * DPH),
                    "pred_yaw_drift_end_deg": float(np.degrees(dpsi[-1])),
                    "bgxy_est_end_dph": (bz[-1, :2] * DPH).round(1).tolist(),
                }
                # 实测航向漂移（E 与 G 相对偏航）与离线修正后的 XY
                if rep == 1:
                    E, Gm, ta = J.load_eg_generic(gt, rd / "trajectory.tum", dR_cal=gt["dR_cal"])
                    yaw = lambda R: np.arctan2(R[:, 1, 0], R[:, 0, 0])
                    dy = np.degrees((yaw(E[:, :3, :3]) - yaw(Gm[:, :3, :3]) + np.pi) % (2 * np.pi) - np.pi)
                    tt = ta - t0
                    est[key]["meas_yaw_drift_deg@t"] = {f"{x:.0f}": round(float(np.interp(x, tt, dy)), 2) for x in pts}
                    # 用 eval 同口径（4DoF yaw 对齐 XY RMSE）比较修正前后
                    tum = np.loadtxt(rd / "trajectory.tum")
                    ie, ig = J.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
                    p_e = tum[ie, 1:4]; p_g = gt["p_lvl"][ig]
                    xy0 = yaw4dof_xy(p_e, p_g)
                    corr = np.interp(tum[ie, 0], te, dpsi)  # 需要减去的航向误差
                    dp = np.diff(p_e, axis=0)
                    c, s_ = np.cos(-corr[:-1]), np.sin(-corr[:-1])
                    dpc = np.c_[c * dp[:, 0] - s_ * dp[:, 1], s_ * dp[:, 0] + c * dp[:, 1], dp[:, 2]]
                    p_c = np.vstack([p_e[0], p_e[0] + np.cumsum(dpc, axis=0)])
                    est[key]["xy_rmse_m"] = xy0
                    est[key]["xy_rmse_bgz_corrected_m"] = yaw4dof_xy(p_c, p_g)
        rec["est"] = est
        out[sid] = rec
        print(f"== {sid}: bias_true mean dph {np.round(rec['bias_true_mean_dph'], 2)}  wE_body {np.round(rec['wE_body_mean_dph'], 2)}  60s-std {np.round(rec['bias_true_std60_dph'], 2)}")
        print(f"   b_z true 60s: {np.round(wm[:, 3] * DPH, 1).tolist()[:14]}")
        for k, v in est.items():
            print(f"   {k:16s} bgz_est {v['bgz_est_dph@t']} σ {v['sig_bgz_dph@t']}")
            print(f"   {'':16s} ref {v['bgz_ref60_dph@t']} err mean {v['bgz_err_mean_dph(t>=5)']:+.2f} rms {v['bgz_err_rms_dph(t>=5)']:.2f} pred_yaw_end {v['pred_yaw_drift_end_deg']:+.2f}° bgxy_end {v['bgxy_est_end_dph']}")
            if "xy_rmse_m" in v:
                print(f"   {'':16s} meas yaw drift {v['meas_yaw_drift_deg@t']}  XY {v['xy_rmse_m']:.3f} -> corrected {v['xy_rmse_bgz_corrected_m']:.3f}")
    old = {}
    p = DIAG / "a3_bgz.json"
    if p.exists():
        old = json.loads(p.read_text())
    old.update(out)
    write_json("a3_bgz.json", old)


if __name__ == "__main__":
    main(sys.argv[1:] or ["CountryRoad1", "ForestRoad1", "Highway1", "InnerCity1"])
