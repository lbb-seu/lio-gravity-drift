#!/usr/bin/env python3
"""IEV3-D1 任务 A4：Θ 异常吸收。
 (a) InnerCity1 40–75 s 逐帧：特征数、Θ、B2 新息、P_Θ/P_rot、GT 倾角；
 (b) InnerCity1 静止段点云动态物体检测（自车静止时逐帧体素占据差分）；
 (c) ForestRoad1：逐段 RPE 与段内 Σ|ΔΘ| 相关、与 noTheta 比；地图系位姿重算 RPE；
     用（未达资格的）dR_cal 估计重算 RPE（外参混淆检验）。
python3 scripts/ie_v3/a4_theta.py [a|b|c]"""
import sys, math
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
sys.path.insert(0, "/project/scripts/step1")
from common import *  # noqa
from metrics_step1 import rpe_100m

G = 9.81
parts = sys.argv[1:] or ["a", "b", "c"]
out = {}


def expso3(v):
    th = np.linalg.norm(v)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    if th < 1e-12:
        return np.eye(3) + K
    return np.eye(3) + math.sin(th) / th * K + (1 - math.cos(th)) / th ** 2 * K @ K


if "a" in parts:
    sid = "InnerCity1"; gt = gt_of(sid); rd = run_dir(sid, "IEV2")
    D = load_diag(rd)
    t = D["t_end"] - gt["lidar_t0"]
    spd = np.interp(t, gt["gt_t"] - gt["lidar_t0"], gt["speed_gt"])
    ta, tilt_abs, _, _, _ = abs_tilt(rd, gt); ta -= gt["lidar_t0"]
    rows = []
    th = np.degrees(np.c_[D["theta_x"], D["theta_y"]])
    dth = np.r_[0, np.hypot(*np.diff(th, axis=0).T)]
    path = np.r_[0, np.cumsum(D["ds"][1:])]
    for k in np.where((t >= 40) & (t <= 75))[0]:
        rows.append([round(float(t[k]), 2), round(float(spd[k]), 3), round(float(np.hypot(D["v_x"][k], D["v_y"][k])), 3), int(D["effct_feat_num"][k]),
                     round(float(th[k, 0]), 3), round(float(th[k, 1]), 3), round(float(dth[k]), 3),
                     round(float(np.degrees(np.hypot(D["innov_pre_x"][k], D["innov_pre_y"][k]) / G)), 3),
                     round(float(np.degrees(math.sqrt(D["P_21"][k]))), 3), round(float(np.degrees(math.sqrt(D["P_22"][k]))), 3),
                     round(float(np.degrees(math.sqrt(D["P_3"][k]))), 4), round(float(np.degrees(math.sqrt(D["P_4"][k]))), 4),
                     round(float(D["gate"][k]), 2), round(float(np.interp(t[k], ta, tilt_abs)), 3), round(float(path[k]), 1)])
    out["a_cols"] = "t,spd_gt,v_est,feat,Θx,Θy,|ΔΘ|,innov_pre_deg,σΘx,σΘy,σrot_x,σrot_y,gate,tilt_abs,path_m"
    out["a_rows"] = rows
    st = (spd < 0.05) & (t > 40) & (t < 75)
    out["a_static_interval"] = [float(t[st].min()), float(t[st].max())] if st.any() else None
    print(out["a_cols"])
    for r in rows[::3]:
        print(r)
    print("static interval (GT spd<0.05):", out["a_static_interval"])

if "b" in parts:
    sid = "InnerCity1"; gt = gt_of(sid); sd = gt["seq_dir"]
    lt_ns = np.loadtxt(sd / "metadata/lidar_timestamps.txt", dtype=np.int64)
    trel = lt_ns * 1e-9 - gt["lidar_t0"]
    spd = np.interp(trel, gt["gt_t"] - gt["lidar_t0"], gt["speed_gt"])
    sel = np.where((trel >= 44) & (trel <= 62))[0]
    VOX = 0.4

    def load(i):
        raw = np.fromfile(str(sd / "ouster" / f"{int(lt_ns[i])}.bin"), dtype=np.float32).reshape(-1, 6)
        xyz = raw[:, :3].astype(np.float64)
        ok = np.all(np.isfinite(xyz), 1)
        xyz = xyz[ok]
        r = np.linalg.norm(xyz, axis=1)
        return xyz[(r > 2.0) & (r < 60)]

    def vox(xyz):
        return set(map(tuple, np.floor(xyz / VOX).astype(np.int32)))

    # 参考：静止段最开始 5 帧的体素并集
    st_idx = [i for i in sel if spd[i] < 0.03]
    rows = []
    if st_idx:
        ref = set()
        for i in st_idx[:5]:
            ref |= vox(load(i))
        for i in sel:
            p = load(i)
            vs = np.floor(p / VOX).astype(np.int32)
            keys = list(map(tuple, vs))
            new = np.array([k not in ref for k in keys])
            newp = p[new]
            az = np.degrees(np.arctan2(newp[:, 1], newp[:, 0])) if len(newp) else np.array([])
            hist = np.histogram(az, bins=8, range=(-180, 180))[0] if len(newp) else np.zeros(8, int)
            # 近距离"新出现"点簇（<25 m，离地>0.3 m）——动态物体候选
            near = newp[(np.linalg.norm(newp[:, :2], axis=1) < 25) & (newp[:, 2] > -1.5)] if len(newp) else newp
            rows.append({"t": round(float(trel[i]), 2), "spd": round(float(spd[i]), 3), "n_pts": int(len(p)),
                         "frac_new_pts": round(float(new.mean()), 4), "n_new_near": int(len(near)),
                         "new_near_centroid": np.round(near.mean(0), 1).tolist() if len(near) > 20 else None,
                         "new_az_hist_45deg": hist.tolist()})
    out["b_rows"] = rows
    out["b_ref_frames_t"] = [round(float(trel[i]), 2) for i in st_idx[:5]]
    for r in rows[::2]:
        print(r)

if "c" in parts:
    sid = "ForestRoad1"; gt = gt_of(sid)
    t0 = gt["lidar_t0"]
    cal = json.loads((CALIB / "ForestRoad1_eval_cal.json").read_text())
    dR_est = np.array(cal["dR_cal"])
    # 只取 roll/pitch 部分（去掉偏航分量）
    rv = np.radians(np.array(cal["rotvec_deg"])); rv_rp = rv.copy(); rv_rp[2] = 0.0
    dR_rp = expso3(rv_rp)
    res = {}
    segsets = {}
    for mode in ["C0", "IEV2", "IEV2_noTheta", "IEV2_cold"]:
        for rep in [1, 2, 3]:
            rd = run_dir(sid, mode, rep)
            if not rd.exists():
                continue
            r = {}
            for tag, dR in [("none", None), ("dRcal_est", dR_est), ("dRcal_rp_only", dR_rp)]:
                E, Gm, ta = J.load_eg_generic(gt, rd / "trajectory.tum", dR_cal=dR)
                v, segs = rpe_100m(E, Gm, 100.0)
                r[tag] = v
                if rep == 1 and tag == "none":
                    segsets[mode] = (segs, ta)
            # 地图系位姿（R_M = R_θ^T R_W），仅 IE 模式
            if mode.startswith("IEV2"):
                D = load_diag(rd)
                tum = np.loadtxt(rd / "trajectory.tum")
                thx = np.interp(tum[:, 0], D["t_end"], D["theta_x"]); thy = np.interp(tum[:, 0], D["t_end"], D["theta_y"])
                Rw = J.quat_xyzw_to_R(tum[:, 4:8])
                Rm = np.array([expso3(np.array([a, b, 0.0])).T @ R for a, b, R in zip(thx, thy, Rw)])
                lt = gt["lt"]; n = min(len(lt), len(gt["p_gt"]))
                idx = np.clip(np.searchsorted(lt[:n], tum[:, 0]), 1, n - 1)
                idx = np.where(np.abs(lt[idx - 1] - tum[:, 0]) < np.abs(lt[idx] - tum[:, 0]), idx - 1, idx)
                ok = np.abs(lt[idx] - tum[:, 0]) < 0.02
                def H(R, p):
                    Mx = np.eye(4); Mx[:3, :3] = R; Mx[:3, 3] = p; return Mx
                for tag, RR in [("map_frame", Rm)]:
                    E = np.array([H(RR[k], tum[k, 1:4]) for k in np.where(ok)[0]])
                    Gm = np.array([H(gt["R_gt"][i], gt["p_gt"][i]) for i in idx[ok]])
                    E = np.linalg.inv(E[0]) @ E; Gm = np.linalg.inv(Gm[0]) @ Gm
                    r[tag] = rpe_100m(E, Gm, 100.0)[0]
            res[f"{mode}_r{rep}"] = r
            print(f"ForestRoad1 {mode:13s} r{rep} RPE", {k: round(v, 4) for k, v in r.items()})
    # 平均与比值
    summ = {}
    for mode in ["C0", "IEV2", "IEV2_noTheta", "IEV2_cold"]:
        ks = [k for k in res if k.startswith(mode + "_r")]
        if ks:
            summ[mode] = {tag: float(np.mean([res[k][tag] for k in ks if tag in res[k]])) for tag in res[ks[0]]}
    for mode in summ:
        print("mean", mode, {k: round(v, 4) for k, v in summ[mode].items()},
              "ratio vs C0:", {k: round(summ[mode][k] / summ["C0"][k], 3) for k in summ[mode] if k in summ["C0"]})
    out["c_rpe"] = res; out["c_rpe_mean"] = summ
    # 逐段：IEV2 - noTheta 与段内 Σ|ΔΘ| 的相关
    D = load_diag(run_dir(sid, "IEV2"))
    dth = np.r_[0, np.degrees(np.hypot(np.diff(D["theta_x"]), np.diff(D["theta_y"])))]
    sI, taI = segsets["IEV2"]; sN, taN = segsets["IEV2_noTheta"]; sC, taC = segsets["C0"]
    n = min(len(sI), len(sN), len(sC))
    X = []; Y = []; Yc = []
    for q in range(n):
        a, b = taI[int(sI[q][0])], taI[int(sI[q][1])]
        m = (D["t_end"] >= a) & (D["t_end"] <= b)
        X.append(dth[m].sum()); Y.append(sI[q][4] - sN[q][4]); Yc.append(sI[q][4] - sC[q][4])
    X, Y, Yc = map(np.array, (X, Y, Yc))
    out["c_seg"] = {"sum_dTheta_deg": X.round(2).tolist(), "rpe_IEV2_minus_noTheta": Y.round(3).tolist(),
                    "rpe_IEV2_minus_C0": Yc.round(3).tolist(),
                    "seg_rpe_IEV2": [round(s[4], 3) for s in sI[:n]], "seg_rpe_noTheta": [round(s[4], 3) for s in sN[:n]],
                    "seg_rpe_C0": [round(s[4], 3) for s in sC[:n]],
                    "corr_sumdTheta_vs_dRPE_noTheta": float(np.corrcoef(X, Y)[0, 1]),
                    "corr_sumdTheta_vs_dRPE_C0": float(np.corrcoef(X, Yc)[0, 1])}
    print(out["c_seg"])

write_json(f"a4_theta_{''.join(parts)}.json", out)
