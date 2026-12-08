#!/usr/bin/env python3
"""IEV3-D1 A4e：InnerCity1 t≥5 s 逐段 100 m RPE（IEV2 / noTheta / C0），并计算去掉与 41–71 s 重叠段后的 RMS，
用于估计"消除 51–57 s 共模偏移"后的上限效果（仅为估计，非验证）。"""
import sys
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
sys.path.insert(0, "/project/scripts/step1")
from common import *  # noqa
from metrics_step1 import rpe_100m

sid = "InnerCity1"; gt = gt_of(sid); t0 = gt["lidar_t0"]
out = {}
for mode in ["C0", "IEV2", "IEV2_noTheta"]:
    vals = []; vals_ex = []
    for rep in [1, 2, 3]:
        rd = run_dir(sid, mode, rep)
        E, Gm, ta = J.load_eg_generic(gt, rd / "trajectory.tum", dR_cal=gt["dR_cal"])
        m = (ta - t0) >= 5.0
        E = E[m]; Gm = Gm[m]; tt = ta[m] - t0
        E = np.linalg.inv(E[0]) @ E; Gm = np.linalg.inv(Gm[0]) @ Gm
        v, segs = rpe_100m(E, Gm, 100.0)
        keep = [s[4] for s in segs if not (tt[int(s[0])] < 71 and tt[int(s[1])] > 41)]
        vals.append(v); vals_ex.append(float(np.sqrt(np.mean(np.square(keep)))))
        if rep == 1:
            out[f"{mode}_segs"] = [(round(float(tt[int(s[0])]), 0), round(float(tt[int(s[1])]), 0), round(s[4], 3)) for s in segs]
    out[mode] = {"rpe_t5_mean": float(np.mean(vals)), "rpe_t5_excl_41_71_mean": float(np.mean(vals_ex))}
    print(mode, out[mode]); print("  segs r1:", out[f"{mode}_segs"])
for k in ["IEV2", "IEV2_noTheta"]:
    print(k, "ratio vs C0: all", round(out[k]["rpe_t5_mean"] / out["C0"]["rpe_t5_mean"], 3),
          " excl41-71", round(out[k]["rpe_t5_excl_41_71_mean"] / out["C0"]["rpe_t5_excl_41_71_mean"], 3))
write_json("a4e_innercity_rpe.json", out)
