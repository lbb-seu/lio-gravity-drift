#!/usr/bin/env python3
"""IEV3-D1 A5b：离线估计 B2 χ² 门（3σ 约定，2 自由度 χ²=11.83）在 7 条盲测序列上的拒绝率，
近似 S_xy ≈ σ_rot,xy² + σ_vsm²·W/gate（rad²），ν_xy = innov_pre_xy / g。只作为方案预测的依据（离线近似，非验证）。"""
import sys, math
import numpy as np
sys.path.insert(0, "/project/scripts/ie_v3")
from common import *  # noqa

G = 9.81; R0 = (0.3182 * D2R) ** 2 * 7; CHI2 = 11.83
out = {}
for sid in BLIND7:
    gt = gt_of(sid)
    for mode in [iev2_mode(sid)]:
        D = load_diag(run_dir(sid, mode))
        t = D["t_end"] - gt["lidar_t0"]
        ok = (D["ready"] > 0) & (D["gate"] > 1e-4)
        nx = D["innov_pre_x"] / G; ny = D["innov_pre_y"] / G
        Sx = D["P_3"] + R0 / np.maximum(D["gate"], 1e-4); Sy = D["P_4"] + R0 / np.maximum(D["gate"], 1e-4)
        c2 = nx ** 2 / Sx + ny ** 2 / Sy
        rej = ok & (c2 > CHI2)
        rec = {"n_b2": int(ok.sum()), "reject_frac": float(rej.sum() / max(ok.sum(), 1)),
               "reject_times_first20": [round(float(x), 1) for x in t[rej][:20]],
               "chi2_p99": float(np.percentile(c2[ok], 99))}
        if sid == "Boreas_skyway":
            w = (t > 395) & (t < 432)
            rec["skyway_395_432_reject"] = int((rej & w).sum()); rec["skyway_395_432_n"] = int((ok & w).sum())
            rec["skyway_395_432_chi2_max"] = float(c2[w & ok].max())
        if sid == "InnerCity1":
            w = (t > 50) & (t < 60)
            rec["ic_50_60_reject"] = int((rej & w).sum()); rec["ic_50_60_chi2_max"] = float(c2[w & ok].max())
        if sid == "Boreas_freeway":
            w = t < 15
            rec["fw_0_15_reject"] = int((rej & w).sum()); rec["fw_0_15_chi2_max"] = float(c2[w & ok].max())
        out[sid] = rec
        print(sid, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in rec.items()})
write_json("a5b_b2_chi2.json", out)
