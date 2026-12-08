#!/usr/bin/env python3
"""IEV3-D4 offline counterfactual analysis on D2 traces (Host: 9950x, container: lio-lab).

Replays the 10x10 tilt-bias covariance dynamics {rot_W(3), theta(2), bg(3), wE(2)}
using the exact trace M_L, B2 R_g, dt, vel, R_W from D2 traces across:
  - InnerCity1 driving control (40.5-49.0 s, trace_rep1)
  - InnerCity1 static S1 (51.0-54.0 s, trace_rep1)
  - InnerCity1 static S2-S5 (trace_full)
  - Highway1 startup static (0.39-1.70 s, Highway1_trace_startup)

Compares IEv2 (none), C2, F4a (F_w + Q_theta), F4b (F_w, no Q_theta) on:
  - reg = tr(P_BD P_DD^{-1})/2 (median / max)
  - W = (1 + reg)/2 (LiDAR->R_W tilt utilization fraction, median / max)
  - P_DD median, C_{phi,omega} median
  - Noise amplification of orthogonal (non-Theta-correlated) registration residuals
  - Eigenvalue stability margin for alpha estimation error Delta_alpha

Outputs: /project/outputs/ie_v3/d4/offline_cf.json
"""
import json
import math
import pathlib
import numpy as np

ROOT = pathlib.Path("/project")
D2 = ROOT / "outputs/ie_v3/d2"
D4 = ROOT / "outputs/ie_v3/d4"
R2D = 180.0 / math.pi

S2 = math.sqrt(0.5)
T_BD = np.array([
    [S2, 0.0, S2, 0.0],
    [0.0, S2, 0.0, S2],
    [S2, 0.0, -S2, 0.0],
    [0.0, S2, 0.0, -S2],
])

GYR_COV = 1.9039e-9
B_GYR_XY = 1.4e-12
B_GYR_Z = 3.92e-14
Q_TH_PER_M = 0.0025 * (math.pi / 180.0) ** 2
V_STAT = 0.05
G_MAG = 9.81


def q_to_R(q):
    x, y, z, w = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])


def load_frames(path, tmin, tmax):
    frames = {}
    with open(path) as f:
        for line in f:
            rec = json.loads(line)
            t = rec["t_rel"]
            if t < tmin or t > tmax:
                continue
            fr = rec["frame"]
            frames.setdefault(fr, {"t": t, "iters": []})
            if rec["ev"] == "iter":
                frames[fr]["iters"].append(rec)
            else:
                frames[fr][rec["ev"]] = rec
    return {
        fr: F
        for fr, F in frames.items()
        if all(k in F for k in ("prop", "df", "b2", "post_map")) and F["iters"]
    }


def replay_segment(frames, eval_tmin, eval_tmax, variant, alpha_mode):
    frs = sorted(frames)
    if len(frs) < 2:
        return None
    P = np.array(frames[frs[0]]["prop"]["P_post_sub10"]).reshape(10, 10)
    P = 0.5 * (P + P.T)

    regs, Ws, pdds, cpos, alphas = [], [], [], [], []
    dphi_orth_list, dphi_raw_list = [], []
    actual_regs = []

    for idx in range(1, len(frs)):
        F = frames[frs[idx]]
        t = F["t"]
        dt = max(1e-3, F["prop"]["dt"])
        vel = np.array(F["prop"]["vel"])
        v_norm = float(np.linalg.norm(vel))
        R_W = q_to_R(F["prop"]["q_post"])

        # 1. IMU Predict on 10x10
        Fp = np.eye(10)
        Fp[0:3, 5:8] = -dt * R_W
        Fp[0:2, 8:10] = -dt * np.eye(2)
        Q = np.zeros((10, 10))
        Q[0:3, 0:3] = GYR_COV * dt * np.eye(3)
        Q[5:7, 5:7] = B_GYR_XY * dt * np.eye(2)
        Q[7, 7] = B_GYR_Z * dt
        use_qth = (variant in ("IEv2", "C2", "F4a")) and (v_norm >= V_STAT)
        if use_qth:
            Q[3:5, 3:5] = Q_TH_PER_M * v_norm * dt * np.eye(2)
        P = Fp @ P @ Fp.T + Q
        P = 0.5 * (P + P.T)

        id4 = [0, 1, 3, 4]
        P4 = P[np.ix_(id4, id4)]
        Pbd = T_BD @ P4 @ T_BD.T
        PDD, PBD = Pbd[2:, 2:], Pbd[:2, 2:]
        reg_mat = PBD @ np.linalg.inv(PDD + 1e-30 * np.eye(2))
        reg_tr = float(0.5 * np.trace(reg_mat))
        if variant == "C2":
            W_tr = 0.0
        else:
            W_tr = float(0.5 * (1.0 + reg_tr))

        J_om = np.zeros((2, 10))
        J_om[:, 5:8] = R_W[:2, :]
        J_om[:, 8:10] = np.eye(2)
        C_po = float(-0.5 * np.trace(P[0:2, :] @ J_om.T))

        # 2. Subspace-decoupled LiDAR update
        M4 = np.array(F["iters"][0]["M_bd"]["P4"]).reshape(4, 4)
        M4 = 0.5 * (M4 + M4.T)
        P4_use = P4.copy()
        if variant == "C2":
            P4_use[:2, :] = 0.0
            P4_use[:, :2] = 0.0
        M10 = np.zeros((10, 10))
        M10[np.ix_(id4, id4)] = M4
        P_tilde = np.zeros((10, 10))
        P_tilde[np.ix_(id4, id4)] = P4_use
        S_tilde = P_tilde @ np.linalg.solve(np.eye(10) + M10 @ P_tilde, np.eye(10))

        # Estimate 1-step dphi_W from real trace residual (raw and Theta-orthogonal component)
        it0 = F["iters"][0]
        HTr_D = np.array(it0["HTr_D"])
        th_cur = np.array(it0["th_cur"])
        d_lid = np.array(it0["d_lidar_rad"])
        # Project out component parallel to th_cur (removes Ring 2 mean mismatch, leaving real registration noise)
        th_n = float(np.linalg.norm(th_cur))
        if th_n > 1e-7:
            u_th = th_cur / th_n
            HTr_D_orth = HTr_D - float(HTr_D @ u_th) * u_th
        else:
            HTr_D_orth = HTr_D.copy()

        S4 = S_tilde[np.ix_(id4, id4)]
        HTr_4_raw = T_BD.T @ np.concatenate([np.zeros(2), HTr_D])
        HTr_4_orth = T_BD.T @ np.concatenate([np.zeros(2), HTr_D_orth])
        dphi_raw = (S4 @ HTr_4_raw)[:2]
        dphi_orth = (S4 @ HTr_4_orth)[:2]

        I_SM = np.eye(10) - S_tilde @ M10
        P = I_SM @ P @ I_SM.T + S_tilde @ M10 @ S_tilde.T
        P = 0.5 * (P + P.T)

        # 3. B2 Gravity update
        b2 = F["b2"]
        if b2["ready"]:
            R_g_xy = b2["R_g_xy"]
            H_g = np.zeros((2, 10))
            H_g[0, 0] = 1.0
            H_g[1, 1] = 1.0
            Rg = (R_g_xy / (G_MAG * G_MAG)) * np.eye(2)
            Sg = H_g @ P @ H_g.T + Rg
            Kg = P @ H_g.T @ np.linalg.inv(Sg)
            I_KH = np.eye(10) - Kg @ H_g
            P = I_KH @ P @ I_KH.T + Kg @ Rg @ Kg.T
            P = 0.5 * (P + P.T)

        # 4. Write transition F_w
        pm = F["post_map"]
        alpha = 0.0
        if variant in ("F4a", "F4b"):
            if isinstance(alpha_mode, float):
                alpha = alpha_mode
            elif alpha_mode == "ds_ratio":
                alpha = min(1.0, pm["add_ds"] / max(1.0, 5.0 * pm["effct_feat"]))
            Fw = np.eye(10)
            Fw[3:5, 3:5] = (1.0 - alpha) * np.eye(2)
            Fw[3:5, 0:2] = alpha * np.eye(2)
            P = Fw @ P @ Fw.T
            P = 0.5 * (P + P.T)

        if eval_tmin <= t <= eval_tmax:
            regs.append(reg_tr)
            Ws.append(W_tr)
            pdds.append(float(0.5 * np.trace(PDD)))
            cpos.append(C_po)
            alphas.append(alpha)
            dphi_orth_list.append(float(np.linalg.norm(dphi_orth)) * R2D)
            dphi_raw_list.append(float(np.linalg.norm(dphi_raw)) * R2D)
            actual_regs.append(float(0.5 * np.trace(np.array(F["prop"]["P_post_bd"]["reg"]).reshape(2, 2))))

    return {
        "n": len(regs),
        "actual_reg_med": float(np.median(actual_regs)),
        "actual_reg_max": float(np.max(actual_regs)),
        "reg_med": float(np.median(regs)),
        "reg_max": float(np.max(regs)),
        "W_med": float(np.median(Ws)),
        "W_max": float(np.max(Ws)),
        "PDD_med": float(np.median(pdds)),
        "Cpo_med": float(np.median(cpos)),
        "alpha_med": float(np.median(alphas)),
        "step_dphi_orth_rms_deg": float(np.sqrt(np.mean(np.square(dphi_orth_list)))),
        "step_dphi_raw_rms_deg": float(np.sqrt(np.mean(np.square(dphi_raw_list)))),
    }


segments = [
    ("IC1_drive_40_49", D2 / "InnerCity1_trace_rep1/iev3_trace.jsonl", 38.0, 49.5, 40.5, 49.0),
    ("IC1_S1_51_54", D2 / "InnerCity1_trace_rep1/iev3_trace.jsonl", 40.0, 54.5, 51.0, 54.0),
    ("IC1_S2_137_143", D2 / "InnerCity1_trace_full/iev3_trace.jsonl", 130.0, 143.0, 137.4, 142.8),
    ("IC1_S3_195_213", D2 / "InnerCity1_trace_full/iev3_trace.jsonl", 188.0, 213.5, 195.1, 213.2),
    ("IC1_S4_242_256", D2 / "InnerCity1_trace_full/iev3_trace.jsonl", 235.0, 256.5, 242.2, 256.3),
    ("IC1_S5_291_295", D2 / "InnerCity1_trace_full/iev3_trace.jsonl", 284.0, 295.0, 291.0, 294.7),
    ("HW1_startup_04_17", D2 / "Highway1_trace_startup/iev3_trace.jsonl", 0.3, 1.8, 0.39, 1.70),
]

configs = [
    ("IEv2", 0.0),
    ("C2", 0.0),
    ("F4a_ds", "ds_ratio"),
    ("F4a_0.15", 0.15),
    ("F4b_ds", "ds_ratio"),
    ("F4b_0.15", 0.15),
]

out = {}
for name, path, load_t0, load_t1, ev_t0, ev_t1 in segments:
    if not path.exists():
        print(f"SKIP missing {path}")
        continue
    frames = load_frames(path, load_t0, load_t1)
    out[name] = {}
    print(f"\n=== {name} (loaded {len(frames)} frames) ===")
    for cname, am in configs:
        var = cname.split("_")[0]
        r = replay_segment(frames, ev_t0, ev_t1, var, am)
        out[name][cname] = r
        print(
            f"  {cname:9s}: reg={r['reg_med']:+6.2f}/{r['reg_max']:+6.2f} "
            f"| W={r['W_med']:+6.3f}/{r['W_max']:+6.2f} "
            f"| dphi_orth_rms={r['step_dphi_orth_rms_deg']:.4f} deg "
            f"| Cpo={r['Cpo_med']:.2e}"
        )

(D4 / "offline_cf.json").write_text(json.dumps(out, indent=2) + "\n")
print("\nSaved /project/outputs/ie_v3/d4/offline_cf.json")
