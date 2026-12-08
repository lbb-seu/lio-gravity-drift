#!/usr/bin/env python3
"""IEV3-D3 offline counterfactual analysis on D2 traces (Host: 9950x, container: lio-lab).

Compares IE-v2 (none), C2, F2, and F1 (estimated residual without Theta-correlated map mismatch)
across all 5 InnerCity1 stationary segments + InnerCity1 driving control (40-49 s)
+ Highway1 startup static control (0.39-1.70 s).

Outputs: /project/outputs/ie_v3/d3/offline_cf.json
"""
import json
import math
import pathlib
import numpy as np

ROOT = pathlib.Path("/project")
D2 = ROOT / "outputs/ie_v3/d2"
D3 = ROOT / "outputs/ie_v3/d3"
R2D = 180.0 / math.pi

S2 = math.sqrt(0.5)
T_BD = np.array([
    [S2, 0.0, S2, 0.0],
    [0.0, S2, 0.0, S2],
    [S2, 0.0, -S2, 0.0],
    [0.0, S2, 0.0, -S2],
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


def solve_4x4_cf(P4, M4, HTr_D, mode):
    """Exact 4x4 tilt-subblock counterfactual in world (phi_xy, Theta) coordinates."""
    P_use = P4.copy()
    if mode == "C2":
        P_use[:2, :] = 0.0
        P_use[:, :2] = 0.0
    elif mode == "F2":
        Pbd = T_BD @ P4 @ T_BD.T
        Pbd[:2, :] = 0.0
        Pbd[:, :2] = 0.0
        P_use = T_BD.T @ Pbd @ T_BD
    HTr_bd = np.concatenate([np.zeros(2), HTr_D])
    HTr_4 = T_BD.T @ HTr_bd
    S4 = P_use @ np.linalg.solve(np.eye(4) + M4 @ P_use, np.eye(4))
    dx4 = S4 @ HTr_4
    dx_bd = T_BD @ dx4
    return dx4[:2], dx4[2:], dx_bd[:2], dx_bd[2:]


def analyze_segment(name, path, tmin, tmax):
    frames = load_frames(path, tmin, tmax)
    frs = sorted(frames)
    if not frs:
        return None

    acc = {
        k: np.zeros(2)
        for k in (
            "ie_dphi", "ie_dth", "ie_dB", "ie_dD",
            "ie_all_dphi", "ie_all_dth", "ie_all_dB", "ie_all_dD",
            "c2_dphi", "c2_dth", "c2_dB", "c2_dD",
            "c2_4x4_dphi", "c2_4x4_dth",
            "f2_dphi", "f2_dth", "f2_dB", "f2_dD",
            "f2_4x4_dphi", "f2_4x4_dth",
            "f1_est_dphi", "f1_est_dth", "f1_est_dB",
            "f1f2_est_dphi", "f1f2_est_dth", "f1f2_est_dB",
        )
    }

    w_ie_list, w_c2_list, w_f2_list = [], [], []
    step_dphi_ie, step_dphi_c2, step_dphi_f2, step_dphi_f1 = [], [], [], []
    step_dB_ie, step_dB_c2, step_dB_f2, step_dB_f1 = [], [], [], []
    reg_list, cos_list = [], []
    f2_err_4x4 = []
    c2_err_4x4 = []

    for fr in frs:
        F = frames[fr]
        it0 = F["iters"][0]
        df = F["df"]

        acc["ie_all_dphi"] += np.array(df["lidar_inc"]["dphi_W"][:2]) * R2D
        acc["ie_all_dth"] += np.array(df["lidar_inc"]["dth"]) * R2D
        acc["ie_all_dB"] += np.array(df["lidar_inc"]["dB"]) * R2D
        acc["ie_all_dD"] += np.array(df["lidar_inc"]["dD"]) * R2D

        ie_dphi = np.array(it0["dx"]["dphi_W"][:2]) * R2D
        ie_dth = np.array(it0["dx"]["dth"]) * R2D
        ie_dB = np.array(it0["dx"]["dB"]) * R2D
        ie_dD = np.array(it0["dx"]["dD"]) * R2D

        acc["ie_dphi"] += ie_dphi
        acc["ie_dth"] += ie_dth
        acc["ie_dB"] += ie_dB
        acc["ie_dD"] += ie_dD

        c2_dphi = np.array(it0["cf_C2"]["dphi_W"][:2]) * R2D
        c2_dth = np.array(it0["cf_C2"]["dth"]) * R2D
        c2_dB = np.array(it0["cf_C2"]["dB"]) * R2D
        c2_dD = np.array(it0["cf_C2"]["dD"]) * R2D
        acc["c2_dphi"] += c2_dphi
        acc["c2_dth"] += c2_dth
        acc["c2_dB"] += c2_dB
        acc["c2_dD"] += c2_dD

        # Exact full-20D F2 counterfactual at it=-1:
        # Putting U_B in Pi_0 leaves (K_D, K_nav) IDENTICAL to unconstrained IE-v2 and sets K_B = 0.
        f2_dB = np.zeros(2)
        f2_dD = ie_dD.copy()
        f2_dphi = S2 * f2_dD
        f2_dth = -S2 * f2_dD
        acc["f2_dphi"] += f2_dphi
        acc["f2_dth"] += f2_dth
        acc["f2_dB"] += f2_dB
        acc["f2_dD"] += f2_dD

        P4 = np.array(it0["P_tilde_bd"]["P4"]).reshape(4, 4)
        M4 = np.array(it0["M_bd"]["P4"]).reshape(4, 4)
        HTr_D = np.array(it0["HTr_D"])
        c2_4_p, c2_4_t, _, _ = solve_4x4_cf(P4, M4, HTr_D, "C2")
        f2_4_p, f2_4_t, f2_4_B, f2_4_D = solve_4x4_cf(P4, M4, HTr_D, "F2")
        acc["c2_4x4_dphi"] += c2_4_p * R2D
        acc["c2_4x4_dth"] += c2_4_t * R2D
        acc["f2_4x4_dphi"] += f2_4_p * R2D
        acc["f2_4x4_dth"] += f2_4_t * R2D
        f2_err_4x4.append(float(np.linalg.norm(f2_4_B) * R2D))
        c2_err_4x4.append(float(np.linalg.norm(c2_4_p) * R2D))

        dxi_ie = ie_dphi - ie_dth
        if np.linalg.norm(dxi_ie) > 1e-5:
            w_ie_list.append(float(np.dot(ie_dphi, dxi_ie) / np.dot(dxi_ie, dxi_ie)))
        dxi_c2 = c2_dphi - c2_dth
        if np.linalg.norm(dxi_c2) > 1e-5:
            w_c2_list.append(float(np.dot(c2_dphi, dxi_c2) / np.dot(dxi_c2, dxi_c2)))
        dxi_f2 = f2_dphi - f2_dth
        if np.linalg.norm(dxi_f2) > 1e-5:
            w_f2_list.append(float(np.dot(f2_dphi, dxi_f2) / np.dot(dxi_f2, dxi_f2)))

        reg = np.array(it0["P_tilde_bd"]["reg"]).reshape(2, 2)
        reg_list.append(0.5 * float(np.trace(reg)))
        th_cur = np.array(it0["th_cur"]) * R2D
        d_lid = np.array(it0["d_lidar_rad"]) * R2D
        if np.linalg.norm(th_cur) > 0.02:
            u_th = th_cur / np.linalg.norm(th_cur)
            proj_th = max(0.0, float(np.dot(ie_dD, u_th)))
            dD_f1 = ie_dD - proj_th * u_th
            if np.linalg.norm(d_lid) > 1e-6:
                cos_list.append(float(np.dot(d_lid, u_th) / np.linalg.norm(d_lid)))
        else:
            dD_f1 = ie_dD.copy()
        dB_f1 = reg @ dD_f1
        dphi_f1 = S2 * (dB_f1 + dD_f1)
        dth_f1 = S2 * (dB_f1 - dD_f1)
        acc["f1_est_dphi"] += dphi_f1
        acc["f1_est_dth"] += dth_f1
        acc["f1_est_dB"] += dB_f1

        dphi_f1f2 = S2 * dD_f1
        dth_f1f2 = -S2 * dD_f1
        acc["f1f2_est_dphi"] += dphi_f1f2
        acc["f1f2_est_dth"] += dth_f1f2
        acc["f1f2_est_dB"] += np.zeros(2)

        step_dphi_ie.append(float(np.linalg.norm(ie_dphi)))
        step_dphi_c2.append(float(np.linalg.norm(c2_dphi)))
        step_dphi_f2.append(float(np.linalg.norm(f2_dphi)))
        step_dphi_f1.append(float(np.linalg.norm(dphi_f1)))
        step_dB_ie.append(float(np.linalg.norm(ie_dB)))
        step_dB_c2.append(float(np.linalg.norm(c2_dB)))
        step_dB_f2.append(float(np.linalg.norm(f2_dB)))
        step_dB_f1.append(float(np.linalg.norm(dB_f1)))

    uB = acc["ie_dB"] / (np.linalg.norm(acc["ie_dB"]) + 1e-12)
    uphi = acc["ie_dphi"] / (np.linalg.norm(acc["ie_dphi"]) + 1e-12)

    return {
        "name": name,
        "n_frames": len(frs),
        "reg_tr2_med": float(np.median(reg_list)),
        "reg_tr2_max": float(np.max(reg_list)),
        "cos_dlid_th_med": float(np.median(cos_list)) if cos_list else None,
        "split_w_med": {
            "IEv2": float(np.median(w_ie_list)) if w_ie_list else None,
            "C2": float(np.median(w_c2_list)) if w_c2_list else None,
            "F2": float(np.median(w_f2_list)) if w_f2_list else None,
        },
        "cum_norm_deg": {k: float(np.linalg.norm(v)) for k, v in acc.items()},
        "cum_vec_deg": {k: [float(x) for x in v] for k, v in acc.items()},
        "proj_along_ie_dB_deg": {
            "IEv2_dB": float(np.dot(acc["ie_dB"], uB)),
            "C2_dB": float(np.dot(acc["c2_dB"], uB)),
            "F2_dB": float(np.dot(acc["f2_dB"], uB)),
            "F1_est_dB": float(np.dot(acc["f1_est_dB"], uB)),
        },
        "proj_along_ie_dphi_deg": {
            "IEv2_dphi": float(np.dot(acc["ie_dphi"], uphi)),
            "C2_dphi": float(np.dot(acc["c2_dphi"], uphi)),
            "F2_dphi": float(np.dot(acc["f2_dphi"], uphi)),
            "F1_est_dphi": float(np.dot(acc["f1_est_dphi"], uphi)),
            "F1F2_est_dphi": float(np.dot(acc["f1f2_est_dphi"], uphi)),
        },
        "per_step_rms_dphi_deg": {
            "IEv2": float(np.sqrt(np.mean(np.square(step_dphi_ie)))),
            "C2": float(np.sqrt(np.mean(np.square(step_dphi_c2)))),
            "F2": float(np.sqrt(np.mean(np.square(step_dphi_f2)))),
            "F1_est": float(np.sqrt(np.mean(np.square(step_dphi_f1)))),
        },
        "per_step_max_dphi_deg": {
            "IEv2": float(np.max(step_dphi_ie)),
            "C2": float(np.max(step_dphi_c2)),
            "F2": float(np.max(step_dphi_f2)),
            "F1_est": float(np.max(step_dphi_f1)),
        },
        "constraint_check_max_deg": {
            "F2_4x4_dB_max": float(np.max(f2_err_4x4)),
            "C2_4x4_dphi_max": float(np.max(c2_err_4x4)),
        },
    }


def main():
    rep1 = D2 / "InnerCity1_trace_rep1/iev3_trace.jsonl"
    full = D2 / "InnerCity1_trace_full/iev3_trace.jsonl"
    hw1 = D2 / "Highway1_trace_startup/iev3_trace.jsonl"

    segs = [
        ("IC1 Static #1 (51.0-54.0s)", rep1, 51.0, 54.0),
        ("IC1 Static #1 full (50.39-56.49s)", rep1, 50.39, 56.49),
        ("IC1 Static #2 (137.4-142.8s)", full, 137.4, 142.8),
        ("IC1 Static #3 (195.1-213.2s)", full, 195.1, 213.2),
        ("IC1 Static #4 (242.2-256.3s)", full, 242.2, 256.3),
        ("IC1 Static #5 (291.0-294.7s)", full, 291.0, 294.7),
        ("IC1 Driving ctrl (40.0-49.0s)", rep1, 40.0, 49.0),
        ("HW1 Startup ctrl (0.39-1.70s)", hw1, 0.39, 1.70),
    ]

    results = {}
    print(f"{'Segment':34s} | {'N':>3s} | {'reg_med':>7s} | {'w_IE':>6s} {'w_C2':>5s} {'w_F2':>5s} | {'IE dphi':>7s} {'C2 dphi':>7s} {'F2 dphi':>7s} {'F1* dphi':>8s} | {'IE dth':>7s} {'C2 dth':>7s} {'F2 dth':>7s} | {'rms_dphi IE/F2':>14s}")
    for name, path, t0, t1 in segs:
        r = analyze_segment(name, path, t0, t1)
        results[name] = r
        c = r["cum_norm_deg"]
        w = r["split_w_med"]
        rms = r["per_step_rms_dphi_deg"]
        pphi = r["proj_along_ie_dphi_deg"]
        print(
            f"{name:34s} | {r['n_frames']:3d} | {r['reg_tr2_med']:+7.2f} | "
            f"{w['IEv2']:+6.2f} {w['C2']:+5.2f} {w['F2']:+5.2f} | "
            f"{pphi['IEv2_dphi']:+7.4f} {pphi['C2_dphi']:+7.4f} {pphi['F2_dphi']:+7.4f} {pphi['F1_est_dphi']:+8.4f} | "
            f"{c['ie_dth']:7.4f} {c['c2_dth']:7.4f} {c['f2_dth']:7.4f} | "
            f"{rms['IEv2']:6.4f}/{rms['F2']:6.4f}"
        )

    D3.mkdir(parents=True, exist_ok=True)
    out_path = D3 / "offline_cf.json"
    out_path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
