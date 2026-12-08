#!/usr/bin/env python3
"""IEV3-D3 unified evaluator (Host: 9950x, container: lio-lab).

Reuses scripts/blind/judge_blind.py functions (exact same calibration/alignment/RPE/tilt
methodology as judge_blind.py and judge_ie_v2.py).

Evaluates:
  - Baselines (frozen, not re-run): C0 and IEV2 (plus IEV2_noTheta where available)
  - New D3 variants: C2, F1, F2, F1F2 on InnerCity1, Highway1, Beltway1, ParkingGarage1
  - For F1 / F1F2: ALSO computes exact post-integrated ie_p_W (+= R(Theta) * dp_M) metrics
    from ie_diag.csv without modifying any run directory.
  - InnerCity1: R_W relative tilt drift ||log(R_W(t) R_W(t0)^T)_xy|| and |Theta| across ALL 5 stops.

Outputs: /project/outputs/ie_v3/d3/d3_eval.json
"""
import json
import math
import pathlib
import sys
import tempfile
import numpy as np
import yaml

ROOT = pathlib.Path("/project")
D3 = ROOT / "outputs/ie_v3/d3"
sys.path.insert(0, str(ROOT / "scripts/blind"))
sys.path.insert(0, str(ROOT / "scripts/ie_v3"))

import judge_blind as JB  # noqa: E402
from common import load_diag, abs_tilt  # noqa: E402

IC1_STOPS = [
    ("S1 (50.4-56.5s)", 50.39, 56.49),
    ("S2 (137.4-142.8s)", 137.4, 142.8),
    ("S3 (195.1-213.2s)", 195.1, 213.2),
    ("S4 (242.2-256.3s)", 242.2, 256.3),
    ("S5 (291.0-294.7s)", 291.0, 294.7),
]


def load_gt_for_seq(seq_id: str) -> dict:
    M = yaml.safe_load((ROOT / "configs/blind/matrix.yaml").read_text())
    ds = M["datasets"]["odyssey"]
    if seq_id in ("InnerCity1", "Highway1"):
        seqs = {s["seq_id"]: s for s in M["sequences"]}
        s = seqs[seq_id]
        ext = JB.resolve_extrinsic_for_sequence(s, ds, ROOT / "outputs/blind/judge/calib")
        return JB.load_gt_cache_generic(s, ds, ext)
    else:
        s = {"seq_id": seq_id, "seq": seq_id, "dataset": "odyssey", "latitude_deg": 49.24}
        dR_cal, _ = JB.load_gt_cal("odyssey", seq=seq_id)
        ext = {"dR_cal": dR_cal, "qualified": True, "gt_cal": "dev_locked"}
        return JB.load_gt_cache_generic(s, ds, ext, with_rlg=True)


def exp_so3_th(tx: float, ty: float) -> np.ndarray:
    a2 = tx * tx + ty * ty
    K = np.array([[0.0, 0.0, ty], [0.0, 0.0, -tx], [-ty, tx, 0.0]])
    if a2 < 1e-12:
        return np.eye(3) + K + 0.5 * (K @ K)
    a = math.sqrt(a2)
    return np.eye(3) + (math.sin(a) / a) * K + ((1.0 - math.cos(a)) / a2) * (K @ K)


def so3_log(R: np.ndarray) -> np.ndarray:
    tr = max(-1.0, min(3.0, float(np.trace(R))))
    c = 0.5 * (tr - 1.0)
    w = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    wn = float(np.linalg.norm(w))
    if wn < 1e-12:
        return 0.5 * w
    return (math.atan2(0.5 * wn, c) / wn) * w


def compute_theta_stats(rd: pathlib.Path, gt: dict) -> dict:
    if not (rd / "ie_diag.csv").exists():
        return {"theta_max_deg": None, "theta_max_t5_deg": None, "theta_end_deg": None}
    D = load_diag(rd)
    td = D["t_end"] - gt["lidar_t0"]
    th = np.degrees(np.hypot(D["theta_x"], D["theta_y"]))
    m5 = td >= 5.0
    return {
        "theta_max_deg": round(float(np.max(th)), 4),
        "theta_max_t5_deg": round(float(np.max(th[m5])), 4) if np.any(m5) else None,
        "theta_end_deg": round(float(th[-1]), 4),
    }


def compute_ic1_stops(rd: pathlib.Path, gt: dict) -> dict:
    ta, tilt_abs, _, _, _ = abs_tilt(rd, gt)
    t_rel = ta - gt["lidar_t0"]
    tum = np.loadtxt(rd / "trajectory.tum")
    t_tum = tum[:, 0] - gt["lidar_t0"]
    R_tum = JB.quat_xyzw_to_R(tum[:, 4:8])
    ie_g, ig_g = JB.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
    R_e_g = np.einsum("nij,jk->nik", R_tum[ie_g], gt["dR_cal"]) if gt["dR_cal"] is not None else R_tum[ie_g]
    R_g_g = gt["R_lvl"][ig_g]
    tr_g = gt["gt_t"][ig_g] - gt["lidar_t0"]
    up_in_gtW = np.einsum("nij,nj->ni", R_g_g, R_e_g[:, 2, :])

    has_diag = (rd / "ie_diag.csv").exists()
    if has_diag:
        D = load_diag(rd)
        td = D["t_end"] - gt["lidar_t0"]
        th = np.degrees(np.hypot(D["theta_x"], D["theta_y"]))

    out = {}
    for label, t0, t1 in IC1_STOPS:
        m = (t_rel >= t0) & (t_rel <= t1)
        mt = (t_tum >= t0) & (t_tum <= t1)
        if not np.any(mt):
            continue
        Rs = R_tum[mt]
        R0 = Rs[0]
        dphi_xy = np.array([np.degrees(np.linalg.norm(so3_log(R @ R0.T)[:2])) for R in Rs])
        mg = (tr_g >= t0) & (tr_g <= t1)
        if np.any(mg):
            ug = up_in_gtW[mg]
            angs_gt = np.degrees(np.arccos(np.clip(np.sum(ug * ug[0:1], axis=1), -1.0, 1.0)))
            gt_max, gt_end = float(angs_gt.max()), float(angs_gt[-1])
        else:
            gt_max, gt_end = float("nan"), float("nan")
        entry = {
            "dphi_W_max_deg": round(float(dphi_xy.max()), 4),
            "dphi_W_end_deg": round(float(dphi_xy[-1]), 4),
            "gt_ref_tilt_drift_max_deg": round(gt_max, 4),
            "gt_ref_tilt_drift_end_deg": round(gt_end, 4),
        }
        if np.any(m):
            seg_tilt = tilt_abs[m]
            entry.update({
                "tilt_start_deg": round(float(seg_tilt[0]), 4),
                "tilt_max_deg": round(float(seg_tilt.max()), 4),
                "tilt_end_deg": round(float(seg_tilt[-1]), 4),
                "tilt_delta_max_deg": round(float(seg_tilt.max() - seg_tilt[0]), 4),
            })
        if has_diag:
            md = (td >= t0) & (td <= t1)
            if np.any(md):
                seg_th = th[md]
                entry["theta_start_deg"] = round(float(seg_th[0]), 4)
                entry["theta_max_deg"] = round(float(seg_th.max()), 4)
                entry["theta_end_deg"] = round(float(seg_th[-1]), 4)
        out[label] = entry
    return out


def eval_ie_pW_postint(rd: pathlib.Path, gt: dict) -> dict:
    """For F1/F1F2: compute exact post-integrated ie_p_W += R(Theta_k) * dp_M from ie_diag.csv."""
    if not (rd / "ie_diag.csv").exists() or not (rd / "trajectory.tum").exists():
        return {}
    D = load_diag(rd)
    tum = np.loadtxt(rd / "trajectory.tum")
    t_d = D["t_end"]
    p_M = np.column_stack([D["p_W_x"], D["p_W_y"], D["p_W_z"]])
    thx = D["theta_x"]
    thy = D["theta_y"]

    p_W = np.zeros_like(p_M)
    p_W[0] = p_M[0]
    for k in range(1, len(p_M)):
        R_th = exp_so3_th(float(thx[k]), float(thy[k]))
        p_W[k] = p_W[k - 1] + R_th @ (p_M[k] - p_M[k - 1])

    n = min(len(tum), len(p_W))
    tum_pw = tum[:n].copy()
    idx = np.clip(np.searchsorted(t_d, tum_pw[:, 0]), 0, len(t_d) - 1)
    idx_m = np.maximum(0, idx - 1)
    idx = np.where(np.abs(t_d[idx_m] - tum_pw[:, 0]) < np.abs(t_d[idx] - tum_pw[:, 0]), idx_m, idx)
    tum_pw[:, 1:4] = p_W[idx]

    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        np.savetxt(tmp / "trajectory.tum", tum_pw, fmt="%.9f %.6f %.6f %.6f %.6f %.6f %.6f %.6f")
        if (rd / "states.csv").exists():
            (tmp / "states.csv").symlink_to(rd / "states.csv")
        ev, off = JB.eval_run_inmem(tmp, gt)
        t5 = JB.compute_rpe_t5_and_bend_metrics(tmp, gt, t_init_s=5.0)
        return {
            "pW_z_rmse_m": round(float(ev["yaw4dof_z_rmse_m"]), 4),
            "pW_xy_rmse_m": round(float(ev["yaw4dof_xy_rmse_m"]), 4),
            "pW_rpe_100m_m": round(float(off["rpe_100m_m"]), 4),
            "pW_z_t5_rmse_m": round(float(t5["yaw4dof_z_t5_rmse_m"]), 4) if t5.get("yaw4dof_z_t5_rmse_m") is not None else None,
            "pW_xy_t5_rmse_m": round(float(t5["yaw4dof_xy_t5_rmse_m"]), 4) if t5.get("yaw4dof_xy_t5_rmse_m") is not None else None,
            "pW_rpe_100m_t5_m": round(float(t5["rpe_100m_t5_m"]), 4) if t5.get("rpe_100m_t5_m") is not None else None,
        }


def eval_dir(rd: pathlib.Path, seq_id: str, label: str, gt: dict, do_pw: bool = False) -> dict:
    if not (rd / "trajectory.tum").exists():
        return None
    rec = JB.load_run_record(rd, label, label, gt)
    rec.update(compute_theta_stats(rd, gt))
    if seq_id == "InnerCity1":
        rec["ic1_stops"] = compute_ic1_stops(rd, gt)
    if do_pw:
        rec["ie_pW_postint"] = eval_ie_pW_postint(rd, gt)
    return rec


def main():
    seqs = ["InnerCity1", "Highway1", "Beltway1", "ParkingGarage1"]
    gts = {s: load_gt_for_seq(s) for s in seqs}

    baselines = {
        "InnerCity1": [
            ("C0", ROOT / "outputs/blind/InnerCity1/C0/rep1"),
            ("IEV2_none", ROOT / "outputs/blind/InnerCity1/IEV2/rep1"),
            ("IEV2_noTheta", ROOT / "outputs/blind/InnerCity1/IEV2_noTheta/rep1"),
        ],
        "Highway1": [
            ("C0", ROOT / "outputs/blind/Highway1/C0/rep1"),
            ("C0_warm", ROOT / "outputs/blind/Highway1/C0_warm/rep1"),
            ("IEV2_none", ROOT / "outputs/blind/Highway1/IEV2/rep1"),
            ("IEV2_noTheta", ROOT / "outputs/blind/Highway1/IEV2_noTheta/rep1"),
        ],
        "Beltway1": [
            ("C0_ie", ROOT / "outputs/ie_v2/C0_ie_M/rep1"),
            ("IEV2_none", ROOT / "outputs/ie_v2/IEV2_M/rep1"),
            ("IEV2_noTheta", ROOT / "outputs/ie_v2/IEV2_noTheta_M/rep1"),
        ],
        "ParkingGarage1": [
            ("C0_ie", ROOT / "outputs/ie_v2/C0_ie_PG/rep1"),
            ("C0_ie_warm", ROOT / "outputs/ie_v2/C0_ie_warm_PG/rep1"),
            ("IEV2_none", ROOT / "outputs/ie_v2/IEV2_PG/rep1"),
            ("IEV2_noTheta", ROOT / "outputs/ie_v2/IEV2_noTheta_PG/rep1"),
        ],
    }

    out = {}
    for s in seqs:
        out[s] = {}
        for label, rd in baselines[s]:
            r = eval_dir(rd, s, label, gts[s], do_pw=False)
            if r is not None:
                out[s][label] = r
        for var in ("C2", "F1", "F2", "F1F2"):
            rd = D3 / f"{s}_{var}"
            r = eval_dir(rd, s, var, gts[s], do_pw=(var in ("F1", "F1F2")))
            if r is not None:
                out[s][var] = r

    out_path = D3 / "d3_eval.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(f"Wrote {out_path}\n")

    for s in seqs:
        t5 = s in ("InnerCity1", "Highway1", "ParkingGarage1")
        tag = "t>=5s" if t5 else "full"
        print(f"=== {s} ({tag}) ===")
        print(f"{'Variant':14s} | {'Z (m)':>8s} {'XY (m)':>8s} {'RPE100':>7s} | {'tilt_max':>8s} {'movP90':>7s} {'drot10':>7s} | {'th_max':>7s} {'th_m5':>7s} {'th_end':>7s}")
        for label, r in out[s].items():
            z = r.get("yaw4dof_z_t5_rmse_m") if t5 else r.get("yaw4dof_z_rmse_m")
            xy = r.get("yaw4dof_xy_t5_rmse_m") if t5 else r.get("yaw4dof_xy_rmse_m")
            rpe = r.get("rpe_100m_t5_m") if t5 else r.get("rpe_100m_m")
            tm = r.get("tilt_drift_max_deg")
            mp90 = r.get("moving_tilt_rlg_p90_deg") if s == "ParkingGarage1" else r.get("moving_tilt_p90_deg")
            dr = r.get("drot_max_after_10s_deg")
            thm = r.get("theta_max_deg")
            thm5 = r.get("theta_max_t5_deg")
            the = r.get("theta_end_deg")
            fmt = lambda v, w, p: f"{v:{w}.{p}f}" if v is not None else " " * (w - 1) + "-"
            print(f"{label:14s} | {fmt(z,8,4)} {fmt(xy,8,4)} {fmt(rpe,7,4)} | {fmt(tm,8,3)} {fmt(mp90,7,3)} {fmt(dr,7,4)} | {fmt(thm,7,3)} {fmt(thm5,7,3)} {fmt(the,7,3)}")
            if "ie_pW_postint" in r and r["ie_pW_postint"]:
                pw = r["ie_pW_postint"]
                pz = pw.get("pW_z_t5_rmse_m") if t5 else pw.get("pW_z_rmse_m")
                pxy = pw.get("pW_xy_t5_rmse_m") if t5 else pw.get("pW_xy_rmse_m")
                prpe = pw.get("pW_rpe_100m_t5_m") if t5 else pw.get("pW_rpe_100m_m")
                print(f"  +ie_p_W*     | {fmt(pz,8,4)} {fmt(pxy,8,4)} {fmt(prpe,7,4)} | (open-loop p_W += R(Theta)*dp_M)")
        print()

    print("=== InnerCity1 5 Stationary Segments (GT-ref R_W tilt drift max / end, deg) ===")
    hdr = f"{'Variant':14s} | " + " | ".join(f"{lbl[:11]:>13s}" for lbl, _, _ in IC1_STOPS)
    print(hdr)
    for label, r in out["InnerCity1"].items():
        stops = r.get("ic1_stops", {})
        cols = []
        for lbl, _, _ in IC1_STOPS:
            st = stops.get(lbl)
            if st:
                cols.append(f"{st['gt_ref_tilt_drift_max_deg']:5.3f}/{st['gt_ref_tilt_drift_end_deg']:5.3f}")
            else:
                cols.append("            -")
        print(f"{label:14s} | " + " | ".join(f"{c:>13s}" for c in cols))


if __name__ == "__main__":
    main()
