#!/usr/bin/env python3
"""V4-C (Gemini 4 Carbon) unified evaluator & bit-exactness verifier (Host: 9950x, container: lio-lab).

Evaluates closed-loop ATMM prototype runs in /project/outputs/ie_v3/v4c/ alongside
frozen baselines (C0, C0_warm, IEV2_none, IEV2_noTheta, D3 C2, D4 F4a) across all 6 sequences:
  Beltway1, ParkingGarage1, InnerCity1, Highway1, CountryRoad1, Boreas_skyway.
Strictly forbids holdout sequences HighwayTunnel2 and boreas-2024-12-04-14-28.

Outputs: /project/outputs/ie_v3/v4c/v4c_eval.json
"""
import json
import math
import pathlib
import sys
import numpy as np
import yaml

ROOT = pathlib.Path("/project")
D3 = ROOT / "outputs/ie_v3/d3"
D4 = ROOT / "outputs/ie_v3/d4"
V4C = ROOT / "outputs/ie_v3/v4c"
sys.path.insert(0, str(ROOT / "scripts/blind"))
sys.path.insert(0, str(ROOT / "scripts/ie_v3"))

import judge_blind as JB  # noqa: E402
from common import load_diag, abs_tilt  # noqa: E402

FORBIDDEN = ("HighwayTunnel2", "boreas-2024-12-04-14-28")
R2D = 180.0 / math.pi

IC1_STOPS = [
    ("S1 (50.4-56.5s)", 50.39, 56.49),
    ("S2 (137.4-142.8s)", 137.4, 142.8),
    ("S3 (195.1-213.2s)", 195.1, 213.2),
    ("S4 (242.2-256.3s)", 242.2, 256.3),
    ("S5 (291.0-294.7s)", 291.0, 294.7),
]


def so3_log(R: np.ndarray) -> np.ndarray:
    tr = max(-1.0, min(3.0, float(np.trace(R))))
    c = 0.5 * (tr - 1.0)
    w = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    wn = float(np.linalg.norm(w))
    if wn < 1e-12:
        return 0.5 * w
    return (math.atan2(0.5 * wn, c) / wn) * w


def load_gt_for_seq(seq_id: str) -> dict:
    assert not any(f in seq_id for f in FORBIDDEN)
    M = yaml.safe_load((ROOT / "configs/blind/matrix.yaml").read_text())
    if seq_id in ("Beltway1", "ParkingGarage1"):
        ds = M["datasets"]["odyssey"]
        s = {"seq_id": seq_id, "seq": seq_id, "dataset": "odyssey", "latitude_deg": 49.24}
        dR_cal, _ = JB.load_gt_cal("odyssey", seq=seq_id)
        ext = {"dR_cal": dR_cal, "qualified": True, "gt_cal": "dev_locked"}
        return JB.load_gt_cache_generic(s, ds, ext, with_rlg=True)
    seqs = {s["seq_id"]: s for s in M["sequences"]}
    s = seqs[seq_id]
    assert not any(f in s["seq"] for f in FORBIDDEN)
    ds = M["datasets"][s["dataset"]]
    ext = JB.resolve_extrinsic_for_sequence(s, ds, ROOT / "outputs/blind/judge/calib")
    return JB.load_gt_cache_generic(s, ds, ext)


def check_bit_exact_bw1():
    ref_dir = ROOT / "outputs/ie_v2/IEV2_M/rep1"
    tst_dir = V4C / "bitcheck_BW1_none_300"
    if not (tst_dir / "trajectory.tum").exists():
        return {"ran": False}
    ref_tum = (ref_dir / "trajectory.tum").read_text().splitlines()
    tst_tum = (tst_dir / "trajectory.tum").read_text().splitlines()
    n_t = len(tst_tum)
    tum_match = sum(1 for i in range(n_t) if i < len(ref_tum) and tst_tum[i] == ref_tum[i])

    ref_diag = (ref_dir / "ie_diag.csv").read_text().splitlines()
    tst_diag = (tst_dir / "ie_diag.csv").read_text().splitlines()
    n_d = len(tst_diag)
    diag_match = sum(1 for i in range(n_d) if i < len(ref_diag) and tst_diag[i] == ref_diag[i])
    return {
        "ran": True,
        "n_tum": n_t,
        "tum_exact_lines": tum_match,
        "tum_bit_exact": (n_t > 0 and tum_match == n_t),
        "n_diag": n_d,
        "diag_exact_lines": diag_match,
        "diag_bit_exact": (n_d > 0 and diag_match == n_d),
    }


def compute_ic1_stops(rd: pathlib.Path, gt: dict) -> dict:
    tum = np.loadtxt(rd / "trajectory.tum")
    t_tum = tum[:, 0] - gt["lidar_t0"]
    R_tum = JB.quat_xyzw_to_R(tum[:, 4:8])
    ie_g, ig_g = JB.associate(tum[:, 0], gt["gt_t"], max_dt=0.06)
    R_e_g = np.einsum("nij,jk->nik", R_tum[ie_g], gt["dR_cal"]) if gt["dR_cal"] is not None else R_tum[ie_g]
    R_g_g = gt["R_lvl"][ig_g]
    tr_g = gt["gt_t"][ig_g] - gt["lidar_t0"]
    up_in_gtW = np.einsum("nij,nj->ni", R_g_g, R_e_g[:, 2, :])

    out = {}
    for label, t0, t1 in IC1_STOPS:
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
        out[label] = {
            "dphi_W_max_deg": round(float(dphi_xy.max()), 4),
            "dphi_W_end_deg": round(float(dphi_xy[-1]), 4),
            "gt_ref_tilt_drift_max_deg": round(gt_max, 4),
            "gt_ref_tilt_drift_end_deg": round(gt_end, 4),
        }
    return out


def compute_hw1_ex200_rpe(rd: pathlib.Path, gt: dict) -> dict:
    E, G, t_assoc = JB.load_eg_generic(gt, rd / "trajectory.tum", dR_cal=gt["dR_cal"])
    t_cut = gt["lidar_t0"] + 5.0
    m_eg = t_assoc >= t_cut
    if np.sum(m_eg) < 20:
        return {"rpe_100m_ex200_m": None}
    E_s = np.linalg.inv(E[m_eg][0]) @ E[m_eg]
    G_s = np.linalg.inv(G[m_eg][0]) @ G[m_eg]
    t5 = t_assoc[m_eg] - gt["lidar_t0"]
    _, segs = JB.rpe_100m(E_s, G_s, delta=100.0)
    errs_ex = [float(seg[4]) for seg in segs if not ((198.0 <= t5[int(seg[0])] <= 220.0) or (198.0 <= t5[int(seg[1])] <= 220.0))]
    return {"rpe_100m_ex200_m": round(float(np.sqrt(np.mean(np.square(errs_ex)))), 4) if errs_ex else None}


def eval_dir(rd: pathlib.Path, seq_id: str, label: str, gt: dict) -> dict:
    if not (rd / "trajectory.tum").exists():
        return None
    rec = JB.load_run_record(rd, label, label, gt)
    if (rd / "ie_diag.csv").exists():
        D = load_diag(rd)
        rec["p_min_eig_min"] = float(np.min(D["P_min_eig"]))
        rec["b_gz_end_dph"] = round(float(D["b_gz"][-1]) * R2D * 3600.0, 2)
        rec["w_E_norm_end_dph"] = round(float(math.hypot(D["w_E_x"][-1], D["w_E_y"][-1])) * R2D * 3600.0, 2)
    if seq_id == "InnerCity1":
        rec["ic1_stops"] = compute_ic1_stops(rd, gt)
    if seq_id == "Highway1":
        try:
            rec.update(compute_hw1_ex200_rpe(rd, gt))
        except Exception as e:
            rec["hw1_ex200_err"] = str(e)
    return rec


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--seqs", default="Beltway1,ParkingGarage1,InnerCity1,Highway1,CountryRoad1,Boreas_skyway")
    args = ap.parse_args()
    bitcheck = check_bit_exact_bw1()
    seqs = [s.strip() for s in args.seqs.split(",") if s.strip()]
    gts = {s: load_gt_for_seq(s) for s in seqs}

    entries = {
        "Beltway1": [
            ("C0_ie", ROOT / "outputs/ie_v2/C0_ie_M/rep1"),
            ("IEV2", ROOT / "outputs/ie_v2/IEV2_M/rep1"),
            ("C2", D3 / "Beltway1_C2"),
            ("F4a", D4 / "Beltway1_F4a"),
            ("ATMM", V4C / "Beltway1_ATMM"),
        ],
        "ParkingGarage1": [
            ("C0_ie_warm", ROOT / "outputs/ie_v2/C0_ie_warm_PG/rep1"),
            ("IEV2", ROOT / "outputs/ie_v2/IEV2_PG/rep1"),
            ("C2", D3 / "ParkingGarage1_C2"),
            ("F4a", D4 / "ParkingGarage1_F4a"),
            ("ATMM", V4C / "ParkingGarage1_ATMM"),
        ],
        "InnerCity1": [
            ("C0", ROOT / "outputs/blind/InnerCity1/C0/rep1"),
            ("IEV2", ROOT / "outputs/blind/InnerCity1/IEV2/rep1"),
            ("C2", D3 / "InnerCity1_C2"),
            ("F4a", D4 / "InnerCity1_F4a"),
            ("ATMM", V4C / "InnerCity1_ATMM"),
        ],
        "Highway1": [
            ("C0_warm", ROOT / "outputs/blind/Highway1/C0_warm/rep1"),
            ("IEV2_r1", ROOT / "outputs/blind/Highway1/IEV2/rep1"),
            ("IEV2_r2", ROOT / "outputs/blind/Highway1/IEV2/rep2"),
            ("C2_r1", D3 / "Highway1_C2"),
            ("C2_r2", D4 / "Highway1_C2_rep2"),
            ("F4a", D4 / "Highway1_F4a"),
            ("ATMM", V4C / "Highway1_ATMM"),
        ],
        "CountryRoad1": [
            ("C0", ROOT / "outputs/blind/CountryRoad1/C0/rep1"),
            ("IEV2", ROOT / "outputs/blind/CountryRoad1/IEV2/rep1"),
            ("ATMM", V4C / "CountryRoad1_ATMM"),
        ],
        "Boreas_skyway": [
            ("C0", ROOT / "outputs/blind/Boreas_skyway/C0/rep1"),
            ("IEV2", ROOT / "outputs/blind/Boreas_skyway/IEV2/rep1"),
            ("ATMM", V4C / "Boreas_skyway_ATMM"),
        ],
    }

    out = {"host": "9950x", "holdout_touched": False, "bitcheck_BW1_none_300": bitcheck, "sequences": {}}
    for s in seqs:
        out["sequences"][s] = {}
        for label, rd in entries[s]:
            r = eval_dir(rd, s, label, gts[s])
            if r is not None:
                out["sequences"][s][label] = r

    out_path = V4C / "v4c_eval.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(f"Bitcheck: {json.dumps(bitcheck)}")
    fmt = lambda v, w, p: f"{v:{w}.{p}f}" if v is not None else " " * (w - 1) + "-"
    for s in seqs:
        t5 = s in ("InnerCity1", "Highway1", "ParkingGarage1")
        tag = "t>=5s" if t5 else "full"
        print(f"\n=== {s} ({tag}) ===")
        print(f"{'Variant':12s} | {'Z (m)':>8s} {'XY (m)':>8s} {'RPE100':>7s} | {'tilt_max':>8s} {'movP90':>7s} {'drot10':>7s} | {'b_gz_end':>8s} {'P_min_eig':>10s}")
        for label, r in out["sequences"][s].items():
            z = r.get("yaw4dof_z_t5_rmse_m") if t5 else r.get("yaw4dof_z_rmse_m")
            xy = r.get("yaw4dof_xy_t5_rmse_m") if t5 else r.get("yaw4dof_xy_rmse_m")
            rpe = r.get("rpe_100m_t5_m") if t5 else r.get("rpe_100m_m")
            tm = r.get("tilt_drift_max_deg")
            mp90 = r.get("moving_tilt_rlg_p90_deg") if s == "ParkingGarage1" else r.get("moving_tilt_p90_deg")
            dr = r.get("drot_max_after_10s_deg")
            bgz = r.get("b_gz_end_dph")
            pme = r.get("p_min_eig_min")
            pme_s = f"{pme:10.2e}" if pme is not None else "         -"
            print(f"{label:12s} | {fmt(z,8,4)} {fmt(xy,8,4)} {fmt(rpe,7,4)} | {fmt(tm,8,3)} {fmt(mp90,7,3)} {fmt(dr,7,4)} | {fmt(bgz,8,1)} {pme_s}")

    if "ATMM" in out["sequences"].get("InnerCity1", {}):
        print("\n=== InnerCity1 5 Stationary Segments (GT-ref R_W tilt drift max / end, deg) ===")
        for label, r in out["sequences"]["InnerCity1"].items():
            stops = r.get("ic1_stops", {})
            cols = [f"{stops[lbl]['gt_ref_tilt_drift_max_deg']:5.3f}/{stops[lbl]['gt_ref_tilt_drift_end_deg']:5.3f}" if lbl in stops else "          -" for lbl, _, _ in IC1_STOPS]
            print(f"{label:12s} | " + " | ".join(cols))


if __name__ == "__main__":
    main()
