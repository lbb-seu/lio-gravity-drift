#!/usr/bin/env python3
"""IEV3-D4 unified evaluator (Host: 9950x, container: lio-lab).

Reuses scripts/blind/judge_blind.py functions (exact same calibration/alignment/RPE/tilt
methodology as D3 / judge_blind.py / judge_ie_v2.py).

Evaluates:
  - Frozen baselines: C0, C0_warm, IEV2_none, IEV2_noTheta
  - D3 C2 (rep1) + D4 Highway1_C2_rep2
  - D4 F4a (4 seqs) and F4b (4 seqs + Highway1 rep2)
  - InnerCity1 all 5 stationary segments: GT-ref R_W tilt drift, dphi_W, and |Theta|
  - Highway1: full RPE + excluding 198-220s degenerate segment RPE
  - alpha_k, W_pre, reg_pre, C_{phi,omega} statistics split by driving (v>=0.05) vs static (v<0.05)
  - Closed-loop D2-style ledger on InnerCity1 5 stops + driving control from ie_alpha.csv

Outputs: /project/outputs/ie_v3/d4/d4_eval.json
"""
import csv
import json
import math
import pathlib
import sys
import numpy as np
import yaml

ROOT = pathlib.Path("/project")
D3 = ROOT / "outputs/ie_v3/d3"
D4 = ROOT / "outputs/ie_v3/d4"
sys.path.insert(0, str(ROOT / "scripts/blind"))
sys.path.insert(0, str(ROOT / "scripts/ie_v3"))

import judge_blind as JB  # noqa: E402
from common import load_diag, abs_tilt  # noqa: E402

R2D = 180.0 / math.pi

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


def compute_hw1_ex200_rpe(rd: pathlib.Path, gt: dict) -> dict:
    """Compute Highway1 100m SE(3) RPE excluding the 198-220 s degenerate corridor (exact JB.rpe_100m)."""
    E, G, t_assoc = JB.load_eg_generic(gt, rd / "trajectory.tum", dR_cal=gt["dR_cal"])
    t_cut = gt["lidar_t0"] + 5.0
    m_eg = t_assoc >= t_cut
    if np.sum(m_eg) < 20:
        return {"rpe_100m_ex200_m": None, "rpe_100m_in200_max_m": None}
    E_s = np.linalg.inv(E[m_eg][0]) @ E[m_eg]
    G_s = np.linalg.inv(G[m_eg][0]) @ G[m_eg]
    t5 = t_assoc[m_eg] - gt["lidar_t0"]
    _, segs = JB.rpe_100m(E_s, G_s, delta=100.0)
    errs_ex, errs_200 = [], []
    for seg in segs:
        i0, i1, err = int(seg[0]), int(seg[1]), float(seg[4])
        if (198.0 <= t5[i0] <= 220.0) or (198.0 <= t5[i1] <= 220.0):
            errs_200.append(err)
        else:
            errs_ex.append(err)
    return {
        "rpe_100m_ex200_m": round(float(np.sqrt(np.mean(np.square(errs_ex)))), 4) if errs_ex else None,
        "rpe_100m_in200_max_m": round(float(np.max(errs_200)), 4) if errs_200 else None,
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
        if has_diag:
            md = (td >= t0) & (td <= t1)
            if np.any(md):
                entry["theta_max_deg"] = round(float(th[md].max()), 4)
                entry["theta_end_deg"] = round(float(th[md][-1]), 4)
        out[label] = entry
    return out


def load_alpha_csv(rd: pathlib.Path, gt: dict) -> dict:
    p = rd / "ie_alpha.csv"
    if not p.exists():
        return None
    rows = []
    with open(p) as f:
        for r in csv.DictReader(f):
            rows.append({k: float(v) for k, v in r.items()})
    if not rows:
        return None
    cols = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    t_rel = cols["t_end"] - gt["lidar_t0"]
    v = cols["v_norm"]
    m_t5 = t_rel >= 5.0
    m_drive = m_t5 & (v >= 0.05)
    m_stat = m_t5 & (v < 0.05)

    def summarize(mask):
        if not np.any(mask):
            return {"n": 0}
        aw = cols["alpha_w"][mask]
        au = cols["alpha_unif"][mask]
        rg = cols["reg_pre"][mask]
        wp = cols["W_pre"][mask]
        cp = cols["C_phi_omega_pre"][mask]
        return {
            "n": int(np.sum(mask)),
            "alpha_w_med": round(float(np.median(aw)), 4),
            "alpha_w_mean": round(float(np.mean(aw)), 4),
            "alpha_w_p10": round(float(np.percentile(aw, 10)), 4),
            "alpha_w_p90": round(float(np.percentile(aw, 90)), 4),
            "alpha_w_max": round(float(np.max(aw)), 4),
            "alpha_unif_med": round(float(np.median(au)), 4),
            "alpha_unif_mean": round(float(np.mean(au)), 4),
            "reg_med": round(float(np.median(rg)), 3),
            "reg_p90": round(float(np.percentile(rg, 90)), 3),
            "reg_max": round(float(np.max(rg)), 3),
            "W_med": round(float(np.median(wp)), 4),
            "W_p90": round(float(np.percentile(wp, 90)), 4),
            "W_max": round(float(np.max(wp)), 4),
            "C_po_med": float(f"{np.median(cp):.3e}"),
        }

    res = {
        "all_t5": summarize(m_t5),
        "driving": summarize(m_drive),
        "static": summarize(m_stat),
    }

    # D2-style closed-loop ledger on InnerCity1 5 stops + driving control (40-49s)
    ledger_segs = [
        ("Drive (40.5-49.0s)", 40.5, 49.0),
        ("S1 (51.0-54.0s)", 51.0, 54.0),
        ("S1_full (50.4-56.5s)", 50.39, 56.49),
        ("S2 (137.4-142.8s)", 137.4, 142.8),
        ("S3 (195.1-213.2s)", 195.1, 213.2),
        ("S4 (242.2-256.3s)", 242.2, 256.3),
        ("S5 (291.0-294.7s)", 291.0, 294.7),
    ]
    led = {}
    for sname, t0, t1 in ledger_segs:
        ms = (t_rel >= t0) & (t_rel <= t1)
        if not np.any(ms):
            continue
        dp_prop = np.column_stack([cols["dphi_prop_x"][ms], cols["dphi_prop_y"][ms]])
        dp_lid = np.column_stack([cols["dphi_lid_x"][ms], cols["dphi_lid_y"][ms]])
        dt_lid = np.column_stack([cols["dth_lid_x"][ms], cols["dth_lid_y"][ms]])
        dp_b2 = np.column_stack([cols["dphi_b2_x"][ms], cols["dphi_b2_y"][ms]])
        dt_b2 = np.column_stack([cols["dth_b2_x"][ms], cols["dth_b2_y"][ms]])
        dt_wr = np.column_stack([cols["dth_write_x"][ms], cols["dth_write_y"][ms]])

        sum_phi_prop = dp_prop.sum(axis=0)
        sum_phi_lid = dp_lid.sum(axis=0)
        sum_phi_b2 = dp_b2.sum(axis=0)
        sum_phi_tot = sum_phi_prop + sum_phi_lid + sum_phi_b2

        sum_th_lid = dt_lid.sum(axis=0)
        sum_th_b2 = dt_b2.sum(axis=0)
        sum_th_wr = dt_wr.sum(axis=0)
        sum_th_tot = sum_th_lid + sum_th_b2 + sum_th_wr

        # Project along net dphi_tot direction (if non-zero)
        pn = float(np.linalg.norm(sum_phi_tot))
        u_p = sum_phi_tot / pn if pn > 1e-12 else np.array([1.0, 0.0])

        led[sname] = {
            "n": int(np.sum(ms)),
            "alpha_w_med": round(float(np.median(cols["alpha_w"][ms])), 4),
            "reg_med": round(float(np.median(cols["reg_pre"][ms])), 2),
            "reg_max": round(float(np.max(cols["reg_pre"][ms])), 2),
            "W_med": round(float(np.median(cols["W_pre"][ms])), 3),
            "W_max": round(float(np.max(cols["W_pre"][ms])), 2),
            "C_po_med": float(f"{np.median(cols['C_phi_omega_pre'][ms]):.3e}"),
            "dphi_tot_deg": round(pn * R2D, 4),
            "dphi_lid_proj_deg": round(float(sum_phi_lid @ u_p) * R2D, 4),
            "dphi_b2_proj_deg": round(float(sum_phi_b2 @ u_p) * R2D, 4),
            "dphi_prop_proj_deg": round(float(sum_phi_prop @ u_p) * R2D, 4),
            "dphi_lid_rms_deg": round(float(np.sqrt(np.mean(np.sum(dp_lid ** 2, axis=1)))) * R2D, 5),
            "dth_lid_norm_deg": round(float(np.linalg.norm(sum_th_lid)) * R2D, 4),
            "dth_wr_norm_deg": round(float(np.linalg.norm(sum_th_wr)) * R2D, 4),
            "dth_tot_norm_deg": round(float(np.linalg.norm(sum_th_tot)) * R2D, 4),
        }
    res["ledger"] = led
    return res


def eval_dir(rd: pathlib.Path, seq_id: str, label: str, gt: dict) -> dict:
    if not (rd / "trajectory.tum").exists():
        return None
    rec = JB.load_run_record(rd, label, label, gt)
    rec.update(compute_theta_stats(rd, gt))
    if seq_id == "InnerCity1":
        rec["ic1_stops"] = compute_ic1_stops(rd, gt)
    if seq_id == "Highway1":
        try:
            rec.update(compute_hw1_ex200_rpe(rd, gt))
        except Exception as e:
            rec["hw1_ex200_err"] = str(e)
    ast = load_alpha_csv(rd, gt)
    if ast is not None:
        rec["alpha_stats"] = ast
    return rec


def main():
    seqs = ["InnerCity1", "Highway1", "Beltway1", "ParkingGarage1"]
    gts = {s: load_gt_for_seq(s) for s in seqs}

    entries = {
        "InnerCity1": [
            ("C0", ROOT / "outputs/blind/InnerCity1/C0/rep1"),
            ("IEV2_none", ROOT / "outputs/blind/InnerCity1/IEV2/rep1"),
            ("IEV2_noTheta", ROOT / "outputs/blind/InnerCity1/IEV2_noTheta/rep1"),
            ("C2", D3 / "InnerCity1_C2"),
            ("F4a", D4 / "InnerCity1_F4a"),
            ("F4b", D4 / "InnerCity1_F4b"),
        ],
        "Highway1": [
            ("C0", ROOT / "outputs/blind/Highway1/C0/rep1"),
            ("C0_warm", ROOT / "outputs/blind/Highway1/C0_warm/rep1"),
            ("IEV2_none_r1", ROOT / "outputs/blind/Highway1/IEV2/rep1"),
            ("IEV2_none_r2", ROOT / "outputs/blind/Highway1/IEV2/rep2"),
            ("IEV2_noTheta", ROOT / "outputs/blind/Highway1/IEV2_noTheta/rep1"),
            ("C2_r1", D3 / "Highway1_C2"),
            ("C2_r2", D4 / "Highway1_C2_rep2"),
            ("F4a", D4 / "Highway1_F4a"),
            ("F4b_r1", D4 / "Highway1_F4b"),
            ("F4b_r2", D4 / "Highway1_F4b_rep2"),
        ],
        "Beltway1": [
            ("C0_ie", ROOT / "outputs/ie_v2/C0_ie_M/rep1"),
            ("IEV2_none", ROOT / "outputs/ie_v2/IEV2_M/rep1"),
            ("IEV2_noTheta", ROOT / "outputs/ie_v2/IEV2_noTheta_M/rep1"),
            ("C2", D3 / "Beltway1_C2"),
            ("F4a", D4 / "Beltway1_F4a"),
            ("F4b", D4 / "Beltway1_F4b"),
        ],
        "ParkingGarage1": [
            ("C0_ie", ROOT / "outputs/ie_v2/C0_ie_PG/rep1"),
            ("C0_ie_warm", ROOT / "outputs/ie_v2/C0_ie_warm_PG/rep1"),
            ("IEV2_none", ROOT / "outputs/ie_v2/IEV2_PG/rep1"),
            ("IEV2_noTheta", ROOT / "outputs/ie_v2/IEV2_noTheta_PG/rep1"),
            ("C2", D3 / "ParkingGarage1_C2"),
            ("F4a", D4 / "ParkingGarage1_F4a"),
            ("F4b", D4 / "ParkingGarage1_F4b"),
        ],
    }

    out = {}
    for s in seqs:
        out[s] = {}
        for label, rd in entries[s]:
            r = eval_dir(rd, s, label, gts[s])
            if r is not None:
                out[s][label] = r

    out_path = D4 / "d4_eval.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    print(f"Wrote {out_path}\n")

    fmt = lambda v, w, p: f"{v:{w}.{p}f}" if v is not None else " " * (w - 1) + "-"
    for s in seqs:
        t5 = s in ("InnerCity1", "Highway1", "ParkingGarage1")
        tag = "t>=5s" if t5 else "full"
        print(f"=== {s} ({tag}) ===")
        extra_hdr = " ex200RPE" if s == "Highway1" else ""
        print(f"{'Variant':14s} | {'Z (m)':>8s} {'XY (m)':>8s} {'RPE100':>7s}{extra_hdr} | {'tilt_max':>8s} {'movP90':>7s} {'drot10':>7s} | {'th_max':>7s} {'th_m5':>7s} {'th_end':>7s}")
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
            ex = f" {fmt(r.get('rpe_100m_ex200_m'), 8, 4)}" if s == "Highway1" else ""
            print(f"{label:14s} | {fmt(z,8,4)} {fmt(xy,8,4)} {fmt(rpe,7,4)}{ex} | {fmt(tm,8,3)} {fmt(mp90,7,3)} {fmt(dr,7,4)} | {fmt(thm,7,3)} {fmt(thm5,7,3)} {fmt(the,7,3)}")
        print()

    print("=== InnerCity1 5 Stationary Segments (GT-ref R_W tilt drift max / end, deg) ===")
    hdr = f"{'Variant':14s} | " + " | ".join(f"{lbl[:11]:>13s}" for lbl, _, _ in IC1_STOPS)
    print(hdr)
    for label, r in out["InnerCity1"].items():
        stops = r.get("ic1_stops", {})
        cols = []
        for lbl, _, _ in IC1_STOPS:
            st = stops.get(lbl)
            cols.append(f"{st['gt_ref_tilt_drift_max_deg']:5.3f}/{st['gt_ref_tilt_drift_end_deg']:5.3f}" if st else "            -")
        print(f"{label:14s} | " + " | ".join(f"{c:>13s}" for c in cols))

    print("\n=== alpha_k & W / reg Statistics (Driving vs Static, t>=5s) ===")
    for s in seqs:
        for label, r in out[s].items():
            if "alpha_stats" not in r:
                continue
            for mode in ("driving", "static"):
                st = r["alpha_stats"].get(mode, {})
                if st.get("n", 0) == 0:
                    continue
                print(
                    f"{s:14s} {label:7s} {mode:7s} (n={st['n']:4d}): "
                    f"a_w={st['alpha_w_med']:.3f} [{st['alpha_w_p10']:.3f},{st['alpha_w_p90']:.3f}] (u={st['alpha_unif_med']:.3f}) | "
                    f"reg={st['reg_med']:+6.2f} (max {st['reg_max']:+6.2f}) | "
                    f"W={st['W_med']:+6.3f} (p90 {st['W_p90']:+6.3f}, max {st['W_max']:+6.2f}) | Cpo={st['C_po_med']:.2e}"
                )

    print("\n=== InnerCity1 Closed-Loop D2 Ledger (F4a vs F4b, from ie_alpha.csv) ===")
    for label in ("F4a", "F4b"):
        r = out["InnerCity1"].get(label, {})
        led = r.get("alpha_stats", {}).get("ledger", {})
        if not led:
            continue
        print(f"-- {label} --")
        for sname, lv in led.items():
            print(
                f"  {sname:22s} (n={lv['n']:3d}): a_w={lv['alpha_w_med']:.3f} reg={lv['reg_med']:+6.2f}/{lv['reg_max']:+6.2f} "
                f"W={lv['W_med']:+6.3f} | dphi_tot={lv['dphi_tot_deg']:.4f} (lid={lv['dphi_lid_proj_deg']:+.4f}, b2={lv['dphi_b2_proj_deg']:+.4f}, prp={lv['dphi_prop_proj_deg']:+.4f}) "
                f"| lid_rms={lv['dphi_lid_rms_deg']:.5f} | dth_wr={lv['dth_wr_norm_deg']:.4f}"
            )


if __name__ == "__main__":
    main()
