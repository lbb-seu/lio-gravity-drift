#!/usr/bin/env python3
"""Sanity check for --gt-cal {none, odyssey} across eval_odyssey and official metrics.

Constructs a synthetic estimator trajectory by right-multiplying Beltway1 GT poses
by dR_cal^{-1} (translation unchanged):
  - In 'odyssey' mode: RPE, APE, KITTI%, tilt_abs, tilt_drift, RPY drift, t0_z must be ~0.
  - In 'none' mode: reproduces ~0.49 m/100 m vertical RPE (matching step1_rpe_cal.json).
"""
import argparse
import json
import pathlib
import sys
import tempfile
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts/odyssey"))
sys.path.insert(0, str(REPO_ROOT / "scripts/step1"))
sys.path.insert(0, str(REPO_ROOT / "scripts/rko"))

import eval_odyssey as eo
import official_metrics_ref as om_ref
import official_metrics as om_rko


def R_to_quat_xyzw(R: np.ndarray) -> np.ndarray:
    """Convert (..., 3, 3) rotation matrices to (..., 4) xyzw unit quaternions."""
    orig_shape = R.shape[:-2]
    Rm = R.reshape(-1, 3, 3)
    out = np.zeros((len(Rm), 4), dtype=np.float64)
    for i, m in enumerate(Rm):
        tr = m[0, 0] + m[1, 1] + m[2, 2]
        if tr > 0.0:
            s = np.sqrt(tr + 1.0) * 2.0
            w = 0.25 * s
            x = (m[2, 1] - m[1, 2]) / s
            y = (m[0, 2] - m[2, 0]) / s
            z = (m[1, 0] - m[0, 1]) / s
        elif m[0, 0] > m[1, 1] and m[0, 0] > m[2, 2]:
            s = np.sqrt(1.0 + m[0, 0] - m[1, 1] - m[2, 2]) * 2.0
            w = (m[2, 1] - m[1, 2]) / s
            x = 0.25 * s
            y = (m[0, 1] + m[1, 0]) / s
            z = (m[0, 2] + m[2, 0]) / s
        elif m[1, 1] > m[2, 2]:
            s = np.sqrt(1.0 + m[1, 1] - m[0, 0] - m[2, 2]) * 2.0
            w = (m[0, 2] - m[2, 0]) / s
            x = (m[0, 1] + m[1, 0]) / s
            y = 0.25 * s
            z = (m[1, 2] + m[2, 1]) / s
        else:
            s = np.sqrt(1.0 + m[2, 2] - m[0, 0] - m[1, 1]) * 2.0
            w = (m[1, 0] - m[0, 1]) / s
            x = (m[0, 2] + m[2, 0]) / s
            y = (m[1, 2] + m[2, 1]) / s
            z = 0.25 * s
        q = np.array([x, y, z, w], dtype=np.float64)
        out[i] = q / np.linalg.norm(q)
    return out.reshape(orig_shape + (4,))


def write_tum(path: pathlib.Path, ts: np.ndarray, p: np.ndarray, R: np.ndarray) -> None:
    q = R_to_quat_xyzw(R)
    data = np.column_stack([ts, p, q])
    np.savetxt(path, data, fmt="%.9f %.9f %.9f %.9f %.12f %.12f %.12f %.12f")


def rpe_decomposed(E: np.ndarray, G: np.ndarray, delta: float = 100.0):
    d = om_ref.dist(G)
    i = 0
    all_e, horiz_e, vert_e = [], [], []
    while True:
        j = int(np.searchsorted(d, d[i] + delta))
        if j >= len(d):
            break
        dE = np.linalg.inv(E[i]) @ E[j]
        dG = np.linalg.inv(G[i]) @ G[j]
        v = (np.linalg.inv(dG) @ dE)[:3, 3]
        all_e.append(float(np.linalg.norm(v)))
        horiz_e.append(float(np.hypot(v[0], v[1])))
        vert_e.append(float(abs(v[2])))
        i = j
    return {
        "n_segs": len(all_e),
        "rpe_rmse_m": float(np.sqrt(np.mean(np.square(all_e)))),
        "horiz_rmse_m": float(np.sqrt(np.mean(np.square(horiz_e)))),
        "vert_rmse_m": float(np.sqrt(np.mean(np.square(vert_e)))),
    }


def main():
    ap = argparse.ArgumentParser(description="Sanity check for Odyssey GT extrinsic calibration.")
    ap.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    ap.add_argument("--seq", default="Beltway1", choices=["Beltway1", "ParkingGarage1"])
    ap.add_argument("--out-json", type=pathlib.Path, default=None)
    args = ap.parse_args()

    seq_dir = args.data_dir / args.seq
    dR_cal, cal_sha = eo.load_gt_cal("odyssey", seq=args.seq)
    ts, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, _ = eo.load_gt_leveled(seq_dir)
    n = min(len(ts), len(p_gt))
    ts, p_gt, R_gt = ts[:n], p_gt[:n], R_gt[:n]
    p_gt_lvl, R_gt_lvl = p_gt_lvl[:n], R_gt_lvl[:n]

    # Synthetic perfect estimator in frame L: R_est_L = R_gt @ dR_cal^{-1}, p_est = p_gt
    R_est_raw = np.einsum("nij,jk->nik", R_gt, dR_cal.T)
    R_est_lvl = np.einsum("nij,jk->nik", R_gt_lvl, dR_cal.T)

    results = {"seq": args.seq, "gt_cal_sha256": cal_sha}

    with tempfile.TemporaryDirectory(prefix="test_gt_cal_") as td:
        tdir = pathlib.Path(td)
        run_raw = tdir / "raw"
        run_lvl = tdir / "lvl"
        run_raw.mkdir()
        run_lvl.mkdir()
        write_tum(run_raw / "trajectory.tum", ts, p_gt, R_est_raw)
        write_tum(run_lvl / "trajectory.tum", ts, p_gt_lvl, R_est_lvl)

        for mode in ("odyssey", "none"):
            # 1. eval_odyssey on raw GT (kiss-icp path: R_level_est = R_g_lvl[0] @ R_e_cal[0].T)
            ev_kiss = eo.eval_run(
                seq_dir, run_raw, "kiss-icp", gt_cal=mode, out_json=run_raw / f"eval_{mode}.json"
            )
            # 2. eval_odyssey on leveled GT (dlio path: R_level_est = I, tests tilt_abs directly)
            ev_dlio = eo.eval_run(
                seq_dir, run_lvl, "dlio", gt_cal=mode, out_json=run_lvl / f"eval_{mode}.json"
            )
            # 3. official_metrics_ref
            E_ref, G_ref = om_ref.load(args.seq, run_raw / "trajectory.tum", gt_cal=mode)
            rpe_ref = float(om_ref.rpe(E_ref, G_ref))
            ape_ref = float(om_ref.ape(E_ref, G_ref))
            kitti_ref = float(om_ref.kitti(E_ref, G_ref))
            decomp = rpe_decomposed(E_ref, G_ref)

            # 4. rko/official_metrics
            E_rko, G_rko, _, _ = om_rko.load(
                args.seq, run_raw / "trajectory.tum", args.data_dir, eo.DEFAULT_GT_FALLBACK_DIR, gt_cal=mode
            )
            rpe_rko = float(om_rko.rpe(E_rko, G_rko))
            ape_rko = float(om_rko.ape(E_rko, G_rko))
            kitti_rko = float(om_rko.kitti(E_rko, G_rko))

            results[mode] = {
                "eval_kiss": {
                    k: ev_kiss[k] for k in (
                        "yaw4dof_xy_rmse_m", "yaw4dof_z_rmse_m", "t0_z_rmse_m", "t0_z_end_err_m",
                        "tilt_abs_rms_deg", "tilt_abs_end_deg",
                        "tilt_drift_rms_deg", "tilt_drift_max_deg", "tilt_drift_end_deg",
                        "roll_drift_end_deg", "pitch_drift_end_deg", "yaw_drift_end_deg",
                        "gt_cal", "gt_cal_sha256",
                    )
                },
                "eval_dlio_leveled": {
                    k: ev_dlio[k] for k in (
                        "yaw4dof_xy_rmse_m", "yaw4dof_z_rmse_m", "t0_z_rmse_m", "t0_z_end_err_m",
                        "tilt_abs_rms_deg", "tilt_abs_end_deg",
                        "tilt_drift_rms_deg", "tilt_drift_max_deg", "tilt_drift_end_deg",
                        "roll_drift_end_deg", "pitch_drift_end_deg", "yaw_drift_end_deg",
                        "gt_cal", "gt_cal_sha256",
                    )
                },
                "official_ref": {
                    "ape_t0_m": round(ape_ref, 6),
                    "rpe_100m_m": round(rpe_ref, 6),
                    "kitti_pct": round(kitti_ref, 6),
                    "rpe_decomp": {k: round(v, 6) if isinstance(v, float) else v for k, v in decomp.items()},
                },
                "official_rko": {
                    "ape_t0_m": round(ape_rko, 6),
                    "rpe_100m_m": round(rpe_rko, 6),
                    "kitti_pct": round(kitti_rko, 6),
                },
            }

    # Assertions
    od = results["odyssey"]
    no = results["none"]

    assert od["official_ref"]["rpe_100m_m"] < 1e-6, f"odyssey RPE not ~0: {od['official_ref']}"
    assert od["official_ref"]["ape_t0_m"] < 1e-6, f"odyssey APE not ~0: {od['official_ref']}"
    assert od["official_ref"]["kitti_pct"] < 1e-6, f"odyssey KITTI not ~0: {od['official_ref']}"
    assert od["official_rko"]["rpe_100m_m"] < 1e-6, f"rko odyssey RPE not ~0: {od['official_rko']}"
    for label in ("eval_kiss", "eval_dlio_leveled"):
        for k in (
            "yaw4dof_xy_rmse_m", "yaw4dof_z_rmse_m", "t0_z_rmse_m", "t0_z_end_err_m",
            "tilt_abs_rms_deg", "tilt_abs_end_deg",
            "tilt_drift_rms_deg", "tilt_drift_max_deg", "tilt_drift_end_deg",
            "roll_drift_end_deg", "pitch_drift_end_deg", "yaw_drift_end_deg",
        ):
            assert abs(od[label][k]) < 1e-3, f"odyssey {label}.{k} = {od[label][k]} not ~0"

    if args.seq == "Beltway1":
        vert_none = no["official_ref"]["rpe_decomp"]["vert_rmse_m"]
        assert 0.45 <= vert_none <= 0.55, f"none mode vert RPE {vert_none} not ~0.49 m/100m"
        assert no["eval_dlio_leveled"]["tilt_abs_rms_deg"] > 0.25, "none mode tilt_abs should be > 0.25 deg"
        assert no["eval_dlio_leveled"]["tilt_drift_max_deg"] > 0.5, "none mode tilt_drift_max should be > 0.5 deg"

    results["passed"] = True
    txt = json.dumps(results, indent=2) + "\n"
    if args.out_json is not None:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(txt)
    print(txt)


if __name__ == "__main__":
    main()
