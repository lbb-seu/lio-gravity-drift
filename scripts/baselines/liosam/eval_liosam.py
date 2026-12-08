#!/usr/bin/env python3
"""Evaluate 6-axis open-loop LIO-SAM runs using the exact judge_blind.py / zplot.py methodology.

Host: 9950x (container lio-lab, /project).
Computes full-span and t >= 5 s (Group B) metrics: Z RMSE, XY RMSE, 100 m RPE, tilt_drift_max,
tilt_abs curve over time, and generates highway1_z.png and highway1_tilt.png.
"""
import csv
import json
import pathlib
import sys
from typing import Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "/project/scripts/blind")
import judge_blind as J  # noqa: E402

OUT_ROOT = pathlib.Path("/project/outputs/baselines/liosam")
CALIB_DIR = pathlib.Path("/project/outputs/blind/judge/calib")

SEQ_SPECS = {
    "Beltway1": {"seq": "Beltway1", "seq_id": "Beltway1", "dataset": "odyssey", "gt_cal_mode": "odyssey_dev", "group": "A"},
    "ParkingGarage1": {"seq": "ParkingGarage1", "seq_id": "ParkingGarage1", "dataset": "odyssey", "gt_cal_mode": "odyssey_dev", "group": "B"},
    "Highway1": {"seq": "Highway1", "seq_id": "Highway1", "dataset": "odyssey", "gt_cal_mode": "odyssey_final", "group": "B"},
    "InnerCity1": {"seq": "InnerCity1", "seq_id": "InnerCity1", "dataset": "odyssey", "gt_cal_mode": "odyssey_final", "group": "B"},
}


def load_gt(seq_name: str) -> dict:
    spec = SEQ_SPECS[seq_name]
    s = {"seq": spec["seq"], "seq_id": spec["seq_id"], "dataset": spec["dataset"]}
    ds = {"data_dir": "/mnt/sata/datasets/odyssey", "gt_cal_mode": spec["gt_cal_mode"]}
    ext = J.resolve_extrinsic_for_sequence(s, ds, CALIB_DIR)
    return J.load_gt_cache_generic(s, ds, ext)


def eval_trajectory(run_dir: pathlib.Path, gt: dict, is_liosam: bool = True, t_cut_s: float = 5.0) -> dict:
    tum_path = run_dir / "trajectory.tum"
    tum = np.loadtxt(tum_path)
    if tum.ndim == 1:
        tum = tum[None, :]
    est_t = tum[:, 0]
    p_est = tum[:, 1:4]
    R_est = J.quat_xyzw_to_R(tum[:, 4:8])

    ie, ig = J.associate(est_t, gt["gt_t"], max_dt=0.06)
    p_e = p_est[ie]
    R_e = R_est[ie]
    dR_cal = gt["dR_cal"]
    R_e_cal = np.einsum("nij,jk->nik", R_e, dR_cal) if dR_cal is not None else R_e
    p_g_lvl = gt["p_lvl"][ig]
    R_g_lvl = gt["R_lvl"][ig]

    t_st, g_st = (None, None)
    if is_liosam:
        R_level_est = np.eye(3, dtype=np.float64)
    else:
        t_st, g_st = J.extract_grav_traj(run_dir)
        if t_st is not None and len(g_st) > 0:
            g0 = g_st[0]
            up_init = -g0 if g0[2] < 0 else g0
            R_level_est = J.align_vec_to_z(up_init / np.linalg.norm(up_init))
        else:
            R_level_est = np.eye(3, dtype=np.float64)

    p_e_lvl = (R_level_est @ p_e.T).T
    R_e_lvl = np.einsum("ij,njk->nik", R_level_est, R_e_cal)

    R_yaw, t_yaw, _ = J.align_yaw_xyz(p_e_lvl, p_g_lvl)
    p_aligned_full = (R_yaw @ p_e_lvl.T).T + t_yaw
    err_full = p_aligned_full - p_g_lvl
    z_full = float(np.sqrt(np.mean(err_full[:, 2] ** 2)))
    xy_full = float(np.sqrt(np.mean(err_full[:, 0] ** 2 + err_full[:, 1] ** 2)))

    R_se3, t_se3 = J.umeyama_se3(p_e, p_g_lvl)
    err_se3 = (R_se3 @ p_e.T).T + t_se3 - p_g_lvl
    ate_se3 = float(np.sqrt(np.mean(np.sum(err_se3 ** 2, axis=1))))

    R_t0 = R_g_lvl[0] @ R_e_lvl[0].T
    R_al_full = np.einsum("ij,njk->nik", R_t0, R_e_lvl)
    tilt_abs_full = np.degrees(np.arccos(np.clip(np.sum(R_g_lvl[:, 2, :] * R_e_lvl[:, 2, :], axis=1), -1.0, 1.0)))
    tilt_al_full = np.degrees(np.arccos(np.clip(np.sum(R_g_lvl[:, 2, :] * R_al_full[:, 2, :], axis=1), -1.0, 1.0)))

    E, G, t_eg = J.load_eg_generic(gt, tum_path, dR_cal=dR_cal)
    rpe_full, segs_full = J.rpe_100m(E, G, delta=100.0)

    t_cut = gt["lidar_t0"] + t_cut_s
    m_a = est_t[ie] >= t_cut
    if not is_liosam and t_st is not None and len(g_st) > 0:
        idx_cut = int(np.clip(np.searchsorted(t_st, t_cut), 0, len(g_st) - 1))
        g_cut = g_st[idx_cut]
        up_cut = -g_cut if g_cut[2] < 0 else g_cut
        R_level_t5 = J.align_vec_to_z(up_cut / np.linalg.norm(up_cut))
    else:
        R_level_t5 = np.eye(3, dtype=np.float64)

    p_e_t5 = (R_level_t5 @ p_e[m_a].T).T
    p_g_t5 = p_g_lvl[m_a]
    R_yaw_t5, t_yaw_t5, _ = J.align_yaw_xyz(p_e_t5, p_g_t5)
    p_aligned_t5 = (R_yaw_t5 @ p_e_t5.T).T + t_yaw_t5
    err_t5 = p_aligned_t5 - p_g_t5
    z_t5 = float(np.sqrt(np.mean(err_t5[:, 2] ** 2)))
    xy_t5 = float(np.sqrt(np.mean(err_t5[:, 0] ** 2 + err_t5[:, 1] ** 2)))

    R_e_t5 = np.einsum("ij,njk->nik", R_level_t5, R_e_cal[m_a])
    R_g_t5 = R_g_lvl[m_a]
    R_t5 = R_g_t5[0] @ R_e_t5[0].T
    R_al_t5 = np.einsum("ij,njk->nik", R_t5, R_e_t5)
    tilt_abs_t5 = np.degrees(np.arccos(np.clip(np.sum(R_g_t5[:, 2, :] * R_e_t5[:, 2, :], axis=1), -1.0, 1.0)))
    tilt_al_t5 = np.degrees(np.arccos(np.clip(np.sum(R_g_t5[:, 2, :] * R_al_t5[:, 2, :], axis=1), -1.0, 1.0)))

    m_eg = t_eg >= t_cut
    E_s = np.linalg.inv(E[m_eg][0]) @ E[m_eg]
    G_s = np.linalg.inv(G[m_eg][0]) @ G[m_eg]
    rpe_t5, segs_t5 = J.rpe_100m(E_s, G_s, delta=100.0)

    d_km = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(p_g_lvl, axis=0), axis=1))]) / 1000.0
    t_rel = gt["gt_t"][ig] - gt["t0"]

    return {
        "metrics": {
            "n_assoc": int(len(ie)),
            "n_gt": int(len(gt["gt_t"])),
            "coverage_pct": round(100.0 * len(ie) / len(gt["gt_t"]), 2),
            "dist_km": round(float(d_km[-1]), 3),
            "se3_ate_rmse_m": round(ate_se3, 4),
            "yaw4dof_z_rmse_m": round(z_full, 4),
            "yaw4dof_xy_rmse_m": round(xy_full, 4),
            "rpe_100m_m": round(float(rpe_full), 4),
            "rpe_seg0_full_m": round(float(segs_full[0][4]), 4) if segs_full else None,
            "tilt_drift_max_deg": round(float(tilt_al_full.max()), 3),
            "tilt_abs_rms_deg": round(float(np.sqrt(np.mean(tilt_abs_full ** 2))), 3),
            "tilt_abs_max_deg": round(float(tilt_abs_full.max()), 3),
            "tilt_abs_end_deg": round(float(tilt_abs_full[-1]), 3),
            "yaw4dof_z_t5_rmse_m": round(z_t5, 4),
            "yaw4dof_xy_t5_rmse_m": round(xy_t5, 4),
            "rpe_100m_t5_m": round(float(rpe_t5), 4),
            "rpe_seg0_t5_m": round(float(segs_t5[0][4]), 4) if segs_t5 else None,
            "tilt_drift_max_t5_deg": round(float(tilt_al_t5.max()), 3),
            "tilt_abs_rms_t5_deg": round(float(np.sqrt(np.mean(tilt_abs_t5 ** 2))), 3),
            "tilt_abs_max_t5_deg": round(float(tilt_abs_t5.max()), 3),
        },
        "series": {
            "t_rel": t_rel,
            "d_km": d_km,
            "z_gt": p_g_lvl[:, 2] - p_g_lvl[0, 2],
            "z_est": p_aligned_full[:, 2] - p_g_lvl[0, 2],
            "tilt_abs_deg": tilt_abs_full,
            "tilt_al_deg": tilt_al_full,
        },
    }


def main():
    runs = [
        ("Beltway1", "LIO-SAM", OUT_ROOT / "Beltway1", True),
        ("Highway1", "LIO-SAM_rep1", OUT_ROOT / "Highway1_rep1", True),
        ("Highway1", "LIO-SAM_rep2", OUT_ROOT / "Highway1_rep2", True),
        ("InnerCity1", "LIO-SAM", OUT_ROOT / "InnerCity1", True),
        ("ParkingGarage1", "LIO-SAM", OUT_ROOT / "ParkingGarage1", True),
    ]

    gt_cache: Dict[str, dict] = {}
    results = {}
    for seq, label, rd, is_ls in runs:
        if not (rd / "trajectory.tum").exists():
            print("[WARN] Missing %s, skipping" % (rd / "trajectory.tum"))
            continue
        if seq not in gt_cache:
            gt_cache[seq] = load_gt(seq)
        ev = eval_trajectory(rd, gt_cache[seq], is_liosam=is_ls)
        meta = json.loads((rd / "run_meta.json").read_text()) if (rd / "run_meta.json").exists() else {}
        results[f"{seq}/{label}"] = {"metrics": ev["metrics"], "run_meta": meta}
        m = ev["metrics"]
        print(
            "%-14s %-13s cov=%6.2f%% | FULL: Z=%7.3f XY=%6.3f RPE=%6.4f tilt_max=%6.3f | t>=5s: Z=%7.3f XY=%6.3f RPE=%6.4f tilt_t5=%6.3f"
            % (
                seq, label, m["coverage_pct"],
                m["yaw4dof_z_rmse_m"], m["yaw4dof_xy_rmse_m"], m["rpe_100m_m"], m["tilt_drift_max_deg"],
                m["yaw4dof_z_t5_rmse_m"], m["yaw4dof_xy_t5_rmse_m"], m["rpe_100m_t5_m"], m["tilt_drift_max_t5_deg"],
            )
        )

    # Also evaluate Beltway1 baselines from outputs/ie_v2/ for direct 1-to-1 comparison
    if "Beltway1" in gt_cache:
        for bname, rd in [
            ("C0_ie_M_rep1", pathlib.Path("/project/outputs/ie_v2/C0_ie_M/rep1")),
            ("IEV2_M_rep1", pathlib.Path("/project/outputs/ie_v2/IEV2_M/rep1")),
        ]:
            if (rd / "trajectory.tum").exists():
                res = eval_trajectory(rd, gt_cache["Beltway1"], is_liosam=False)
                results[f"Beltway1/{bname}"] = {"metrics": res["metrics"]}

    if "Highway1/LIO-SAM_rep1" in results:
        gt_hw = gt_cache["Highway1"]
        hw_series = {}
        hw_metrics = {}
        for name, rd, is_ls in [
            ("C0 (FAST-LIO2)", pathlib.Path("/project/outputs/blind/Highway1/C0/rep1"), False),
            ("IE-v2", pathlib.Path("/project/outputs/blind/Highway1/IEV2/rep1"), False),
            ("LIO-SAM (rep1)", OUT_ROOT / "Highway1_rep1", True),
            ("LIO-SAM (rep2)", OUT_ROOT / "Highway1_rep2", True),
        ]:
            if (rd / "trajectory.tum").exists():
                res = eval_trajectory(rd, gt_hw, is_liosam=is_ls)
                hw_series[name] = res["series"]
                hw_metrics[name] = res["metrics"]
                results[f"Highway1/{name}"] = {"metrics": res["metrics"]}

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 5.8))
        ref_s = hw_series["LIO-SAM (rep1)"]
        styles = {
            "C0 (FAST-LIO2)": ("tab:red", "-", 1.8),
            "IE-v2": ("tab:blue", "-", 1.8),
            "LIO-SAM (rep1)": ("tab:green", "-", 1.8),
            "LIO-SAM (rep2)": ("tab:olive", "--", 1.4),
        }
        for ax in (ax1, ax2):
            ax.plot(ref_s["d_km"], ref_s["z_gt"], "k--", lw=2.0, label="GT")
            for name, s in hw_series.items():
                c, ls, lw = styles[name]
                z_rmse = hw_metrics[name]["yaw4dof_z_t5_rmse_m"]
                ax.plot(s["d_km"], s["z_est"], color=c, ls=ls, lw=lw, label=f"{name} (Z_t5={z_rmse:.2f} m)")
            ax.set_xlabel("Distance (km)")
            ax.set_ylabel("Relative Elevation Z (m)")
            ax.grid(alpha=0.3)

        ax1.set_title("Highway1 Elevation vs Distance (Full Range, 4-DoF Aligned)")
        ax1.legend(fontsize=8.5, loc="best")

        zg = ref_s["z_gt"]
        span = max(float(zg.max() - zg.min()), 10.0)
        ax2.set_ylim(float(zg.min()) - 0.5 * span, float(zg.max()) + 0.5 * span)
        ax2.set_title("Highway1 Elevation (Zoomed to GT Range)")
        ax2.legend(fontsize=8.5, loc="best")

        fig.tight_layout()
        fig.savefig(OUT_ROOT / "highway1_z.png", dpi=150)
        plt.close(fig)

        fig_t, ax_t = plt.subplots(figsize=(10, 5.2))
        for name, s in hw_series.items():
            c, ls, lw = styles[name]
            tmax = hw_metrics[name]["tilt_drift_max_t5_deg"]
            ax_t.plot(s["t_rel"], s["tilt_abs_deg"], color=c, ls=ls, lw=lw, label=f"{name} (max_t5={tmax:.2f} deg)")
        ax_t.set_xlabel("Time (s)")
        ax_t.set_ylabel("Absolute Tilt Error vs GT (deg)")
        ax_t.set_title("Highway1 Absolute Tilt Error Over Time (Gravity-Leveled)")
        ax_t.grid(alpha=0.3)
        ax_t.legend(fontsize=9, loc="best")
        fig_t.tight_layout()
        fig_t.savefig(OUT_ROOT / "highway1_tilt.png", dpi=150)
        plt.close(fig_t)

        with open(OUT_ROOT / "highway1_tilt_checkpoints.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["method", "t_s", "d_km", "tilt_abs_deg", "tilt_al_deg"])
            for name, s in hw_series.items():
                for t_ckpt in [0, 5, 60, 120, 240, 360, 480, 600, 700]:
                    idx = int(np.argmin(np.abs(s["t_rel"] - t_ckpt)))
                    w.writerow([name, round(float(s["t_rel"][idx]), 2), round(float(s["d_km"][idx]), 3), round(float(s["tilt_abs_deg"][idx]), 3), round(float(s["tilt_al_deg"][idx]), 3)])

    (OUT_ROOT / "metrics_summary.json").write_text(json.dumps(results, indent=2) + "\n")
    print("Saved metrics_summary.json and figures.")


if __name__ == "__main__":
    main()
