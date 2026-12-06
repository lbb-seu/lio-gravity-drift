#!/usr/bin/env python3
"""Stage D analysis: aggregate 60-run Step 1 matrix, generate plots, and run segment-level RPE correlation analysis.

Strictly enforces ADR-0001 dev-set allowlist (ParkingGarage1, Beltway1).
"""
import argparse
import json
import math
import pathlib
import re
import sys
from typing import Optional
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_ODYSSEY_DIR = str(pathlib.Path(__file__).resolve().parents[1] / "odyssey")
if _ODYSSEY_DIR not in sys.path:
    sys.path.insert(0, _ODYSSEY_DIR)
from eval_odyssey import load_gt_cal

from metrics_step1 import DEV_SEQS, DATA_DIR, load_eg, dist_cum, rpe_100m

CONFIG_ORDER = [
    "C0_base",
    "C1_vagbin_off",
    "C2_bacov",
    "C3_lockg",
    "C4_baclamp",
    "L000",
    "L002",
    "L005",
    "L015",
    "L050",
]
LAMBDA_MAP = {
    "L000": 0.00,
    "L002": 0.02,
    "L005": 0.05,
    "L015": 0.15,
    "L050": 0.50,
}
SEQ_ORDER = ["ParkingGarage1", "Beltway1"]
REPEATS = [1, 2, 3]

METRIC_KEYS = [
    "yaw4dof_z_rmse_m",
    "yaw4dof_xy_rmse_m",
    "tilt_abs_rms_deg",
    "tilt_abs_end_deg",
    "rpe_100m_m",
    "ape_t0_m",
    "ape_t0_xy_m",
    "ape_t0_z_m",
    "kitti_pct",
    "se3_ate_rmse_m",
    "eff_rate",
    "coverage_pct",
    "ba_end_norm",
    "ba_max_norm",
    "g_tilt_drift_max_deg",
]


def parse_eff_rate(player_log: pathlib.Path):
    if not player_log.exists():
        return None
    rates = re.findall(r"eff_rate=([0-9.]+)x", player_log.read_text(errors="ignore"))
    return float(rates[-1]) if rates else None


def check_warnings(fastlio_log: pathlib.Path):
    if not fastlio_log.exists():
        return ["missing fastlio2.log"]
    bad = []
    for line in fastlio_log.read_text(errors="ignore").splitlines():
        low = line.lower()
        if any(k in low for k in ["loop back", "drop", "error", "overflow", "lost", "nan"]):
            bad.append(line.strip())
    return bad


def pearson_r(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 3 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def rankdata(a):
    order = np.argsort(a)
    ranks = np.empty_like(order, dtype=float)
    ranks[order] = np.arange(len(a), dtype=float)
    return ranks


def spearman_r(x, y):
    return pearson_r(rankdata(x), rankdata(y))


def stats_list(vals):
    arr = np.array([v for v in vals if v is not None], dtype=float)
    if len(arr) == 0:
        return {"mean": None, "std": None, "min": None, "max": None, "n": 0}
    std = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
    return {
        "mean": round(float(np.mean(arr)), 4),
        "std": round(std, 4),
        "min": round(float(np.min(arr)), 4),
        "max": round(float(np.max(arr)), 4),
        "n": int(len(arr)),
    }


def compute_gt_kinematics(seq: str):
    """Load GT pose/velocity/accel/yaw-rate on lidar timestamps for kinematic correlation."""
    assert seq in DEV_SEQS
    seq_dir = DATA_DIR / seq
    lt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    P = np.loadtxt(seq_dir / "refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
    n = min(len(lt), len(P))
    lt = lt[:n]
    R_gt = P[:n, :, :3]
    p_gt = P[:n, :, 3]

    # World velocity & acceleration from GT poses
    v_w = np.gradient(p_gt, lt, axis=0)
    a_w = np.gradient(v_w, lt, axis=0)
    speed = np.linalg.norm(v_w, axis=1)
    # Body-frame velocity & longitudinal acceleration (x-axis = forward, or projection onto velocity)
    v_b = np.einsum("nji,nj->ni", R_gt, v_w)
    a_b = np.einsum("nji,nj->ni", R_gt, a_w)
    # Longitudinal accel along velocity direction (smoothed gently by 3-frame moving avg)
    speed_s = np.convolve(speed, np.ones(3) / 3.0, mode="same")
    a_long = np.gradient(speed_s, lt)
    a_dyn_norm = np.linalg.norm(a_w, axis=1)

    # Angular velocity from refsys IMU (navigation-grade RLG)
    ref_imu = np.loadtxt(seq_dir / "refsys/imu.txt")
    ref_t = ref_imu[:, 0] * 1e-9
    ref_gyr = ref_imu[:, 8:11]  # rad/s
    idx = np.clip(np.searchsorted(ref_t, lt), 0, len(ref_t) - 1)
    omega = ref_gyr[idx]
    yaw_rate_deg = np.degrees(np.abs(omega[:, 2]))
    omega_norm_deg = np.degrees(np.linalg.norm(omega, axis=1))
    a_lat = np.abs(speed * omega[:, 2])  # centripetal accel v * omega_z

    return {
        "t": lt,
        "speed": speed,
        "a_long": np.abs(a_long),
        "a_long_signed": a_long,
        "a_dyn_norm": a_dyn_norm,
        "a_lat": a_lat,
        "yaw_rate_deg": yaw_rate_deg,
        "omega_norm_deg": omega_norm_deg,
        "a_body_x": np.abs(a_b[:, 0]),
    }


def segment_rpe_analysis(
    out_root: pathlib.Path,
    seq: str,
    cfg_target: str,
    cfg_base: str = "C0_base",
    rep: int = 1,
    gt_cal: str = "odyssey",
    cal_path: Optional[pathlib.Path] = None,
):
    """Compute per-100m segment RPE (both non-overlapping official & sliding stride=20) vs GT kinematics."""
    kin = compute_gt_kinematics(seq)
    E_t, G_t, t_t, R_g0 = load_eg(
        seq, out_root / cfg_target / seq / f"rep{rep}" / "trajectory.tum", gt_cal=gt_cal, cal_path=cal_path
    )
    E_b, G_b, t_b, _ = load_eg(
        seq, out_root / cfg_base / seq / f"rep{rep}" / "trajectory.tum", gt_cal=gt_cal, cal_path=cal_path
    )

    # Align kinematics to associated timestamps t_t
    k_idx = np.clip(np.searchsorted(kin["t"], t_t), 0, len(kin["t"]) - 1)
    d = dist_cum(G_t)

    def eval_segments(pairs):
        rows = []
        for i, j in pairs:
            dE_t = np.linalg.inv(E_t[i]) @ E_t[j]
            dG_t = np.linalg.inv(G_t[i]) @ G_t[j]
            err_vec = (np.linalg.inv(dG_t) @ dE_t)[:3, 3]
            rpe_t = float(np.linalg.norm(err_vec))
            # Also decompose relative translation error into body-i XY vs Z
            rpe_t_xy = float(np.hypot(err_vec[0], err_vec[1]))
            rpe_t_z = float(abs(err_vec[2]))
            # Rotation error over segment (deg)
            R_rel_err = (np.linalg.inv(dG_t) @ dE_t)[:3, :3]
            rot_err_deg = float(np.degrees(np.arccos(np.clip((np.trace(R_rel_err) - 1.0) / 2.0, -1.0, 1.0))))

            # Match timestamps for baseline
            ib = int(np.argmin(np.abs(t_b - t_t[i])))
            jb = int(np.argmin(np.abs(t_b - t_t[j])))
            dE_b = np.linalg.inv(E_b[ib]) @ E_b[jb]
            dG_b = np.linalg.inv(G_b[ib]) @ G_b[jb]
            rpe_b = float(np.linalg.norm((np.linalg.inv(dG_b) @ dE_b)[:3, 3]))

            sl = k_idx[i : j + 1]
            rows.append({
                "i": int(i), "j": int(j),
                "d_start_m": round(float(d[i]), 1),
                "d_end_m": round(float(d[j]), 1),
                "rpe_target_m": round(rpe_t, 4),
                "rpe_target_xy_m": round(rpe_t_xy, 4),
                "rpe_target_z_m": round(rpe_t_z, 4),
                "rpe_rot_deg": round(rot_err_deg, 4),
                "rpe_base_m": round(rpe_b, 4),
                "rpe_delta_m": round(rpe_t - rpe_b, 4),
                "speed_mean": round(float(np.mean(kin["speed"][sl])), 3),
                "a_long_rms": round(float(np.sqrt(np.mean(kin["a_long"][sl] ** 2))), 3),
                "a_dyn_rms": round(float(np.sqrt(np.mean(kin["a_dyn_norm"][sl] ** 2))), 3),
                "a_lat_rms": round(float(np.sqrt(np.mean(kin["a_lat"][sl] ** 2))), 3),
                "yaw_rate_rms_deg": round(float(np.sqrt(np.mean(kin["yaw_rate_deg"][sl] ** 2))), 3),
            })

        corrs = {}
        for ykey in ["rpe_target_m", "rpe_delta_m", "rpe_target_z_m", "rpe_target_xy_m"]:
            yv = [r[ykey] for r in rows]
            corrs[ykey] = {}
            for xkey in ["speed_mean", "a_long_rms", "a_dyn_rms", "a_lat_rms", "yaw_rate_rms_deg"]:
                xv = [r[xkey] for r in rows]
                corrs[ykey][xkey] = {
                    "pearson_r": round(pearson_r(xv, yv), 3) if not math.isnan(pearson_r(xv, yv)) else None,
                    "spearman_rho": round(spearman_r(xv, yv), 3) if not math.isnan(spearman_r(xv, yv)) else None,
                }
        return {"n_segments": len(rows), "segments": rows, "correlations": corrs}

    # Official non-overlapping 100 m segments
    non_ov = []
    i = 0
    while True:
        j = int(np.searchsorted(d, d[i] + 100.0))
        if j >= len(d):
            break
        non_ov.append((i, j))
        i = j

    # Sliding 100 m segments (stride=20 frames ~2s) for higher statistical power
    sliding = []
    for i in range(0, len(d), 20):
        j = int(np.searchsorted(d, d[i] + 100.0))
        if j >= len(d):
            break
        sliding.append((i, j))

    return {
        "seq": seq,
        "cfg_target": cfg_target,
        "cfg_base": cfg_base,
        "rep": rep,
        "non_overlapping": eval_segments(non_ov),
        "sliding_stride20": eval_segments(sliding),
    }


def make_plots(agg, corr_data, fig_dir: pathlib.Path):
    fig_dir.mkdir(parents=True, exist_ok=True)
    lam_cfgs = ["L000", "L002", "L005", "L015", "L050"]
    lams = [LAMBDA_MAP[c] for c in lam_cfgs]
    x_pos = np.arange(len(lam_cfgs))
    x_labels = [f"{LAMBDA_MAP[c]:.2f}" for c in lam_cfgs]

    def plot_metric_vs_lambda(metric_key, ylabel, title, fname, extra_key=None, extra_label=None):
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), dpi=150)
        for ax, seq in zip(axes, SEQ_ORDER):
            means = [agg[seq][c][metric_key]["mean"] for c in lam_cfgs]
            stds = [agg[seq][c][metric_key]["std"] for c in lam_cfgs]
            ax.errorbar(x_pos, means, yerr=stds, fmt="-o", lw=2, capsize=4, label="VAG (λ sweep)", color="#1f77b4")

            if extra_key:
                m2 = [agg[seq][c][extra_key]["mean"] for c in lam_cfgs]
                s2 = [agg[seq][c][extra_key]["std"] for c in lam_cfgs]
                ax.errorbar(x_pos, m2, yerr=s2, fmt="--s", lw=1.6, capsize=4, label=extra_label, color="#ff7f0e")

            # C0_base horizontal reference band
            c0_m = agg[seq]["C0_base"][metric_key]["mean"]
            c0_s = agg[seq]["C0_base"][metric_key]["std"]
            ax.axhline(c0_m, color="#d62728", linestyle=":", lw=1.8, label=f"C0_base ({c0_m:.3f}±{c0_s:.3f})")
            ax.axhspan(c0_m - c0_s, c0_m + c0_s, color="#d62728", alpha=0.12)

            # C4_baclamp marker at x=0
            c4_m = agg[seq]["C4_baclamp"][metric_key]["mean"]
            c4_s = agg[seq]["C4_baclamp"][metric_key]["std"]
            ax.errorbar([0.08], [c4_m], yerr=[c4_s], fmt="^", markersize=7, capsize=3, color="#2ca02c",
                        label=f"C4_baclamp ({c4_m:.3f})")

            ax.set_xticks(x_pos)
            ax.set_xticklabels(x_labels)
            ax.set_xlabel("grav_weight_ratio (λ)")
            ax.set_ylabel(ylabel)
            ax.set_title(f"{seq}: {title}")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8, loc="best")
        fig.tight_layout()
        fig.savefig(fig_dir / fname)
        plt.close(fig)

    plot_metric_vs_lambda("yaw4dof_z_rmse_m", "4-DoF Z RMSE (m)", "4-DoF Z RMSE vs λ", "lambda_vs_z_rmse.png")
    plot_metric_vs_lambda("rpe_100m_m", "100 m RPE (m)", "Official 100 m RPE vs λ", "lambda_vs_rpe100m.png")
    plot_metric_vs_lambda(
        "tilt_abs_rms_deg", "Tilt Error (deg)", "Absolute Tilt vs λ", "lambda_vs_tilt.png",
        extra_key="tilt_abs_end_deg", extra_label="VAG tilt_abs_end (deg)"
    )

    # Segment RPE correlation plot (L050 vs C0_base sliding 100m segments)
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.2), dpi=150)
    kin_specs = [
        ("speed_mean", "Segment Mean Speed (m/s)"),
        ("a_long_rms", "Segment RMS |a_long| (m/s²)"),
        ("yaw_rate_rms_deg", "Segment RMS |ω_z| (deg/s)"),
    ]
    for row_i, seq in enumerate(SEQ_ORDER):
        segs = corr_data[seq]["L050"]["sliding_stride20"]["segments"]
        corrs = corr_data[seq]["L050"]["sliding_stride20"]["correlations"]["rpe_delta_m"]
        dy = [s["rpe_delta_m"] for s in segs]
        for col_i, (xkey, xlabel) in enumerate(kin_specs):
            ax = axes[row_i, col_i]
            xv = [s[xkey] for s in segs]
            ax.scatter(xv, dy, alpha=0.75, s=26, color="#1f77b4")
            ax.axhline(0.0, color="gray", linestyle="--", lw=1)
            r_p = corrs[xkey]["pearson_r"]
            r_s = corrs[xkey]["spearman_rho"]
            ax.set_xlabel(xlabel)
            if col_i == 0:
                ax.set_ylabel(f"{seq}\nΔRPE_100m (L050 - C0) [m]")
            ax.set_title(f"r={r_p}, ρ={r_s} (n={len(segs)})", fontsize=9.5)
            ax.grid(True, alpha=0.3)
    fig.suptitle("Preliminary Segment-Level Correlation: ΔRPE_100m (L050 - C0_base) vs Kinematics (sliding 100m)", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(fig_dir / "rpe_segment_correlation.png")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description="Aggregate 60-run Step 1 matrix and segment RPE correlation analysis.")
    p.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    p.add_argument("--cal-path", type=pathlib.Path, default=None)
    p.add_argument("--out-root", type=pathlib.Path, default=pathlib.Path("/project/outputs/step1"))
    p.add_argument("--eval-root", type=pathlib.Path, default=None, help="Directory holding per-run eval.json (default: --out-root)")
    p.add_argument("--official-root", type=pathlib.Path, default=None, help="Directory holding per-run official_metrics.json (default: --out-root)")
    p.add_argument("--report-dir", type=pathlib.Path, default=pathlib.Path("/project/experiments/step1-lambda-sweep"))
    p.add_argument("--no-plots", action="store_true")
    args = p.parse_args()

    gt_cal_sha256 = None
    for _seq in sorted(DEV_SEQS):
        _, gt_cal_sha256 = load_gt_cal(args.gt_cal, cal_path=args.cal_path, seq=_seq)

    out_root = args.out_root
    eval_root = args.eval_root if args.eval_root is not None else out_root
    official_root = args.official_root if args.official_root is not None else out_root
    report_dir = args.report_dir
    report_dir.mkdir(parents=True, exist_ok=True)

    raw = {}
    agg = {}
    missing = []
    warnings_found = []

    for seq in SEQ_ORDER:
        raw[seq] = {}
        agg[seq] = {}
        for cfg in CONFIG_ORDER:
            raw[seq][cfg] = []
            for rep in REPEATS:
                rdir = out_root / cfg / seq / f"rep{rep}"
                ep = eval_root / cfg / seq / f"rep{rep}" / "eval.json"
                op = official_root / cfg / seq / f"rep{rep}" / "official_metrics.json"
                if not ep.exists() or not op.exists():
                    missing.append(f"{cfg}/{seq}/rep{rep}")
                    continue
                ev = json.loads(ep.read_text())
                off = json.loads(op.read_text())
                si = ev.get("state_info", {})
                eff = parse_eff_rate(rdir / "player.log")
                warns = check_warnings(rdir / "fastlio2.log")
                if warns:
                    warnings_found.append({"run": f"{cfg}/{seq}/rep{rep}", "warnings": warns})
                rec = {
                    "rep": rep,
                    "yaw4dof_z_rmse_m": ev["yaw4dof_z_rmse_m"],
                    "yaw4dof_xy_rmse_m": ev["yaw4dof_xy_rmse_m"],
                    "tilt_abs_rms_deg": ev["tilt_abs_rms_deg"],
                    "tilt_abs_end_deg": ev["tilt_abs_end_deg"],
                    "rpe_100m_m": off["rpe_100m_m"],
                    "ape_t0_m": off["ape_t0_m"],
                    "ape_t0_xy_m": off["ape_t0_xy_m"],
                    "ape_t0_z_m": off["ape_t0_z_m"],
                    "kitti_pct": off["kitti_pct"],
                    "se3_ate_rmse_m": ev["se3_ate_rmse_m"],
                    "eff_rate": eff,
                    "coverage_pct": ev["coverage_pct"],
                    "n_assoc": ev["n_assoc"],
                    "ba_end_norm": si.get("ba_end_norm"),
                    "ba_max_norm": si.get("ba_max_norm"),
                    "g_tilt_drift_max_deg": si.get("g_tilt_drift_max_deg"),
                    "warnings_count": len(warns),
                }
                raw[seq][cfg].append(rec)
            agg[seq][cfg] = {k: stats_list([r[k] for r in raw[seq][cfg]]) for k in METRIC_KEYS}

    if missing:
        print(f"WARNING: {len(missing)} runs missing: {missing[:10]}")

    # Correlation analysis for degraded configs (L050, L015, L005, L002) vs C0_base
    corr_data = {}
    for seq in SEQ_ORDER:
        corr_data[seq] = {}
        for cfg in ["L002", "L005", "L015", "L050"]:
            if (out_root / cfg / seq / "rep1/trajectory.tum").exists() and (out_root / "C0_base" / seq / "rep1/trajectory.tum").exists():
                corr_data[seq][cfg] = segment_rpe_analysis(
                    out_root, seq, cfg, "C0_base", rep=1, gt_cal=args.gt_cal, cal_path=args.cal_path
                )

    if not missing and not args.no_plots:
        make_plots(agg, corr_data, report_dir / "figures")

    summary = {
        "dev_seqs": SEQ_ORDER,
        "configs": CONFIG_ORDER,
        "repeats": len(REPEATS),
        "std_ddof": 1,
        "gt_cal": args.gt_cal,
        "gt_cal_sha256": gt_cal_sha256,
        "missing_runs": missing,
        "warnings_found": warnings_found,
        "aggregated": agg,
        "raw_runs": raw,
        "segment_rpe_correlation": corr_data,
    }
    (report_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("Wrote {} (missing={}, warnings={})".format(report_dir / "summary.json", len(missing), len(warnings_found)))

    # Print compact console table for verification
    for seq in SEQ_ORDER:
        print()
        print("=== " + seq + " (mean +- std, n=3) ===")
        cols = ["Config", "4DoF-Z", "4DoF-XY", "TiltRMS", "TiltEnd", "RPE100", "APE_t0", "APE_XY", "APE_Z", "KITTI%", "eff", "cov%"]
        print("{:14s} ".format(cols[0]) + " ".join("{:>13s}".format(c) for c in cols[1:10]) + " {:>7s} {:>7s}".format(cols[10], cols[11]))
        for cfg in CONFIG_ORDER:
            a = agg[seq][cfg]
            def fmt(k, d=3):
                s = a[k]
                if s["mean"] is None:
                    return "N/A"
                return "{:.{d}f}+/-{:.{d}f}".format(s["mean"], s["std"], d=d)
            vals = [
                fmt("yaw4dof_z_rmse_m"), fmt("yaw4dof_xy_rmse_m"),
                fmt("tilt_abs_rms_deg", 2), fmt("tilt_abs_end_deg", 2),
                fmt("rpe_100m_m"), fmt("ape_t0_m"),
                fmt("ape_t0_xy_m"), fmt("ape_t0_z_m"),
                fmt("kitti_pct", 3),
            ]
            eff_m = a["eff_rate"]["mean"] or 0.0
            cov_m = a["coverage_pct"]["mean"] or 0.0
            print("{:14s} ".format(cfg) + " ".join("{:>13s}".format(v) for v in vals) + " {:7.2f} {:7.1f}".format(eff_m, cov_m))


if __name__ == "__main__":
    main()
