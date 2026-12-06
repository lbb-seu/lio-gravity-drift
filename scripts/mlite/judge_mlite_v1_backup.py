#!/usr/bin/env python3
"""M-lite pre-registered criteria judge & baseline/VAG comparison script.

Host: 9950x (container lio-lab, /project).
Strictly enforces dev-set allowlist (Beltway1, ParkingGarage1) and --gt-cal odyssey.
Reuses official evaluation & stability proxy implementations without redefining them:
  - /project/scripts/odyssey/eval_odyssey.py (eval_run, load_gt_cal, load_gt_leveled,
    quat_xyzw_to_R, associate, load_states_csv_safe, align_vec_to_z)
  - /project/scripts/step1/metrics_step1.py (load_eg, ape_decomp, rpe_100m, kitti_pct)
  - /project/scripts/analysis/e1_window_analysis.py (load_states_clean, single_fft_psd)
  - Formulas for mean|drot| and eff_feat from /project/scripts/analysis/rot_update_spectrum.py
"""
import argparse
import json
import math
import pathlib
import sys
import tempfile
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

# Ensure we import the frozen --gt-cal odyssey scripts from /project/scripts
PROJECT_ROOT = pathlib.Path("/project")
for sub in ("scripts/odyssey", "scripts/step1", "scripts/analysis"):
    p = str(PROJECT_ROOT / sub)
    if p not in sys.path:
        sys.path.insert(0, p)

import eval_odyssey as eo
import metrics_step1 as ms1
import e1_window_analysis as e1w

DEV_SEQS = ("Beltway1", "ParkingGarage1")
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
STEP1_DIR = PROJECT_ROOT / "outputs/step1"
DEFAULT_MLITE_DIR = PROJECT_ROOT / "outputs/mlite"

BASELINE_MAP = {
    "C0": STEP1_DIR / "C0_base",
    "L015": STEP1_DIR / "L015",
    "L050": STEP1_DIR / "L050",
}


def compute_proxy_metrics(run_dir: pathlib.Path) -> Dict[str, Any]:
    """Compute the 3 stability proxy metrics reusing e1_window_analysis & rot_update_spectrum definitions."""
    st = e1w.load_states_clean(run_dir)
    dt = float(np.median(np.diff(st[:, 1])))

    band_shares = {}
    peak_freqs = {}
    for j, axis_name in ((0, "roll"), (1, "pitch"), (2, "yaw")):
        x = np.degrees(st[:, 107 + j])
        f, F = e1w.single_fft_psd(x, dt)
        tot = f > 0.05
        band = (f >= 1.5) & (f <= 3.0)
        band_shares[axis_name] = float(F[band].sum() / F[tot].sum() * 100.0)
        peak_freqs[axis_name] = float(f[tot][int(np.argmax(F[tot]))])

    # Exact formulas from scripts/analysis/rot_update_spectrum.py
    drot_deg = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
    dp_upd_m = np.linalg.norm(st[:, 35:38] - st[:, 9:12], axis=1)
    eff_feat = st[:, 7]

    return {
        "n_states_clean": int(len(st)),
        "dt_s": round(dt, 6),
        "band_2hz_roll_pct": round(band_shares["roll"], 4),
        "band_2hz_pitch_pct": round(band_shares["pitch"], 4),
        "band_2hz_yaw_pct": round(band_shares["yaw"], 4),
        "band_2hz_rp_mean_pct": round(0.5 * (band_shares["roll"] + band_shares["pitch"]), 4),
        "peak_hz_roll": round(peak_freqs["roll"], 4),
        "peak_hz_pitch": round(peak_freqs["pitch"], 4),
        "mean_drot_deg": round(float(drot_deg.mean()), 6),
        "max_drot_deg": round(float(drot_deg.max()), 6),
        "mean_dp_upd_m": round(float(dp_upd_m.mean()), 6),
        "eff_feat_mean": round(float(eff_feat.mean()), 2),
    }


def compute_half_distance_tilt_drift(
    seq_dir: pathlib.Path,
    run_dir: pathlib.Path,
    gt_cal: str = "odyssey",
) -> Dict[str, Any]:
    """Compute M3 second-half vs first-half max |tilt_drift| split by cumulative GT distance.

    Reuses eval_odyssey.py exact tilt_drift (tilt_err_deg) definition.
    """
    dR_cal, _ = eo.load_gt_cal(gt_cal, seq=seq_dir.name)
    gt_t, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, _ = eo.load_gt_leveled(seq_dir)

    tum = np.loadtxt(run_dir / "trajectory.tum")
    if tum.ndim == 1:
        tum = tum[None, :]
    est_t = tum[:, 0]
    R_est = eo.quat_xyzw_to_R(tum[:, 4:8])
    ie, ig = eo.associate(est_t, gt_t, max_dt=0.06)

    R_e = R_est[ie]
    R_e_cal = np.einsum("nij,jk->nik", R_e, dR_cal) if dR_cal is not None else R_e
    p_g_lvl = p_gt_lvl[ig]
    R_g_lvl = R_gt_lvl[ig]

    # Same R_level_est logic as eval_odyssey.eval_run for fastlio2
    R_level_est = R_level_gt
    if (run_dir / "states.csv").exists():
        st = eo.load_states_csv_safe(run_dir / "states.csv")
        g_col = None
        if st is not None:
            g_cols = []
            for c in range(0, st.shape[1] - 2):
                blk = st[: min(20, len(st)), c : c + 3]
                norms = np.linalg.norm(blk, axis=1)
                if np.all((norms > 9.0) & (norms < 10.6)) and np.all(np.abs(blk[:, 2]) > 8.5):
                    g_cols.append(c)
            if g_cols:
                g_col = g_cols[-1]
        if g_col is not None:
            g0 = st[0, g_col : g_col + 3]
            up_init = -g0 if g0[2] < 0 else g0
            R_level_est = eo.align_vec_to_z(up_init)

    R_e_lvl = np.einsum("ij,njk->nik", R_level_est, R_e_cal)
    R_t0 = R_g_lvl[0] @ R_e_lvl[0].T
    R_e_aligned = np.einsum("ij,njk->nik", R_t0, R_e_lvl)

    gb_gt = R_g_lvl[:, 2, :]
    gb_est_drift = R_e_aligned[:, 2, :]
    tilt_err_deg = np.degrees(np.arccos(np.clip(np.sum(gb_gt * gb_est_drift, axis=1), -1.0, 1.0)))

    s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p_g_lvl, axis=0), axis=1))]
    s_total = float(s[-1])
    s_mid = 0.5 * s_total
    m1 = s <= s_mid
    m2 = s > s_mid
    h1_max = float(tilt_err_deg[m1].max()) if np.any(m1) else float("nan")
    h2_max = float(tilt_err_deg[m2].max()) if np.any(m2) else float("nan")
    ratio = float(h2_max / h1_max) if (h1_max > 1e-12 and math.isfinite(h2_max)) else float("inf")
    return {
        "dist_mid_m": round(s_mid, 2),
        "tilt_drift_h1_max_deg": round(h1_max, 4),
        "tilt_drift_h2_max_deg": round(h2_max, 4),
        "tilt_drift_h2_over_h1": round(ratio, 4),
    }


def eval_single_run(seq: str, run_dir: pathlib.Path, gt_cal: str = "odyssey") -> Dict[str, Any]:
    """Evaluate one FAST-LIO2 run directory without mutating run_dir."""
    if seq not in DEV_SEQS:
        raise ValueError(f"ADR-0001 violation: {seq!r} not in dev set {DEV_SEQS}")
    seq_dir = DATA_DIR / seq
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_eval = pathlib.Path(tmpdir) / "eval.json"
        ev = eo.eval_run(
            seq_dir=seq_dir,
            run_dir=run_dir,
            algo="fastlio2",
            gt_cal=gt_cal,
            out_json=tmp_eval,
        )

    E, G, _, R_g0_lvl = ms1.load_eg(seq, run_dir / "trajectory.tum", data_dir=DATA_DIR, gt_cal=gt_cal)
    ap = ms1.ape_decomp(E, G, R_g0_lvl)
    rpe100, segs100 = ms1.rpe_100m(E, G, delta=100.0)
    rpe200, segs200 = ms1.rpe_100m(E, G, delta=200.0)
    kitti = ms1.kitti_pct(E, G)

    proxy = compute_proxy_metrics(run_dir)
    half_tilt = compute_half_distance_tilt_drift(seq_dir, run_dir, gt_cal=gt_cal)

    return {
        "run_dir": str(run_dir),
        "seq": seq,
        "gt_cal": ev["gt_cal"],
        "gt_cal_sha256": ev["gt_cal_sha256"],
        "coverage_pct": ev["coverage_pct"],
        "dist_3d_m": ev["dist_3d_m"],
        "yaw4dof_z_rmse_m": ev["yaw4dof_z_rmse_m"],
        "yaw4dof_xy_rmse_m": ev["yaw4dof_xy_rmse_m"],
        "se3_ate_rmse_m": ev["se3_ate_rmse_m"],
        "ape_t0_m": ap["ape_t0_m"],
        "ape_t0_xy_m": ap["ape_t0_xy_m"],
        "ape_t0_z_m": ap["ape_t0_z_m"],
        "rpe_100m_m": round(float(rpe100), 4),
        "rpe_100m_n_segs": len(segs100),
        "rpe_200m_m": round(float(rpe200), 4),
        "rpe_200m_n_segs": len(segs200),
        "kitti_pct": round(float(kitti), 4),
        "tilt_abs_rms_deg": ev["tilt_abs_rms_deg"],
        "tilt_drift_rms_deg": ev["tilt_drift_rms_deg"],
        "tilt_drift_max_deg": ev["tilt_drift_max_deg"],
        "tilt_drift_end_deg": ev["tilt_drift_end_deg"],
        **half_tilt,
        **proxy,
    }


AGG_KEYS = (
    "yaw4dof_z_rmse_m",
    "yaw4dof_xy_rmse_m",
    "se3_ate_rmse_m",
    "ape_t0_m",
    "rpe_100m_m",
    "rpe_200m_m",
    "kitti_pct",
    "tilt_abs_rms_deg",
    "tilt_drift_rms_deg",
    "tilt_drift_max_deg",
    "tilt_drift_end_deg",
    "tilt_drift_h1_max_deg",
    "tilt_drift_h2_max_deg",
    "tilt_drift_h2_over_h1",
    "band_2hz_roll_pct",
    "band_2hz_pitch_pct",
    "band_2hz_rp_mean_pct",
    "mean_drot_deg",
    "max_drot_deg",
    "mean_dp_upd_m",
    "eff_feat_mean",
)


def aggregate_runs(runs: List[Dict[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"n_reps": len(runs), "reps": runs, "summary": {}}
    for k in AGG_KEYS:
        vals = [float(r[k]) for r in runs if r.get(k) is not None and math.isfinite(float(r[k]))]
        if vals:
            mean_v = float(np.mean(vals))
            std_v = float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0
            out["summary"][k] = {"mean": round(mean_v, 6), "std": round(std_v, 6)}
    if "tilt_drift_h1_max_deg" in out["summary"] and "tilt_drift_h2_max_deg" in out["summary"]:
        h1_m = out["summary"]["tilt_drift_h1_max_deg"]["mean"]
        h2_m = out["summary"]["tilt_drift_h2_max_deg"]["mean"]
        out["summary"]["tilt_drift_h2_over_h1_of_means"] = {
            "mean": round(h2_m / h1_m, 4) if h1_m > 1e-12 else float("inf"),
            "std": 0.0,
        }
    return out


def find_rep_dirs(seq_parent: pathlib.Path) -> List[pathlib.Path]:
    """Discover rep* subdirectories (or seq_parent itself if trajectory.tum is directly inside)."""
    if not seq_parent.exists():
        return []
    if (seq_parent / "trajectory.tum").exists() and (seq_parent / "states.csv").exists():
        return [seq_parent]
    reps = sorted(
        [
            d
            for d in seq_parent.iterdir()
            if d.is_dir() and (d / "trajectory.tum").exists() and (d / "states.csv").exists()
        ],
        key=lambda p: p.name,
    )
    return reps


def eval_config_dir(cfg_dir: pathlib.Path, gt_cal: str = "odyssey") -> Dict[str, Any]:
    res = {}
    for seq in DEV_SEQS:
        reps = find_rep_dirs(cfg_dir / seq)
        if not reps:
            continue
        run_results = [eval_single_run(seq, rd, gt_cal=gt_cal) for rd in reps]
        res[seq] = aggregate_runs(run_results)
    return res


def compute_baselines(gt_cal: str = "odyssey") -> Dict[str, Any]:
    out = {
        "host": "9950x",
        "gt_cal": gt_cal,
        "reused_functions": {
            "eval_odyssey": "scripts/odyssey/eval_odyssey.py:eval_run",
            "official_metrics": "scripts/step1/metrics_step1.py:load_eg,ape_decomp,rpe_100m,kitti_pct",
            "proxy_band_2hz": (
                "scripts/analysis/e1_window_analysis.py:load_states_clean,single_fft_psd "
                "(1.5-3.0 Hz / >0.05 Hz, matching rot_update_spectrum.py)"
            ),
            "proxy_mean_drot": "scripts/analysis/rot_update_spectrum.py (mean deg norm of states.csv cols 107:110)",
            "proxy_eff_feat": "scripts/analysis/rot_update_spectrum.py (mean of states.csv col 7)",
        },
        "configs": {},
    }
    for name, cfg_dir in BASELINE_MAP.items():
        out["configs"][name] = eval_config_dir(cfg_dir, gt_cal=gt_cal)
    return out


def discover_mlite_configs(
    mlite_root: pathlib.Path,
) -> Tuple[Optional[Tuple[str, pathlib.Path]], List[Tuple[str, pathlib.Path]]]:
    """Discover LV and ML(L0) config directories under mlite_root."""
    lv_cfg = None
    ml_cfgs: List[Tuple[str, pathlib.Path]] = []
    if not mlite_root.exists():
        return lv_cfg, ml_cfgs
    for d in sorted(mlite_root.iterdir(), key=lambda p: p.name):
        if not d.is_dir():
            continue
        if d.name.startswith("_"):
            continue
        if not any(find_rep_dirs(d / seq) for seq in DEV_SEQS):
            continue
        low = d.name.lower()
        if low in ("lv", "lv_base", "startup_level") or low.startswith("lv_"):
            lv_cfg = (d.name, d)
        elif low.startswith("ml"):
            ml_cfgs.append((d.name, d))
    return lv_cfg, ml_cfgs


def judge_ml_candidate(
    name: str,
    ml_bw: Dict[str, Any],
    c0_bw: Dict[str, Any],
    lv_bw: Optional[Dict[str, Any]],
) -> Dict[str, Any]:
    s_ml = ml_bw["summary"]
    s_c0 = c0_bw["summary"]

    # M1: 4-DoF Z RMSE <= 0.5 * C0
    z_ml = s_ml["yaw4dof_z_rmse_m"]["mean"]
    z_c0 = s_c0["yaw4dof_z_rmse_m"]["mean"]
    m1_ratio = z_ml / z_c0
    m1_pass = bool(z_ml <= 0.5 * z_c0)

    # M2: 100m RPE <= 1.05 * C0 AND 4-DoF XY <= 1.10 * C0
    rpe_ml = s_ml["rpe_100m_m"]["mean"]
    rpe_c0 = s_c0["rpe_100m_m"]["mean"]
    xy_ml = s_ml["yaw4dof_xy_rmse_m"]["mean"]
    xy_c0 = s_c0["yaw4dof_xy_rmse_m"]["mean"]
    m2_rpe_ratio = rpe_ml / rpe_c0
    m2_xy_ratio = xy_ml / xy_c0
    m2_pass = bool((rpe_ml <= 1.05 * rpe_c0) and (xy_ml <= 1.10 * xy_c0))

    # M3: half-distance tilt_drift ratio <= 1.5 AND 3 proxy metrics <= 1.2x degradation vs C0
    h2_h1_of_means = s_ml["tilt_drift_h2_over_h1_of_means"]["mean"]
    h2_h1_mean_rep = s_ml["tilt_drift_h2_over_h1"]["mean"]
    m3_tilt_pass = bool(h2_h1_of_means <= 1.5)

    b2_r_ratio = s_ml["band_2hz_roll_pct"]["mean"] / s_c0["band_2hz_roll_pct"]["mean"]
    b2_p_ratio = s_ml["band_2hz_pitch_pct"]["mean"] / s_c0["band_2hz_pitch_pct"]["mean"]
    drot_ratio = s_ml["mean_drot_deg"]["mean"] / s_c0["mean_drot_deg"]["mean"]
    # For eff_feat, lower is worse (degradation = C0 / ML). Check C0/ML <= 1.2 (i.e. ML >= C0/1.2).
    eff_ml_over_c0 = s_ml["eff_feat_mean"]["mean"] / s_c0["eff_feat_mean"]["mean"]
    eff_c0_over_ml = s_c0["eff_feat_mean"]["mean"] / s_ml["eff_feat_mean"]["mean"]

    m3_b2_pass = bool((b2_r_ratio <= 1.2) and (b2_p_ratio <= 1.2))
    m3_drot_pass = bool(drot_ratio <= 1.2)
    m3_eff_pass = bool(eff_c0_over_ml <= 1.2)
    m3_pass = bool(m3_tilt_pass and m3_b2_pass and m3_drot_pass and m3_eff_pass)

    # M4: ML Z <= 0.70 * LV Z (at least 30% further reduction beyond startup leveling)
    if lv_bw is not None:
        z_lv = lv_bw["summary"]["yaw4dof_z_rmse_m"]["mean"]
        z_red_pct = (1.0 - z_ml / z_lv) * 100.0
        m4_pass: Optional[bool] = bool(z_ml <= 0.70 * z_lv)
        m4_note = "PASS" if m4_pass else "收益主要来自调平"
        m4_dict = {
            "status": "PASS" if m4_pass else "FAIL",
            "pass": m4_pass,
            "ml_z_m": round(z_ml, 4),
            "lv_z_m": round(z_lv, 4),
            "reduction_vs_lv_pct": round(z_red_pct, 2),
            "threshold_pct": 30.0,
            "note": m4_note,
        }
    else:
        m4_pass = None
        m4_dict = {
            "status": "PENDING_LV",
            "pass": None,
            "ml_z_m": round(z_ml, 4),
            "lv_z_m": None,
            "reduction_vs_lv_pct": None,
            "threshold_pct": 30.0,
            "note": "LV run not yet present",
        }

    all_pass = bool(m1_pass and m2_pass and m3_pass and (m4_pass is True))
    return {
        "name": name,
        "n_reps": ml_bw["n_reps"],
        "M1": {
            "status": "PASS" if m1_pass else "FAIL",
            "pass": m1_pass,
            "ml_z_m": round(z_ml, 4),
            "c0_z_m": round(z_c0, 4),
            "ratio_ml_over_c0": round(m1_ratio, 4),
            "threshold": 0.5,
        },
        "M2": {
            "status": "PASS" if m2_pass else "FAIL",
            "pass": m2_pass,
            "ml_rpe100_m": round(rpe_ml, 4),
            "c0_rpe100_m": round(rpe_c0, 4),
            "rpe100_ratio": round(m2_rpe_ratio, 4),
            "rpe100_threshold": 1.05,
            "ml_xy_m": round(xy_ml, 4),
            "c0_xy_m": round(xy_c0, 4),
            "xy_ratio": round(m2_xy_ratio, 4),
            "xy_threshold": 1.10,
        },
        "M3": {
            "status": "PASS" if m3_pass else "FAIL",
            "pass": m3_pass,
            "tilt_h2_over_h1_of_means": round(h2_h1_of_means, 4),
            "tilt_h2_over_h1_rep_mean": round(h2_h1_mean_rep, 4),
            "tilt_ratio_threshold": 1.5,
            "tilt_pass": m3_tilt_pass,
            "band_2hz_roll_ratio": round(b2_r_ratio, 4),
            "band_2hz_pitch_ratio": round(b2_p_ratio, 4),
            "band_2hz_pass": m3_b2_pass,
            "mean_drot_ratio": round(drot_ratio, 4),
            "mean_drot_pass": m3_drot_pass,
            "eff_feat_ml_over_c0": round(eff_ml_over_c0, 4),
            "eff_feat_c0_over_ml": round(eff_c0_over_ml, 4),
            "eff_feat_pass": m3_eff_pass,
            "eff_feat_direction_note": "higher eff_feat is better; checked C0/ML <= 1.2 (i.e. drop <= 16.7%)",
            "proxy_threshold": 1.2,
        },
        "M4": m4_dict,
        "m2_m3_pass": bool(m2_pass and m3_pass),
        "all_pass": all_pass,
    }


VAG_CMP_METRICS = (
    ("yaw4dof_z_rmse_m", "4-DoF Z (m)", "lower"),
    ("yaw4dof_xy_rmse_m", "4-DoF XY (m)", "lower"),
    ("se3_ate_rmse_m", "SE3 ATE (m)", "lower"),
    ("ape_t0_m", "Official APE t0 (m)", "lower"),
    ("rpe_100m_m", "100m RPE (m)", "lower"),
    ("rpe_200m_m", "200m RPE (m)", "lower"),
    ("tilt_drift_rms_deg", "tilt_drift RMS (deg)", "lower"),
    ("band_2hz_roll_pct", "2Hz band roll (%)", "lower"),
    ("band_2hz_pitch_pct", "2Hz band pitch (%)", "lower"),
    ("mean_drot_deg", "mean|drot| (deg)", "lower"),
    ("eff_feat_mean", "eff_feat", "higher"),
)


def paired_diff_stats(ml_reps: List[Dict[str, Any]], vag_reps: List[Dict[str, Any]], key: str) -> Dict[str, Any]:
    ml_vals = [float(r[key]) for r in ml_reps]
    vag_vals = [float(r[key]) for r in vag_reps]
    if len(ml_vals) == len(vag_vals):
        diffs = [m - v for m, v in zip(ml_vals, vag_vals)]
        mode = "paired_by_rep"
    elif len(ml_vals) == 1:
        diffs = [ml_vals[0] - v for v in vag_vals]
        mode = "single_ml_vs_vag_reps"
    else:
        n = min(len(ml_vals), len(vag_vals))
        diffs = [ml_vals[i] - vag_vals[i] for i in range(n)]
        mode = "truncated_paired"
    mean_d = float(np.mean(diffs))
    std_d = float(np.std(diffs, ddof=1)) if len(diffs) > 1 else 0.0
    return {
        "ml_mean": round(float(np.mean(ml_vals)), 6),
        "vag_mean": round(float(np.mean(vag_vals)), 6),
        "diff_mean_ml_minus_vag": round(mean_d, 6),
        "diff_std": round(std_d, 6),
        "pairing_mode": mode,
    }


def tier_label_z(ml_z: float, vag_z: float, tol: float = 0.05) -> str:
    if ml_z < vag_z * (1.0 - tol):
        return "ML 优于 VAG"
    if ml_z > vag_z * (1.0 + tol):
        return "ML 劣于 VAG"
    return "ML 持平 VAG"


def tier_label_stability(ml_s: Dict[str, Any], vag_s: Dict[str, Any], tol: float = 0.05) -> str:
    better = 0
    worse = 0
    for k, direction in (
        ("band_2hz_rp_mean_pct", "lower"),
        ("mean_drot_deg", "lower"),
        ("eff_feat_mean", "higher"),
    ):
        mv = ml_s[k]["mean"]
        vv = vag_s[k]["mean"]
        if direction == "lower":
            if mv < vv * (1.0 - tol):
                better += 1
            elif mv > vv * (1.0 + tol):
                worse += 1
        else:
            if mv > vv * (1.0 + tol):
                better += 1
            elif mv < vv * (1.0 - tol):
                worse += 1
    if better > worse:
        return "ML 优于 VAG"
    if worse > better:
        return "ML 劣于 VAG"
    return "ML 持平 VAG"


def compare_vs_vag(ml_name: str, ml_bw: Dict[str, Any], baselines_cfg: Dict[str, Any]) -> Dict[str, Any]:
    cmp_out = {
        "ml_candidate": ml_name,
        "limitation_note": "VAG 失控仅发生在测试集开阔高速路段（HT2）；开发集上只能通过三个稳定性代理指标比较，不能直接观测失控。",
        "comparisons": {},
    }
    for vag_name in ("L015", "L050"):
        vag_bw = baselines_cfg[vag_name]["Beltway1"]
        metrics = {}
        for k, _, _ in VAG_CMP_METRICS:
            metrics[k] = paired_diff_stats(ml_bw["reps"], vag_bw["reps"], k)
        z_tier = tier_label_z(ml_bw["summary"]["yaw4dof_z_rmse_m"]["mean"], vag_bw["summary"]["yaw4dof_z_rmse_m"]["mean"])
        stab_tier = tier_label_stability(ml_bw["summary"], vag_bw["summary"])
        cmp_out["comparisons"][vag_name] = {
            "metrics": metrics,
            "tier_z": z_tier,
            "tier_stability": stab_tier,
        }
    return cmp_out


def build_markdown_summary(verdict: Dict[str, Any]) -> str:
    lines: List[str] = []
    lines.append("# M-lite 预注册判据与 VAG 对比摘要")
    lines.append("")
    lines.append(f"- 主机：`9950x`（容器 `lio-lab`），外参：`--gt-cal {verdict['gt_cal']}`")
    lines.append(f"- M-lite 数据目录：`{verdict['mlite_root']}`")
    if verdict.get("is_smoke_test"):
        lines.append("- **注意：本次为 `_fake` 冒烟运行，非真实 M-lite 结果。**")
    lines.append("")

    lines.append("## 1. Beltway1 判据（M1–M4）")
    lines.append("| 候选 | reps | M1 (Z<=0.5*C0) | M2 (RPE<=1.05, XY<=1.10) | M3 (h2/h1<=1.5 & 代理<=1.2x) | M4 (Z降>=30% vs LV) | 选入候选 |")
    lines.append("| --- | ---: | --- | --- | --- | --- | --- |")
    for c in verdict["candidates"]:
        m1 = f"{c['M1']['status']} ({c['M1']['ratio_ml_over_c0']:.3f}x)"
        m2 = f"{c['M2']['status']} (RPE {c['M2']['rpe100_ratio']:.3f}x, XY {c['M2']['xy_ratio']:.3f}x)"
        m3 = (
            f"{c['M3']['status']} (h2/h1={c['M3']['tilt_h2_over_h1_of_means']:.2f}, "
            f"2Hz={c['M3']['band_2hz_roll_ratio']:.2f}/{c['M3']['band_2hz_pitch_ratio']:.2f}x, "
            f"drot={c['M3']['mean_drot_ratio']:.2f}x, eff_inv={c['M3']['eff_feat_c0_over_ml']:.2f}x)"
        )
        m4 = (
            c["M4"]["status"]
            if c["M4"]["reduction_vs_lv_pct"] is None
            else f"{c['M4']['status']} ({c['M4']['reduction_vs_lv_pct']:.1f}%)"
        )
        sel = "YES" if c["name"] == verdict.get("selected_L0") else "NO"
        lines.append(f"| {c['name']} | {c['n_reps']} | {m1} | {m2} | {m3} | {m4} | {sel} |")
    lines.append("")
    lines.append(f"- **L0 选择结果**：`{verdict.get('selected_L0')}`（用于对比的候选：`{verdict.get('comparison_candidate')}`）")
    lines.append("")

    cmp_block = verdict.get("vag_comparison")
    if cmp_block:
        lines.append(f"## 2. Beltway1 与 VAG 对比（`{cmp_block['ml_candidate']}` vs L015 / L050）")
        lines.append("| 指标 | ML | L015 | ML-L015 (mean±std) | L050 | ML-L050 (mean±std) |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: |")
        c15 = cmp_block["comparisons"]["L015"]["metrics"]
        c50 = cmp_block["comparisons"]["L050"]["metrics"]
        for k, label, _ in VAG_CMP_METRICS:
            m15, m50 = c15[k], c50[k]
            fmt = ".4f" if k == "mean_drot_deg" else (".1f" if k == "eff_feat_mean" else ".3f")
            lines.append(
                f"| {label} | {m15['ml_mean']:{fmt}} | {m15['vag_mean']:{fmt}} | "
                f"{m15['diff_mean_ml_minus_vag']:+{fmt}}±{m15['diff_std']:{fmt}} | "
                f"{m50['vag_mean']:{fmt}} | {m50['diff_mean_ml_minus_vag']:+{fmt}}±{m50['diff_std']:{fmt}} |"
            )
        lines.append("")
        for vn in ("L015", "L050"):
            cv = cmp_block["comparisons"][vn]
            lines.append(f"- 对比 **{vn}**：Z 维度 `{cv['tier_z']}`；稳定性维度 `{cv['tier_stability']}`。")
        lines.append(f"- **局限**：{cmp_block['limitation_note']}")
        lines.append("")

    pg1_block = verdict.get("pg1_report_only")
    if pg1_block:
        lines.append("## 3. ParkingGarage1（仅报告竖直与倾角类指标，不下结论）")
        lines.append("| 配置 | reps | 4-DoF Z (m) | tilt_drift RMS (deg) | tilt_drift max (deg) | h2/h1 |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: |")
        for cname, s in pg1_block.items():
            lines.append(
                f"| {cname} | {s['n_reps']} | {s['yaw4dof_z_rmse_m']:.3f} | "
                f"{s['tilt_drift_rms_deg']:.3f} | {s['tilt_drift_max_deg']:.3f} | {s['tilt_drift_h2_over_h1_of_means']:.3f} |"
            )
        lines.append("")

    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description="M-lite pre-registered judge and baseline/VAG evaluator")
    p.add_argument("--mlite-root", type=pathlib.Path, default=DEFAULT_MLITE_DIR)
    p.add_argument("--baselines-json", type=pathlib.Path, default=DEFAULT_MLITE_DIR / "baselines.json")
    p.add_argument("--recompute-baselines", action="store_true", help="Recompute C0/L015/L050 and write baselines.json")
    p.add_argument("--baselines-only", action="store_true", help="Only compute baselines.json and exit")
    p.add_argument("--verdict-json", type=pathlib.Path, default=DEFAULT_MLITE_DIR / "verdict.json")
    p.add_argument("--summary-md", type=pathlib.Path, default=DEFAULT_MLITE_DIR / "verdict_summary.md")
    p.add_argument("--gt-cal", choices=["odyssey"], default="odyssey")
    args = p.parse_args()

    if args.baselines_only or args.recompute_baselines or not args.baselines_json.exists():
        baselines = compute_baselines(gt_cal=args.gt_cal)
        args.baselines_json.parent.mkdir(parents=True, exist_ok=True)
        args.baselines_json.write_text(json.dumps(baselines, indent=2, ensure_ascii=False) + "\n")
        print(f"Wrote baselines to {args.baselines_json}")
        if args.baselines_only:
            return
    else:
        baselines = json.loads(args.baselines_json.read_text())

    lv_entry, ml_entries = discover_mlite_configs(args.mlite_root)
    if not ml_entries:
        raise RuntimeError(f"No ML* candidate directories found under {args.mlite_root}")

    lv_eval = eval_config_dir(lv_entry[1], gt_cal=args.gt_cal) if lv_entry is not None else None
    ml_evals = {name: eval_config_dir(cdir, gt_cal=args.gt_cal) for name, cdir in ml_entries}

    c0_bw = baselines["configs"]["C0"]["Beltway1"]
    lv_bw = lv_eval.get("Beltway1") if lv_eval else None

    candidates = []
    for name, ev_map in ml_evals.items():
        if "Beltway1" not in ev_map:
            continue
        candidates.append(judge_ml_candidate(name, ev_map["Beltway1"], c0_bw, lv_bw))

    # L0 selection: among M2 & M3 passing candidates, pick minimum Beltway1 4-DoF Z
    eligible = [c for c in candidates if c["m2_m3_pass"]]
    if eligible:
        selected = min(eligible, key=lambda c: c["M1"]["ml_z_m"])["name"]
        cmp_cand = selected
    else:
        selected = None
        cmp_cand = min(candidates, key=lambda c: c["M1"]["ml_z_m"])["name"] if candidates else None

    vag_cmp = (
        compare_vs_vag(cmp_cand, ml_evals[cmp_cand]["Beltway1"], baselines["configs"])
        if cmp_cand is not None
        else None
    )

    # PG1 report-only (vertical & tilt metrics only, no verdict)
    pg1_report: Dict[str, Any] = {}
    for bname in ("C0", "L015", "L050"):
        if "ParkingGarage1" in baselines["configs"][bname]:
            pg = baselines["configs"][bname]["ParkingGarage1"]
            s = pg["summary"]
            pg1_report[bname] = {
                "n_reps": pg["n_reps"],
                "yaw4dof_z_rmse_m": s["yaw4dof_z_rmse_m"]["mean"],
                "tilt_drift_rms_deg": s["tilt_drift_rms_deg"]["mean"],
                "tilt_drift_max_deg": s["tilt_drift_max_deg"]["mean"],
                "tilt_drift_h2_over_h1_of_means": s["tilt_drift_h2_over_h1_of_means"]["mean"],
                "tilt_abs_rms_deg": s["tilt_abs_rms_deg"]["mean"],
            }
    if lv_eval and "ParkingGarage1" in lv_eval:
        pg = lv_eval["ParkingGarage1"]
        s = pg["summary"]
        pg1_report[lv_entry[0]] = {
            "n_reps": pg["n_reps"],
            "yaw4dof_z_rmse_m": s["yaw4dof_z_rmse_m"]["mean"],
            "tilt_drift_rms_deg": s["tilt_drift_rms_deg"]["mean"],
            "tilt_drift_max_deg": s["tilt_drift_max_deg"]["mean"],
            "tilt_drift_h2_over_h1_of_means": s["tilt_drift_h2_over_h1_of_means"]["mean"],
            "tilt_abs_rms_deg": s["tilt_abs_rms_deg"]["mean"],
        }
    for name, ev_map in ml_evals.items():
        if "ParkingGarage1" in ev_map:
            pg = ev_map["ParkingGarage1"]
            s = pg["summary"]
            pg1_report[name] = {
                "n_reps": pg["n_reps"],
                "yaw4dof_z_rmse_m": s["yaw4dof_z_rmse_m"]["mean"],
                "tilt_drift_rms_deg": s["tilt_drift_rms_deg"]["mean"],
                "tilt_drift_max_deg": s["tilt_drift_max_deg"]["mean"],
                "tilt_drift_h2_over_h1_of_means": s["tilt_drift_h2_over_h1_of_means"]["mean"],
                "tilt_abs_rms_deg": s["tilt_abs_rms_deg"]["mean"],
            }

    verdict = {
        "host": "9950x",
        "gt_cal": args.gt_cal,
        "mlite_root": str(args.mlite_root),
        "baselines_json": str(args.baselines_json),
        "is_smoke_test": "_fake" in str(args.mlite_root),
        "lv_present": lv_bw is not None,
        "candidates": candidates,
        "selected_L0": selected,
        "comparison_candidate": cmp_cand,
        "vag_comparison": vag_cmp,
        "pg1_report_only": pg1_report,
        "ml_metrics": ml_evals,
        "lv_metrics": lv_eval,
    }

    args.verdict_json.parent.mkdir(parents=True, exist_ok=True)
    args.verdict_json.write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")
    md_text = build_markdown_summary(verdict)
    args.summary_md.write_text(md_text + "\n")
    print(f"Wrote verdict to {args.verdict_json} and summary to {args.summary_md}")


if __name__ == "__main__":
    main()
