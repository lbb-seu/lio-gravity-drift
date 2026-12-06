#!/usr/bin/env python3
"""VS-1 pre-registered criteria judge (LOCKED PRELOCK_VS.md).

Host: 9950x (container lio-lab, /project).
Locked PRELOCK_VS.md sha256: bf1be71a01db6258947e12b97d57cf3d68b53424067538c0755ce252de20e876.
Strictly enforces dev-set allowlist (Beltway1, ParkingGarage1) and --gt-cal odyssey.
Reuses official evaluation & stability proxy implementations:
  - /project/scripts/odyssey/eval_odyssey.py
  - /project/scripts/step1/metrics_step1.py
  - /project/scripts/analysis/e1_window_analysis.py
  - Stability proxy structure adapted from /project/wt_mlite/scripts/mlite/judge_mlite.py
"""
import argparse
import json
import os
import pathlib
import sys
from typing import Any, Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "4")

import numpy as np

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
DEFAULT_VS1_ROOT = PROJECT_ROOT / "outputs/vs1"
PRELOCK_SHA = PROJECT_ROOT / "experiments/vag-stable/prelock/PRELOCK.sha256"

V_MOVING_THRESH_MPS = 0.5
WELCH_NPERSEG = 256
PG1_TRANSIENT_SEC = 10.0

# Locked matrix definition matching PRELOCK_VS.md
EXPECTED_CONFIGS = [
    ("C0",      "Beltway1",       3),
    ("V15",     "Beltway1",       3),
    ("V05",     "Beltway1",       3),
    ("V05_PG",  "ParkingGarage1", 3),
    ("C0_PG",   "ParkingGarage1", 3),
    ("X_W3",    "Beltway1",       3),
    ("X_PG_W3", "ParkingGarage1", 3),
    ("X_A10",   "Beltway1",       1),
    ("X_A20",   "Beltway1",       1),
    ("X_A25",   "Beltway1",       1),
]

_GT_CACHE: Dict[str, Dict[str, Any]] = {}


def get_gt_data(seq: str) -> Dict[str, Any]:
    if seq not in DEV_SEQS:
        raise ValueError(f"Disallowed sequence: {seq!r}")
    if seq not in _GT_CACHE:
        seq_dir = DATA_DIR / seq
        gt_t, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, g_world_gt = eo.load_gt_leveled(seq_dir)
        v_gt = np.linalg.norm(np.gradient(p_gt_lvl, gt_t, axis=0), axis=1)
        _GT_CACHE[seq] = {
            "seq_dir": seq_dir,
            "gt_t": gt_t,
            "p_gt": p_gt,
            "R_gt": R_gt,
            "p_gt_lvl": p_gt_lvl,
            "R_gt_lvl": R_gt_lvl,
            "R_level_gt": R_level_gt,
            "v_gt": v_gt,
        }
    return _GT_CACHE[seq]


def contiguous_true_segments(mask: np.ndarray) -> List[Tuple[int, int]]:
    edges = np.diff(np.r_[0, mask.astype(np.int8), 0])
    starts = np.where(edges == 1)[0]
    ends = np.where(edges == -1)[0]
    return [(int(s), int(e)) for s, e in zip(starts, ends)]


def welch_band_share_moving(
    x: np.ndarray,
    segs: List[Tuple[int, int]],
    moving: np.ndarray,
    dt: float,
    nperseg: int = WELCH_NPERSEG,
    f_lo: float = 1.5,
    f_hi: float = 3.0,
) -> float:
    """Welch PSD (Hann window, 256 pts, 50% overlap, ~10 Hz) over contiguous moving segments."""
    step = nperseg // 2
    win = np.hanning(nperseg)
    norm = float(np.sum(win ** 2) / dt)
    psds = []
    for s, e in segs:
        if e - s >= nperseg:
            seg_data = x[s:e]
            for start in range(0, len(seg_data) - nperseg + 1, step):
                wseg = seg_data[start : start + nperseg]
                wseg = (wseg - np.mean(wseg)) * win
                psds.append(np.abs(np.fft.rfft(wseg)) ** 2 / norm)
    if not psds:
        # Fallback if no contiguous segment >= nperseg: concatenate moving samples
        xm = x[moving]
        nseg = min(nperseg, len(xm))
        w = np.hanning(nseg)
        nrm = float(np.sum(w ** 2) / dt)
        st_step = max(1, nseg // 2)
        for start in range(0, len(xm) - nseg + 1, st_step):
            wseg = xm[start : start + nseg]
            wseg = (wseg - np.mean(wseg)) * w
            psds.append(np.abs(np.fft.rfft(wseg)) ** 2 / nrm)
        f = np.fft.rfftfreq(nseg, dt)
    else:
        f = np.fft.rfftfreq(nperseg, dt)

    psd_mean = np.mean(psds, axis=0)
    den = float(psd_mean[f > 0.05].sum())
    num = float(psd_mean[(f >= f_lo) & (f <= f_hi)].sum())
    return float(num / den) if den > 0.0 else float("nan")


def single_fft_band_share_moving(
    x: np.ndarray,
    segs: List[Tuple[int, int]],
    moving: np.ndarray,
    dt: float,
    f_lo: float = 1.5,
    f_hi: float = 3.0,
) -> float:
    """Post-hoc cross-check matching judge_mlite.py single_fft_psd energy-summed method."""
    num, den = 0.0, 0.0
    for s, e in segs:
        if e - s >= 20:
            f, F = e1w.single_fft_psd(x[s:e], dt)
            num += float(F[(f >= f_lo) & (f <= f_hi)].sum())
            den += float(F[f > 0.05].sum())
    if den <= 0.0:
        f, F = e1w.single_fft_psd(x[moving], dt)
        num = float(F[(f >= f_lo) & (f <= f_hi)].sum())
        den = float(F[f > 0.05].sum())
    return float(num / den) if den > 0.0 else float("nan")


def compute_proxy_metrics_moving(run_dir: pathlib.Path, gt_t: np.ndarray, v_gt: np.ndarray) -> Dict[str, Any]:
    """Compute locked stability proxy metrics on moving segments (v_gt >= 0.5 m/s)."""
    st = e1w.load_states_clean(run_dir)
    t_st = st[:, 1]
    if len(st) < 2:
        raise RuntimeError(f"Too few states in {run_dir}")

    dt = float(np.median(np.diff(t_st)))
    v_st = np.interp(t_st, gt_t, v_gt)
    in_gt = (t_st >= gt_t[0] - 0.06) & (t_st <= gt_t[-1] + 0.06)
    moving = (v_st >= V_MOVING_THRESH_MPS) & in_gt
    segs = contiguous_true_segments(moving)
    if not np.any(moving):
        raise RuntimeError(f"No moving states (v_gt >= {V_MOVING_THRESH_MPS}) in {run_dir}")

    roll_deg = np.degrees(st[:, 107])
    pitch_deg = np.degrees(st[:, 108])

    # Locked Welch (Hann, 256 pts, 50% overlap, 10 Hz) 1.5-3.0 Hz power share
    roll_welch = welch_band_share_moving(roll_deg, segs, moving, dt, nperseg=WELCH_NPERSEG, f_lo=1.5, f_hi=3.0)
    pitch_welch = welch_band_share_moving(pitch_deg, segs, moving, dt, nperseg=WELCH_NPERSEG, f_lo=1.5, f_hi=3.0)

    # Post-hoc cross-check: single_fft_psd (judge_mlite.py)
    roll_sfft = single_fft_band_share_moving(roll_deg, segs, moving, dt, f_lo=1.5, f_hi=3.0)
    pitch_sfft = single_fft_band_share_moving(pitch_deg, segs, moving, dt, f_lo=1.5, f_hi=3.0)

    # Per-frame 3-axis rotation update norm (deg), matching outputs/mlite/baselines.json
    drot_deg = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
    drot_mov = drot_deg[moving]

    # PG1 divergence metric: t >= 10 s (relative to start of trajectory) & v_gt >= 0.5 m/s
    t_rel = t_st - t_st[0]
    moving_after_10s = moving & (t_rel >= PG1_TRANSIENT_SEC)
    drot_max_after_10s = float(drot_deg[moving_after_10s].max()) if np.any(moving_after_10s) else float("nan")

    return {
        "n_states": int(len(st)),
        "n_states_moving": int(np.sum(moving)),
        "n_states_moving_after_10s": int(np.sum(moving_after_10s)),
        "moving_frac": round(float(np.mean(moving)), 4),
        "dt_s": round(dt, 6),
        "roll_1p5_3p0_welch_pct": round(roll_welch * 100.0, 4),
        "pitch_1p5_3p0_welch_pct": round(pitch_welch * 100.0, 4),
        "drot_mean_deg": round(float(drot_mov.mean()), 6),
        "drot_max_deg": round(float(drot_mov.max()), 6),
        "drot_max_after_10s_deg": round(drot_max_after_10s, 6),
        "posthoc_roll_1p5_3p0_sfft_pct": round(roll_sfft * 100.0, 4),
        "posthoc_pitch_1p5_3p0_sfft_pct": round(pitch_sfft * 100.0, 4),
    }


def compute_first_100m_metrics(seq: str, run_dir: pathlib.Path, gt_cal: str = "odyssey") -> Dict[str, Any]:
    """Compute first 0-100 m segment error for P4 PG1 reporting."""
    tum_file = run_dir / "trajectory.tum"
    E, G, _t_assoc, R_g0_lvl = ms1.load_eg(seq, tum_file, data_dir=DATA_DIR, gt_cal=gt_cal)
    _rpe_all, segs = ms1.rpe_100m(E, G, delta=100.0)
    first_seg_err = float(segs[0][4]) if segs else float("nan")
    first_seg_dist = (float(segs[0][2]), float(segs[0][3])) if segs else (float("nan"), float("nan"))

    d = ms1.dist_cum(G)
    m100 = d <= 100.0
    if np.any(m100):
        ap100 = ms1.ape_decomp(E[m100], G[m100], R_g0_lvl)
        ape_0_100_m = ap100["ape_t0_m"]
        ape_0_100_z_m = ap100["ape_t0_z_m"]
    else:
        ape_0_100_m = float("nan")
        ape_0_100_z_m = float("nan")

    return {
        "rpe_first_0_100m_m": round(first_seg_err, 4),
        "rpe_first_seg_range_m": [round(first_seg_dist[0], 2), round(first_seg_dist[1], 2)],
        "ape_t0_first_0_100m_m": ape_0_100_m,
        "ape_t0_z_first_0_100m_m": ape_0_100_z_m,
    }


def eval_rep(seq: str, run_dir: pathlib.Path, gt_cal: str = "odyssey") -> Dict[str, Any]:
    ev_path = run_dir / "eval.json"
    off_path = run_dir / "official_metrics.json"
    if not ev_path.exists() or not off_path.exists():
        raise FileNotFoundError(f"Missing eval.json or official_metrics.json in {run_dir}")
    ev = json.loads(ev_path.read_text())
    off = json.loads(off_path.read_text())
    gt_data = get_gt_data(seq)
    proxy = compute_proxy_metrics_moving(run_dir, gt_data["gt_t"], gt_data["v_gt"])
    first100 = compute_first_100m_metrics(seq, run_dir, gt_cal=gt_cal)

    return {
        "run_dir": str(run_dir),
        "eval_json": str(ev_path),
        "official_metrics_json": str(off_path),
        "states_csv": str(run_dir / "states.csv"),
        "seq": seq,
        "gt_cal": ev.get("gt_cal", gt_cal),
        "coverage_pct": float(ev["coverage_pct"]),
        "yaw4dof_z_rmse_m": float(ev["yaw4dof_z_rmse_m"]),
        "yaw4dof_xy_rmse_m": float(ev["yaw4dof_xy_rmse_m"]),
        "se3_ate_rmse_m": float(ev["se3_ate_rmse_m"]),
        "tilt_drift_max_deg": float(ev["tilt_drift_max_deg"]),
        "tilt_abs_rms_deg": float(ev["tilt_abs_rms_deg"]),
        "rpe_100m_m": float(off["rpe_100m_m"]),
        "kitti_pct": float(off["kitti_pct"]),
        **proxy,
        **first100,
    }


def agg_stats(reps: List[Dict[str, Any]], keys: List[str]) -> Dict[str, Dict[str, Any]]:
    out = {}
    for k in keys:
        vals = [float(r[k]) for r in reps]
        out[k] = {
            "mean": round(float(np.mean(vals)), 6),
            "std": round(float(np.std(vals, ddof=0)), 6),
            "min": round(float(np.min(vals)), 6),
            "max": round(float(np.max(vals)), 6),
            "values": vals,
        }
    return out


AGG_KEYS = [
    "yaw4dof_z_rmse_m",
    "yaw4dof_xy_rmse_m",
    "se3_ate_rmse_m",
    "rpe_100m_m",
    "kitti_pct",
    "tilt_drift_max_deg",
    "tilt_abs_rms_deg",
    "roll_1p5_3p0_welch_pct",
    "pitch_1p5_3p0_welch_pct",
    "drot_mean_deg",
    "drot_max_deg",
    "drot_max_after_10s_deg",
    "posthoc_roll_1p5_3p0_sfft_pct",
    "posthoc_pitch_1p5_3p0_sfft_pct",
    "rpe_first_0_100m_m",
    "ape_t0_first_0_100m_m",
    "ape_t0_z_first_0_100m_m",
]


def build_summary_md(verdict: Dict[str, Any]) -> str:
    lines = []
    lines.append("# VS-1 判定报告（PRELOCK_VS.md 锁定口径）")
    lines.append("")
    lines.append("- **主机**: 9950x（容器 `lio-lab`，`/project`）")
    lines.append(f"- **预锁校验**: `{verdict['prelock_sha256']}`")
    lines.append(f"- **外参口径**: `--gt-cal {verdict['gt_cal']}`")
    lines.append(f"- **总判定**: **{verdict['overall_verdict']}**")
    if verdict["failed_gates"]:
        lines.append(f"- **未通过项**: {', '.join(verdict['failed_gates'])}")
    lines.append("")

    lines.append("## P1–P3 锁定判据逐项结果")
    lines.append("")
    lines.append("| 组 | 判据 | 实测值 | 阈值 | 结果 |")
    lines.append("| --- | --- | --- | --- | --- |")
    for gate in verdict["gates"]:
        status = "PASS" if gate["pass"] else "FAIL"
        lines.append(
            f"| {gate['group']} | {gate['criterion']} | {gate['measured_str']} | "
            f"{gate['threshold_str']} | **{status}** |"
        )
    lines.append("")

    lines.append("## P3 α_crit 定位（X_A20/X_A25 只报告，不作门）")
    lines.append("")
    lines.append(
        "| 配置 | α | tilt_drift_max (°) | 失控 (>5°) | 4-DoF Z (m) | 100 m RPE (m) | "
        "Roll 1.5–3 Hz (%) | Pitch 1.5–3 Hz (%) | drot_mean (°) |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for row in verdict["p3_alpha_sweep"]:
        lines.append(
            f"| {row['name']} | {row['alpha']:.2f} | {row['tilt_drift_max_deg']:.3f} | "
            f"{'YES' if row['diverged'] else 'NO'} | {row['yaw4dof_z_rmse_m']:.3f} | "
            f"{row['rpe_100m_m']:.4f} | {row['roll_1p5_3p0_welch_pct']:.2f} | "
            f"{row['pitch_1p5_3p0_welch_pct']:.2f} | {row['drot_mean_deg']:.5f} |"
        )
    lines.append(f"\n- α_crit 区间估计: `{verdict['p3_alpha_crit_bracket']}`")
    lines.append("")

    lines.append("## P4 ParkingGarage1 报告（只报告，不判）")
    lines.append("")
    p4 = verdict["p4_pg1_report"]
    lines.append(
        "| 配置 (n=3) | 4-DoF Z (m) | 100 m RPE (m) | 首段 0–100 m RPE (m) | "
        "首段 0–100 m APE Z (m) | max‖Δrot‖ (t≥10s, °) |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- |")
    for cname in ("C0_PG", "V05_PG"):
        s = p4[cname]
        lines.append(
            f"| {cname} | {s['yaw4dof_z_rmse_m_mean']:.3f} | {s['rpe_100m_m_mean']:.4f} | "
            f"{s['rpe_first_0_100m_m_mean']:.4f} | {s['ape_t0_z_first_0_100m_m_mean']:.4f} | "
            f"{s['drot_max_after_10s_deg_max']:.4f} |"
        )
    lines.append(
        f"\n- V05_PG 相对 C0_PG 差值: Δ4-DoF Z = {p4['delta_v05_minus_c0']['yaw4dof_z_rmse_m']:+.3f} m, "
        f"Δ100 m RPE = {p4['delta_v05_minus_c0']['rpe_100m_m']:+.4f} m, "
        f"Δ首段 0–100 m RPE = {p4['delta_v05_minus_c0']['rpe_first_0_100m_m']:+.4f} m"
    )
    lines.append("")

    lines.append("## 事后补充参考（非锁定判据）")
    lines.append("")
    lines.append("- single_fft_psd（`judge_mlite.py` 原函数）与 Welch(256, Hann, 50%) 的 1.5–3.0 Hz 功率占比交叉核对：")
    for cname in ("C0", "V15", "V05"):
        s = verdict["configs"][cname]["summary"]
        lines.append(
            f"  - `{cname}`: Welch roll/pitch = {s['roll_1p5_3p0_welch_pct']['mean']:.2f}% / "
            f"{s['pitch_1p5_3p0_welch_pct']['mean']:.2f}% | "
            f"single_fft roll/pitch = {s['posthoc_roll_1p5_3p0_sfft_pct']['mean']:.2f}% / "
            f"{s['posthoc_pitch_1p5_3p0_sfft_pct']['mean']:.2f}%"
        )
    lines.append("")
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--vs1-root", type=pathlib.Path, default=DEFAULT_VS1_ROOT)
    p.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    p.add_argument("--verdict-json", type=pathlib.Path, default=DEFAULT_VS1_ROOT / "verdict.json")
    p.add_argument("--summary-md", type=pathlib.Path, default=DEFAULT_VS1_ROOT / "verdict_summary.md")
    args = p.parse_args()

    prelock_sha_str = PRELOCK_SHA.read_text().strip() if PRELOCK_SHA.exists() else "MISSING"

    configs_data: Dict[str, Any] = {}
    for name, seq, expected_reps in EXPECTED_CONFIGS:
        reps = []
        for k in range(1, expected_reps + 1):
            rdir = args.vs1_root / name / f"rep{k}"
            reps.append(eval_rep(seq, rdir, gt_cal=args.gt_cal))
        configs_data[name] = {
            "seq": seq,
            "n_reps": len(reps),
            "reps": reps,
            "summary": agg_stats(reps, AGG_KEYS),
        }

    c0 = configs_data["C0"]["summary"]
    v15 = configs_data["V15"]["summary"]
    v05 = configs_data["V05"]["summary"]
    c0_pg = configs_data["C0_PG"]["summary"]
    v05_pg = configs_data["V05_PG"]["summary"]
    x_w3 = configs_data["X_W3"]["summary"]
    x_pg_w3 = configs_data["X_PG_W3"]["summary"]
    x_a10 = configs_data["X_A10"]["reps"][0]

    gates = []

    # P1: Accuracy (Beltway1, 3-run means)
    gates.append({
        "group": "P1",
        "id": "P1_4dof_z",
        "criterion": "V05 4-DoF Z 均值 <= 1.30 m",
        "measured": v05["yaw4dof_z_rmse_m"]["mean"],
        "threshold": 1.30,
        "measured_str": f"{v05['yaw4dof_z_rmse_m']['mean']:.4f} m",
        "threshold_str": "<= 1.3000 m",
        "pass": v05["yaw4dof_z_rmse_m"]["mean"] <= 1.30,
    })

    rpe_lim = 1.05 * c0["rpe_100m_m"]["mean"]
    gates.append({
        "group": "P1",
        "id": "P1_rpe_100m",
        "criterion": "V05 100 m RPE 均值 <= 1.05 x C0 均值",
        "measured": v05["rpe_100m_m"]["mean"],
        "threshold": round(rpe_lim, 6),
        "measured_str": f"{v05['rpe_100m_m']['mean']:.4f} m",
        "threshold_str": f"<= {rpe_lim:.4f} m (1.05 x {c0['rpe_100m_m']['mean']:.4f})",
        "pass": v05["rpe_100m_m"]["mean"] <= rpe_lim,
    })

    xy_lim = 1.10 * c0["yaw4dof_xy_rmse_m"]["mean"]
    gates.append({
        "group": "P1",
        "id": "P1_4dof_xy",
        "criterion": "V05 4-DoF XY 均值 <= 1.10 x C0 均值",
        "measured": v05["yaw4dof_xy_rmse_m"]["mean"],
        "threshold": round(xy_lim, 6),
        "measured_str": f"{v05['yaw4dof_xy_rmse_m']['mean']:.4f} m",
        "threshold_str": f"<= {xy_lim:.4f} m (1.10 x {c0['yaw4dof_xy_rmse_m']['mean']:.4f})",
        "pass": v05["yaw4dof_xy_rmse_m"]["mean"] <= xy_lim,
    })

    # P2: Stability proxy (Beltway1)
    v05_roll_pct = v05["roll_1p5_3p0_welch_pct"]["mean"]
    v05_pitch_pct = v05["pitch_1p5_3p0_welch_pct"]["mean"]
    v15_pitch_pct = v15["pitch_1p5_3p0_welch_pct"]["mean"]

    gates.append({
        "group": "P2",
        "id": "P2_v05_roll_pitch_1p5_3p0",
        "criterion": "V05 横滚/俯仰 1.5-3.0 Hz 功率占比均值均 <= 45%",
        "measured": {"roll_pct": v05_roll_pct, "pitch_pct": v05_pitch_pct},
        "threshold": 45.0,
        "measured_str": f"roll={v05_roll_pct:.2f}%, pitch={v05_pitch_pct:.2f}%",
        "threshold_str": "both <= 45.00%",
        "pass": (v05_roll_pct <= 45.0) and (v05_pitch_pct <= 45.0),
    })

    gates.append({
        "group": "P2",
        "id": "P2_v15_positive_control",
        "criterion": "同批 V15 俯仰 1.5-3.0 Hz 功率占比均值 > 55% (阳性对照)",
        "measured": v15_pitch_pct,
        "threshold": 55.0,
        "measured_str": f"{v15_pitch_pct:.2f}%",
        "threshold_str": "> 55.00%",
        "pass": v15_pitch_pct > 55.0,
    })

    gates.append({
        "group": "P2",
        "id": "P2_drot_mean",
        "criterion": "V05 ||drot|| 均值 <= 0.035 deg",
        "measured": v05["drot_mean_deg"]["mean"],
        "threshold": 0.035,
        "measured_str": f"{v05['drot_mean_deg']['mean']:.5f} deg",
        "threshold_str": "<= 0.03500 deg",
        "pass": v05["drot_mean_deg"]["mean"] <= 0.035,
    })

    v05_tilts = v05["tilt_drift_max_deg"]["values"]
    gates.append({
        "group": "P2",
        "id": "P2_tilt_drift_max_all",
        "criterion": "V05 tilt_drift_max <= 1.0 deg (全部 3/3)",
        "measured": v05_tilts,
        "threshold": 1.0,
        "measured_str": ", ".join(f"{t:.3f} deg" for t in v05_tilts),
        "threshold_str": "all <= 1.000 deg",
        "pass": all(t <= 1.0 for t in v05_tilts),
    })

    # P3: Stress tests
    xw3_tilts = x_w3["tilt_drift_max_deg"]["values"]
    gates.append({
        "group": "P3",
        "id": "P3_X_W3_all",
        "criterion": "X_W3 Beltway1 3/3 不失控 (tilt_drift_max <= 5.0 deg)",
        "measured": xw3_tilts,
        "threshold": 5.0,
        "measured_str": ", ".join(f"{t:.3f} deg" for t in xw3_tilts),
        "threshold_str": "all <= 5.000 deg",
        "pass": all(t <= 5.0 for t in xw3_tilts),
    })

    xpg_drots = x_pg_w3["drot_max_after_10s_deg"]["values"]
    gates.append({
        "group": "P3",
        "id": "P3_X_PG_W3_all",
        "criterion": "X_PG_W3 PG1 3/3 不失控 (t>=10s max||drot|| <= 1.0 deg)",
        "measured": xpg_drots,
        "threshold": 1.0,
        "measured_str": ", ".join(f"{d:.4f} deg" for d in xpg_drots),
        "threshold_str": "all <= 1.0000 deg",
        "pass": all(d <= 1.0 for d in xpg_drots),
    })

    v15_tilts = v15["tilt_drift_max_deg"]["values"]
    xa10_tilt = x_a10["tilt_drift_max_deg"]
    gates.append({
        "group": "P3",
        "id": "P3_margin_v15_xa10",
        "criterion": "同批 V15 (3/3) 与 X_A10 均不失控 (tilt_drift_max <= 5.0 deg, 实证 alpha_crit > 0.15)",
        "measured": {"V15": v15_tilts, "X_A10": xa10_tilt},
        "threshold": 5.0,
        "measured_str": f"V15=[{', '.join(f'{t:.3f}' for t in v15_tilts)}], X_A10={xa10_tilt:.3f} deg",
        "threshold_str": "all <= 5.000 deg",
        "pass": all(t <= 5.0 for t in v15_tilts) and (xa10_tilt <= 5.0),
    })

    # P3 alpha sweep (X_A20 / X_A25 report only)
    alpha_sweep = []
    for alpha_val, cname in [
        (0.05, "V05"),
        (0.10, "X_A10"),
        (0.15, "V15"),
        (0.20, "X_A20"),
        (0.25, "X_A25"),
    ]:
        s = configs_data[cname]["summary"]
        tilt_val = s["tilt_drift_max_deg"]["max"] if cname in ("V05", "V15") else s["tilt_drift_max_deg"]["mean"]
        alpha_sweep.append({
            "name": cname,
            "alpha": alpha_val,
            "tilt_drift_max_deg": tilt_val,
            "diverged": tilt_val > 5.0,
            "yaw4dof_z_rmse_m": s["yaw4dof_z_rmse_m"]["mean"],
            "rpe_100m_m": s["rpe_100m_m"]["mean"],
            "roll_1p5_3p0_welch_pct": s["roll_1p5_3p0_welch_pct"]["mean"],
            "pitch_1p5_3p0_welch_pct": s["pitch_1p5_3p0_welch_pct"]["mean"],
            "drot_mean_deg": s["drot_mean_deg"]["mean"],
        })

    stable_alphas = [r["alpha"] for r in alpha_sweep if not r["diverged"]]
    div_alphas = [r["alpha"] for r in alpha_sweep if r["diverged"]]
    if div_alphas:
        max_stable = max([a for a in stable_alphas if a < min(div_alphas)], default=0.0)
        alpha_crit_bracket = f"({max_stable:.2f}, {min(div_alphas):.2f}]"
    else:
        alpha_crit_bracket = f"> {max(stable_alphas):.2f} (and <= 0.35 from E1-v2)"

    # P4 PG1 report only
    p4_report = {
        "C0_PG": {
            "yaw4dof_z_rmse_m_mean": c0_pg["yaw4dof_z_rmse_m"]["mean"],
            "rpe_100m_m_mean": c0_pg["rpe_100m_m"]["mean"],
            "rpe_first_0_100m_m_mean": c0_pg["rpe_first_0_100m_m"]["mean"],
            "ape_t0_z_first_0_100m_m_mean": c0_pg["ape_t0_z_first_0_100m_m"]["mean"],
            "drot_max_after_10s_deg_max": c0_pg["drot_max_after_10s_deg"]["max"],
        },
        "V05_PG": {
            "yaw4dof_z_rmse_m_mean": v05_pg["yaw4dof_z_rmse_m"]["mean"],
            "rpe_100m_m_mean": v05_pg["rpe_100m_m"]["mean"],
            "rpe_first_0_100m_m_mean": v05_pg["rpe_first_0_100m_m"]["mean"],
            "ape_t0_z_first_0_100m_m_mean": v05_pg["ape_t0_z_first_0_100m_m"]["mean"],
            "drot_max_after_10s_deg_max": v05_pg["drot_max_after_10s_deg"]["max"],
        },
        "delta_v05_minus_c0": {
            "yaw4dof_z_rmse_m": round(v05_pg["yaw4dof_z_rmse_m"]["mean"] - c0_pg["yaw4dof_z_rmse_m"]["mean"], 6),
            "rpe_100m_m": round(v05_pg["rpe_100m_m"]["mean"] - c0_pg["rpe_100m_m"]["mean"], 6),
            "rpe_first_0_100m_m": round(v05_pg["rpe_first_0_100m_m"]["mean"] - c0_pg["rpe_first_0_100m_m"]["mean"], 6),
        },
    }

    failed_gates = [g["id"] for g in gates if not g["pass"]]
    overall_verdict = "PASS" if not failed_gates else "FAIL"

    verdict = {
        "host": "9950x",
        "prelock_spec": "experiments/vag-stable/prelock/PRELOCK_VS.md",
        "prelock_sha256": prelock_sha_str,
        "gt_cal": args.gt_cal,
        "overall_verdict": overall_verdict,
        "failed_gates": failed_gates,
        "gates": gates,
        "p3_alpha_sweep": alpha_sweep,
        "p3_alpha_crit_bracket": alpha_crit_bracket,
        "p4_pg1_report": p4_report,
        "configs": configs_data,
    }

    args.verdict_json.parent.mkdir(parents=True, exist_ok=True)
    args.verdict_json.write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")
    args.summary_md.write_text(build_summary_md(verdict) + "\n")
    print(f"Overall verdict: {overall_verdict} (failed={failed_gates})")
    print(f"Wrote {args.verdict_json} and {args.summary_md}")


if __name__ == "__main__":
    main()
