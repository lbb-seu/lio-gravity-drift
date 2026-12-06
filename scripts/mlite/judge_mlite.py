#!/usr/bin/env python3
"""M-lite pre-registered criteria judge & baseline/VAG comparison script (LOCKED PRELOCK_MLITE.md).

Host: 9950x (container lio-lab, /project).
Strictly enforces dev-set allowlist (Beltway1, ParkingGarage1) and --gt-cal odyssey.
Reuses official evaluation & stability proxy implementations without redefining them:
  - /project/scripts/odyssey/eval_odyssey.py (load_gt_cal, load_gt_leveled,
    quat_xyzw_to_R, associate, load_states_csv_safe, align_vec_to_z, align_yaw_xyz, umeyama_se3)
  - /project/scripts/step1/metrics_step1.py (ape_decomp, rpe_100m, kitti_pct)
  - /project/scripts/analysis/e1_window_analysis.py (load_states_clean, single_fft_psd)
"""
import argparse
import json
import math
import pathlib
import re
import sys
from typing import Any, Dict, List, Optional, Tuple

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
STEP1_DIR = PROJECT_ROOT / "outputs/step1"
DEFAULT_MLITE_DIR = PROJECT_ROOT / "outputs/mlite"

BASELINE_MAP = {
    "C0": STEP1_DIR / "C0_base",
    "VAG015": STEP1_DIR / "L015",
    "VAG050": STEP1_DIR / "L050",
}

SELECTABLE_L0 = (100, 300)
V_MOVING_THRESH_MPS = 0.5
SLIDING_WINDOW_SEC = 5.0
MIN_FFT_SEG_FRAMES = 20

STARTUP_LEVEL_RE = re.compile(
    r"\[INFO\]\s+\[\d+\.\d+,\s*(\d+\.\d+)\]:\s*\[GAUGE\]\s+Applied startup_level"
)

# Cache GT per sequence to avoid repeated disk I/O
_GT_CACHE: Dict[str, Dict[str, Any]] = {}


def get_gt_data(seq: str) -> Dict[str, Any]:
    if seq not in DEV_SEQS:
        raise ValueError(f"ADR-0001 violation: {seq!r} not in dev set {DEV_SEQS}")
    if seq not in _GT_CACHE:
        seq_dir = DATA_DIR / seq
        gt_t, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, g_world_gt = eo.load_gt_leveled(seq_dir)
        v_gt = np.linalg.norm(np.gradient(p_gt_lvl, gt_t, axis=0), axis=1)
        # Also load official lidar_poses_ref for ms1 RPE/APE/KITTI
        lt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
        P = np.loadtxt(seq_dir / "refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
        n = min(len(lt), len(P))
        lt = lt[:n]
        P = P[:n]
        _GT_CACHE[seq] = {
            "seq_dir": seq_dir,
            "gt_t": gt_t,
            "p_gt": p_gt,
            "R_gt": R_gt,
            "p_gt_lvl": p_gt_lvl,
            "R_gt_lvl": R_gt_lvl,
            "R_level_gt": R_level_gt,
            "v_gt": v_gt,
            "lt": lt,
            "P": P,
        }
    return _GT_CACHE[seq]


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


def extract_t0_lv_for_seq(lv_dir: Optional[pathlib.Path], seq: str) -> Tuple[Optional[float], str]:
    """Extract startup_level completion sim-time t0_lv from LV/<seq>/rep*/fastlio2.log."""
    if lv_dir is None:
        return None, "no_lv_dir"
    reps = find_rep_dirs(lv_dir / seq)
    if not reps:
        return None, "no_lv_reps"
    log_times: List[float] = []
    traj_starts: List[float] = []
    for rd in reps:
        log_path = rd / "fastlio2.log"
        if log_path.exists():
            text = log_path.read_text(errors="ignore")
            m = STARTUP_LEVEL_RE.search(text)
            if m:
                log_times.append(float(m.group(1)))
        tum = np.loadtxt(rd / "trajectory.tum")
        if tum.ndim == 1:
            tum = tum[None, :]
        if len(tum) > 0:
            traj_starts.append(float(tum[0, 0]))
    if log_times:
        return max(log_times), "lv_fastlio2_log_applied_startup_level"
    if traj_starts:
        return max(traj_starts), "lv_trajectory_first_timestamp_fallback"
    return None, "no_lv_timestamps"


def compute_common_t_end(rep_dirs: List[pathlib.Path]) -> Optional[float]:
    """Compute common end timestamp across all rep trajectory.tum files."""
    ends: List[float] = []
    for rd in rep_dirs:
        tum_path = rd / "trajectory.tum"
        if not tum_path.exists():
            continue
        tum = np.loadtxt(tum_path)
        if tum.ndim == 1:
            tum = tum[None, :]
        if len(tum) > 0:
            ends.append(float(tum[-1, 0]))
    return min(ends) if ends else None


def get_r_level_est_fastlio2(run_dir: pathlib.Path, R_level_gt: np.ndarray) -> np.ndarray:
    """Exact R_level_est logic from eval_odyssey.eval_run for fastlio2."""
    R_level_est = R_level_gt
    st_path = run_dir / "states.csv"
    if st_path.exists():
        st = eo.load_states_csv_safe(st_path)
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
    return R_level_est


def contiguous_true_segments(mask: np.ndarray) -> List[Tuple[int, int]]:
    edges = np.diff(np.r_[0, mask.astype(np.int8), 0])
    starts = np.where(edges == 1)[0]
    ends = np.where(edges == -1)[0]
    return [(int(s), int(e)) for s, e in zip(starts, ends)]


def compute_proxy_metrics_moving(
    run_dir: pathlib.Path,
    gt_t: np.ndarray,
    v_gt: np.ndarray,
    t_start: Optional[float] = None,
    t_end: Optional[float] = None,
) -> Dict[str, Any]:
    """Compute M3b proxy metrics strictly on moving segments (v_gt >= 0.5 m/s) in [t_start, t_end]."""
    st = e1w.load_states_clean(run_dir)
    t_st = st[:, 1]
    keep = np.ones(len(t_st), dtype=bool)
    if t_start is not None:
        keep &= t_st >= t_start - 1e-9
    if t_end is not None:
        keep &= t_st <= t_end + 1e-9
    st = st[keep]
    t_st = st[:, 1]
    if len(st) < 2:
        raise RuntimeError(f"Too few states in {run_dir} after interval truncation")

    dt = float(np.median(np.diff(t_st)))
    v_st = np.interp(t_st, gt_t, v_gt)
    in_gt = (t_st >= gt_t[0] - 0.06) & (t_st <= gt_t[-1] + 0.06)
    moving = (v_st >= V_MOVING_THRESH_MPS) & in_gt
    segs = contiguous_true_segments(moving)
    if not np.any(moving):
        raise RuntimeError(f"No moving states (v_gt >= {V_MOVING_THRESH_MPS}) in {run_dir}")

    # 2 Hz band share (1.5-3.0 Hz / >0.05 Hz) via energy-summed FFT over contiguous moving segments
    band_frac: Dict[str, float] = {}
    for j, axis_name in ((0, "roll"), (1, "pitch")):
        x = np.degrees(st[:, 107 + j])
        num, den = 0.0, 0.0
        for s, e in segs:
            if e - s >= MIN_FFT_SEG_FRAMES:
                f, F = e1w.single_fft_psd(x[s:e], dt)
                tot = f > 0.05
                band = (f >= 1.5) & (f <= 3.0)
                num += float(F[band].sum())
                den += float(F[tot].sum())
        if den <= 0.0:
            # Fallback if all segments are shorter than MIN_FFT_SEG_FRAMES
            f, F = e1w.single_fft_psd(x[moving], dt)
            num = float(F[(f >= 1.5) & (f <= 3.0)].sum())
            den = float(F[f > 0.05].sum())
        band_frac[axis_name] = float(num / den) if den > 0.0 else float("nan")

    # Per-frame rotation update norm (deg) and effective feature count on moving segments
    drot_deg = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
    eff_feat = st[:, 7]

    # 5 s sliding window mean inside each contiguous moving segment (no bridging across stops)
    W = max(1, int(round(SLIDING_WINDOW_SEC / dt)))
    drot_win_list: List[np.ndarray] = []
    eff_win_list: List[np.ndarray] = []
    for s, e in segs:
        if e - s >= W:
            cs_d = np.r_[0.0, np.cumsum(drot_deg[s:e])]
            drot_win_list.append((cs_d[W:] - cs_d[:-W]) / W)
            cs_e = np.r_[0.0, np.cumsum(eff_feat[s:e])]
            eff_win_list.append((cs_e[W:] - cs_e[:-W]) / W)

    if drot_win_list:
        drot_5s_means = np.concatenate(drot_win_list)
        eff_5s_means = np.concatenate(eff_win_list)
        drot_5s_p95 = float(np.percentile(drot_5s_means, 95))
        eff_5s_p5 = float(np.percentile(eff_5s_means, 5))
        n_win_5s = int(len(drot_5s_means))
    else:
        drot_5s_p95 = float(np.percentile(drot_deg[moving], 95))
        eff_5s_p5 = float(np.percentile(eff_feat[moving], 5))
        n_win_5s = 0

    return {
        "n_states_interval": int(len(st)),
        "n_states_moving": int(np.sum(moving)),
        "moving_frac": round(float(np.mean(moving)), 4),
        "dt_s": round(dt, 6),
        "win_5s_frames": W,
        "n_win_5s": n_win_5s,
        "band_2hz_roll_frac": round(band_frac["roll"], 6),
        "band_2hz_pitch_frac": round(band_frac["pitch"], 6),
        "band_2hz_roll_pct": round(band_frac["roll"] * 100.0, 4),
        "band_2hz_pitch_pct": round(band_frac["pitch"] * 100.0, 4),
        "drot_mean_deg": round(float(drot_deg[moving].mean()), 6),
        "drot_5s_p95_deg": round(drot_5s_p95, 6),
        "eff_feat_mean": round(float(eff_feat[moving].mean()), 2),
        "eff_feat_5s_p5": round(eff_5s_p5, 2),
    }


def eval_official_truncated(
    gt_data: Dict[str, Any],
    tum: np.ndarray,
    dR_cal: Optional[np.ndarray],
) -> Dict[str, Any]:
    """Compute official APE/RPE/KITTI on truncated trajectory matching metrics_step1.py exactly."""
    lt = gt_data["lt"]
    P = gt_data["P"]
    R_level_gt = gt_data["R_level_gt"]
    n = len(lt)

    idx = np.clip(np.searchsorted(lt, tum[:, 0]), 1, n - 1)
    idx = np.where(np.abs(lt[idx - 1] - tum[:, 0]) < np.abs(lt[idx] - tum[:, 0]), idx - 1, idx)
    ok = np.abs(lt[idx] - tum[:, 0]) < 0.02
    T = tum[ok]
    idx = idx[ok]

    def H(R: np.ndarray, p: np.ndarray) -> np.ndarray:
        M = np.eye(4)
        M[:3, :3] = R
        M[:3, 3] = p
        return M

    if dR_cal is not None:
        E = np.array([H(ms1.q2R(t[4:8]) @ dR_cal, t[1:4]) for t in T])
    else:
        E = np.array([H(ms1.q2R(t[4:8]), t[1:4]) for t in T])
    G = np.array([H(P[i, :, :3], P[i, :, 3]) for i in idx])
    R_g0_lvl = R_level_gt @ G[0, :3, :3]
    E = np.linalg.inv(E[0]) @ E
    G = np.linalg.inv(G[0]) @ G

    ap = ms1.ape_decomp(E, G, R_g0_lvl)
    rpe100, segs100 = ms1.rpe_100m(E, G, delta=100.0)
    rpe200, segs200 = ms1.rpe_100m(E, G, delta=200.0)
    kitti = ms1.kitti_pct(E, G)
    return {
        "ape_t0_m": ap["ape_t0_m"],
        "ape_t0_xy_m": ap["ape_t0_xy_m"],
        "ape_t0_z_m": ap["ape_t0_z_m"],
        "rpe_100m_m": round(float(rpe100), 4),
        "rpe_100m_n_segs": len(segs100),
        "rpe_200m_m": round(float(rpe200), 4),
        "rpe_200m_n_segs": len(segs200),
        "kitti_pct": round(float(kitti), 4),
    }


def eval_single_run(
    seq: str,
    run_dir: pathlib.Path,
    gt_cal: str = "odyssey",
    t_start: Optional[float] = None,
    t_end: Optional[float] = None,
) -> Dict[str, Any]:
    """Evaluate one FAST-LIO2 run on unified interval [t_start, t_end] without mutating run_dir."""
    gt_data = get_gt_data(seq)
    dR_cal, gt_cal_sha256 = eo.load_gt_cal(gt_cal, seq=seq)
    gt_t = gt_data["gt_t"]
    p_gt = gt_data["p_gt"]
    p_gt_lvl = gt_data["p_gt_lvl"]
    R_gt_lvl = gt_data["R_gt_lvl"]
    R_level_gt = gt_data["R_level_gt"]
    v_gt = gt_data["v_gt"]

    tum = np.loadtxt(run_dir / "trajectory.tum")
    if tum.ndim == 1:
        tum = tum[None, :]
    keep = np.ones(len(tum), dtype=bool)
    if t_start is not None:
        keep &= tum[:, 0] >= t_start - 1e-9
    if t_end is not None:
        keep &= tum[:, 0] <= t_end + 1e-9
    tum_tr = tum[keep]
    if len(tum_tr) < 10:
        raise RuntimeError(f"Too few trajectory poses in {run_dir} for [{t_start}, {t_end}]")

    est_t = tum_tr[:, 0]
    p_est = tum_tr[:, 1:4]
    R_est = eo.quat_xyzw_to_R(tum_tr[:, 4:8])

    ie, ig = eo.associate(est_t, gt_t, max_dt=0.06)
    p_e = p_est[ie]
    R_e = R_est[ie]
    R_e_cal = np.einsum("nij,jk->nik", R_e, dR_cal) if dR_cal is not None else R_e
    p_g = p_gt[ig]
    p_g_lvl = p_gt_lvl[ig]
    R_g_lvl = R_gt_lvl[ig]

    dist_3d = float(np.linalg.norm(np.diff(p_g, axis=0), axis=1).sum())
    R_se3, t_se3 = eo.umeyama_se3(p_e, p_g_lvl)
    p_e_se3 = (R_se3 @ p_e.T).T + t_se3
    se3_ate_rmse = float(np.sqrt(np.mean(np.sum((p_e_se3 - p_g_lvl) ** 2, axis=1))))

    # Causal gravity leveling (matches eval_odyssey.py: uses g0 from states.csv[0])
    R_level_est = get_r_level_est_fastlio2(run_dir, R_level_gt)
    p_e_lvl = (R_level_est @ p_e.T).T
    R_e_lvl = np.einsum("ij,njk->nik", R_level_est, R_e_cal)

    # Redo 4-DoF yaw + xyz alignment on [t_start, t_end]
    R_yaw, t_yaw, _ = eo.align_yaw_xyz(p_e_lvl, p_g_lvl)
    p_e_4dof = (R_yaw @ p_e_lvl.T).T + t_yaw
    err_4dof = p_e_4dof - p_g_lvl
    z_rmse_4dof = float(np.sqrt(np.mean(err_4dof[:, 2] ** 2)))
    xy_rmse_4dof = float(np.sqrt(np.mean(err_4dof[:, 0] ** 2 + err_4dof[:, 1] ** 2)))

    # Absolute tilt relative to true gravity (frozen extrinsic dR_cal)
    gb_gt = R_g_lvl[:, 2, :]
    gb_est_abs = R_e_lvl[:, 2, :]
    tilt_abs_deg = np.degrees(np.arccos(np.clip(np.sum(gb_gt * gb_est_abs, axis=1), -1.0, 1.0)))
    tilt_abs_rms_deg = float(np.sqrt(np.mean(tilt_abs_deg ** 2)))

    # M3a: split by cumulative GT distance s_gt on [t_start, t_end], moving only (v_gt >= 0.5 m/s)
    s_gt = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p_g_lvl, axis=0), axis=1))]
    s_mid = 0.5 * float(s_gt[-1])
    moving_traj = v_gt[ig] >= V_MOVING_THRESH_MPS
    m1 = (s_gt <= s_mid) & moving_traj
    m2 = (s_gt > s_mid) & moving_traj
    p95_h1 = float(np.percentile(np.abs(tilt_abs_deg[m1]), 95)) if np.any(m1) else float("nan")
    p95_h2 = float(np.percentile(np.abs(tilt_abs_deg[m2]), 95)) if np.any(m2) else float("nan")

    official = eval_official_truncated(gt_data, tum_tr, dR_cal)
    proxy = compute_proxy_metrics_moving(run_dir, gt_t, v_gt, t_start=t_start, t_end=t_end)

    return {
        "run_dir": str(run_dir),
        "seq": seq,
        "gt_cal": gt_cal,
        "gt_cal_sha256": gt_cal_sha256,
        "t_interval_start": float(est_t[0]),
        "t_interval_end": float(est_t[-1]),
        "n_assoc": int(len(ie)),
        "dist_3d_m": round(dist_3d, 2),
        "yaw4dof_z_rmse_m": round(z_rmse_4dof, 4),
        "yaw4dof_xy_rmse_m": round(xy_rmse_4dof, 4),
        "se3_ate_rmse_m": round(se3_ate_rmse, 4),
        **official,
        "tilt_abs_rms_deg": round(tilt_abs_rms_deg, 4),
        "tilt_abs_p95_h1_deg": round(p95_h1, 4),
        "tilt_abs_p95_h2_deg": round(p95_h2, 4),
        "dist_mid_m": round(s_mid, 2),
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
    "tilt_abs_p95_h1_deg",
    "tilt_abs_p95_h2_deg",
    "band_2hz_roll_frac",
    "band_2hz_pitch_frac",
    "band_2hz_roll_pct",
    "band_2hz_pitch_pct",
    "drot_mean_deg",
    "drot_5s_p95_deg",
    "eff_feat_mean",
    "eff_feat_5s_p5",
)


def aggregate_runs(runs: List[Dict[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"n_reps": len(runs), "reps": runs, "summary": {}}
    for k in AGG_KEYS:
        vals = [float(r[k]) for r in runs if r.get(k) is not None and math.isfinite(float(r[k]))]
        if vals:
            mean_v = float(np.mean(vals))
            min_v = float(np.min(vals))
            max_v = float(np.max(vals))
            out["summary"][k] = {
                "mean": round(mean_v, 6),
                "min": round(min_v, 6),
                "max": round(max_v, 6),
                "range": round(max_v - min_v, 6),
            }
    return out


def eval_config_dir(
    cfg_dir: pathlib.Path,
    gt_cal: str = "odyssey",
    intervals: Optional[Dict[str, Tuple[Optional[float], Optional[float]]]] = None,
) -> Dict[str, Any]:
    res = {}
    for seq in DEV_SEQS:
        reps = find_rep_dirs(cfg_dir / seq)
        if not reps:
            continue
        t_start, t_end = intervals.get(seq, (None, None)) if intervals else (None, None)
        run_results = [
            eval_single_run(seq, rd, gt_cal=gt_cal, t_start=t_start, t_end=t_end)
            for rd in reps
        ]
        res[seq] = aggregate_runs(run_results)
    return res


def parse_l0_value(name: str) -> Optional[int]:
    m = re.search(r"l(\d+)", name.lower())
    return int(m.group(1)) if m else None


def discover_mlite_configs(
    mlite_root: pathlib.Path,
) -> Tuple[
    Optional[Tuple[str, pathlib.Path]],
    Optional[Tuple[str, pathlib.Path]],
    List[Tuple[str, pathlib.Path]],
]:
    """Discover LV, LV_VAG050, and ML_* config directories under mlite_root."""
    lv_cfg = None
    lv_vag_cfg = None
    ml_cfgs: List[Tuple[str, pathlib.Path]] = []
    if not mlite_root.exists():
        return lv_cfg, lv_vag_cfg, ml_cfgs
    for d in sorted(mlite_root.iterdir(), key=lambda p: p.name):
        if not d.is_dir() or d.name.startswith("_"):
            continue
        if not any(find_rep_dirs(d / seq) for seq in DEV_SEQS):
            continue
        low = d.name.lower()
        if low in ("lv", "lv_base", "startup_level"):
            lv_cfg = (d.name, d)
        elif low.startswith("lv_vag"):
            lv_vag_cfg = (d.name, d)
        elif low.startswith("ml"):
            ml_cfgs.append((d.name, d))
    # Sort ML configs by numeric L0 ascending
    ml_cfgs.sort(key=lambda item: (parse_l0_value(item[0]) or 10**9, item[0]))
    return lv_cfg, lv_vag_cfg, ml_cfgs


def judge_m3a(cand_bw: Dict[str, Any], c0_bw: Dict[str, Any]) -> Dict[str, Any]:
    """M3a: all reps pass P95(|tilt_abs|) h2 <= max(1.5*h1, 0.3 deg) AND full tilt_abs_rms <= C0."""
    c0_rms = c0_bw["summary"]["tilt_abs_rms_deg"]["mean"]
    rep_checks = []
    for idx, rep in enumerate(cand_bw["reps"], 1):
        h1 = rep["tilt_abs_p95_h1_deg"]
        h2 = rep["tilt_abs_p95_h2_deg"]
        rms = rep["tilt_abs_rms_deg"]
        h2_limit = max(1.5 * h1, 0.3)
        p95_ok = bool(h2 <= h2_limit)
        rms_ok = bool(rms <= c0_rms)
        rep_checks.append(
            {
                "rep": idx,
                "run_dir": rep["run_dir"],
                "p95_h1_deg": round(h1, 4),
                "p95_h2_deg": round(h2, 4),
                "p95_h2_limit_deg": round(h2_limit, 4),
                "p95_pass": p95_ok,
                "tilt_abs_rms_deg": round(rms, 4),
                "c0_tilt_abs_rms_deg": round(c0_rms, 4),
                "rms_pass": rms_ok,
                "pass": bool(p95_ok and rms_ok),
            }
        )
    all_pass = bool(rep_checks) and all(r["pass"] for r in rep_checks)
    return {
        "status": "PASS" if all_pass else "FAIL",
        "pass": all_pass,
        "c0_tilt_abs_rms_deg": round(c0_rms, 4),
        "p95_floor_deg": 0.3,
        "reps": rep_checks,
    }


def judge_m3b(cand_bw: Dict[str, Any], c0_bw: Dict[str, Any]) -> Dict[str, Any]:
    """M3b: all reps pass on moving segments:
    - eff_feat: mean >= 0.90*C0 AND 5s P5 >= 0.80*C0
    - 2Hz band share (roll & pitch separately): <= 1.20*C0 + 0.02
    - drot: mean <= 1.20*C0 AND 5s P95 <= 1.50*C0
    """
    sc0 = c0_bw["summary"]
    th_eff_mean = 0.90 * sc0["eff_feat_mean"]["mean"]
    th_eff_p5 = 0.80 * sc0["eff_feat_5s_p5"]["mean"]
    th_2hz_r = 1.20 * sc0["band_2hz_roll_frac"]["mean"] + 0.02
    th_2hz_p = 1.20 * sc0["band_2hz_pitch_frac"]["mean"] + 0.02
    th_drot_mean = 1.20 * sc0["drot_mean_deg"]["mean"]
    th_drot_p95 = 1.50 * sc0["drot_5s_p95_deg"]["mean"]

    rep_checks = []
    for idx, rep in enumerate(cand_bw["reps"], 1):
        c_eff_m = bool(rep["eff_feat_mean"] >= th_eff_mean)
        c_eff_p5 = bool(rep["eff_feat_5s_p5"] >= th_eff_p5)
        c_2hz_r = bool(rep["band_2hz_roll_frac"] <= th_2hz_r)
        c_2hz_p = bool(rep["band_2hz_pitch_frac"] <= th_2hz_p)
        c_drot_m = bool(rep["drot_mean_deg"] <= th_drot_mean)
        c_drot_p95 = bool(rep["drot_5s_p95_deg"] <= th_drot_p95)
        rep_ok = bool(c_eff_m and c_eff_p5 and c_2hz_r and c_2hz_p and c_drot_m and c_drot_p95)
        rep_checks.append(
            {
                "rep": idx,
                "run_dir": rep["run_dir"],
                "eff_feat_mean": rep["eff_feat_mean"],
                "eff_feat_mean_pass": c_eff_m,
                "eff_feat_5s_p5": rep["eff_feat_5s_p5"],
                "eff_feat_5s_p5_pass": c_eff_p5,
                "band_2hz_roll_frac": rep["band_2hz_roll_frac"],
                "band_2hz_roll_pass": c_2hz_r,
                "band_2hz_pitch_frac": rep["band_2hz_pitch_frac"],
                "band_2hz_pitch_pass": c_2hz_p,
                "drot_mean_deg": rep["drot_mean_deg"],
                "drot_mean_pass": c_drot_m,
                "drot_5s_p95_deg": rep["drot_5s_p95_deg"],
                "drot_5s_p95_pass": c_drot_p95,
                "pass": rep_ok,
            }
        )
    all_pass = bool(rep_checks) and all(r["pass"] for r in rep_checks)
    return {
        "status": "PASS" if all_pass else "FAIL",
        "pass": all_pass,
        "thresholds": {
            "eff_feat_mean_min": round(th_eff_mean, 2),
            "eff_feat_5s_p5_min": round(th_eff_p5, 2),
            "band_2hz_roll_frac_max": round(th_2hz_r, 6),
            "band_2hz_pitch_frac_max": round(th_2hz_p, 6),
            "drot_mean_deg_max": round(th_drot_mean, 6),
            "drot_5s_p95_deg_max": round(th_drot_p95, 6),
        },
        "reps": rep_checks,
    }


def judge_ml_candidate(
    name: str,
    ml_bw: Dict[str, Any],
    c0_bw: Dict[str, Any],
    lv_bw: Optional[Dict[str, Any]],
) -> Dict[str, Any]:
    s_ml = ml_bw["summary"]
    s_c0 = c0_bw["summary"]
    l0_val = parse_l0_value(name)
    is_diagnostic_only = l0_val not in SELECTABLE_L0

    # M1: 4-DoF Z RMSE <= 0.5 * C0 (3-rep mean)
    z_ml = s_ml["yaw4dof_z_rmse_m"]["mean"]
    z_c0 = s_c0["yaw4dof_z_rmse_m"]["mean"]
    m1_ratio = z_ml / z_c0
    m1_pass = bool(z_ml <= 0.5 * z_c0)

    # M2: 100m RPE <= 1.05 * C0 AND 4-DoF XY <= 1.10 * C0 (3-rep mean)
    rpe_ml = s_ml["rpe_100m_m"]["mean"]
    rpe_c0 = s_c0["rpe_100m_m"]["mean"]
    xy_ml = s_ml["yaw4dof_xy_rmse_m"]["mean"]
    xy_c0 = s_c0["yaw4dof_xy_rmse_m"]["mean"]
    m2_rpe_ratio = rpe_ml / rpe_c0
    m2_xy_ratio = xy_ml / xy_c0
    m2_pass = bool((rpe_ml <= 1.05 * rpe_c0) and (xy_ml <= 1.10 * xy_c0))

    # M3a & M3b (all reps must pass)
    m3a = judge_m3a(ml_bw, c0_bw)
    m3b = judge_m3b(ml_bw, c0_bw)

    # M4 (non-blocking): standard Z <= 0.70*LV; floor branch if LV <= 0.20*C0: Z <= LV AND tilt_abs_rms <= 0.80*LV
    if lv_bw is not None:
        s_lv = lv_bw["summary"]
        z_lv = s_lv["yaw4dof_z_rmse_m"]["mean"]
        tilt_lv = s_lv["tilt_abs_rms_deg"]["mean"]
        tilt_ml = s_ml["tilt_abs_rms_deg"]["mean"]
        floor_branch = bool(z_lv <= 0.20 * z_c0)
        if floor_branch:
            m4_pass: Optional[bool] = bool((z_ml <= z_lv) and (tilt_ml <= 0.80 * tilt_lv))
            branch_name = "floor_lv_le_0.20_c0"
        else:
            m4_pass = bool(z_ml <= 0.70 * z_lv)
            branch_name = "standard_z_le_0.70_lv"
        m4_dict = {
            "status": "PASS" if m4_pass else "FAIL",
            "pass": m4_pass,
            "non_blocking": True,
            "branch": branch_name,
            "lv_over_c0_z": round(z_lv / z_c0, 4),
            "ml_z_m": round(z_ml, 4),
            "lv_z_m": round(z_lv, 4),
            "ml_over_lv_z": round(z_ml / z_lv, 4) if z_lv > 1e-12 else None,
            "ml_tilt_abs_rms_deg": round(tilt_ml, 4),
            "lv_tilt_abs_rms_deg": round(tilt_lv, 4),
            "ml_over_lv_tilt_abs": round(tilt_ml / tilt_lv, 4) if tilt_lv > 1e-12 else None,
            "note": "PASS" if m4_pass else "收益主要来自开机调平",
        }
    else:
        m4_dict = {
            "status": "PENDING_LV",
            "pass": None,
            "non_blocking": True,
            "branch": None,
            "note": "LV run not present",
        }

    gate_pass = bool(m1_pass and m2_pass and m3a["pass"] and m3b["pass"])
    return {
        "name": name,
        "L0_m": l0_val,
        "is_diagnostic_only": is_diagnostic_only,
        "n_reps": ml_bw["n_reps"],
        "z_mean_m": round(z_ml, 4),
        "z_min_m": round(s_ml["yaw4dof_z_rmse_m"]["min"], 4),
        "z_max_m": round(s_ml["yaw4dof_z_rmse_m"]["max"], 4),
        "z_range_m": round(s_ml["yaw4dof_z_rmse_m"]["range"], 4),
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
        "M3a": m3a,
        "M3b": m3b,
        "M4": m4_dict,
        "gates_m1_m2_m3a_m3b_pass": gate_pass,
    }


def select_l0(candidates: List[Dict[str, Any]], z_c0: float) -> Tuple[Optional[str], Dict[str, Any]]:
    """Select L0 in {100, 300} passing M1, M2, M3a, M3b; tie-breaker favors larger L0."""
    eligible = [
        c for c in candidates if (not c["is_diagnostic_only"]) and c["gates_m1_m2_m3a_m3b_pass"]
    ]
    if not eligible:
        return None, {
            "dev_set_pass": False,
            "reason": "L0 in {100, 300} 均未全部通过 M1/M2/M3a/M3b，判定开发集失败，不进入测试集",
            "eligible": [],
        }
    if len(eligible) == 1:
        chosen = eligible[0]
        return chosen["name"], {
            "dev_set_pass": True,
            "reason": f"仅 {chosen['name']} 通过 M1/M2/M3a/M3b",
            "eligible": [chosen["name"]],
        }
    # Both L100 and L300 passed
    eligible_by_z = sorted(eligible, key=lambda c: c["z_mean_m"])
    best_z = eligible_by_z[0]
    other = eligible_by_z[1]
    z_diff = abs(other["z_mean_m"] - best_z["z_mean_m"])
    tie_tol = max(0.05 * z_c0, best_z["z_range_m"])
    if z_diff <= tie_tol:
        chosen = max(eligible, key=lambda c: c["L0_m"] or 0)
        reason = (
            f"平局取大 L0：|ΔZ|={z_diff:.4f}m <= max(0.05*C0={0.05*z_c0:.4f}m, "
            f"极差={best_z['z_range_m']:.4f}m)={tie_tol:.4f}m，选 {chosen['name']}"
        )
    else:
        chosen = best_z
        reason = (
            f"Z 最小者优势超过平局阈：|ΔZ|={z_diff:.4f}m > {tie_tol:.4f}m，选 {chosen['name']}"
        )
    return chosen["name"], {
        "dev_set_pass": True,
        "reason": reason,
        "eligible": [c["name"] for c in eligible],
        "z_diff_m": round(z_diff, 4),
        "tie_tolerance_m": round(tie_tol, 4),
    }


def unpaired_metric_cmp(
    a_bw: Dict[str, Any],
    b_bw: Dict[str, Any],
    key: str,
    kind: str,
    lower_is_better: bool = True,
    tol: float = 0.05,
) -> Dict[str, Any]:
    """Unpaired mean difference + min-max ranges + 3-tier verdict (<=5% or range overlap -> 持平)."""
    sa = a_bw["summary"][key]
    sb = b_bw["summary"][key]
    a_mean, a_min, a_max = sa["mean"], sa["min"], sa["max"]
    b_mean, b_min, b_max = sb["mean"], sb["min"], sb["max"]
    diff = a_mean - b_mean
    rel_diff = (diff / b_mean) if abs(b_mean) > 1e-12 else float("nan")
    overlap = bool(max(a_min, b_min) <= min(a_max, b_max))
    within_tol = bool(math.isfinite(rel_diff) and abs(rel_diff) <= tol)

    if within_tol or overlap:
        tier = "持平" if kind == "z" else "常速工况下代理指标持平"
    else:
        if kind == "z":
            is_better = (a_mean < b_mean) if lower_is_better else (a_mean > b_mean)
            tier = "优于" if is_better else "劣于"
        else:
            # Strict phrasing rule for stability proxies: never say "稳定性优于 VAG"
            tier = "常速工况下代理指标更低" if a_mean < b_mean else "常速工况下代理指标更高"

    return {
        "a_mean": round(a_mean, 6),
        "a_min": round(a_min, 6),
        "a_max": round(a_max, 6),
        "b_mean": round(b_mean, 6),
        "b_min": round(b_min, 6),
        "b_max": round(b_max, 6),
        "diff_a_minus_b": round(diff, 6),
        "rel_diff_pct": round(rel_diff * 100.0, 2) if math.isfinite(rel_diff) else None,
        "range_overlap": overlap,
        "within_5pct": within_tol,
        "tier": tier,
    }


PROXY_CMP_KEYS = (
    ("band_2hz_roll_frac", "2Hz roll 占比", True),
    ("band_2hz_pitch_frac", "2Hz pitch 占比", True),
    ("drot_mean_deg", "姿态更新量均值 (deg)", True),
    ("drot_5s_p95_deg", "姿态更新量 5s P95 (deg)", True),
    ("eff_feat_mean", "有效特征数均值", False),
    ("eff_feat_5s_p5", "有效特征数 5s P5", False),
)


def build_vag_comparisons(
    ml_evals: Dict[str, Dict[str, Any]],
    lv_vag_entry: Optional[Tuple[str, Dict[str, Any]]],
    baselines_cfg: Dict[str, Any],
    selected_l0: Optional[str],
) -> Dict[str, Any]:
    """Build Group 1 (total w/ leveling vs VAG015/VAG050) and Group 2 (mechanism vs LV_VAG050)."""
    out: Dict[str, Any] = {
        "selected_L0": selected_l0,
        "method_note": (
            "非配对均值差 + 双方各自 3 次重复极差（min–max），仅反映单序列线程波动，不做显著性检验。"
            "差值在 ±5% 以内或极差区间重叠判持平。"
        ),
        "stability_phrasing_note": (
            "稳定性维度仅报告常速工况下代理指标更低/持平/更高，不作“稳定性优于 VAG”结论；"
            "抗失控能力留待测试集 HT2 裁定。"
        ),
        "group1_total_vs_vag": {},
        "group2_mechanism_vs_lv_vag050": {},
    }

    # Group 1 subjects: all ML candidates + LV_VAG050
    g1_subjects: List[Tuple[str, Dict[str, Any]]] = [
        (name, ev["Beltway1"]) for name, ev in ml_evals.items() if "Beltway1" in ev
    ]
    if lv_vag_entry is not None and "Beltway1" in lv_vag_entry[1]:
        g1_subjects.append((lv_vag_entry[0], lv_vag_entry[1]["Beltway1"]))

    for subj_name, subj_bw in g1_subjects:
        out["group1_total_vs_vag"][subj_name] = {}
        for vag_name in ("VAG015", "VAG050"):
            if vag_name not in baselines_cfg or "Beltway1" not in baselines_cfg[vag_name]:
                continue
            vag_bw = baselines_cfg[vag_name]["Beltway1"]
            z_cmp = unpaired_metric_cmp(subj_bw, vag_bw, "yaw4dof_z_rmse_m", kind="z", lower_is_better=True)
            proxies = {
                k: unpaired_metric_cmp(subj_bw, vag_bw, k, kind="proxy", lower_is_better=lib)
                for k, _, lib in PROXY_CMP_KEYS
            }
            out["group1_total_vs_vag"][subj_name][vag_name] = {
                "z_4dof": z_cmp,
                "stability_proxies": proxies,
            }

    # Group 2: ML candidates vs LV_VAG050 (same startup leveling)
    if lv_vag_entry is not None and "Beltway1" in lv_vag_entry[1]:
        lv_vag_name, lv_vag_ev = lv_vag_entry
        lv_vag_bw = lv_vag_ev["Beltway1"]
        for name, ev in ml_evals.items():
            if "Beltway1" not in ev:
                continue
            ml_bw = ev["Beltway1"]
            z_cmp = unpaired_metric_cmp(ml_bw, lv_vag_bw, "yaw4dof_z_rmse_m", kind="z", lower_is_better=True)
            proxies = {
                k: unpaired_metric_cmp(ml_bw, lv_vag_bw, k, kind="proxy", lower_is_better=lib)
                for k, _, lib in PROXY_CMP_KEYS
            }
            out["group2_mechanism_vs_lv_vag050"][name] = {
                "vs": lv_vag_name,
                "z_4dof": z_cmp,
                "stability_proxies": proxies,
            }

    return out


def compute_baselines(
    gt_cal: str = "odyssey",
    intervals: Optional[Dict[str, Tuple[Optional[float], Optional[float]]]] = None,
) -> Dict[str, Any]:
    out: Dict[str, Any] = {
        "host": "9950x",
        "gt_cal": gt_cal,
        "intervals": {
            seq: {"t_start": iv[0], "t_end": iv[1]} for seq, iv in (intervals or {}).items()
        },
        "configs": {},
    }
    for name, cfg_dir in BASELINE_MAP.items():
        out["configs"][name] = eval_config_dir(cfg_dir, gt_cal=gt_cal, intervals=intervals)

    # Sensitivity verification of M3b against VAG015 & VAG050 on Beltway1
    if "Beltway1" in out["configs"].get("C0", {}):
        c0_bw = out["configs"]["C0"]["Beltway1"]
        sens = {}
        for vname in ("VAG015", "VAG050"):
            if "Beltway1" in out["configs"].get(vname, {}):
                sens[vname] = judge_m3b(out["configs"][vname]["Beltway1"], c0_bw)
        out["m3b_sensitivity_check"] = sens
    return out


def build_markdown_summary(verdict: Dict[str, Any]) -> str:
    lines: List[str] = []
    lines.append("# M-lite 预注册判据与 VAG 对比摘要（锁定版 PRELOCK_MLITE.md）")
    lines.append("")
    lines.append(f"- 主机：`9950x`（容器 `lio-lab`），外参：`--gt-cal {verdict['gt_cal']}`")
    lines.append(f"- 数据目录：`{verdict['mlite_root']}`")
    bw_iv = verdict.get("intervals", {}).get("Beltway1", {})
    lines.append(
        f"- Beltway1 统一区间：`[{bw_iv.get('t_start')}, {bw_iv.get('t_end')}]` "
        f"（t0_lv 来源：`{bw_iv.get('t0_lv_source')}`）"
    )
    if verdict.get("is_smoke_test"):
        lines.append("- **注意：本次为 `_fake` 冒烟运行，非真实 M-lite 结果。**")
    lines.append("")

    lines.append("## 1. Beltway1 判据（M1–M4）")
    lines.append("| 候选 | 角色 | reps | Z mean [min, max] (m) | M1 | M2 | M3a (全3次) | M3b (全3次) | M4 (非阻断) | 选中 |")
    lines.append("| --- | --- | ---: | --- | --- | --- | --- | --- | --- | --- |")
    for c in verdict["candidates"]:
        role = "诊断" if c["is_diagnostic_only"] else "选参"
        z_str = f"{c['z_mean_m']:.3f} [{c['z_min_m']:.3f}, {c['z_max_m']:.3f}]"
        m1 = f"{c['M1']['status']} ({c['M1']['ratio_ml_over_c0']:.3f}x)"
        m2 = f"{c['M2']['status']} (RPE {c['M2']['rpe100_ratio']:.3f}x, XY {c['M2']['xy_ratio']:.3f}x)"
        m3a = c["M3a"]["status"]
        m3b = c["M3b"]["status"]
        m4 = f"{c['M4']['status']}" + (f" ({c['M4']['note']})" if c["M4"]["status"] == "FAIL" else "")
        sel = "YES" if c["name"] == verdict.get("selected_L0") else "NO"
        lines.append(f"| {c['name']} | {role} | {c['n_reps']} | {z_str} | {m1} | {m2} | {m3a} | {m3b} | {m4} | {sel} |")
    lines.append("")
    sel_info = verdict.get("selection", {})
    lines.append(
        f"- **L0 选择结果**：`{verdict.get('selected_L0')}`；**开发集通过**：`{sel_info.get('dev_set_pass')}`"
    )
    lines.append(f"- **选择理由**：{sel_info.get('reason')}")
    lines.append("")

    vc = verdict.get("vag_comparison", {})
    g1 = vc.get("group1_total_vs_vag", {})
    if g1:
        lines.append("## 2. Beltway1 与 VAG 对比 — 组 1：含调平的总表现（ML & LV_VAG050 vs VAG015 / VAG050）")
        lines.append("| 候选 | vs VAG | Z 均差 (m) | 候选 Z [min, max] | VAG Z [min, max] | Z 判定 | 2Hz pitch 代理 | drot 均值代理 | eff_feat 均值代理 |")
        lines.append("| --- | --- | ---: | --- | --- | --- | --- | --- | --- |")
        for subj, vmap in g1.items():
            for vn, block in vmap.items():
                zc = block["z_4dof"]
                pr = block["stability_proxies"]
                lines.append(
                    f"| {subj} | {vn} | {zc['diff_a_minus_b']:+.3f} ({zc['rel_diff_pct']:+.1f}%) | "
                    f"[{zc['a_min']:.3f}, {zc['a_max']:.3f}] | [{zc['b_min']:.3f}, {zc['b_max']:.3f}] | "
                    f"{zc['tier']} | {pr['band_2hz_pitch_frac']['tier']} | "
                    f"{pr['drot_mean_deg']['tier']} | {pr['eff_feat_mean']['tier']} |"
                )
        lines.append("")

    g2 = vc.get("group2_mechanism_vs_lv_vag050", {})
    if g2:
        lines.append("## 3. Beltway1 与 VAG 对比 — 组 2：同样调平下的机制表现（ML vs LV_VAG050）")
        lines.append("| 候选 | vs | Z 均差 (m) | 候选 Z [min, max] | LV_VAG050 Z [min, max] | Z 判定 | 2Hz pitch 代理 | drot 均值代理 | eff_feat 均值代理 |")
        lines.append("| --- | --- | ---: | --- | --- | --- | --- | --- | --- |")
        for subj, block in g2.items():
            zc = block["z_4dof"]
            pr = block["stability_proxies"]
            lines.append(
                f"| {subj} | {block['vs']} | {zc['diff_a_minus_b']:+.3f} ({zc['rel_diff_pct']:+.1f}%) | "
                f"[{zc['a_min']:.3f}, {zc['a_max']:.3f}] | [{zc['b_min']:.3f}, {zc['b_max']:.3f}] | "
                f"{zc['tier']} | {pr['band_2hz_pitch_frac']['tier']} | "
                f"{pr['drot_mean_deg']['tier']} | {pr['eff_feat_mean']['tier']} |"
            )
        lines.append("")

    if vc:
        lines.append(f"- **说明**：{vc.get('method_note')}")
        lines.append(f"- **稳定性措辞限制**：{vc.get('stability_phrasing_note')}")
        lines.append("")

    pg1 = verdict.get("pg1_report_only", {})
    if pg1:
        lines.append("## 4. ParkingGarage1（仅报告竖直与倾角类指标，不下结论、不参与选参）")
        lines.append("| 配置 | reps | 4-DoF Z mean [min, max] (m) | tilt_abs RMS (deg) | tilt_abs P95 h1/h2 (deg) |")
        lines.append("| --- | ---: | --- | ---: | --- |")
        for cname, s in pg1.items():
            lines.append(
                f"| {cname} | {s['n_reps']} | {s['yaw4dof_z_rmse_m']:.3f} "
                f"[{s['yaw4dof_z_min_m']:.3f}, {s['yaw4dof_z_max_m']:.3f}] | "
                f"{s['tilt_abs_rms_deg']:.3f} | {s['tilt_abs_p95_h1_deg']:.3f} / {s['tilt_abs_p95_h2_deg']:.3f} |"
            )
        lines.append("")

    return "\n".join(lines)


def main() -> None:
    p = argparse.ArgumentParser(description="M-lite locked pre-registered judge (PRELOCK_MLITE.md)")
    p.add_argument("--mlite-root", type=pathlib.Path, default=DEFAULT_MLITE_DIR)
    p.add_argument("--baselines-json", type=pathlib.Path, default=DEFAULT_MLITE_DIR / "baselines_v2.json")
    p.add_argument("--baselines-only", action="store_true", help="Compute C0/VAG015/VAG050 + M3b sensitivity check and exit")
    p.add_argument("--verdict-json", type=pathlib.Path, default=DEFAULT_MLITE_DIR / "verdict.json")
    p.add_argument("--summary-md", type=pathlib.Path, default=DEFAULT_MLITE_DIR / "verdict_summary.md")
    p.add_argument("--gt-cal", choices=["odyssey"], default="odyssey")
    args = p.parse_args()

    if args.baselines_only:
        # Compute common t_end across step1 baselines per seq; t_start=None (no LV yet)
        intervals: Dict[str, Tuple[Optional[float], Optional[float]]] = {}
        for seq in DEV_SEQS:
            all_reps = []
            for cfg_dir in BASELINE_MAP.values():
                all_reps.extend(find_rep_dirs(cfg_dir / seq))
            intervals[seq] = (None, compute_common_t_end(all_reps))
        baselines = compute_baselines(gt_cal=args.gt_cal, intervals=intervals)
        args.baselines_json.parent.mkdir(parents=True, exist_ok=True)
        args.baselines_json.write_text(json.dumps(baselines, indent=2, ensure_ascii=False) + "\n")
        print(f"Wrote baselines to {args.baselines_json}")
        for vn, res in baselines.get("m3b_sensitivity_check", {}).items():
            print(f"  M3b sensitivity [{vn}]: {res['status']}")
        return

    lv_entry, lv_vag_entry, ml_entries = discover_mlite_configs(args.mlite_root)
    if not ml_entries:
        raise RuntimeError(f"No ML* candidate directories found under {args.mlite_root}")

    # Determine unified [t0_lv, t_end] per sequence across ALL configs (baselines + LV + LV_VAG050 + ML_*)
    intervals_meta: Dict[str, Dict[str, Any]] = {}
    intervals: Dict[str, Tuple[Optional[float], Optional[float]]] = {}
    for seq in DEV_SEQS:
        t0_lv, t0_src = extract_t0_lv_for_seq(lv_entry[1] if lv_entry else None, seq)
        all_reps: List[pathlib.Path] = []
        for cfg_dir in BASELINE_MAP.values():
            all_reps.extend(find_rep_dirs(cfg_dir / seq))
        if lv_entry:
            all_reps.extend(find_rep_dirs(lv_entry[1] / seq))
        if lv_vag_entry:
            all_reps.extend(find_rep_dirs(lv_vag_entry[1] / seq))
        for _, cdir in ml_entries:
            all_reps.extend(find_rep_dirs(cdir / seq))
        t_end = compute_common_t_end(all_reps)
        intervals[seq] = (t0_lv, t_end)
        intervals_meta[seq] = {"t_start": t0_lv, "t_end": t_end, "t0_lv_source": t0_src}

    # Recompute baselines (C0, VAG015, VAG050) on exact unified [t0_lv, t_end]
    baselines = compute_baselines(gt_cal=args.gt_cal, intervals=intervals)
    lv_eval = eval_config_dir(lv_entry[1], gt_cal=args.gt_cal, intervals=intervals) if lv_entry else None
    lv_vag_eval = (
        eval_config_dir(lv_vag_entry[1], gt_cal=args.gt_cal, intervals=intervals)
        if lv_vag_entry
        else None
    )
    ml_evals = {
        name: eval_config_dir(cdir, gt_cal=args.gt_cal, intervals=intervals)
        for name, cdir in ml_entries
    }

    c0_bw = baselines["configs"]["C0"]["Beltway1"]
    lv_bw = lv_eval.get("Beltway1") if lv_eval else None

    candidates = []
    for name, ev_map in ml_evals.items():
        if "Beltway1" not in ev_map:
            continue
        candidates.append(judge_ml_candidate(name, ev_map["Beltway1"], c0_bw, lv_bw))

    selected_l0, sel_info = select_l0(candidates, c0_bw["summary"]["yaw4dof_z_rmse_m"]["mean"])

    vag_cmp = build_vag_comparisons(
        ml_evals=ml_evals,
        lv_vag_entry=(lv_vag_entry[0], lv_vag_eval) if (lv_vag_entry and lv_vag_eval) else None,
        baselines_cfg=baselines["configs"],
        selected_l0=selected_l0,
    )

    # PG1 report-only (vertical & tilt_abs metrics only, no verdict, no selection)
    pg1_report: Dict[str, Any] = {}
    def _add_pg1(cname: str, ev_map: Optional[Dict[str, Any]]) -> None:
        if ev_map and "ParkingGarage1" in ev_map:
            pg = ev_map["ParkingGarage1"]
            s = pg["summary"]
            pg1_report[cname] = {
                "n_reps": pg["n_reps"],
                "yaw4dof_z_rmse_m": round(s["yaw4dof_z_rmse_m"]["mean"], 4),
                "yaw4dof_z_min_m": round(s["yaw4dof_z_rmse_m"]["min"], 4),
                "yaw4dof_z_max_m": round(s["yaw4dof_z_rmse_m"]["max"], 4),
                "tilt_abs_rms_deg": round(s["tilt_abs_rms_deg"]["mean"], 4),
                "tilt_abs_p95_h1_deg": round(s["tilt_abs_p95_h1_deg"]["mean"], 4),
                "tilt_abs_p95_h2_deg": round(s["tilt_abs_p95_h2_deg"]["mean"], 4),
            }

    for bname in ("C0", "VAG015", "VAG050"):
        _add_pg1(bname, baselines["configs"].get(bname))
    if lv_entry:
        _add_pg1(lv_entry[0], lv_eval)
    if lv_vag_entry:
        _add_pg1(lv_vag_entry[0], lv_vag_eval)
    for name, ev_map in ml_evals.items():
        _add_pg1(name, ev_map)

    verdict = {
        "host": "9950x",
        "prelock_spec": "experiments/mlite/prelock/PRELOCK_MLITE.md",
        "gt_cal": args.gt_cal,
        "mlite_root": str(args.mlite_root),
        "is_smoke_test": "_fake" in str(args.mlite_root),
        "intervals": intervals_meta,
        "lv_present": lv_bw is not None,
        "lv_vag050_present": bool(lv_vag_eval and "Beltway1" in lv_vag_eval),
        "candidates": candidates,
        "selected_L0": selected_l0,
        "selection": sel_info,
        "vag_comparison": vag_cmp,
        "pg1_report_only": pg1_report,
        "baselines_on_unified_interval": baselines["configs"],
        "lv_metrics": lv_eval,
        "lv_vag050_metrics": lv_vag_eval,
        "ml_metrics": ml_evals,
    }

    args.verdict_json.parent.mkdir(parents=True, exist_ok=True)
    args.verdict_json.write_text(json.dumps(verdict, indent=2, ensure_ascii=False) + "\n")
    md_text = build_markdown_summary(verdict)
    args.summary_md.write_text(md_text + "\n")
    print(f"Wrote verdict to {args.verdict_json} and summary to {args.summary_md}")


if __name__ == "__main__":
    main()
