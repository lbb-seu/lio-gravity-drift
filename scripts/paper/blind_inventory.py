#!/usr/bin/env python3
"""Read-only blind-test dataset inventory & static-segment checker on 9950x.

Strictly read-only w.r.t. datasets:
- NEVER reads GT trajectory files (lidar_poses_ref.txt, applanix/*_poses.csv,
  applanix/gps_post_process.csv, or Newer College ground_truth*).
- Reads only metadata, primary IMU (first 30 s for start check + full IMU for >=5 s
  static segments), first 30 s GNSS (Odyssey navsatfix.txt, for latitude + speed
  cross-check), and 1D wheel encoder pulses (Boreas applanix/dmi.csv, for rough
  mileage + first 30 s speed cross-check).
"""

import json
import math
import os
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

REPO_ROOT = Path("/home/lbb/container_home/lio-gravity-drift")
SATA_ROOT = Path("/mnt/sata/datasets")
NVME_ROOT = Path("/mnt/nvme")
OUT_DIR = REPO_ROOT / "outputs/paper/blind_inventory"


def local_gravity(lat_deg: float, alt_m: float = 0.0) -> float:
    """WGS84 / Somigliana normal gravity with free-air altitude correction."""
    s2 = math.sin(math.radians(lat_deg)) ** 2
    g0 = 9.7803253359 * (1.0 + 0.00193185265241 * s2) / math.sqrt(1.0 - 0.00669437999013 * s2)
    return g0 - 3.086e-6 * alt_m


# Odyssey m300 repo-locked white noise (N_g = 0.15 deg/sqrt(h) at 250 Hz, see scripts/ie_v2/t0d_narrow_replay.py)
ODYSSEY_NG_DPRTH = 0.15
ODYSSEY_GYR_COV = (ODYSSEY_NG_DPRTH * math.pi / 180.0 / 60.0) ** 2
ODYSSEY_SIGMA_WHITE_SPEC = math.sqrt(ODYSSEY_GYR_COV * 250.0)  # 6.900e-4 rad/s

# Boreas-RT known Toronto/GTA latitude (~43.7 deg N, alt ~150 m) — avoids opening gps_post_process.csv
BOREAS_LAT_DEG = 43.7
BOREAS_ALT_M = 150.0
# Applanix POS LV 4096 PPR DMI with wheel_radius = 0.34 m (from calib/misc_calibrations.yaml)
BOREAS_DMI_PPR = 4096.0
BOREAS_DMI_MOD = 2 ** 24  # 16777216 (24-bit pulse counter)

BOREAS_ALIASES = {
    "boreas-2024-12-04-14-28": "tunnel",
    "boreas-2024-12-04-11-45": "skyway",
    "boreas-2025-07-18-16-24": "freeway",
}


def estimate_quiet_white_noise(t: np.ndarray, w: np.ndarray, fs: float) -> Tuple[float, List[float]]:
    """Estimate per-sample gyro white noise (rad/s) via diff-MAD on quietest 1 s blocks."""
    step = max(1, int(round(fs)))
    n_blocks = len(t) // step
    if n_blocks < 1:
        dw = np.diff(w, axis=0)
        sig = np.median(np.abs(dw), axis=0) * 1.4826 / math.sqrt(2.0)
        return float(sig.max()), [float(x) for x in sig]
    w_trim = w[: n_blocks * step].reshape(n_blocks, step, 3)
    b_std = w_trim.std(axis=1).max(axis=1)
    k = min(5, max(2, n_blocks))
    quiet_idx = np.argsort(b_std)[:k]
    sigs = []
    for idx in quiet_idx:
        blk = w_trim[idx]
        dw = np.diff(blk, axis=0)
        sigs.append(np.median(np.abs(dw), axis=0) * 1.4826 / math.sqrt(2.0))
    med_sig = np.median(np.array(sigs), axis=0)
    return float(med_sig.max()), [float(x) for x in med_sig]


def detect_static_segments(
    t_rel: np.ndarray,
    w: np.ndarray,
    f: np.ndarray,
    fs: float,
    sigma_white: float,
    g_local: float,
    step_s: float = 0.05,
    win_s: float = 1.0,
    f_tol: float = 0.05,
    raw_gap_intervals: Optional[List[Tuple[float, float]]] = None,
    t_end: Optional[float] = None,
) -> Dict[str, Any]:
    """Detect continuous static start from t=0 and all >=5 s static segments (IMU only)."""
    thresh_w = 3.0 * sigma_white
    t_max = float(t_rel[-1]) if t_end is None else min(float(t_rel[-1]), float(t_end))
    if t_max < win_s:
        return {
            "sigma_white_rad_s": sigma_white,
            "thresh_3sigma_rad_s": thresh_w,
            "g_local_m_s2": g_local,
            "initial_static_s": 0.0,
            "static_segments_ge5s": [],
            "first_30s_static_intervals": [],
        }

    w_med = np.median(w, axis=0)
    w0 = w - w_med
    W1 = np.vstack([np.zeros((1, 3)), np.cumsum(w0, axis=0)])
    W2 = np.vstack([np.zeros((1, 3)), np.cumsum(w0 * w0, axis=0)])
    F1 = np.vstack([np.zeros((1, 3)), np.cumsum(f, axis=0)])

    starts = np.arange(0.0, max(0.0, t_max - win_s) + 1e-9, step_s)
    i0 = np.searchsorted(t_rel, starts, side="left")
    i1 = np.searchsorted(t_rel, starts + win_s, side="left")
    counts = i1 - i0
    min_cnt = max(10, int(0.8 * fs * win_s))
    valid_cnt = counts >= min_cnt

    safe_cnt = np.where(counts > 0, counts, 1)[:, None]
    w_mean = (W1[i1] - W1[i0]) / safe_cnt
    w_var = np.maximum(0.0, (W2[i1] - W2[i0]) / safe_cnt - w_mean * w_mean)
    w_std_max = np.sqrt(w_var).max(axis=1)

    f_mean = (F1[i1] - F1[i0]) / safe_cnt
    f_norm = np.linalg.norm(f_mean, axis=1)
    f_err = np.abs(f_norm - g_local)

    is_stat = valid_cnt & (w_std_max < thresh_w) & (f_err < f_tol)

    if raw_gap_intervals:
        for gs, ge in raw_gap_intervals:
            overlap = (starts < ge) & ((starts + win_s) > gs)
            is_stat &= ~overlap

    runs: List[Tuple[int, int]] = []
    in_run = False
    r0 = 0
    for idx, val in enumerate(is_stat):
        if val and not in_run:
            in_run = True
            r0 = idx
        elif not val and in_run:
            runs.append((r0, idx - 1))
            in_run = False
    if in_run:
        runs.append((r0, len(is_stat) - 1))

    init_static_s = 0.0
    if runs and runs[0][0] == 0:
        init_static_s = round(float(starts[runs[0][1]] + win_s), 2)

    first_30s = []
    for a, b in runs:
        s0 = float(starts[a])
        s1 = float(starts[b] + win_s)
        if s0 < 30.0:
            first_30s.append({
                "start_s": round(s0, 2),
                "end_s": round(min(s1, 30.0), 2),
                "dur_s": round(min(s1, 30.0) - s0, 2),
            })

    segs_ge5 = []
    for a, b in runs:
        s0 = float(starts[a])
        s1 = float(starts[b] + win_s)
        dur = s1 - s0
        if dur >= 5.0 - 1e-6:
            j0 = int(np.searchsorted(t_rel, s0, side="left"))
            j1 = int(np.searchsorted(t_rel, s1, side="right"))
            seg_w_std_max = float(w_std_max[a : b + 1].max())
            seg_f_norm_mean = float(np.linalg.norm(f[j0:j1].mean(axis=0))) if j1 > j0 else float("nan")
            segs_ge5.append({
                "start_s": round(s0, 2),
                "end_s": round(s1, 2),
                "dur_s": round(dur, 2),
                "max_1s_w_std_rad_s": round(seg_w_std_max, 6),
                "mean_f_norm_m_s2": round(seg_f_norm_mean, 4),
            })

    return {
        "sigma_white_rad_s": round(sigma_white, 6),
        "thresh_3sigma_rad_s": round(thresh_w, 6),
        "g_local_m_s2": round(g_local, 4),
        "initial_static_s": init_static_s,
        "static_segments_ge5s": segs_ge5,
        "first_30s_static_intervals": first_30s,
    }


def classify_verdict(init_static_s: float, segs_ge5: List[Dict[str, Any]]) -> str:
    if init_static_s >= 2.0:
        return "静止起步 ≥ 2 s，可直接用"
    if len(segs_ge5) > 0:
        return "需温启动（有其他静止段可供预标定）"
    return "无可用静止段"


def parse_odyssey_summary(path: Path) -> Dict[str, Optional[float]]:
    dur = None
    dist = None
    with open(path) as f:
        for line in f:
            if "Duration" in line:
                dur = float(line.split(":")[-1].strip())
            elif "Total Distance" in line:
                dist = float(line.split(":")[-1].strip())
    return {"duration_s": dur, "distance_m": dist}


def load_odyssey_m300(path: Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    ts, ws, fs_arr = [], [], []
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 17:
                continue
            ts.append(int(p[0]))
            ws.append((float(p[8]), float(p[9]), float(p[10])))
            fs_arr.append((float(p[14]), float(p[15]), float(p[16])))
    t_ns = np.array(ts, dtype=np.int64)
    return t_ns, np.array(ws, dtype=np.float64), np.array(fs_arr, dtype=np.float64)


def load_odyssey_navsatfix_first30s(path: Path, t_ref_ns: int) -> Dict[str, Any]:
    """Read ONLY first 30 s of navsatfix.txt for latitude + GNSS speed cross-check."""
    rows = []
    t_cut_ns = t_ref_ns + int(31.0 * 1e9)
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 4:
                continue
            t_ns = int(p[0])
            if t_ns > t_cut_ns:
                break
            rows.append((t_ns, float(p[1]), float(p[2]), float(p[3])))
    arr = np.array(rows, dtype=np.float64)
    lat0, lon0, alt0 = float(arr[0, 1]), float(arr[0, 2]), float(arr[0, 3])
    t_rel = (arr[:, 0] - t_ref_ns) * 1e-9
    er = 6378137.0
    x = math.cos(math.radians(lat0)) * np.radians(arr[:, 2] - lon0) * er
    y = np.radians(arr[:, 1] - lat0) * er
    starts = np.arange(0.0, 29.01, 0.1)
    i0 = np.clip(np.searchsorted(t_rel, starts, side="left"), 0, len(t_rel) - 1)
    i1 = np.clip(np.searchsorted(t_rel, starts + 1.0, side="left"), 0, len(t_rel) - 1)
    dt = np.maximum(t_rel[i1] - t_rel[i0], 1e-6)
    v = np.hypot(x[i1] - x[i0], y[i1] - y[i0]) / dt
    gnss_static_s = 0.0
    if v[0] < 0.05:
        bad = np.where(v >= 0.05)[0]
        if len(bad) == 0:
            gnss_static_s = 30.0
        else:
            gnss_static_s = round(float(starts[bad[0] - 1] + 1.0) if bad[0] > 0 else 0.0, 2)
    return {
        "lat_deg": round(lat0, 4),
        "lon_deg": round(lon0, 4),
        "alt_m": round(alt0, 1),
        "gnss_initial_static_v005_s": gnss_static_s,
        "gnss_speed_0_1s_m_s": round(float(v[0]), 3),
    }


def load_boreas_dmu(path: Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    ts, ws, fs_arr = [], [], []
    with open(path) as fh:
        next(fh)
        for line in fh:
            p = line.strip().split(",")
            if len(p) < 7:
                continue
            ts.append(int(p[0]))
            ws.append((float(p[1]), float(p[2]), float(p[3])))
            fs_arr.append((float(p[4]), float(p[5]), float(p[6])))
    t_ns = np.array(ts, dtype=np.int64)
    order = np.argsort(t_ns, kind="stable")
    return t_ns[order], np.array(ws, dtype=np.float64)[order], np.array(fs_arr, dtype=np.float64)[order]


def get_boreas_raw_gaps(raw_csv: Path, t_ref_ns: int, gap_thresh_s: float = 0.2) -> List[Tuple[float, float]]:
    ts = []
    with open(raw_csv) as fh:
        next(fh)
        for line in fh:
            p = line.split(",", 1)
            if p and p[0].strip():
                ts.append(int(p[0]))
    t_ns = np.sort(np.array(ts, dtype=np.int64))
    dt = np.diff(t_ns) * 1e-9
    idx = np.where(dt > gap_thresh_s)[0]
    return [((t_ns[i] - t_ref_ns) * 1e-9, (t_ns[i + 1] - t_ref_ns) * 1e-9) for i in idx]


def analyze_boreas_dmi(dmi_csv: Path, t_l0_s: float, t_l1_s: float, wheel_radius_m: float) -> Dict[str, Any]:
    """Read 1D wheel pulse counter (not GT) for rough total distance & first-30s speed."""
    ppm = BOREAS_DMI_PPR / (2.0 * math.pi * wheel_radius_m)
    ts, pcs = [], []
    with open(dmi_csv) as fh:
        next(fh)
        for line in fh:
            p = line.strip().split(",")
            if len(p) < 2:
                continue
            t = float(p[0])
            if t_l0_s - 0.5 <= t <= t_l1_s + 0.5:
                ts.append(t)
                pcs.append(int(p[1]))
    ts_a = np.array(ts, dtype=np.float64)
    pc_a = np.array(pcs, dtype=np.int64)
    in_win = (ts_a >= t_l0_s) & (ts_a <= t_l1_s)
    tw, pw = ts_a[in_win], pc_a[in_win]
    dpc = np.diff(pw)
    dpc = (dpc + BOREAS_DMI_MOD // 2) % BOREAS_DMI_MOD - BOREAS_DMI_MOD // 2
    total_dist_m = float(np.sum(np.abs(dpc)) / ppm)

    t_rel = tw - t_l0_s
    m30 = t_rel <= 31.0
    t30, p30 = t_rel[m30], pw[m30]
    p30_unwrap = np.concatenate([[0], np.cumsum((np.diff(p30) + BOREAS_DMI_MOD // 2) % BOREAS_DMI_MOD - BOREAS_DMI_MOD // 2)])
    starts = np.arange(0.0, 29.01, 0.1)
    i0 = np.clip(np.searchsorted(t30, starts, side="left"), 0, len(t30) - 1)
    i1 = np.clip(np.searchsorted(t30, starts + 1.0, side="left"), 0, len(t30) - 1)
    dt = np.maximum(t30[i1] - t30[i0], 1e-6)
    v = np.abs(p30_unwrap[i1] - p30_unwrap[i0]) / (ppm * dt)
    dmi_static_s = 0.0
    if v[0] < 0.05:
        bad = np.where(v >= 0.05)[0]
        if len(bad) == 0:
            dmi_static_s = 30.0
        else:
            dmi_static_s = round(float(starts[bad[0] - 1] + 1.0) if bad[0] > 0 else 0.0, 2)
    return {
        "dmi_estimated_distance_m": round(total_dist_m, 1),
        "dmi_pulses_per_m": round(ppm, 2),
        "dmi_initial_static_v005_s": dmi_static_s,
        "dmi_speed_0_1s_m_s": round(float(v[0]), 3),
    }


def audit_repo_usage() -> Dict[str, Any]:
    """Scan outputs/, configs/, experiments/ (incl. prelock*) for actual LIO runs vs mentions."""
    outputs_runs: Dict[str, List[str]] = {}
    for p in REPO_ROOT.glob("outputs/**/run_meta.json"):
        try:
            d = json.loads(p.read_text(errors="ignore"))
        except Exception:
            continue
        rel = p.relative_to(REPO_ROOT)
        exp_tag = rel.parts[1]
        seq = d.get("seq") or d.get("sequence") or d.get("seq_name") or ""
        if seq:
            outputs_runs.setdefault(seq, []).append(exp_tag)
    outputs_runs = {k: sorted(set(v)) for k, v in outputs_runs.items()}

    hist_runs: Dict[str, List[str]] = {}
    p_base = REPO_ROOT / "experiments/odyssey-baselines/ALL_SUMMARY.json"
    if p_base.exists():
        for row in json.loads(p_base.read_text()):
            s = row.get("seq")
            if s:
                hist_runs.setdefault(s, []).append(f"odyssey-baselines({row.get('algo')})")
    p_vag = REPO_ROOT / "experiments/vag-online/ALL_SUMMARY.json"
    if p_vag.exists():
        for row in json.loads(p_vag.read_text()).get("odyssey", []):
            lbl = row.get("label", "")
            s = lbl.split(" ")[0]
            if s:
                hist_runs.setdefault(s, []).append(f"vag-online({lbl})")
    p_hw = REPO_ROOT / "experiments/highway-blind/official_metrics_ours.json"
    if p_hw.exists():
        for s, algos in json.loads(p_hw.read_text()).items():
            if s in ("Highway1", "HighwayTunnel2"):
                hist_runs.setdefault(s, []).append(f"highway-blind({','.join(algos.keys())})")
            else:
                hist_runs.setdefault(s, []).append(f"highway-blind/official_metrics_ours({','.join(algos.keys())})")
    hist_runs = {k: sorted(set(v)) for k, v in hist_runs.items()}

    targets = [
        "Beltway1", "CountryRoad1", "ForestRoad1", "Highway1", "HighwayTunnel2",
        "InnerCity1", "ParkingGarage1", "Suburb1",
        "boreas-2024-12-04-14-28", "boreas-2024-12-04-11-45", "boreas-2025-07-18-16-24",
        "skyway", "freeway", "Boreas_tunnel", "mulran", "newer_college",
    ]
    config_hits: Dict[str, List[str]] = {t: [] for t in targets}
    prelock_hits: Dict[str, List[str]] = {t: [] for t in targets}

    for cfg in REPO_ROOT.glob("configs/**/*"):
        if cfg.is_file() and cfg.stat().st_size < 1_000_000:
            txt = cfg.read_text(errors="ignore")
            rel = str(cfg.relative_to(REPO_ROOT))
            for t in targets:
                if t.lower() in rel.lower() or t.lower() in txt.lower():
                    config_hits[t].append(rel)

    for pl in list(REPO_ROOT.glob("experiments/**/prelock/**/*")) + list(REPO_ROOT.glob("outputs/**/PRELOCK*")):
        if pl.is_file() and pl.stat().st_size < 1_000_000:
            txt = pl.read_text(errors="ignore")
            rel = str(pl.relative_to(REPO_ROOT))
            for t in targets:
                if t.lower() in rel.lower() or t.lower() in txt.lower():
                    prelock_hits[t].append(rel)

    return {
        "outputs_run_meta": outputs_runs,
        "historical_experiments": hist_runs,
        "config_hits": {k: sorted(set(v)) for k, v in config_hits.items() if v},
        "prelock_hits": {k: sorted(set(v)) for k, v in prelock_hits.items() if v},
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    usage = audit_repo_usage()
    sequences: List[Dict[str, Any]] = []

    # --- 1. Odyssey (/mnt/sata/datasets/odyssey) ---
    od_root = SATA_ROOT / "odyssey"
    od_seqs = sorted(
        d.name for d in od_root.iterdir()
        if d.is_dir() and (d / "metadata/summary_statistics.txt").exists()
    )
    for seq in od_seqs:
        sdir = od_root / seq
        meta = parse_odyssey_summary(sdir / "metadata/summary_statistics.txt")
        with open(sdir / "metadata/lidar_timestamps.txt") as fh:
            lid_lines = [l.strip() for l in fh if l.strip()]
        t_lid0_ns = int(lid_lines[0])
        t_lid1_ns = int(lid_lines[-1])
        n_scans = len(lid_lines)

        nav30 = load_odyssey_navsatfix_first30s(sdir / "refsys/navsatfix.txt", t_lid0_ns)
        g_loc = local_gravity(nav30["lat_deg"], nav30["alt_m"])

        t_imu_ns, w, f = load_odyssey_m300(sdir / "m300/imu.txt")
        fs = round(1.0 / float(np.median(np.diff(t_imu_ns)) * 1e-9), 1)
        t_rel_lid = (t_imu_ns - t_lid0_ns) * 1e-9
        t_rel_imu = (t_imu_ns - t_imu_ns[0]) * 1e-9

        lid_dur_s = (t_lid1_ns - t_lid0_ns) * 1e-9
        emp_sig_max, emp_sig_xyz = estimate_quiet_white_noise(t_rel_lid, w, fs)
        stat_spec = detect_static_segments(t_rel_lid, w, f, fs, ODYSSEY_SIGMA_WHITE_SPEC, g_loc, t_end=lid_dur_s)
        stat_emp = detect_static_segments(t_rel_lid, w, f, fs, emp_sig_max, g_loc, t_end=lid_dur_s)
        stat_imu0 = detect_static_segments(t_rel_imu, w, f, fs, ODYSSEY_SIGMA_WHITE_SPEC, g_loc, t_end=lid_dur_s)

        has_official_gt = (sdir / "refsys/lidar_poses_ref.txt").exists()
        rebuilt_gt_path = Path("/home/lbb/container_home/lio/work/paper-odyssey/gt_reconstructed") / f"{seq}_lidar_poses_ref.txt"
        has_rebuilt_gt = rebuilt_gt_path.exists()
        has_ref_imu = (sdir / "refsys/imu.txt").exists()

        verdict = classify_verdict(stat_spec["initial_static_s"], stat_spec["static_segments_ge5s"])
        verdict_emp = classify_verdict(stat_emp["initial_static_s"], stat_emp["static_segments_ge5s"])

        out_exps = usage["outputs_run_meta"].get(seq, [])
        hist_exps = usage["historical_experiments"].get(seq, [])
        role = (
            "开发集（禁止作盲测）" if seq in ("Beltway1", "ParkingGarage1")
            else ("已消耗（VAG-final 冻结测试 + 历史基线）" if seq == "HighwayTunnel2"
                  else "历史基线/旧VAG已跑过，VAG-final/IE-v2 未跑过")
        )

        sequences.append({
            "dataset": "odyssey",
            "sequence": seq,
            "path": str(sdir),
            "sensors": {
                "lidar": "Ouster OS1-128 rev.7 (10 Hz, 128-beam)",
                "primary_imu": f"iMAR iNAT M300-TLE-LN1 ({fs:.0f} Hz, automotive MEMS, m300/imu.txt)",
                "low_grade_builtin_imu": "无（数据集未包含 Ouster 内置 IMU）",
                "high_grade_ref_imu": "iMAR iPRENA-M-II (200 Hz, 导航级 RLG, refsys/imu.txt)" if has_ref_imu else "无",
                "other": "GNSS ETRS89 (200 Hz, refsys/navsatfix.txt)",
            },
            "duration_s": round(meta["duration_s"], 2) if meta["duration_s"] else round((t_lid1_ns - t_lid0_ns) * 1e-9, 2),
            "scan_count": n_scans,
            "distance_m": round(meta["distance_m"], 1) if meta["distance_m"] else None,
            "distance_source": "metadata/summary_statistics.txt",
            "has_6dof_gt": has_official_gt or has_rebuilt_gt,
            "gt_detail": (
                "有（官方 refsys/lidar_poses_ref.txt）" if has_official_gt
                else ("有（无官方 lidar_poses_ref.txt，已由 refsys RLG+GNSS 重建于 gt_reconstructed）" if has_rebuilt_gt else "无")
            ),
            "latitude_deg": nav30["lat_deg"],
            "altitude_m": nav30["alt_m"],
            "usage": {
                "role": role,
                "outputs_run_meta": out_exps,
                "historical_experiments": hist_exps,
                "prelock_mentions": usage["prelock_hits"].get(seq, []),
                "config_mentions": usage["config_hits"].get(seq, []),
            },
            "static_check": {
                "t0_reference": "first_lidar_timestamp",
                "dt_lidar0_minus_imu0_s": round((t_lid0_ns - t_imu_ns[0]) * 1e-9, 3),
                "noise_model": f"repo-locked N_g={ODYSSEY_NG_DPRTH} deg/sqrt(h) -> sigma={ODYSSEY_SIGMA_WHITE_SPEC:.6f} rad/s",
                "empirical_quiet_sigma_xyz_rad_s": [round(x, 6) for x in emp_sig_xyz],
                "initial_static_s": stat_spec["initial_static_s"],
                "initial_static_from_imu0_s": stat_imu0["initial_static_s"],
                "initial_static_emp3sigma_s": stat_emp["initial_static_s"],
                "gnss_cross_check": nav30,
                "thresh_3sigma_rad_s": stat_spec["thresh_3sigma_rad_s"],
                "g_local_m_s2": stat_spec["g_local_m_s2"],
                "static_segments_ge5s": stat_spec["static_segments_ge5s"],
                "static_segments_ge5s_emp3sigma_count": len(stat_emp["static_segments_ge5s"]),
            },
            "verdict": verdict,
            "verdict_emp3sigma": verdict_emp,
        })

    # --- 2. Boreas-RT (/mnt/sata/datasets/boreas-rt) ---
    bo_root = SATA_ROOT / "boreas-rt"
    bo_seqs = sorted(
        d.name for d in bo_root.iterdir()
        if d.is_dir() and d.name.startswith("boreas-")
    )
    for seq in bo_seqs:
        sdir = bo_root / seq
        alias = BOREAS_ALIASES.get(seq, "unknown")
        lid_files = sorted(f for f in os.listdir(sdir / "lidar") if f.endswith(".bin"))
        t_lid0_ns = int(lid_files[0][:-4]) * 1000
        t_lid1_ns = int(lid_files[-1][:-4]) * 1000
        dur_s = (t_lid1_ns - t_lid0_ns) * 1e-9

        wheel_r = 0.34
        mc = sdir / "calib/misc_calibrations.yaml"
        if mc.exists():
            m = re.search(r"wheel_radius:\s*([0-9.]+)", mc.read_text())
            if m:
                wheel_r = float(m.group(1))

        dmi_info = analyze_boreas_dmi(sdir / "applanix/dmi.csv", t_lid0_ns * 1e-9, t_lid1_ns * 1e-9, wheel_r)

        t_imu_ns, w, f = load_boreas_dmu(sdir / "imu/dmu_imu_infilled.csv")
        fs = round(1.0 / float(np.median(np.diff(t_imu_ns)) * 1e-9), 1)
        t_rel_lid = (t_imu_ns - t_lid0_ns) * 1e-9
        t_rel_imu = (t_imu_ns - t_imu_ns[0]) * 1e-9
        raw_gaps = get_boreas_raw_gaps(sdir / "imu/dmu_imu.csv", t_lid0_ns, gap_thresh_s=0.2)

        g_loc = local_gravity(BOREAS_LAT_DEG, BOREAS_ALT_M)
        emp_sig_max, emp_sig_xyz = estimate_quiet_white_noise(t_rel_lid, w, fs)
        stat_emp = detect_static_segments(
            t_rel_lid, w, f, fs, emp_sig_max, g_loc, raw_gap_intervals=raw_gaps, t_end=dur_s
        )
        stat_imu0 = detect_static_segments(
            t_rel_imu, w, f, fs, emp_sig_max, g_loc, raw_gap_intervals=raw_gaps, t_end=dur_s
        )

        aeva_path = sdir / "imu/aeva_imu.csv"
        aeva_size = aeva_path.stat().st_size if aeva_path.exists() else 0
        has_gt = (sdir / "applanix/lidar_poses.csv").exists()
        has_ref_imu = (sdir / "applanix/imu.csv").exists()
        has_view = (SATA_ROOT / "boreas-rt-view" / seq).exists()

        verdict = classify_verdict(stat_emp["initial_static_s"], stat_emp["static_segments_ge5s"])

        out_exps = usage["outputs_run_meta"].get(seq, [])
        if alias == "tunnel":
            role = "已消耗（boreas-adapter 冒烟 + VAG-final 冻结测试）"
        else:
            role = "从未跑过 LIO（纯未触碰盲测）"

        sequences.append({
            "dataset": "boreas-rt",
            "sequence": seq,
            "alias": alias,
            "path": str(sdir),
            "download_ok": (sdir / ".download_ok").exists(),
            "has_odyssey_view": has_view,
            "sensors": {
                "lidar": "Velodyne Alpha-Prime VLS-128 (~9.65 Hz, 128-beam)",
                "primary_imu": f"Silicon Sensing DMU41 ({fs:.0f} Hz, 工业/战术级 MEMS, imu/dmu_imu_infilled.csv)",
                "low_grade_builtin_imu": (
                    f"Aeva Aeries II 内置 IMU (~100 Hz, imu/aeva_imu.csv, {aeva_size/1e6:.1f} MB)"
                    if aeva_size > 1024 else "无有效数据（imu/aeva_imu.csv 仅 23 B 表头）"
                ),
                "high_grade_ref_imu": "Applanix POS LV (200 Hz, applanix/imu.csv, 禁止作算法输入)" if has_ref_imu else "无",
                "other": "轮速计 Applanix DMI (200 Hz, applanix/dmi.csv)",
            },
            "duration_s": round(dur_s, 2),
            "scan_count": len(lid_files),
            "distance_m": dmi_info["dmi_estimated_distance_m"],
            "distance_source": f"applanix/dmi.csv 24-bit 脉冲估算 (wheel_radius={wheel_r} m, 4096 PPR)",
            "has_6dof_gt": has_gt,
            "gt_detail": "有（applanix/lidar_poses.csv, Applanix POS LV 后处理）" if has_gt else "无",
            "latitude_deg": BOREAS_LAT_DEG,
            "altitude_m": BOREAS_ALT_M,
            "latitude_note": "Toronto/GTA 标称纬度（避免读取 applanix/gps_post_process.csv）",
            "usage": {
                "role": role,
                "outputs_run_meta": out_exps,
                "historical_experiments": ["boreas-adapter(smoke)", "vag-final-test"] if alias == "tunnel" else [],
                "prelock_mentions": sorted(set(usage["prelock_hits"].get(seq, []) + usage["prelock_hits"].get(alias, []))),
                "config_mentions": usage["config_hits"].get(seq, []),
            },
            "static_check": {
                "t0_reference": "first_lidar_mid_timestamp",
                "dt_lidar0_minus_imu0_s": round((t_lid0_ns - t_imu_ns[0]) * 1e-9, 3),
                "noise_model": f"empirical quiet-floor diff-MAD/sqrt(2) = {emp_sig_max:.6f} rad/s (车机怠速振动主导，远高于手册 ARW 0.02 deg/sqrt(h))",
                "empirical_quiet_sigma_xyz_rad_s": [round(x, 6) for x in emp_sig_xyz],
                "raw_dmu_gaps_gt_0p2s": len(raw_gaps),
                "initial_static_s": stat_emp["initial_static_s"],
                "initial_static_from_imu0_s": stat_imu0["initial_static_s"],
                "dmi_cross_check": dmi_info,
                "thresh_3sigma_rad_s": stat_emp["thresh_3sigma_rad_s"],
                "g_local_m_s2": stat_emp["g_local_m_s2"],
                "static_segments_ge5s": stat_emp["static_segments_ge5s"],
            },
            "verdict": verdict,
        })

    # --- 3. MulRan & Newer College presence confirmation ---
    mulran_dir = SATA_ROOT / "mulran"
    mulran_entries = sorted(p.name for p in mulran_dir.iterdir()) if mulran_dir.exists() else []
    mulran_status = {
        "path_checked": str(mulran_dir),
        "downloaded": False,
        "status": "未下载（仅含 file_player_mulran 播放器代码，无序列数据）",
        "entries_present": mulran_entries,
    }

    nc_sata = SATA_ROOT / "newer-college"
    nc_nvme = NVME_ROOT / "newer_college"
    nc_seqs = []
    if (nc_nvme / "multi_cam").exists():
        for d in sorted((nc_nvme / "multi_cam").iterdir()):
            if d.is_dir():
                bags = sorted(p.name for p in d.glob("*.bag"))
                has_gt = (d / "ground_truth_tum").exists()
                nc_seqs.append({"sequence": d.name, "bag_count": len(bags), "has_6dof_gt": has_gt})
    newer_college_status = {
        "in_sata_datasets": nc_sata.exists(),
        "in_nvme": nc_nvme.exists(),
        "path_found": str(nc_nvme / "multi_cam") if nc_seqs else None,
        "status": f"在盘上（位于 /mnt/nvme/newer_college/multi_cam/，不在 /mnt/sata/datasets/；共 {len(nc_seqs)} 条 2021 Multi-Cam 手持序列，均含 6-DoF GT；无 stairs 序列）" if nc_seqs else "未下载",
        "sensors": "Ouster OS0-128 (10 Hz) + Ouster 内置 ICM-20948 (100 Hz) + Alphasense BMI085 (200 Hz)",
        "latitude_deg": 51.75,
        "repo_lio_usage": "未在本仓库跑过 LIO（仅 gate0/newer_college_audit.json 存在空结果记录）",
        "sequences": nc_seqs,
    }

    boreas_extra_confirm = {
        "skyway": {
            "sequence": "boreas-2024-12-04-11-45",
            "downloaded": (bo_root / "boreas-2024-12-04-11-45/.download_ok").exists(),
            "status": "已下载并校验完成（.download_ok，5650 文件，约 11.1 km，未建 view，从未跑过 LIO）",
        },
        "freeway": {
            "sequence": "boreas-2025-07-18-16-24",
            "downloaded": (bo_root / "boreas-2025-07-18-16-24/.download_ok").exists(),
            "status": "已下载并校验完成（.download_ok，31020 文件，约 55.9 km，未建 view，从未跑过 LIO）",
        },
    }

    out = {
        "host": "9950x",
        "repo": "/home/lbb/container_home/lio-gravity-drift",
        "datasets_root": str(SATA_ROOT),
        "policy": "read-only; zero GT trajectory reads; IMU-only static detection with first-30s GNSS/DMI cross-check",
        "sequences": sequences,
        "mulran": mulran_status,
        "newer_college": newer_college_status,
        "boreas_skyway_freeway_confirm": boreas_extra_confirm,
    }

    out_path = OUT_DIR / "inventory.json"
    out_path.write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n")
    print(f"Wrote {out_path} ({len(sequences)} sequences)")
    for s in sequences:
        sc = s["static_check"]
        n5 = len(sc["static_segments_ge5s"])
        segs_str = ", ".join(f"[{x['start_s']:.1f},{x['end_s']:.1f}]({x['dur_s']:.1f}s)" for x in sc["static_segments_ge5s"][:6])
        if n5 > 6:
            segs_str += f" ...(+{n5-6})"
        alias = f"({s['alias']})" if "alias" in s else ""
        print(
            f"{s['dataset']:9s} {s['sequence']:24s}{alias:9s} "
            f"dur={s['duration_s']:7.1f}s dist={s['distance_m']/1000:5.2f}km "
            f"lat={s['latitude_deg']:6.2f} init={sc['initial_static_s']:5.2f}s "
            f"ge5s={n5:2d} [{segs_str}] => {s['verdict']}"
        )


if __name__ == "__main__":
    main()
