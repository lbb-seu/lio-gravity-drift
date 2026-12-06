#!/usr/bin/env python3
"""E1 supplementary investigation: Roll ~2.2-2.3 Hz fixed peak attribution.

Pure NumPy + Matplotlib implementation (runs inside lio-lab container, zero scipy).
Implements Modules M0-M5 + pre-locked hypothesis matrix evaluator + optional W9_L015 scaling.

Pre-locked frequency bands & definitions (DO NOT MODIFY during execution):
  B_tgt = [2.15, 2.38] Hz
  B_bg  = [1.65, 1.95] U [2.55, 2.85] Hz
  P_prom(X) = max_{f in B_tgt} S_X(f) / median_{f in B_bg} S_X(f)
  F_alias = {10*k +/- f0 | k=1..12, f0 in [2.15, 2.38] Hz}
"""

import argparse
import json
import math
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'odyssey'))
from eval_odyssey import load_gt_cal

# Pre-locked constants
B_TGT = (2.15, 2.38)
B_BG_LO = (1.65, 1.95)
B_BG_HI = (2.55, 2.85)
G_MAG = 9.81
K_G_050 = 0.50 / 1.50
K_G_015 = 0.15 / 1.15
OL_SCALE_015_VS_050 = (K_G_015 / K_G_050) ** 2  # 0.1531


# ---------------------------------------------------------------------------
# Basic geometry & SO(3) utilities (pure NumPy)
# ---------------------------------------------------------------------------

def quat_xyzw_to_R(q: np.ndarray) -> np.ndarray:
    q = np.asarray(q, dtype=np.float64)
    q = q / np.linalg.norm(q, axis=-1, keepdims=True)
    x, y, z, w = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w),
        2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w),
        2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y),
    ], axis=-1).reshape(q.shape[:-1] + (3, 3))


def exp_so3(w: np.ndarray) -> np.ndarray:
    ang = float(np.linalg.norm(w))
    K = np.array([
        [0.0, -w[2], w[1]],
        [w[2], 0.0, -w[0]],
        [-w[1], w[0], 0.0],
    ], dtype=np.float64)
    if ang < 1e-9:
        return np.eye(3) + K
    axis = w / ang
    Ka = np.array([
        [0.0, -axis[2], axis[1]],
        [axis[2], 0.0, -axis[0]],
        [-axis[1], axis[0], 0.0],
    ], dtype=np.float64)
    return np.eye(3) + math.sin(ang) * Ka + (1.0 - math.cos(ang)) * (Ka @ Ka)


def log_so3_batch(R: np.ndarray) -> np.ndarray:
    """Log map SO(3) -> R^3 for array of shape (N, 3, 3)."""
    tr = R[:, 0, 0] + R[:, 1, 1] + R[:, 2, 2]
    cos_th = np.clip((tr - 1.0) * 0.5, -1.0, 1.0)
    th = np.arccos(cos_th)
    vee = np.stack([
        R[:, 2, 1] - R[:, 1, 2],
        R[:, 0, 2] - R[:, 2, 0],
        R[:, 1, 0] - R[:, 0, 1],
    ], axis=-1) * 0.5
    sin_th = np.sin(th)
    scale = np.where(th < 1e-7, 1.0, th / np.where(np.abs(sin_th) < 1e-12, 1.0, sin_th))
    return vee * scale[:, None]


def rot_to_rpy_deg(R: np.ndarray) -> np.ndarray:
    roll = np.degrees(np.arctan2(R[..., 2, 1], R[..., 2, 2]))
    pitch = np.degrees(np.arcsin(np.clip(-R[..., 2, 0], -1.0, 1.0)))
    yaw = np.degrees(np.arctan2(R[..., 1, 0], R[..., 0, 0]))
    return np.stack([roll, pitch, yaw], axis=-1)


def align_vec_to_z(v: np.ndarray) -> np.ndarray:
    u = v / np.linalg.norm(v)
    z = np.array([0.0, 0.0, 1.0])
    c = float(np.clip(np.dot(u, z), -1.0, 1.0))
    if c > 1.0 - 1e-12:
        return np.eye(3)
    axis = np.cross(u, z)
    s = float(np.linalg.norm(axis))
    axis /= s
    K = np.array([
        [0.0, -axis[2], axis[1]],
        [axis[2], 0.0, -axis[0]],
        [-axis[1], axis[0], 0.0],
    ])
    return np.eye(3) + K * s + (K @ K) * (1.0 - c)


# ---------------------------------------------------------------------------
# Pure NumPy Spectral Estimators (one-sided physical PSD: unit^2 / Hz)
# ---------------------------------------------------------------------------

def welch_psd_1sided(x: np.ndarray, fs: float, nperseg: int, hop: int = None):
    """Standard one-sided Welch PSD (unit^2/Hz), per-segment mean removal, Hanning."""
    x = np.asarray(x, dtype=np.float64)
    if hop is None:
        hop = nperseg // 2
    n = len(x)
    if n < nperseg:
        return np.fft.rfftfreq(nperseg, 1.0 / fs), np.full(nperseg // 2 + 1, np.nan), 0
    w = np.hanning(nperseg)
    norm = fs * float(np.sum(w ** 2))
    acc = np.zeros(nperseg // 2 + 1, dtype=np.float64)
    cnt = 0
    for s in range(0, n - nperseg + 1, hop):
        seg = x[s:s + nperseg]
        if not np.all(np.isfinite(seg)):
            continue
        seg = (seg - np.mean(seg)) * w
        X = np.fft.rfft(seg)
        acc += (X.real ** 2 + X.imag ** 2)
        cnt += 1
    if cnt == 0:
        return np.fft.rfftfreq(nperseg, 1.0 / fs), np.full(nperseg // 2 + 1, np.nan), 0
    P = acc / (cnt * norm)
    # One-sided doubling for interior frequencies
    if nperseg % 2 == 0:
        P[1:-1] *= 2.0
    else:
        P[1:] *= 2.0
    return np.fft.rfftfreq(nperseg, 1.0 / fs), P, cnt


def welch_cpsd_1sided(x: np.ndarray, y: np.ndarray, fs: float, nperseg: int, hop: int = None):
    """One-sided Welch PSD(x), PSD(y), CPSD S_xy = E[X* Y], coherence, phase."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if hop is None:
        hop = nperseg // 2
    n = min(len(x), len(y))
    w = np.hanning(nperseg)
    norm = fs * float(np.sum(w ** 2))
    Pxx = np.zeros(nperseg // 2 + 1, dtype=np.float64)
    Pyy = np.zeros(nperseg // 2 + 1, dtype=np.float64)
    Pxy = np.zeros(nperseg // 2 + 1, dtype=np.complex128)
    cnt = 0
    for s in range(0, n - nperseg + 1, hop):
        sx = x[s:s + nperseg]
        sy = y[s:s + nperseg]
        if not (np.all(np.isfinite(sx)) and np.all(np.isfinite(sy))):
            continue
        X = np.fft.rfft((sx - np.mean(sx)) * w)
        Y = np.fft.rfft((sy - np.mean(sy)) * w)
        Pxx += (X.real ** 2 + X.imag ** 2)
        Pyy += (Y.real ** 2 + Y.imag ** 2)
        Pxy += np.conj(X) * Y
        cnt += 1
    f = np.fft.rfftfreq(nperseg, 1.0 / fs)
    if cnt == 0:
        nan = np.full(len(f), np.nan)
        return f, nan, nan, nan + 1j * nan, nan, nan, 0
    Pxx /= (cnt * norm)
    Pyy /= (cnt * norm)
    Pxy /= (cnt * norm)
    sl = slice(1, -1) if (nperseg % 2 == 0) else slice(1, None)
    Pxx[sl] *= 2.0
    Pyy[sl] *= 2.0
    Pxy[sl] *= 2.0
    denom = np.maximum(Pxx * Pyy, 1e-30)
    gamma2 = (np.abs(Pxy) ** 2) / denom
    phase_deg = np.degrees(np.angle(Pxy))
    return f, Pxx, Pyy, Pxy, gamma2, phase_deg, cnt


def contiguous_runs(mask: np.ndarray, min_len: int):
    """Return list of (start, end) slices where mask is True and length >= min_len."""
    m = np.asarray(mask, dtype=bool)
    if len(m) == 0:
        return []
    diff = np.diff(m.astype(np.int8))
    starts = np.where(diff == 1)[0] + 1
    ends = np.where(diff == -1)[0] + 1
    if m[0]:
        starts = np.concatenate([[0], starts])
    if m[-1]:
        ends = np.concatenate([ends, [len(m)]])
    return [(int(s), int(e)) for s, e in zip(starts, ends) if (e - s) >= min_len]


def welch_masked_1sided(x: np.ndarray, mask: np.ndarray, fs: float, nperseg: int, hop: int = None):
    """Jump-free Welch PSD: extract segments strictly inside contiguous True runs."""
    if hop is None:
        hop = nperseg // 2
    runs = contiguous_runs(mask, nperseg)
    w = np.hanning(nperseg)
    norm = fs * float(np.sum(w ** 2))
    acc = np.zeros(nperseg // 2 + 1, dtype=np.float64)
    cnt = 0
    for a, b in runs:
        for s in range(a, b - nperseg + 1, hop):
            seg = x[s:s + nperseg]
            if not np.all(np.isfinite(seg)):
                continue
            X = np.fft.rfft((seg - np.mean(seg)) * w)
            acc += (X.real ** 2 + X.imag ** 2)
            cnt += 1
    f = np.fft.rfftfreq(nperseg, 1.0 / fs)
    if cnt == 0:
        return f, np.full(len(f), np.nan), 0, len(runs)
    P = acc / (cnt * norm)
    sl = slice(1, -1) if (nperseg % 2 == 0) else slice(1, None)
    P[sl] *= 2.0
    return f, P, cnt, len(runs)


def welch_cpsd_masked_1sided(x: np.ndarray, y: np.ndarray, mask: np.ndarray, fs: float, nperseg: int, hop: int = None):
    """Jump-free Welch CPSD strictly inside contiguous True runs."""
    if hop is None:
        hop = nperseg // 2
    runs = contiguous_runs(mask, nperseg)
    w = np.hanning(nperseg)
    norm = fs * float(np.sum(w ** 2))
    Pxx = np.zeros(nperseg // 2 + 1, dtype=np.float64)
    Pyy = np.zeros(nperseg // 2 + 1, dtype=np.float64)
    Pxy = np.zeros(nperseg // 2 + 1, dtype=np.complex128)
    cnt = 0
    for a, b in runs:
        for s in range(a, b - nperseg + 1, hop):
            sx = x[s:s + nperseg]
            sy = y[s:s + nperseg]
            if not (np.all(np.isfinite(sx)) and np.all(np.isfinite(sy))):
                continue
            X = np.fft.rfft((sx - np.mean(sx)) * w)
            Y = np.fft.rfft((sy - np.mean(sy)) * w)
            Pxx += (X.real ** 2 + X.imag ** 2)
            Pyy += (Y.real ** 2 + Y.imag ** 2)
            Pxy += np.conj(X) * Y
            cnt += 1
    f = np.fft.rfftfreq(nperseg, 1.0 / fs)
    if cnt == 0:
        nan = np.full(len(f), np.nan)
        return f, nan, nan, nan + 1j * nan, nan, nan, 0
    Pxx /= (cnt * norm)
    Pyy /= (cnt * norm)
    Pxy /= (cnt * norm)
    sl = slice(1, -1) if (nperseg % 2 == 0) else slice(1, None)
    Pxx[sl] *= 2.0
    Pyy[sl] *= 2.0
    Pxy[sl] *= 2.0
    gamma2 = (np.abs(Pxy) ** 2) / np.maximum(Pxx * Pyy, 1e-30)
    phase_deg = np.degrees(np.angle(Pxy))
    return f, Pxx, Pyy, Pxy, gamma2, phase_deg, cnt


def smooth_boxcar(f: np.ndarray, y: np.ndarray, width_hz: float = 0.20) -> np.ndarray:
    """Identical to e1_window_analysis.py boxcar smoothing."""
    df = float(f[1] - f[0])
    k = max(1, int(round(width_hz / df)))
    if k % 2 == 0:
        k += 1
    if k <= 1:
        return y.copy()
    pad = k // 2
    yp = np.pad(y, (pad, pad), mode="edge")
    cs = np.cumsum(np.insert(yp, 0, 0.0))
    return (cs[k:] - cs[:-k]) / k


def band_mask(f: np.ndarray, lo: float, hi: float) -> np.ndarray:
    return (f >= lo) & (f <= hi)


def bg_mask(f: np.ndarray) -> np.ndarray:
    return band_mask(f, B_BG_LO[0], B_BG_LO[1]) | band_mask(f, B_BG_HI[0], B_BG_HI[1])


def tgt_prominence(f: np.ndarray, S: np.ndarray) -> dict:
    """Pre-locked prominence P_prom = max_{B_tgt} S / median_{B_bg} S, plus min/median for dip check."""
    mt = band_mask(f, B_TGT[0], B_TGT[1])
    mb = bg_mask(f)
    if not np.any(mt) or not np.any(mb) or not np.all(np.isfinite(S[mt])):
        return {"prom": float("nan"), "dip_ratio": float("nan"), "f_pk_tgt": float("nan"),
                "S_max_tgt": float("nan"), "S_min_tgt": float("nan"), "S_mean_tgt": float("nan"),
                "S_med_bg": float("nan")}
    st = S[mt]
    ft = f[mt]
    sb = S[mb]
    sb = sb[np.isfinite(sb)]
    med_bg = float(np.median(sb))
    imax = int(np.argmax(st))
    imin = int(np.argmin(st))
    return {
        "prom": float(st[imax] / max(med_bg, 1e-30)),
        "dip_ratio": float(st[imin] / max(med_bg, 1e-30)),
        "f_pk_tgt": float(ft[imax]),
        "f_min_tgt": float(ft[imin]),
        "S_max_tgt": float(st[imax]),
        "S_min_tgt": float(st[imin]),
        "S_mean_tgt": float(np.mean(st)),
        "S_med_bg": med_bg,
    }


def local_peaks(f: np.ndarray, y: np.ndarray, f_lo: float = 0.5, f_hi: float = 4.8, top_k: int = 5):
    m = (f >= f_lo) & (f <= f_hi) & np.isfinite(y)
    fi, yi = f[m], y[m]
    if len(yi) < 3:
        return []
    loc = [i for i in range(1, len(yi) - 1) if yi[i] > yi[i - 1] and yi[i] > yi[i + 1]]
    loc.sort(key=lambda i: -yi[i])
    return [{"f_hz": float(fi[i]), "val": float(yi[i])} for i in loc[:top_k]]


def boxcar_transfer_sq(f: np.ndarray, n_avg: int = 25, fs: float = 250.0) -> np.ndarray:
    """|H_avg(f)|^2 = |sin(pi*f*N/fs) / (N * sin(pi*f/fs))|^2."""
    f = np.asarray(f, dtype=np.float64)
    num = np.sin(np.pi * f * n_avg / fs)
    den = n_avg * np.sin(np.pi * f / fs)
    out = np.ones_like(f)
    nz = np.abs(den) > 1e-12
    out[nz] = (num[nz] / den[nz]) ** 2
    return out


# ---------------------------------------------------------------------------
# Data loading utilities
# ---------------------------------------------------------------------------

def load_states_clean(run_dir: pathlib.Path) -> np.ndarray:
    rows = []
    with open(run_dir / "states.csv", "r") as fh:
        for line in fh:
            parts = line.strip().split(",")
            if len(parts) != 110:
                continue
            try:
                vals = [float(v) for v in parts]
            except ValueError:
                continue
            if all(math.isfinite(v) for v in vals):
                rows.append(vals)
    if not rows:
        raise RuntimeError(f"No valid 110-col rows in {run_dir / 'states.csv'}")
    return np.asarray(rows, dtype=np.float64)


def load_imu_txt(path: pathlib.Path):
    """Fast load of Odyssey imu.txt preserving int64 nanosecond timestamps."""
    ts_ns = []
    quat = []
    gyr = []
    acc = []
    with open(path, "r") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 17:
                continue
            ts_ns.append(int(parts[0]))
            quat.append((float(parts[1]), float(parts[2]), float(parts[3]), float(parts[4])))
            gyr.append((float(parts[8]), float(parts[9]), float(parts[10])))
            acc.append((float(parts[14]), float(parts[15]), float(parts[16])))
    ts_ns = np.asarray(ts_ns, dtype=np.int64)
    t_s = ts_ns.astype(np.float64) * 1e-9
    dt_rel = np.diff(ts_ns).astype(np.float64) * 1e-9
    fs = float(1.0 / np.median(dt_rel))
    return {
        "ts_ns": ts_ns,
        "t_s": t_s,
        "t_rel": (ts_ns - ts_ns[0]).astype(np.float64) * 1e-9,
        "quat_xyzw": np.asarray(quat, dtype=np.float64),
        "gyr": np.asarray(gyr, dtype=np.float64),
        "acc": np.asarray(acc, dtype=np.float64),
        "fs": fs,
        "dt_med": float(np.median(dt_rel)),
        "dt_std": float(np.std(dt_rel)),
    }


def load_gt_leveled(seq_dir: pathlib.Path, ref_imu: dict):
    """Load 10 Hz GT poses & compute exact gravity-up leveling using refsys IMU."""
    ts_ns = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
    ts = ts_ns.astype(np.float64) * 1e-9
    gt_raw = np.loadtxt(seq_dir / "refsys/lidar_poses_ref.txt")
    T_gt = gt_raw.reshape(-1, 3, 4)
    R_gt = T_gt[:, :, :3]
    p_gt = T_gt[:, :, 3]

    ref_t = ref_imu["t_s"]
    ref_acc = ref_imu["acc"]
    v_gt_w = np.gradient(p_gt, ts, axis=0)
    a_gt_w = np.gradient(v_gt_w, ts, axis=0)
    idx = np.clip(np.searchsorted(ref_t, ts), 0, len(ref_t) - 1)
    g_world_gt = (np.einsum("nij,nj->ni", R_gt, ref_acc[idx]) - a_gt_w).mean(0)
    R_level_gt = align_vec_to_z(g_world_gt)
    p_gt_lvl = (R_level_gt @ p_gt.T).T
    R_gt_lvl = np.einsum("ij,njk->nik", R_level_gt, R_gt)
    speed = np.linalg.norm(v_gt_w, axis=1)
    return {
        "ts_ns": ts_ns,
        "ts": ts,
        "p_gt": p_gt,
        "R_gt": R_gt,
        "p_lvl": p_gt_lvl,
        "R_lvl": R_gt_lvl,
        "R_level": R_level_gt,
        "g_world": g_world_gt,
        "v_w": v_gt_w,
        "speed": speed,
    }


def interp_gt_poses(gt: dict, t_query: np.ndarray):
    """Interpolate GT leveled positions and nearest/SLERP-like rotations at t_query."""
    ts = gt["ts"]
    p_lvl = gt["p_lvl"]
    R_lvl = gt["R_lvl"]
    j = np.clip(np.searchsorted(ts, t_query), 1, len(ts) - 1)
    u = np.clip((t_query - ts[j - 1]) / np.maximum(ts[j] - ts[j - 1], 1e-9), 0.0, 1.0)
    p_out = (1.0 - u)[:, None] * p_lvl[j - 1] + u[:, None] * p_lvl[j]
    # Exact geodesic SO(3) interpolation between R_lvl[j-1] and R_lvl[j]
    dR = np.einsum("nji,njk->nik", R_lvl[j - 1], R_lvl[j])
    w = log_so3_batch(dR) * u[:, None]
    R_out = np.empty_like(R_lvl[:len(t_query)])
    for k in range(len(t_query)):
        R_out[k] = R_lvl[j[k] - 1] @ exp_so3(w[k])
    return p_out, R_out


# ---------------------------------------------------------------------------
# Module M0: Denominator & Raw Spectrum Check
# ---------------------------------------------------------------------------

def run_m0(e1_dir: pathlib.Path, step1_dir: pathlib.Path, w9_l015_dir: pathlib.Path = None):
    def analyze_run(rd: pathlib.Path):
        st = load_states_clean(rd)
        dt = float(np.median(np.diff(st[:, 1])))
        fs = 1.0 / dt
        drot_deg = np.degrees(st[:, 107:109])  # roll, pitch
        out = {"n_scans": int(len(st)), "fs_hz": fs}
        for ax_idx, ax_name in ((0, "roll"), (1, "pitch")):
            f256, P256, n256 = welch_psd_1sided(drot_deg[:, ax_idx], fs, 256)
            f512, P512_raw, n512 = welch_psd_1sided(drot_deg[:, ax_idx], fs, 512)
            P512 = smooth_boxcar(f512, P512_raw, 0.20)
            out[ax_name] = {
                "f256": f256, "P256": P256, "n256": n256,
                "f512": f512, "P512": P512, "n512": n512,
                "prom_256": tgt_prominence(f256, P256),
                "prom_512": tgt_prominence(f512, P512),
                "peaks_256": local_peaks(f256, P256, 0.5, 4.8, 5),
                "peaks_512": local_peaks(f512, P512, 0.5, 4.8, 5),
            }
        return out

    # Load Beltway1 C0_base 3 reps
    c0_reps = [analyze_run(step1_dir / "C0_base" / "Beltway1" / f"rep{r}") for r in (1, 2, 3)]
    c0_mean = {}
    for ax in ("roll", "pitch"):
        f256 = c0_reps[0][ax]["f256"]
        f512 = c0_reps[0][ax]["f512"]
        P256_m = np.mean([r[ax]["P256"] for r in c0_reps], axis=0)
        P512_m = np.mean([r[ax]["P512"] for r in c0_reps], axis=0)
        c0_mean[ax] = {
            "f256": f256, "P256": P256_m,
            "f512": f512, "P512": P512_m,
            "prom_256": tgt_prominence(f256, P256_m),
            "prom_512": tgt_prominence(f512, P512_m),
            "rep1_prom_256": c0_reps[0][ax]["prom_256"],
            "rep1_prom_512": c0_reps[0][ax]["prom_512"],
            "rep2_prom_256": c0_reps[1][ax]["prom_256"],
            "rep3_prom_256": c0_reps[2][ax]["prom_256"],
        }

    # Load e1-window runs
    e1_names = ["W3", "W3_L015", "W5", "W7", "W9", "W9_rep2", "W9_rep3"]
    e1_runs = {}
    for name in e1_names:
        rd = e1_dir / name
        if rd.exists():
            e1_runs[name] = analyze_run(rd)
    if w9_l015_dir is not None and w9_l015_dir.exists():
        e1_runs["W9_L015"] = analyze_run(w9_l015_dir)

    # Compute W9 3-rep mean
    w9_keys = [k for k in ("W9", "W9_rep2", "W9_rep3") if k in e1_runs]
    w9_mean = {}
    for ax in ("roll", "pitch"):
        f256 = e1_runs[w9_keys[0]][ax]["f256"]
        f512 = e1_runs[w9_keys[0]][ax]["f512"]
        P256_m = np.mean([e1_runs[k][ax]["P256"] for k in w9_keys], axis=0)
        P512_m = np.mean([e1_runs[k][ax]["P512"] for k in w9_keys], axis=0)
        w9_mean[ax] = {
            "f256": f256, "P256": P256_m,
            "f512": f512, "P512": P512_m,
            "prom_256": tgt_prominence(f256, P256_m),
            "prom_512": tgt_prominence(f512, P512_m),
            "peaks_256": local_peaks(f256, P256_m, 0.5, 4.8, 5),
            "peaks_512": local_peaks(f512, P512_m, 0.5, 4.8, 5),
        }

    # Ratios vs C0_3rep_mean AND vs C0_rep1
    e1_ratios = {}
    for name, dat in e1_runs.items():
        e1_ratios[name] = {}
        for ax in ("roll", "pitch"):
            f256 = dat[ax]["f256"]
            f512 = dat[ax]["f512"]
            R256_3m = dat[ax]["P256"] / np.maximum(c0_mean[ax]["P256"], 1e-30)
            R512_3m = dat[ax]["P512"] / np.maximum(c0_mean[ax]["P512"], 1e-30)
            R256_r1 = dat[ax]["P256"] / np.maximum(c0_reps[0][ax]["P256"], 1e-30)
            R512_r1 = dat[ax]["P512"] / np.maximum(c0_reps[0][ax]["P512"], 1e-30)
            e1_ratios[name][ax] = {
                "R256_3m": R256_3m, "R512_3m": R512_3m,
                "R256_r1": R256_r1, "R512_r1": R512_r1,
                "prom_R256_3m": tgt_prominence(f256, R256_3m),
                "prom_R512_3m": tgt_prominence(f512, R512_3m),
                "prom_R256_r1": tgt_prominence(f256, R256_r1),
                "peaks_R256_3m": local_peaks(f256, R256_3m, 0.5, 4.8, 5),
                "peaks_R512_3m": local_peaks(f512, R512_3m, 0.5, 4.8, 5),
            }

    # Step1 W=5 lambda sweep (Beltway1, 3 reps each)
    lam_sweep = {}
    for lname in ("L002", "L005", "L015", "L050"):
        reps = [analyze_run(step1_dir / lname / "Beltway1" / f"rep{r}") for r in (1, 2, 3)]
        lam_sweep[lname] = {}
        for ax in ("roll", "pitch"):
            f256 = reps[0][ax]["f256"]
            f512 = reps[0][ax]["f512"]
            P256_m = np.mean([r[ax]["P256"] for r in reps], axis=0)
            P512_m = np.mean([r[ax]["P512"] for r in reps], axis=0)
            R256_m = P256_m / np.maximum(c0_mean[ax]["P256"], 1e-30)
            R512_m = P512_m / np.maximum(c0_mean[ax]["P512"], 1e-30)
            # Also power in W5 lobe1 [1.95, 2.15] vs B_tgt [2.15, 2.38]
            m_l1 = band_mask(f256, 1.95, 2.15)
            m_bt = band_mask(f256, B_TGT[0], B_TGT[1])
            lam_sweep[lname][ax] = {
                "f256": f256, "P256": P256_m, "R256": R256_m,
                "f512": f512, "P512": P512_m, "R512": R512_m,
                "prom_P256": tgt_prominence(f256, P256_m),
                "prom_R256": tgt_prominence(f256, R256_m),
                "prom_P512": tgt_prominence(f512, P512_m),
                "prom_R512": tgt_prominence(f512, R512_m),
                "P256_lobe1_max": float(np.max(P256_m[m_l1])),
                "P256_tgt_max": float(np.max(P256_m[m_bt])),
                "R256_lobe1_max": float(np.max(R256_m[m_l1])),
                "R256_tgt_max": float(np.max(R256_m[m_bt])),
                "peaks_R256": local_peaks(f256, R256_m, 0.5, 4.8, 4),
                "peaks_P256": local_peaks(f256, P256_m, 0.5, 4.8, 4),
            }

    # ParkingGarage1 C0_base & L050 (3 reps each)
    pg_runs = {}
    for cond in ("C0_base", "L050"):
        reps = [analyze_run(step1_dir / cond / "ParkingGarage1" / f"rep{r}") for r in (1, 2, 3)]
        pg_runs[cond] = {}
        for ax in ("roll", "pitch"):
            f256 = reps[0][ax]["f256"]
            f512 = reps[0][ax]["f512"]
            P256_m = np.mean([r[ax]["P256"] for r in reps], axis=0)
            P512_m = np.mean([r[ax]["P512"] for r in reps], axis=0)
            pg_runs[cond][ax] = {
                "f256": f256, "P256": P256_m,
                "f512": f512, "P512": P512_m,
                "prom_P256": tgt_prominence(f256, P256_m),
                "prom_P512": tgt_prominence(f512, P512_m),
                "peaks_P256": local_peaks(f256, P256_m, 0.5, 4.8, 5),
            }
    pg_ratio = {}
    for ax in ("roll", "pitch"):
        f256 = pg_runs["L050"][ax]["f256"]
        f512 = pg_runs["L050"][ax]["f512"]
        R256 = pg_runs["L050"][ax]["P256"] / np.maximum(pg_runs["C0_base"][ax]["P256"], 1e-30)
        R512 = pg_runs["L050"][ax]["P512"] / np.maximum(pg_runs["C0_base"][ax]["P512"], 1e-30)
        pg_ratio[ax] = {
            "f256": f256, "R256": R256,
            "f512": f512, "R512": R512,
            "prom_R256": tgt_prominence(f256, R256),
            "prom_R512": tgt_prominence(f512, R512),
            "peaks_R256": local_peaks(f256, R256, 0.5, 4.8, 5),
            "peaks_R512": local_peaks(f512, R512, 0.5, 4.8, 5),
        }

    # Optional W9_L015 scaling analysis
    w9_l015_scaling = None
    if "W9_L015" in e1_runs:
        w9_l015_scaling = {}
        for ax in ("roll", "pitch"):
            f256 = e1_runs["W9_L015"][ax]["f256"]
            f512 = e1_runs["W9_L015"][ax]["f512"]
            P15_256 = e1_runs["W9_L015"][ax]["P256"]
            P50_256 = w9_mean[ax]["P256"]
            P15_512 = e1_runs["W9_L015"][ax]["P512"]
            P50_512 = w9_mean[ax]["P512"]
            m_tgt_256 = band_mask(f256, B_TGT[0], B_TGT[1])
            m_l1_256 = band_mask(f256, 1.15, 1.40)
            m_tgt_512 = band_mask(f512, B_TGT[0], B_TGT[1])
            m_l1_512 = band_mask(f512, 1.15, 1.40)
            w9_l015_scaling[ax] = {
                "ol_expected_ratio": OL_SCALE_015_VS_050,
                "ratio_tgt_mean_256": float(np.mean(P15_256[m_tgt_256]) / np.mean(P50_256[m_tgt_256])),
                "ratio_tgt_peak_256": float(np.max(P15_256[m_tgt_256]) / np.max(P50_256[m_tgt_256])),
                "ratio_lobe1_mean_256": float(np.mean(P15_256[m_l1_256]) / np.mean(P50_256[m_l1_256])),
                "ratio_lobe1_peak_256": float(np.max(P15_256[m_l1_256]) / np.max(P50_256[m_l1_256])),
                "ratio_tgt_mean_512": float(np.mean(P15_512[m_tgt_512]) / np.mean(P50_512[m_tgt_512])),
                "ratio_tgt_peak_512": float(np.max(P15_512[m_tgt_512]) / np.max(P50_512[m_tgt_512])),
                "ratio_lobe1_mean_512": float(np.mean(P15_512[m_l1_512]) / np.mean(P50_512[m_l1_512])),
                "ratio_lobe1_peak_512": float(np.max(P15_512[m_l1_512]) / np.max(P50_512[m_l1_512])),
                "prom_P256_L015": e1_runs["W9_L015"][ax]["prom_256"],
                "prom_R256_L015": e1_ratios["W9_L015"][ax]["prom_R256_3m"],
                "prom_P512_L015": e1_runs["W9_L015"][ax]["prom_512"],
                "prom_R512_L015": e1_ratios["W9_L015"][ax]["prom_R512_3m"],
                "peaks_R256_L015": e1_ratios["W9_L015"][ax]["peaks_R256_3m"],
                "peaks_P256_L015": e1_runs["W9_L015"][ax]["peaks_256"],
            }

    return {
        "c0_reps": c0_reps, "c0_mean": c0_mean,
        "e1_runs": e1_runs, "w9_mean": w9_mean, "e1_ratios": e1_ratios,
        "lam_sweep": lam_sweep, "pg_runs": pg_runs, "pg_ratio": pg_ratio,
        "w9_l015_scaling": w9_l015_scaling,
    }


# ---------------------------------------------------------------------------
# Module M1: Full-Rate Dual-IMU PSD + Lever Arm + Exact 10 Hz Averaging + Aliasing
# ---------------------------------------------------------------------------

def run_m1_seq(seq_name: str, m300: dict, ref: dict, gt: dict, states_ref: np.ndarray = None):
    # Interpolate GT speed onto m300 & refsys timestamps
    v_m300 = np.interp(m300["t_s"], gt["ts"], gt["speed"])
    v_ref = np.interp(ref["t_s"], gt["ts"], gt["speed"])

    res = {
        "seq": seq_name,
        "m300_fs": m300["fs"], "m300_dt_ms": m300["dt_med"] * 1e3, "m300_dt_std_ms": m300["dt_std"] * 1e3,
        "ref_fs": ref["fs"], "ref_dt_ms": ref["dt_med"] * 1e3, "ref_dt_std_ms": ref["dt_std"] * 1e3,
        "speed_stats_gt": {
            "min": float(np.min(gt["speed"])), "p25": float(np.percentile(gt["speed"], 25)),
            "med": float(np.median(gt["speed"])), "mean": float(np.mean(gt["speed"])),
            "p75": float(np.percentile(gt["speed"], 75)), "p90": float(np.percentile(gt["speed"], 90)),
            "max": float(np.max(gt["speed"])),
            "static_lt05_s": float(np.sum(gt["speed"] < 0.5) * np.median(np.diff(gt["ts"]))),
            "moving_ge2_s": float(np.sum(gt["speed"] >= 2.0) * np.median(np.diff(gt["ts"]))),
        },
        "m300": {}, "refsys": {},
    }

    for tag, imu, spd, nperseg in (("m300", m300, v_m300, 2048), ("refsys", ref, v_ref, 1600)):
        masks = {
            "full": np.ones(len(spd), dtype=bool),
            "moving": spd >= 2.0,
            "moving_ge1": spd >= 1.0,
            "static": spd < 0.5,
        }
        for reg_name, msk in masks.items():
            reg_out = {}
            for cname, arr in (
                ("gyr_x", imu["gyr"][:, 0]), ("gyr_y", imu["gyr"][:, 1]), ("gyr_z", imu["gyr"][:, 2]),
                ("acc_x", imu["acc"][:, 0]), ("acc_y", imu["acc"][:, 1]), ("acc_z", imu["acc"][:, 2]),
            ):
                f, P, nseg, nrun = welch_masked_1sided(arr, msk, imu["fs"], nperseg)
                reg_out[cname] = {
                    "f": f, "P": P, "nseg": nseg, "nrun": nrun,
                    "prom": tgt_prominence(f, P),
                    "peaks_05_10": local_peaks(f, P, 0.5, 10.0, 5),
                }
            # Cross-spectral lever arm: acc_y <-> gyr_x (roll), acc_x <-> gyr_y (pitch)
            f, Pwx, Pfy, S_wxfy, g2_roll, ph_roll, nseg_c = welch_cpsd_masked_1sided(
                imu["gyr"][:, 0], imu["acc"][:, 1], msk, imu["fs"], nperseg
            )
            f, Pwy, Pfx, S_wyfx, g2_pitch, ph_pitch, _ = welch_cpsd_masked_1sided(
                imu["gyr"][:, 1], imu["acc"][:, 0], msk, imu["fs"], nperseg
            )
            omega = 2.0 * np.pi * np.maximum(f, 1e-6)
            h_eff_roll = (np.abs(S_wxfy) / np.maximum(omega * Pwx, 1e-30)) - (G_MAG / (omega ** 2))
            h_eff_pitch = (np.abs(S_wyfx) / np.maximum(omega * Pwy, 1e-30)) - (G_MAG / (omega ** 2))
            mt = band_mask(f, B_TGT[0], B_TGT[1])
            if np.any(mt) and np.all(np.isfinite(Pwx[mt])):
                ipk = int(np.argmax(Pwx[mt]))
                f_tgt = f[mt]
                reg_out["xspec_roll"] = {
                    "f": f, "gamma2": g2_roll, "phase_deg": ph_roll, "h_eff": h_eff_roll, "nseg": nseg_c,
                    "at_pk_f_hz": float(f_tgt[ipk]),
                    "at_pk_gamma2": float(g2_roll[mt][ipk]),
                    "at_pk_phase_deg": float(ph_roll[mt][ipk]),
                    "at_pk_h_eff_m": float(h_eff_roll[mt][ipk]),
                    "mean_tgt_gamma2": float(np.mean(g2_roll[mt])),
                    "max_tgt_gamma2": float(np.max(g2_roll[mt])),
                    "mean_tgt_h_eff_m": float(np.mean(h_eff_roll[mt])),
                }
                ipk_p = int(np.argmax(Pwy[mt]))
                reg_out["xspec_pitch"] = {
                    "f": f, "gamma2": g2_pitch, "phase_deg": ph_pitch, "h_eff": h_eff_pitch,
                    "at_pk_f_hz": float(f_tgt[ipk_p]),
                    "at_pk_gamma2": float(g2_pitch[mt][ipk_p]),
                    "at_pk_phase_deg": float(ph_pitch[mt][ipk_p]),
                    "at_pk_h_eff_m": float(h_eff_pitch[mt][ipk_p]),
                    "mean_tgt_gamma2": float(np.mean(g2_pitch[mt])),
                }
            else:
                reg_out["xspec_roll"] = {"nseg": 0}
                reg_out["xspec_pitch"] = {"nseg": 0}
            res[tag][reg_name] = reg_out

    # Difference spectrum: m300_acc - refsys_acc interpolated onto refsys 200 Hz moving timestamps
    m300_acc_on_ref = np.column_stack([
        np.interp(ref["t_s"], m300["t_s"], m300["acc"][:, c]) for c in range(3)
    ])
    m300_gyr_on_ref = np.column_stack([
        np.interp(ref["t_s"], m300["t_s"], m300["gyr"][:, c]) for c in range(3)
    ])
    diff_acc = m300_acc_on_ref - ref["acc"]
    diff_gyr = m300_gyr_on_ref - ref["gyr"]
    msk_mov_ref = v_ref >= 2.0
    diff_out = {}
    for cname, arr in (("diff_acc_x", diff_acc[:, 0]), ("diff_acc_y", diff_acc[:, 1]),
                       ("diff_gyr_x", diff_gyr[:, 0]), ("diff_gyr_y", diff_gyr[:, 1])):
        f, P, nseg, _ = welch_masked_1sided(arr, msk_mov_ref, ref["fs"], 1600)
        diff_out[cname] = {"f": f, "P": P, "nseg": nseg, "prom": tgt_prominence(f, P)}
    res["diff_m300_minus_refsys_moving"] = diff_out

    # Exact 10 Hz scan-averaged f_b and omega_b
    # Method A: contiguous lidar_timestamps intervals [ts[k-1], ts[k]] (independent of states.csv)
    ts_lid = gt["ts"]
    i_starts = np.searchsorted(m300["t_s"], ts_lid[:-1], side="left")
    i_ends = np.searchsorted(m300["t_s"], ts_lid[1:], side="right")
    fb_lid = np.zeros((len(ts_lid) - 1, 3))
    wb_lid = np.zeros((len(ts_lid) - 1, 3))
    cnt_lid = np.zeros(len(ts_lid) - 1, dtype=int)
    for k in range(len(ts_lid) - 1):
        a, b = int(i_starts[k]), int(i_ends[k])
        cnt_lid[k] = b - a
        if b > a:
            fb_lid[k] = m300["acc"][a:b].mean(0)
            wb_lid[k] = m300["gyr"][a:b].mean(0)
    fs_10 = float(1.0 / np.median(np.diff(ts_lid)))
    fb_10_out = {"lidar_100ms": {"fs": fs_10, "n_scans": int(len(fb_lid)),
                                 "imu_cnt_med": float(np.median(cnt_lid)),
                                 "imu_cnt_min": int(np.min(cnt_lid)),
                                 "imu_cnt_max": int(np.max(cnt_lid))}}
    for cname, arr in (("fb_x", fb_lid[:, 0]), ("fb_y", fb_lid[:, 1]),
                       ("wb_x", wb_lid[:, 0]), ("wb_y", wb_lid[:, 1])):
        f256, P256, _ = welch_psd_1sided(arr, fs_10, 256)
        f512, P512_r, _ = welch_psd_1sided(arr, fs_10, 512)
        P512 = smooth_boxcar(f512, P512_r, 0.20)
        fb_10_out["lidar_100ms"][cname] = {
            "f256": f256, "P256": P256, "prom_256": tgt_prominence(f256, P256),
            "f512": f512, "P512": P512, "prom_512": tgt_prominence(f512, P512),
            "peaks_256": local_peaks(f256, P256, 0.5, 4.8, 5),
        }

    # Method B: exact states.csv [imu_front, imu_back] slicing (if states_ref provided)
    if states_ref is not None:
        t_front = states_ref[:, 3]
        t_back = states_ref[:, 4]
        logged_cnt = states_ref[:, 2].astype(int)
        fb_st = np.zeros((len(states_ref), 3))
        wb_st = np.zeros((len(states_ref), 3))
        sliced_cnt = np.zeros(len(states_ref), dtype=int)
        eps = 5e-5  # 50 us tolerance for float64 ns conversion
        for k in range(len(states_ref)):
            a = int(np.searchsorted(m300["t_s"], t_front[k] - eps, side="left"))
            b = int(np.searchsorted(m300["t_s"], t_back[k] + eps, side="right"))
            sliced_cnt[k] = b - a
            if b > a:
                fb_st[k] = m300["acc"][a:b].mean(0)
                wb_st[k] = m300["gyr"][a:b].mean(0)
        cnt_diff = np.abs(sliced_cnt - logged_cnt)
        fs_st = float(1.0 / np.median(np.diff(states_ref[:, 1])))
        fb_10_out["states_exact"] = {
            "fs": fs_st, "n_scans": int(len(states_ref)),
            "cnt_exact_match_pct": float(100.0 * np.mean(cnt_diff == 0)),
            "cnt_le1_match_pct": float(100.0 * np.mean(cnt_diff <= 1)),
            "cnt_max_abs_err": int(np.max(cnt_diff)),
            "cnt_med": float(np.median(sliced_cnt)),
        }
        for cname, arr in (("fb_x", fb_st[:, 0]), ("fb_y", fb_st[:, 1]),
                           ("wb_x", wb_st[:, 0]), ("wb_y", wb_st[:, 1])):
            f256, P256, _ = welch_psd_1sided(arr, fs_st, 256)
            f512, P512_r, _ = welch_psd_1sided(arr, fs_st, 512)
            P512 = smooth_boxcar(f512, P512_r, 0.20)
            fb_10_out["states_exact"][cname] = {
                "f256": f256, "P256": P256, "prom_256": tgt_prominence(f256, P256),
                "f512": f512, "P512": P512, "prom_512": tgt_prominence(f512, P512),
                "peaks_256": local_peaks(f256, P256, 0.5, 4.8, 5),
            }
    res["scan_avg_10hz"] = fb_10_out

    # Aliasing budget audit on full-sequence m300 acc_y (0-125 Hz) vs 10 Hz f_b_y
    f_raw = res["m300"]["full"]["acc_y"]["f"]
    P_raw = res["m300"]["full"]["acc_y"]["P"]
    H2 = boxcar_transfer_sq(f_raw, n_avg=25, fs=m300["fs"])
    # Empirical 10 Hz f_b_y mean PSD in B_tgt
    fb_src = fb_10_out["states_exact"]["fb_y"] if "states_exact" in fb_10_out else fb_10_out["lidar_100ms"]["fb_y"]
    S_fb_tgt_mean = fb_src["prom_256"]["S_mean_tgt"]
    S_fb_tgt_max = fb_src["prom_256"]["S_max_tgt"]

    # Baseband contribution (k=0)
    m_base = band_mask(f_raw, B_TGT[0], B_TGT[1])
    base_mean = float(np.mean(P_raw[m_base] * H2[m_base]))
    base_max = float(np.max(P_raw[m_base] * H2[m_base]))

    alias_bands = []
    alias_sum_mean = 0.0
    alias_sum_max = 0.0
    for k in range(1, 13):
        for sgn, label in ((-1, f"{10*k}-f0"), (+1, f"{10*k}+f0")):
            if sgn == -1:
                flo, fhi = 10.0 * k - B_TGT[1], 10.0 * k - B_TGT[0]
            else:
                flo, fhi = 10.0 * k + B_TGT[0], 10.0 * k + B_TGT[1]
            if flo >= m300["fs"] * 0.5:
                continue
            fhi = min(fhi, m300["fs"] * 0.5)
            m = band_mask(f_raw, flo, fhi)
            if not np.any(m):
                continue
            # Local background +- [0.5, 1.0] Hz around mother band
            mbg = band_mask(f_raw, max(0.5, flo - 1.0), max(0.5, flo - 0.5)) | \
                  band_mask(f_raw, min(124.5, fhi + 0.5), min(125.0, fhi + 1.0))
            med_bg = float(np.median(P_raw[mbg])) if np.any(mbg) else float("nan")
            prom_mother = float(np.max(P_raw[m]) / max(med_bg, 1e-30))
            folded = P_raw[m] * H2[m]
            c_mean = float(np.mean(folded))
            c_max = float(np.max(folded))
            alias_sum_mean += c_mean
            alias_sum_max += c_max
            alias_bands.append({
                "label": label, "flo": float(flo), "fhi": float(fhi),
                "f_pk": float(f_raw[m][int(np.argmax(P_raw[m]))]),
                "S_raw_max": float(np.max(P_raw[m])),
                "S_raw_mean": float(np.mean(P_raw[m])),
                "H2_mean": float(np.mean(H2[m])),
                "folded_mean": c_mean, "folded_max": c_max,
                "mother_prom": prom_mother,
                "share_of_fb_mean_pct": float(100.0 * c_mean / max(S_fb_tgt_mean, 1e-30)),
                "share_of_fb_max_pct": float(100.0 * c_max / max(S_fb_tgt_max, 1e-30)),
            })
    alias_bands.sort(key=lambda d: -d["folded_mean"])
    res["aliasing_audit"] = {
        "S_fb_y_tgt_mean": S_fb_tgt_mean,
        "S_fb_y_tgt_max": S_fb_tgt_max,
        "baseband_mean": base_mean,
        "baseband_max": base_max,
        "baseband_share_mean_pct": float(100.0 * base_mean / max(S_fb_tgt_mean, 1e-30)),
        "alias_total_mean": alias_sum_mean,
        "alias_total_max": alias_sum_max,
        "alias_total_share_mean_pct": float(100.0 * alias_sum_mean / max(S_fb_tgt_mean, 1e-30)),
        "top_mother_bands": alias_bands[:8],
        "max_single_mother_share_mean_pct": alias_bands[0]["share_of_fb_mean_pct"] if alias_bands else 0.0,
        "max_single_mother_prom": max((b["mother_prom"] for b in alias_bands), default=0.0),
    }
    return res


# ---------------------------------------------------------------------------
# Module M2: Ground-Truth 200 Hz & 10 Hz Attitude and Angular Velocity Spectrum
# ---------------------------------------------------------------------------

def run_m2_seq(seq_name: str, ref: dict, gt: dict):
    v_ref = np.interp(ref["t_s"], gt["ts"], gt["speed"])
    R_ref_200 = quat_xyzw_to_R(ref["quat_xyzw"])
    rpy_ref_200 = rot_to_rpy_deg(R_ref_200)  # ENU world leveled in refsys
    # Verify z-up of R_ref_200 using gravity direction
    z_up_check = float(np.mean(R_ref_200[:, 2, 2]))
    # 200 Hz quaternion finite-difference angular velocity
    dR_200 = np.einsum("nji,njk->nik", R_ref_200[:-1], R_ref_200[1:])
    dt_200 = np.diff(ref["t_s"])
    w_q200 = log_so3_batch(dR_200) / dt_200[:, None]

    # 10 Hz GT lidar_poses_ref (leveled)
    rpy_gt_10 = rot_to_rpy_deg(gt["R_lvl"])
    dR_10 = np.einsum("nji,njk->nik", gt["R_lvl"][:-1], gt["R_lvl"][1:])
    dt_10 = np.diff(gt["ts"])
    w_gt_10 = log_so3_batch(dR_10) / dt_10[:, None]
    fs_10 = float(1.0 / np.median(dt_10))

    out = {"seq": seq_name, "ref_200_mean_Rzz": z_up_check}
    # 200 Hz moving & full
    for reg_name, msk in (("full", np.ones(len(ref["t_s"]), dtype=bool)), ("moving", v_ref >= 2.0)):
        sub = {}
        for cname, arr, m in (
            ("roll_deg_200", rpy_ref_200[:, 0], msk),
            ("pitch_deg_200", rpy_ref_200[:, 1], msk),
            ("angvel_x_200", ref["gyr"][:, 0], msk),
            ("angvel_y_200", ref["gyr"][:, 1], msk),
            ("qdiff_wx_200", w_q200[:, 0], msk[:-1]),
            ("qdiff_wy_200", w_q200[:, 1], msk[:-1]),
        ):
            f, P, nseg, _ = welch_masked_1sided(arr, m, ref["fs"], 1600)
            sub[cname] = {"f": f, "P": P, "nseg": nseg, "prom": tgt_prominence(f, P)}
        out[f"ref_200_{reg_name}"] = sub

    # 10 Hz GT
    sub10 = {}
    for cname, arr in (
        ("roll_deg_10", rpy_gt_10[:, 0]), ("pitch_deg_10", rpy_gt_10[:, 1]),
        ("wdiff_x_10", w_gt_10[:, 0]), ("wdiff_y_10", w_gt_10[:, 1]),
    ):
        f256, P256, _ = welch_psd_1sided(arr, fs_10, 256)
        f512, P512_r, _ = welch_psd_1sided(arr, fs_10, 512)
        P512 = smooth_boxcar(f512, P512_r, 0.20)
        sub10[cname] = {
            "f256": f256, "P256": P256, "prom_256": tgt_prominence(f256, P256),
            "f512": f512, "P512": P512, "prom_512": tgt_prominence(f512, P512),
        }
    out["gt_10hz"] = sub10
    return out


# ---------------------------------------------------------------------------
# Module M3: Posterior Attitude & Attitude Residual Spectrum
# ---------------------------------------------------------------------------

def run_m3(e1_dir: pathlib.Path, step1_dir: pathlib.Path, gt: dict, dR_cal=None):
    run_map = {
        "C0_rep1": step1_dir / "C0_base" / "Beltway1" / "rep1",
        "C0_rep2": step1_dir / "C0_base" / "Beltway1" / "rep2",
        "C0_rep3": step1_dir / "C0_base" / "Beltway1" / "rep3",
        "W5": e1_dir / "W5",
        "W7": e1_dir / "W7",
        "W9_rep1": e1_dir / "W9",
        "W9_rep2": e1_dir / "W9_rep2",
        "W9_rep3": e1_dir / "W9_rep3",
    }
    out = {}
    for name, rd in run_map.items():
        if not rd.exists():
            continue
        st = load_states_clean(rd)
        te = st[:, 1]
        dt = np.diff(te)
        fs = float(1.0 / np.median(dt))
        R_pre = quat_xyzw_to_R(st[:, 12:16])
        R_post = quat_xyzw_to_R(st[:, 38:42])
        if dR_cal is not None:
            R_pre = R_pre @ dR_cal
            R_post = R_post @ dR_cal
        _, R_gt_q = interp_gt_poses(gt, te)

        # Align estimation world frame to GT leveled world frame at scan 0
        R_align = R_gt_q[0] @ R_post[0].T
        R_pre_al = np.einsum("ij,njk->nik", R_align, R_pre)
        R_post_al = np.einsum("ij,njk->nik", R_align, R_post)

        rpy_pre = rot_to_rpy_deg(R_pre_al)
        rpy_post = rot_to_rpy_deg(R_post_al)
        # Body-frame attitude error relative to GT: R_err = R_gt^T R_est
        R_err_pre = np.einsum("nji,njk->nik", R_gt_q, R_pre_al)
        R_err_post = np.einsum("nji,njk->nik", R_gt_q, R_post_al)
        e_pre = rot_to_rpy_deg(R_err_pre)
        e_post = rot_to_rpy_deg(R_err_post)

        # Adjacent-scan angular velocity
        w_pre = log_so3_batch(np.einsum("nji,njk->nik", R_pre[:-1], R_pre[1:])) / dt[:, None]
        w_post = log_so3_batch(np.einsum("nji,njk->nik", R_post[:-1], R_post[1:])) / dt[:, None]

        sub = {}
        for cname, arr in (
            ("roll_pre_deg", rpy_pre[:, 0]), ("pitch_pre_deg", rpy_pre[:, 1]),
            ("roll_post_deg", rpy_post[:, 0]), ("pitch_post_deg", rpy_post[:, 1]),
            ("e_roll_pre_deg", e_pre[:, 0]), ("e_pitch_pre_deg", e_pre[:, 1]),
            ("e_roll_post_deg", e_post[:, 0]), ("e_pitch_post_deg", e_post[:, 1]),
            ("w_pre_x", w_pre[:, 0]), ("w_pre_y", w_pre[:, 1]),
            ("w_post_x", w_post[:, 0]), ("w_post_y", w_post[:, 1]),
        ):
            f256, P256, _ = welch_psd_1sided(arr, fs, 256)
            f512, P512_r, _ = welch_psd_1sided(arr, fs, 512)
            P512 = smooth_boxcar(f512, P512_r, 0.20)
            sub[cname] = {
                "f256": f256, "P256": P256, "prom_256": tgt_prominence(f256, P256),
                "f512": f512, "P512": P512, "prom_512": tgt_prominence(f512, P512),
            }
        out[name] = sub
    return out


# ---------------------------------------------------------------------------
# Module M4: Exact VAG Offline Replay (faithful to vag_gravity_anchor.hpp)
# ---------------------------------------------------------------------------

def replay_vag_exact(st: np.ndarray, m300: dict, gt: dict, vel_window: int,
                     mode: str, gyro_comp_alpha: float = 0.15, norm_gate_sigma: float = 0.6, dR_cal=None):
    """Exact line-by-line reproduction of VagGravityAnchor::prepareScan & pushPosterior.

    mode:
      - 'v_post': uses run's own posterior (R_post, p_post) from states.csv
      - 'v_gt'  : uses GT leveled poses (R_gt, p_gt) interpolated at t_end
      - 'no_vcomp': vel_comp_enable = False (pure f_b)
    """
    n = len(st)
    tb = st[:, 0]
    te = st[:, 1]
    logged_imu_cnt = st[:, 2].astype(int)
    t_front = st[:, 3]
    t_back = st[:, 4]
    bg_pre = st[:, 19:22]
    R_pre_all = quat_xyzw_to_R(st[:, 12:16])
    R_post_all = quat_xyzw_to_R(st[:, 38:42])
    p_post_all = st[:, 35:38]
    g_init_logged = st[0, 25:28]
    g_mag = float(np.linalg.norm(g_init_logged))  # 9.81

    # Reconstruct acc_scale from initial static IMU samples before scan 0
    m_init = m300["t_s"] <= t_front[0]
    if np.sum(m_init) >= 10:
        mean_acc_init = m300["acc"][m_init].mean(0)
        acc_scale = g_mag / float(np.linalg.norm(mean_acc_init))
        g_init_rebuilt = -mean_acc_init / np.linalg.norm(mean_acc_init) * g_mag
        g_init_ang_err_deg = float(np.degrees(np.arccos(np.clip(
            np.dot(g_init_rebuilt / np.linalg.norm(g_init_rebuilt),
                   g_init_logged / np.linalg.norm(g_init_logged)), -1.0, 1.0))))
    else:
        acc_scale = 1.0
        g_init_ang_err_deg = float("nan")

    p_gt_q, R_gt_q = interp_gt_poses(gt, te)
    if dR_cal is not None:
        R_gt_q = R_gt_q @ dR_cal.T

    # Set pose source and world reference up vector
    if mode == "v_gt":
        R_src = R_gt_q
        p_src = p_gt_q
        u_w_ref = np.array([0.0, 0.0, 1.0], dtype=np.float64)
        vel_comp_enable = True
    elif mode == "v_post":
        R_src = R_post_all
        p_src = p_post_all
        u_w_ref = (-g_init_logged) / np.linalg.norm(g_init_logged)
        vel_comp_enable = True
    elif mode == "no_vcomp":
        R_src = R_post_all
        p_src = p_post_all
        u_w_ref = (-g_init_logged) / np.linalg.norm(g_init_logged)
        vel_comp_enable = False
    else:
        raise ValueError(mode)

    W = vel_window
    buf = []
    mid_inited = False
    u_b_mid = u_w_ref.copy()
    u_b_cur = u_w_ref.copy()

    u_b_cur_arr = np.full((n, 3), np.nan)
    g_raw_mid_arr = np.full((n, 3), np.nan)
    gate_arr = np.full(n, np.nan)
    ready_arr = np.zeros(n, dtype=bool)
    innov_arr = np.full((n, 3), np.nan)  # u_pred_pre - u_b_cur
    sliced_cnt = np.zeros(n, dtype=int)

    eps = 5e-5
    t_imu = m300["t_s"]
    acc_imu = m300["acc"]
    gyr_imu = m300["gyr"]

    for k in range(n):
        a = int(np.searchsorted(t_imu, t_front[k] - eps, side="left"))
        b = int(np.searchsorted(t_imu, t_back[k] + eps, side="right"))
        sliced_cnt[k] = b - a
        if b <= a:
            continue
        accs = acc_imu[a:b] * acc_scale
        gyrs = gyr_imu[a:b] - bg_pre[k]
        ts_s = t_imu[a:b]

        f_b = accs.mean(0)
        omega_b = gyrs.mean(0)
        dR = np.eye(3)
        for i in range(len(ts_s) - 1):
            dt_i = float(ts_s[i + 1] - ts_s[i])
            if 0.0 < dt_i < 0.05:
                w_mid = 0.5 * (gyrs[i] + gyrs[i + 1])
                dR = dR @ exp_so3(w_mid * dt_i)

        pending = {
            "t_end": float(te[k]),
            "f_b": f_b,
            "omega_b": omega_b,
            "dR_gyro": dR,
            "R_post": None,
            "p_post": None,
            "v_b": np.zeros(3),
            "has_post": False,
            "has_vel": False,
        }

        N = len(buf)
        can_compute = (N >= W) and all(buf[i]["has_vel"] for i in range(N - W, N))
        if not can_compute:
            u_b_cur = dR.T @ u_b_cur
            u_b_cur /= np.linalg.norm(u_b_cur)
        else:
            mid = N - (W + 1) // 2
            t_win = np.array([buf[i]["t_end"] for i in range(N - W, N)])
            v_win = np.array([buf[i]["v_b"] for i in range(N - W, N)])
            t_mean = float(np.mean(t_win))
            v_mean = np.mean(v_win, axis=0)
            tau = t_win - t_mean
            denom = float(np.sum(tau ** 2))
            dv_b = (tau[:, None] * (v_win - v_mean)).sum(0) / denom if denom > 1e-6 else np.zeros(3)

            if vel_comp_enable:
                a_dyn = dv_b + np.cross(buf[mid]["omega_b"], v_mean)
            else:
                a_dyn = np.zeros(3)

            g_raw_mid = buf[mid]["f_b"] - a_dyn
            g_raw_mid_arr[k] = g_raw_mid

            g_norm = float(np.linalg.norm(g_raw_mid))
            e_norm = abs(g_norm - g_mag)
            sig = max(0.05, norm_gate_sigma)
            gate = math.exp(-0.5 * (e_norm * e_norm) / (sig * sig))
            if g_norm < 0.5 * g_mag or g_norm > 1.5 * g_mag:
                gate = 0.0

            # Step C: Complementary filter on S^2 at midpoint
            if not mid_inited:
                u_pred_mid = buf[mid]["R_post"].T @ u_w_ref
                u_pred_mid /= np.linalg.norm(u_pred_mid)
                mid_inited = True
            else:
                u_pred_mid = buf[mid]["dR_gyro"].T @ u_b_mid
                u_pred_mid /= np.linalg.norm(u_pred_mid)

            alpha = gyro_comp_alpha * gate
            if g_norm > 1e-3 and alpha > 1e-6:
                u_meas_mid = g_raw_mid / g_norm
                u_b_mid = (1.0 - alpha) * u_pred_mid + alpha * u_meas_mid
                u_b_mid /= np.linalg.norm(u_b_mid)
            else:
                u_b_mid = u_pred_mid

            # Step D: Forward gyro propagation (W+1)/2 scans to current scan end t_k
            dR_fwd = buf[mid + 1]["dR_gyro"].copy()
            for i in range(mid + 2, N):
                dR_fwd = dR_fwd @ buf[i]["dR_gyro"]
            dR_fwd = dR_fwd @ pending["dR_gyro"]
            u_b_cur = dR_fwd.T @ u_b_mid
            u_b_cur /= np.linalg.norm(u_b_cur)

            u_b_cur_arr[k] = u_b_cur
            gate_arr[k] = gate
            ready_arr[k] = True

            # Gravity innovation before update: res_g = u_pred - u_b_cur
            # In v_gt mode, compare against GT true body-frame up vector R_gt^T u_w_ref
            R_pred_k = R_gt_q[k] if mode == "v_gt" else R_pre_all[k]
            u_pred_k = R_pred_k.T @ u_w_ref
            innov_arr[k] = u_pred_k - u_b_cur

        # pushPosterior
        pending["R_post"] = R_src[k]
        pending["p_post"] = p_src[k]
        pending["has_post"] = True
        if len(buf) > 0 and buf[-1]["has_post"]:
            dt_k = pending["t_end"] - buf[-1]["t_end"]
            if 1e-3 < dt_k < 1.0:
                dp_w = p_src[k] - buf[-1]["p_post"]
                pending["v_b"] = R_src[k].T @ (dp_w / dt_k)
                pending["has_vel"] = True
        buf.append(pending)
        while len(buf) > W + 1:
            buf.pop(0)

    # Convert vectors to body-frame roll/pitch angles in degrees
    # For body-frame up vector u = [u_x, u_y, u_z]: roll = arcsin(u_y), pitch = -arcsin(u_x)
    g_norm_all = np.linalg.norm(g_raw_mid_arr, axis=1, keepdims=True)
    g_unit = g_raw_mid_arr / np.maximum(g_norm_all, 1e-9)
    g_raw_roll_deg = np.degrees(np.arcsin(np.clip(g_unit[:, 1], -1.0, 1.0)))
    g_raw_pitch_deg = -np.degrees(np.arcsin(np.clip(g_unit[:, 0], -1.0, 1.0)))

    u_roll_deg = np.degrees(np.arcsin(np.clip(u_b_cur_arr[:, 1], -1.0, 1.0)))
    u_pitch_deg = -np.degrees(np.arcsin(np.clip(u_b_cur_arr[:, 0], -1.0, 1.0)))

    # Small-angle innovation torque equivalent (rad -> deg):
    # laserMapping.cpp: row 1 constrains roll => dtheta_x ~ -(u_pred_y - u_b_cur_y)
    #                   row 0 constrains pitch => dtheta_y ~ +(u_pred_x - u_b_cur_x)
    innov_roll_deg = -np.degrees(innov_arr[:, 1])
    innov_pitch_deg = np.degrees(innov_arr[:, 0])

    # Also gravity measurement error relative to true GT up vector u_true = R_gt^T [0,0,1]
    u_true = R_gt_q[:, 2, :]  # (N, 3): 3rd row of R_gt is R_gt^T @ [0,0,1]
    u_true_roll_deg = np.degrees(np.arcsin(np.clip(u_true[:, 1], -1.0, 1.0)))
    u_true_pitch_deg = -np.degrees(np.arcsin(np.clip(u_true[:, 0], -1.0, 1.0)))
    err_u_roll_deg = u_roll_deg - u_true_roll_deg
    err_u_pitch_deg = u_pitch_deg - u_true_pitch_deg

    cnt_diff = np.abs(sliced_cnt - logged_imu_cnt)
    return {
        "mode": mode, "W": W, "n_scans": n, "n_ready": int(np.sum(ready_arr)),
        "acc_scale": float(acc_scale), "g_init_ang_err_deg": g_init_ang_err_deg,
        "imu_cnt_exact_match_pct": float(100.0 * np.mean(cnt_diff == 0)),
        "imu_cnt_le1_match_pct": float(100.0 * np.mean(cnt_diff <= 1)),
        "imu_cnt_max_abs_err": int(np.max(cnt_diff)),
        "gate_mean": float(np.nanmean(gate_arr)),
        "gate_p10": float(np.nanpercentile(gate_arr, 10)),
        "ready": ready_arr, "gate": gate_arr,
        "g_raw_roll_deg": g_raw_roll_deg, "g_raw_pitch_deg": g_raw_pitch_deg,
        "u_roll_deg": u_roll_deg, "u_pitch_deg": u_pitch_deg,
        "err_u_roll_deg": err_u_roll_deg, "err_u_pitch_deg": err_u_pitch_deg,
        "innov_roll_deg": innov_roll_deg, "innov_pitch_deg": innov_pitch_deg,
    }


def run_m4(e1_dir: pathlib.Path, m300: dict, gt: dict, dR_cal=None):
    out = {}
    for w_name, W in (("W5", 5), ("W7", 7), ("W9", 9)):
        rd = e1_dir / w_name
        st = load_states_clean(rd)
        fs = float(1.0 / np.median(np.diff(st[:, 1])))
        drot_roll = np.degrees(st[:, 107])
        drot_pitch = np.degrees(st[:, 108])

        modes = {}
        for mode in ("v_post", "v_gt", "no_vcomp"):
            rp = replay_vag_exact(st, m300, gt, W, mode, dR_cal=dR_cal)
            m = rp["ready"]
            # Trim to contiguous ready tail
            i0 = int(np.argmax(m))
            sub = {
                "meta": {k: rp[k] for k in (
                    "mode", "W", "n_scans", "n_ready", "acc_scale", "g_init_ang_err_deg",
                    "imu_cnt_exact_match_pct", "imu_cnt_le1_match_pct", "imu_cnt_max_abs_err",
                    "gate_mean", "gate_p10"
                )}
            }
            for sname, arr in (
                ("g_raw_roll", rp["g_raw_roll_deg"][i0:]),
                ("g_raw_pitch", rp["g_raw_pitch_deg"][i0:]),
                ("u_roll", rp["u_roll_deg"][i0:]),
                ("u_pitch", rp["u_pitch_deg"][i0:]),
                ("err_u_roll", rp["err_u_roll_deg"][i0:]),
                ("err_u_pitch", rp["err_u_pitch_deg"][i0:]),
                ("innov_roll", rp["innov_roll_deg"][i0:]),
                ("innov_pitch", rp["innov_pitch_deg"][i0:]),
            ):
                f256, P256, _ = welch_psd_1sided(arr, fs, 256)
                f512, P512_r, _ = welch_psd_1sided(arr, fs, 512)
                P512 = smooth_boxcar(f512, P512_r, 0.20)
                sub[sname] = {
                    "f256": f256, "P256": P256, "prom_256": tgt_prominence(f256, P256),
                    "f512": f512, "P512": P512, "prom_512": tgt_prominence(f512, P512),
                }
            # Cross-spectral coherence with actual drot_roll & drot_pitch
            for sname, arr, drot_ax in (
                ("u_roll_vs_drot_roll", rp["u_roll_deg"][i0:], drot_roll[i0:]),
                ("err_u_roll_vs_drot_roll", rp["err_u_roll_deg"][i0:], drot_roll[i0:]),
                ("innov_roll_vs_drot_roll", rp["innov_roll_deg"][i0:], drot_roll[i0:]),
                ("innov_pitch_vs_drot_pitch", rp["innov_pitch_deg"][i0:], drot_pitch[i0:]),
            ):
                f256, Pxx, Pyy, Pxy, g2, ph, _ = welch_cpsd_1sided(arr, drot_ax, fs, 256)
                mt = band_mask(f256, B_TGT[0], B_TGT[1])
                m_ring = band_mask(f256, 1.0, 3.5)
                # Time-domain Pearson r & linear regression slope (drot = slope * x + b)
                ok = np.isfinite(arr) & np.isfinite(drot_ax)
                x0 = arr[ok] - np.mean(arr[ok])
                y0 = drot_ax[ok] - np.mean(drot_ax[ok])
                r_td = float(np.dot(x0, y0) / max(np.linalg.norm(x0) * np.linalg.norm(y0), 1e-30))
                slope_td = float(np.dot(x0, y0) / max(np.dot(x0, x0), 1e-30))
                # Spectral transfer gain |S_xy| / S_xx in ringing band & B_tgt
                gain_f = np.abs(Pxy) / np.maximum(Pxx, 1e-30)
                sub[sname] = {
                    "f256": f256, "gamma2": g2, "phase_deg": ph, "gain": gain_f,
                    "r_time": r_td, "slope_time": slope_td,
                    "gamma2_tgt_mean": float(np.mean(g2[mt])),
                    "gamma2_tgt_max": float(np.max(g2[mt])),
                    "phase_tgt_mean_deg": float(np.mean(ph[mt])),
                    "gain_tgt_mean": float(np.mean(gain_f[mt])),
                    "gamma2_ring_mean": float(np.mean(g2[m_ring])),
                    "gain_ring_mean": float(np.mean(gain_f[m_ring])),
                }
            # Store raw arrays for plotting consistency scatter if W9 v_post
            if w_name == "W9" and mode == "v_post":
                sub["_scatter_innov_roll"] = rp["innov_roll_deg"][i0:]
                sub["_scatter_drot_roll"] = drot_roll[i0:]
                sub["_scatter_gate"] = rp["gate"][i0:]
            modes[mode] = sub

        # Compare v_post vs v_gt amplification and open-loop drot prediction share
        f256 = modes["v_gt"]["u_roll"]["f256"]
        mt = band_mask(f256, B_TGT[0], B_TGT[1])
        f_dr, P_dr_roll, _ = welch_psd_1sided(drot_roll, fs, 256)
        # Open-loop predicted drot_roll = K_g(0.50) * (-err_u_roll) (or K_g * innov_roll(v_gt))
        # Note: in v_gt mode, innov_roll_deg = -(u_true_y - u_b_cur(v_gt)_y) = err_u_roll_deg!
        P_ol_drot_pred = (K_G_050 ** 2) * modes["v_gt"]["innov_roll"]["P256"]
        P_ol_u_pred = (K_G_050 ** 2) * modes["v_gt"]["u_roll"]["P256"]

        amp_u_mean = float(np.mean(modes["v_post"]["u_roll"]["P256"][mt]) /
                           max(np.mean(modes["v_gt"]["u_roll"]["P256"][mt]), 1e-30))
        amp_u_max = float(np.max(modes["v_post"]["u_roll"]["P256"][mt]) /
                          max(np.max(modes["v_gt"]["u_roll"]["P256"][mt]), 1e-30))
        amp_err_mean = float(np.mean(modes["v_post"]["err_u_roll"]["P256"][mt]) /
                             max(np.mean(modes["v_gt"]["err_u_roll"]["P256"][mt]), 1e-30))
        amp_innov_mean = float(np.mean(modes["v_post"]["innov_roll"]["P256"][mt]) /
                               max(np.mean(modes["v_gt"]["innov_roll"]["P256"][mt]), 1e-30))
        amp_graw_mean = float(np.mean(modes["v_post"]["g_raw_roll"]["P256"][mt]) /
                              max(np.mean(modes["v_gt"]["g_raw_roll"]["P256"][mt]), 1e-30))
        ol_share_innov_pct = float(100.0 * np.mean(P_ol_drot_pred[mt]) /
                                   max(np.mean(P_dr_roll[mt]), 1e-30))
        ol_share_u_pct = float(100.0 * np.mean(P_ol_u_pred[mt]) /
                               max(np.mean(P_dr_roll[mt]), 1e-30))

        out[w_name] = {
            "modes": modes,
            "drot_roll_P256": P_dr_roll,
            "summary": {
                "amp_u_roll_vpost_over_vgt_mean": amp_u_mean,
                "amp_u_roll_vpost_over_vgt_max": amp_u_max,
                "amp_err_u_roll_vpost_over_vgt_mean": amp_err_mean,
                "amp_innov_roll_vpost_over_vgt_mean": amp_innov_mean,
                "amp_graw_roll_vpost_over_vgt_mean": amp_graw_mean,
                "ol_drot_pred_share_innov_pct": ol_share_innov_pct,
                "ol_drot_pred_share_u_pct": ol_share_u_pct,
                "consistency_note": (
                    "待验证（直接比对）：states.csv 未落盘 u_b_cur 与 cur_gate，无法逐帧比特级核对；"
                    "已完成三项间接一致性校验：(1) IMU 切片样本数 vs col2；(2) g_init 与 acc_scale 复原；"
                    "(3) 重放 innov(v_post) 与落盘 drot 的符号、相关系数及增益斜率对照 K_g(0.50)=0.333。"
                ),
            },
        }
    return out


# ---------------------------------------------------------------------------
# Module M5: Speed-Stratified Spectra & Continuous STFT Speed Correlation
# ---------------------------------------------------------------------------

def run_m5_beltway(m300: dict, ref: dict, gt: dict, w9_states: np.ndarray):
    v_m300 = np.interp(m300["t_s"], gt["ts"], gt["speed"])
    v_w9 = np.interp(w9_states[:, 1], gt["ts"], gt["speed"])
    drot_w9_roll = np.degrees(w9_states[:, 107])
    fs_w9 = float(1.0 / np.median(np.diff(w9_states[:, 1])))

    # Speed bins: [0, 0.5), [5, 10), [10, 14), [14, 18)
    bins = [
        ("static_0_0.5", 0.0, 0.5),
        ("v_5_10", 5.0, 10.0),
        ("v_10_14", 10.0, 14.0),
        ("v_14_18", 14.0, 18.5),
    ]
    strat = {}
    for bname, vlo, vhi in bins:
        msk_m = (v_m300 >= vlo) & (v_m300 < vhi)
        dur_s = float(np.sum(msk_m) / m300["fs"])
        # Use nperseg=1024 (~4.1s) so contiguous speed runs yield solid segment counts
        nperseg_use = 1024
        runs = contiguous_runs(msk_m, nperseg_use)
        if len(runs) == 0:
            nperseg_use = 512
        b_out = {"v_lo": vlo, "v_hi": vhi, "dur_s": dur_s, "v_mean": float(np.mean(v_m300[msk_m])) if np.any(msk_m) else float("nan"),
                 "nperseg": nperseg_use}
        for cname, arr in (("gyr_x", m300["gyr"][:, 0]), ("acc_y", m300["acc"][:, 1]),
                           ("gyr_y", m300["gyr"][:, 1]), ("acc_x", m300["acc"][:, 0])):
            f, P, nseg, nrun = welch_masked_1sided(arr, msk_m, m300["fs"], nperseg_use)
            # Dominant peak in [1.5, 3.5] Hz
            m_srch = band_mask(f, 1.5, 3.5)
            f_pk_srch = float(f[m_srch][int(np.argmax(P[m_srch]))]) if np.all(np.isfinite(P[m_srch])) else float("nan")
            S_pk_srch = float(np.max(P[m_srch])) if np.all(np.isfinite(P[m_srch])) else float("nan")
            b_out[cname] = {
                "f": f, "P": P, "nseg": nseg, "nrun": nrun,
                "prom": tgt_prominence(f, P),
                "f_pk_15_35": f_pk_srch, "S_pk_15_35": S_pk_srch,
            }
        # Also 10 Hz W9 drot_roll in this speed bin (nperseg=64 = 6.4s, fallback 32)
        msk_10 = (v_w9 >= vlo) & (v_w9 < vhi)
        n10 = 64 if len(contiguous_runs(msk_10, 64)) > 0 else 32
        f10, P10, nseg10, _ = welch_masked_1sided(drot_w9_roll, msk_10, fs_w9, n10)
        b_out["w9_drot_roll"] = {
            "f": f10, "P": P10, "nseg": nseg10, "nperseg": n10,
            "prom": tgt_prominence(f10, P10),
        }
        strat[bname] = b_out

    # Speed-bin peak frequency shift & static-vs-moving power ratio
    moving_bins = ("v_5_10", "v_10_14", "v_14_18")
    bin_summary = {}
    for cname in ("gyr_x", "acc_y"):
        fpks = [strat[b][cname]["f_pk_15_35"] for b in moving_bins]
        vmeans = [strat[b]["v_mean"] for b in moving_bins]
        s_stat = strat["static_0_0.5"][cname]["prom"]["S_mean_tgt"]
        s_mov_mean = float(np.mean([strat[b][cname]["prom"]["S_mean_tgt"] for b in moving_bins]))
        bin_summary[cname] = {
            "f_pk_by_bin": dict(zip(moving_bins, fpks)),
            "v_mean_by_bin": dict(zip(moving_bins, vmeans)),
            "max_df_hz": float(np.nanmax(fpks) - np.nanmin(fpks)),
            "static_tgt_mean": s_stat,
            "moving_tgt_mean": s_mov_mean,
            "moving_over_static_ratio": float(s_mov_mean / max(s_stat, 1e-30)),
        }

    # Continuous STFT (250 Hz: 1024 window = 4.1s, hop 256 = 1.02s; 10 Hz: 64 window = 6.4s, hop 16 = 1.6s)
    def stft_ridge(x, t_rel, v_arr, fs, nwin, hop, f_lo=1.5, f_hi=3.5, v_min=3.0):
        w = np.hanning(nwin)
        norm = fs * float(np.sum(w ** 2))
        f = np.fft.rfftfreq(nwin, 1.0 / fs)
        m_band = (f >= f_lo) & (f <= f_hi)
        t_centers, v_means, f_pks, S_pks, specs = [], [], [], [], []
        for s in range(0, len(x) - nwin + 1, hop):
            seg = x[s:s + nwin]
            X = np.fft.rfft((seg - np.mean(seg)) * w)
            P = (X.real ** 2 + X.imag ** 2) / norm
            P[1:-1] *= 2.0
            t_centers.append(float(np.mean(t_rel[s:s + nwin])))
            v_means.append(float(np.mean(v_arr[s:s + nwin])))
            f_pks.append(float(f[m_band][int(np.argmax(P[m_band]))]))
            S_pks.append(float(np.max(P[m_band])))
            specs.append(P)
        t_centers = np.asarray(t_centers)
        v_means = np.asarray(v_means)
        f_pks = np.asarray(f_pks)
        S_pks = np.asarray(S_pks)
        specs = np.asarray(specs)  # (n_frames, n_freq)

        # Linear regression f_pk vs v on moving windows (v >= v_min)
        ok = v_means >= v_min
        if np.sum(ok) >= 5:
            vx, fy = v_means[ok], f_pks[ok]
            vx0, fy0 = vx - vx.mean(), fy - fy.mean()
            denom = float(np.dot(vx0, vx0))
            slope = float(np.dot(vx0, fy0) / max(denom, 1e-30))
            intercept = float(fy.mean() - slope * vx.mean())
            r = float(np.dot(vx0, fy0) / max(np.linalg.norm(vx0) * np.linalg.norm(fy0), 1e-30))
            r2 = r * r
            in_tgt_pct = float(100.0 * np.mean((fy >= B_TGT[0]) & (fy <= B_TGT[1])))
        else:
            slope = intercept = r = r2 = in_tgt_pct = float("nan")
        return {
            "f": f, "t": t_centers, "v": v_means, "f_pk": f_pks, "S_pk": S_pks, "specs": specs,
            "n_moving_windows": int(np.sum(ok)),
            "r": r, "r2": r2, "slope_hz_per_mps": slope, "intercept_hz": intercept,
            "implied_circ_m": float(1.0 / abs(slope)) if abs(slope) > 1e-4 else float("inf"),
            "f_pk_med_moving": float(np.median(f_pks[ok])) if np.any(ok) else float("nan"),
            "f_pk_iqr_moving": float(np.percentile(f_pks[ok], 75) - np.percentile(f_pks[ok], 25)) if np.any(ok) else float("nan"),
            "in_tgt_pct": in_tgt_pct,
        }

    stft_acc_y = stft_ridge(m300["acc"][:, 1], m300["t_rel"], v_m300, m300["fs"], 1024, 256)
    stft_gyr_x = stft_ridge(m300["gyr"][:, 0], m300["t_rel"], v_m300, m300["fs"], 1024, 256)
    stft_w9_drot = stft_ridge(drot_w9_roll, w9_states[:, 1] - w9_states[0, 1], v_w9, fs_w9, 64, 16)
    # Also check high-freq wheel harmonic ridge in [5, 15] Hz on acc_y
    stft_acc_y_hf = stft_ridge(m300["acc"][:, 1], m300["t_rel"], v_m300, m300["fs"], 1024, 256, f_lo=5.0, f_hi=15.0)

    return {
        "stratified": strat,
        "bin_summary": bin_summary,
        "stft_acc_y": stft_acc_y,
        "stft_gyr_x": stft_gyr_x,
        "stft_w9_drot": stft_w9_drot,
        "stft_acc_y_hf": stft_acc_y_hf,
    }


def run_m5_parking(m300: dict, ref: dict, gt: dict):
    v_m300 = np.interp(m300["t_s"], gt["ts"], gt["speed"])
    v_ref = np.interp(ref["t_s"], gt["ts"], gt["speed"])
    out = {}
    for bname, vlo, vhi in (("static_0_0.5", 0.0, 0.5), ("moving_1_5", 1.0, 5.5)):
        msk_m = (v_m300 >= vlo) & (v_m300 < vhi)
        msk_r = (v_ref >= vlo) & (v_ref < vhi)
        b_out = {"v_lo": vlo, "v_hi": vhi,
                 "dur_s": float(np.sum(msk_m) / m300["fs"]),
                 "v_mean": float(np.mean(v_m300[msk_m])) if np.any(msk_m) else float("nan")}
        for tag, imu, msk, nseg_w in (("m300", m300, msk_m, 2048), ("refsys", ref, msk_r, 1600)):
            nuse = nseg_w if len(contiguous_runs(msk, nseg_w)) > 0 else nseg_w // 2
            sub = {"nperseg": nuse}
            for cname, arr in (("gyr_x", imu["gyr"][:, 0]), ("acc_y", imu["acc"][:, 1]),
                               ("gyr_y", imu["gyr"][:, 1]), ("acc_x", imu["acc"][:, 0])):
                f, P, nseg, nrun = welch_masked_1sided(arr, msk, imu["fs"], nuse)
                sub[cname] = {"f": f, "P": P, "nseg": nseg, "nrun": nrun, "prom": tgt_prominence(f, P)}
            b_out[tag] = sub
        out[bname] = b_out
    return out


# ---------------------------------------------------------------------------
# Pre-locked Verdict Matrix Evaluator (DO NOT ALTER THRESHOLDS)
# ---------------------------------------------------------------------------

def evaluate_prelocked_matrix(m0, m1_bw, m1_pg, m3, m4, m5_bw, m5_pg):
    """Evaluate every pre-locked support & falsification criterion with exact values and True/False."""
    verdicts = {}

    # --- 1. H_denom ---
    c0_dip_256 = m0["c0_mean"]["roll"]["prom_256"]["dip_ratio"]
    c0_dip_512 = m0["c0_mean"]["roll"]["prom_512"]["dip_ratio"]
    w5_raw_prom_256 = m0["e1_runs"]["W5"]["roll"]["prom_256"]["prom"]
    w7_raw_prom_256 = m0["e1_runs"]["W7"]["roll"]["prom_256"]["prom"]
    w9_raw_prom_256 = m0["w9_mean"]["roll"]["prom_256"]["prom"]
    w5_raw_prom_512 = m0["e1_runs"]["W5"]["roll"]["prom_512"]["prom"]
    w7_raw_prom_512 = m0["e1_runs"]["W7"]["roll"]["prom_512"]["prom"]
    w9_raw_prom_512 = m0["w9_mean"]["roll"]["prom_512"]["prom"]

    hd_sup1 = (c0_dip_256 <= 0.45)
    hd_sup2 = (w5_raw_prom_256 < 1.8) and (w7_raw_prom_256 < 1.8)
    hd_fal1 = (c0_dip_256 >= 0.70)
    hd_fal2 = (w9_raw_prom_256 >= 2.5) and (w7_raw_prom_256 >= 2.5)
    verdicts["H_denom"] = {
        "support_checks": {
            "C0_3rep_dip_le_0.45 (W256)": {"val": c0_dip_256, "val_w512": c0_dip_512, "thresh": "<= 0.45", "pass": bool(hd_sup1)},
            "raw_PSD_W5_W7_prom_lt_1.8 (W256)": {"val_W5": w5_raw_prom_256, "val_W7": w7_raw_prom_256,
                                                 "val_W5_512": w5_raw_prom_512, "val_W7_512": w7_raw_prom_512,
                                                 "thresh": "< 1.8 (both W5 & W7)", "pass": bool(hd_sup2)},
        },
        "falsify_checks": {
            "C0_3rep_flat_ge_0.70 (W256)": {"val": c0_dip_256, "val_w512": c0_dip_512, "thresh": ">= 0.70", "triggered": bool(hd_fal1)},
            "raw_PSD_W9_and_W7_prom_ge_2.5 (W256)": {"val_W9": w9_raw_prom_256, "val_W7": w7_raw_prom_256,
                                                     "val_W9_512": w9_raw_prom_512, "val_W7_512": w7_raw_prom_512,
                                                     "thresh": ">= 2.5 (both W9 & W7)", "triggered": bool(hd_fal2)},
        },
        "supported": bool(hd_sup1 and hd_sup2),
        "falsified": bool(hd_fal1 or hd_fal2),
    }

    # --- 2. H_body ---
    m300_wx = m1_bw["m300"]["moving"]["gyr_x"]["prom"]["prom"]
    m300_ay = m1_bw["m300"]["moving"]["acc_y"]["prom"]["prom"]
    m300_wy = m1_bw["m300"]["moving"]["gyr_y"]["prom"]["prom"]
    m300_ax = m1_bw["m300"]["moving"]["acc_x"]["prom"]["prom"]
    ref_wx = m1_bw["refsys"]["moving"]["gyr_x"]["prom"]["prom"]
    ref_ay = m1_bw["refsys"]["moving"]["acc_y"]["prom"]["prom"]
    ref_wy = m1_bw["refsys"]["moving"]["gyr_y"]["prom"]["prom"]
    ref_ax = m1_bw["refsys"]["moving"]["acc_x"]["prom"]["prom"]

    g2_m300 = m1_bw["m300"]["moving"]["xspec_roll"]["at_pk_gamma2"]
    heff_m300 = m1_bw["m300"]["moving"]["xspec_roll"]["at_pk_h_eff_m"]
    g2_ref = m1_bw["refsys"]["moving"]["xspec_roll"]["at_pk_gamma2"]
    heff_ref = m1_bw["refsys"]["moving"]["xspec_roll"]["at_pk_h_eff_m"]

    df_gyrx = m5_bw["bin_summary"]["gyr_x"]["max_df_hz"]
    df_accy = m5_bw["bin_summary"]["acc_y"]["max_df_hz"]
    r2_gyrx = m5_bw["stft_gyr_x"]["r2"]
    r2_accy = m5_bw["stft_acc_y"]["r2"]

    u_gt_w9_prom = m4["W9"]["modes"]["v_gt"]["u_roll"]["prom_256"]["prom"]
    u_gt_w7_prom = m4["W7"]["modes"]["v_gt"]["u_roll"]["prom_256"]["prom"]
    u_gt_w5_prom = m4["W5"]["modes"]["v_gt"]["u_roll"]["prom_256"]["prom"]
    fb_y_prom = m1_bw["scan_avg_10hz"]["states_exact"]["fb_y"]["prom_256"]["prom"]

    hb_sup1 = (m300_wx >= 3.0 and m300_ay >= 3.0 and ref_wx >= 3.0 and ref_ay >= 3.0
               and (m300_wx / max(m300_wy, 1e-9) >= 2.0 or m300_ay / max(m300_ax, 1e-9) >= 2.0))
    hb_sup2 = (g2_m300 >= 0.45 and (0.4 <= heff_m300 <= 2.2))
    hb_sup3 = (df_gyrx <= 0.15 and df_accy <= 0.15 and r2_gyrx < 0.30 and r2_accy < 0.30)
    hb_sup4 = (u_gt_w9_prom >= 2.5)
    hb_fal = (m300_wx < 1.8 and m300_ay < 1.8 and fb_y_prom < 1.8)
    verdicts["H_body"] = {
        "support_checks": {
            "dual_IMU_moving_prom_ge_3.0_roll_gt_2x_pitch": {
                "m300_wx": m300_wx, "m300_ay": m300_ay, "m300_wy": m300_wy, "m300_ax": m300_ax,
                "ref_wx": ref_wx, "ref_ay": ref_ay, "ref_wy": ref_wy, "ref_ax": ref_ax,
                "thresh": ">= 3.0 (both IMUs, wx & ay) & roll >= 2x pitch", "pass": bool(hb_sup1),
            },
            "xspec_gamma2_ge_0.45_and_heff_in_0.4_2.2m": {
                "m300_gamma2": g2_m300, "m300_heff_m": heff_m300,
                "ref_gamma2": g2_ref, "ref_heff_m": heff_ref,
                "thresh": "gamma2 >= 0.45 & h_eff in [0.4, 2.2] m", "pass": bool(hb_sup2),
            },
            "speed_invariance_df_le_0.15_and_R2_lt_0.3": {
                "df_gyr_x_hz": df_gyrx, "df_acc_y_hz": df_accy,
                "stft_R2_gyr_x": r2_gyrx, "stft_R2_acc_y": r2_accy,
                "thresh": "|df| <= 0.15 Hz & R^2 < 0.30", "pass": bool(hb_sup3),
            },
            "open_loop_u_b_cur_vgt_prom_ge_2.5": {
                "W9_u_gt_prom_256": u_gt_w9_prom, "W7_u_gt_prom_256": u_gt_w7_prom, "W5_u_gt_prom_256": u_gt_w5_prom,
                "thresh": ">= 2.5", "pass": bool(hb_sup4),
            },
        },
        "falsify_checks": {
            "m300_raw_and_10hz_fby_all_lt_1.8": {
                "m300_wx": m300_wx, "m300_ay": m300_ay, "fb_y_10hz": fb_y_prom,
                "thresh": "all < 1.8", "triggered": bool(hb_fal),
            },
        },
        "supported": bool(hb_sup1 and hb_sup2 and hb_sup3 and hb_sup4),
        "falsified": bool(hb_fal),
    }

    # --- 3. H_alias ---
    al = m1_bw["aliasing_audit"]
    ha_sup1 = (m300_ay < 1.8)
    ha_sup2 = (al["alias_total_share_mean_pct"] >= 50.0 and al["max_single_mother_prom"] >= 5.0)
    ha_sup3 = (fb_y_prom >= 2.5)
    ha_fal1 = (fb_y_prom < 1.8)
    ha_fal2 = (al["alias_total_share_mean_pct"] < 30.0)
    verdicts["H_alias"] = {
        "support_checks": {
            "raw_m300_ay_prom_lt_1.8": {"val": m300_ay, "thresh": "< 1.8", "pass": bool(ha_sup1)},
            "alias_mothers_share_ge_50pct_and_prom_ge_5.0": {
                "alias_total_share_pct": al["alias_total_share_mean_pct"],
                "max_single_mother_share_pct": al["max_single_mother_share_mean_pct"],
                "max_mother_prom": al["max_single_mother_prom"],
                "baseband_share_pct": al["baseband_share_mean_pct"],
                "thresh": "share >= 50% & mother P_prom >= 5.0", "pass": bool(ha_sup2),
            },
            "scan_avg_10hz_fby_prom_ge_2.5": {"val": fb_y_prom, "thresh": ">= 2.5", "pass": bool(ha_sup3)},
        },
        "falsify_checks": {
            "scan_avg_10hz_fby_prom_lt_1.8": {"val": fb_y_prom, "thresh": "< 1.8", "triggered": bool(ha_fal1)},
            "alias_total_share_lt_30pct": {"val": al["alias_total_share_mean_pct"], "thresh": "< 30%", "triggered": bool(ha_fal2)},
        },
        "supported": bool(ha_sup1 and ha_sup2 and ha_sup3),
        "falsified": bool(ha_fal1 or ha_fal2),
    }

    # --- 4. H_speed ---
    stat_ratio_wx = m5_bw["bin_summary"]["gyr_x"]["moving_over_static_ratio"]
    stat_ratio_ay = m5_bw["bin_summary"]["acc_y"]["moving_over_static_ratio"]
    stat_prom_wx = m5_bw["stratified"]["static_0_0.5"]["gyr_x"]["prom"]["prom"]
    stat_prom_ay = m5_bw["stratified"]["static_0_0.5"]["acc_y"]["prom"]["prom"]
    pg_m300_wx = m5_pg["moving_1_5"]["m300"]["gyr_x"]["prom"]["prom"]
    pg_m300_ay = m5_pg["moving_1_5"]["m300"]["acc_y"]["prom"]["prom"]
    pg_ref_wx = m5_pg["moving_1_5"]["refsys"]["gyr_x"]["prom"]["prom"]
    pg_ref_ay = m5_pg["moving_1_5"]["refsys"]["acc_y"]["prom"]["prom"]
    pg_l050_R = m0["pg_ratio"]["roll"]["prom_R256"]["prom"]
    circ_ay = m5_bw["stft_acc_y"]["implied_circ_m"]
    circ_wx = m5_bw["stft_gyr_x"]["implied_circ_m"]

    hs_sup1 = ((r2_accy >= 0.70 and 1.5 <= circ_ay <= 2.6) or (r2_gyrx >= 0.70 and 1.5 <= circ_wx <= 2.6))
    hs_sup2 = (stat_ratio_ay >= 10.0 and stat_ratio_wx >= 10.0)
    hs_sup3 = (pg_m300_wx < 2.5 and pg_m300_ay < 2.5 and pg_l050_R < 2.5)
    hs_fal1 = (stat_prom_wx >= 2.5 or stat_prom_ay >= 2.5)
    hs_fal2 = (df_gyrx <= 0.15 and df_accy <= 0.15)
    hs_fal3 = (pg_m300_wx >= 2.5 or pg_m300_ay >= 2.5 or pg_l050_R >= 2.5)
    verdicts["H_speed"] = {
        "support_checks": {
            "linear_f_vs_v_R2_ge_0.70_phys_wheel": {
                "R2_acc_y": r2_accy, "circ_acc_y_m": circ_ay,
                "R2_gyr_x": r2_gyrx, "circ_gyr_x_m": circ_wx,
                "R2_acc_y_hf_5_15Hz": m5_bw["stft_acc_y_hf"]["r2"],
                "thresh": "R^2 >= 0.70 & C in [1.5, 2.6] m", "pass": bool(hs_sup1),
            },
            "static_power_drop_ge_10x": {
                "mov_over_stat_gyr_x": stat_ratio_wx, "mov_over_stat_acc_y": stat_ratio_ay,
                "static_prom_gyr_x": stat_prom_wx, "static_prom_acc_y": stat_prom_ay,
                "thresh": ">= 10x drop in static", "pass": bool(hs_sup2),
            },
            "ParkingGarage1_no_peak": {
                "pg_m300_wx": pg_m300_wx, "pg_m300_ay": pg_m300_ay,
                "pg_ref_wx": pg_ref_wx, "pg_ref_ay": pg_ref_ay,
                "pg_L050_R256_prom": pg_l050_R,
                "thresh": "< 2.5 on ParkingGarage1", "pass": bool(hs_sup3),
            },
        },
        "falsify_checks": {
            "static_still_has_peak": {"static_prom_wx": stat_prom_wx, "static_prom_ay": stat_prom_ay, "thresh": ">= 2.5", "triggered": bool(hs_fal1)},
            "fixed_freq_across_2x_speed_df_le_0.15": {"df_wx": df_gyrx, "df_ay": df_accy, "thresh": "<= 0.15 Hz", "triggered": bool(hs_fal2)},
            "ParkingGarage1_shows_same_peak": {"pg_m300_wx": pg_m300_wx, "pg_m300_ay": pg_m300_ay, "pg_L050_R": pg_l050_R, "thresh": ">= 2.5", "triggered": bool(hs_fal3)},
        },
        "supported": bool(hs_sup1 and hs_sup2 and hs_sup3),
        "falsified": bool(hs_fal1 or hs_fal2 or hs_fal3),
    }

    # --- 5. H_loop ---
    amp_w9 = m4["W9"]["summary"]["amp_u_roll_vpost_over_vgt_mean"]
    g2_ugt_drot_w9 = m4["W9"]["modes"]["v_gt"]["u_roll_vs_drot_roll"]["gamma2_tgt_mean"]
    g2_ugt_drot_w9_max = m4["W9"]["modes"]["v_gt"]["u_roll_vs_drot_roll"]["gamma2_tgt_max"]
    g2_innov_gt_drot_w9 = m4["W9"]["modes"]["v_gt"]["innov_roll_vs_drot_roll"]["gamma2_tgt_mean"]
    c0_eroll_prom = m3["C0_rep1"]["e_roll_post_deg"]["prom_256"]["prom"]
    # Check raw PSD secondary lobe migration across W7 -> W9
    w7_pks = [p["f_hz"] for p in m0["e1_runs"]["W7"]["roll"]["peaks_512"]]
    w9_pks = [p["f_hz"] for p in m0["w9_mean"]["roll"]["peaks_512"]]
    w7_has_25_31 = any(2.5 <= f <= 3.1 for f in w7_pks)
    w9_has_21_24 = any(2.1 <= f <= 2.4 for f in w9_pks)

    hl_sup1 = (m300_wx < 1.8 and m300_ay < 1.8 and ref_wx < 1.8 and ref_ay < 1.8 and fb_y_prom < 1.8 and u_gt_w9_prom < 1.8)
    hl_sup2 = (amp_w9 >= 5.0 and c0_eroll_prom < 1.8)
    hl_sup3 = (w7_has_25_31 and w9_has_21_24)
    hl_sup4 = None
    hl_fal_l015 = False
    l015_info = None
    if m0["w9_l015_scaling"] is not None:
        sc = m0["w9_l015_scaling"]["roll"]
        hl_sup4 = (sc["ratio_tgt_mean_256"] < 0.08)
        hl_fal_l015 = ((0.10 <= sc["ratio_tgt_mean_256"] <= 0.25) and (sc["ratio_lobe1_mean_256"] < 0.05))
        l015_info = sc
    hl_fal1 = ((fb_y_prom >= 3.0 or u_gt_w9_prom >= 3.0) and (max(g2_ugt_drot_w9, g2_innov_gt_drot_w9) >= 0.50))
    verdicts["H_loop"] = {
        "support_checks": {
            "no_exogenous_peak_all_lt_1.8": {
                "m300_wx": m300_wx, "m300_ay": m300_ay, "ref_wx": ref_wx, "ref_ay": ref_ay,
                "fb_y_10hz": fb_y_prom, "u_gt_w9": u_gt_w9_prom,
                "thresh": "all < 1.8", "pass": bool(hl_sup1),
            },
            "closed_loop_amp_ge_5x_and_C0_clean": {
                "W9_amp_u_vpost_over_vgt": amp_w9, "C0_e_roll_prom": c0_eroll_prom,
                "thresh": "amp >= 5.0 & C0 e_roll < 1.8", "pass": bool(hl_sup2),
            },
            "raw_PSD_lobe2_migrates_W7_to_W9": {
                "W7_raw_peaks_512": w7_pks, "W9_raw_peaks_512": w9_pks,
                "thresh": "W7 in [2.5,3.1] & W9 in [2.1,2.4]", "pass": bool(hl_sup3),
            },
            "W9_L015_decay_lt_0.08": {
                "val": l015_info["ratio_tgt_mean_256"] if l015_info else None,
                "lobe1_val": l015_info["ratio_lobe1_mean_256"] if l015_info else None,
                "thresh": "< 0.08 (if run)", "pass": hl_sup4,
            },
        },
        "falsify_checks": {
            "strong_exog_ge_3.0_and_coherence_ge_0.50": {
                "fb_y_prom": fb_y_prom, "u_gt_prom": u_gt_w9_prom,
                "gamma2_u_gt_drot_mean": g2_ugt_drot_w9, "gamma2_u_gt_drot_max": g2_ugt_drot_w9_max,
                "gamma2_innov_gt_drot_mean": g2_innov_gt_drot_w9,
                "thresh": "prom >= 3.0 & gamma2 >= 0.50", "triggered": bool(hl_fal1),
            },
            "W9_L015_open_loop_scaling_vs_lobe1_collapse": {
                "val_tgt": l015_info["ratio_tgt_mean_256"] if l015_info else None,
                "val_lobe1": l015_info["ratio_lobe1_mean_256"] if l015_info else None,
                "thresh": "tgt in [0.10, 0.25] & lobe1 < 0.05", "triggered": bool(hl_fal_l015),
            },
        },
        "supported": bool(hl_sup1 and hl_sup2 and hl_sup3 and (hl_sup4 is not False)),
        "falsified": bool(hl_fal1 or hl_fal_l015),
    }

    # --- 6. H_hybrid ---
    ol_share_innov = m4["W9"]["summary"]["ol_drot_pred_share_innov_pct"]
    ol_share_u = m4["W9"]["summary"]["ol_drot_pred_share_u_pct"]
    hy_sup1 = ((fb_y_prom >= 1.8 or u_gt_w9_prom >= 1.8) and (10.0 <= ol_share_innov <= 70.0 or 10.0 <= ol_share_u <= 70.0))
    hy_sup2 = (2.0 <= amp_w9 <= 5.0)
    hy_sup3 = None
    if l015_info is not None:
        r_t = l015_info["ratio_tgt_mean_256"]
        r_l1 = l015_info["ratio_lobe1_mean_256"]
        hy_sup3 = ((r_l1 < r_t < OL_SCALE_015_VS_050) or
                   (l015_info["prom_R256_L015"]["prom"] >= 2.5 and r_l1 < 0.08))
    pure_names = ("H_denom", "H_body", "H_alias", "H_speed", "H_loop")
    pure_supported = [k for k in pure_names if verdicts[k]["supported"]]
    pure_not_falsified = [k for k in pure_names if not verdicts[k]["falsified"]]
    hy_fal = (len(pure_supported) == 1 and len(pure_not_falsified) == 1 and pure_supported[0] == pure_not_falsified[0])
    verdicts["H_hybrid"] = {
        "support_checks": {
            "exog_visible_ge_1.8_and_OL_explains_10_70pct": {
                "fb_y_prom": fb_y_prom, "u_gt_w9_prom": u_gt_w9_prom,
                "ol_share_innov_pct": ol_share_innov, "ol_share_u_pct": ol_share_u,
                "thresh": "exog >= 1.8 & OL share in [10%, 70%]", "pass": bool(hy_sup1),
            },
            "closed_loop_amp_2x_to_5x": {
                "W9_amp_u_vpost_over_vgt": amp_w9,
                "W9_amp_innov_vpost_over_vgt": m4["W9"]["summary"]["amp_innov_roll_vpost_over_vgt_mean"],
                "thresh": "2.0 <= amp <= 5.0", "pass": bool(hy_sup2),
            },
            "W9_L015_intermediate_or_residual_peak": {
                "val_tgt": l015_info["ratio_tgt_mean_256"] if l015_info else None,
                "val_lobe1": l015_info["ratio_lobe1_mean_256"] if l015_info else None,
                "prom_R256_L015": l015_info["prom_R256_L015"]["prom"] if l015_info else None,
                "thresh": "between lobe1 & 0.153, or clear peak at L015 while lobe1 vanishes",
                "pass": hy_sup3,
            },
        },
        "falsify_checks": {
            "unique_pure_hypothesis_locked": {
                "pure_supported": pure_supported,
                "pure_not_falsified": pure_not_falsified,
                "triggered": bool(hy_fal),
            },
        },
        "supported": bool(hy_sup1 and hy_sup2 and (hy_sup3 is not False)),
        "falsified": bool(hy_fal),
    }

    # CP2 Gate evaluation
    # Trigger Step 2 (W9_L015) iff:
    # (1) H_hybrid (exog >= 1.8 AND closed-loop amplification), OR
    # (2) gray zone: neither unique pure hypothesis locked (H_loop and exog not cleanly separated)
    exog_ge_18 = (fb_y_prom >= 1.8 or u_gt_w9_prom >= 1.8)
    cl_amp_present = (amp_w9 >= 2.0)
    trigger_reason = []
    if hy_fal:
        cp2_trigger = False
        trigger_reason.append(f"Unique pure hypothesis locked: {pure_supported[0]}; all others falsified.")
    else:
        if exog_ge_18 and cl_amp_present:
            trigger_reason.append(f"Hybrid state: exogenous visible (fb_y={fb_y_prom:.2f}, u_gt={u_gt_w9_prom:.2f}) + closed-loop amp={amp_w9:.2f}x.")
        if not verdicts["H_loop"]["falsified"] and any(not verdicts[k]["falsified"] for k in ("H_body", "H_alias", "H_denom")):
            trigger_reason.append("Gray zone: H_loop and exogenous/denom hypotheses not mutually resolved.")
        if len(pure_supported) == 0:
            trigger_reason.append("No pure hypothesis passed all support criteria (gray zone / hybrid).")
        cp2_trigger = len(trigger_reason) > 0

    verdicts["CP2_gate"] = {
        "trigger_step2_W9_L015": bool(cp2_trigger),
        "pure_supported": pure_supported,
        "pure_not_falsified": pure_not_falsified,
        "reasons": trigger_reason,
    }
    return verdicts


# ---------------------------------------------------------------------------
# Plotting (4 publication-quality diagnostic figures + optional Fig 5)
# ---------------------------------------------------------------------------

def shade_bands(ax):
    ax.axvspan(B_TGT[0], B_TGT[1], color="#e74c3c", alpha=0.18, label=r"$B_{\mathrm{tgt}}$ [2.15,2.38]")
    ax.axvspan(B_BG_LO[0], B_BG_LO[1], color="#95a5a6", alpha=0.12)
    ax.axvspan(B_BG_HI[0], B_BG_HI[1], color="#95a5a6", alpha=0.12, label=r"$B_{\mathrm{bg}}$")


def plot_fig1_m0(m0, out_dir: pathlib.Path):
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0), dpi=150)

    # (a) Beltway1 Roll Raw PSD (Welch-256)
    ax = axes[0, 0]
    shade_bands(ax)
    f = m0["c0_mean"]["roll"]["f256"]
    m = (f >= 0.4) & (f <= 4.8)
    ax.semilogy(f[m], m0["c0_mean"]["roll"]["P256"][m], "k-", lw=2.0, label="C0_base (3-rep mean)")
    ax.semilogy(f[m], m0["c0_reps"][0]["roll"]["P256"][m], "k--", lw=1.0, alpha=0.6, label="C0_base (rep1)")
    for nm, col in (("W3_L015", "#1abc9c"), ("W5", "#3498db"), ("W7", "#e67e22")):
        ax.semilogy(f[m], m0["e1_runs"][nm]["roll"]["P256"][m], color=col, lw=1.5, label=nm)
    ax.semilogy(f[m], m0["w9_mean"]["roll"]["P256"][m], color="#c0392b", lw=2.0, label="W9 (3-rep mean)")
    if "W9_L015" in m0["e1_runs"]:
        ax.semilogy(f[m], m0["e1_runs"]["W9_L015"]["roll"]["P256"][m], color="#8e44ad", lw=1.8, ls="-.", label="W9_L015")
    ax.set_title("(a) Beltway1 Roll Raw drot PSD (Welch-256)")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD (deg$^2$/Hz)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, ncol=2)

    # (b) Beltway1 Roll Ratio vs C0_3rep_mean (Welch-256)
    ax = axes[0, 1]
    shade_bands(ax)
    for nm, col in (("W3_L015", "#1abc9c"), ("W5", "#3498db"), ("W7", "#e67e22"), ("W9", "#c0392b")):
        ax.semilogy(f[m], m0["e1_ratios"][nm]["roll"]["R256_3m"][m], color=col, lw=1.6, label=f"{nm} / C0_3m")
    if "W9_L015" in m0["e1_ratios"]:
        ax.semilogy(f[m], m0["e1_ratios"]["W9_L015"]["roll"]["R256_3m"][m], color="#8e44ad", lw=1.8, ls="-.", label="W9_L015 / C0_3m")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_title("(b) Beltway1 Roll PSD Ratio $R_W$ vs C0 (3-rep mean, W256)")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("Ratio $PSD_W / PSD_{C0}$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # (c) Beltway1 W=5 lambda sweep (L002..L050)
    ax = axes[1, 0]
    shade_bands(ax)
    for lname, col in (("L002", "#2ecc71"), ("L005", "#3498db"), ("L015", "#f39c12"), ("L050", "#c0392b")):
        ax.semilogy(f[m], m0["lam_sweep"][lname]["roll"]["R256"][m], color=col, lw=1.6, label=f"W5 {lname} / C0")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_title(r"(c) Beltway1 $W=5$ $\lambda$-Sweep Roll Ratio (3-rep mean, W256)")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("Ratio $PSD / PSD_{C0}$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # (d) ParkingGarage1 C0 vs L050
    ax = axes[1, 1]
    shade_bands(ax)
    fp = m0["pg_ratio"]["roll"]["f256"]
    mp = (fp >= 0.4) & (fp <= 4.8)
    ax.semilogy(fp[mp], m0["pg_runs"]["C0_base"]["roll"]["P256"][mp], "k-", lw=1.6, label="PG C0_base roll PSD")
    ax.semilogy(fp[mp], m0["pg_runs"]["L050"]["roll"]["P256"][mp], "#c0392b", lw=1.6, label="PG L050 roll PSD")
    ax2 = ax.twinx()
    ax2.semilogy(fp[mp], m0["pg_ratio"]["roll"]["R256"][mp], "#2980b9", lw=1.4, ls="--", label="PG L050/C0 ratio (R)")
    ax2.set_ylabel("Ratio (right axis)", color="#2980b9")
    ax.set_title("(d) ParkingGarage1 Roll Raw PSD & L050/C0 Ratio (3-rep mean)")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD (deg$^2$/Hz)")
    ax.grid(True, alpha=0.3)
    lines1, lab1 = ax.get_legend_handles_labels()
    lines2, lab2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, lab1 + lab2, fontsize=7.5, loc="upper right")

    fig.tight_layout()
    fig.savefig(out_dir / "fig1_m0_denom_and_raw_psd.png")
    plt.close(fig)


def plot_fig2_m1_m2(m1_bw, m2_bw, m3, out_dir: pathlib.Path):
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0), dpi=150)

    # (a) Full-rate moving & static IMU PSD (0.5 - 8 Hz)
    ax = axes[0, 0]
    shade_bands(ax)
    fm = m1_bw["m300"]["moving"]["gyr_x"]["f"]
    mm = (fm >= 0.4) & (fm <= 8.0)
    fr = m1_bw["refsys"]["moving"]["gyr_x"]["f"]
    mr = (fr >= 0.4) & (fr <= 8.0)
    ax.semilogy(fm[mm], m1_bw["m300"]["moving"]["acc_y"]["P"][mm], "#c0392b", lw=1.8, label="m300 acc_y (mov)")
    ax.semilogy(fr[mr], m1_bw["refsys"]["moving"]["acc_y"]["P"][mr], "#e67e22", lw=1.5, ls="--", label="refsys acc_y (mov)")
    ax.semilogy(fm[mm], m1_bw["m300"]["moving"]["acc_x"]["P"][mm], "#7f8c8d", lw=1.2, alpha=0.7, label="m300 acc_x (mov)")
    ax.semilogy(fm[mm], m1_bw["m300"]["static"]["acc_y"]["P"][mm], "#2980b9", lw=1.2, ls=":", label="m300 acc_y (static)")
    ax.semilogy(fm[mm], m1_bw["m300"]["moving"]["gyr_x"]["P"][mm] * 100.0, "#8e44ad", lw=1.4, label="m300 gyr_x x100 (mov)")
    ax.semilogy(fr[mr], m1_bw["refsys"]["moving"]["gyr_x"]["P"][mr] * 100.0, "#16a085", lw=1.3, ls="--", label="refsys gyr_x x100 (mov)")
    ax.set_title("(a) Beltway1 Dual-IMU Full-Rate PSD (250 Hz / 200 Hz)")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD [(m/s$^2$)$^2$/Hz or 100*(rad/s)$^2$/Hz]")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2, ncol=2)

    # (b) Cross-spectral coherence & lever arm h_eff
    ax = axes[0, 1]
    shade_bands(ax)
    xm = m1_bw["m300"]["moving"]["xspec_roll"]
    xr = m1_bw["refsys"]["moving"]["xspec_roll"]
    mm2 = (xm["f"] >= 0.5) & (xm["f"] <= 6.0)
    mr2 = (xr["f"] >= 0.5) & (xr["f"] <= 6.0)
    ax.plot(xm["f"][mm2], xm["gamma2"][mm2], "#c0392b", lw=1.7, label=r"m300 $\gamma^2(a_y,\omega_x)$")
    ax.plot(xr["f"][mr2], xr["gamma2"][mr2], "#e67e22", lw=1.5, ls="--", label=r"refsys $\gamma^2(a_y,\omega_x)$")
    ax.axhline(0.45, color="#c0392b", ls=":", lw=1.0)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel(r"Coherence $\gamma^2$")
    ax2 = ax.twinx()
    ax2.plot(xm["f"][mm2], np.clip(xm["h_eff"][mm2], -0.5, 4.0), "#2980b9", lw=1.4, label=r"m300 $\hat{h}_{\mathrm{eff}}$ (R)")
    ax2.plot(xr["f"][mr2], np.clip(xr["h_eff"][mr2], -0.5, 4.0), "#16a085", lw=1.3, ls="--", label=r"refsys $\hat{h}_{\mathrm{eff}}$ (R)")
    ax2.axhspan(0.4, 2.2, color="#2980b9", alpha=0.08)
    ax2.set_ylim(-0.5, 4.0)
    ax2.set_ylabel(r"Effective Lever Arm $\hat{h}_{\mathrm{eff}}$ (m)", color="#2980b9")
    ax.set_title(r"(b) Roll Cross-Spectral Coherence & Lever Arm $\hat{h}_{\mathrm{eff}}$")
    ax.set_xlabel("Frequency (Hz)")
    ax.grid(True, alpha=0.3)
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, fontsize=7.5, loc="upper right")

    # (c) 0-125 Hz aliasing audit
    ax = axes[1, 0]
    ff = m1_bw["m300"]["full"]["acc_y"]["f"]
    Pf = m1_bw["m300"]["full"]["acc_y"]["P"]
    H2 = boxcar_transfer_sq(ff, 25, m1_bw["m300_fs"])
    m_all = ff >= 0.4
    ax.semilogy(ff[m_all], Pf[m_all], "#2c3e50", lw=1.0, alpha=0.8, label="m300 raw acc_y PSD")
    ax.semilogy(ff[m_all], Pf[m_all] * H2[m_all], "#e74c3c", lw=1.2, alpha=0.85, label=r"raw $\times |H_{\mathrm{avg}}(f)|^2$")
    for k in range(1, 13):
        for f0 in (10 * k - 2.27, 10 * k + 2.27):
            if f0 < 125:
                ax.axvline(f0, color="#f39c12", alpha=0.25, lw=0.8)
    ax.set_title("(c) Beltway1 0-125 Hz Aliasing Audit (orange lines: $10k \\pm 2.27$ Hz)")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD [(m/s$^2$)$^2$/Hz]")
    ax.set_xlim(0, 125)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # (d) M2 & M3: 10 Hz f_b_y, GT 200 vs 10 Hz, posterior attitude residual e_roll
    ax = axes[1, 1]
    shade_bands(ax)
    fb = m1_bw["scan_avg_10hz"]["states_exact"]["fb_y"]
    mf = (fb["f256"] >= 0.4) & (fb["f256"] <= 4.8)
    ax.semilogy(fb["f256"][mf], fb["P256"][mf], "#2c3e50", lw=1.6, label="10Hz exact f_b_y [(m/s$^2$)$^2$/Hz]")
    for nm, col in (("C0_rep1", "#7f8c8d"), ("W5", "#3498db"), ("W7", "#e67e22"), ("W9_rep1", "#c0392b")):
        er = m3[nm]["e_roll_post_deg"]
        me = (er["f256"] >= 0.4) & (er["f256"] <= 4.8)
        ax.semilogy(er["f256"][me], er["P256"][me], color=col, lw=1.5, ls="--", label=f"{nm} e_roll_post [deg$^2$/Hz]")
    ax.set_title("(d) Exact 10 Hz $f_{b,y}$ & Posterior Attitude Residual $e_{\\mathrm{roll}}$ PSD")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, ncol=2)

    fig.tight_layout()
    fig.savefig(out_dir / "fig2_m1_m2_dual_imu_and_aliasing.png")
    plt.close(fig)


def plot_fig3_m4(m4, out_dir: pathlib.Path):
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0), dpi=150)

    # (a) M4 consistency scatter: W9 replayed innov_roll(v_post) vs logged drot_roll
    ax = axes[0, 0]
    w9vp = m4["W9"]["modes"]["v_post"]
    x_sc = w9vp["_scatter_innov_roll"]
    y_sc = w9vp["_scatter_drot_roll"]
    ok = np.isfinite(x_sc) & np.isfinite(y_sc)
    ax.scatter(x_sc[ok], y_sc[ok], s=6, alpha=0.35, color="#2980b9")
    xs = np.linspace(np.percentile(x_sc[ok], 1), np.percentile(x_sc[ok], 99), 50)
    sl = w9vp["innov_roll_vs_drot_roll"]["slope_time"]
    r_td = w9vp["innov_roll_vs_drot_roll"]["r_time"]
    ax.plot(xs, sl * xs, "r-", lw=1.8, label=f"OLS slope={sl:.3f}, r={r_td:.3f}")
    ax.plot(xs, K_G_050 * xs, "k--", lw=1.4, label=f"$K_g(0.50)=0.333$")
    ax.set_title("(a) M4 Consistency: W9 Replayed innov_roll(v_post) vs Logged drot_roll")
    ax.set_xlabel("Replayed gravity innovation (deg)")
    ax.set_ylabel("Logged drot_roll (deg)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # (b) W9 u_b_cur roll PSD: v_gt vs v_post vs no_vcomp
    ax = axes[0, 1]
    shade_bands(ax)
    f = m4["W9"]["modes"]["v_gt"]["u_roll"]["f256"]
    m = (f >= 0.4) & (f <= 4.8)
    for w_nm, ls in (("W5", ":"), ("W7", "--"), ("W9", "-")):
        ax.semilogy(f[m], m4[w_nm]["modes"]["v_gt"]["u_roll"]["P256"][m], color="#27ae60", ls=ls, lw=1.5, label=f"{w_nm} u_b(v_gt)")
        ax.semilogy(f[m], m4[w_nm]["modes"]["v_post"]["u_roll"]["P256"][m], color="#c0392b", ls=ls, lw=1.6, label=f"{w_nm} u_b(v_post)")
    ax.semilogy(f[m], m4["W9"]["modes"]["no_vcomp"]["u_roll"]["P256"][m], color="#7f8c8d", ls="-.", lw=1.3, label="W9 u_b(no_vcomp)")
    ax.set_title("(b) Exact VAG Replay $u_{b,\\mathrm{cur}}$ Roll PSD: Open-Loop vs Closed-Loop")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD (deg$^2$/Hz)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2, ncol=2)

    # (c) Amplification ratio v_post/v_gt & coherence with drot_roll
    ax = axes[1, 0]
    shade_bands(ax)
    for w_nm, col in (("W5", "#3498db"), ("W7", "#e67e22"), ("W9", "#c0392b")):
        ratio_amp = m4[w_nm]["modes"]["v_post"]["u_roll"]["P256"] / np.maximum(m4[w_nm]["modes"]["v_gt"]["u_roll"]["P256"], 1e-30)
        ax.semilogy(f[m], ratio_amp[m], color=col, lw=1.6, label=f"{w_nm} $PSD(v_{{post}})/PSD(v_{{gt}})$")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.axhline(2.0, color="#7f8c8d", ls="--", lw=0.9)
    ax.axhline(5.0, color="#c0392b", ls="--", lw=0.9)
    ax.set_title("(c) Closed-Loop Amplification Ratio on $u_{b,\\mathrm{cur}}$ Roll")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("Power Ratio")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # (d) Coherence gamma^2(u_b_cur, drot_roll) and g_raw_mid roll PSD
    ax = axes[1, 1]
    shade_bands(ax)
    for w_nm, col in (("W5", "#3498db"), ("W7", "#e67e22"), ("W9", "#c0392b")):
        g2_gt = m4[w_nm]["modes"]["v_gt"]["u_roll_vs_drot_roll"]["gamma2"]
        g2_vp = m4[w_nm]["modes"]["v_post"]["u_roll_vs_drot_roll"]["gamma2"]
        ax.plot(f[m], g2_gt[m], color=col, lw=1.6, ls="-", label=f"{w_nm} $\\gamma^2(u_{{gt}}, drot)$")
        ax.plot(f[m], g2_vp[m], color=col, lw=1.3, ls="--", label=f"{w_nm} $\\gamma^2(u_{{post}}, drot)$")
    ax.axhline(0.50, color="k", ls=":", lw=1.0)
    ax.set_ylim(0, 1.05)
    ax.set_title("(d) Cross-Spectral Coherence $\\gamma^2(u_{b,\\mathrm{cur}}, \\mathrm{drot}_{\\mathrm{roll}})$")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel(r"Coherence $\gamma^2$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2, ncol=2)

    fig.tight_layout()
    fig.savefig(out_dir / "fig3_m4_vag_replay.png")
    plt.close(fig)


def plot_fig4_m5(m5_bw, m5_pg, out_dir: pathlib.Path):
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0), dpi=150)

    # (a) Beltway1 speed-stratified m300 acc_y & gyr_x
    ax = axes[0, 0]
    shade_bands(ax)
    colors = {"static_0_0.5": "#7f8c8d", "v_5_10": "#2ecc71", "v_10_14": "#3498db", "v_14_18": "#c0392b"}
    labels = {"static_0_0.5": "Static [0,0.5)", "v_5_10": "[5,10) m/s", "v_10_14": "[10,14) m/s", "v_14_18": "[14,18) m/s"}
    for bnm in ("static_0_0.5", "v_5_10", "v_10_14", "v_14_18"):
        dat = m5_bw["stratified"][bnm]["acc_y"]
        m = (dat["f"] >= 0.4) & (dat["f"] <= 5.0)
        ax.semilogy(dat["f"][m], dat["P"][m], color=colors[bnm], lw=1.6,
                    label=f"{labels[bnm]} (n={dat['nseg']}, pk={dat['f_pk_15_35']:.2f}Hz)")
    ax.set_title("(a) Beltway1 Speed-Stratified m300 acc_y PSD")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD [(m/s$^2$)$^2$/Hz]")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    # (b) Beltway1 STFT spectrogram of m300 acc_y + GT speed overlay
    ax = axes[0, 1]
    st = m5_bw["stft_acc_y"]
    mf = (st["f"] >= 0.5) & (st["f"] <= 5.0)
    Z = np.log10(np.maximum(st["specs"][:, mf].T, 1e-8))
    im = ax.pcolormesh(st["t"], st["f"][mf], Z, shading="auto", cmap="inferno")
    ax.axhline(B_TGT[0], color="cyan", ls="--", lw=0.9)
    ax.axhline(B_TGT[1], color="cyan", ls="--", lw=0.9)
    ax2 = ax.twinx()
    ax2.plot(st["t"], st["v"], color="lime", lw=1.4, alpha=0.85, label="GT speed (m/s)")
    ax2.set_ylabel("Speed (m/s)", color="green")
    ax.set_title("(b) Beltway1 m300 acc_y STFT Spectrogram (log10 PSD) + Speed")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Frequency (Hz)")
    fig.colorbar(im, ax=ax, pad=0.12, label="log10 PSD")

    # (c) STFT ridge frequency vs window mean speed
    ax = axes[1, 0]
    ok = st["v"] >= 3.0
    ax.scatter(st["v"][ok], st["f_pk"][ok], s=18, alpha=0.7, color="#c0392b",
               label=f"acc_y ridge ($R^2$={st['r2']:.3f})")
    st_g = m5_bw["stft_gyr_x"]
    ok_g = st_g["v"] >= 3.0
    ax.scatter(st_g["v"][ok_g], st_g["f_pk"][ok_g], s=14, alpha=0.6, marker="^", color="#2980b9",
               label=f"gyr_x ridge ($R^2$={st_g['r2']:.3f})")
    ax.axhspan(B_TGT[0], B_TGT[1], color="#e74c3c", alpha=0.15)
    # Reference wheel harmonic curves (C=2.0 m: 1st order folded at 10 Hz)
    vv = np.linspace(3.0, 17.5, 100)
    f_wheel_fold = np.abs(((vv / 2.0 + 5.0) % 10.0) - 5.0)
    ax.plot(vv, f_wheel_fold, "k--", lw=1.2, alpha=0.7, label="Wheel 1st order folded (C=2.0m)")
    ax.set_ylim(1.4, 3.6)
    ax.set_title("(c) Beltway1 STFT Dominant Freq (1.5-3.5 Hz) vs Speed")
    ax.set_xlabel("Window Mean Speed (m/s)")
    ax.set_ylabel("Peak Frequency (Hz)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    # (d) ParkingGarage1 static vs moving (1-5 m/s)
    ax = axes[1, 1]
    shade_bands(ax)
    for bnm, ls, lbl in (("static_0_0.5", ":", "Static [0,0.5)"), ("moving_1_5", "-", "Moving [1,5) m/s")):
        dm = m5_pg[bnm]["m300"]["acc_y"]
        dr = m5_pg[bnm]["refsys"]["acc_y"]
        dg = m5_pg[bnm]["m300"]["gyr_x"]
        mm = (dm["f"] >= 0.4) & (dm["f"] <= 6.0)
        mr = (dr["f"] >= 0.4) & (dr["f"] <= 6.0)
        ax.semilogy(dm["f"][mm], dm["P"][mm], color="#c0392b", ls=ls, lw=1.6, label=f"PG m300 acc_y {lbl}")
        ax.semilogy(dr["f"][mr], dr["P"][mr], color="#e67e22", ls=ls, lw=1.4, label=f"PG refsys acc_y {lbl}")
        ax.semilogy(dg["f"][mm], dg["P"][mm] * 100.0, color="#8e44ad", ls=ls, lw=1.3, label=f"PG m300 gyr_x x100 {lbl}")
    ax.set_title("(d) ParkingGarage1 Speed Control (2.7 m/s avg, 3-5x slower)")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("PSD")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2, ncol=2)

    fig.tight_layout()
    fig.savefig(out_dir / "fig4_m5_speed_stft.png")
    plt.close(fig)


# ---------------------------------------------------------------------------
# JSON serialization helper (strip large arrays cleanly)
# ---------------------------------------------------------------------------

def strip_arrays(obj):
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k.startswith("_scatter"):
                continue
            if isinstance(v, np.ndarray):
                continue
            out[k] = strip_arrays(v)
        return out
    if isinstance(obj, list):
        return [strip_arrays(x) for x in obj]
    if isinstance(obj, (np.floating, np.integer)):
        return float(obj) if isinstance(obj, np.floating) else int(obj)
    if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
        return None
    return obj


def main():
    p = argparse.ArgumentParser(description="E1 supplementary roll 2.2-2.3 Hz mode investigation.")
    p.add_argument("--data-dir", type=pathlib.Path, required=True)
    p.add_argument("--e1-dir", type=pathlib.Path, required=True)
    p.add_argument("--step1-dir", type=pathlib.Path, required=True)
    p.add_argument("--out-dir", type=pathlib.Path, required=True)
    p.add_argument("--w9-l015", type=pathlib.Path, default=None)
    p.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    args = p.parse_args()
    dR_cal, _ = load_gt_cal(args.gt_cal, seq="Beltway1")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    print("[1/7] Running Module M0 (denominator & raw spectra)...", flush=True)
    m0 = run_m0(args.e1_dir, args.step1_dir, args.w9_l015)

    print("[2/7] Loading Beltway1 & ParkingGarage1 full-rate IMUs and GT...", flush=True)
    bw_dir = args.data_dir / "Beltway1"
    pg_dir = args.data_dir / "ParkingGarage1"
    bw_m300 = load_imu_txt(bw_dir / "m300/imu.txt")
    bw_ref = load_imu_txt(bw_dir / "refsys/imu.txt")
    bw_gt = load_gt_leveled(bw_dir, bw_ref)
    pg_m300 = load_imu_txt(pg_dir / "m300/imu.txt")
    pg_ref = load_imu_txt(pg_dir / "refsys/imu.txt")
    pg_gt = load_gt_leveled(pg_dir, pg_ref)
    w9_states = load_states_clean(args.e1_dir / "W9")

    print("[3/7] Running Module M1 (dual-IMU spectra, lever arm, 10 Hz avg, aliasing)...", flush=True)
    m1_bw = run_m1_seq("Beltway1", bw_m300, bw_ref, bw_gt, states_ref=w9_states)
    m1_pg = run_m1_seq("ParkingGarage1", pg_m300, pg_ref, pg_gt, states_ref=None)

    print("[4/7] Running Module M2 (GT 200 Hz vs 10 Hz) & M3 (posterior attitude residuals)...", flush=True)
    m2_bw = run_m2_seq("Beltway1", bw_ref, bw_gt)
    m2_pg = run_m2_seq("ParkingGarage1", pg_ref, pg_gt)
    m3 = run_m3(args.e1_dir, args.step1_dir, bw_gt, dR_cal=dR_cal)

    print("[5/7] Running Module M4 (exact VAG offline replay & consistency audit)...", flush=True)
    m4 = run_m4(args.e1_dir, bw_m300, bw_gt, dR_cal=dR_cal)

    print("[6/7] Running Module M5 (speed-stratified spectra & STFT)...", flush=True)
    m5_bw = run_m5_beltway(bw_m300, bw_ref, bw_gt, w9_states)
    m5_pg = run_m5_parking(pg_m300, pg_ref, pg_gt)

    print("[7/7] Evaluating pre-locked hypothesis matrix & saving plots/JSON...", flush=True)
    verdicts = evaluate_prelocked_matrix(m0, m1_bw, m1_pg, m3, m4, m5_bw, m5_pg)

    plot_fig1_m0(m0, args.out_dir)
    plot_fig2_m1_m2(m1_bw, m2_bw, m3, args.out_dir)
    plot_fig3_m4(m4, args.out_dir)
    plot_fig4_m5(m5_bw, m5_pg, args.out_dir)

    summary = {
        "prelocked_bands": {"B_tgt_hz": list(B_TGT), "B_bg_hz": [list(B_BG_LO), list(B_BG_HI)]},
        "M0": strip_arrays(m0),
        "M1_Beltway1": strip_arrays(m1_bw),
        "M1_ParkingGarage1": strip_arrays(m1_pg),
        "M2_Beltway1": strip_arrays(m2_bw),
        "M2_ParkingGarage1": strip_arrays(m2_pg),
        "M3_Beltway1": strip_arrays(m3),
        "M4_Beltway1": strip_arrays(m4),
        "M5_Beltway1": strip_arrays(m5_bw),
        "M5_ParkingGarage1": strip_arrays(m5_pg),
        "verdicts": strip_arrays(verdicts),
    }
    out_json = args.out_dir / "roll_mode_summary.json"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(f"\nSaved summary to {out_json}")
    print("\n=== PRE-LOCKED VERDICT SUMMARY ===")
    for h in ("H_denom", "H_body", "H_alias", "H_speed", "H_loop", "H_hybrid"):
        v = verdicts[h]
        print(f"  {h:10s}: supported={v['supported']}  falsified={v['falsified']}")
    print("  CP2 Gate :", json.dumps(verdicts["CP2_gate"], ensure_ascii=False))


if __name__ == "__main__":
    main()
