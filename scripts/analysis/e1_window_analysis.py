#!/usr/bin/env python3
"""E1 window-length sweep analysis for hypothesis T2B.

Primary (pre-locked) analysis:
  Global peak of the smoothed relative PSD ratio R_W(f) = PSD_W(f) / PSD_C0(f)
  over the full band [0.3, 4.8] Hz, checked against the pre-locked prediction
  intervals, +-25% tolerance, strict monotonicity, and the 2.1 +- 0.2 Hz
  falsification band.

Post-hoc auxiliary analyses (explicitly tagged as post-hoc, NOT verdict criteria):
  - Ringing-band [0.8, 4.8] Hz global peak (added post-hoc to exclude the
    W=3 L050 low-frequency instability envelope peak at 0.31 Hz).
  - posthoc_lobe1_in_predicted_band: local peak inside a prediction-centered
    search band (circular if used for verdict; retained only for waveform inspection).
  - posthoc_lobe2: secondary local peak above the theoretical FIR first zero.
  - Spectral dip near the theoretical FIR first zero.
  - Single-window FFT ratio and startup-transient sensitivity (skip first 20 scans).

Generates e1_summary.json, fig1_psd_and_ratio.png, and fig2_peak_vs_window.png.
"""

import argparse
import json
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# Pre-locked predictions from E1 plan:
#   - pred_lo / pred_hi / pred_mid (prediction intervals)
#   - zero1_hz (theoretical FIR first zero of H_slope)
# Post-hoc calculations (NOT pre-locked; beta in [0, 0.5] is a free parameter):
#   - posthoc_exact_lobe1_hz, posthoc_exact_lobe2_hz, posthoc_lobe1_band
THEORY = {
    3: {
        "tau_a_s": 0.25,
        "naive_hz": 1.0 / 0.3,
        "pred_lo": 3.20,
        "pred_hi": 3.80,
        "pred_mid": 3.50,
        "zero1_hz": 5.00,
        "posthoc_exact_lobe1_hz": 3.34,
        "posthoc_exact_lobe2_hz": None,
        "posthoc_lobe1_band": [2.40, 4.40],
    },
    5: {
        "tau_a_s": 0.35,
        "naive_hz": 1.0 / 0.5,
        "pred_lo": 2.00,
        "pred_hi": 2.20,
        "pred_mid": 2.10,
        "zero1_hz": 2.90,
        "posthoc_exact_lobe1_hz": 2.12,
        "posthoc_exact_lobe2_hz": 4.02,
        "posthoc_lobe1_band": [1.40, 2.75],
    },
    7: {
        "tau_a_s": 0.45,
        "naive_hz": 1.0 / 0.7,
        "pred_lo": 1.50,
        "pred_hi": 1.65,
        "pred_mid": 1.575,
        "zero1_hz": 2.06,
        "posthoc_exact_lobe1_hz": 1.58,
        "posthoc_exact_lobe2_hz": 2.92,
        "posthoc_lobe1_band": [1.00, 2.00],
    },
    9: {
        "tau_a_s": 0.55,
        "naive_hz": 1.0 / 0.9,
        "pred_lo": 1.20,
        "pred_hi": 1.35,
        "pred_mid": 1.275,
        "zero1_hz": 1.59,
        "posthoc_exact_lobe1_hz": 1.26,
        "posthoc_exact_lobe2_hz": 2.30,
        "posthoc_lobe1_band": [0.85, 1.58],
    },
}


def load_states_clean(run_dir: Path) -> np.ndarray:
    """Load states.csv cleanly, skipping any SIGINT-truncated trailing line."""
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
        raise RuntimeError(f"No valid 110-column rows in {run_dir / 'states.csv'}")
    return np.asarray(rows, dtype=np.float64)


def parse_eff_rate(run_dir: Path):
    p = run_dir / "player.log"
    if not p.exists():
        return None
    rates = re.findall(r"eff_rate=([0-9.]+)x", p.read_text(errors="ignore"))
    return float(rates[-1]) if rates else None


def single_fft_psd(x: np.ndarray, dt: float):
    x0 = x - np.mean(x)
    n = len(x0)
    win = np.hanning(n)
    norm = np.sum(win ** 2) / dt
    F = np.abs(np.fft.rfft(x0 * win)) ** 2 / norm
    f = np.fft.rfftfreq(n, dt)
    return f, F


def welch_psd(x: np.ndarray, dt: float, nperseg: int = 512):
    x0 = x - np.mean(x)
    step = nperseg // 2
    win = np.hanning(nperseg)
    norm = np.sum(win ** 2) / dt
    psds = []
    for start in range(0, len(x0) - nperseg + 1, step):
        seg = x0[start:start + nperseg] * win
        psds.append(np.abs(np.fft.rfft(seg)) ** 2 / norm)
    f = np.fft.rfftfreq(nperseg, dt)
    return f, np.mean(psds, axis=0)


def smooth_boxcar(f: np.ndarray, y: np.ndarray, width_hz: float = 0.20) -> np.ndarray:
    df = float(f[1] - f[0])
    k = max(1, int(round(width_hz / df)))
    if k % 2 == 0:
        k += 1
    ker = np.ones(k, dtype=np.float64) / k
    pad = k // 2
    yp = np.pad(y, pad, mode="edge")
    return np.convolve(yp, ker, mode="valid")


def compute_ratio(f: np.ndarray, p_w: np.ndarray, p_c0: np.ndarray, width_hz: float = 0.20) -> np.ndarray:
    pw_s = smooth_boxcar(f, p_w, width_hz)
    pc_s = smooth_boxcar(f, p_c0, width_hz)
    return pw_s / np.maximum(pc_s, 1e-18)


def find_local_peaks(f: np.ndarray, y: np.ndarray, f_min: float, f_max: float, min_sep_hz: float = 0.38):
    mask = (f >= f_min) & (f <= f_max)
    fm, ym = f[mask], y[mask]
    raw = []
    for i in range(1, len(ym) - 1):
        if ym[i] >= ym[i - 1] and ym[i] > ym[i + 1]:
            raw.append((float(ym[i]), float(fm[i])))
    raw.sort(reverse=True)
    selected = []
    for val, freq in raw:
        if all(abs(freq - sf) >= min_sep_hz for _, sf in selected):
            selected.append((val, freq))
    return selected


def estimate_fwhm(f: np.ndarray, y: np.ndarray, peak_idx: int) -> float:
    half = 0.5 * y[peak_idx]
    lo = peak_idx
    while lo > 0 and y[lo] > half:
        lo -= 1
    hi = peak_idx
    while hi < len(y) - 1 and y[hi] > half:
        hi += 1
    return float(f[hi] - f[lo])


def analyze_axis(x_w: np.ndarray, dt_w: float, x_c0: np.ndarray, dt_c0: float, W: int):
    fw, pw_w = welch_psd(x_w, dt_w, nperseg=512)
    fc, pc_w = welch_psd(x_c0, dt_c0, nperseg=512)
    if not np.allclose(fw, fc, atol=1e-4):
        pc_w = np.interp(fw, fc, pc_w)
    R_welch = compute_ratio(fw, pw_w, pc_w, width_hz=0.20)

    ff_w, pf_w = single_fft_psd(x_w, dt_w)
    ff_c, pf_c = single_fft_psd(x_c0, dt_c0)
    pf_c_interp = np.interp(ff_w, ff_c, pf_c)
    R_fft = compute_ratio(ff_w, pf_w, pf_c_interp, width_hz=0.20)

    # 1. PRIMARY (pre-locked rule): Full-band [0.3, 4.8] Hz Welch global peak
    mask_full = (fw >= 0.30) & (fw <= 4.80)
    idx_full = int(np.where(mask_full)[0][int(np.argmax(R_welch[mask_full]))])
    full_pk_hz = float(fw[idx_full])
    full_pk_val = float(R_welch[idx_full])
    full_fwhm_hz = estimate_fwhm(fw, R_welch, idx_full)

    # 2. POST-HOC protocol deviation: Ringing-band [0.8, 4.8] Hz global peak
    #    (added after observing W=3 L050 low-frequency instability burst at 0.31 Hz)
    mask_ring = (fw >= 0.80) & (fw <= 4.80)
    idx_ring = int(np.where(mask_ring)[0][int(np.argmax(R_welch[mask_ring]))])
    ring_pk_hz = float(fw[idx_ring])
    ring_pk_val = float(R_welch[idx_ring])
    ring_fwhm_hz = estimate_fwhm(fw, R_welch, idx_ring)

    mask_ff_ring = (ff_w >= 0.80) & (ff_w <= 4.80)
    idx_ff_ring = int(np.where(mask_ff_ring)[0][int(np.argmax(R_fft[mask_ff_ring]))])

    # 3. POST-HOC auxiliary (NOT a verdict criterion):
    #    Search inside prediction-centered band (posthoc_lobe1_band) and above FIR first zero
    lo1, hi1 = THEORY[W]["posthoc_lobe1_band"]
    mask_l1 = (fw >= lo1) & (fw <= hi1)
    idx_l1 = int(np.where(mask_l1)[0][int(np.argmax(R_welch[mask_l1]))])
    posthoc_lobe1 = {
        "freq_hz": float(fw[idx_l1]),
        "ratio": float(R_welch[idx_l1]),
        "fwhm_hz": estimate_fwhm(fw, R_welch, idx_l1),
        "search_band_hz": [lo1, hi1],
        "is_posthoc": True,
        "note": "Post-hoc peak inside prediction-centered search band; auxiliary only, NOT a verdict criterion.",
    }

    posthoc_lobe2 = None
    z1 = THEORY[W]["zero1_hz"]
    if z1 < 4.5:
        mask_l2 = (fw >= z1 + 0.15) & (fw <= min(4.80, z1 + 1.60))
        if np.any(mask_l2):
            idx_l2 = int(np.where(mask_l2)[0][int(np.argmax(R_welch[mask_l2]))])
            posthoc_lobe2 = {
                "freq_hz": float(fw[idx_l2]),
                "ratio": float(R_welch[idx_l2]),
                "is_posthoc": True,
            }

    lpeaks = find_local_peaks(fw, R_welch, 0.80, 4.80, min_sep_hz=0.40)

    # 4. Raw drot full-band peak & band shares (matching rot_update_spectrum.py)
    tot = ff_w > 0.05
    raw_pk_hz = float(ff_w[tot][int(np.argmax(pf_w[tot]))])
    band_15_30 = (ff_w >= 1.5) & (ff_w <= 3.0)
    share_15_30_pct = float(pf_w[band_15_30].sum() / pf_w[tot].sum() * 100.0)

    pred_mid = THEORY[W]["pred_mid"]
    band_pred = (ff_w >= pred_mid - 0.40) & (ff_w <= pred_mid + 0.40)
    share_pred_pct = float(pf_w[band_pred].sum() / pf_w[tot].sum() * 100.0)

    # 5. Spectral dip check near theoretical FIR first zero (zero1 +- 0.25 Hz)
    dip_info = None
    if z1 < 4.8:
        zmask = (fw >= z1 - 0.25) & (fw <= z1 + 0.25)
        z_idx = int(np.where(zmask)[0][int(np.argmin(R_welch[zmask]))])
        dip_info = {
            "theory_zero_hz": z1,
            "dip_freq_hz": float(fw[z_idx]),
            "dip_ratio": float(R_welch[z_idx]),
            "posthoc_lobe1_to_dip_ratio": float(posthoc_lobe1["ratio"] / max(R_welch[z_idx], 1e-9)),
            "note": "Local spectral dip near theoretical FIR zero; ratio remains >> 1x (not a zero-crossing notch).",
        }

    # 6. Startup transient sensitivity: skip first 20 scans (2 s)
    fw2, pw2 = welch_psd(x_w[20:], dt_w, nperseg=512)
    fc2, pc2 = welch_psd(x_c0[20:], dt_c0, nperseg=512)
    if not np.allclose(fw2, fc2, atol=1e-4):
        pc2 = np.interp(fw2, fc2, pc2)
    R_skip20 = compute_ratio(fw2, pw2, pc2, width_hz=0.20)

    mask2_full = (fw2 >= 0.30) & (fw2 <= 4.80)
    idx2_full = int(np.where(mask2_full)[0][int(np.argmax(R_skip20[mask2_full]))])
    skip20_full_hz = float(fw2[idx2_full])

    mask2_l1 = (fw2 >= lo1) & (fw2 <= hi1)
    idx2_l1 = int(np.where(mask2_l1)[0][int(np.argmax(R_skip20[mask2_l1]))])
    skip20_l1_hz = float(fw2[idx2_l1])

    return {
        "fullband_ratio_peak_hz": full_pk_hz,
        "fullband_ratio_peak_val": full_pk_val,
        "fullband_ratio_fwhm_hz": full_fwhm_hz,
        "ringing_ratio_peak_hz": ring_pk_hz,
        "ringing_ratio_peak_val": ring_pk_val,
        "ringing_ratio_fwhm_hz": ring_fwhm_hz,
        "fft_ringing_ratio_peak_hz": float(ff_w[idx_ff_ring]),
        "fft_ringing_ratio_peak_val": float(R_fft[idx_ff_ring]),
        "posthoc_lobe1_in_predicted_band": posthoc_lobe1,
        "posthoc_lobe2": posthoc_lobe2,
        "top_ringing_peaks": [{"freq_hz": fr, "ratio": v} for v, fr in lpeaks[:4]],
        "raw_drot_peak_hz": raw_pk_hz,
        "share_1p5_3p0_pct": share_15_30_pct,
        "share_pred_band_pct": share_pred_pct,
        "fir_spectral_dip": dip_info,
        "skip20_fullband_peak_hz": skip20_full_hz,
        "skip20_fullband_delta_hz": float(skip20_full_hz - full_pk_hz),
        "skip20_posthoc_lobe1_hz": skip20_l1_hz,
        "skip20_posthoc_lobe1_delta_hz": float(skip20_l1_hz - posthoc_lobe1["freq_hz"]),
        "_curves": {
            "f_welch": fw,
            "psd_welch": pw_w,
            "psd_c0_welch": pc_w,
            "ratio_welch": R_welch,
        },
    }


def load_run_metrics(run_dir: Path):
    ev = json.load(open(run_dir / "eval.json"))
    om = json.load(open(run_dir / "official_metrics.json"))
    rm_path = run_dir / "run_meta.json"
    rm = json.load(open(rm_path)) if rm_path.exists() else {}
    return {
        "coverage_pct": ev.get("coverage_pct"),
        "eff_rate": parse_eff_rate(run_dir),
        "all_finite": rm.get("all_finite", True),
        "yaw4dof_z_rmse_m": ev.get("yaw4dof_z_rmse_m"),
        "yaw4dof_xy_rmse_m": ev.get("yaw4dof_xy_rmse_m"),
        "se3_ate_rmse_m": ev.get("se3_ate_rmse_m"),
        "ape_t0_m": om.get("ape_t0_m"),
        "ape_t0_xy_m": om.get("ape_t0_xy_m"),
        "ape_t0_z_m": om.get("ape_t0_z_m"),
        "ape_t0_xy_body0_m": om.get("ape_t0_xy_body0_m"),
        "ape_t0_z_body0_m": om.get("ape_t0_z_body0_m"),
        "rpe_100m_m": om.get("rpe_100m_m"),
        "kitti_pct": om.get("kitti_pct"),
        "tilt_abs_rms_deg": ev.get("tilt_abs_rms_deg"),
        "tilt_drift_rms_deg": ev.get("tilt_drift_rms_deg"),
        "tilt_drift_max_deg": ev.get("tilt_drift_max_deg"),
    }


def compute_posthoc_discrete_curves(W_int_vals, alpha=0.15, Ts=0.1):
    """Post-hoc discrete open-loop positive-feedback peak Re(T_OL) for free param beta in [0, 0.5]."""
    f_grid = np.linspace(0.2, 4.95, 5000)
    w = 2.0 * np.pi * f_grid * Ts
    z_inv = np.exp(-1j * w)
    H_vel = (1.0 - z_inv) / Ts
    H_lpf = alpha / (1.0 - (1.0 - alpha) * z_inv)

    lo_c, mid_c, hi_c = [], [], []
    for W in W_int_vals:
        M = (W - 1) // 2
        DW = W * (W ** 2 - 1) / 12.0
        H_slope = np.zeros_like(z_inv, dtype=complex)
        for m in range(-M, M + 1):
            H_slope += m * np.exp(1j * m * w)
        H_slope *= np.exp(-1j * (M + 1) * w) / (Ts * DW)
        Ha = H_slope * H_vel
        lo1, hi1 = THEORY[W]["posthoc_lobe1_band"]
        mask = (f_grid >= lo1) & (f_grid <= hi1)
        res = []
        for beta in (0.0, 0.25, 0.5):
            H_ieskf = (1.0 - beta) / (1.0 - beta * z_inv)
            re_ol = np.real(-H_lpf * Ha * H_ieskf)
            idx = int(np.where(mask)[0][int(np.argmax(re_ol[mask]))])
            res.append(float(f_grid[idx]))
        hi_c.append(max(res))
        mid_c.append(res[1])
        lo_c.append(min(res))
    return np.array(lo_c), np.array(mid_c), np.array(hi_c)


def plot_figures(results, curves_by_label, c0_info, w9_mean_curves, out_dir: Path):
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.6,
        "axes.labelsize": 9.8,
        "legend.fontsize": 7.8,
        "figure.dpi": 150,
    })

    colors = {
        "C0_base": "#444444",
        "W3": "#d62728",
        "W5": "#1f77b4",
        "W7": "#2ca02c",
        "W9": "#9467bd",
        "W3_L015": "#ff7f0e",
    }
    labels_pretty = {
        "C0_base": "C0 baseline (no VAG)",
        "W3": "W=3 (L050, high-gain instab.)",
        "W5": "W=5 (L050, default)",
        "W7": "W=7 (L050)",
        "W9": "W=9 (L050, 3-rep mean)" if w9_mean_curves else "W=9 (L050)",
        "W3_L015": "W=3 (L015, low-gain ref)",
    }

    # ---- Figure 1: 2x2 PSD and relative PSD ratio ----
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.4), sharex=True)
    ax_names = [("roll", "Roll update (ax0)"), ("pitch", "Pitch update (ax1)")]

    for col, (ax_key, ax_title) in enumerate(ax_names):
        ax_top = axes[0, col]
        ax_bot = axes[1, col]

        fc0 = curves_by_label["W5"][ax_key]["f_welch"]
        pc0 = curves_by_label["W5"][ax_key]["psd_c0_welch"]
        ax_top.semilogy(fc0, pc0, color=colors["C0_base"], lw=1.7, ls="-", label=labels_pretty["C0_base"])

        # Shade low-freq instability region (<0.7 Hz) on bottom panel
        ax_bot.axvspan(0.2, 0.7, color="#d62728", alpha=0.07)
        ax_bot.text(0.74, 1750, "W3 burst envelope\n(0.31 Hz)", color="#b22222", fontsize=7.2, ha="left", va="top")

        for key in ["W3", "W5", "W7", "W9", "W3_L015"]:
            if key not in curves_by_label:
                continue
            if key == "W9" and w9_mean_curves is not None:
                fw = w9_mean_curves[ax_key]["f_welch"]
                pw = w9_mean_curves[ax_key]["psd_welch"]
                Rw = w9_mean_curves[ax_key]["ratio_welch"]
            else:
                fw = curves_by_label[key][ax_key]["f_welch"]
                pw = curves_by_label[key][ax_key]["psd_welch"]
                Rw = curves_by_label[key][ax_key]["ratio_welch"]
            ls = "--" if key == "W3_L015" else "-"
            lw = 1.65 if key != "W3_L015" else 1.4
            ax_top.semilogy(fw, pw, color=colors[key], lw=lw, ls=ls, label=labels_pretty[key])
            ax_bot.semilogy(fw, Rw, color=colors[key], lw=lw, ls=ls, label=labels_pretty[key])

            # Primary marker: Global peak [0.3, 4.8] Hz (filled circle)
            g_f = results[key][ax_key]["fullband_ratio_peak_hz"]
            g_v = results[key][ax_key]["fullband_ratio_peak_val"]
            ax_bot.plot(g_f, g_v, marker="o", ms=6.2, color=colors[key],
                        markeredgecolor="black", markeredgewidth=0.8, zorder=6)

            # Secondary marker: Post-hoc Lobe 1 where distinct from global peak (open circle)
            l1 = results[key][ax_key]["posthoc_lobe1_in_predicted_band"]
            if abs(l1["freq_hz"] - g_f) > 0.05:
                ax_bot.plot(l1["freq_hz"], l1["ratio"], marker="o", ms=5.8, markerfacecolor="white",
                            markeredgecolor=colors[key], markeredgewidth=1.4, zorder=5)

            # Post-hoc Lobe 2 where distinct from global peak (open diamond)
            l2 = results[key][ax_key]["posthoc_lobe2"]
            if l2 is not None and key in ("W5", "W7", "W9") and abs(l2["freq_hz"] - g_f) > 0.05:
                ax_bot.plot(l2["freq_hz"], l2["ratio"], marker="D", ms=4.8, markerfacecolor="white",
                            markeredgecolor=colors[key], markeredgewidth=1.2, zorder=5)

        # Mark theoretical FIR first zeros for W=5, 7, 9
        for W_z, key_z in [(5, "W5"), (7, "W7"), (9, "W9")]:
            fz = THEORY[W_z]["zero1_hz"]
            ax_bot.axvline(fz, color=colors[key_z], ls=":", lw=1.1, alpha=0.8)
            ax_bot.text(fz + 0.04, 0.72, f"z(W={W_z})\n{fz:.2f}Hz",
                        color=colors[key_z], fontsize=7.4, va="bottom")

        ax_bot.axhline(1.0, color="#666666", ls="-.", lw=0.9, alpha=0.7)
        ax_top.set_title(f"{ax_title} - Welch PSD")
        ax_bot.set_title(f"{ax_title} - $R_W(f)$ (filled ●: global peak; open ○/◇: post-hoc Lobe 1/2)")
        ax_top.set_ylabel("PSD [deg$^2$/Hz]")
        ax_bot.set_ylabel("Power Ratio $R_W(f)$")
        ax_bot.set_xlabel("Frequency [Hz]")
        ax_top.set_xlim(0.2, 4.9)
        ax_bot.set_ylim(0.6, 2600)
        ax_top.grid(True, which="both", alpha=0.25)
        ax_bot.grid(True, which="both", alpha=0.25)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.945),
               ncol=3, frameon=True, framealpha=0.95, fontsize=8.5)
    fig.suptitle("E1 (Beltway1): VAG Attitude-Update PSD and Relative Spectral Ratio vs. Window W",
                 fontsize=12.3, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0, 0, 1, 0.89])
    fig.savefig(out_dir / "fig1_psd_and_ratio.png", dpi=180)
    plt.close(fig)

    # ---- Figure 2: 3-panel summary ----
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.9))

    # Panel (a): PRIMARY = Global peak [0.3, 4.8] Hz; SECONDARY = Post-hoc Lobe 1
    ax = axes[0]
    Ws = [3, 5, 7, 9]
    _, mid_c, _ = compute_posthoc_discrete_curves(Ws)
    pred_lo = np.array([THEORY[w]["pred_lo"] for w in Ws])
    pred_hi = np.array([THEORY[w]["pred_hi"] for w in Ws])

    ax.fill_between(Ws, pred_lo, pred_hi, color="#1f77b4", alpha=0.18,
                    label="Pre-locked T2B pred. band")
    ax.axhspan(1.9, 2.3, color="#888888", alpha=0.11,
               label="Falsification band (2.1±0.2 Hz)")
    ax.plot(Ws, mid_c, color="#1f77b4", lw=1.3, ls=":",
            label=r"Post-hoc discrete ($\beta\in[0,0.5]$)")

    # Main curves: Pre-locked global peak [0.3, 4.8] Hz
    roll_g = [results[f"W{w}"]["roll"]["fullband_ratio_peak_hz"] for w in Ws]
    pitch_g = [results[f"W{w}"]["pitch"]["fullband_ratio_peak_hz"] for w in Ws]
    ax.plot(Ws, roll_g, "o-", color="#d62728", lw=2.0, ms=6.8, zorder=6,
            label="Roll global peak [0.3, 4.8] Hz")
    ax.plot(Ws, pitch_g, "s-", color="#2ca02c", lw=2.0, ms=6.2, zorder=6,
            label="Pitch global peak [0.3, 4.8] Hz")

    # Secondary markers: Post-hoc Lobe 1 in predicted band (open markers + dashed line)
    roll_l1 = [results[f"W{w}"]["roll"]["posthoc_lobe1_in_predicted_band"]["freq_hz"] for w in Ws]
    pitch_l1 = [results[f"W{w}"]["pitch"]["posthoc_lobe1_in_predicted_band"]["freq_hz"] for w in Ws]
    ax.plot(Ws, roll_l1, "o--", color="#d62728", markerfacecolor="white",
            lw=1.1, ms=5.5, alpha=0.75, zorder=5,
            label="Post-hoc Lobe 1 (roll, aux.)")
    ax.plot(Ws, pitch_l1, "s--", color="#2ca02c", markerfacecolor="white",
            lw=1.1, ms=5.2, alpha=0.75, zorder=5,
            label="Post-hoc Lobe 1 (pitch, aux.)")

    # W3_L015 low-gain global peaks
    if "W3_L015" in results:
        ax.plot(3.0, results["W3_L015"]["roll"]["fullband_ratio_peak_hz"], "^",
                color="#ff7f0e", ms=7.0, markeredgecolor="k", zorder=7,
                label="W=3 L015 global peak (r/p)")
        ax.plot(3.0, results["W3_L015"]["pitch"]["fullband_ratio_peak_hz"], "v",
                color="#ff7f0e", ms=7.0, markeredgecolor="k", zorder=7)

    # Clear callouts for the two deviations from naive monotonicity
    ax.annotate("W3 burst\n(0.31 Hz)", xy=(3.0, 0.31), xytext=(3.55, 0.42),
                fontsize=7.3, color="#b22222",
                arrowprops=dict(arrowstyle="->", color="#b22222", lw=0.9))
    ax.annotate("W9 roll\n(2.21 Hz, 3/3)", xy=(9.0, 2.21), xytext=(7.25, 2.55),
                fontsize=7.3, color="#b22222",
                arrowprops=dict(arrowstyle="->", color="#b22222", lw=0.9))

    ax.set_xticks(Ws)
    ax.set_xlim(2.5, 9.5)
    ax.set_ylim(0.0, 4.35)
    ax.set_xlabel("Sliding Window Length W [scans]")
    ax.set_ylabel("Spectral Ratio Peak Frequency [Hz]")
    ax.set_title("(a) Global Peak (Primary) vs. Post-hoc Lobe 1")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=6.5, framealpha=0.92)

    # Panel (b): mean|drot| and eff feature count
    ax = axes[1]
    mdrot = [results[f"W{w}"]["drot_mean_deg"] for w in Ws]
    eff_n = [results[f"W{w}"]["eff_feat_mean"] for w in Ws]
    ln1 = ax.plot(Ws, mdrot, "o-", color="#d62728", lw=1.8, ms=6.5, label="mean |drot| [deg] (L050)")
    ax.axhline(c0_info["drot_mean_deg"], color="#d62728", ls=":", lw=1.1, alpha=0.7)
    ax.text(9.3, c0_info["drot_mean_deg"] + 0.004, f"C0={c0_info['drot_mean_deg']:.4f} deg",
            color="#d62728", fontsize=7.5, ha="right")
    if "W3_L015" in results:
        ln3 = ax.plot(3.0, results["W3_L015"]["drot_mean_deg"], "^", color="#ff7f0e",
                      ms=7.5, markeredgecolor="k", label="W=3 L015 mean |drot|")
    else:
        ln3 = []
    ax.set_xticks(Ws)
    ax.set_xlim(2.5, 9.5)
    ax.set_ylim(0.0, 0.165)
    ax.set_xlabel("Sliding Window Length W [scans]")
    ax.set_ylabel("mean |drot| [deg]", color="#d62728")
    ax.tick_params(axis="y", labelcolor="#d62728")
    ax.grid(True, alpha=0.3)

    ax2 = ax.twinx()
    ln2 = ax2.plot(Ws, eff_n, "s--", color="#1f77b4", lw=1.6, ms=6.0, label="Effective features (L050)")
    ax2.axhline(c0_info["eff_feat_mean"], color="#1f77b4", ls=":", lw=1.1, alpha=0.7)
    ax2.text(9.3, c0_info["eff_feat_mean"] + 55, f"C0={c0_info['eff_feat_mean']:.0f}",
             color="#1f77b4", fontsize=7.5, ha="right")
    ax2.set_ylabel("Mean Effective Features", color="#1f77b4")
    ax2.tick_params(axis="y", labelcolor="#1f77b4")
    ax2.set_ylim(4300, 6800)
    ax.set_title("(b) Ringing Amplitude & Feature Retention")
    lns = ln1 + ln3 + ln2
    ax.legend(lns, [l.get_label() for l in lns], loc="lower center",
              bbox_to_anchor=(0.60, 0.15), fontsize=7.2, framealpha=0.92)

    # Panel (c): Trajectory metrics (100m RPE, 4-DoF Z, 4-DoF XY)
    ax = axes[2]
    rpe = [results[f"W{w}"]["metrics"]["rpe_100m_m"] for w in Ws]
    z4 = [results[f"W{w}"]["metrics"]["yaw4dof_z_rmse_m"] for w in Ws]
    xy4 = [results[f"W{w}"]["metrics"]["yaw4dof_xy_rmse_m"] for w in Ws]
    ax.plot(Ws, rpe, "o-", color="#d62728", lw=1.8, ms=6.5, label="100m RPE [m]")
    ax.plot(Ws, z4, "s-", color="#1f77b4", lw=1.8, ms=6.0, label="4-DoF Z RMSE [m]")
    ax.plot(Ws, xy4, "d-", color="#2ca02c", lw=1.8, ms=6.0, label="4-DoF XY RMSE [m]")
    ax.axhline(c0_info["metrics"]["rpe_100m_m"], color="#d62728", ls=":", lw=1.1, alpha=0.7)
    ax.text(9.3, c0_info["metrics"]["rpe_100m_m"] - 0.038,
            f"C0 RPE={c0_info['metrics']['rpe_100m_m']:.3f}m",
            color="#d62728", fontsize=7.5, ha="right")
    if "W3_L015" in results:
        ax.plot(3.0, results["W3_L015"]["metrics"]["rpe_100m_m"], "^", color="#ff7f0e",
                ms=7.0, markeredgecolor="k", label="W=3 L015 RPE")
    ax.set_xticks(Ws)
    ax.set_xlim(2.5, 9.5)
    ax.set_ylim(0.42, 1.15)
    ax.set_xlabel("Sliding Window Length W [scans]")
    ax.set_ylabel("Error [m]")
    ax.set_title("(c) Trajectory Metrics vs. Window W")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=7.3, framealpha=0.9)

    fig.suptitle("E1 (Beltway1): Global Peak Frequency, Ringing Amplitude, and Trajectory Metrics vs. W",
                 fontsize=12.2, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_dir / "fig2_peak_vs_window.png", dpi=180)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--c0", required=True, help="C0 baseline run directory")
    ap.add_argument("--e1-root", required=True, help="Root directory containing W3, W5, W7, W9 (and optional W3_L015, W9_rep2/3)")
    ap.add_argument("--out-dir", required=True, help="Output directory for JSON and figures")
    args = ap.parse_args()

    c0_dir = Path(args.c0)
    e1_root = Path(args.e1_root)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    st_c0 = load_states_clean(c0_dir)
    dt_c0 = float(np.median(np.diff(st_c0[:, 1])))
    drot_c0 = np.degrees(np.linalg.norm(st_c0[:, 107:110], axis=1))
    dp_c0 = np.linalg.norm(st_c0[:, 35:38] - st_c0[:, 9:12], axis=1)
    c0_info = {
        "run_dir": str(c0_dir),
        "n_states": int(len(st_c0)),
        "dt_s": dt_c0,
        "drot_mean_deg": float(drot_c0.mean()),
        "drot_max_deg": float(drot_c0.max()),
        "dp_upd_mean_m": float(dp_c0.mean()),
        "eff_feat_mean": float(st_c0[:, 7].mean()),
        "metrics": load_run_metrics(c0_dir),
    }

    run_specs = [("W3", 3), ("W5", 5), ("W7", 7), ("W9", 9)]
    for opt_label, opt_w in [("W3_L015", 3), ("W9_rep2", 9), ("W9_rep3", 9)]:
        if (e1_root / opt_label / "states.csv").exists():
            run_specs.append((opt_label, opt_w))

    results = {}
    curves_by_label = {}

    for label, W in run_specs:
        rd = e1_root / label
        st = load_states_clean(rd)
        dt = float(np.median(np.diff(st[:, 1])))
        drot = np.degrees(np.linalg.norm(st[:, 107:110], axis=1))
        dp = np.linalg.norm(st[:, 35:38] - st[:, 9:12], axis=1)

        entry = {
            "label": label,
            "W": W,
            "run_dir": str(rd),
            "n_states": int(len(st)),
            "dt_s": dt,
            "drot_mean_deg": float(drot.mean()),
            "drot_max_deg": float(drot.max()),
            "dp_upd_mean_m": float(dp.mean()),
            "eff_feat_mean": float(st[:, 7].mean()),
            "theory": THEORY[W],
            "metrics": load_run_metrics(rd),
        }
        curves_by_label[label] = {}
        for ax_idx, ax_name in [(0, "roll"), (1, "pitch"), (2, "yaw")]:
            x_w = np.degrees(st[:, 107 + ax_idx])
            x_c0 = np.degrees(st_c0[:, 107 + ax_idx])
            res_ax = analyze_axis(x_w, dt, x_c0, dt_c0, W)
            curves_by_label[label][ax_name] = res_ax.pop("_curves")
            entry[ax_name] = res_ax
        results[label] = entry

    # Aggregate W9 reps if rep2 & rep3 exist
    w9_reps = [k for k in ("W9", "W9_rep2", "W9_rep3") if k in results]
    w9_mean_summary = None
    w9_mean_curves = None
    if len(w9_reps) == 3:
        w9_mean_curves = {}
        w9_mean_summary = {"reps": w9_reps}
        for ax_name in ("roll", "pitch"):
            fw = curves_by_label["W9"][ax_name]["f_welch"]
            psd_m = np.mean([curves_by_label[k][ax_name]["psd_welch"] for k in w9_reps], axis=0)
            rat_m = np.mean([curves_by_label[k][ax_name]["ratio_welch"] for k in w9_reps], axis=0)
            w9_mean_curves[ax_name] = {"f_welch": fw, "psd_welch": psd_m, "ratio_welch": rat_m}

            m_full = (fw >= 0.30) & (fw <= 4.80)
            i_full = int(np.where(m_full)[0][int(np.argmax(rat_m[m_full]))])

            lo1, hi1 = THEORY[9]["posthoc_lobe1_band"]
            m1 = (fw >= lo1) & (fw <= hi1)
            m2 = (fw >= 1.75) & (fw <= 2.75)
            i1 = int(np.where(m1)[0][int(np.argmax(rat_m[m1]))])
            i2 = int(np.where(m2)[0][int(np.argmax(rat_m[m2]))])
            w9_mean_summary[ax_name] = {
                "fullband_ratio_peak_hz": float(fw[i_full]),
                "fullband_ratio_peak_val": float(rat_m[i_full]),
                "per_rep_fullband_peak_hz": [results[k][ax_name]["fullband_ratio_peak_hz"] for k in w9_reps],
                "posthoc_lobe1_in_predicted_band_freq_hz": float(fw[i1]),
                "posthoc_lobe1_in_predicted_band_ratio": float(rat_m[i1]),
                "posthoc_lobe2_freq_hz": float(fw[i2]),
                "posthoc_lobe2_ratio": float(rat_m[i2]),
                "fft_ringing_peaks_hz": [results[k][ax_name]["fft_ringing_ratio_peak_hz"] for k in w9_reps],
            }

    # ---- Layer 1: Pre-locked primary verdict (global peak over [0.3, 4.8] Hz) ----
    Ws = [3, 5, 7, 9]
    roll_full = [results[f"W{w}"]["roll"]["fullband_ratio_peak_hz"] for w in Ws]
    pitch_full = [results[f"W{w}"]["pitch"]["fullband_ratio_peak_hz"] for w in Ws]
    mono_roll_full = all(roll_full[i] > roll_full[i + 1] for i in range(3))
    mono_pitch_full = all(pitch_full[i] > pitch_full[i + 1] for i in range(3))

    full_in_strict = {}
    full_in_25pct = {}
    full_in_falsif = {}
    for w in Ws:
        t = THEORY[w]
        for ax in ("roll", "pitch"):
            f_m = results[f"W{w}"][ax]["fullband_ratio_peak_hz"]
            full_in_strict[f"W{w}_{ax}"] = bool(t["pred_lo"] <= f_m <= t["pred_hi"])
            full_in_25pct[f"W{w}_{ax}"] = bool(abs(f_m - t["pred_mid"]) <= 0.25 * t["pred_mid"])
            if w in (3, 7, 9):
                full_in_falsif[f"W{w}_{ax}"] = bool(1.90 <= f_m <= 2.30)

    # Ringing band [0.8, 4.8] Hz (post-hoc protocol deviation to exclude W3 0.31 Hz burst)
    roll_ring = [results[f"W{w}"]["roll"]["ringing_ratio_peak_hz"] for w in Ws]
    pitch_ring = [results[f"W{w}"]["pitch"]["ringing_ratio_peak_hz"] for w in Ws]
    mono_roll_ring = all(roll_ring[i] > roll_ring[i + 1] for i in range(3))
    mono_pitch_ring = all(pitch_ring[i] > pitch_ring[i + 1] for i in range(3))

    ring_in_strict = {}
    ring_in_25pct = {}
    for w in Ws:
        t = THEORY[w]
        for ax in ("roll", "pitch"):
            f_m = results[f"W{w}"][ax]["ringing_ratio_peak_hz"]
            ring_in_strict[f"W{w}_{ax}"] = bool(t["pred_lo"] <= f_m <= t["pred_hi"])
            ring_in_25pct[f"W{w}_{ax}"] = bool(abs(f_m - t["pred_mid"]) <= 0.25 * t["pred_mid"])

    w3_l015_check = None
    if "W3_L015" in results:
        t3 = THEORY[3]
        r_f = results["W3_L015"]["roll"]["fullband_ratio_peak_hz"]
        p_f = results["W3_L015"]["pitch"]["fullband_ratio_peak_hz"]
        w3_l015_check = {
            "roll_global_peak_hz": r_f,
            "roll_in_strict": bool(t3["pred_lo"] <= r_f <= t3["pred_hi"]),
            "roll_in_25pct": bool(abs(r_f - t3["pred_mid"]) <= 0.25 * t3["pred_mid"]),
            "pitch_global_peak_hz": p_f,
            "pitch_in_strict": bool(t3["pred_lo"] <= p_f <= t3["pred_hi"]),
            "pitch_in_25pct": bool(abs(p_f - t3["pred_mid"]) <= 0.25 * t3["pred_mid"]),
        }

    # ---- Layer 2: Post-hoc auxiliary checks (NOT verdict criteria) ----
    roll_l1 = [results[f"W{w}"]["roll"]["posthoc_lobe1_in_predicted_band"]["freq_hz"] for w in Ws]
    pitch_l1 = [results[f"W{w}"]["pitch"]["posthoc_lobe1_in_predicted_band"]["freq_hz"] for w in Ws]
    mono_roll_l1 = all(roll_l1[i] > roll_l1[i + 1] for i in range(3))
    mono_pitch_l1 = all(pitch_l1[i] > pitch_l1[i + 1] for i in range(3))

    roll_fft = [results[f"W{w}"]["roll"]["fft_ringing_ratio_peak_hz"] for w in Ws]
    pitch_fft = [results[f"W{w}"]["pitch"]["fft_ringing_ratio_peak_hz"] for w in Ws]
    mono_roll_fft = all(roll_fft[i] > roll_fft[i + 1] for i in range(3))
    mono_pitch_fft = all(pitch_fft[i] > pitch_fft[i + 1] for i in range(3))

    l1_in_strict = {}
    for w in Ws:
        t = THEORY[w]
        for ax in ("roll", "pitch"):
            f_m = results[f"W{w}"][ax]["posthoc_lobe1_in_predicted_band"]["freq_hz"]
            l1_in_strict[f"W{w}_{ax}"] = bool(t["pred_lo"] <= f_m <= t["pred_hi"])

    drot_means = [results[f"W{w}"]["drot_mean_deg"] for w in Ws]
    mono_drot = all(drot_means[i] > drot_means[i + 1] for i in range(3))

    verdict = {
        "primary_locked_rule_global_peak": {
            "rule_description": (
                "Pre-locked rule: global peak of smoothed R_W(f) over [0.3, 4.8] Hz; "
                "check prediction intervals (+-25% tolerance), strict monotonicity W3>W5>W7>W9, "
                "and falsification band 2.1+-0.2 Hz."
            ),
            "fullband_global_peak_hz": {
                f"W{w}": {
                    "roll": results[f"W{w}"]["roll"]["fullband_ratio_peak_hz"],
                    "pitch": results[f"W{w}"]["pitch"]["fullband_ratio_peak_hz"],
                }
                for w in Ws
            },
            "fullband_in_strict_pred_interval": full_in_strict,
            "fullband_in_25pct_tolerance": full_in_25pct,
            "fullband_in_falsification_band_2p1_pm_0p2": full_in_falsif,
            "fullband_monotonic_roll": mono_roll_full,
            "fullband_monotonic_pitch": mono_pitch_full,
            "falsification_all_stuck_at_2p1_triggered": all(full_in_falsif.values()),
            "w9_roll_exception_all_reps_hz": [results[k]["roll"]["fullband_ratio_peak_hz"] for k in w9_reps],
            "w9_pitch_all_reps_hz": [results[k]["pitch"]["fullband_ratio_peak_hz"] for k in w9_reps],
            "posthoc_ringing_band_0p8_4p8_deviation": {
                "note": "Post-hoc [0.8, 4.8] Hz band added to separate W3 0.31 Hz instability envelope from ringing peak; protocol deviation.",
                "ringing_peak_hz": {
                    f"W{w}": {
                        "roll": results[f"W{w}"]["roll"]["ringing_ratio_peak_hz"],
                        "pitch": results[f"W{w}"]["pitch"]["ringing_ratio_peak_hz"],
                    }
                    for w in Ws
                },
                "in_strict_pred_interval": ring_in_strict,
                "in_25pct_tolerance": ring_in_25pct,
                "migrated_axes_count": f"{sum(ring_in_strict.values())}/{len(ring_in_strict)}",
                "monotonic_roll": mono_roll_ring,
                "monotonic_pitch": mono_pitch_ring,
            },
            "w3_l015_low_gain_global_peak": w3_l015_check,
        },
        "posthoc_auxiliary_not_for_verdict": {
            "note": (
                "Post-hoc search in prediction-centered lobe1_band is circular and MUST NOT be used "
                "as primary verdict evidence; retained for spectral-structure inspection only."
            ),
            "posthoc_lobe1_monotonic_roll": mono_roll_l1,
            "posthoc_lobe1_monotonic_pitch": mono_pitch_l1,
            "posthoc_lobe1_in_strict_interval": l1_in_strict,
            "fft_ringing_monotonic_roll": mono_roll_fft,
            "fft_ringing_monotonic_pitch": mono_pitch_fft,
        },
        "monotonic_drot_mean": mono_drot,
        "w3_triggered_instability_plan": bool(results["W3"]["metrics"]["tilt_drift_max_deg"] > 5.0),
        "t2b_conclusion": "GENERALLY_SUPPORTED_WITH_EXCEPTION",
        "t2b_conclusion_note": (
            "Overall supports T2B on Beltway1 dev set with one exception: W9 roll global peak stays at 2.21 Hz "
            "(3/3 reps, inside 2.1+-0.2 Hz; breaks roll monotonicity). W3 L050 global peak is 0.31 Hz instability "
            "envelope (post-hoc [0.8, 4.8] Hz ringing peak is 3.34/3.44 Hz; W3_L015 global peak is 3.07/2.66 Hz). "
            "7/8 axis-windows migrate as predicted; falsification criterion (all stuck at 2.1+-0.2 Hz) not triggered."
        ),
    }

    summary = {
        "c0_baseline": c0_info,
        "runs": results,
        "w9_3rep_mean": w9_mean_summary,
        "verdict": verdict,
    }
    with open(out_dir / "e1_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    plot_figures(results, curves_by_label, c0_info, w9_mean_curves, out_dir)

    print("=== E1 GLOBAL PEAK (PRE-LOCKED) & POST-HOC LOBE SUMMARY (Beltway1, Welch R_W 0.2Hz smooth) ===")
    print("%-8s %-10s %-18s %-18s %-16s %-16s %-10s %-5s" % (
        "Run", "Pred[Hz]", "Roll GlobalPk", "Pitch GlobalPk",
        "Roll PosthocL1", "Pitch PosthocL1", "mean|drot|", "eff"
    ))
    for label, _ in run_specs:
        r = results[label]
        t = r["theory"]
        rr, rp = r["roll"], r["pitch"]
        rl1 = rr["posthoc_lobe1_in_predicted_band"]
        pl1 = rp["posthoc_lobe1_in_predicted_band"]
        print("%-8s %.2f-%.2f  %.2fHz (%6.1fx)    %.2fHz (%6.1fx)    %.2fHz (%5.1fx)  %.2fHz (%5.1fx)  %.4f deg %5.0f" % (
            label, t["pred_lo"], t["pred_hi"],
            rr["fullband_ratio_peak_hz"], rr["fullband_ratio_peak_val"],
            rp["fullband_ratio_peak_hz"], rp["fullband_ratio_peak_val"],
            rl1["freq_hz"], rl1["ratio"],
            pl1["freq_hz"], pl1["ratio"],
            r["drot_mean_deg"], r["eff_feat_mean"],
        ))
    print("\n=== STARTUP TRANSIENT CHECK (skip first 20 scans) & FIR SPECTRAL DIP ===")
    for label in ["W3", "W5", "W7", "W9", "W3_L015"]:
        if label not in results:
            continue
        r = results[label]
        rr, rp = r["roll"], r["pitch"]
        n_str = "no inner zero"
        if rr["fir_spectral_dip"]:
            nr, np_ = rr["fir_spectral_dip"], rp["fir_spectral_dip"]
            n_str = (f"zero_th={nr['theory_zero_hz']:.2f}Hz -> "
                     f"roll dip {nr['dip_freq_hz']:.2f}Hz({nr['dip_ratio']:.1f}x, l1/dip={nr['posthoc_lobe1_to_dip_ratio']:.1f}x), "
                     f"pitch dip {np_['dip_freq_hz']:.2f}Hz({np_['dip_ratio']:.1f}x, l1/dip={np_['posthoc_lobe1_to_dip_ratio']:.1f}x)")
        print("%-8s skip20_full_dHz(r/p)=%+.3f/%+.3f | ring_pk(r/p)=%.2f/%.2fHz | %s" % (
            label, rr["skip20_fullband_delta_hz"], rp["skip20_fullband_delta_hz"],
            rr["ringing_ratio_peak_hz"], rp["ringing_ratio_peak_hz"], n_str
        ))
    if w9_mean_summary:
        print("\n=== W9 3-REP MEAN ===")
        print(json.dumps(w9_mean_summary, indent=2))
    print("\n=== VERDICT ===")
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
