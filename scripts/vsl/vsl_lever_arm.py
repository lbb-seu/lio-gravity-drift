#!/usr/bin/env python3
"""VS-L: Offline lever-arm estimation between m300 IMU and LIO pose point (Ouster origin),
with GT pose diagnostic control (仅诊断). Pure offline, no LIO runs."""
import json
import pathlib
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/analysis")
import roll_mode_check as R  # noqa: E402
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_cal, quat_xyzw_to_R  # noqa: E402

OUT_DIR = pathlib.Path("/project/outputs/vsl")
SEQS = ("Beltway1", "ParkingGarage1")
SEED = 20261206


def lowpass_fft(x: np.ndarray, fs: float, hi: float = 4.2, trans: float = 0.5) -> np.ndarray:
    X = np.fft.rfft(x, axis=0)
    f = np.fft.rfftfreq(len(x), 1.0 / fs)
    mask = np.ones_like(f)
    m = (f > hi) & (f < hi + trans)
    mask[m] = 0.5 * (1.0 + np.cos(np.pi * (f[m] - hi) / trans))
    mask[f >= hi + trans] = 0.0
    return np.fft.irfft(X * mask[:, None], n=len(x), axis=0)


def bandpass_fft(x: np.ndarray, fs: float, lo: float, hi: float) -> np.ndarray:
    X = np.fft.rfft(x, axis=0)
    f = np.fft.rfftfreq(len(x), 1.0 / fs)
    X[(f < lo) | (f > hi)] = 0.0
    return np.fft.irfft(X, n=len(x), axis=0)


def spec_deriv(x: np.ndarray, fs: float, order: int = 1) -> np.ndarray:
    """Spectral derivative after removing cubic Hermite endpoint trend to avoid edge Gibbs."""
    n = len(x)
    t = np.arange(n, dtype=np.float64) / fs
    T = t[-1]
    # Estimate endpoint slopes from first/last 5 points
    s0 = (x[4] - x[0]) / (4.0 / fs)
    s1 = (x[-1] - x[-5]) / (4.0 / fs)
    u = t / T
    h00 = 2 * u**3 - 3 * u**2 + 1
    h10 = u**3 - 2 * u**2 + u
    h01 = -2 * u**3 + 3 * u**2
    h11 = u**3 - u**2
    trend = (
        h00[:, None] * x[0]
        + h10[:, None] * (T * s0)
        + h01[:, None] * x[-1]
        + h11[:, None] * (T * s1)
    )
    xr = x - trend
    X = np.fft.rfft(xr, axis=0)
    f = np.fft.rfftfreq(n, 1.0 / fs)
    w = 2.0 * np.pi * f
    d_xr = np.fft.irfft(X * ((1j * w) ** order)[:, None], n=n, axis=0)
    if order == 1:
        dh00 = (6 * u**2 - 6 * u) / T
        dh10 = (3 * u**2 - 4 * u + 1) / T
        dh01 = (-6 * u**2 + 6 * u) / T
        dh11 = (3 * u**2 - 2 * u) / T
        d_tr = (
            dh00[:, None] * x[0]
            + dh10[:, None] * (T * s0)
            + dh01[:, None] * x[-1]
            + dh11[:, None] * (T * s1)
        )
        return d_xr + d_tr
    elif order == 2:
        d2h00 = (12 * u - 6) / (T**2)
        d2h10 = (6 * u - 4) / (T**2)
        d2h01 = (-12 * u + 6) / (T**2)
        d2h11 = (6 * u - 2) / (T**2)
        d2_tr = (
            d2h00[:, None] * x[0]
            + d2h10[:, None] * (T * s0)
            + d2h01[:, None] * x[-1]
            + d2h11[:, None] * (T * s1)
        )
        return d_xr + d2_tr
    raise ValueError(order)


def fd5_second_deriv(x: np.ndarray, fs: float) -> np.ndarray:
    """4th-order accurate 5-point central 2nd derivative."""
    out = np.zeros_like(x)
    out[2:-2] = (-x[4:] + 16.0 * x[3:-1] - 30.0 * x[2:-2] + 16.0 * x[1:-3] - x[:-4]) * (fs**2) / 12.0
    return out


def fd3_second_deriv(x: np.ndarray, fs: float) -> np.ndarray:
    out = np.zeros_like(x)
    out[1:-1] = (x[2:] - 2.0 * x[1:-1] + x[:-2]) * (fs**2)
    return out


def interp_cubic_1d(t_src: np.ndarray, y_src: np.ndarray, t_q: np.ndarray) -> np.ndarray:
    idx = np.clip(np.searchsorted(t_src, t_q) - 1, 1, len(t_src) - 3)
    t0, t1, t2, t3 = t_src[idx - 1], t_src[idx], t_src[idx + 1], t_src[idx + 2]
    y0, y1, y2, y3 = y_src[idx - 1], y_src[idx], y_src[idx + 1], y_src[idx + 2]
    L0 = ((t_q - t1) * (t_q - t2) * (t_q - t3)) / ((t0 - t1) * (t0 - t2) * (t0 - t3))
    L1 = ((t_q - t0) * (t_q - t2) * (t_q - t3)) / ((t1 - t0) * (t1 - t2) * (t1 - t3))
    L2 = ((t_q - t0) * (t_q - t1) * (t_q - t3)) / ((t2 - t0) * (t2 - t1) * (t2 - t3))
    L3 = ((t_q - t0) * (t_q - t1) * (t_q - t2)) / ((t3 - t0) * (t3 - t1) * (t3 - t2))
    return L0[:, None] * y0 + L1[:, None] * y1 + L2[:, None] * y2 + L3[:, None] * y3


def interp_rot(t_src: np.ndarray, R_src: np.ndarray, t_q: np.ndarray) -> np.ndarray:
    Ru = np.empty((len(t_q), 3, 3))
    for i in range(3):
        for j in range(3):
            Ru[:, i, j] = np.interp(t_q, t_src, R_src[:, i, j])
    U, _, Vt = np.linalg.svd(Ru)
    det = np.linalg.det(U @ Vt)
    U[det < 0, :, 2] *= -1.0
    return U @ Vt


def welch_psd(x: np.ndarray, n: int = 256, fs: float = 10.0):
    h = n // 2
    w = np.hanning(n)
    segs = [x[i : i + n] - x[i : i + n].mean() for i in range(0, len(x) - n + 1, h)]
    f = np.fft.rfftfreq(n, 1.0 / fs)
    P = np.mean([np.abs(np.fft.rfft(s * w)) ** 2 for s in segs], axis=0)
    return f, P


def build_design_3(w: np.ndarray, dw: np.ndarray) -> np.ndarray:
    """Return array of shape (N, 3, 3) where A[i] @ r = dw[i] x r + w[i] x (w[i] x r)."""
    cols = []
    for k in range(3):
        e = np.zeros(3)
        e[k] = 1.0
        cols.append(np.cross(dw, e) + np.cross(w, np.cross(w, e)))
    return np.stack(cols, axis=2)  # (N, 3_out, 3_r)


def ols_and_block_bootstrap(
    A_bp: np.ndarray,
    y_bp: np.ndarray,
    block_len: int = 100,
    n_boot: int = 2000,
    seed: int = SEED,
):
    """A_bp: (N, 3, 3), y_bp: (N, 3). Fit r by OLS and estimate block-bootstrap 95% CI."""
    N = len(y_bp)
    X = A_bp.reshape(-1, 3)
    yv = y_bp.reshape(-1)
    r_hat, *_ = np.linalg.lstsq(X, yv, rcond=None)
    pred = (X @ r_hat).reshape(N, 3)
    ev_all = float(1.0 - np.var(y_bp - pred) / np.var(y_bp))
    ev_xyz = [float(1.0 - np.var(y_bp[:, j] - pred[:, j]) / np.var(y_bp[:, j])) for j in range(3)]
    ev_xy = float(1.0 - np.var(y_bp[:, :2] - pred[:, :2]) / np.var(y_bp[:, :2]))

    # Non-overlapping blocks of length block_len
    n_blk = N // block_len
    Ab = A_bp[: n_blk * block_len].reshape(n_blk, block_len, 3, 3)
    yb = y_bp[: n_blk * block_len].reshape(n_blk, block_len, 3)
    # Precompute per-block normal equations (AtA_b: (n_blk, 3, 3), Aty_b: (n_blk, 3))
    AtA_b = np.einsum("btij,btik->bjk", Ab, Ab)
    Aty_b = np.einsum("btij,bti->bj", Ab, yb)

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_blk, size=(n_boot, n_blk))
    AtA_boot = AtA_b[idx].sum(axis=1)  # (n_boot, 3, 3)
    Aty_boot = Aty_b[idx].sum(axis=1)  # (n_boot, 3)
    r_boot = np.linalg.solve(AtA_boot, Aty_boot[..., None])[..., 0]
    norm_boot = np.linalg.norm(r_boot, axis=1)

    return {
        "r_m": [round(float(v), 4) for v in r_hat],
        "r_norm_m": round(float(np.linalg.norm(r_hat)), 4),
        "r_std_m": [round(float(v), 4) for v in r_boot.std(axis=0)],
        "r_ci95_m": [
            [round(float(np.percentile(r_boot[:, j], 2.5)), 4), round(float(np.percentile(r_boot[:, j], 97.5)), 4)]
            for j in range(3)
        ],
        "r_norm_ci95_m": [
            round(float(np.percentile(norm_boot, 2.5)), 4),
            round(float(np.percentile(norm_boot, 97.5)), 4),
        ],
        "n_samples": int(N),
        "block_len_samples": int(block_len),
        "n_blocks": int(n_blk),
        "n_boot": int(n_boot),
        "ev_1_3hz_all": round(ev_all, 5),
        "ev_1_3hz_xy": round(ev_xy, 5),
        "ev_1_3hz_xyz": [round(v, 5) for v in ev_xyz],
        "_r_raw": r_hat,
        "_r_boot": r_boot,
    }


def eval_22hz_and_adyn(
    t_beg: np.ndarray,
    t_end: np.ndarray,
    p_pose: np.ndarray,
    R_pose: np.ndarray,
    g_w: np.ndarray,
    m3: dict,
    dw_250: np.ndarray,
    tm_250: np.ndarray,
    r_hat: np.ndarray,
    W_list=(5, 7, 9),
):
    """Replay VAG open-loop W-scan centered-slope a_dyn and evaluate 1.9-2.3 Hz power drop after lever-arm comp."""
    ti, acc, gyr = m3["t_s"], m3["acc"], m3["gyr"]
    n = len(t_end)
    f_scan = np.zeros((n, 3))
    w_scan = np.zeros((n, 3))
    lev_scan = np.zeros((n, 3))
    # Compute lever arm acceleration at 250 Hz on tm_250
    gyr_250 = np.stack([np.interp(tm_250, ti, gyr[:, j]) for j in range(3)], axis=1)
    lev_250 = np.cross(dw_250, r_hat) + np.cross(gyr_250, np.cross(gyr_250, r_hat))

    i0 = np.searchsorted(ti, t_beg, side="left")
    i1 = np.searchsorted(ti, t_end, side="right")
    j0 = np.searchsorted(tm_250, t_beg, side="left")
    j1 = np.searchsorted(tm_250, t_end, side="right")
    for k in range(n):
        if i1[k] > i0[k]:
            f_scan[k] = acc[i0[k] : i1[k]].mean(axis=0)
            w_scan[k] = gyr[i0[k] : i1[k]].mean(axis=0)
        if j1[k] > j0[k]:
            lev_scan[k] = lev_250[j0[k] : j1[k]].mean(axis=0)

    # Body velocity from pose finite difference (identical to vag_gmeas_replay.py)
    v_b = np.zeros((n, 3))
    dt = np.diff(t_end)
    v_b[1:] = np.einsum("nji,nj->ni", R_pose[1:], np.diff(p_pose, axis=0) / dt[:, None])

    # True gravity projection in body frame: +g * u_up = -R^T g_w
    g_up_b = -np.einsum("nji,nj->ni", R_pose, g_w)
    a_imu = f_scan - g_up_b  # specific force minus gravity = IMU linear accel

    out = {}
    for W in W_list:
        half = W // 2
        a_dyn = np.full((n, 3), np.nan)
        for N_idx in range(W + 1, n):
            idx = np.arange(N_idx - W, N_idx)
            mid = N_idx - half - 1
            tt = t_end[idx] - t_end[idx].mean()
            vm = v_b[idx].mean(axis=0)
            dv = (tt[:, None] * (v_b[idx] - vm)).sum(axis=0) / (tt**2).sum()
            a_dyn[mid] = dv + np.cross(w_scan[mid], vm)
        valid = np.isfinite(a_dyn).all(axis=1)
        valid[:30] = False
        valid[-30:] = False
        # Open-loop a_dyn error = a_dyn - a_imu (same sign as e1v2_src22.py meas_err)
        err_orig = (a_dyn - a_imu)[valid]
        # With lever-arm compensation: f_b_comp = f_b - lev_scan => a_imu_comp = a_imu - lev_scan
        err_comp = (a_dyn - (a_imu - lev_scan))[valid]

        res_W = {}
        for ax_name, j in (("pitch_x", 0), ("roll_y", 1)):
            f, P0 = welch_psd(err_orig[:, j], n=256, fs=10.0)
            _, P1 = welch_psd(err_comp[:, j], n=256, fs=10.0)
            bm = (f >= 1.9) & (f <= 2.3)
            p0 = float(P0[bm].mean())
            p1 = float(P1[bm].mean())
            drop_pct = (1.0 - p1 / p0) * 100.0
            drop_db = 10.0 * np.log10(p1 / p0)
            # Also bandpass 1.9-2.3 Hz variance explained directly
            e0_bp = bandpass_fft(err_orig[:, j : j + 1], 10.0, 1.9, 2.3)[20:-20, 0]
            e1_bp = bandpass_fft(err_comp[:, j : j + 1], 10.0, 1.9, 2.3)[20:-20, 0]
            var_drop_pct = (1.0 - np.var(e1_bp) / np.var(e0_bp)) * 100.0
            res_W[ax_name] = {
                "psd_1p9_2p3_orig": round(p0, 6),
                "psd_1p9_2p3_comp": round(p1, 6),
                "psd_drop_pct": round(float(drop_pct), 2),
                "psd_drop_db": round(float(drop_db), 3),
                "band_var_drop_pct": round(float(var_drop_pct), 2),
            }
        # Horizontal combined (x+y)
        p0_xy = res_W["pitch_x"]["psd_1p9_2p3_orig"] + res_W["roll_y"]["psd_1p9_2p3_orig"]
        p1_xy = res_W["pitch_x"]["psd_1p9_2p3_comp"] + res_W["roll_y"]["psd_1p9_2p3_comp"]
        res_W["horiz_xy"] = {
            "psd_drop_pct": round(float((1.0 - p1_xy / p0_xy) * 100.0), 2),
            "psd_drop_db": round(float(10.0 * np.log10(p1_xy / p0_xy)), 3),
        }
        out[f"W{W}"] = res_W
    return out


def analyze_source(seq: str, mode: str, st: np.ndarray, m3: dict, gt: dict = None, dR_cal: np.ndarray = None):
    """mode in {LIO, GT_DIAGNOSTIC_ONLY}."""
    t_beg, t_end = st[:, 0], st[:, 1]
    fs = 10.0
    t0, t1 = t_end[5], t_end[-5]
    tu = np.arange(t0, t1, 1.0 / fs)

    if mode == "LIO":
        p_src, R_src, g_src = st[:, 35:38], quat_xyzw_to_R(st[:, 38:42]), st[:, 51:54]
        pu = interp_cubic_1d(t_end, p_src, tu)
        Ru = interp_rot(t_end, R_src, tu)
        gwu = np.stack([np.interp(tu, t_end, g_src[:, j]) for j in range(3)], axis=1)
        p_scan, R_scan, gw_scan = p_src, R_src, g_src
    else:
        ts_g = gt["ts"]
        p_g = gt["p_lvl"]
        R_g = gt["R_lvl"] @ dR_cal.T
        pu = interp_cubic_1d(ts_g, p_g, tu)
        _, Rg_u_raw = R.interp_gt_poses(gt, tu)
        Ru = Rg_u_raw @ dR_cal.T
        gwu = np.tile(np.array([0.0, 0.0, -9.809]), (len(tu), 1))
        # Also at scan times t_end for VAG replay
        p_scan = interp_cubic_1d(ts_g, p_g, t_end)
        _, Rg_s_raw = R.interp_gt_poses(gt, t_end)
        R_scan = Rg_s_raw @ dR_cal.T
        gw_scan = np.tile(np.array([0.0, 0.0, -9.809]), (len(t_end), 1))

    # Prepare m300 at 250 Hz (anti-alias LP at 4.2 Hz)
    fs_m3 = 250.0
    tm = np.arange(t_beg[0] - 2.0, t_end[-1] + 2.0, 1.0 / fs_m3)
    acc_m = lowpass_fft(np.stack([np.interp(tm, m3["t_s"], m3["acc"][:, j]) for j in range(3)], axis=1), fs_m3, 4.2)
    gyr_m = lowpass_fft(np.stack([np.interp(tm, m3["t_s"], m3["gyr"][:, j]) for j in range(3)], axis=1), fs_m3, 4.2)
    dw_m = lowpass_fft(spec_deriv(gyr_m, fs_m3, order=1), fs_m3, 4.2)

    fb = np.stack([np.interp(tu, tm, acc_m[:, j]) for j in range(3)], axis=1)
    wb = np.stack([np.interp(tu, tm, gyr_m[:, j]) for j in range(3)], axis=1)
    dwb = np.stack([np.interp(tu, tm, dw_m[:, j]) for j in range(3)], axis=1)

    A_full = build_design_3(wb, dwb)
    sl = slice(30, -30)  # trim 3 s at each edge

    # Primary: spectral 2nd derivative (unbiased transfer function = 1.0 across 1-3 Hz)
    a_spec = spec_deriv(pu, fs, order=2)
    y_spec = fb - np.einsum("nji,nj->ni", Ru, a_spec - gwu)
    A_bp_13 = np.stack([bandpass_fft(A_full[:, :, k], fs, 1.0, 3.0) for k in range(3)], axis=2)[sl]
    y_bp_13 = bandpass_fft(y_spec, fs, 1.0, 3.0)[sl]
    fit_primary = ols_and_block_bootstrap(A_bp_13, y_bp_13, block_len=100, n_boot=2000, seed=SEED)
    r_hat = fit_primary.pop("_r_raw")
    r_boot = fit_primary.pop("_r_boot")

    # Residual EV specifically in 1.9-2.3 Hz band using r_hat
    A_bp_22 = np.stack([bandpass_fft(A_full[:, :, k], fs, 1.9, 2.3) for k in range(3)], axis=2)[sl]
    y_bp_22 = bandpass_fft(y_spec, fs, 1.9, 2.3)[sl]
    pred_22 = np.einsum("nij,j->ni", A_bp_22, r_hat)
    ev_22_all = float(1.0 - np.var(y_bp_22 - pred_22) / np.var(y_bp_22))
    ev_22_xy = float(1.0 - np.var(y_bp_22[:, :2] - pred_22[:, :2]) / np.var(y_bp_22[:, :2]))
    ev_22_xyz = [float(1.0 - np.var(y_bp_22[:, j] - pred_22[:, j]) / np.var(y_bp_22[:, j])) for j in range(3)]

    # Sensitivity checks: 5-pt 4th-order FD, 3-pt FD, and (for LIO) dv_post/dt
    sens = {}
    for name, aw in [("fd5_d2p", fd5_second_deriv(pu, fs)), ("fd3_d2p", fd3_second_deriv(pu, fs))]:
        ys = fb - np.einsum("nji,nj->ni", Ru, aw - gwu)
        yb = bandpass_fft(ys, fs, 1.0, 3.0)[sl]
        rs, *_ = np.linalg.lstsq(A_bp_13.reshape(-1, 3), yb.reshape(-1), rcond=None)
        ev = float(1.0 - np.var(yb - (A_bp_13.reshape(-1, 3) @ rs).reshape(-1, 3)) / np.var(yb))
        sens[name] = {"r_m": [round(float(v), 4) for v in rs], "r_norm_m": round(float(np.linalg.norm(rs)), 4), "ev_1_3hz": round(ev, 5)}
    if mode == "LIO":
        vu = interp_cubic_1d(t_end, st[:, 42:45], tu)
        a_dv = spec_deriv(vu, fs, order=1)
        ys = fb - np.einsum("nji,nj->ni", Ru, a_dv - gwu)
        yb = bandpass_fft(ys, fs, 1.0, 3.0)[sl]
        rs, *_ = np.linalg.lstsq(A_bp_13.reshape(-1, 3), yb.reshape(-1), rcond=None)
        ev = float(1.0 - np.var(yb - (A_bp_13.reshape(-1, 3) @ rs).reshape(-1, 3)) / np.var(yb))
        sens["spec_dv_post"] = {"r_m": [round(float(v), 4) for v in rs], "r_norm_m": round(float(np.linalg.norm(rs)), 4), "ev_1_3hz": round(ev, 5)}

    # Block length sensitivity (5s, 15s)
    blk_sens = {}
    for bl in (50, 150):
        bf = ols_and_block_bootstrap(A_bp_13, y_bp_13, block_len=bl, n_boot=2000, seed=SEED)
        blk_sens[f"blk_{bl//10}s"] = {"r_ci95_m": bf["r_ci95_m"], "r_std_m": bf["r_std_m"]}

    # Open-loop a_dyn error 1.9-2.3 Hz power drop
    adyn_eval = eval_22hz_and_adyn(t_beg, t_end, p_scan, R_scan, gw_scan, m3, dw_m, tm, r_hat, W_list=(5, 7, 9))

    return {
        "mode": mode,
        "fit_1_3hz": fit_primary,
        "res_ev_1p9_2p3hz": {
            "all": round(ev_22_all, 5),
            "xy": round(ev_22_xy, 5),
            "xyz": [round(v, 5) for v in ev_22_xyz],
        },
        "signal_std_1_3hz": {
            "fb_m300": [round(float(v), 4) for v in np.std(bandpass_fft(fb, fs, 1.0, 3.0)[sl], axis=0)],
            "y_residual": [round(float(v), 4) for v in np.std(y_bp_13, axis=0)],
            "lev_pred": [round(float(v), 4) for v in np.std(np.einsum("nij,j->ni", A_bp_13, r_hat), axis=0)],
        },
        "derivative_sensitivity": sens,
        "block_len_sensitivity": blk_sens,
        "open_loop_adyn_1p9_2p3hz": adyn_eval,
        "_r_boot": r_boot,
    }


def eval_e1v2_open_loop_runs(r_by_seq: dict):
    """Cross-check lever-arm compensation directly on E1-v2 open-loop runs vag_diag.csv."""
    out = {}
    runs_map = {
        "Beltway1": ["O_W5_a", "O_W7", "O_W9"],
        "ParkingGarage1": ["PG_O_W5", "PG_O_W7", "PG_O_W9"],
    }
    for seq, runs in runs_map.items():
        sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
        m3 = R.load_imu_txt(sd / "m300/imu.txt")
        ref = R.load_imu_txt(sd / "refsys/imu.txt")
        gt = R.load_gt_leveled(sd, ref)
        dR_cal, _ = load_gt_cal("odyssey", seq=seq)
        r_hat = np.array(r_by_seq[seq])
        fs_m3 = 250.0
        tm = np.arange(m3["t_s"][0] + 0.5, m3["t_s"][-1] - 0.5, 1.0 / fs_m3)
        gyr_m = lowpass_fft(np.stack([np.interp(tm, m3["t_s"], m3["gyr"][:, j]) for j in range(3)], axis=1), fs_m3, 4.2)
        dw_m = lowpass_fft(spec_deriv(gyr_m, fs_m3, order=1), fs_m3, 4.2)
        lev_250 = np.cross(dw_m, r_hat) + np.cross(gyr_m, np.cross(gyr_m, r_hat))

        for run in runs:
            rd = pathlib.Path("/project/outputs/e1-v2") / run
            if not (rd / "vag_diag.csv").exists():
                continue
            d = np.genfromtxt(rd / "vag_diag.csv", delimiter=",", skip_header=1)
            d = d[np.isfinite(d).all(1)]
            ok = d[:, 1] > 0
            t = d[:, 0]
            gm = d[:, 15:18]
            ad = d[:, 9:12]
            fb = gm + ad
            best = None
            for lag in range(0, 7):
                tq = np.r_[np.full(lag, t[0]), t[: len(t) - lag]]
                _, Rq = R.interp_gt_poses(gt, tq)
                Rq_L = Rq @ dR_cal.T
                u = Rq_L[:, 2, :]
                c = np.corrcoef(gm[ok, 1] / np.linalg.norm(gm[ok], axis=1), u[ok, 1])[0, 1]
                if best is None or c > best[0]:
                    best = (c, lag, tq, Rq_L)
            _, lag, tq, Rq_L = best
            u = Rq_L[:, 2, :]
            a_imu = fb - 9.81 * u
            # Scan-averaged lever arm over [tq - 0.1, tq]
            j0 = np.searchsorted(tm, tq - 0.1, side="left")
            j1 = np.searchsorted(tm, tq, side="right")
            lev = np.zeros((len(tq), 3))
            for k in range(len(tq)):
                if j1[k] > j0[k]:
                    lev[k] = lev_250[j0[k] : j1[k]].mean(axis=0)
            m = ok.copy()
            m[:30] = False
            m &= np.r_[np.abs(np.diff(t)) < 0.2, True]
            err0 = (ad - a_imu)[m]
            err1 = (ad - (a_imu - lev))[m]
            row = {"source": f"outputs/e1-v2/{run}/vag_diag.csv", "mid_lag_scans": int(lag)}
            for ax_name, j in (("pitch_x", 0), ("roll_y", 1)):
                f, P0 = welch_psd(err0[:, j], n=256, fs=10.0)
                _, P1 = welch_psd(err1[:, j], n=256, fs=10.0)
                bm = (f >= 1.9) & (f <= 2.3)
                p0, p1 = float(P0[bm].mean()), float(P1[bm].mean())
                row[ax_name] = {
                    "psd_1p9_2p3_orig": round(p0, 6),
                    "psd_1p9_2p3_comp": round(p1, 6),
                    "psd_drop_pct": round(float((1.0 - p1 / p0) * 100.0), 2),
                }
            p0_xy = row["pitch_x"]["psd_1p9_2p3_orig"] + row["roll_y"]["psd_1p9_2p3_orig"]
            p1_xy = row["pitch_x"]["psd_1p9_2p3_comp"] + row["roll_y"]["psd_1p9_2p3_comp"]
            row["horiz_xy_drop_pct"] = round(float((1.0 - p1_xy / p0_xy) * 100.0), 2)
            out[f"{seq}/{run}"] = row
    return out


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results = {
        "host": "9950x",
        "task": "VS-L",
        "band_fit_hz": [1.0, 3.0],
        "band_eval_hz": [1.9, 2.3],
        "lio": {},
        "gt_diagnostic_only": {},
        "rep_crosscheck": {},
    }
    boots_lio = {}
    boots_gt = {}
    r_by_seq = {}

    for seq in SEQS:
        sd = pathlib.Path("/mnt/sata/datasets/odyssey") / seq
        m3 = R.load_imu_txt(sd / "m300/imu.txt")
        ref = R.load_imu_txt(sd / "refsys/imu.txt")
        gt = R.load_gt_leveled(sd, ref)
        dR_cal, _ = load_gt_cal("odyssey", seq=seq)

        c0_dir = pathlib.Path(f"/project/outputs/step1/C0_base/{seq}/rep1")
        st = R.load_states_clean(c0_dir)
        res_lio = analyze_source(seq, "LIO", st, m3)
        boots_lio[seq] = res_lio.pop("_r_boot")
        res_lio["source_states"] = f"outputs/step1/C0_base/{seq}/rep1/states.csv"
        res_lio["source_imu"] = f"/mnt/sata/datasets/odyssey/{seq}/m300/imu.txt"
        results["lio"][seq] = res_lio
        r_by_seq[seq] = res_lio["fit_1_3hz"]["r_m"]

        res_gt = analyze_source(seq, "GT_DIAGNOSTIC_ONLY", st, m3, gt=gt, dR_cal=dR_cal)
        boots_gt[seq] = res_gt.pop("_r_boot")
        res_gt["source_gt"] = f"/mnt/sata/datasets/odyssey/{seq}/refsys/lidar_poses_ref.txt"
        res_gt["source_imu"] = f"/mnt/sata/datasets/odyssey/{seq}/m300/imu.txt"
        results["gt_diagnostic_only"][seq] = res_gt

        # Cross-check rep2 and rep3
        rep_out = {}
        for rep in ("rep2", "rep3"):
            rd = pathlib.Path(f"/project/outputs/step1/C0_base/{seq}/{rep}")
            st_r = R.load_states_clean(rd)
            rr = analyze_source(seq, "LIO", st_r, m3)
            rr.pop("_r_boot")
            rep_out[rep] = {
                "source_states": f"outputs/step1/C0_base/{seq}/{rep}/states.csv",
                "r_m": rr["fit_1_3hz"]["r_m"],
                "r_norm_m": rr["fit_1_3hz"]["r_norm_m"],
                "ev_1_3hz_all": rr["fit_1_3hz"]["ev_1_3hz_all"],
            }
        results["rep_crosscheck"][seq] = rep_out

    # Consistency check: Beltway1 - ParkingGarage1 bootstrap difference
    for label, boots in (("lio", boots_lio), ("gt_diagnostic_only", boots_gt)):
        diff = boots["Beltway1"] - boots["ParkingGarage1"]
        r_bw = np.array(results[label]["Beltway1"]["fit_1_3hz"]["r_m"])
        r_pg = np.array(results[label]["ParkingGarage1"]["fit_1_3hz"]["r_m"])
        d_pt = r_bw - r_pg
        results[f"{label}_consistency_bw_minus_pg"] = {
            "diff_m": [round(float(v), 4) for v in d_pt],
            "diff_ci95_m": [
                [round(float(np.percentile(diff[:, j], 2.5)), 4), round(float(np.percentile(diff[:, j], 97.5)), 4)]
                for j in range(3)
            ],
            "zero_in_ci95": [
                bool(np.percentile(diff[:, j], 2.5) <= 0.0 <= np.percentile(diff[:, j], 97.5))
                for j in range(3)
            ],
        }

    # Cross-check on E1-v2 open-loop runs
    results["e1v2_open_loop_crosscheck"] = eval_e1v2_open_loop_runs(r_by_seq)

    out_json = OUT_DIR / "vsl_lever_arm_results.json"
    with open(out_json, "w") as fh:
        json.dump(results, fh, indent=2, ensure_ascii=False)
    print(f"Wrote {out_json}")

    # Compact console summary
    for label in ("lio", "gt_diagnostic_only"):
        print(f"\n=== {label.upper()} ===")
        for seq in SEQS:
            f = results[label][seq]["fit_1_3hz"]
            ev22 = results[label][seq]["res_ev_1p9_2p3hz"]
            ad5 = results[label][seq]["open_loop_adyn_1p9_2p3hz"]["W5"]
            print(f"  {seq}: r={f['r_m']} m (|r|={f['r_norm_m']} m), CI95={f['r_ci95_m']}")
            print(f"    EV(1-3Hz) all={f['ev_1_3hz_all']*100:.2f}% xy={f['ev_1_3hz_xy']*100:.2f}% | EV(1.9-2.3Hz) all={ev22['all']*100:.2f}% xy={ev22['xy']*100:.2f}%")
            print(f"    W5 open-loop a_dyn err PSD drop (1.9-2.3Hz): pitch_x={ad5['pitch_x']['psd_drop_pct']}%, roll_y={ad5['roll_y']['psd_drop_pct']}%, horiz_xy={ad5['horiz_xy']['psd_drop_pct']}%")
            print(f"    deriv_sens={results[label][seq]['derivative_sensitivity']}")
        c = results[f"{label}_consistency_bw_minus_pg"]
        print(f"  BW-PG diff={c['diff_m']}, CI95={c['diff_ci95_m']}, 0_in_CI={c['zero_in_ci95']}")
    print("\n=== E1-v2 OPEN-LOOP CROSS-CHECK ===")
    for k, v in results["e1v2_open_loop_crosscheck"].items():
        print(f"  {k}: pitch_x={v['pitch_x']['psd_drop_pct']}%, roll_y={v['roll_y']['psd_drop_pct']}%, horiz_xy={v['horiz_xy_drop_pct']}%")


if __name__ == "__main__":
    main()
