#!/usr/bin/env python3
"""E5 Stage 2 (E5-A) Judge Script — strictly implements PRELOCK_E5.md E5-1 through E5-8.

Reads:
- /project/outputs/e3/C0/{Beltway1,ParkingGarage1}/rep{1..3}/
- /project/outputs/e3/CONE_m015/Beltway1/rep1/
- /project/outputs/e5/{MAP0,A_MAP,A_FULL,A_MAP_STEP,A_MAP_STEP_NOTR,C0_STEP,A_MAP_CONE}/

Writes:
- /project/outputs/e5/e5_A_verdict.json
- /project/outputs/e5/e5_A_verdict.json.sha256
"""
import argparse
import csv
import hashlib
import inspect
import json
import math
import pathlib
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
sys.path.insert(0, "/project/scripts/step1")
from eval_odyssey import load_gt_cal, load_gt_leveled, quat_xyzw_to_R
from metrics_step1 import load_eg, rpe_100m, dist_cum

REPO = pathlib.Path("/project")
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
E3_ROOT = REPO / "outputs/e3"
E5_ROOT = REPO / "outputs/e5"
CAL_FILE = REPO / "experiments/e5-insertion-hook/prelock/CAL_APPEND.md"
SIGMA_LIDAR = math.sqrt(0.001)  # 0.0316227766 m (LASER_POINT_COV)
SCAN_RATE_HZ = 10.0


def load_delta_r_cal(seq: str) -> np.ndarray:
    dR, _ = load_gt_cal("odyssey", seq=seq)
    return dR


def stats_list(vals):
    a = np.asarray(vals, dtype=np.float64)
    return {
        "n": int(len(a)),
        "mean": float(np.mean(a)) if len(a) else None,
        "std": float(np.std(a, ddof=1)) if len(a) > 1 else 0.0,
        "min": float(np.min(a)) if len(a) else None,
        "max": float(np.max(a)) if len(a) else None,
        "values": [float(x) for x in a],
    }


def degrade_threshold(c0_stats):
    m = c0_stats["mean"]
    s = c0_stats["std"]
    return max(1.05 * m, m + 3.0 * s)


def load_eval_and_official(run_dir: pathlib.Path, metrics_root: pathlib.Path = None):
    mdir = run_dir if metrics_root is None else (metrics_root / run_dir.relative_to(REPO / "outputs"))
    ev = json.loads((mdir / "eval.json").read_text())
    off = json.loads((mdir / "official_metrics.json").read_text())
    return ev, off


def compute_theta_true_series(seq: str, run_dir: pathlib.Path, gt_cache: dict, dR_cal: np.ndarray):
    """Compute oracle_gt theta_true (rad) and travel distance s (m) along trajectory.tum."""
    gt_t, gt_p, _, _, R_gt_lvl, _, _ = gt_cache[seq]
    tum = np.loadtxt(run_dir / "trajectory.tum")
    if tum.ndim == 1:
        tum = tum[None, :]
    ez = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    ts, th_x, th_y, gt_idx_list = [], [], [], []
    R_est_list = []
    p_est_list = []
    for row in tum:
        t = float(row[0])
        j = int(np.searchsorted(gt_t, t))
        cands = [k for k in (j - 1, j) if 0 <= k < len(gt_t)]
        best = min(cands, key=lambda k: abs(float(gt_t[k]) - t))
        if abs(float(gt_t[best]) - t) > 0.06:
            continue
        R_MI = quat_xyzw_to_R(row[4:8])
        u_M = R_MI @ dR_cal @ R_gt_lvl[best].T @ ez
        ts.append(t)
        th_x.append(float(u_M[1]))
        th_y.append(float(-u_M[0]))
        gt_idx_list.append(best)
        R_est_list.append(R_MI)
        p_est_list.append(row[1:4])
    ts = np.asarray(ts)
    th = np.column_stack([th_x, th_y])
    gt_idx = np.asarray(gt_idx_list, dtype=np.int64)
    gt_pts = gt_p[gt_idx]
    s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(gt_pts, axis=0), axis=1))]
    return {
        "t": ts,
        "theta_rad": th,
        "theta_deg": np.degrees(th),
        "theta_norm_deg": np.degrees(np.linalg.norm(th, axis=1)),
        "s_m": s,
        "gt_idx": gt_idx,
        "R_est": np.asarray(R_est_list),
        "p_est": np.asarray(p_est_list),
    }


def align_4dof_xy_rmse(p_est: np.ndarray, p_gt: np.ndarray) -> float:
    """4-DoF (yaw + translation) alignment minimizing XY RMSE, matching eval_odyssey."""
    pe = p_est[:, :2] - p_est[:, :2].mean(axis=0)
    pg = p_gt[:, :2] - p_gt[:, :2].mean(axis=0)
    H = pe.T @ pg
    U, _, Vt = np.linalg.svd(H)
    R2 = Vt.T @ U.T
    if np.linalg.det(R2) < 0:
        Vt[-1, :] *= -1
        R2 = Vt.T @ U.T
    aligned = pe @ R2.T
    diff = aligned - pg
    return float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))


def yaw_from_R(R: np.ndarray) -> float:
    return math.atan2(float(R[1, 0]), float(R[0, 0]))


def wrap_pi(a: float) -> float:
    return (a + math.pi) % (2.0 * math.pi) - math.pi


def eval_post_convergence_step(seq: str, run_dir: pathlib.Path, t_conv: float, gt_cache: dict, gt_cal: str = "odyssey", dR_cal: np.ndarray = None):
    """Evaluate 100m RPE, XY (4-DoF), and yaw_drift_end on segment t >= t_conv."""
    if "gt_cal" in inspect.signature(load_eg).parameters:
        E, G, t_assoc, _ = load_eg(seq, run_dir / "trajectory.tum", data_dir=DATA_DIR, gt_cal=gt_cal)
    else:
        E, G, t_assoc, _ = load_eg(seq, run_dir / "trajectory.tum", data_dir=DATA_DIR)
        if dR_cal is not None:
            D = np.eye(4, dtype=np.float64)
            D[:3, :3] = dR_cal
            D_inv = np.eye(4, dtype=np.float64)
            D_inv[:3, :3] = dR_cal.T
            E = np.einsum("ij,njk,kl->nil", D_inv, E, D)
    mask = t_assoc >= t_conv
    if mask.sum() < 10:
        return {"valid": False, "reason": "too_few_poses_after_conv", "n_poses": int(mask.sum())}
    E_sub = E[mask]
    G_sub = G[mask]
    d_sub = dist_cum(G_sub)
    if d_sub[-1] < 100.0:
        rpe_val = None
        n_segs = 0
    else:
        rpe_val, segs = rpe_100m(E_sub, G_sub, delta=100.0)
        n_segs = len(segs)

    # 4-DoF XY RMSE and yaw drift on post-convergence segment
    gt_t, gt_p, _, _, R_gt_lvl, _, _ = gt_cache[seq]
    tum = np.loadtxt(run_dir / "trajectory.tum")
    tum = tum[tum[:, 0] >= t_conv]
    pe, pg, yaws_e, yaws_g = [], [], [], []
    for row in tum:
        j = int(np.searchsorted(gt_t, row[0]))
        cands = [k for k in (j - 1, j) if 0 <= k < len(gt_t)]
        best = min(cands, key=lambda k: abs(float(gt_t[k]) - row[0]))
        if abs(float(gt_t[best]) - row[0]) > 0.02:
            continue
        pe.append(row[1:4])
        pg.append(gt_p[best])
        R_est = quat_xyzw_to_R(row[4:8])
        if dR_cal is not None:
            R_est = R_est @ dR_cal
        yaws_e.append(yaw_from_R(R_est))
        yaws_g.append(yaw_from_R(R_gt_lvl[best]))
    pe = np.asarray(pe)
    pg = np.asarray(pg)
    xy_rmse = align_4dof_xy_rmse(pe, pg)
    dyaw_0 = wrap_pi(yaws_e[0] - yaws_g[0])
    dyaw_end = wrap_pi(yaws_e[-1] - yaws_g[-1])
    yaw_drift_deg = abs(math.degrees(wrap_pi(dyaw_end - dyaw_0)))
    return {
        "valid": True,
        "n_poses": int(len(pe)),
        "dist_after_conv_m": round(float(d_sub[-1]), 2),
        "rpe_100m_m": round(float(rpe_val), 4) if rpe_val is not None else None,
        "rpe_100m_n_segs": int(n_segs),
        "yaw4dof_xy_rmse_m": round(xy_rmse, 4),
        "yaw_drift_end_deg": round(yaw_drift_deg, 4),
    }


def eval_e5_7_step(th_info: dict):
    """Step response convergence distance and overshoot per PRELOCK_E5.md."""
    th_deg = th_info["theta_deg"]
    th_norm = th_info["theta_norm_deg"]
    s = th_info["s_m"]
    t = th_info["t"]

    # First index k such that th_norm[j] < 0.3 for all j >= k
    below = th_norm < 0.3
    # Suffix all-true check
    suffix_ok = np.minimum.accumulate(below[::-1])[::-1]
    conv_indices = np.where(suffix_ok)[0]
    if len(conv_indices) > 0:
        k_conv = int(conv_indices[0])
        converged = True
        s_conv = float(s[k_conv])
        t_conv = float(t[k_conv])
    else:
        k_conv = None
        converged = False
        s_conv = None
        t_conv = None

    # Overshoot along initial error direction
    th0 = th_deg[0]
    th0_norm = float(np.linalg.norm(th0))
    if th0_norm > 1e-6:
        e0 = th0 / th0_norm
        proj = th_deg @ e0
        min_proj = float(np.min(proj))
        overshoot_pct = max(0.0, -min_proj) / th0_norm * 100.0
    else:
        overshoot_pct = 0.0

    return {
        "converged": converged,
        "s_conv_m": round(s_conv, 2) if s_conv is not None else None,
        "t_conv_s": round(t_conv, 3) if t_conv is not None else None,
        "k_conv": k_conv,
        "theta_init_deg": round(th0_norm, 3),
        "theta_end_deg": round(float(th_norm[-1]), 3),
        "theta_min_deg": round(float(np.min(th_norm)), 3),
        "overshoot_pct": round(overshoot_pct, 2),
        "total_dist_m": round(float(s[-1]), 2),
    }


def find_gt_stationary_segments(gt_t: np.ndarray, gt_p: np.ndarray, v_thresh=0.1, min_dur=5.0):
    dt = np.diff(gt_t)
    v = np.linalg.norm(np.diff(gt_p, axis=0), axis=1) / np.maximum(dt, 1e-6)
    stat = v < v_thresh
    segs = []
    i = 0
    while i < len(stat):
        if stat[i]:
            j = i
            while j < len(stat) and stat[j]:
                j += 1
            dur = float(gt_t[j] - gt_t[i])
            if dur >= min_dur:
                segs.append((float(gt_t[i]), float(gt_t[j]), dur))
            i = j
        else:
            i += 1
    return segs


def eval_e5_5_stationary(seq: str, run_dir: pathlib.Path, th_info: dict, gt_cache: dict):
    gt_t, gt_p, _, _, _, _, _ = gt_cache[seq]
    segs = find_gt_stationary_segments(gt_t, gt_p)
    ins_path = run_dir / "insert_log.csv"
    ins_t, ins_dnorm = [], []
    if ins_path.exists():
        with open(ins_path, "r") as f:
            for row in csv.DictReader(f):
                ins_t.append(float(row["lidar_end_time"]))
                ins_dnorm.append(math.hypot(float(row["delta_x"]), float(row["delta_y"])))
    ins_t = np.asarray(ins_t)
    ins_dnorm = np.asarray(ins_dnorm)

    seg_results = []
    max_dtheta = 0.0
    max_sum_delta_deg = 0.0
    for t0, t1, dur in segs:
        m_th = (th_info["t"] >= t0) & (th_info["t"] <= t1)
        if m_th.sum() >= 2:
            sub = th_info["theta_deg"][m_th]
            # Max change from segment start (vector norm in deg)
            dth_vec = float(np.max(np.linalg.norm(sub - sub[0], axis=1)))
            dth_norm_span = float(np.max(th_info["theta_norm_deg"][m_th]) - np.min(th_info["theta_norm_deg"][m_th]))
        else:
            dth_vec = 0.0
            dth_norm_span = 0.0
        if len(ins_t) > 0:
            m_in = (ins_t >= t0) & (ins_t <= t1)
            sum_delta_rad = float(np.sum(ins_dnorm[m_in]))
            n_nonzero = int(np.sum(ins_dnorm[m_in] > 0.0))
        else:
            sum_delta_rad = 0.0
            n_nonzero = 0
        sum_delta_deg = math.degrees(sum_delta_rad)
        max_dtheta = max(max_dtheta, dth_vec)
        max_sum_delta_deg = max(max_sum_delta_deg, sum_delta_deg)
        seg_results.append({
            "t_start": round(t0, 3),
            "t_end": round(t1, 3),
            "dur_s": round(dur, 2),
            "dtheta_vec_max_deg": round(dth_vec, 5),
            "dtheta_norm_span_deg": round(dth_norm_span, 5),
            "sum_delta_deg": round(sum_delta_deg, 6),
            "n_delta_nonzero": n_nonzero,
        })
    passed = (max_dtheta <= 0.01) and (max_sum_delta_deg == 0.0)
    return {
        "pass": passed,
        "max_dtheta_deg": round(max_dtheta, 5),
        "max_sum_delta_deg": round(max_sum_delta_deg, 6),
        "segments": seg_results,
    }


def compute_rot_spectrum_abs_power(run_dir: pathlib.Path):
    """Copied methodology from scripts/analysis/rot_update_spectrum.py, returning absolute band power."""
    rows = []
    with open(run_dir / "states.csv", "r") as f:
        r = csv.reader(f)
        hdr = next(r)
        for row in r:
            if len(row) > 109:
                try:
                    t = float(row[1])
                    rx, ry, rz = float(row[107]), float(row[108]), float(row[109])
                    if all(math.isfinite(v) for v in (t, rx, ry, rz)):
                        rows.append((t, rx, ry, rz))
                except ValueError:
                    continue
    arr = np.asarray(rows, dtype=np.float64)
    dt = float(np.median(np.diff(arr[:, 0])))
    w = np.hanning(len(arr))
    norm_factor = float(np.sum(w ** 2))  # Parseval length-invariant absolute power normalization
    f = np.fft.rfftfreq(len(arr), dt)
    b_low = (f >= 0.05) & (f <= 0.5)
    b_high = (f >= 1.5) & (f <= 3.0)
    out = {"n": int(len(arr)), "dt": round(dt, 5)}
    for j, name in enumerate(("roll", "pitch", "yaw")):
        x = np.degrees(arr[:, 1 + j])
        x = x - x.mean()
        F = (np.abs(np.fft.rfft(x * w)) ** 2) / norm_factor
        out[f"{name}_p_low"] = float(F[b_low].sum())
        out[f"{name}_p_high"] = float(F[b_high].sum())
    return out


def eval_e5_6_stability(run_dir: pathlib.Path, th_info: dict):
    spec = compute_rot_spectrum_abs_power(run_dir)
    th_deg = th_info["theta_deg"]
    jumps = np.linalg.norm(np.diff(th_deg, axis=0), axis=1)
    max_jump = float(np.max(jumps)) if len(jumps) else 0.0
    spec["max_tilt_jump_deg"] = round(max_jump, 4)
    return spec


def load_pcd_binary(pcd_path: pathlib.Path):
    """Fast pure-numpy binary PCD reader for PointXYZINormal (x,y,z,intensity,normal_x,...)."""
    with open(pcd_path, "rb") as f:
        hdr = {}
        while True:
            line = f.readline().decode("ascii", errors="ignore").strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            hdr[parts[0]] = parts[1:]
            if parts[0] == "DATA":
                break
        raw = f.read()
    fields = hdr["FIELDS"]
    sizes = [int(x) for x in hdr["SIZE"]]
    n_pts = int(hdr["POINTS"][0])
    stride = sum(sizes)
    assert all(s == 4 for s in sizes), f"Unexpected PCD field sizes: {sizes}"
    arr = np.frombuffer(raw, dtype=np.float32, count=n_pts * (stride // 4)).reshape(n_pts, stride // 4)
    ix = fields.index("x")
    iy = fields.index("y")
    iz = fields.index("z")
    inx = fields.index("normal_x")
    xyz = np.ascontiguousarray(arr[:, [ix, iy, iz]], dtype=np.float64)
    scan_idx = np.ascontiguousarray(arr[:, inx], dtype=np.float64)
    return xyz, scan_idx


def bimodality_test_1d(s: np.ndarray, sep_thresh: float):
    """Deterministic 1D 2-means + Ashman's D > 2.0 bimodality test.

    Algorithm (documented for E5-4):
      1. Initialize 2-means centers at p25 and p75 of signed plane residuals s.
      2. Iterate hard assignment + mean update up to 20 iterations (deterministic).
      3. Require both clusters to have >= 3 points and weight >= 0.15.
      4. Compute cluster means (mu1, mu2) and stds (sig1, sig2), separation |mu2 - mu1|,
         and Ashman's D = sqrt(2) * |mu2 - mu1| / sqrt(sig1^2 + sig2^2 + 1e-12).
      5. Classify as bimodal with peak separation > 3*sigma_lidar iff:
         |mu2 - mu1| > sep_thresh (3*sigma_lidar = 0.09487 m) AND Ashman's D > 2.0.
    """
    n = len(s)
    if n < 10:
        return False, 0.0, 0.0
    c1 = float(np.percentile(s, 25))
    c2 = float(np.percentile(s, 75))
    if abs(c2 - c1) < 1e-6:
        return False, 0.0, 0.0
    for _ in range(20):
        m1 = np.abs(s - c1) <= np.abs(s - c2)
        m2 = ~m1
        if m1.sum() < 3 or m2.sum() < 3:
            return False, 0.0, 0.0
        nc1 = float(s[m1].mean())
        nc2 = float(s[m2].mean())
        if abs(nc1 - c1) < 1e-7 and abs(nc2 - c2) < 1e-7:
            c1, c2 = nc1, nc2
            break
        c1, c2 = nc1, nc2
    m1 = np.abs(s - c1) <= np.abs(s - c2)
    m2 = ~m1
    n1, n2 = int(m1.sum()), int(m2.sum())
    if n1 < 3 or n2 < 3:
        return False, 0.0, 0.0
    w_min = min(n1, n2) / float(n)
    if w_min < 0.15:
        return False, abs(c2 - c1), 0.0
    sig1 = float(np.std(s[m1]))
    sig2 = float(np.std(s[m2]))
    sep = abs(c2 - c1)
    ashman_d = math.sqrt(2.0) * sep / math.sqrt(sig1 * sig1 + sig2 * sig2 + 1e-12)
    return (sep > sep_thresh and ashman_d > 2.0), sep, ashman_d


def eval_e5_4_map_quality(pcd_path: pathlib.Path, voxel_size=0.5, revisit_dt_s=30.0, k_nn=10):
    """Evaluate E5-4 map quality on revisited 0.5 m voxels (time gap > 30 s via normal_x)."""
    xyz, scan_idx = load_pcd_binary(pcd_path)
    n_pts = len(xyz)
    vox = np.floor(xyz / voxel_size).astype(np.int32)

    # Sort points by voxel key (lexicographic via structured 1D hash)
    # Shift voxel indices to non-negative for packed int64 key
    vmin = vox.min(axis=0)
    vrel = (vox - vmin).astype(np.int64)
    stride_y = int(vrel[:, 2].max()) + 2
    stride_x = (int(vrel[:, 1].max()) + 2) * stride_y
    keys = vrel[:, 0] * stride_x + vrel[:, 1] * stride_y + vrel[:, 2]

    order = np.argsort(keys, kind="mergesort")
    keys_s = keys[order]
    xyz_s = xyz[order]
    scan_s = scan_idx[order]

    uniq_keys, starts, counts = np.unique(keys_s, return_index=True, return_counts=True)
    # Map key -> (start, end)
    key_to_slice = {int(k): (int(st), int(st + c)) for k, st, c in zip(uniq_keys, starts, counts)}

    min_scan_gap = revisit_dt_s * SCAN_RATE_HZ  # 300 scans
    revisit_keys = []
    for k, st, c in zip(uniq_keys, starts, counts):
        if c >= 2:
            sc = scan_s[st:st + c]
            if (sc.max() - sc.min()) > min_scan_gap:
                revisit_keys.append((int(k), int(st), int(c)))

    if not revisit_keys:
        return {
            "n_points": n_pts,
            "n_voxels": int(len(uniq_keys)),
            "n_revisit_voxels": 0,
            "n_revisit_points": 0,
            "p2p_p50_m": None,
            "p2p_p95_m": None,
            "bimodal_tested_voxels": 0,
            "bimodal_voxels": 0,
            "bimodal_pct": 0.0,
        }

    # Precompute 27 neighbor key offsets
    nbr_offsets = []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                nbr_offsets.append(dx * stride_x + dy * stride_y + dz)

    abs_res_list = []
    bimodal_tested = 0
    bimodal_cnt = 0
    sep_thresh = 3.0 * SIGMA_LIDAR  # 0.094868 m
    n_revisit_pts = 0

    for k, st, c in revisit_keys:
        pts_v = xyz_s[st:st + c]
        n_revisit_pts += c

        # Gather 3x3x3 neighborhood points
        nbr_chunks = []
        for off in nbr_offsets:
            sl = key_to_slice.get(k + off)
            if sl is not None:
                nbr_chunks.append(xyz_s[sl[0]:sl[1]])
        pts_nbr = np.vstack(nbr_chunks)

        if len(pts_nbr) < k_nn + 1:
            # Expand to 5x5x5 if sparse
            nbr_chunks = []
            for dx in range(-2, 3):
                for dy in range(-2, 3):
                    for dz in range(-2, 3):
                        sl = key_to_slice.get(k + dx * stride_x + dy * stride_y + dz)
                        if sl is not None:
                            nbr_chunks.append(xyz_s[sl[0]:sl[1]])
            pts_nbr = np.vstack(nbr_chunks)

        if len(pts_nbr) >= k_nn + 1:
            # Pairwise squared distances: (c, M)
            diff = pts_v[:, None, :] - pts_nbr[None, :, :]
            d2 = np.sum(diff * diff, axis=2)
            # Exclude self (d2 == 0 -> take k_nn+1 smallest and drop index 0)
            nn_idx = np.argpartition(d2, k_nn, axis=1)[:, :k_nn + 1]
            # Sort the k_nn+1 neighbors to drop self accurately
            for i in range(c):
                idxs = nn_idx[i]
                sub_d2 = d2[i, idxs]
                ord_i = np.argsort(sub_d2)
                # Drop the closest point (self, d2==0)
                k_idxs = idxs[ord_i[1:k_nn + 1]]
                P = pts_nbr[k_idxs]
                mu = P.mean(axis=0)
                Q = P - mu
                cov = Q.T @ Q
                _, eigvecs = np.linalg.eigh(cov)
                normal = eigvecs[:, 0]
                r = abs(float(np.dot(pts_v[i] - mu, normal)))
                abs_res_list.append(r)

        # Bimodal test on voxel points (if >= 10 points in this revisited 0.5m voxel)
        if c >= 10:
            bimodal_tested += 1
            mu_v = pts_v.mean(axis=0)
            Qv = pts_v - mu_v
            _, evecs = np.linalg.eigh(Qv.T @ Qv)
            nv = evecs[:, 0]
            signed_r = Qv @ nv
            is_bi, _, _ = bimodality_test_1d(signed_r, sep_thresh)
            if is_bi:
                bimodal_cnt += 1

    abs_res = np.asarray(abs_res_list, dtype=np.float64)
    return {
        "n_points": int(n_pts),
        "n_voxels": int(len(uniq_keys)),
        "n_revisit_voxels": int(len(revisit_keys)),
        "n_revisit_points": int(n_revisit_pts),
        "p2p_p50_m": round(float(np.percentile(abs_res, 50)), 5) if len(abs_res) else None,
        "p2p_p95_m": round(float(np.percentile(abs_res, 95)), 5) if len(abs_res) else None,
        "bimodal_tested_voxels": int(bimodal_tested),
        "bimodal_voxels": int(bimodal_cnt),
        "bimodal_pct": round(100.0 * bimodal_cnt / bimodal_tested, 3) if bimodal_tested > 0 else 0.0,
    }


def summarize_insert_log(run_dir: pathlib.Path):
    p = run_dir / "insert_log.csv"
    if not p.exists():
        return None
    eta, reff, ds, k_tr, tr, dnorm, sh_med, sh_max = [], [], [], [], [], [], [], []
    with open(p, "r") as f:
        for row in csv.DictReader(f):
            eta.append(float(row["eta"]))
            reff.append(float(row["R_eff"]))
            ds.append(float(row["ds"]))
            k_tr.append(0.5 * (float(row["K_xx"]) + float(row["K_yy"])))
            tr.append(int(row["tr_clipped"]))
            dnorm.append(math.hypot(float(row["delta_x"]), float(row["delta_y"])))
            if "pt_ins_shift_med" in row:
                sh_med.append(float(row["pt_ins_shift_med"]))
                sh_max.append(float(row["pt_ins_shift_max"]))

    def pct(a):
        a = np.asarray(a, dtype=np.float64)
        return {
            "p25": round(float(np.percentile(a, 25)), 5),
            "p50": round(float(np.percentile(a, 50)), 5),
            "p75": round(float(np.percentile(a, 75)), 5),
            "p95": round(float(np.percentile(a, 95)), 5),
            "max": round(float(np.max(a)), 5),
        }

    return {
        "n_frames": len(eta),
        "eta": pct(eta),
        "R_eff_m": pct(reff),
        "ds_m": pct(ds),
        "K_mean_diag": pct(k_tr),
        "tr_clipped_pct": round(100.0 * sum(tr) / max(len(tr), 1), 2),
        "sum_delta_deg": round(math.degrees(sum(dnorm)), 3),
        "pt_ins_shift_med_m": pct(sh_med) if sh_med else None,
        "pt_ins_shift_max_m": pct(sh_max) if sh_max else None,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=pathlib.Path, default=E5_ROOT / "e5_A_verdict.json")
    ap.add_argument("--gt-cal", choices=["none", "odyssey"], default="odyssey")
    ap.add_argument("--metrics-root", type=pathlib.Path, default=None)
    args = ap.parse_args()

    dR_cal_by_seq = {s: load_gt_cal(args.gt_cal, seq=s)[0] for s in ("Beltway1", "ParkingGarage1")}
    dR_cal_oracle_by_seq = {
        s: (dR_cal_by_seq[s] if dR_cal_by_seq[s] is not None else load_delta_r_cal(s))
        for s in ("Beltway1", "ParkingGarage1")
    }
    gt_cache = {
        seq: load_gt_leveled(DATA_DIR / seq)
        for seq in ("Beltway1", "ParkingGarage1")
    }

    # 1. Load C0 baseline (outputs/e3/C0)
    c0_base = {}
    c0_spec = {}
    for seq in ("Beltway1", "ParkingGarage1"):
        reps_ev, reps_off, reps_sp = [], [], []
        for r in (1, 2, 3):
            rd = E3_ROOT / "C0" / seq / f"rep{r}"
            ev, off = load_eval_and_official(rd, args.metrics_root)
            reps_ev.append(ev)
            reps_off.append(off)
            reps_sp.append(compute_rot_spectrum_abs_power(rd))
        c0_base[seq] = {
            "tilt_drift_end_deg": stats_list([e["tilt_drift_end_deg"] for e in reps_ev]),
            "tilt_drift_rms_deg": stats_list([e["tilt_drift_rms_deg"] for e in reps_ev]),
            "yaw4dof_z_rmse_m": stats_list([e["yaw4dof_z_rmse_m"] for e in reps_ev]),
            "rpe_100m_m": stats_list([o["rpe_100m_m"] for o in reps_off]),
            "yaw4dof_xy_rmse_m": stats_list([e["yaw4dof_xy_rmse_m"] for e in reps_ev]),
            "yaw_drift_end_deg": stats_list([abs(e["yaw_drift_end_deg"]) for e in reps_ev]),
        }
        c0_spec[seq] = {
            "roll_p_low": float(np.mean([s["roll_p_low"] for s in reps_sp])),
            "pitch_p_low": float(np.mean([s["pitch_p_low"] for s in reps_sp])),
            "roll_p_high": float(np.mean([s["roll_p_high"] for s in reps_sp])),
            "pitch_p_high": float(np.mean([s["pitch_p_high"] for s in reps_sp])),
        }

    # 2. Load CONE_m015 baseline (outputs/e3/CONE_m015)
    cone_ev, _ = load_eval_and_official(E3_ROOT / "CONE_m015/Beltway1/rep1", args.metrics_root)
    cone_base = {
        "source": str(E3_ROOT / "CONE_m015/Beltway1/rep1/eval.json"),
        "tilt_drift_end_deg": float(cone_ev["tilt_drift_end_deg"]),
        "yaw4dof_z_rmse_m": float(cone_ev["yaw4dof_z_rmse_m"]),
    }

    # 3. Evaluate all Stage 2 configs
    cfg_seqs = {
        "MAP0": ["Beltway1", "ParkingGarage1"],
        "A_MAP": ["Beltway1", "ParkingGarage1"],
        "A_FULL": ["Beltway1", "ParkingGarage1"],
        "A_MAP_STEP": ["Beltway1"],
        "A_MAP_STEP_NOTR": ["Beltway1"],
        "C0_STEP": ["Beltway1"],
        "A_MAP_CONE": ["Beltway1"],
    }

    runs = {}
    for cfg, seqs in cfg_seqs.items():
        runs[cfg] = {}
        for seq in seqs:
            rep_data = []
            for r in (1, 2, 3):
                rd = E5_ROOT / cfg / seq / f"rep{r}"
                print(f"[JUDGE] Processing {cfg}/{seq}/rep{r} ...", flush=True)
                ev, off = load_eval_and_official(rd, args.metrics_root)
                th_info = compute_theta_true_series(seq, rd, gt_cache, dR_cal_oracle_by_seq[seq])
                e5_4 = eval_e5_4_map_quality(rd / "map.pcd")
                e5_5 = eval_e5_5_stationary(seq, rd, th_info, gt_cache)
                e5_6 = eval_e5_6_stability(rd, th_info)
                ins_diag = summarize_insert_log(rd)
                step_info = None
                post_conv = None
                if cfg in ("A_MAP_STEP", "A_MAP_STEP_NOTR", "C0_STEP"):
                    step_info = eval_e5_7_step(th_info)
                    if step_info["converged"]:
                        post_conv = eval_post_convergence_step(seq, rd, step_info["t_conv_s"], gt_cache, gt_cal=args.gt_cal, dR_cal=dR_cal_by_seq[seq])
                rep_data.append({
                    "rep": r,
                    "run_dir": str(rd),
                    "metrics": {
                        "tilt_drift_end_deg": float(ev["tilt_drift_end_deg"]),
                        "tilt_drift_rms_deg": float(ev["tilt_drift_rms_deg"]),
                        "yaw4dof_z_rmse_m": float(ev["yaw4dof_z_rmse_m"]),
                        "rpe_100m_m": float(off["rpe_100m_m"]),
                        "yaw4dof_xy_rmse_m": float(ev["yaw4dof_xy_rmse_m"]),
                        "yaw_drift_end_deg": abs(float(ev["yaw_drift_end_deg"])),
                    },
                    "e5_4_map": e5_4,
                    "e5_5_stationary": e5_5,
                    "e5_6_stability": e5_6,
                    "e5_7_step": step_info,
                    "post_conv_e5_3": post_conv,
                    "insert_diag": ins_diag,
                })
            # Aggregate summary across 3 reps
            agg = {
                "metrics": {
                    k: stats_list([d["metrics"][k] for d in rep_data])
                    for k in rep_data[0]["metrics"]
                },
                "e5_4_p2p_p95_m": stats_list([d["e5_4_map"]["p2p_p95_m"] for d in rep_data if d["e5_4_map"]["p2p_p95_m"] is not None]),
                "e5_4_bimodal_pct": stats_list([d["e5_4_map"]["bimodal_pct"] for d in rep_data]),
                "reps": rep_data,
            }
            runs[cfg][seq] = agg

    # 4. Compute E5-1 through E5-8 verdicts strictly per PRELOCK_E5.md
    verdicts = {}

    # E5-1: A_FULL Beltway1 tilt_drift_rms drop >= 2x vs C0
    c0_b1_trms = c0_base["Beltway1"]["tilt_drift_rms_deg"]["mean"]
    af_b1_trms = runs["A_FULL"]["Beltway1"]["metrics"]["tilt_drift_rms_deg"]["mean"]
    e5_1_ratio = c0_b1_trms / af_b1_trms if af_b1_trms > 0 else float("inf")
    verdicts["E5-1"] = {
        "status": "PASS" if e5_1_ratio >= 2.0 else "FAIL",
        "c0_tilt_drift_rms_deg": round(c0_b1_trms, 4),
        "a_full_tilt_drift_rms_deg": round(af_b1_trms, 4),
        "reduction_factor": round(e5_1_ratio, 3),
        "criterion": "reduction_factor >= 2.0",
    }

    # E5-2: A_MAP Beltway1 tilt_drift_rms & Z (4-DoF) vs C0
    c0_b1_z = c0_base["Beltway1"]["yaw4dof_z_rmse_m"]["mean"]
    am_b1_trms = runs["A_MAP"]["Beltway1"]["metrics"]["tilt_drift_rms_deg"]["mean"]
    am_b1_z = runs["A_MAP"]["Beltway1"]["metrics"]["yaw4dof_z_rmse_m"]["mean"]
    r_trms = c0_b1_trms / am_b1_trms if am_b1_trms > 0 else float("inf")
    r_z = c0_b1_z / am_b1_z if am_b1_z > 0 else float("inf")
    if r_trms >= 5.0 and r_z >= 5.0:
        e5_2_status = "SUPPORT"
    elif r_trms >= 2.0 and r_z >= 2.0:
        e5_2_status = "PARTIAL"
    else:
        e5_2_status = "FAIL"
    verdicts["E5-2"] = {
        "status": e5_2_status,
        "c0_tilt_drift_rms_deg": round(c0_b1_trms, 4),
        "a_map_tilt_drift_rms_deg": round(am_b1_trms, 4),
        "tilt_reduction_factor": round(r_trms, 3),
        "c0_z_4dof_m": round(c0_b1_z, 4),
        "a_map_z_4dof_m": round(am_b1_z, 4),
        "z_reduction_factor": round(r_z, 3),
        "criterion": ">=5x SUPPORT, >=2x PARTIAL, else FAIL",
    }

    # E5-3: No degradation in RPE, XY (4-DoF), and Beltway1 yaw_drift_end for all A_*
    e5_3_details = {}
    e5_3_all_pass = True
    for cfg in ("A_MAP", "A_FULL", "A_MAP_STEP", "A_MAP_STEP_NOTR", "A_MAP_CONE"):
        e5_3_details[cfg] = {}
        for seq in cfg_seqs[cfg]:
            c0_rpe_th = degrade_threshold(c0_base[seq]["rpe_100m_m"])
            c0_xy_th = degrade_threshold(c0_base[seq]["yaw4dof_xy_rmse_m"])
            c0_yaw_th = degrade_threshold(c0_base[seq]["yaw_drift_end_deg"]) if seq == "Beltway1" else None

            if cfg in ("A_MAP_STEP", "A_MAP_STEP_NOTR"):
                # Evaluate on post-convergence segment
                pcs = [d["post_conv_e5_3"] for d in runs[cfg][seq]["reps"]]
                rpes = [p["rpe_100m_m"] for p in pcs if p and p.get("valid") and p.get("rpe_100m_m") is not None]
                xys = [p["yaw4dof_xy_rmse_m"] for p in pcs if p and p.get("valid")]
                yaws = [p["yaw_drift_end_deg"] for p in pcs if p and p.get("valid")]
                rpe_m = float(np.mean(rpes)) if rpes else None
                xy_m = float(np.mean(xys)) if xys else None
                yaw_m = float(np.mean(yaws)) if yaws else None
            else:
                rpe_m = runs[cfg][seq]["metrics"]["rpe_100m_m"]["mean"]
                xy_m = runs[cfg][seq]["metrics"]["yaw4dof_xy_rmse_m"]["mean"]
                yaw_m = runs[cfg][seq]["metrics"]["yaw_drift_end_deg"]["mean"] if seq == "Beltway1" else None

            rpe_ok = (rpe_m is not None) and (rpe_m <= c0_rpe_th)
            xy_ok = (xy_m is not None) and (xy_m <= c0_xy_th)
            yaw_ok = True if seq != "Beltway1" else ((yaw_m is not None) and (yaw_m <= c0_yaw_th))
            ok = rpe_ok and xy_ok and yaw_ok
            if not ok:
                e5_3_all_pass = False
            e5_3_details[cfg][seq] = {
                "pass": ok,
                "rpe_100m_m": round(rpe_m, 4) if rpe_m is not None else None,
                "rpe_thresh": round(c0_rpe_th, 4),
                "rpe_ok": rpe_ok,
                "xy_4dof_m": round(xy_m, 4) if xy_m is not None else None,
                "xy_thresh": round(c0_xy_th, 4),
                "xy_ok": xy_ok,
                "yaw_drift_end_deg": round(yaw_m, 4) if yaw_m is not None else None,
                "yaw_thresh": round(c0_yaw_th, 4) if c0_yaw_th is not None else None,
                "yaw_ok": yaw_ok,
            }
    verdicts["E5-3"] = {"status": "PASS" if e5_3_all_pass else "FAIL", "details": e5_3_details}

    # E5-4: Map quality vs MAP0
    e5_4_details = {}
    e5_4_all_pass = True
    for cfg in ("A_MAP", "A_FULL", "A_MAP_STEP", "A_MAP_STEP_NOTR", "C0_STEP", "A_MAP_CONE"):
        e5_4_details[cfg] = {}
        for seq in cfg_seqs[cfg]:
            base_p95 = runs["MAP0"][seq]["e5_4_p2p_p95_m"]["mean"]
            base_bi = runs["MAP0"][seq]["e5_4_bimodal_pct"]["mean"]
            cfg_p95 = runs[cfg][seq]["e5_4_p2p_p95_m"]["mean"]
            cfg_bi = runs[cfg][seq]["e5_4_bimodal_pct"]["mean"]
            p95_ratio = cfg_p95 / base_p95 if (base_p95 and cfg_p95 is not None) else None
            bi_diff = (cfg_bi - base_bi) if (base_bi is not None and cfg_bi is not None) else None
            p95_ok = (p95_ratio is not None) and (p95_ratio <= 1.10)
            bi_ok = True if seq != "ParkingGarage1" else (bi_diff is not None and bi_diff <= 1.0)
            ok = p95_ok and bi_ok
            if cfg != "C0_STEP" and not ok:
                e5_4_all_pass = False
            e5_4_details[cfg][seq] = {
                "pass": ok,
                "p2p_p95_m": round(cfg_p95, 5) if cfg_p95 is not None else None,
                "map0_p2p_p95_m": round(base_p95, 5) if base_p95 is not None else None,
                "p95_ratio": round(p95_ratio, 4) if p95_ratio is not None else None,
                "p95_ok": p95_ok,
                "bimodal_pct": round(cfg_bi, 3),
                "map0_bimodal_pct": round(base_bi, 3),
                "bimodal_diff_pp": round(bi_diff, 3),
                "bimodal_ok": bi_ok,
            }
    verdicts["E5-4"] = {
        "status": "PASS" if e5_4_all_pass else "FAIL",
        "bimodal_algorithm": "1D 2-means (init p25/p75) on signed voxel plane residuals (n>=10); bimodal iff |mu2-mu1| > 3*sigma_lidar (0.09487m) AND min(w1,w2)>=0.15 AND Ashman D > 2.0",
        "details": e5_4_details,
    }

    # E5-5: Stationary segments
    e5_5_details = {}
    e5_5_all_pass = True
    for cfg in ("A_MAP", "A_FULL", "A_MAP_STEP", "A_MAP_STEP_NOTR", "A_MAP_CONE"):
        e5_5_details[cfg] = {}
        for seq in cfg_seqs[cfg]:
            reps_s = [d["e5_5_stationary"] for d in runs[cfg][seq]["reps"]]
            max_dth = max(s["max_dtheta_deg"] for s in reps_s)
            max_sdel = max(s["max_sum_delta_deg"] for s in reps_s)
            ok = all(s["pass"] for s in reps_s)
            if not ok:
                e5_5_all_pass = False
            e5_5_details[cfg][seq] = {
                "pass": ok,
                "max_dtheta_deg": round(max_dth, 5),
                "max_sum_delta_deg": round(max_sdel, 6),
            }
    verdicts["E5-5"] = {"status": "PASS" if e5_5_all_pass else "FAIL", "details": e5_5_details}

    # E5-6: Closed-loop stability
    e5_6_details = {}
    e5_6_all_pass = True
    for cfg in ("A_MAP", "A_FULL", "A_MAP_STEP", "A_MAP_STEP_NOTR", "A_MAP_CONE"):
        e5_6_details[cfg] = {}
        for seq in cfg_seqs[cfg]:
            reps_st = [d["e5_6_stability"] for d in runs[cfg][seq]["reps"]]
            r_low = float(np.mean([s["roll_p_low"] for s in reps_st])) / c0_spec[seq]["roll_p_low"]
            p_low = float(np.mean([s["pitch_p_low"] for s in reps_st])) / c0_spec[seq]["pitch_p_low"]
            r_high = float(np.mean([s["roll_p_high"] for s in reps_st])) / c0_spec[seq]["roll_p_high"]
            p_high = float(np.mean([s["pitch_p_high"] for s in reps_st])) / c0_spec[seq]["pitch_p_high"]
            max_j = max(s["max_tilt_jump_deg"] for s in reps_st)
            low_ok = (r_low <= 1.5) and (p_low <= 1.5)
            high_ok = (r_high <= 1.2) and (p_high <= 1.2)
            jump_ok = max_j <= 1.0
            ok = low_ok and high_ok and jump_ok
            if not ok:
                e5_6_all_pass = False
            e5_6_details[cfg][seq] = {
                "pass": ok,
                "roll_low_ratio": round(r_low, 4),
                "pitch_low_ratio": round(p_low, 4),
                "roll_high_ratio": round(r_high, 4),
                "pitch_high_ratio": round(p_high, 4),
                "max_tilt_jump_deg": round(max_j, 4),
                "low_ok": low_ok,
                "high_ok": high_ok,
                "jump_ok": jump_ok,
            }
    verdicts["E5-6"] = {"status": "PASS" if e5_6_all_pass else "FAIL", "details": e5_6_details}

    # E5-7: Step response
    def judge_step(cfg_name, pred_lo, pred_hi):
        reps_st = [d["e5_7_step"] for d in runs[cfg_name]["Beltway1"]["reps"]]
        s_convs = [s["s_conv_m"] for s in reps_st if s["converged"]]
        ovs = [s["overshoot_pct"] for s in reps_st]
        if len(s_convs) == len(reps_st):
            s_mean = float(np.mean(s_convs))
            ov_max = float(np.max(ovs))
            if pred_lo <= s_mean <= pred_hi and ov_max < 50.0:
                st = "SUPPORT"
            elif (0.5 * pred_lo <= s_mean <= 2.0 * pred_hi) and ov_max < 50.0:
                st = "PARTIAL"
            else:
                st = "FAIL"
        else:
            s_mean = float(np.mean(s_convs)) if s_convs else None
            ov_max = float(np.max(ovs))
            st = "FAIL"
        return {
            "status": st,
            "pred_interval_m": [pred_lo, pred_hi],
            "n_converged": len(s_convs),
            "s_conv_mean_m": round(s_mean, 2) if s_mean is not None else None,
            "s_conv_reps_m": [s["s_conv_m"] for s in reps_st],
            "overshoot_max_pct": round(ov_max, 2),
            "theta_end_reps_deg": [s["theta_end_deg"] for s in reps_st],
        }

    verdicts["E5-7"] = {
        "A_MAP_STEP": judge_step("A_MAP_STEP", 265.0, 1500.0),
        "A_MAP_STEP_NOTR": judge_step("A_MAP_STEP_NOTR", 45.0, 350.0),
        "C0_STEP_control": {
            "n_converged": sum(1 for d in runs["C0_STEP"]["Beltway1"]["reps"] if d["e5_7_step"]["converged"]),
            "theta_init_reps_deg": [d["e5_7_step"]["theta_init_deg"] for d in runs["C0_STEP"]["Beltway1"]["reps"]],
            "theta_end_reps_deg": [d["e5_7_step"]["theta_end_deg"] for d in runs["C0_STEP"]["Beltway1"]["reps"]],
        },
    }

    # E5-8: A_MAP_CONE vs CONE_m015
    ac_tend = runs["A_MAP_CONE"]["Beltway1"]["metrics"]["tilt_drift_end_deg"]["mean"]
    ac_z = runs["A_MAP_CONE"]["Beltway1"]["metrics"]["yaw4dof_z_rmse_m"]["mean"]
    r_cone_t = cone_base["tilt_drift_end_deg"] / ac_tend if ac_tend > 0 else float("inf")
    r_cone_z = cone_base["yaw4dof_z_rmse_m"] / ac_z if ac_z > 0 else float("inf")
    if r_cone_t >= 3.0 and r_cone_z >= 3.0:
        e5_8_st = "SUPPORT"
    elif r_cone_t >= 1.5 and r_cone_z >= 1.5:
        e5_8_st = "PARTIAL"
    else:
        e5_8_st = "FAIL"
    verdicts["E5-8"] = {
        "status": e5_8_st,
        "cone_m015_tilt_end_deg": cone_base["tilt_drift_end_deg"],
        "a_map_cone_tilt_end_deg": round(ac_tend, 4),
        "tilt_reduction_factor": round(r_cone_t, 3),
        "cone_m015_z_4dof_m": cone_base["yaw4dof_z_rmse_m"],
        "a_map_cone_z_4dof_m": round(ac_z, 4),
        "z_reduction_factor": round(r_cone_z, 3),
        "criterion": ">=3x SUPPORT, >=1.5x PARTIAL, else FAIL",
    }

    out_obj = {
        "host": "9950x",
        "protocol": "PRELOCK_E5.md (Stage 2: E5-A oracle_gt diagnostics; E4 FAIL so B_MAP/B_FULL not run)",
        "c0_baseline": c0_base,
        "c0_spectrum_baseline": c0_spec,
        "cone_m015_baseline": cone_base,
        "verdicts": verdicts,
        "runs": runs,
    }
    text = json.dumps(out_obj, indent=2) + "\n"
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(text)
    h = hashlib.sha256(text.encode("utf-8")).hexdigest()
    (args.out.parent / (args.out.name + ".sha256")).write_text(f"{h}  {args.out.name}\n")
    print(f"[DONE] Wrote {args.out} (sha256={h})")
    print(json.dumps(verdicts, indent=2))


if __name__ == "__main__":
    main()
