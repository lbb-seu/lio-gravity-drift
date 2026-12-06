#!/usr/bin/env python3
"""Segment-by-segment 100 m RPE decomposition for E5-A (read-only on existing outputs).

Replicates exact official_metrics_ref.py / metrics_step1.py 100 m RPE logic,
decomposes each segment translational error into gravity-leveled horizontal and
vertical components, aggregates insert_log.csv sum(||delta||) and theta_true
changes (per e5_judge.py), computes Spearman correlation of (RPE - C0) vs
sum(||delta||), and compares RPE after removing the first 300 m.
"""
import ast
import csv
import json
import math
import pathlib
import re
import numpy as np

REPO = pathlib.Path("/project")
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
CAL_FILE = REPO / "experiments/e5-insertion-hook/prelock/CAL_APPEND.md"
OUT_JSON = REPO / "outputs/e5/e5_A_rpe_segments.json"

CONFIGS = [
    ("C0", REPO / "outputs/e3/C0"),
    ("MAP0", REPO / "outputs/e5/MAP0"),
    ("A_MAP", REPO / "outputs/e5/A_MAP"),
    ("A_FULL", REPO / "outputs/e5/A_FULL"),
    ("A_MAP_STEP_NOTR", REPO / "outputs/e5/A_MAP_STEP_NOTR"),
]
SEQS = ["Beltway1", "ParkingGarage1"]
REPS = [1, 2, 3]


def q2R(q: np.ndarray) -> np.ndarray:
    x, y, z, w = q / np.linalg.norm(q)
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ], dtype=np.float64)


def align_vec_to_z(v: np.ndarray) -> np.ndarray:
    u = v / np.linalg.norm(v)
    z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    c = float(np.clip(np.dot(u, z), -1.0, 1.0))
    if c > 1.0 - 1e-12:
        return np.eye(3, dtype=np.float64)
    axis = np.cross(u, z)
    s = np.linalg.norm(axis)
    axis /= s
    K = np.array([
        [0.0, -axis[2], axis[1]],
        [axis[2], 0.0, -axis[0]],
        [-axis[1], axis[0], 0.0],
    ], dtype=np.float64)
    return np.eye(3, dtype=np.float64) + K * s + (K @ K) * (1.0 - c)


def load_delta_r_cal(cal_path: pathlib.Path = CAL_FILE) -> np.ndarray:
    text = cal_path.read_text()
    for blk in re.findall(r"```[^\n]*\n(.*?)```", text, flags=re.S):
        s = blk.strip()
        if s.startswith("[["):
            mat = np.array(ast.literal_eval(s), dtype=np.float64)
            if mat.shape == (3, 3):
                return mat
    raise ValueError(f"Delta R_cal not found in {cal_path}")


def load_gt_seq(seq: str):
    seq_dir = DATA_DIR / seq
    lt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    P = np.loadtxt(seq_dir / "refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
    n = min(len(lt), len(P))
    lt = lt[:n]
    P = P[:n]
    R_gt = P[:, :, :3]
    p_gt = P[:, :, 3]

    g_file = seq_dir / "refsys/gravity_up.txt"
    if g_file.exists():
        g_world_gt = np.loadtxt(g_file).reshape(3)
    else:
        ref_imu = np.loadtxt(seq_dir / "refsys/imu.txt")
        ref_t = ref_imu[:, 0] * 1e-9
        ref_acc = ref_imu[:, 14:17]
        v_gt = np.gradient(p_gt, lt, axis=0)
        a_gt = np.gradient(v_gt, lt, axis=0)
        idx = np.clip(np.searchsorted(ref_t, lt), 0, len(ref_t) - 1)
        g_world_gt = (np.einsum("nij,nj->ni", R_gt, ref_acc[idx]) - a_gt).mean(0)
    R_level_gt = align_vec_to_z(g_world_gt)
    R_gt_lvl = np.einsum("ij,njk->nik", R_level_gt, R_gt)
    return lt, P, R_level_gt, R_gt_lvl


def load_eg_official(lt: np.ndarray, P: np.ndarray, R_level_gt: np.ndarray, tum_file: pathlib.Path):
    n = len(lt)
    T = np.loadtxt(tum_file)
    if T.ndim == 1:
        T = T[None, :]
    idx = np.clip(np.searchsorted(lt, T[:, 0]), 1, n - 1)
    idx = np.where(np.abs(lt[idx - 1] - T[:, 0]) < np.abs(lt[idx] - T[:, 0]), idx - 1, idx)
    ok = np.abs(lt[idx] - T[:, 0]) < 0.02
    T = T[ok]
    idx = idx[ok]

    def H(R, p):
        M = np.eye(4, dtype=np.float64)
        M[:3, :3] = R
        M[:3, 3] = p
        return M

    R_est_raw = np.array([q2R(t[4:8]) for t in T])
    E = np.array([H(R_est_raw[k], T[k, 1:4]) for k in range(len(T))])
    G = np.array([H(P[i, :, :3], P[i, :, 3]) for i in idx])
    R_g0_lvl = R_level_gt @ G[0, :3, :3]
    E = np.linalg.inv(E[0]) @ E
    G = np.linalg.inv(G[0]) @ G
    return E, G, lt[idx], idx, R_g0_lvl, R_est_raw


def load_insert_log(run_dir: pathlib.Path):
    p = run_dir / "insert_log.csv"
    if not p.exists():
        return None
    ts, dnorm = [], []
    with open(p, "r") as f:
        for row in csv.DictReader(f):
            ts.append(float(row["lidar_end_time"]))
            dnorm.append(math.hypot(float(row["delta_x"]), float(row["delta_y"])))
    return np.asarray(ts, dtype=np.float64), np.asarray(dnorm, dtype=np.float64)


def compute_theta_true_at(R_MI: np.ndarray, dR_cal: np.ndarray, R_gt_lvl_k: np.ndarray) -> np.ndarray:
    ez = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    u_M = R_MI @ dR_cal @ R_gt_lvl_k.T @ ez
    return np.array([float(u_M[1]), float(-u_M[0])], dtype=np.float64)


def average_ranks(x: np.ndarray) -> np.ndarray:
    n = len(x)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and x[order[j]] == x[order[i]]:
            j += 1
        avg_r = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_r
        i = j
    return ranks


def spearman_corr(x: np.ndarray, y: np.ndarray):
    if len(x) < 3:
        return None
    rx = average_ranks(x)
    ry = average_ranks(y)
    rx_c = rx - rx.mean()
    ry_c = ry - ry.mean()
    denom = math.sqrt(float(np.sum(rx_c ** 2) * np.sum(ry_c ** 2)))
    if denom == 0.0:
        return None
    return float(np.sum(rx_c * ry_c) / denom)


def analyze_run(seq: str, gt_data, dR_cal: np.ndarray, run_dir: pathlib.Path):
    lt, P, R_level_gt, R_gt_lvl = gt_data
    tum_file = run_dir / "trajectory.tum"
    if not tum_file.exists():
        return None
    E, G, t_assoc, gt_idx, R_g0_lvl, R_est_raw = load_eg_official(lt, P, R_level_gt, tum_file)
    ins = load_insert_log(run_dir)
    off_file = run_dir / "official_metrics.json"
    off_rpe = json.loads(off_file.read_text()).get("rpe_100m_m") if off_file.exists() else None

    d = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(G[:, :3, 3], axis=0), axis=1))]
    i = 0
    seg_id = 0
    segs = []
    while True:
        j = int(np.searchsorted(d, d[i] + 100.0))
        if j >= len(d):
            break
        dE = np.linalg.inv(E[i]) @ E[j]
        dG = np.linalg.inv(G[i]) @ G[j]
        err_vec = (np.linalg.inv(dG) @ dE)[:3, 3]
        e = float(np.linalg.norm(err_vec))

        # Horizontal / vertical split in true gravity-leveled ENU frame
        R_G_lvl_i = R_g0_lvl @ G[i, :3, :3]
        dt_lvl = R_G_lvl_i @ (dE[:3, 3] - dG[:3, 3])
        e_horiz = float(np.hypot(dt_lvl[0], dt_lvl[1]))
        e_vert_signed = float(dt_lvl[2])
        e_vert = abs(e_vert_signed)

        t0, t1 = float(t_assoc[i]), float(t_assoc[j])
        if ins is not None:
            ins_t, ins_d = ins
            mask = (ins_t >= t0) & (ins_t < t1)
            sum_delta_rad = float(np.sum(ins_d[mask]))
            n_ins_frames = int(np.sum(mask))
        else:
            sum_delta_rad = 0.0
            n_ins_frames = 0

        th0 = compute_theta_true_at(R_est_raw[i], dR_cal, R_gt_lvl[gt_idx[i]])
        th1 = compute_theta_true_at(R_est_raw[j], dR_cal, R_gt_lvl[gt_idx[j]])
        th0_deg = float(np.degrees(np.linalg.norm(th0)))
        th1_deg = float(np.degrees(np.linalg.norm(th1)))
        dth_vec_deg = float(np.degrees(np.linalg.norm(th1 - th0)))
        dth_norm_deg = th1_deg - th0_deg

        segs.append({
            "seg_id": seg_id,
            "s_start_m": round(float(d[i]), 3),
            "s_end_m": round(float(d[j]), 3),
            "t_start": round(t0, 4),
            "t_end": round(t1, 4),
            "rpe_m": round(e, 6),
            "horiz_m": round(e_horiz, 6),
            "vert_m": round(e_vert, 6),
            "vert_signed_m": round(e_vert_signed, 6),
            "sum_delta_deg": round(math.degrees(sum_delta_rad), 6),
            "n_ins_frames": n_ins_frames,
            "theta_true_start_deg": round(th0_deg, 4),
            "theta_true_end_deg": round(th1_deg, 4),
            "dtheta_vec_deg": round(dth_vec_deg, 4),
            "dtheta_norm_deg": round(dth_norm_deg, 4),
        })
        seg_id += 1
        i = j

    errs = np.array([s["rpe_m"] for s in segs], dtype=np.float64)
    rpe_all_rmse = float(np.sqrt(np.mean(errs ** 2))) if len(errs) else None
    pre300 = [s["rpe_m"] for s in segs if s["s_start_m"] < 300.0]
    post300 = [s["rpe_m"] for s in segs if s["s_start_m"] >= 300.0]
    return {
        "run_dir": str(run_dir),
        "n_segs": len(segs),
        "rpe_100m_rmse_m": round(rpe_all_rmse, 6) if rpe_all_rmse is not None else None,
        "official_rpe_100m_m": off_rpe,
        "rpe_lt300m_rmse_m": round(float(np.sqrt(np.mean(np.square(pre300)))), 6) if pre300 else None,
        "rpe_ge300m_rmse_m": round(float(np.sqrt(np.mean(np.square(post300)))), 6) if post300 else None,
        "rpe_ge300m_seg_mean_m": round(float(np.mean(post300)), 6) if post300 else None,
        "segments": segs,
    }


def main():
    dR_cal = load_delta_r_cal()
    out = {
        "host": "9950x",
        "note": "100m RPE segment decomposition matching official_metrics_ref.py / metrics_step1.py; theta_true matching e5_judge.py",
        "sequences": {},
    }

    for seq in SEQS:
        gt_data = load_gt_seq(seq)
        seq_out = {"configs": {}}
        c0_runs = []

        for cfg_name, cfg_root in CONFIGS:
            rep_results = {}
            for r in REPS:
                rd = cfg_root / seq / f"rep{r}"
                res = analyze_run(seq, gt_data, dR_cal, rd)
                if res is not None:
                    rep_results[f"rep{r}"] = res
            if not rep_results:
                continue

            if cfg_name == "C0":
                c0_runs = [rep_results[k] for k in sorted(rep_results)]

            n_segs_set = {v["n_segs"] for v in rep_results.values()}
            min_segs = min(n_segs_set)
            reps_list = [rep_results[k] for k in sorted(rep_results)]

            seg_means = []
            for k in range(min_segs):
                s_list = [rp["segments"][k] for rp in reps_list]
                row = {
                    "seg_id": k,
                    "s_start_m": round(float(np.mean([s["s_start_m"] for s in s_list])), 2),
                    "s_end_m": round(float(np.mean([s["s_end_m"] for s in s_list])), 2),
                    "rpe_m": round(float(np.mean([s["rpe_m"] for s in s_list])), 4),
                    "horiz_m": round(float(np.mean([s["horiz_m"] for s in s_list])), 4),
                    "vert_m": round(float(np.mean([s["vert_m"] for s in s_list])), 4),
                    "sum_delta_deg": round(float(np.mean([s["sum_delta_deg"] for s in s_list])), 4),
                    "theta_true_start_deg": round(float(np.mean([s["theta_true_start_deg"] for s in s_list])), 3),
                    "theta_true_end_deg": round(float(np.mean([s["theta_true_end_deg"] for s in s_list])), 3),
                    "dtheta_vec_deg": round(float(np.mean([s["dtheta_vec_deg"] for s in s_list])), 3),
                    "dtheta_norm_deg": round(float(np.mean([s["dtheta_norm_deg"] for s in s_list])), 3),
                }
                if c0_runs and k < len(c0_runs[0]["segments"]):
                    c0_rpe_k = float(np.mean([c0r["segments"][k]["rpe_m"] for c0r in c0_runs if k < len(c0r["segments"])]))
                    row["rpe_diff_vs_c0_m"] = round(row["rpe_m"] - c0_rpe_k, 4)
                seg_means.append(row)

            spearman_mean = None
            spearman_all_reps = None
            if c0_runs and cfg_name != "C0":
                diffs_m = np.array([s["rpe_diff_vs_c0_m"] for s in seg_means], dtype=np.float64)
                deltas_m = np.array([s["sum_delta_deg"] for s in seg_means], dtype=np.float64)
                spearman_mean = spearman_corr(diffs_m, deltas_m)

                all_diffs, all_deltas = [], []
                for idx_r, rp in enumerate(reps_list):
                    c0r = c0_runs[idx_r] if idx_r < len(c0_runs) else c0_runs[0]
                    m = min(len(rp["segments"]), len(c0r["segments"]))
                    for k in range(m):
                        all_diffs.append(rp["segments"][k]["rpe_m"] - c0r["segments"][k]["rpe_m"])
                        all_deltas.append(rp["segments"][k]["sum_delta_deg"])
                spearman_all_reps = spearman_corr(
                    np.asarray(all_diffs, dtype=np.float64),
                    np.asarray(all_deltas, dtype=np.float64),
                )

            rpe_all_vals = [rp["rpe_100m_rmse_m"] for rp in reps_list if rp["rpe_100m_rmse_m"] is not None]
            rpe_lt300_vals = [rp["rpe_lt300m_rmse_m"] for rp in reps_list if rp["rpe_lt300m_rmse_m"] is not None]
            rpe_ge300_vals = [rp["rpe_ge300m_rmse_m"] for rp in reps_list if rp["rpe_ge300m_rmse_m"] is not None]
            rpe_ge300_segmean_vals = [rp["rpe_ge300m_seg_mean_m"] for rp in reps_list if rp["rpe_ge300m_seg_mean_m"] is not None]

            seq_out["configs"][cfg_name] = {
                "n_reps": len(reps_list),
                "n_segs_per_rep": sorted(n_segs_set),
                "summary": {
                    "rpe_100m_rmse_mean_m": round(float(np.mean(rpe_all_vals)), 4),
                    "rpe_lt300m_rmse_mean_m": round(float(np.mean(rpe_lt300_vals)), 4) if rpe_lt300_vals else None,
                    "rpe_ge300m_rmse_mean_m": round(float(np.mean(rpe_ge300_vals)), 4) if rpe_ge300_vals else None,
                    "rpe_ge300m_seg_mean_m": round(float(np.mean(rpe_ge300_segmean_vals)), 4) if rpe_ge300_segmean_vals else None,
                    "spearman_rpe_diff_vs_sum_delta_seg_mean": round(spearman_mean, 4) if spearman_mean is not None else None,
                    "spearman_rpe_diff_vs_sum_delta_all_reps": round(spearman_all_reps, 4) if spearman_all_reps is not None else None,
                },
                "segment_means": seg_means,
                "reps": rep_results,
            }

        out["sequences"][seq] = seq_out

    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}")


if __name__ == "__main__":
    main()
