#!/usr/bin/env python3
"""100 m RPE decomposition with optional extrinsic calibration --cal (R_est_G = R_est_L @ dR_cal).

Copied and adapted from /project/wt_e5/scripts/e5/analyze_rpe_cal.py (original left untouched).
Accepts arbitrary run directories (restricted to Beltway1 and ParkingGarage1) or --step1-root.
Outputs step1.json and step1_by_config.csv with raw and cal metrics, parity checks, and Z from eval.json.
"""
import argparse
import ast
import concurrent.futures
import csv
import hashlib
import json
import math
import os
import pathlib
import re
import numpy as np

REPO = pathlib.Path("/project")
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
CAL_FILE = REPO / "experiments/e5-insertion-hook/prelock/CAL_APPEND.md"
DEFAULT_OUT_DIR = REPO / "outputs/eval_fix/rpe_only"

SEQS = ["Beltway1", "ParkingGarage1"]
GT_STEP_FRAME_BELTWAY1 = 438

_WORKER_GT = None
_WORKER_DR_CAL = None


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


def _H(R: np.ndarray, p: np.ndarray) -> np.ndarray:
    M = np.eye(4, dtype=np.float64)
    M[:3, :3] = R
    M[:3, 3] = p
    return M


def load_eg_official(lt: np.ndarray, P: np.ndarray, R_level_gt: np.ndarray, tum_file: pathlib.Path,
                     dR_cal: np.ndarray = None, apply_cal: bool = False):
    n = len(lt)
    T = np.loadtxt(tum_file)
    if T.ndim == 1:
        T = T[None, :]
    idx = np.clip(np.searchsorted(lt, T[:, 0]), 1, n - 1)
    idx = np.where(np.abs(lt[idx - 1] - T[:, 0]) < np.abs(lt[idx] - T[:, 0]), idx - 1, idx)
    ok = np.abs(lt[idx] - T[:, 0]) < 0.02
    T = T[ok]
    idx = idx[ok]
    if len(T) == 0:
        raise ValueError(f"No timestamps matched within 0.02s in {tum_file}")

    R_est_raw = np.array([q2R(t[4:8]) for t in T])
    R_est_eval = np.einsum("nij,jk->nik", R_est_raw, dR_cal) if (apply_cal and dR_cal is not None) else R_est_raw
    E = np.array([_H(R_est_eval[k], T[k, 1:4]) for k in range(len(T))])
    G = np.array([_H(P[i, :, :3], P[i, :, 3]) for i in idx])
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


def _rmse(vals):
    return round(float(np.sqrt(np.mean(np.square(vals)))), 6) if vals else None


def _mean(vals):
    return round(float(np.mean(vals)), 6) if vals else None


def evaluate_segments(seq: str, E: np.ndarray, G: np.ndarray, t_assoc: np.ndarray,
                      gt_idx: np.ndarray, R_g0_lvl: np.ndarray, R_est_raw: np.ndarray,
                      R_gt_lvl: np.ndarray, dR_cal: np.ndarray, ins=None):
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

        crosses_step = (seq == "Beltway1") and (int(gt_idx[i]) <= GT_STEP_FRAME_BELTWAY1 < int(gt_idx[j]))

        segs.append({
            "seg_id": seg_id,
            "s_start_m": round(float(d[i]), 3),
            "s_end_m": round(float(d[j]), 3),
            "gt_idx_start": int(gt_idx[i]),
            "gt_idx_end": int(gt_idx[j]),
            "crosses_gt_step_438": bool(crosses_step),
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

    def _subset_stats(subset):
        return {
            "n_segs": len(subset),
            "rpe_rmse_m": _rmse([s["rpe_m"] for s in subset]),
            "horiz_rmse_m": _rmse([s["horiz_m"] for s in subset]),
            "vert_rmse_m": _rmse([s["vert_m"] for s in subset]),
            "rpe_seg_mean_m": _mean([s["rpe_m"] for s in subset]),
            "horiz_seg_mean_m": _mean([s["horiz_m"] for s in subset]),
            "vert_seg_mean_m": _mean([s["vert_m"] for s in subset]),
            "vert_signed_mean_m": _mean([s["vert_signed_m"] for s in subset]),
        }

    pre300 = [s for s in segs if s["s_start_m"] < 300.0]
    ge300_all = [s for s in segs if s["s_start_m"] >= 300.0]
    ge300_clean = [s for s in ge300_all if not s["crosses_gt_step_438"]]
    step_segs = [s for s in segs if s["crosses_gt_step_438"]]

    return {
        "n_segs": len(segs),
        "rpe_100m_rmse_m": _rmse([s["rpe_m"] for s in segs]),
        "rpe_lt300m_rmse_m": _rmse([s["rpe_m"] for s in pre300]),
        "rpe_ge300m_rmse_m": _rmse([s["rpe_m"] for s in ge300_all]),
        "rpe_ge300m_seg_mean_m": _mean([s["rpe_m"] for s in ge300_all]),
        "all_segs_stats": _subset_stats(segs),
        "lt300m_stats": _subset_stats(pre300),
        "ge300m_all_stats": _subset_stats(ge300_all),
        "ge300m_clean_stats": _subset_stats(ge300_clean),
        "excluded_step438_segs": step_segs,
        "segments": segs,
    }


def analyze_run(seq: str, gt_data, dR_cal: np.ndarray, run_dir: pathlib.Path, apply_cal: bool):
    lt, P, R_level_gt, R_gt_lvl = gt_data
    tum_file = run_dir / "trajectory.tum"
    if not tum_file.exists():
        return None
    E, G, t_assoc, gt_idx, R_g0_lvl, R_est_raw = load_eg_official(
        lt, P, R_level_gt, tum_file, dR_cal=dR_cal, apply_cal=apply_cal
    )
    ins = load_insert_log(run_dir)
    off_file = run_dir / "official_metrics.json"
    off_rpe = json.loads(off_file.read_text()).get("rpe_100m_m") if off_file.exists() else None
    eval_file = run_dir / "eval.json"
    eval_z = json.loads(eval_file.read_text()).get("yaw4dof_z_rmse_m") if eval_file.exists() else None
    res = evaluate_segments(seq, E, G, t_assoc, gt_idx, R_g0_lvl, R_est_raw, R_gt_lvl, dR_cal, ins=ins)
    res["run_dir"] = str(run_dir)
    res["n_assoc"] = int(len(t_assoc))
    res["official_rpe_100m_m"] = off_rpe
    res["eval_yaw4dof_z_rmse_m"] = eval_z
    return res


def run_sanity_check(dR_cal: np.ndarray):
    seq = "Beltway1"
    lt, P, R_level_gt, R_gt_lvl = load_gt_seq(seq)
    n = len(lt)
    gt_idx = np.arange(n, dtype=np.int64)
    R_gt = P[:, :, :3]
    p_gt = P[:, :, 3]
    R_est_raw = np.einsum("nij,kj->nik", R_gt, dR_cal)  # R_gt @ dR_cal.T
    G = np.array([_H(R_gt[i], p_gt[i]) for i in range(n)])
    R_g0_lvl = R_level_gt @ G[0, :3, :3]
    G_rel = np.linalg.inv(G[0]) @ G

    out = {}
    for label, apply_cal in [("without_cal", False), ("with_cal", True)]:
        R_eval = np.einsum("nij,jk->nik", R_est_raw, dR_cal) if apply_cal else R_est_raw
        E = np.array([_H(R_eval[i], p_gt[i]) for i in range(n)])
        E_rel = np.linalg.inv(E[0]) @ E
        res = evaluate_segments(seq, E_rel, G_rel, lt, gt_idx, R_g0_lvl, R_est_raw, R_gt_lvl, dR_cal)
        out[label] = {
            "all_rpe_rmse_m": res["all_segs_stats"]["rpe_rmse_m"],
            "all_horiz_rmse_m": res["all_segs_stats"]["horiz_rmse_m"],
            "all_vert_rmse_m": res["all_segs_stats"]["vert_rmse_m"],
            "all_vert_seg_mean_m": res["all_segs_stats"]["vert_seg_mean_m"],
            "all_vert_signed_mean_m": res["all_segs_stats"]["vert_signed_mean_m"],
            "ge300m_clean_vert_rmse_m": res["ge300m_clean_stats"]["vert_rmse_m"],
        }
    return out


def aggregate_reps(rep_results: dict):
    reps_list = [rep_results[k] for k in sorted(rep_results)]

    def _agg(section_key, metric_key):
        vals = [rp[section_key][metric_key] for rp in reps_list if rp[section_key][metric_key] is not None]
        return round(float(np.mean(vals)), 6) if vals else None

    off_vals = [rp["official_rpe_100m_m"] for rp in reps_list if rp.get("official_rpe_100m_m") is not None]
    z_vals = [rp["eval_yaw4dof_z_rmse_m"] for rp in reps_list if rp.get("eval_yaw4dof_z_rmse_m") is not None]
    diff_vals = [
        abs(rp["rpe_100m_rmse_m"] - rp["official_rpe_100m_m"])
        for rp in reps_list
        if rp.get("official_rpe_100m_m") is not None and rp.get("rpe_100m_rmse_m") is not None
    ]

    return {
        "n_reps": len(reps_list),
        "n_segs_per_rep": sorted({rp["n_segs"] for rp in reps_list}),
        "summary": {
            "rpe_100m_rmse_mean_m": _agg("all_segs_stats", "rpe_rmse_m"),
            "horiz_all_rmse_mean_m": _agg("all_segs_stats", "horiz_rmse_m"),
            "vert_all_rmse_mean_m": _agg("all_segs_stats", "vert_rmse_m"),
            "vert_all_seg_mean_m": _agg("all_segs_stats", "vert_seg_mean_m"),
            "vert_all_signed_mean_m": _agg("all_segs_stats", "vert_signed_mean_m"),
            "rpe_lt300m_rmse_mean_m": _agg("lt300m_stats", "rpe_rmse_m"),
            "horiz_lt300m_rmse_mean_m": _agg("lt300m_stats", "horiz_rmse_m"),
            "vert_lt300m_rmse_mean_m": _agg("lt300m_stats", "vert_rmse_m"),
            "rpe_ge300m_all_rmse_mean_m": _agg("ge300m_all_stats", "rpe_rmse_m"),
            "rpe_ge300m_clean_rmse_mean_m": _agg("ge300m_clean_stats", "rpe_rmse_m"),
            "horiz_ge300m_clean_rmse_mean_m": _agg("ge300m_clean_stats", "horiz_rmse_m"),
            "vert_ge300m_clean_rmse_mean_m": _agg("ge300m_clean_stats", "vert_rmse_m"),
            "vert_ge300m_clean_seg_mean_m": _agg("ge300m_clean_stats", "vert_seg_mean_m"),
            "official_rpe_100m_m_mean": round(float(np.mean(off_vals)), 6) if off_vals else None,
            "max_raw_vs_official_diff_m": round(float(max(diff_vals)), 6) if diff_vals else None,
            "eval_yaw4dof_z_rmse_mean_m": round(float(np.mean(z_vals)), 6) if z_vals else None,
        },
        "reps": rep_results,
    }


def _init_worker():
    global _WORKER_GT, _WORKER_DR_CAL
    _WORKER_GT = {seq: load_gt_seq(seq) for seq in SEQS}
    _WORKER_DR_CAL = load_delta_r_cal()


def _process_run(task):
    cfg_name, seq, rep_name, run_dir_str = task
    run_dir = pathlib.Path(run_dir_str)
    try:
        raw_res = analyze_run(seq, _WORKER_GT[seq], _WORKER_DR_CAL, run_dir, apply_cal=False)
        cal_res = analyze_run(seq, _WORKER_GT[seq], _WORKER_DR_CAL, run_dir, apply_cal=True)
        if raw_res is None or cal_res is None:
            return (cfg_name, seq, rep_name, run_dir_str, None, None, "missing trajectory.tum")
        return (cfg_name, seq, rep_name, run_dir_str, raw_res, cal_res, None)
    except Exception as exc:
        return (cfg_name, seq, rep_name, run_dir_str, None, None, str(exc))


def _infer_run_meta(run_dir: pathlib.Path):
    eval_file = run_dir / "eval.json"
    off_file = run_dir / "official_metrics.json"
    seq = None
    algo = None
    if eval_file.exists():
        ed = json.loads(eval_file.read_text())
        seq = ed.get("seq")
        algo = ed.get("algo")
    if seq is None and off_file.exists():
        od = json.loads(off_file.read_text())
        seq = od.get("seq")
    if seq is None and len(run_dir.parts) >= 2:
        seq = run_dir.parts[-2]
    rep_name = run_dir.name
    cfg_name = run_dir.parts[-3] if len(run_dir.parts) >= 3 else "unknown"
    return cfg_name, seq, rep_name, algo


def discover_step1_runs(step1_root: pathlib.Path):
    tasks = []
    for cfg_dir in sorted(step1_root.iterdir()):
        if not cfg_dir.is_dir() or cfg_dir.name.startswith("_"):
            continue
        for seq in SEQS:
            seq_dir = cfg_dir / seq
            if not seq_dir.is_dir():
                continue
            for rep_dir in sorted(seq_dir.iterdir()):
                if rep_dir.is_dir():
                    tasks.append(rep_dir)
    return tasks


def main():
    parser = argparse.ArgumentParser(description="RPE extrinsic calibration recomputation for arbitrary run dirs")
    parser.add_argument("run_dirs", nargs="*", help="Arbitrary run directories to evaluate")
    parser.add_argument("--step1-root", type=pathlib.Path, default=None,
                        help="Root directory of step1 configs (e.g. /project/outputs/step1)")
    parser.add_argument("--out-json", type=pathlib.Path, default=DEFAULT_OUT_DIR / "step1.json")
    parser.add_argument("--out-csv", type=pathlib.Path, default=DEFAULT_OUT_DIR / "step1_by_config.csv")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    run_dirs = [pathlib.Path(p) for p in args.run_dirs]
    if args.step1_root is not None:
        run_dirs.extend(discover_step1_runs(args.step1_root))
    if not run_dirs:
        raise SystemExit("No run directories provided. Pass run_dirs or --step1-root.")

    dR_cal = load_delta_r_cal()
    sc = run_sanity_check(dR_cal)
    if not (0.45 <= sc["without_cal"]["all_vert_rmse_m"] <= 0.65 and sc["with_cal"]["all_vert_rmse_m"] < 1e-6):
        print("SANITY CHECK FAILED:", json.dumps(sc, indent=2))
        raise SystemExit(1)

    valid_tasks = []
    incompatible_runs = []
    for rd in run_dirs:
        cfg_name, seq, rep_name, algo = _infer_run_meta(rd)
        if seq not in SEQS:
            incompatible_runs.append({"run_dir": str(rd), "reason": f"seq={seq} not in {SEQS} (forbidden or unknown)"})
            continue
        if not (rd / "trajectory.tum").exists():
            incompatible_runs.append({"run_dir": str(rd), "reason": "missing trajectory.tum"})
            continue
        valid_tasks.append((cfg_name, seq, rep_name, str(rd)))

    raw_grouped = {seq: {} for seq in SEQS}
    cal_grouped = {seq: {} for seq in SEQS}
    parity_mismatches = []
    n_parity_checked = 0
    max_parity_diff = 0.0

    with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, args.workers), initializer=_init_worker) as ex:
        for cfg_name, seq, rep_name, rd_str, raw_res, cal_res, err in ex.map(_process_run, valid_tasks):
            if err is not None:
                incompatible_runs.append({"run_dir": rd_str, "reason": err})
                continue
            off_rpe = raw_res.get("official_rpe_100m_m")
            if off_rpe is not None:
                diff = abs(raw_res["rpe_100m_rmse_m"] - off_rpe)
                n_parity_checked += 1
                max_parity_diff = max(max_parity_diff, diff)
                raw_res["raw_vs_official_diff_m"] = round(diff, 6)
                raw_res["parity_ok"] = bool(diff < 1e-4)
                if diff >= 1e-4:
                    parity_mismatches.append({
                        "run_dir": rd_str,
                        "raw_rpe_100m_rmse_m": raw_res["rpe_100m_rmse_m"],
                        "official_rpe_100m_m": off_rpe,
                        "diff_m": round(diff, 6),
                    })
            raw_grouped[seq].setdefault(cfg_name, {})[rep_name] = raw_res
            cal_grouped[seq].setdefault(cfg_name, {})[rep_name] = cal_res

    modes = {"raw": {}, "cal": {}}
    for seq in SEQS:
        modes["raw"][seq] = {"configs": {
            cfg: aggregate_reps(reps) for cfg, reps in sorted(raw_grouped[seq].items())
        }}
        modes["cal"][seq] = {"configs": {
            cfg: aggregate_reps(reps) for cfg, reps in sorted(cal_grouped[seq].items())
        }}

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    out = {
        "host": "9950x",
        "note": "Step 1 RPE recomputation (raw and cal: R_est_G = R_est_L @ dR_cal).",
        "n_runs_requested": len(run_dirs),
        "n_runs_evaluated": sum(len(reps) for seq in SEQS for reps in raw_grouped[seq].values()),
        "n_incompatible_runs": len(incompatible_runs),
        "incompatible_runs": incompatible_runs,
        "parity_check_vs_official_metrics": {
            "threshold_m": 1e-4,
            "n_checked": n_parity_checked,
            "n_mismatches": len(parity_mismatches),
            "max_abs_diff_m": round(max_parity_diff, 6),
            "mismatches": parity_mismatches,
        },
        "dR_cal": dR_cal.tolist(),
        "sanity_check": sc,
        "modes": modes,
    }
    text = json.dumps(out, indent=2) + "\n"
    args.out_json.write_text(text)
    sha = hashlib.sha256(text.encode("utf-8")).hexdigest()
    args.out_json.with_suffix(".json.sha256").write_text(f"{sha}  {args.out_json.name}\n")

    # Write CSV summary by config
    csv_fields = [
        "seq", "config", "n_reps",
        "raw_rpe_100m_rmse_m", "raw_horiz_all_rmse_m", "raw_vert_all_rmse_m", "raw_vert_ge300m_clean_rmse_m",
        "cal_rpe_100m_rmse_m", "cal_horiz_all_rmse_m", "cal_vert_all_rmse_m", "cal_vert_ge300m_clean_rmse_m",
        "official_rpe_100m_m_mean", "max_raw_vs_official_diff_m",
        "yaw4dof_z_rmse_mean_m", "cal_rpe_vs_c0_pct", "z_vs_c0_pct",
    ]
    with open(args.out_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=csv_fields)
        writer.writeheader()
        for seq in SEQS:
            raw_cfgs = modes["raw"][seq]["configs"]
            cal_cfgs = modes["cal"][seq]["configs"]
            c0_cal_rpe = cal_cfgs.get("C0_base", {}).get("summary", {}).get("rpe_100m_rmse_mean_m")
            c0_z = raw_cfgs.get("C0_base", {}).get("summary", {}).get("eval_yaw4dof_z_rmse_mean_m")
            for cfg in sorted(raw_cfgs.keys()):
                rs = raw_cfgs[cfg]["summary"]
                cs = cal_cfgs[cfg]["summary"]
                cal_rpe = cs["rpe_100m_rmse_mean_m"]
                z_val = rs["eval_yaw4dof_z_rmse_mean_m"]
                cal_rpe_pct = round((cal_rpe - c0_cal_rpe) / c0_cal_rpe * 100.0, 2) if (c0_cal_rpe and cal_rpe is not None) else None
                z_pct = round((z_val - c0_z) / c0_z * 100.0, 2) if (c0_z and z_val is not None) else None
                writer.writerow({
                    "seq": seq,
                    "config": cfg,
                    "n_reps": raw_cfgs[cfg]["n_reps"],
                    "raw_rpe_100m_rmse_m": rs["rpe_100m_rmse_mean_m"],
                    "raw_horiz_all_rmse_m": rs["horiz_all_rmse_mean_m"],
                    "raw_vert_all_rmse_m": rs["vert_all_rmse_mean_m"],
                    "raw_vert_ge300m_clean_rmse_m": rs["vert_ge300m_clean_rmse_mean_m"] if seq == "Beltway1" else "",
                    "cal_rpe_100m_rmse_m": cal_rpe,
                    "cal_horiz_all_rmse_m": cs["horiz_all_rmse_mean_m"],
                    "cal_vert_all_rmse_m": cs["vert_all_rmse_mean_m"],
                    "cal_vert_ge300m_clean_rmse_m": cs["vert_ge300m_clean_rmse_mean_m"] if seq == "Beltway1" else "",
                    "official_rpe_100m_m_mean": rs["official_rpe_100m_m_mean"],
                    "max_raw_vs_official_diff_m": rs["max_raw_vs_official_diff_m"],
                    "yaw4dof_z_rmse_mean_m": z_val,
                    "cal_rpe_vs_c0_pct": cal_rpe_pct,
                    "z_vs_c0_pct": z_pct,
                })

    print(f"Wrote {args.out_json} (sha256={sha}) and {args.out_csv}")
    print(f"Evaluated {out['n_runs_evaluated']}/{out['n_runs_requested']} runs, incompatible={out['n_incompatible_runs']}")
    print(f"Parity check: {n_parity_checked} checked, {len(parity_mismatches)} mismatches, max_diff={max_parity_diff:.6f} m")


if __name__ == "__main__":
    main()
