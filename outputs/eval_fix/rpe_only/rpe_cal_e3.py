#!/usr/bin/env python3
"""100 m RPE decomposition with optional extrinsic calibration --cal (R_est_G = R_est_L @ dR_cal).

Copied and adapted from /project/wt_e5/scripts/e5/analyze_rpe_cal.py (left untouched).
Accepts an arbitrary list of run directories (--run-dirs) or discovers /project/outputs/e3 dev runs (--discover-e3).
Outputs e3.json and e3_by_config.csv in /project/outputs/eval_fix/rpe_only/.
"""
import argparse
import ast
import csv
import hashlib
import json
import math
import os
import pathlib
import re
from concurrent.futures import ProcessPoolExecutor
import numpy as np

REPO = pathlib.Path("/project")
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
CAL_FILE = REPO / "experiments/e5-insertion-hook/prelock/CAL_APPEND.md"
E3_ROOT = REPO / "outputs/e3"
OUT_DIR = REPO / "outputs/eval_fix/rpe_only"
ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}
GT_STEP_FRAME_BELTWAY1 = 438
CONSISTENCY_TOL = 1e-4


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
    if len(T) < 2:
        raise ValueError(f"Too few associated poses ({len(T)}) in {tum_file}")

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
    res = evaluate_segments(seq, E, G, t_assoc, gt_idx, R_g0_lvl, R_est_raw, R_gt_lvl, dR_cal, ins=ins)
    res["run_dir"] = str(run_dir)
    res["official_rpe_100m_m"] = off_rpe
    return res


def run_sanity_check(dR_cal: np.ndarray):
    seq = "Beltway1"
    lt, P, R_level_gt, R_gt_lvl = load_gt_seq(seq)
    n = len(lt)
    gt_idx = np.arange(n, dtype=np.int64)
    R_gt = P[:, :, :3]
    p_gt = P[:, :, 3]
    R_est_raw = np.einsum("nij,kj->nik", R_gt, dR_cal)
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
        return round(float(np.mean(vals)), 4) if vals else None

    off_vals = [rp["official_rpe_100m_m"] for rp in reps_list if rp.get("official_rpe_100m_m") is not None]
    return {
        "n_reps": len(reps_list),
        "n_segs_per_rep": sorted({rp["n_segs"] for rp in reps_list}),
        "summary": {
            "official_rpe_100m_mean_m": round(float(np.mean(off_vals)), 4) if off_vals else None,
            "rpe_100m_rmse_mean_m": _agg("all_segs_stats", "rpe_rmse_m"),
            "horiz_all_rmse_mean_m": _agg("all_segs_stats", "horiz_rmse_m"),
            "vert_all_rmse_mean_m": _agg("all_segs_stats", "vert_rmse_m"),
            "vert_all_signed_mean_m": _agg("all_segs_stats", "vert_signed_mean_m"),
            "rpe_lt300m_rmse_mean_m": _agg("lt300m_stats", "rpe_rmse_m"),
            "horiz_lt300m_rmse_mean_m": _agg("lt300m_stats", "horiz_rmse_m"),
            "vert_lt300m_rmse_mean_m": _agg("lt300m_stats", "vert_rmse_m"),
            "vert_lt300m_signed_mean_m": _agg("lt300m_stats", "vert_signed_mean_m"),
            "rpe_ge300m_all_rmse_mean_m": _agg("ge300m_all_stats", "rpe_rmse_m"),
            "rpe_ge300m_clean_rmse_mean_m": _agg("ge300m_clean_stats", "rpe_rmse_m"),
            "horiz_ge300m_clean_rmse_mean_m": _agg("ge300m_clean_stats", "horiz_rmse_m"),
            "vert_ge300m_clean_rmse_mean_m": _agg("ge300m_clean_stats", "vert_rmse_m"),
            "vert_ge300m_clean_seg_mean_m": _agg("ge300m_clean_stats", "vert_seg_mean_m"),
            "vert_ge300m_clean_signed_mean_m": _agg("ge300m_clean_stats", "vert_signed_mean_m"),
        },
        "reps": rep_results,
    }


def parse_run_meta(run_dir: pathlib.Path):
    off_file = run_dir / "official_metrics.json"
    tum_file = run_dir / "trajectory.tum"
    seq = run_dir.parent.name
    cfg = run_dir.parent.parent.name
    rep = run_dir.name
    if off_file.exists():
        try:
            off_seq = json.loads(off_file.read_text()).get("seq")
            if off_seq:
                seq = off_seq
        except Exception as e:
            return None, f"invalid official_metrics.json: {e}"
    if seq not in ALLOWED_SEQS:
        return None, f"sequence {seq!r} not in allowed dev set {sorted(ALLOWED_SEQS)}"
    if not tum_file.exists():
        return None, "missing trajectory.tum"
    first_line = tum_file.read_text().splitlines()[0].split() if tum_file.stat().st_size > 0 else []
    if len(first_line) != 8:
        return None, f"trajectory.tum has {len(first_line)} cols (expected 8)"
    return (cfg, seq, rep, run_dir), None


def discover_e3_runs(e3_root: pathlib.Path = E3_ROOT):
    runs = []
    incompatible = []
    for d in sorted(e3_root.glob("*/*/*")):
        if not d.is_dir():
            continue
        meta, err = parse_run_meta(d)
        if err is not None:
            incompatible.append({"run_dir": str(d), "reason": err})
        else:
            runs.append(meta)
    return runs, incompatible


_WORKER_GT = {}
_WORKER_DR_CAL = None


def _init_worker(seqs):
    global _WORKER_GT, _WORKER_DR_CAL
    _WORKER_DR_CAL = load_delta_r_cal()
    _WORKER_GT = {s: load_gt_seq(s) for s in seqs}


def _eval_worker(task):
    cfg, seq, rep, run_dir_str = task
    run_dir = pathlib.Path(run_dir_str)
    raw = analyze_run(seq, _WORKER_GT[seq], _WORKER_DR_CAL, run_dir, apply_cal=False)
    cal = analyze_run(seq, _WORKER_GT[seq], _WORKER_DR_CAL, run_dir, apply_cal=True)
    return cfg, seq, rep, raw, cal


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dirs", nargs="+", help="Arbitrary list of run directories to evaluate")
    parser.add_argument("--discover-e3", action="store_true", help="Discover all dev-set runs under /project/outputs/e3/")
    parser.add_argument("--out-json", default=str(OUT_DIR / "e3.json"))
    parser.add_argument("--out-csv", default=str(OUT_DIR / "e3_by_config.csv"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    if not args.run_dirs and not args.discover_e3:
        args.discover_e3 = True

    runs = []
    incompatible = []
    if args.discover_e3:
        r_e3, inc_e3 = discover_e3_runs(E3_ROOT)
        runs.extend(r_e3)
        incompatible.extend(inc_e3)
    if args.run_dirs:
        for rd in args.run_dirs:
            meta, err = parse_run_meta(pathlib.Path(rd))
            if err is not None:
                incompatible.append({"run_dir": str(rd), "reason": err})
            else:
                runs.append(meta)

    dR_cal = load_delta_r_cal()
    sc = run_sanity_check(dR_cal)
    if not (0.45 <= sc["without_cal"]["all_vert_rmse_m"] <= 0.65 and sc["with_cal"]["all_vert_rmse_m"] < 1e-6):
        raise SystemExit(f"SANITY CHECK FAILED: {json.dumps(sc)}")

    seqs_present = sorted({seq for _, seq, _, _ in runs})
    tasks = [(cfg, seq, rep, str(rd)) for cfg, seq, rep, rd in runs]

    grouped = {"raw": {s: {} for s in seqs_present}, "cal": {s: {} for s in seqs_present}}
    inconsistent = []
    max_diff = 0.0
    n_checked = 0

    with ProcessPoolExecutor(max_workers=min(args.workers, max(1, len(tasks))),
                             initializer=_init_worker, initargs=(seqs_present,)) as ex:
        for cfg, seq, rep, raw, cal in ex.map(_eval_worker, tasks):
            grouped["raw"][seq].setdefault(cfg, {})[rep] = raw
            grouped["cal"][seq].setdefault(cfg, {})[rep] = cal
            off_rpe = raw.get("official_rpe_100m_m")
            if off_rpe is not None:
                n_checked += 1
                diff = abs(raw["all_segs_stats"]["rpe_rmse_m"] - off_rpe)
                max_diff = max(max_diff, diff)
                if diff >= CONSISTENCY_TOL:
                    inconsistent.append({
                        "run_dir": raw["run_dir"],
                        "raw_rpe_m": raw["all_segs_stats"]["rpe_rmse_m"],
                        "official_rpe_100m_m": off_rpe,
                        "abs_diff_m": round(diff, 6),
                    })

    modes = {}
    for mode_name in ("raw", "cal"):
        seq_dict = {}
        for seq in seqs_present:
            cfg_dict = {}
            for cfg in sorted(grouped[mode_name][seq]):
                cfg_dict[cfg] = aggregate_reps(grouped[mode_name][seq][cfg])
            seq_dict[seq] = {"configs": cfg_dict}
        modes[mode_name] = seq_dict

    out_json_path = pathlib.Path(args.out_json)
    out_csv_path = pathlib.Path(args.out_csv)
    out_json_path.parent.mkdir(parents=True, exist_ok=True)

    out = {
        "host": "9950x",
        "note": "e3 RPE recomputation with extrinsic dR_cal (R_est_G = R_est_L @ dR_cal).",
        "n_runs_evaluated": len(tasks),
        "incompatible_runs": incompatible,
        "consistency_check_vs_official": {
            "tolerance_m": CONSISTENCY_TOL,
            "n_checked": n_checked,
            "n_inconsistent": len(inconsistent),
            "max_abs_diff_m": round(max_diff, 6),
            "inconsistent_runs": inconsistent,
        },
        "dR_cal": dR_cal.tolist(),
        "sanity_check": sc,
        "modes": modes,
    }
    text = json.dumps(out, indent=2) + "\n"
    out_json_path.write_text(text)
    sha = hashlib.sha256(text.encode("utf-8")).hexdigest()
    out_json_path.with_suffix(".json.sha256").write_text(f"{sha}  {out_json_path.name}\n")

    fieldnames = [
        "seq", "config", "n_reps", "n_segs",
        "official_rpe_100m_m", "raw_rpe_100m_m", "raw_horiz_m", "raw_vert_m", "raw_vert_signed_m",
        "cal_rpe_100m_m", "cal_horiz_m", "cal_vert_m", "cal_vert_signed_m",
        "raw_ge300m_clean_vert_m", "cal_ge300m_clean_vert_m",
        "cal_minus_raw_rpe_m", "raw_ratio_vs_C0", "cal_ratio_vs_C0",
    ]
    with open(out_csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for seq in seqs_present:
            raw_cfgs = modes["raw"][seq]["configs"]
            cal_cfgs = modes["cal"][seq]["configs"]
            c0_raw = raw_cfgs["C0"]["summary"]["rpe_100m_rmse_mean_m"] if "C0" in raw_cfgs else None
            c0_cal = cal_cfgs["C0"]["summary"]["rpe_100m_rmse_mean_m"] if "C0" in cal_cfgs else None
            for cfg in sorted(raw_cfgs):
                rs = raw_cfgs[cfg]["summary"]
                cs = cal_cfgs[cfg]["summary"]
                w.writerow({
                    "seq": seq,
                    "config": cfg,
                    "n_reps": raw_cfgs[cfg]["n_reps"],
                    "n_segs": ",".join(map(str, raw_cfgs[cfg]["n_segs_per_rep"])),
                    "official_rpe_100m_m": rs["official_rpe_100m_mean_m"],
                    "raw_rpe_100m_m": rs["rpe_100m_rmse_mean_m"],
                    "raw_horiz_m": rs["horiz_all_rmse_mean_m"],
                    "raw_vert_m": rs["vert_all_rmse_mean_m"],
                    "raw_vert_signed_m": rs["vert_all_signed_mean_m"],
                    "cal_rpe_100m_m": cs["rpe_100m_rmse_mean_m"],
                    "cal_horiz_m": cs["horiz_all_rmse_mean_m"],
                    "cal_vert_m": cs["vert_all_rmse_mean_m"],
                    "cal_vert_signed_m": cs["vert_all_signed_mean_m"],
                    "raw_ge300m_clean_vert_m": rs["vert_ge300m_clean_rmse_mean_m"] if seq == "Beltway1" else "",
                    "cal_ge300m_clean_vert_m": cs["vert_ge300m_clean_rmse_mean_m"] if seq == "Beltway1" else "",
                    "cal_minus_raw_rpe_m": round(cs["rpe_100m_rmse_mean_m"] - rs["rpe_100m_rmse_mean_m"], 4),
                    "raw_ratio_vs_C0": round(rs["rpe_100m_rmse_mean_m"] / c0_raw, 4) if c0_raw else "",
                    "cal_ratio_vs_C0": round(cs["rpe_100m_rmse_mean_m"] / c0_cal, 4) if c0_cal else "",
                })
    print(f"Evaluated {len(tasks)} runs ({len(incompatible)} incompatible). Consistent: {n_checked - len(inconsistent)}/{n_checked} (max_diff={max_diff:.6f}).")
    print(f"Wrote {out_json_path} and {out_csv_path}")


if __name__ == "__main__":
    main()
