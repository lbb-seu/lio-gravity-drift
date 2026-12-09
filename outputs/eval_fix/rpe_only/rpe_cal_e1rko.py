#!/usr/bin/env python3
"""100 m RPE decomposition with optional extrinsic calibration --cal (R_est_G = R_est_L @ dR_cal).

Copied and adapted from /project/wt_e5/scripts/e5/analyze_rpe_cal.py (original left untouched).
Supports arbitrary run directory lists (--run-dirs) or default e1rko inventory:
  - /project/outputs/e1-window/
  - /project/outputs/e1-v2/ (excluding or tagging _invalidated_p10)
  - /project/outputs/rko/
  - /project/outputs/rko_mech/
  - /project/outputs/analysis/ (checked; no trajectory.tum runs)
Only Beltway1 and ParkingGarage1 (dev set) are allowed.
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

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

REPO = pathlib.Path("/project")
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
CAL_FILE = REPO / "experiments/e5-insertion-hook/prelock/CAL_APPEND.md"
OUT_DIR = REPO / "outputs/eval_fix/rpe_only"
OUT_JSON = OUT_DIR / "e1rko.json"
OUT_CSV = OUT_DIR / "e1rko_by_config.csv"

ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}
GT_STEP_FRAME_BELTWAY1 = 438

DEFAULT_ROOTS = [
    ("e1-window", REPO / "outputs/e1-window"),
    ("e1-v2", REPO / "outputs/e1-v2"),
    ("rko", REPO / "outputs/rko"),
    ("rko_mech", REPO / "outputs/rko_mech"),
    ("analysis", REPO / "outputs/analysis"),
]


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
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Forbidden sequence (not in dev set): {seq}")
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

    R_est_raw = np.array([q2R(t[4:8]) for t in T])
    R_est_eval = np.einsum("nij,jk->nik", R_est_raw, dR_cal) if (apply_cal and dR_cal is not None) else R_est_raw
    E = np.array([_H(R_est_eval[k], T[k, 1:4]) for k in range(len(T))])
    G = np.array([_H(P[i, :, :3], P[i, :, 3]) for i in idx])
    R_g0_lvl = R_level_gt @ G[0, :3, :3]
    E = np.linalg.inv(E[0]) @ E
    G = np.linalg.inv(G[0]) @ G
    return E, G, lt[idx], idx, R_g0_lvl, R_est_raw


def _rmse(vals):
    return round(float(np.sqrt(np.mean(np.square(vals)))), 6) if vals else None


def _mean(vals):
    return round(float(np.mean(vals)), 6) if vals else None


def evaluate_segments(seq: str, E: np.ndarray, G: np.ndarray, t_assoc: np.ndarray,
                      gt_idx: np.ndarray, R_g0_lvl: np.ndarray):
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

        crosses_step = (seq == "Beltway1") and (int(gt_idx[i]) <= GT_STEP_FRAME_BELTWAY1 < int(gt_idx[j]))

        segs.append({
            "seg_id": seg_id,
            "s_start_m": round(float(d[i]), 3),
            "s_end_m": round(float(d[j]), 3),
            "gt_idx_start": int(gt_idx[i]),
            "gt_idx_end": int(gt_idx[j]),
            "crosses_gt_step_438": bool(crosses_step),
            "rpe_m": round(e, 6),
            "horiz_m": round(e_horiz, 6),
            "vert_m": round(e_vert, 6),
            "vert_signed_m": round(e_vert_signed, 6),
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

    ge300_all = [s for s in segs if s["s_start_m"] >= 300.0]
    ge300_clean = [s for s in ge300_all if not s["crosses_gt_step_438"]]

    return {
        "n_segs": len(segs),
        "all_segs_stats": _subset_stats(segs),
        "ge300m_clean_stats": _subset_stats(ge300_clean) if seq == "Beltway1" else None,
    }


def run_sanity_check(dR_cal: np.ndarray):
    seq = "Beltway1"
    lt, P, R_level_gt, _ = load_gt_seq(seq)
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
        res = evaluate_segments(seq, E_rel, G_rel, lt, gt_idx, R_g0_lvl)
        out[label] = {
            "all_rpe_rmse_m": res["all_segs_stats"]["rpe_rmse_m"],
            "all_horiz_rmse_m": res["all_segs_stats"]["horiz_rmse_m"],
            "all_vert_rmse_m": res["all_segs_stats"]["vert_rmse_m"],
            "ge300m_clean_vert_rmse_m": res["ge300m_clean_stats"]["vert_rmse_m"],
        }
    return out


def discover_default_runs():
    runs = []
    for group_name, root in DEFAULT_ROOTS:
        if not root.exists():
            continue
        for om in sorted(root.rglob("official_metrics.json")):
            rd = om.parent
            d = json.loads(om.read_text())
            seq = d.get("seq") or d.get("sequence")
            if seq not in ALLOWED_SEQS:
                continue
            rel = rd.relative_to(root)
            parts = rel.parts
            if group_name == "e1-v2" and parts and parts[0] == "_invalidated_p10":
                grp = "e1-v2_invalidated_p10"
                cfg = "/".join(parts[1:])
            elif group_name == "rko_mech":
                grp = "rko_mech"
                cfg = parts[0] if len(parts) >= 1 else str(rel)
            elif group_name == "rko":
                grp = "rko"
                cfg = "rko"
            else:
                grp = group_name
                cfg = str(rel)
            runs.append({
                "group": grp,
                "config": cfg,
                "seq": seq,
                "run_dir": str(rd),
            })
    return runs


def infer_run_meta(rd: pathlib.Path):
    om = rd / "official_metrics.json"
    seq = None
    if om.exists():
        d = json.loads(om.read_text())
        seq = d.get("seq") or d.get("sequence")
    if seq is None:
        for candidate in ALLOWED_SEQS:
            if candidate in rd.parts:
                seq = candidate
                break
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Run {rd} has sequence {seq!r} not in {sorted(ALLOWED_SEQS)}")
    return {
        "group": rd.parent.name,
        "config": rd.name,
        "seq": seq,
        "run_dir": str(rd),
    }


_WORKER_GT = {}
_WORKER_DR = None


def _init_worker(dR_cal):
    global _WORKER_GT, _WORKER_DR
    _WORKER_DR = dR_cal
    _WORKER_GT = {seq: load_gt_seq(seq) for seq in sorted(ALLOWED_SEQS)}


def _eval_one_run(item):
    rd = pathlib.Path(item["run_dir"])
    seq = item["seq"]
    lt, P, R_level_gt, _ = _WORKER_GT[seq]
    tum_file = rd / "trajectory.tum"
    if not tum_file.exists():
        return {**item, "status": "incompatible", "reason": "missing trajectory.tum"}
    off_file = rd / "official_metrics.json"
    off_rpe = json.loads(off_file.read_text()).get("rpe_100m_m") if off_file.exists() else None

    results = {}
    for mode_name, apply_cal in [("raw", False), ("cal", True)]:
        E, G, t_assoc, gt_idx, R_g0_lvl, _ = load_eg_official(
            lt, P, R_level_gt, tum_file, dR_cal=_WORKER_DR, apply_cal=apply_cal
        )
        res = evaluate_segments(seq, E, G, t_assoc, gt_idx, R_g0_lvl)
        results[mode_name] = {
            "n_matched": int(len(t_assoc)),
            "n_segs": res["n_segs"],
            "rpe_100m_rmse_m": res["all_segs_stats"]["rpe_rmse_m"],
            "horiz_100m_rmse_m": res["all_segs_stats"]["horiz_rmse_m"],
            "vert_100m_rmse_m": res["all_segs_stats"]["vert_rmse_m"],
            "ge300m_clean_n_segs": res["ge300m_clean_stats"]["n_segs"] if res["ge300m_clean_stats"] else None,
            "ge300m_clean_vert_rmse_m": res["ge300m_clean_stats"]["vert_rmse_m"] if res["ge300m_clean_stats"] else None,
        }

    raw_rpe = results["raw"]["rpe_100m_rmse_m"]
    diff = abs(raw_rpe - off_rpe) if (raw_rpe is not None and off_rpe is not None) else None
    parity_ok = (diff < 1e-4) if diff is not None else None
    return {
        **item,
        "status": "ok",
        "official_rpe_100m_m": off_rpe,
        "raw_minus_official_abs_m": round(diff, 6) if diff is not None else None,
        "parity_ok_lt_1e4": parity_ok,
        "raw": results["raw"],
        "cal": results["cal"],
    }


def _agg_mean(vals):
    valid = [v for v in vals if v is not None]
    return round(float(np.mean(valid)), 6) if valid else None


def build_by_config_rows(run_results):
    grouped = {}
    for r in run_results:
        if r["status"] != "ok":
            continue
        key = (r["group"], r["seq"], r["config"])
        grouped.setdefault(key, []).append(r)

    rows = []
    for (grp, seq, cfg), items in sorted(grouped.items()):
        rows.append({
            "group": grp,
            "seq": seq,
            "config": cfg,
            "n_runs": len(items),
            "official_rpe_100m_m": _agg_mean([x["official_rpe_100m_m"] for x in items]),
            "raw_rpe_100m_m": _agg_mean([x["raw"]["rpe_100m_rmse_m"] for x in items]),
            "raw_horiz_100m_m": _agg_mean([x["raw"]["horiz_100m_rmse_m"] for x in items]),
            "raw_vert_100m_m": _agg_mean([x["raw"]["vert_100m_rmse_m"] for x in items]),
            "raw_ge300m_clean_vert_m": _agg_mean([x["raw"]["ge300m_clean_vert_rmse_m"] for x in items]),
            "cal_rpe_100m_m": _agg_mean([x["cal"]["rpe_100m_rmse_m"] for x in items]),
            "cal_horiz_100m_m": _agg_mean([x["cal"]["horiz_100m_rmse_m"] for x in items]),
            "cal_vert_100m_m": _agg_mean([x["cal"]["vert_100m_rmse_m"] for x in items]),
            "cal_ge300m_clean_vert_m": _agg_mean([x["cal"]["ge300m_clean_vert_rmse_m"] for x in items]),
            "max_raw_official_diff_m": max([x["raw_minus_official_abs_m"] for x in items if x["raw_minus_official_abs_m"] is not None], default=None),
        })
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dirs", nargs="*", help="Arbitrary run directories to evaluate")
    parser.add_argument("--workers", type=int, default=4, help="Parallel worker processes (max 4)")
    parser.add_argument("--out-json", type=pathlib.Path, default=OUT_JSON)
    parser.add_argument("--out-csv", type=pathlib.Path, default=OUT_CSV)
    args = parser.parse_args()

    dR_cal = load_delta_r_cal()
    sc = run_sanity_check(dR_cal)
    if not (0.45 <= sc["without_cal"]["all_vert_rmse_m"] <= 0.65 and sc["with_cal"]["all_vert_rmse_m"] < 1e-6):
        print("SANITY CHECK FAILED:", json.dumps(sc, indent=2))
        raise SystemExit(1)

    if args.run_dirs:
        runs = [infer_run_meta(pathlib.Path(p)) for p in args.run_dirs]
    else:
        runs = discover_default_runs()

    workers = max(1, min(4, args.workers))
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=workers, initializer=_init_worker, initargs=(dR_cal,)
    ) as ex:
        run_results = list(ex.map(_eval_one_run, runs))

    mismatches = [
        {
            "run_dir": r["run_dir"],
            "official_rpe_100m_m": r["official_rpe_100m_m"],
            "raw_rpe_100m_rmse_m": r["raw"]["rpe_100m_rmse_m"],
            "diff_m": r["raw_minus_official_abs_m"],
        }
        for r in run_results
        if r["status"] == "ok" and r["parity_ok_lt_1e4"] is False
    ]
    incompatible = [r for r in run_results if r["status"] != "ok"]
    rows = build_by_config_rows(run_results)

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    out = {
        "host": "9950x",
        "note": "RPE recomputation with extrinsic dR_cal (R_est_G = R_est_L @ dR_cal) for e1-window, e1-v2, rko, rko_mech.",
        "dR_cal": dR_cal.tolist(),
        "sanity_check": sc,
        "summary": {
            "total_runs": len(run_results),
            "ok_runs": sum(1 for r in run_results if r["status"] == "ok"),
            "incompatible_runs": len(incompatible),
            "parity_mismatches_ge_1e4": len(mismatches),
        },
        "parity_mismatches": mismatches,
        "incompatible": incompatible,
        "by_config": rows,
        "runs": run_results,
    }
    text = json.dumps(out, indent=2) + "\n"
    args.out_json.write_text(text)
    sha = hashlib.sha256(text.encode("utf-8")).hexdigest()
    args.out_json.with_suffix(".json.sha256").write_text(f"{sha}  {args.out_json.name}\n")

    if rows:
        fieldnames = list(rows[0].keys())
        with open(args.out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(rows)

    print(f"Wrote {args.out_json} (sha256={sha})")
    print(f"Wrote {args.out_csv} ({len(rows)} config rows)")
    print(json.dumps(out["summary"], indent=2))


if __name__ == "__main__":
    main()
