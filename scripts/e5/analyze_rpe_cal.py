#!/usr/bin/env python3
"""100 m RPE decomposition with optional extrinsic calibration --cal (R_est_G = R_est_L @ dR_cal).

Derived from analyze_e5_A_rpe_segments.py (left untouched).
Supports:
  --cal           Right-multiply estimated pose rotation by dR_cal (from CAL_APPEND.md).
  --sanity-check  Run Beltway1 GT * dR_cal^-1 sanity check (without and with --cal).
  --run-all       Compute both raw and cal for all 10 Step 1 configs and write outputs/e5/step1_rpe_cal.json.
"""
import argparse
import ast
import csv
import hashlib
import json
import math
import pathlib
import re
import sys
import numpy as np

sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_cal

REPO = pathlib.Path("/project")
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
CAL_FILE = REPO / "experiments/e5-insertion-hook/prelock/CAL_APPEND.md"
PREV_JSON = REPO / "outputs/e5/e5_A_rpe_segments.json"
OUT_JSON = REPO / "outputs/e5/step1_rpe_cal.json"

CONFIGS_10 = [
    ("C0", REPO / "outputs/e3/C0"),
    ("C0_R", REPO / "outputs/e3/C0_R"),
    ("MAP0", REPO / "outputs/e5/MAP0"),
    ("A_MAP", REPO / "outputs/e5/A_MAP"),
    ("A_FULL", REPO / "outputs/e5/A_FULL"),
    ("A_MAP_STEP_NOTR", REPO / "outputs/e5/A_MAP_STEP_NOTR"),
    ("A_MAP_CONE", REPO / "outputs/e5/A_MAP_CONE"),
    ("CONE_m015", REPO / "outputs/e3/CONE_m015"),
    ("L050", REPO / "outputs/step1/L050"),
    ("C0_base", REPO / "outputs/step1/C0_base"),
]
SEQS = ["Beltway1", "ParkingGarage1"]
REPS = [1, 2, 3]
GT_STEP_FRAME_BELTWAY1 = 438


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


def load_delta_r_cal_append(cal_path: pathlib.Path = CAL_FILE) -> np.ndarray:
    text = cal_path.read_text()
    for blk in re.findall(r"\`\`\`[^\n]*\n(.*?)\`\`\`", text, flags=re.S):
        s = blk.strip()
        if s.startswith("[["):
            mat = np.array(ast.literal_eval(s), dtype=np.float64)
            if mat.shape == (3, 3):
                return mat
    raise ValueError(f"Delta R_cal not found in {cal_path}")



def load_delta_r_cal_by_seq(gt_cal: str = "odyssey") -> dict:
    if gt_cal == "cal_append":
        mat = load_delta_r_cal_append()
        return {seq: mat for seq in SEQS}
    return {seq: load_gt_cal(gt_cal, seq=seq)[0] for seq in SEQS}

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
    # Synthetic estimate: R_est_L = R_gt @ dR_cal^-1, p_est = p_gt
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
        return round(float(np.mean(vals)), 4) if vals else None

    return {
        "n_reps": len(reps_list),
        "n_segs_per_rep": sorted({rp["n_segs"] for rp in reps_list}),
        "summary": {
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


def verify_against_prev(raw_results: dict):
    if not PREV_JSON.exists():
        return {"checked": False, "reason": "PREV_JSON missing"}
    prev = json.loads(PREV_JSON.read_text())
    mismatches = []
    for seq in SEQS:
        for cfg_name in ["C0", "MAP0", "A_MAP", "A_FULL", "A_MAP_STEP_NOTR"]:
            if cfg_name not in prev["sequences"][seq]["configs"]:
                continue
            p_cfg = prev["sequences"][seq]["configs"][cfg_name]
            r_cfg = raw_results[seq]["configs"][cfg_name]
            for rep_k, p_rep in p_cfg["reps"].items():
                r_rep = r_cfg["reps"][rep_k]
                if p_rep['rpe_100m_rmse_m'] != r_rep['rpe_100m_rmse_m']:
                    mismatches.append(f"{seq}/{cfg_name}/{rep_k} rpe_100m_rmse_m: {p_rep['rpe_100m_rmse_m']} vs {r_rep['rpe_100m_rmse_m']}")
                for idx_s, (ps, rs) in enumerate(zip(p_rep["segments"], r_rep["segments"])):
                    for fld in ["rpe_m", "horiz_m", "vert_m", "vert_signed_m"]:
                        if ps[fld] != rs[fld]:
                            mismatches.append(f"{seq}/{cfg_name}/{rep_k} seg{idx_s} {fld}: {ps[fld]} vs {rs[fld]}")
    return {"checked": True, "n_mismatches": len(mismatches), "mismatches": mismatches[:10]}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cal", action="store_true", help="Right-multiply estimated rotation by dR_cal")
    parser.add_argument("--sanity-check", action="store_true", help="Run GT * dR_cal^-1 sanity check")
    parser.add_argument("--run-all", action="store_true", help="Run raw and cal for all 10 configs and write step1_rpe_cal.json")
    parser.add_argument("--gt-cal", choices=["odyssey", "none", "cal_append"], default="odyssey",
                        help="Extrinsic calibration source: odyssey (configs/eval/odyssey_gt_cal.json, default), none, or cal_append (legacy CAL_APPEND.md)")
    parser.add_argument("--out", type=pathlib.Path, default=OUT_JSON, help="Output JSON path for --run-all")
    args = parser.parse_args()

    dR_cal_by_seq = load_delta_r_cal_by_seq(args.gt_cal)
    dR_cal_bw = dR_cal_by_seq["Beltway1"]

    if args.sanity_check:
        sc = run_sanity_check(dR_cal_bw)
        print(json.dumps(sc, indent=2))
        return

    if args.run_all:
        sc = run_sanity_check(dR_cal_bw)
        if not (0.45 <= sc["without_cal"]["all_vert_rmse_m"] <= 0.65 and sc["with_cal"]["all_vert_rmse_m"] < 1e-6):
            print("SANITY CHECK FAILED:", json.dumps(sc, indent=2))
            raise SystemExit(1)

        gt_cache = {seq: load_gt_seq(seq) for seq in SEQS}
        modes = {}
        for mode_name, apply_cal in [("raw", False), ("cal", True)]:
            seq_dict = {}
            for seq in SEQS:
                dR_cal = dR_cal_by_seq[seq]
                cfg_dict = {}
                for cfg_name, cfg_root in CONFIGS_10:
                    rep_results = {}
                    for r in REPS:
                        rd = cfg_root / seq / f"rep{r}"
                        res = analyze_run(seq, gt_cache[seq], dR_cal, rd, apply_cal=apply_cal)
                        if res is not None:
                            rep_results[f"rep{r}"] = res
                    if rep_results:
                        cfg_dict[cfg_name] = aggregate_reps(rep_results)
                seq_dict[seq] = {"configs": cfg_dict}
            modes[mode_name] = seq_dict

        parity = verify_against_prev(modes["raw"])

        # Criterion evaluation: Beltway1, ge300m clean (excl frame 438), cal
        b_cal = modes["cal"]["Beltway1"]["configs"]
        c0_v_rmse = b_cal["C0"]["summary"]["vert_ge300m_clean_rmse_mean_m"]
        afull_v_rmse = b_cal["A_FULL"]["summary"]["vert_ge300m_clean_rmse_mean_m"]
        anotr_v_rmse = b_cal["A_MAP_STEP_NOTR"]["summary"]["vert_ge300m_clean_rmse_mean_m"]
        thresh_rmse = round(c0_v_rmse * 1.05, 6)
        h_cal_holds = (afull_v_rmse <= c0_v_rmse * 1.05) and (anotr_v_rmse <= c0_v_rmse * 1.05)

        out_path = args.out
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out = {
            "host": "9950x",
            "gt_cal": args.gt_cal,
            "note": "Step 1 RPE recomputation with per-sequence extrinsic dR_cal (R_est_G = R_est_L @ dR_cal).",
            "dR_cal": dR_cal_bw.tolist(),
            "dR_cal_by_seq": {seq: mat.tolist() for seq, mat in dR_cal_by_seq.items()},
            "sanity_check": sc,
            "parity_vs_e5_A_rpe_segments": parity,
            "criterion_eval_beltway1_ge300m_clean_cal": {
                "C0_vert_rmse_m": c0_v_rmse,
                "threshold_1p05x_m": thresh_rmse,
                "A_FULL_vert_rmse_m": afull_v_rmse,
                "A_MAP_STEP_NOTR_vert_rmse_m": anotr_v_rmse,
                "H_cal_holds": h_cal_holds,
                "verdict": "H_cal 成立" if h_cal_holds else "H_cal 不成立（钩子有内在代价）",
            },
            "modes": modes,
        }
        text = json.dumps(out, indent=2) + "\n"
        out_path.write_text(text)
        sha = hashlib.sha256(text.encode("utf-8")).hexdigest()
        (out_path.with_suffix(".json.sha256")).write_text(f"{sha}  {out_path.name}\n")
        print(f"Wrote {out_path} (sha256={sha})")
        return

    # Single-mode run (--cal or raw)
    gt_cache = {seq: load_gt_seq(seq) for seq in SEQS}
    out = {"host": "9950x", "gt_cal": args.gt_cal, "apply_cal": args.cal, "sequences": {}}
    for seq in SEQS:
        dR_cal = dR_cal_by_seq[seq]
        cfg_dict = {}
        for cfg_name, cfg_root in CONFIGS_10:
            rep_results = {}
            for r in REPS:
                rd = cfg_root / seq / f"rep{r}"
                res = analyze_run(seq, gt_cache[seq], dR_cal, rd, apply_cal=args.cal)
                if res is not None:
                    rep_results[f"rep{r}"] = res
            if rep_results:
                cfg_dict[cfg_name] = aggregate_reps(rep_results)
        out["sequences"][seq] = {"configs": cfg_dict}
    print(json.dumps({seq: {k: v["summary"] for k, v in out["sequences"][seq]["configs"].items()} for seq in SEQS}, indent=2))

if __name__ == "__main__":
    main()
