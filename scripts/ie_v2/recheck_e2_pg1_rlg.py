#!/usr/bin/env python3
"""IE-v2 T0: Read-only E2 (c, tau_int) recheck on Beltway1 and ParkingGarage1 with pure RLG reference R_rlg.

Host: 9950x (container lio-lab, /project).
Strictly reuses:
  - Frozen C++ binary: /project/outputs/e2/build/e2_reg_cli
  - Frozen pure RLG attitude reference: /project/scripts/ie3s/rlg_ref.py (build_pure_rlg_ref)
  - Original E2 GT step-repair & flags logic: /project/scripts/e2/run_e2.py (load_gt_and_flags)
  - Original E2 G3 temporal & spatial estimator: /project/scripts/analysis/e2_g3_temporal.py + e2_verdict.py

All outputs are written strictly under /project/outputs/ie_v2/t0/.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import pathlib
import resource
import subprocess
import sys
import time
from typing import Dict, List, Optional, Tuple

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "8")

REPO_ROOT = pathlib.Path("/project")
DATA_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
OUT_ROOT = REPO_ROOT / "outputs/ie_v2/t0"
E2_BIN = REPO_ROOT / "outputs/e2/build/e2_reg_cli"

sys.path.insert(0, str(REPO_ROOT / "scripts/analysis"))
sys.path.insert(0, str(REPO_ROOT / "scripts/e2"))
sys.path.insert(0, str(REPO_ROOT / "scripts/ie3s"))

import e2_verdict as V
import rlg_ref
import run_e2

ALLOWED_SEQS = ("Beltway1", "ParkingGarage1")

# Original E2 v6 M_GT_step1_v6 locked parameters (from outputs/e2/<seq>/M_GT_step1_v6/meta.json)
ORIG_E2_PARAMS = {
    "Beltway1": {
        "start_frame": 300,
        "end_frame": 2299,
        "step": 1,
        "dt_ms": 2.0,
        "ext_roll_deg": -0.1,
        "ext_pitch_deg": 0.23,
        "ext_yaw_deg": -0.2,
        "cal_start_frame": 310,
        "cal_end_frame": 1305,
        "cal_step": 5,
        "cal_init_pitch_deg": 0.33,
        "cal_passes": 1,
        "anc_t_rel_s": 160.0,
    },
    "ParkingGarage1": {
        "start_frame": 300,
        "end_frame": 2237,
        "step": 1,
        "dt_ms": 4.0,
        "ext_roll_deg": 0.0,
        "ext_pitch_deg": 0.25,
        "ext_yaw_deg": -0.2,
        "cal_start_frame": 1198,
        "cal_end_frame": 2193,
        "cal_step": 5,
        "cal_init_pitch_deg": 0.35,
        "cal_passes": 1,
        "anc_t_rel_s": 114.5,
    },
}

FASTLIO_PARAMS = dict(run_e2.FASTLIO_PARAMS)

# Exact E2 G3 temporal estimator constants (from scripts/analysis/e2_g3_temporal.py)
G3_W = 50
G3_BL = 300
G3_NB = 2000
G3_SEED = 20261206
NOMINAL_DT_S = 0.1


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_co_frame_rlg_poses(seq: str) -> Dict[str, object]:
    """Construct co-frame (p_rlg_world, R_rlg) preserving exact R_rlg and E2 GT position step repair."""
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Disallowed sequence: {seq}")
    seq_dir = DATA_ROOT / seq
    gt_e2 = run_e2.load_gt_and_flags(seq_dir)
    rlg = rlg_ref.build_pure_rlg_ref(seq, DATA_ROOT)

    t_rel = rlg["t_rel"]
    k_anc = int(np.searchsorted(t_rel, ORIG_E2_PARAMS[seq]["anc_t_rel_s"]))
    # Constant rigid world-frame rotation aligning E2 leveled world frame to R_rlg gravity-leveled world frame
    # At k_anc: Q_e2_to_rlg @ R_lvl_e2[k_anc] == R_rlg[k_anc]
    Q_e2_to_rlg = rlg["R_rlg"][k_anc] @ gt_e2["R_lvl"][k_anc].T
    # Enforce exact SO(3) via SVD
    U, _, Vt = np.linalg.svd(Q_e2_to_rlg)
    D = np.diag([1.0, 1.0, np.linalg.det(U @ Vt)])
    Q_e2_to_rlg = U @ D @ Vt

    p_rlg_world = (Q_e2_to_rlg @ gt_e2["p_lvl"].T).T
    R_rlg = rlg["R_rlg"]

    # Sanity check: compute frame-to-frame difference between R_rlg and R_lvl_e2 (in body frame)
    q_rot_deg = np.degrees(run_e2.log_so3(Q_e2_to_rlg)).tolist()

    return {
        "seq": seq,
        "gt_e2": gt_e2,
        "rlg": rlg,
        "k_anc": k_anc,
        "Q_e2_to_rlg": Q_e2_to_rlg,
        "Q_e2_to_rlg_rotvec_deg": q_rot_deg,
        "p_rlg_world": p_rlg_world,
        "R_rlg": R_rlg,
    }


def compute_rlg_step_jitter(seq: str, R_ref: np.ndarray, gt_e2: dict) -> Dict[str, float]:
    """Estimate white attitude jitter upper bound Var(r)/2 for a given R_ref vs exact 200 Hz refsys gyro integration."""
    seq_dir = DATA_ROOT / seq
    imu = run_e2.load_imu_txt(seq_dir / "refsys/imu.txt")
    t_imu = imu["t_s"]
    gyr = imu["gyr"]
    ts = gt_e2["ts"]
    n_imu = len(t_imu)

    # Integrate exact [ts[k], ts[k+1]] with linear boundary interpolation (same as run_e2.cmd_gt_jitter / gt_jitter_h)
    n_pairs = len(ts) - 1
    dR_gyr = []
    for k in range(n_pairs):
        t0, t1 = float(ts[k]), float(ts[k + 1])
        j0 = int(np.searchsorted(t_imu, t0, side="left"))
        j1 = int(np.searchsorted(t_imu, t1, side="right"))
        dR = np.eye(3)
        if j1 - j0 >= 2:
            s_idx = max(0, j0 - 1)
            e_idx = min(n_imu - 1, j1)
            t_seg = t_imu[s_idx : e_idx + 1]
            w_seg = gyr[s_idx : e_idx + 1]
            w0 = np.array([np.interp(t0, t_seg, w_seg[:, a]) for a in range(3)])
            w1 = np.array([np.interp(t1, t_seg, w_seg[:, a]) for a in range(3)])
            mid = (t_seg > t0) & (t_seg < t1)
            t_pts = np.concatenate([[t0], t_seg[mid], [t1]])
            w_pts = np.vstack([w0, w_seg[mid], w1])
            for m in range(len(t_pts) - 1):
                dt_m = t_pts[m + 1] - t_pts[m]
                if dt_m > 0.0:
                    dR = dR @ run_e2.exp_so3(0.5 * (w_pts[m] + w_pts[m + 1]) * dt_m)
        dR_gyr.append(dR)

    diffs = np.zeros((n_pairs, 3), dtype=np.float64)
    for k in range(n_pairs):
        dR_ref = R_ref[k].T @ R_ref[k + 1]
        diffs[k] = run_e2.log_so3(dR_ref.T @ dR_gyr[k])

    jump_pm2 = gt_e2["is_gt_jump_pm2"]
    valid = (jump_pm2[:-1] == 0) & (jump_pm2[1:] == 0) & np.all(np.isfinite(diffs), axis=1)
    d = diffs[valid]
    return {
        "n_pairs_valid": int(np.sum(valid)),
        "sig2_roll": float(np.var(d[:, 0]) / 2.0),
        "sig2_pitch": float(np.var(d[:, 1]) / 2.0),
        "sig2_yaw": float(np.var(d[:, 2]) / 2.0),
        "std_roll_deg": float(np.degrees(np.std(d[:, 0]))),
        "std_pitch_deg": float(np.degrees(np.std(d[:, 1]))),
    }


def write_poses_flags(seq: str, pose_mode: str, out_dir: pathlib.Path, bundle: dict) -> Tuple[pathlib.Path, pathlib.Path, pathlib.Path]:
    gt_e2 = bundle["gt_e2"]
    poses_path = out_dir / "_poses.txt"
    flags_path = out_dir / "_frame_flags.txt"
    ts_path = DATA_ROOT / seq / "metadata/lidar_timestamps.txt"

    with open(flags_path, "w") as fh:
        fh.write("# frame_idx is_gt_jump_pm2 is_low_speed speed_mps\n")
        for i in range(len(gt_e2["ts_ns"])):
            fh.write(f"{i} {int(gt_e2['is_gt_jump_pm2'][i])} {int(gt_e2['is_low_speed'][i])} {gt_e2['speed'][i]:.6f}\n")

    if pose_mode == "gt":
        p_arr, R_arr = gt_e2["p_lvl"], gt_e2["R_lvl"]
    elif pose_mode == "rlg":
        p_arr, R_arr = bundle["p_rlg_world"], bundle["R_rlg"]
    else:
        raise ValueError(f"Unsupported pose_mode: {pose_mode}")

    with open(poses_path, "w") as fh:
        fh.write("# t tx ty tz qx qy qz qw\n")
        for i in range(len(gt_e2["ts"])):
            p = p_arr[i]
            q = run_e2.rot_to_quat_xyzw(R_arr[i])
            fh.write(
                f"{gt_e2['ts'][i]:.9f} {p[0]:.9f} {p[1]:.9f} {p[2]:.9f} "
                f"{q[0]:.12f} {q[1]:.12f} {q[2]:.12f} {q[3]:.12f}\n"
            )
    return poses_path, flags_path, ts_path


def g3_stats_core(fr: np.ndarray, A: np.ndarray, B: np.ndarray, a: float, N: float, b0_sig: float, W: int = G3_W):
    """Exact copy of stats() in scripts/analysis/e2_g3_temporal.py, also returning C[0], b, c=b/a."""
    ia = {int(f): i for i, f in enumerate(fr)}
    A = A - A.mean()
    B = B - B.mean()
    C = np.zeros(W, dtype=np.float64)
    for m in range(W):
        s, n = 0.0, 0
        for i, f in enumerate(fr):
            j = ia.get(int(f) + m)
            if j is not None:
                s += A[i] * B[j] + (A[j] * B[i] if m else 0.0)
                n += 2 if m else 1
        C[m] = s / max(n, 1)
    b = float(C[0] - b0_sig)
    rho = C / C[0] if abs(C[0]) > 1e-30 else np.zeros(W)
    tau = float(1.0 + 2.0 * sum((1.0 - m / W) * rho[m] for m in range(1, W)))
    gN = float(1.0 + N * b / a)
    c_val = float(b / a)
    return gN, tau, gN * tau, 1.0 + (gN - 1.0) * tau, rho, float(C[0]), b, c_val


def load_gt_jitter_sig2(seq: str) -> Dict[str, float]:
    j_path = REPO_ROOT / "outputs/e2" / seq / "gt_jitter_hydrogen.csv"
    J = list(csv.DictReader(open(j_path)))
    out = {}
    for k in ("roll", "pitch"):
        col = "r_x" if k == "roll" else "r_y"
        x = np.array([float(r[col]) for r in J if not int(r["near_jump"])], dtype=np.float64)
        out[k] = float(np.var(x[np.isfinite(x)]) / 2.0)
    return out


def analyze_registrations_csv(
    csv_path: pathlib.Path,
    sig2_dict: Dict[str, float],
    dt_s: float = NOMINAL_DT_S,
    run_bootstrap: bool = True,
) -> dict:
    """Compute exact E2 G3 metrics (c, tau_int, gamma_N, Gamma_locked, Gamma_exact) with 300-frame block bootstrap."""
    D = V.load(str(csv_path), "real")
    rng = np.random.default_rng(G3_SEED)
    res = {"source_csv": str(csv_path), "dt_s": dt_s, "axes": {}}

    c_list, tau_s_list, b_list, a_list, gN_list = [], [], [], [], []
    # Also compute full-frame mean residual (FULL variant) as registration quality diagnostic
    fN_diag, _ = V.matrix(D, "FULL", ["full"], "e_roll")
    res_means = [float(D[("FULL", "full")][f]["res_mean"]) for f in fN_diag]
    n_effs = [float(D[("FULL", "full")][f]["n_eff"]) for f in fN_diag]
    res["full_diag"] = {
        "n_valid_frames": int(len(fN_diag)),
        "N_match_median": float(np.median(n_effs)) if n_effs else float("nan"),
        "res_mean_median_m": float(np.median(res_means)) if res_means else float("nan"),
        "res_mean_mean_m": float(np.mean(res_means)) if res_means else float("nan"),
    }

    for k, col in V.AX.items():
        sig2 = float(sig2_dict.get(k, 0.0))
        fr, E = V.matrix(D, "COMB", ["A", "B"], col)
        fa, ak, _ = V.a_hat(D, col)
        am = dict(zip(fa, ak))
        keep = np.array([f in am for f in fr])
        fr, E = fr[keep], E[keep]
        ak = np.array([am[f] for f in fr])
        fN, _ = V.matrix(D, "FULL", ["full"], col)
        N = float(np.median([float(D[("FULL", "full")][f]["n_eff"]) for f in fN]))

        a_mean = float(ak.mean())
        g = g3_stats_core(fr, E[:, 0], E[:, 1], a_mean, N, sig2, W=G3_W)
        g_nosig = g3_stats_core(fr, E[:, 0], E[:, 1], a_mean, N, 0.0, W=G3_W)

        ci_map = {}
        if run_bootstrap:
            nblk = int(np.ceil((fr[-1] - fr[0] + 1) / G3_BL))
            bid = (fr - fr[0]) // G3_BL
            bs = []
            for _ in range(G3_NB):
                pick = rng.integers(0, nblk, nblk)
                idx, ff = [], []
                for n_, p in enumerate(pick):
                    sel = np.where(bid == p)[0]
                    idx.append(sel)
                    ff.append(fr[sel] - p * G3_BL + n_ * (G3_BL + G3_W))
                idx = np.concatenate(idx)
                ff = np.concatenate(ff)
                if len(idx) < 50:
                    continue
                st_b = g3_stats_core(ff, E[idx, 0], E[idx, 1], float(ak[idx].mean()), N, sig2, W=G3_W)
                bs.append([st_b[0], st_b[1], st_b[2], st_b[3], st_b[7], st_b[1] * dt_s])
            bs = np.array(bs)
            for j, name in enumerate(("gamma_N", "tau_int_frames", "Gamma_locked", "Gamma_exact", "c", "tau_int_s")):
                ci_map[name] = [float(np.percentile(bs[:, j], 2.5)), float(np.percentile(bs[:, j], 97.5))]

        c_val = g[7]
        tau_s = g[1] * dt_s
        c_list.append(c_val)
        tau_s_list.append(tau_s)
        b_list.append(g[6])
        a_list.append(a_mean)
        gN_list.append(g[0])

        res["axes"][k] = {
            "n_frames": int(len(fr)),
            "N_match": N,
            "C0": g[5],
            "sig2_sub": sig2,
            "sig2_over_C0_pct": float(100.0 * sig2 / g[5]) if abs(g[5]) > 1e-30 else 0.0,
            "b": g[6],
            "sigma_beta_deg": float(math.degrees(math.sqrt(max(g[6], 0.0)))),
            "a": a_mean,
            "c": c_val,
            "c_ci95": ci_map.get("c"),
            "c_nosig": g_nosig[7],
            "gamma_N": g[0],
            "gamma_N_ci95": ci_map.get("gamma_N"),
            "tau_int_frames": g[1],
            "tau_int_frames_ci95": ci_map.get("tau_int_frames"),
            "tau_int_s": tau_s,
            "tau_int_s_ci95": ci_map.get("tau_int_s"),
            "Gamma_locked": g[2],
            "Gamma_locked_ci95": ci_map.get("Gamma_locked"),
            "Gamma_exact": g[3],
            "Gamma_exact_ci95": ci_map.get("Gamma_exact"),
            "rho_1_2_5_10_20_49": [float(v) for v in g[4][[1, 2, 5, 10, 20, 49]]],
        }

    c_mean = float(np.mean(c_list))
    c_geom = float(math.sqrt(c_list[0] * c_list[1])) if (c_list[0] > 0 and c_list[1] > 0) else float("nan")
    tau_mean = float(np.mean(tau_s_list))
    tau_geom = float(math.sqrt(tau_s_list[0] * tau_s_list[1])) if (tau_s_list[0] > 0 and tau_s_list[1] > 0) else float("nan")
    res["summary"] = {
        "c_mean": c_mean,
        "c_geom": c_geom,
        "tau_int_s_mean": tau_mean,
        "tau_int_s_geom": tau_geom,
        "gamma_N_mean": float(np.mean(gN_list)),
    }
    return res


def cmd_repro(args):
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    ref_g3 = json.loads((REPO_ROOT / "experiments/e2-common-mode/g3_temporal.json").read_text())
    out = {"host": "9950x", "sequences": {}, "beltway1_repro_check": {}}

    for seq in ALLOWED_SEQS:
        csv_path = REPO_ROOT / "outputs/e2" / seq / "M_GT_step1_v6/registrations.csv"
        sig2 = load_gt_jitter_sig2(seq)
        res = analyze_registrations_csv(csv_path, sig2, dt_s=NOMINAL_DT_S, run_bootstrap=True)
        # Check exact match against experiments/e2-common-mode/g3_temporal.json
        diffs = {}
        for k in ("roll", "pitch"):
            r_ref = ref_g3[f"{seq}/{k}"]
            r_cur = res["axes"][k]
            diffs[k] = {
                "gamma_N_abs_diff": abs(r_cur["gamma_N"] - r_ref["gamma_N"][0]),
                "tau_frames_abs_diff": abs(r_cur["tau_int_frames"] - r_ref["tau_int_W50"][0]),
            }
        res["vs_g3_temporal_json"] = diffs
        out["sequences"][seq] = res

    bw = out["sequences"]["Beltway1"]["summary"]
    c_ratio = bw["c_mean"] / 1.0e-3
    tau_ratio = bw["tau_int_s_mean"] / 3.0
    out["beltway1_repro_check"] = {
        "target_c": 1.0e-3,
        "measured_c_mean": bw["c_mean"],
        "measured_c_geom": bw["c_geom"],
        "c_ratio_vs_target": c_ratio,
        "c_within_pm20pct": bool(0.8 <= c_ratio <= 1.2),
        "target_tau_s": 3.0,
        "measured_tau_s_mean": bw["tau_int_s_mean"],
        "measured_tau_s_geom": bw["tau_int_s_geom"],
        "tau_ratio_vs_target": tau_ratio,
        "tau_within_pm20pct": bool(0.8 <= tau_ratio <= 1.2),
        "passed": bool(0.8 <= c_ratio <= 1.2 and 0.8 <= tau_ratio <= 1.2),
    }

    out_path = OUT_ROOT / "repro_e2_orig.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({
        "beltway1_repro_check": out["beltway1_repro_check"],
        "Beltway1_vs_g3_json": out["sequences"]["Beltway1"]["vs_g3_temporal_json"],
        "PG1_vs_g3_json": out["sequences"]["ParkingGarage1"]["vs_g3_temporal_json"],
        "PG1_orig_gt_summary": out["sequences"]["ParkingGarage1"]["summary"],
    }, indent=2))


def cmd_run(args):
    seq = args.seq
    cfg = ORIG_E2_PARAMS[seq]
    out_dir = OUT_ROOT / args.condition
    out_dir.mkdir(parents=True, exist_ok=True)

    bundle = build_co_frame_rlg_poses(seq)
    poses_path, flags_path, ts_path = write_poses_flags(seq, args.pose_mode, out_dir, bundle)

    R_used = bundle["gt_e2"]["R_lvl"] if args.pose_mode == "gt" else bundle["R_rlg"]
    jitter_info = compute_rlg_step_jitter(seq, R_used, bundle["gt_e2"])

    dt_ms = cfg["dt_ms"] if args.dt_ms is None else args.dt_ms
    ext_r = cfg["ext_roll_deg"] if args.ext_roll_deg is None else args.ext_roll_deg
    ext_p = cfg["ext_pitch_deg"] if args.ext_pitch_deg is None else args.ext_pitch_deg
    ext_y = cfg["ext_yaw_deg"] if args.ext_yaw_deg is None else args.ext_yaw_deg
    start_f = cfg["start_frame"] if args.start_frame is None else args.start_frame
    end_f = cfg["end_frame"] if args.end_frame is None else args.end_frame
    step = cfg["step"] if args.step is None else args.step

    out_csv = out_dir / "registrations.csv"
    cmd = [
        str(E2_BIN),
        "--mode", "run",
        "--seq-dir", str(DATA_ROOT / seq),
        "--poses", str(poses_path),
        "--timestamps", str(ts_path),
        "--frame-flags", str(flags_path),
        "--out-csv", str(out_csv),
        "--data-mode", "real",
        "--map-pose-source", args.pose_mode,
        "--start-frame", str(start_f),
        "--end-frame", str(end_f),
        "--step", str(step),
        "--map-window", str(FASTLIO_PARAMS["map_window_frames"]),
        "--dt-ms", str(dt_ms),
        "--ext-roll-deg", str(ext_r),
        "--ext-pitch-deg", str(ext_p),
        "--ext-yaw-deg", str(ext_y),
        "--point-filter-num", str(FASTLIO_PARAMS["point_filter_num"]),
        "--blind", str(FASTLIO_PARAMS["blind"]),
        "--det-range", str(FASTLIO_PARAMS["det_range"]),
        "--filter-size-surf", str(FASTLIO_PARAMS["filter_size_surf"]),
        "--filter-size-map", str(FASTLIO_PARAMS["filter_size_map"]),
        "--seed", "42",
        "--threads", str(min(8, max(1, args.threads))),
    ]

    t0 = time.monotonic()
    subprocess.run(cmd, check=True)
    wall_s = time.monotonic() - t0
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    peak_rss_mb = ru.ru_maxrss / 1024.0

    meta = {
        "host": "9950x",
        "seq": seq,
        "condition": args.condition,
        "pose_mode": args.pose_mode,
        "e2_bin": str(E2_BIN),
        "e2_bin_sha256": sha256_file(E2_BIN),
        "start_frame": start_f,
        "end_frame": end_f,
        "step": step,
        "dt_ms": dt_ms,
        "ext_roll_deg": ext_r,
        "ext_pitch_deg": ext_p,
        "ext_yaw_deg": ext_y,
        "seed": 42,
        "threads": min(8, max(1, args.threads)),
        "fastlio_params": FASTLIO_PARAMS,
        "k_anc": bundle["k_anc"],
        "Q_e2_to_rlg_rotvec_deg": bundle["Q_e2_to_rlg_rotvec_deg"],
        "gt_vs_rlg_rms_deg": bundle["rlg"]["gt_vs_rlg_rms_deg"],
        "gt_jump_edges": bundle["gt_e2"]["jump_edges"],
        "step_jitter_vs_exact_gyro": jitter_info,
        "wall_s": round(wall_s, 3),
        "child_peak_rss_mb": round(peak_rss_mb, 2),
    }
    (out_dir / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")

    # Immediately compute and save G3 metrics (both with jitter subtraction and raw)
    sig2_map = (
        load_gt_jitter_sig2(seq)
        if args.pose_mode == "gt"
        else {"roll": jitter_info["sig2_roll"], "pitch": jitter_info["sig2_pitch"]}
    )
    g3 = analyze_registrations_csv(out_csv, sig2_map, dt_s=NOMINAL_DT_S, run_bootstrap=True)
    (out_dir / "g3_metrics.json").write_text(json.dumps(g3, indent=2) + "\n")
    print(f"[t0-run] Done {args.condition} in {wall_s:.1f}s | c_mean={g3['summary']['c_mean']:.4e} tau_mean={g3['summary']['tau_int_s_mean']:.3f}s")


def cmd_calibrate(args):
    seq = args.seq
    cfg = ORIG_E2_PARAMS[seq]
    out_dir = OUT_ROOT / args.condition
    out_dir.mkdir(parents=True, exist_ok=True)

    bundle = build_co_frame_rlg_poses(seq)
    poses_path, _, ts_path = write_poses_flags(seq, args.pose_mode, out_dir, bundle)
    out_csv = out_dir / "calibration_curve.csv"

    cmd = [
        str(E2_BIN),
        "--mode", "calibrate",
        "--seq-dir", str(DATA_ROOT / seq),
        "--poses", str(poses_path),
        "--timestamps", str(ts_path),
        "--out-csv", str(out_csv),
        "--start-frame", str(cfg["cal_start_frame"]),
        "--end-frame", str(cfg["cal_end_frame"]),
        "--step", str(cfg["cal_step"]),
        "--map-window", str(FASTLIO_PARAMS["map_window_frames"]),
        "--init-pitch-deg", str(cfg["cal_init_pitch_deg"]),
        "--cal-passes", str(cfg["cal_passes"]),
        "--point-filter-num", str(FASTLIO_PARAMS["point_filter_num"]),
        "--blind", str(FASTLIO_PARAMS["blind"]),
        "--det-range", str(FASTLIO_PARAMS["det_range"]),
        "--filter-size-surf", str(FASTLIO_PARAMS["filter_size_surf"]),
        "--filter-size-map", str(FASTLIO_PARAMS["filter_size_map"]),
        "--threads", str(min(8, max(1, args.threads))),
    ]
    t0 = time.monotonic()
    subprocess.run(cmd, check=True)
    wall_s = time.monotonic() - t0

    best_row = None
    with open(out_csv, "r") as fh:
        for row in csv.DictReader(fh):
            if row["stage"] == "best":
                best_row = {k: (float(v) if k != "stage" else v) for k, v in row.items()}
    summary = {
        "host": "9950x",
        "seq": seq,
        "condition": args.condition,
        "pose_mode": args.pose_mode,
        "start_frame": cfg["cal_start_frame"],
        "end_frame": cfg["cal_end_frame"],
        "step": cfg["cal_step"],
        "init_pitch_deg": cfg["cal_init_pitch_deg"],
        "cal_passes": cfg["cal_passes"],
        "Q_e2_to_rlg_rotvec_deg": bundle["Q_e2_to_rlg_rotvec_deg"],
        "best": best_row,
        "wall_s": round(wall_s, 2),
    }
    (out_dir / "calibration_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


def main():
    ap = argparse.ArgumentParser(description="IE-v2 T0: E2 (c, tau_int) recheck with R_rlg")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_rep = sub.add_parser("repro")
    p_rep.set_defaults(func=cmd_repro)

    p_run = sub.add_parser("run")
    p_run.add_argument("--seq", choices=ALLOWED_SEQS, required=True)
    p_run.add_argument("--condition", required=True)
    p_run.add_argument("--pose-mode", choices=["gt", "rlg"], default="rlg")
    p_run.add_argument("--dt-ms", type=float, default=None)
    p_run.add_argument("--ext-roll-deg", type=float, default=None)
    p_run.add_argument("--ext-pitch-deg", type=float, default=None)
    p_run.add_argument("--ext-yaw-deg", type=float, default=None)
    p_run.add_argument("--start-frame", type=int, default=None)
    p_run.add_argument("--end-frame", type=int, default=None)
    p_run.add_argument("--step", type=int, default=None)
    p_run.add_argument("--threads", type=int, default=8)
    p_run.set_defaults(func=cmd_run)

    p_cal = sub.add_parser("calibrate")
    p_cal.add_argument("--seq", choices=ALLOWED_SEQS, required=True)
    p_cal.add_argument("--condition", required=True)
    p_cal.add_argument("--pose-mode", choices=["gt", "rlg"], default="rlg")
    p_cal.add_argument("--threads", type=int, default=8)
    p_cal.set_defaults(func=cmd_calibrate)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
