#!/usr/bin/env python3
"""E2 offline subset registration driver, calibration runner, GT jitter writer, and blind smoke reporter.

BLINDNESS GUARANTEE:
  This script NEVER computes, prints, or plots any statistics on real-data rotation errors `e`.
  Real-data `e` is only written to registrations.csv by the C++ binary.
"""
import argparse
import csv
import json
import math
import pathlib
import resource
import subprocess
import sys
import time
from collections import defaultdict

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
DATA_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
BUILD_BIN = REPO_ROOT / "outputs" / "e2" / "build" / "e2_reg_cli"

# Actual FAST-LIO2 parameters verified from configs/odyssey/fastlio2_odyssey.{yaml,launch}
FASTLIO_PARAMS = {
    "filter_size_surf": 0.5,
    "filter_size_map": 0.5,
    "point_filter_num": 4,
    "blind": 2.0,
    "det_range": 150.0,
    "feature_extract_enable": 0,
    "map_window_frames": 300,
    "gn_max_iters": 10,
    "gn_conv_trans_m": 1e-3,
    "gn_conv_rot_rad": 5e-5,
}

# Initial pitch offset (deg) from experiments/gt-pitch-offset/REPORT.md
GT_PITCH_OFFSET_INIT_DEG = {
    "Beltway1": 0.33,
    "ParkingGarage1": 0.36,
}

DEV_SEQS = ("Beltway1", "ParkingGarage1")


def skew(v: np.ndarray) -> np.ndarray:
    return np.array([
        [0.0, -v[2], v[1]],
        [v[2], 0.0, -v[0]],
        [-v[1], v[0], 0.0],
    ], dtype=np.float64)


def exp_so3(w: np.ndarray) -> np.ndarray:
    th = float(np.linalg.norm(w))
    if th < 1e-10:
        W = skew(w)
        return np.eye(3) + W + 0.5 * (W @ W)
    K = skew(w / th)
    return np.eye(3) + math.sin(th) * K + (1.0 - math.cos(th)) * (K @ K)


def log_so3(R: np.ndarray) -> np.ndarray:
    c = float(np.clip(0.5 * (np.trace(R) - 1.0), -1.0, 1.0))
    th = math.acos(c)
    v = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]], dtype=np.float64)
    if th < 1e-7:
        return 0.5 * v * (1.0 + th * th / 6.0)
    return (th / (2.0 * math.sin(th))) * v


def rot_to_quat_xyzw(R: np.ndarray) -> np.ndarray:
    tr = float(R[0, 0] + R[1, 1] + R[2, 2])
    if tr > 0.0:
        s = 2.0 * math.sqrt(tr + 1.0)
        qw = 0.25 * s
        qx = (R[2, 1] - R[1, 2]) / s
        qy = (R[0, 2] - R[2, 0]) / s
        qz = (R[1, 0] - R[0, 1]) / s
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = 2.0 * math.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2])
        qw = (R[2, 1] - R[1, 2]) / s
        qx = 0.25 * s
        qy = (R[0, 1] + R[1, 0]) / s
        qz = (R[0, 2] + R[2, 0]) / s
    elif R[1, 1] > R[2, 2]:
        s = 2.0 * math.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2])
        qw = (R[0, 2] - R[2, 0]) / s
        qx = (R[0, 1] + R[1, 0]) / s
        qy = 0.25 * s
        qz = (R[1, 2] + R[2, 1]) / s
    else:
        s = 2.0 * math.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1])
        qw = (R[1, 0] - R[0, 1]) / s
        qx = (R[0, 2] + R[2, 0]) / s
        qy = (R[1, 2] + R[2, 1]) / s
        qz = 0.25 * s
    q = np.array([qx, qy, qz, qw], dtype=np.float64)
    return q / np.linalg.norm(q)


def align_vec_to_z(g_vec: np.ndarray) -> np.ndarray:
    g = g_vec / np.linalg.norm(g_vec)
    z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    v = np.cross(g, z)
    s = float(np.linalg.norm(v))
    c = float(np.dot(g, z))
    if s < 1e-12:
        return np.eye(3) if c > 0 else np.diag([1.0, -1.0, -1.0])
    vx = skew(v)
    return np.eye(3) + vx + (vx @ vx) * ((1.0 - c) / (s * s))


def load_imu_txt(path: pathlib.Path):
    ts_ns, gyr, acc = [], [], []
    with open(path, "r") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 17:
                continue
            ts_ns.append(int(parts[0]))
            gyr.append((float(parts[8]), float(parts[9]), float(parts[10])))
            acc.append((float(parts[14]), float(parts[15]), float(parts[16])))
    ts_ns = np.asarray(ts_ns, dtype=np.int64)
    dt = np.diff(ts_ns).astype(np.float64) * 1e-9
    return {
        "ts_ns": ts_ns,
        "t_s": ts_ns.astype(np.float64) * 1e-9,
        "gyr": np.asarray(gyr, dtype=np.float64),
        "acc": np.asarray(acc, dtype=np.float64),
        "fs": float(1.0 / np.median(dt)),
    }


def load_gt_and_flags(seq_dir: pathlib.Path):
    ts_ns = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
    ts = ts_ns.astype(np.float64) * 1e-9
    gt_raw = np.loadtxt(seq_dir / "refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
    R_gt = gt_raw[:, :, :3]
    p_gt = gt_raw[:, :, 3].copy()

    # E2 v4 (Claude): repair known GT position *steps* (persisting offsets, not spikes), otherwise every map
    # built across the step has a double layer for the next map_window frames. Edge e = between frames e and e+1.
    KNOWN_STEPS = {"Beltway1": 438, "ParkingGarage1": 485}
    step_edges = []
    if seq_dir.name in KNOWN_STEPS:
        e = KNOWN_STEPS[seq_dir.name]
        excess = (p_gt[e + 1] - p_gt[e]) - 0.5 * ((p_gt[e] - p_gt[e - 1]) + (p_gt[e + 2] - p_gt[e + 1]))
        p_gt[e + 1:] -= excess
        step_edges.append(e)
        print(f"[gt] repaired GT step at edge {e}: excess {np.round(excess, 4).tolist()} m", flush=True)

    ref_imu = load_imu_txt(seq_dir / "refsys/imu.txt")
    v_w = np.gradient(p_gt, ts, axis=0)
    a_w = np.gradient(v_w, ts, axis=0)
    idx = np.clip(np.searchsorted(ref_imu["t_s"], ts), 0, len(ref_imu["t_s"]) - 1)
    g_world = (np.einsum("nij,nj->ni", R_gt, ref_imu["acc"][idx]) - a_w).mean(0)
    R_level = align_vec_to_z(g_world)
    p_lvl = (R_level @ p_gt.T).T
    R_lvl = np.einsum("ij,njk->nik", R_level, R_gt)
    speed = np.linalg.norm(v_w, axis=1)

    # Detect GT jump frames (dp > 5 m, d_ang > 15 deg, or dt > 0.25 s)
    dp = np.linalg.norm(np.diff(p_gt, axis=0), axis=1)
    dt = np.diff(ts)
    dR = np.einsum("nji,njk->nik", R_gt[:-1], R_gt[1:])
    tr = np.clip((np.trace(dR, axis1=1, axis2=2) - 1.0) * 0.5, -1.0, 1.0)
    d_ang_deg = np.degrees(np.arccos(tr))
    jump_edges = np.unique(np.r_[np.where((dp > 5.0) | (d_ang_deg > 15.0) | (dt > 0.25))[0], step_edges]).astype(int)  # v4: + known steps
    jump_pm2 = np.zeros(len(ts), dtype=np.int32)
    for je in jump_edges:
        lo = max(0, int(je) - 2)
        hi = min(len(ts) - 1, int(je) + 3)
        jump_pm2[lo : hi + 1] = 1

    low_speed = (speed < 1.0).astype(np.int32)
    return {
        "ts_ns": ts_ns,
        "ts": ts,
        "p_lvl": p_lvl,
        "R_lvl": R_lvl,
        "p_raw": p_gt,
        "R_raw": R_gt,
        "speed": speed,
        "is_gt_jump_pm2": jump_pm2,
        "is_low_speed": low_speed,
        "jump_edges": jump_edges.tolist(),
    }


def write_poses_and_flags(seq: str, map_pose_source: str, out_dir: pathlib.Path, gt: dict):
    poses_path = out_dir / "_poses.txt"
    flags_path = out_dir / "_frame_flags.txt"
    ts_path = DATA_ROOT / seq / "metadata/lidar_timestamps.txt"

    with open(flags_path, "w") as fh:
        fh.write("# frame_idx is_gt_jump_pm2 is_low_speed speed_mps\n")
        for i in range(len(gt["ts_ns"])):
            fh.write(f"{i} {int(gt['is_gt_jump_pm2'][i])} {int(gt['is_low_speed'][i])} {gt['speed'][i]:.6f}\n")

    if map_pose_source == "gt":
        with open(poses_path, "w") as fh:
            fh.write("# t tx ty tz qx qy qz qw\n")
            for i in range(len(gt["ts"])):
                p = gt["p_lvl"][i]
                q = rot_to_quat_xyzw(gt["R_lvl"][i])
                fh.write(f"{gt['ts'][i]:.9f} {p[0]:.9f} {p[1]:.9f} {p[2]:.9f} "
                         f"{q[0]:.12f} {q[1]:.12f} {q[2]:.12f} {q[3]:.12f}\n")
    elif map_pose_source == "lio":
        states_csv = REPO_ROOT / "outputs/step1/C0_base" / seq / "rep1/states.csv"
        if not states_csv.exists():
            raise FileNotFoundError(f"Missing LIO states.csv: {states_csv}")
        std_csv = out_dir / "lio_posterior_std.csv"
        with open(states_csv, "r") as fin, open(poses_path, "w") as fp, open(std_csv, "w") as fs:
            fp.write("# t tx ty tz qx qy qz qw\n")
            fs.write("lidar_beg_time,lidar_end_time,std_rot_x,std_rot_y,std_rot_z,std_pos_x,std_pos_y,std_pos_z\n")
            for line in fin:
                parts = line.strip().split(",")
                if len(parts) != 110:
                    continue
                vals = [float(v) for v in parts]
                if not all(math.isfinite(v) for v in vals):
                    continue
                t_beg = vals[0]
                t_end = vals[1]
                px, py, pz = vals[35], vals[36], vals[37]
                qx, qy, qz, qw = vals[38], vals[39], vals[40], vals[41]
                qn = math.sqrt(qx * qx + qy * qy + qz * qz + qw * qw)
                qx, qy, qz, qw = qx / qn, qy / qn, qz / qn, qw / qn
                fp.write(f"{t_end:.9f} {px:.9f} {py:.9f} {pz:.9f} {qx:.12f} {qy:.12f} {qz:.12f} {qw:.12f}\n")
                sp = [math.sqrt(max(vals[84 + j], 0.0)) for j in range(3)]
                sr = [math.sqrt(max(vals[87 + j], 0.0)) for j in range(3)]
                fs.write(f"{t_beg:.9f},{t_end:.9f},{sr[0]:.10e},{sr[1]:.10e},{sr[2]:.10e},"
                         f"{sp[0]:.10e},{sp[1]:.10e},{sp[2]:.10e}\n")
    else:
        raise ValueError(f"Unsupported map_pose_source: {map_pose_source}")
    return poses_path, flags_path, ts_path


def get_git_commit() -> str:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"], stderr=subprocess.DEVNULL
        )
        return out.decode().strip()
    except Exception:
        return "unknown"


def cmd_run(args):
    seq_dir = DATA_ROOT / args.seq
    out_dir = REPO_ROOT / "outputs/e2" / args.seq / args.condition
    out_dir.mkdir(parents=True, exist_ok=True)

    gt = load_gt_and_flags(seq_dir)
    poses_path, flags_path, ts_path = write_poses_and_flags(args.seq, args.map_pose_source, out_dir, gt)

    ext_r = args.ext_roll_deg if args.use_extrinsic else 0.0
    ext_p = (args.ext_pitch_deg if args.ext_pitch_deg is not None else GT_PITCH_OFFSET_INIT_DEG[args.seq]) if args.use_extrinsic else 0.0
    ext_y = args.ext_yaw_deg if args.use_extrinsic else 0.0

    out_csv = out_dir / "registrations.csv"
    cmd = [
        str(BUILD_BIN),
        "--mode", "run",
        "--seq-dir", str(seq_dir),
        "--poses", str(poses_path),
        "--timestamps", str(ts_path),
        "--frame-flags", str(flags_path),
        "--out-csv", str(out_csv),
        "--data-mode", args.data_mode,
        "--map-pose-source", args.map_pose_source,
        "--start-frame", str(args.start_frame),
        "--end-frame", str(args.end_frame),
        "--step", str(args.step),
        "--map-window", str(FASTLIO_PARAMS["map_window_frames"]),
        "--dt-ms", str(args.dt_ms),
        "--ext-roll-deg", str(ext_r),
        "--ext-pitch-deg", str(ext_p),
        "--ext-yaw-deg", str(ext_y),
        "--point-filter-num", str(FASTLIO_PARAMS["point_filter_num"]),
        "--blind", str(FASTLIO_PARAMS["blind"]),
        "--det-range", str(FASTLIO_PARAMS["det_range"]),
        "--filter-size-surf", str(args.filter_size_surf if args.filter_size_surf is not None else FASTLIO_PARAMS["filter_size_surf"]),
        "--filter-size-map", str(args.filter_size_map if args.filter_size_map is not None else FASTLIO_PARAMS["filter_size_map"]),
        "--seed", str(args.seed),
        "--threads", str(min(8, max(1, args.threads))),
    ]
    if args.freeze_normals:
        cmd.append("--freeze-normals")
    if args.corner_filter:
        cmd.append("--corner-filter")
    if args.intra_half_maps:
        cmd.append("--intra-half-maps")
    if args.shared_translation:
        cmd.append("--shared-translation")
    if args.max_range is not None:
        cmd.extend(["--max-range", str(args.max_range)])
    if args.cone_delta_deg is not None:
        cmd.extend(["--cone-delta-deg", str(args.cone_delta_deg)])
    if args.map_tilt_deg is not None:
        cmd.extend(["--map-tilt-deg", str(args.map_tilt_deg[0]), str(args.map_tilt_deg[1])])
    t0 = time.monotonic()
    subprocess.run(cmd, check=True)
    wall_s = time.monotonic() - t0
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    peak_rss_mb = ru.ru_maxrss / 1024.0

    meta = {
        "seq": args.seq,
        "condition": args.condition,
        "map_pose_source": args.map_pose_source,
        "data_mode": args.data_mode,
        "start_frame": args.start_frame,
        "end_frame": args.end_frame,
        "step": args.step,
        "use_extrinsic": bool(args.use_extrinsic),
        "dt_ms": args.dt_ms,
        "ext_roll_deg": ext_r,
        "ext_pitch_deg": ext_p,
        "ext_yaw_deg": ext_y,
        "seed": args.seed,
        "threads": min(8, max(1, args.threads)),
        "git_commit": get_git_commit(),
        "fastlio_params": FASTLIO_PARAMS,
        "filter_size_surf": args.filter_size_surf if args.filter_size_surf is not None else FASTLIO_PARAMS["filter_size_surf"],
        "filter_size_map": args.filter_size_map if args.filter_size_map is not None else FASTLIO_PARAMS["filter_size_map"],
        "freeze_normals": bool(args.freeze_normals),
        "corner_filter": bool(args.corner_filter),
        "intra_half_maps": bool(args.intra_half_maps),
        "shared_translation": bool(args.shared_translation),
        "max_range": args.max_range,
        "cone_delta_deg": args.cone_delta_deg,
        "map_tilt_deg": list(args.map_tilt_deg) if args.map_tilt_deg is not None else None,
        "gt_timestamp_convention": "scan_start (t_rel=0), verified via refsys gyro cross-correlation (lag ~0 ms, r>0.999)",
        "t_err_frame": "body_frame: R_ref^T * (t_est - p_ref)",
        "gt_jump_edges": gt["jump_edges"],
        "wall_s": round(wall_s, 3),
        "child_peak_rss_mb": round(peak_rss_mb, 2),
    }
    (out_dir / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"[run_e2] Done {args.seq}/{args.condition} ({args.data_mode}) in {wall_s:.1f}s, peak_rss={peak_rss_mb:.1f}MB")


def cmd_calibrate(args):
    seq_dir = DATA_ROOT / args.seq
    out_dir = REPO_ROOT / "outputs/e2" / args.seq / args.condition
    out_dir.mkdir(parents=True, exist_ok=True)

    gt = load_gt_and_flags(seq_dir)
    poses_path, _, ts_path = write_poses_and_flags(args.seq, "gt", out_dir, gt)
    init_p = args.init_pitch_deg if args.init_pitch_deg is not None else GT_PITCH_OFFSET_INIT_DEG[args.seq]
    out_csv = out_dir / "calibration_curve.csv"

    cmd = [
        str(BUILD_BIN),
        "--mode", "calibrate",
        "--seq-dir", str(seq_dir),
        "--poses", str(poses_path),
        "--timestamps", str(ts_path),
        "--out-csv", str(out_csv),
        "--start-frame", str(args.start_frame),
        "--end-frame", str(args.end_frame),
        "--step", str(args.step),
        "--map-window", str(FASTLIO_PARAMS["map_window_frames"]),
        "--init-pitch-deg", str(init_p),
        "--cal-passes", str(args.cal_passes),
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
        "seq": args.seq,
        "start_frame": args.start_frame,
        "end_frame": args.end_frame,
        "step": args.step,
        "init_pitch_deg": init_p,
        "cal_passes": args.cal_passes,
        "best": best_row,
        "wall_s": round(wall_s, 2),
        "git_commit": get_git_commit(),
        "fastlio_params": FASTLIO_PARAMS,
    }
    (out_dir / "calibration_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


def cmd_gt_jitter(args):
    """Integrate refsys 200 Hz gyro (60 s sliding mean debiased, Kabsch R_L_G) vs GT increments.
    ONLY writes sequence CSV; does NOT compute or print jitter statistics.
    """
    seq_dir = DATA_ROOT / args.seq
    out_dir = REPO_ROOT / "outputs/e2" / args.seq / args.condition
    out_dir.mkdir(parents=True, exist_ok=True)

    ts_ns = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
    ts = ts_ns.astype(np.float64) * 1e-9
    gt_raw = np.loadtxt(seq_dir / "refsys/lidar_poses_ref.txt").reshape(-1, 3, 4)
    R_gt = gt_raw[:, :, :3]

    imu = load_imu_txt(seq_dir / "refsys/imu.txt")
    t_imu = imu["t_s"]
    gyr = imu["gyr"]
    n_imu = len(t_imu)

    # 60 s sliding mean gyro bias removal
    win = max(1, int(round(60.0 * imu["fs"])))
    half = win // 2
    csum = np.vstack([np.zeros((1, 3)), np.cumsum(gyr, axis=0)])
    i_idx = np.arange(n_imu)
    lo = np.maximum(0, i_idx - half)
    hi = np.minimum(n_imu, i_idx + half + 1)
    bias_60s = (csum[hi] - csum[lo]) / (hi - lo)[:, None]
    gyr_deb = gyr - bias_60s

    n_pairs = len(ts) - 1
    dtheta_gt = np.zeros((n_pairs, 3), dtype=np.float64)
    dtheta_gyr = np.zeros((n_pairs, 3), dtype=np.float64)
    dR_gyr_list = []

    for k in range(n_pairs):
        t0, t1 = ts[k], ts[k + 1]
        dR_gt = R_gt[k].T @ R_gt[k + 1]
        dtheta_gt[k] = log_so3(dR_gt)

        j0 = int(np.searchsorted(t_imu, t0, side="left"))
        j1 = int(np.searchsorted(t_imu, t1, side="right"))
        dR_g = np.eye(3)
        if j1 - j0 >= 2:
            # Integrate over exact [t0, t1] interval using linear boundary interpolation
            s_idx = max(0, j0 - 1)
            e_idx = min(n_imu - 1, j1)
            t_seg = t_imu[s_idx : e_idx + 1]
            w_seg = gyr_deb[s_idx : e_idx + 1]
            # Clip ends to [t0, t1]
            w0 = np.array([np.interp(t0, t_seg, w_seg[:, a]) for a in range(3)])
            w1 = np.array([np.interp(t1, t_seg, w_seg[:, a]) for a in range(3)])
            mid_mask = (t_seg > t0) & (t_seg < t1)
            t_pts = np.concatenate([[t0], t_seg[mid_mask], [t1]])
            w_pts = np.vstack([w0, w_seg[mid_mask], w1])
            for m in range(len(t_pts) - 1):
                dt_m = t_pts[m + 1] - t_pts[m]
                if dt_m > 0.0:
                    dR_g = dR_g @ exp_so3(0.5 * (w_pts[m] + w_pts[m + 1]) * dt_m)
        dR_gyr_list.append(dR_g)
        dtheta_gyr[k] = log_so3(dR_g)

    # Kabsch method: find R_L_G such that R_L_G @ dtheta_gyr ~= dtheta_gt
    mask = np.linalg.norm(dtheta_gt, axis=1) > 0.005
    if np.sum(mask) < 10:
        mask = np.ones(n_pairs, dtype=bool)
    H = dtheta_gyr[mask].T @ dtheta_gt[mask]
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, np.linalg.det(Vt.T @ U.T)])
    R_L_G = Vt.T @ D @ U.T

    out_csv = out_dir / "gt_jitter.csv"
    with open(out_csv, "w") as fh:
        fh.write("frame_idx,ts_ns,dt_s,diff_roll_rad,diff_pitch_rad,diff_yaw_rad\n")
        for k in range(n_pairs):
            dR_gt = R_gt[k].T @ R_gt[k + 1]
            dR_gyr_L = R_L_G @ dR_gyr_list[k] @ R_L_G.T
            diff = log_so3(dR_gt.T @ dR_gyr_L)
            fh.write(f"{k},{int(ts_ns[k])},{ts[k+1]-ts[k]:.9f},{diff[0]:.10e},{diff[1]:.10e},{diff[2]:.10e}\n")

    kabsch_rotvec_deg = np.degrees(log_so3(R_L_G)).tolist()
    meta = {
        "seq": args.seq,
        "n_pairs": n_pairs,
        "imu_fs_hz": round(imu["fs"], 3),
        "bias_window_s": 60.0,
        "kabsch_n_frames": int(np.sum(mask)),
        "kabsch_R_L_G": R_L_G.tolist(),
        "kabsch_rotvec_deg": kabsch_rotvec_deg,
        "git_commit": get_git_commit(),
    }
    (out_dir / "gt_jitter_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"[gt_jitter] Wrote {n_pairs} rows to {out_csv} (kabsch_rotvec_deg={[round(x, 3) for x in kabsch_rotvec_deg]})")


def _compute_cov_stats(rows_by_frame, axis_key: str, n_boot: int = 4000, block_len: int = 50, seed: int = 12345):
    """Compute b_hat, median a_hat, gamma_2000 and block-bootstrap 95% CI on synthetic control rows."""
    frames = sorted(rows_by_frame.keys())
    if len(frames) < 10:
        return None
    # Collect subset IDs present in >= 80% of frames
    sub_counts = defaultdict(int)
    for f in frames:
        for sid in rows_by_frame[f]:
            sub_counts[sid] += 1
    sids = sorted([s for s, c in sub_counts.items() if c >= 0.8 * len(frames)])
    if len(sids) < 2:
        return None

    # Build matrix E (n_frames x K) and M (n_frames x K)
    E = np.full((len(frames), len(sids)), np.nan, dtype=np.float64)
    M = np.full((len(frames), len(sids)), np.nan, dtype=np.float64)
    for fi, f in enumerate(frames):
        for si, sid in enumerate(sids):
            if sid in rows_by_frame[f]:
                E[fi, si] = rows_by_frame[f][sid][axis_key]
                M[fi, si] = rows_by_frame[f][sid]["n_eff"]

    def _est(E_sub, M_sub):
        # Demean each subset column
        Ec = E_sub - np.nanmean(E_sub, axis=0, keepdims=True)
        K = Ec.shape[1]
        covs = []
        for i in range(K):
            for j in range(i + 1, K):
                valid = np.isfinite(Ec[:, i]) & np.isfinite(Ec[:, j])
                if np.sum(valid) > 5:
                    covs.append(np.cov(Ec[valid, i], Ec[valid, j], ddof=1)[0, 1])
        if not covs:
            return np.nan, np.nan, np.nan
        b_hat = float(np.mean(covs))
        # Per-frame a_k = (m_k / 2) * mean_{i!=j} (e_i(k) - e_j(k))^2
        a_ks = []
        for fi in range(E_sub.shape[0]):
            v = np.isfinite(Ec[fi]) & np.isfinite(M_sub[fi])
            if np.sum(v) >= 2:
                vals = Ec[fi, v]
                mk = float(np.mean(M_sub[fi, v]))
                diffs2 = []
                for i in range(len(vals)):
                    for j in range(i + 1, len(vals)):
                        diffs2.append((vals[i] - vals[j]) ** 2)
                a_ks.append(0.5 * mk * float(np.mean(diffs2)))
        a_med = float(np.median(a_ks)) if a_ks else np.nan
        gamma_2000 = 1.0 + 2000.0 * b_hat / a_med if (a_med and a_med > 0) else np.nan
        return b_hat, a_med, gamma_2000

    b_hat, a_med, g2000 = _est(E, M)
    rng = np.random.default_rng(seed)
    n_f = len(frames)
    n_blocks = max(1, (n_f + block_len - 1) // block_len)
    g_boot = []
    b_boot = []
    for _ in range(n_boot):
        starts = rng.integers(0, max(1, n_f - block_len + 1), size=n_blocks)
        idx = np.concatenate([np.arange(s, min(n_f, s + block_len)) for s in starts])[:n_f]
        bb, _, gg = _est(E[idx], M[idx])
        if math.isfinite(gg):
            g_boot.append(gg)
            b_boot.append(bb)
    g_ci = [float(np.percentile(g_boot, 2.5)), float(np.percentile(g_boot, 97.5))] if g_boot else [np.nan, np.nan]
    b_ci = [float(np.percentile(b_boot, 2.5)), float(np.percentile(b_boot, 97.5))] if b_boot else [np.nan, np.nan]
    return {
        "n_frames": n_f,
        "K": len(sids),
        "b_hat": b_hat,
        "b_hat_ci95": b_ci,
        "a_med": a_med,
        "gamma_2000": g2000,
        "gamma_2000_ci95": g_ci,
    }


def cmd_smoke_report(args):
    """Report ONLY health metrics + CTRL_SYN + CTRL_POS results. NEVER reads real-data `e`."""
    base = REPO_ROOT / "outputs/e2" / args.seq
    report = {"seq": args.seq, "health": {}, "ctrl_syn": {}, "ctrl_pos": {}}

    # 1. Health check across conditions (NEVER reads e_roll/e_pitch/e_yaw for real!)
    for cond in args.health_conditions:
        csv_path = base / cond / "registrations.csv"
        if not csv_path.exists():
            continue
        by_var = defaultdict(lambda: {"total": 0, "failed": 0, "n_eff": [], "n_iters": []})
        with open(csv_path, "r") as fh:
            for row in csv.DictReader(fh):
                v = row["variant"]
                if v == "RAND":
                    v = "RAND_" + row["subset_id"].split("_")[0]
                d = by_var[v]
                d["total"] += 1
                d["failed"] += int(row["failed"])
                d["n_eff"].append(int(row["n_eff"]))
                d["n_iters"].append(int(row["n_iters"]))
        meta_p = base / cond / "meta.json"
        meta = json.loads(meta_p.read_text()) if meta_p.exists() else {}
        h_summary = {
            "wall_s": meta.get("wall_s"),
            "peak_rss_mb": meta.get("child_peak_rss_mb"),
            "variants": {},
        }
        for v, d in sorted(by_var.items()):
            arr = np.asarray(d["n_eff"], dtype=np.float64)
            h_summary["variants"][v] = {
                "n_rows": d["total"],
                "fail_rate": round(d["failed"] / max(1, d["total"]), 4),
                "n_eff_p10": int(np.percentile(arr, 10)),
                "n_eff_p50": int(np.percentile(arr, 50)),
                "n_eff_p90": int(np.percentile(arr, 90)),
                "mean_iters": round(float(np.mean(d["n_iters"])), 2),
            }
        report["health"][cond] = h_summary

    # 2. CTRL_SYN analysis
    if args.ctrl_syn_cond:
        syn_csv = base / args.ctrl_syn_cond / "registrations.csv"
        groups = defaultdict(lambda: defaultdict(dict))
        with open(syn_csv, "r") as fh:
            for row in csv.DictReader(fh):
                assert row["data_mode"] == "ctrl_syn", "BLINDNESS GUARD: expected ctrl_syn!"
                if int(row["failed"]) == 1:
                    continue
                v = row["variant"]
                sid = row["subset_id"]
                if v == "RAND":
                    m_tag = sid.split("_")[0]
                    v_key = f"RAND_{m_tag}"
                elif v in ("SECT", "SECT_OE", "FIXASSOC"):
                    v_key = v
                else:
                    continue
                groups[v_key][int(row["frame_idx"])][sid] = {
                    "e_roll": float(row["e_roll"]),
                    "e_pitch": float(row["e_pitch"]),
                    "n_eff": int(row["n_eff"]),
                }
        for v_key in sorted(groups.keys()):
            report["ctrl_syn"][v_key] = {
                "roll": _compute_cov_stats(groups[v_key], "e_roll"),
                "pitch": _compute_cov_stats(groups[v_key], "e_pitch"),
            }

    # 3. CTRL_POS analysis
    for cond, sigma_deg in args.ctrl_pos_specs:
        pos_csv = base / cond / "registrations.csv"
        sigma_rad = math.radians(sigma_deg)
        full_e = {"roll": [], "pitch": [], "yaw": []}
        full_inj = {"roll": [], "pitch": [], "yaw": []}
        sect_oe = defaultdict(dict)
        rand_half = defaultdict(dict)
        with open(pos_csv, "r") as fh:
            for row in csv.DictReader(fh):
                assert row["data_mode"].startswith("ctrl_pos_"), "BLINDNESS GUARD: expected ctrl_pos!"
                if int(row["failed"]) == 1:
                    continue
                v = row["variant"]
                sid = row["subset_id"]
                fidx = int(row["frame_idx"])
                if v == "FULL":
                    full_e["roll"].append(float(row["e_roll"]))
                    full_e["pitch"].append(float(row["e_pitch"]))
                    full_e["yaw"].append(float(row["e_yaw"]))
                    full_inj["roll"].append(float(row["inj_roll"]))
                    full_inj["pitch"].append(float(row["inj_pitch"]))
                    full_inj["yaw"].append(float(row["inj_yaw"]))
                elif v == "SECT_OE":
                    sect_oe[fidx][sid] = {
                        "e_roll": float(row["e_roll"]),
                        "e_pitch": float(row["e_pitch"]),
                        "n_eff": int(row["n_eff"]),
                    }
                elif v == "RAND" and sid.startswith("mhalf_"):
                    rand_half[fidx][sid] = {
                        "e_roll": float(row["e_roll"]),
                        "e_pitch": float(row["e_pitch"]),
                        "n_eff": int(row["n_eff"]),
                    }
        pos_out = {"sigma_deg": sigma_deg, "sigma_rad_sq": sigma_rad ** 2, "full_recovery": {}, "b_hat_recovery": {}}
        for ax in ("roll", "pitch", "yaw"):
            ea = np.asarray(full_e[ax])
            ia = np.asarray(full_inj[ax])
            pos_out["full_recovery"][ax] = {
                "n_frames": len(ea),
                "corr": round(float(np.corrcoef(ea, ia)[0, 1]), 6),
                "rmse_deg": round(float(np.degrees(np.sqrt(np.mean((ea - ia) ** 2)))), 5),
                "inj_var": float(np.var(ia, ddof=1)),
            }
        for v_name, grp in (("SECT_OE", sect_oe), ("RAND_mhalf", rand_half)):
            pos_out["b_hat_recovery"][v_name] = {}
            for ax in ("roll", "pitch"):
                st = _compute_cov_stats(grp, f"e_{ax}", n_boot=1000)
                inj_var = pos_out["full_recovery"][ax]["inj_var"]
                rel_err_sample = (st["b_hat"] - inj_var) / inj_var if st else np.nan
                rel_err_nom = (st["b_hat"] - sigma_rad ** 2) / (sigma_rad ** 2) if st else np.nan
                pos_out["b_hat_recovery"][v_name][ax] = {
                    "b_hat": st["b_hat"] if st else np.nan,
                    "inj_var": inj_var,
                    "rel_err_vs_sample_inj_var": round(float(rel_err_sample), 4),
                    "rel_err_vs_nominal_sigma2": round(float(rel_err_nom), 4),
                }
        report["ctrl_pos"][cond] = pos_out

    out_json = base / "smoke_report.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


def main():
    p = argparse.ArgumentParser(description="E2 offline subset registration driver")
    sub = p.add_subparsers(dest="cmd", required=True)

    pr = sub.add_parser("run")
    pr.add_argument("--seq", choices=DEV_SEQS, required=True)
    pr.add_argument("--condition", required=True)
    pr.add_argument("--map-pose-source", choices=["gt", "lio"], default="gt")
    pr.add_argument("--data-mode", choices=["real", "ctrl_syn", "ctrl_pos_002", "ctrl_pos_005"], default="real")
    pr.add_argument("--use-extrinsic", action="store_true")
    pr.add_argument("--dt-ms", type=float, default=0.0)
    pr.add_argument("--ext-roll-deg", type=float, default=0.0)
    pr.add_argument("--ext-pitch-deg", type=float, default=None)
    pr.add_argument("--ext-yaw-deg", type=float, default=0.0)
    pr.add_argument("--start-frame", type=int, default=300)
    pr.add_argument("--end-frame", type=int, default=-1)
    pr.add_argument("--step", type=int, default=5)
    pr.add_argument("--seed", type=int, default=42)
    pr.add_argument("--threads", type=int, default=8)
    pr.add_argument("--filter-size-surf", type=float, default=None)
    pr.add_argument("--filter-size-map", type=float, default=None)
    pr.add_argument("--freeze-normals", action="store_true")
    pr.add_argument("--corner-filter", action="store_true")
    pr.add_argument("--intra-half-maps", action="store_true")
    pr.add_argument("--shared-translation", action="store_true")
    pr.add_argument("--max-range", type=float, default=None)
    pr.add_argument("--cone-delta-deg", type=float, default=None)
    pr.add_argument("--map-tilt-deg", type=float, nargs=2, metavar=("ROLL_DEG", "PITCH_DEG"), default=None)
    pr.set_defaults(func=cmd_run)

    pc = sub.add_parser("calibrate")
    pc.add_argument("--seq", choices=DEV_SEQS, required=True)
    pc.add_argument("--condition", default="calibration")
    pc.add_argument("--start-frame", type=int, default=1000)
    pc.add_argument("--end-frame", type=int, default=1995)
    pc.add_argument("--step", type=int, default=5)
    pc.add_argument("--init-pitch-deg", type=float, default=None)
    pc.add_argument("--cal-passes", type=int, default=1)
    pc.add_argument("--threads", type=int, default=8)
    pc.set_defaults(func=cmd_calibrate)

    pj = sub.add_parser("gt-jitter")
    pj.add_argument("--seq", choices=DEV_SEQS, required=True)
    pj.add_argument("--condition", default="gt_jitter")
    pj.set_defaults(func=cmd_gt_jitter)

    ps = sub.add_parser("smoke-report")
    ps.add_argument("--seq", choices=DEV_SEQS, required=True)
    ps.add_argument("--health-conditions", nargs="+", required=True)
    ps.add_argument("--ctrl-syn-cond", required=True)
    ps.add_argument("--ctrl-pos-spec", action="append", default=[],
                    help="Format: <cond>:<sigma_deg>, e.g. CTRL_POS_002_smoke:0.02")
    ps.set_defaults(func=cmd_smoke_report)

    args = p.parse_args()
    if args.cmd == "smoke-report":
        args.ctrl_pos_specs = []
        for s in args.ctrl_pos_spec:
            c, sig = s.split(":")
            args.ctrl_pos_specs.append((c, float(sig)))
    args.func(args)


if __name__ == "__main__":
    main()
