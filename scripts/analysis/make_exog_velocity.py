#!/usr/bin/env python3
"""Generate exogenous body-frame velocity CSV (t, vbx, vby, vbz) for VAG diagnostic runs.

Exact pushPosterior formula (matching VagGravityAnchor::pushPosterior):
  dt = t[k] - t[k - 1]
  valid iff 1e-3 < dt < 1.0
  v_b[k] = R_post[k]^T @ ((p_post[k] - p_post[k - 1]) / dt)
  t = lidar_end (for states.csv) or lidar scan timestamp (for GT refsys)

Supports two sources:
  1. --source states : From a run's states.csv (e.g. C0_base open-loop, ZERO GT).
  2. --source gt     : From sequence refsys/lidar_poses_ref.txt + metadata/lidar_timestamps.txt
                       (DIAGNOSTIC_ONLY_GT; enforces 'DIAGNOSTIC_ONLY_GT' in output filename
                       and writes explicit diagnostic-only flags in CSV header & metadata JSON).

Pure NumPy + stdlib (no scipy).
"""

import argparse
import hashlib
import json
import math
import pathlib
import sys

import numpy as np

DT_MIN = 1e-3
DT_MAX = 1.0


def quat_xyzw_to_R(q: np.ndarray) -> np.ndarray:
    """Convert quaternion array (N, 4) in Eigen coeffs order (x, y, z, w) to rotation matrices (N, 3, 3)."""
    q = np.asarray(q, dtype=np.float64)
    q = q / np.linalg.norm(q, axis=-1, keepdims=True)
    x, y, z, w = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([
        1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w),
        2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w),
        2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y),
    ], axis=-1).reshape(q.shape[:-1] + (3, 3))


def load_states_clean(states_csv: pathlib.Path) -> np.ndarray:
    """Load 110-column FAST-LIO2 states.csv, skipping truncated or non-finite rows."""
    rows = []
    skipped_malformed = 0
    with open(states_csv, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split(",")
            if len(parts) != 110:
                skipped_malformed += 1
                continue
            try:
                vals = [float(v) for v in parts]
            except ValueError:
                skipped_malformed += 1
                continue
            if all(math.isfinite(v) for v in vals):
                rows.append(vals)
            else:
                skipped_malformed += 1
    if len(rows) < 2:
        raise RuntimeError(f"Insufficient valid rows ({len(rows)}) in {states_csv}")
    return np.asarray(rows, dtype=np.float64), skipped_malformed


def compute_body_velocities(t: np.ndarray, R: np.ndarray, p: np.ndarray):
    """Exact match to VagGravityAnchor::pushPosterior velocity finite difference."""
    n = len(t)
    t_out = []
    vb_out = []
    dt_used = []
    n_skipped_dt = 0
    for k in range(1, n):
        dt = float(t[k] - t[k - 1])
        if dt > DT_MIN and dt < DT_MAX:
            dp_w = p[k] - p[k - 1]
            v_b = R[k].T @ (dp_w / dt)
            if np.all(np.isfinite(v_b)) and math.isfinite(float(t[k])):
                t_out.append(float(t[k]))
                vb_out.append(v_b)
                dt_used.append(dt)
            else:
                n_skipped_dt += 1
        else:
            n_skipped_dt += 1
    if not t_out:
        raise RuntimeError("No valid velocity rows generated (check dt range 1e-3 < dt < 1.0).")
    return (
        np.asarray(t_out, dtype=np.float64),
        np.asarray(vb_out, dtype=np.float64),
        np.asarray(dt_used, dtype=np.float64),
        n_skipped_dt,
    )


def load_gt_poses(seq_dir: pathlib.Path, gt_file: pathlib.Path = None):
    """Load 10 Hz GT poses (ts, R_gt, p_gt) from Odyssey sequence directory.

    Note: v_b = R_gt^T (p_k - p_{k-1}) / dt is invariant under any constant world-frame
    rotation (e.g., gravity-leveling R_level), because (R_level R)^T (R_level dp) = R^T dp.
    """
    ts_path = seq_dir / "metadata/lidar_timestamps.txt"
    poses_path = gt_file if gt_file is not None else (seq_dir / "refsys/lidar_poses_ref.txt")
    ts_ns = np.loadtxt(ts_path, dtype=np.int64)
    ts = ts_ns.astype(np.float64) * 1e-9
    gt_raw = np.loadtxt(poses_path, dtype=np.float64)
    T_gt = gt_raw.reshape(-1, 3, 4)
    if len(ts) != len(T_gt):
        raise RuntimeError(f"Timestamp count ({len(ts)}) != GT pose count ({len(T_gt)}) in {seq_dir}")
    return ts, T_gt[:, :, :3], T_gt[:, :, 3], poses_path


def write_exog_csv_and_meta(
    out_csv: pathlib.Path,
    t_out: np.ndarray,
    vb_out: np.ndarray,
    dt_used: np.ndarray,
    meta: dict,
):
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    is_gt = bool(meta["diagnostic_only_gt"])

    with open(out_csv, "w", encoding="utf-8") as fh:
        if is_gt:
            fh.write("# DIAGNOSTIC_ONLY_GT: true (DO NOT USE FOR ONLINE/BENCHMARK EVALUATION)\n")
        else:
            fh.write("# DIAGNOSTIC_ONLY_GT: false (zero-GT exogenous velocity from LIO states.csv)\n")
        fh.write(f"# source: {meta['source']}\n")
        fh.write(f"# seq: {meta['seq']}\n")
        fh.write("# formula: v_b = R_post^T * (p_k - p_{k-1}) / dt, valid iff 1e-3 < dt < 1.0\n")
        fh.write("t,vbx,vby,vbz\n")
        for i in range(len(t_out)):
            fh.write(
                f"{t_out[i]:.17g},{vb_out[i, 0]:.17g},{vb_out[i, 1]:.17g},{vb_out[i, 2]:.17g}\n"
            )

    sha256 = hashlib.sha256(out_csv.read_bytes()).hexdigest()
    meta_out = dict(meta)
    meta_out.update({
        "output_csv": str(out_csv),
        "output_csv_sha256": sha256,
        "n_output_rows": int(len(t_out)),
        "t_min": float(t_out[0]),
        "t_max": float(t_out[-1]),
        "dt_min_s": float(np.min(dt_used)),
        "dt_median_s": float(np.median(dt_used)),
        "dt_max_s": float(np.max(dt_used)),
        "v_b_rms_mps": [round(float(x), 6) for x in np.sqrt(np.mean(vb_out ** 2, axis=0))],
        "v_b_max_abs_mps": [round(float(x), 6) for x in np.max(np.abs(vb_out), axis=0)],
        "speed_mean_mps": round(float(np.mean(np.linalg.norm(vb_out, axis=1))), 6),
        "speed_max_mps": round(float(np.max(np.linalg.norm(vb_out, axis=1))), 6),
    })

    meta_path = out_csv.with_suffix(out_csv.suffix + ".meta.json")
    meta_path.write_text(json.dumps(meta_out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return meta_path, meta_out


def main():
    p = argparse.ArgumentParser(description="Generate exogenous body-frame velocity CSV for VAG diagnostics.")
    p.add_argument("--source", choices=["states", "gt"], required=True,
                   help="'states' for LIO states.csv (zero GT), 'gt' for refsys GT (DIAGNOSTIC_ONLY_GT).")
    p.add_argument("--states", type=pathlib.Path, default=None,
                   help="Path to states.csv (required when --source states).")
    p.add_argument("--seq-dir", type=pathlib.Path, default=None,
                   help="Path to Odyssey sequence dir (required when --source gt).")
    p.add_argument("--gt-file", type=pathlib.Path, default=None,
                   help="Optional override path for lidar_poses_ref.txt.")
    p.add_argument("--seq", type=str, default="", help="Sequence name for metadata (e.g. Beltway1).")
    p.add_argument("--tag", type=str, default="", help="Optional source tag for metadata.")
    p.add_argument("--out", type=pathlib.Path, required=True, help="Output CSV path.")
    args = p.parse_args()

    if args.source == "states":
        if args.states is None:
            p.error("--states is required when --source states")
        st, skipped_malformed = load_states_clean(args.states)
        t_end = st[:, 1]
        p_post = st[:, 35:38]
        R_post = quat_xyzw_to_R(st[:, 38:42])
        t_out, vb_out, dt_used, n_skipped_dt = compute_body_velocities(t_end, R_post, p_post)
        seq_name = args.seq or args.states.parent.name
        meta = {
            "source": "states_csv",
            "tag": args.tag or "open_loop_zero_gt",
            "diagnostic_only_gt": False,
            "uses_gt": False,
            "seq": seq_name,
            "input_path": str(args.states),
            "timestamp_col": "lidar_end (col 1)",
            "dt_valid_range_s": [DT_MIN, DT_MAX],
            "n_input_poses": int(len(st)),
            "n_skipped_malformed_rows": int(skipped_malformed),
            "n_skipped_dt": int(n_skipped_dt),
        }
    else:
        if args.seq_dir is None:
            p.error("--seq-dir is required when --source gt")
        if "DIAGNOSTIC_ONLY_GT" not in args.out.name:
            raise ValueError(
                f"GT output filename MUST include 'DIAGNOSTIC_ONLY_GT', got: {args.out.name}"
            )
        ts_gt, R_gt, p_gt, poses_path = load_gt_poses(args.seq_dir, args.gt_file)
        t_out, vb_out, dt_used, n_skipped_dt = compute_body_velocities(ts_gt, R_gt, p_gt)
        seq_name = args.seq or args.seq_dir.name
        meta = {
            "source": "gt_refsys_DIAGNOSTIC_ONLY_GT",
            "tag": args.tag or "DIAGNOSTIC_ONLY_GT",
            "diagnostic_only_gt": True,
            "uses_gt": True,
            "warning": "DIAGNOSTIC_ONLY_GT: derived from refsys ground truth poses; strictly for closed-loop vs open-loop mechanism diagnosis, never for benchmark reporting.",
            "seq": seq_name,
            "input_path": str(poses_path),
            "timestamp_source": str(args.seq_dir / "metadata/lidar_timestamps.txt"),
            "dt_valid_range_s": [DT_MIN, DT_MAX],
            "n_input_poses": int(len(ts_gt)),
            "n_skipped_malformed_rows": 0,
            "n_skipped_dt": int(n_skipped_dt),
        }

    meta_path, meta_out = write_exog_csv_and_meta(args.out, t_out, vb_out, dt_used, meta)
    print(json.dumps({
        "out_csv": str(args.out),
        "meta_json": str(meta_path),
        "diagnostic_only_gt": meta_out["diagnostic_only_gt"],
        "n_input_poses": meta_out["n_input_poses"],
        "n_output_rows": meta_out["n_output_rows"],
        "n_skipped_dt": meta_out["n_skipped_dt"],
        "speed_mean_mps": meta_out["speed_mean_mps"],
        "v_b_rms_mps": meta_out["v_b_rms_mps"],
    }, indent=2))


if __name__ == "__main__":
    main()
