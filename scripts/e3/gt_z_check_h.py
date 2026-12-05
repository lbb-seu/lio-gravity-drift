#!/usr/bin/env python3
"""GT Z verification data extractor for dev sequences (ParkingGarage1, Beltway1).

Produces per-sequence static segment stats, leveled revisit pair stats, and endpoint deltas.
"""
import csv
import json
import pathlib
import sys
from collections import defaultdict, deque
from typing import Dict, List, Tuple

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "e2"))
sys.path.insert(0, str(REPO_ROOT / "scripts" / "odyssey"))

from gt_slow_bound_h import find_stationary_segments, wrap_deg_180  # noqa: E402
from eval_odyssey import rot_to_rpy_deg  # noqa: E402
from run_e2 import load_gt_and_flags, load_imu_txt  # noqa: E402

DEV_SEQS = ("ParkingGarage1", "Beltway1")
DATA_ROOT = pathlib.Path("/mnt/sata/datasets/odyssey")
OUT_ROOT = REPO_ROOT / "outputs" / "e3" / "gt_z_check"


def cluster_revisit_pairs(
    ii: np.ndarray,
    jj: np.ndarray,
    dxy: np.ndarray,
    gap_frames: int = 10,
) -> List[Tuple[int, int]]:
    """Group candidate (i, j) pairs into connected clusters (|di|<=gap, |dj|<=gap) and return closest pair per cluster."""
    n_pts = len(ii)
    if n_pts == 0:
        return []

    buckets: Dict[Tuple[int, int], List[int]] = defaultdict(list)
    pts = list(zip(ii.tolist(), jj.tolist()))
    for idx, (i, j) in enumerate(pts):
        buckets[(i // gap_frames, j // gap_frames)].append(idx)

    visited = [False] * n_pts
    best_pairs: List[Tuple[int, int]] = []

    for start_idx in range(n_pts):
        if visited[start_idx]:
            continue
        visited[start_idx] = True
        queue = deque([start_idx])
        best_idx = start_idx
        best_dist = float(dxy[pts[start_idx][0], pts[start_idx][1]])

        while queue:
            cur = queue.popleft()
            ci, cj = pts[cur]
            dist = float(dxy[ci, cj])
            if dist < best_dist:
                best_dist = dist
                best_idx = cur

            bi, bj = ci // gap_frames, cj // gap_frames
            for dbi in (-1, 0, 1):
                for dbj in (-1, 0, 1):
                    for nb in buckets.get((bi + dbi, bj + dbj), ()):
                        if not visited[nb]:
                            ni, nj = pts[nb]
                            if abs(ni - ci) <= gap_frames and abs(nj - cj) <= gap_frames:
                                visited[nb] = True
                                queue.append(nb)

        best_pairs.append(pts[best_idx])

    best_pairs.sort()
    return best_pairs


def process_sequence(seq: str, out_dir: pathlib.Path) -> Dict[str, object]:
    seq_dir = DATA_ROOT / seq
    gt = load_gt_and_flags(seq_dir)
    imu = load_imu_txt(seq_dir / "refsys" / "imu.txt")

    ts = gt["ts"]
    p_lvl = gt["p_lvl"]
    R_lvl = gt["R_lvl"]
    speed = gt["speed"]
    rpy_deg = rot_to_rpy_deg(R_lvl)

    # 1. Static segments
    segments = find_stationary_segments(
        t_gt=ts,
        speed_gt=speed,
        t_imu=imu["t_s"],
        gyr_imu=imu["gyr"],
        speed_thresh_mps=0.05,
        gyr_thresh_rad_s=0.02,
        min_duration_s=2.0,
    )
    static_rows = []
    for seg_idx, (f0, f1, dur) in enumerate(segments):
        z_seg = p_lvl[f0 : f1 + 1, 2]
        roll_seg = np.degrees(np.unwrap(np.radians(rpy_deg[f0 : f1 + 1, 0])))
        pitch_seg = np.degrees(np.unwrap(np.radians(rpy_deg[f0 : f1 + 1, 1])))
        static_rows.append(
            {
                "seq": seq,
                "seg_idx": seg_idx,
                "start_frame": int(f0),
                "end_frame": int(f1),
                "duration_s": round(float(dur), 6),
                "z_range_m": round(float(np.ptp(z_seg)), 6),
                "z_std_m": round(float(np.std(z_seg)), 6),
                "roll_range_deg": round(float(np.ptp(roll_seg)), 6),
                "pitch_range_deg": round(float(np.ptp(pitch_seg)), 6),
            }
        )

    static_csv = out_dir / f"{seq}_static.csv"
    static_fields = [
        "seq",
        "seg_idx",
        "start_frame",
        "end_frame",
        "duration_s",
        "z_range_m",
        "z_std_m",
        "roll_range_deg",
        "pitch_range_deg",
    ]
    with open(static_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=static_fields)
        writer.writeheader()
        writer.writerows(static_rows)

    # 2. Revisit pairs (xy < 1.0 m, |dt| > 30 s, |dz| < 1.0 m; closest per cluster)
    dxy = np.linalg.norm(p_lvl[:, None, :2] - p_lvl[None, :, :2], axis=-1)
    dt = ts[None, :] - ts[:, None]
    dz = p_lvl[None, :, 2] - p_lvl[:, None, 2]
    ii, jj = np.where((dt > 30.0) & (dxy < 1.0) & (np.abs(dz) < 1.0))
    rep_pairs = cluster_revisit_pairs(ii, jj, dxy, gap_frames=10)

    revisit_rows = []
    for cluster_idx, (fi, fj) in enumerate(rep_pairs):
        revisit_rows.append(
            {
                "seq": seq,
                "cluster_idx": cluster_idx,
                "frame_i": int(fi),
                "frame_j": int(fj),
                "dt_s": round(float(ts[fj] - ts[fi]), 6),
                "xy_dist_m": round(float(dxy[fi, fj]), 6),
                "dz_m": round(float(p_lvl[fj, 2] - p_lvl[fi, 2]), 6),
                "droll_deg": round(wrap_deg_180(float(rpy_deg[fj, 0] - rpy_deg[fi, 0])), 6),
                "dpitch_deg": round(wrap_deg_180(float(rpy_deg[fj, 1] - rpy_deg[fi, 1])), 6),
                "dyaw_deg": round(wrap_deg_180(float(rpy_deg[fj, 2] - rpy_deg[fi, 2])), 6),
            }
        )

    revisit_csv = out_dir / f"{seq}_revisits.csv"
    revisit_fields = [
        "seq",
        "cluster_idx",
        "frame_i",
        "frame_j",
        "dt_s",
        "xy_dist_m",
        "dz_m",
        "droll_deg",
        "dpitch_deg",
        "dyaw_deg",
    ]
    with open(revisit_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=revisit_fields)
        writer.writeheader()
        writer.writerows(revisit_rows)

    # 3. Endpoints
    endpoints = {
        "seq": seq,
        "n_frames": int(len(ts)),
        "start_frame": 0,
        "end_frame": int(len(ts) - 1),
        "duration_s": round(float(ts[-1] - ts[0]), 6),
        "xy_dist_m": round(float(np.linalg.norm(p_lvl[-1, :2] - p_lvl[0, :2])), 6),
        "dz_m": round(float(p_lvl[-1, 2] - p_lvl[0, 2]), 6),
        "n_static_segments": len(static_rows),
        "n_revisit_pairs": len(revisit_rows),
    }
    endpoints_json = out_dir / f"{seq}_endpoints.json"
    with open(endpoints_json, "w") as fh:
        json.dump(endpoints, fh, indent=2)
        fh.write("\n")

    return endpoints


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    for seq in DEV_SEQS:
        ep = process_sequence(seq, OUT_ROOT)
        print(seq, ep, flush=True)

if __name__ == '__main__':
    main()
