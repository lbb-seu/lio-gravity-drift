#!/usr/bin/env python3
"""Build an Odyssey/Boreas-compatible view of a Newer College (2021 Multi-Cam) sequence (Host: 9950x).

Strictly read-only on /mnt/nvme/newer_college/multi_cam/<seq>/ and NEVER reads ground_truth_*.
Concatenates multi-bag sequences chronologically and writes a lightweight view under
/mnt/nvme/newer_college_view/<seq>/:
  metadata/lidar_timestamps.txt   kept scan start timestamps [ns], covered by IMU
  metadata/nc_bags.json           ordered bag manifest, topic names, /tf_static extrinsics, audit stats
  m300/imu.txt                    Ouster built-in ICM-20948 (/os_cloud_node/imu), Odyssey 20-col layout
"""
import argparse
import io
import json
import math
import pathlib
import sys
import tarfile
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import rosbag
from sensor_msgs.msg import PointField

SRC_ROOT = pathlib.Path("/mnt/nvme/newer_college/multi_cam")
DST_ROOT = pathlib.Path("/mnt/nvme/newer_college_view")
LIDAR_TOPIC = "/os_cloud_node/points"
IMU_TOPIC = "/os_cloud_node/imu"


def parse_scan_end_ns(msg) -> int:
    scan_ts = int(msg.header.stamp.to_nsec())
    t_field = next((f for f in msg.fields if f.name in ("t", "time", "offset_time")), None)
    if t_field is not None and msg.point_step > 0 and len(msg.data) >= msg.point_step:
        n_pts = len(msg.data) // msg.point_step
        dt_map = {
            PointField.UINT32: ("<u4", 1),
            PointField.INT32: ("<i4", 1),
            PointField.FLOAT32: ("<f4", 1_000_000_000),
            PointField.FLOAT64: ("<f8", 1_000_000_000),
        }
        if t_field.datatype in dt_map:
            fmt, scale = dt_map[t_field.datatype]
            dt = np.dtype({"names": ["t"], "formats": [fmt], "offsets": [t_field.offset], "itemsize": msg.point_step})
            vals = np.frombuffer(msg.data, dtype=dt, count=n_pts)["t"]
            vmax = float(np.nanmax(vals)) if len(vals) > 0 else 0.0
            rel_ns = int(vmax * scale) if scale > 1 else int(vmax)
            if 0 <= rel_ns <= 500_000_000:
                return scan_ts + rel_ns
    return scan_ts + 100_000_000


def build_seq_view_payload(seq: str, src_root: pathlib.Path, dst_root: pathlib.Path) -> Tuple[Dict[str, Any], Dict[str, bytes]]:
    sdir = src_root / seq
    vdir = dst_root / seq
    if not sdir.is_dir():
        raise FileNotFoundError(f"Sequence dir not found: {sdir}")

    bags = sorted(sdir.glob("*.bag"))
    if not bags:
        raise FileNotFoundError(f"No .bag files in {sdir}")

    bag_order: List[Tuple[float, float, pathlib.Path]] = []
    for b in bags:
        with rosbag.Bag(str(b), "r") as bag:
            bag_order.append((float(bag.get_start_time()), float(bag.get_end_time()), b))
    bag_order.sort(key=lambda x: x[0])

    imu_rows: List[Tuple[int, float, float, float, float, float, float, float, float, float, float]] = []
    scan_records: List[Tuple[int, int, str]] = []
    tf_static: List[Dict[str, Any]] = []
    bag_entries: List[Dict[str, Any]] = []
    imu_nan_count = 0
    imu_frame_id = None
    lidar_frame_id = None

    for b_start, b_end, b_path in bag_order:
        b_scans = 0
        b_imus = 0
        b_scan_t0: Optional[int] = None
        b_scan_t1: Optional[int] = None
        with rosbag.Bag(str(b_path), "r") as bag:
            info = bag.get_type_and_topic_info()
            topics_to_read = [LIDAR_TOPIC, IMU_TOPIC]
            if "/tf_static" in info.topics:
                topics_to_read.append("/tf_static")
            for topic, msg, _ in bag.read_messages(topics=topics_to_read):
                if topic == "/tf_static":
                    for tr in msg.transforms:
                        p = tr.transform.translation
                        q = tr.transform.rotation
                        tf_static.append({
                            "bag": b_path.name,
                            "parent_frame": tr.header.frame_id,
                            "child_frame": tr.child_frame_id,
                            "translation": [float(p.x), float(p.y), float(p.z)],
                            "rotation_xyzw": [float(q.x), float(q.y), float(q.z), float(q.w)],
                        })
                elif topic == IMU_TOPIC:
                    ts_ns = int(msg.header.stamp.to_nsec())
                    if imu_frame_id is None:
                        imu_frame_id = msg.header.frame_id
                    o = msg.orientation
                    w = msg.angular_velocity
                    a = msg.linear_acceleration
                    vals = (o.x, o.y, o.z, o.w, w.x, w.y, w.z, a.x, a.y, a.z)
                    if not all(math.isfinite(v) for v in vals):
                        imu_nan_count += 1
                    imu_rows.append((ts_ns, float(o.x), float(o.y), float(o.z), float(o.w),
                                     float(w.x), float(w.y), float(w.z), float(a.x), float(a.y), float(a.z)))
                    b_imus += 1
                elif topic == LIDAR_TOPIC:
                    if lidar_frame_id is None:
                        lidar_frame_id = msg.header.frame_id
                    s_ns = int(msg.header.stamp.to_nsec())
                    e_ns = parse_scan_end_ns(msg)
                    scan_records.append((s_ns, e_ns, str(b_path)))
                    b_scans += 1
                    if b_scan_t0 is None or s_ns < b_scan_t0:
                        b_scan_t0 = s_ns
                    if b_scan_t1 is None or s_ns > b_scan_t1:
                        b_scan_t1 = s_ns
        bag_entries.append({
            "path": str(b_path),
            "name": b_path.name,
            "bag_start_s": round(b_start, 6),
            "bag_end_s": round(b_end, 6),
            "scans": b_scans,
            "imu_msgs": b_imus,
            "first_scan_ns": b_scan_t0,
            "last_scan_ns": b_scan_t1,
        })

    # Sort & deduplicate IMU timestamps (preserving chronological concatenation)
    imu_rows.sort(key=lambda r: r[0])
    dedup_imu = []
    last_imu_ts = -1
    for r in imu_rows:
        if r[0] > last_imu_ts:
            dedup_imu.append(r)
            last_imu_ts = r[0]

    imu_ts_arr = np.array([r[0] for r in dedup_imu], dtype=np.int64)
    imu_dt_s = np.diff(imu_ts_arr) * 1e-9
    imu_rate_hz = 1.0 / float(np.median(imu_dt_s))
    imu_max_gap_s = float(imu_dt_s.max())
    imu_min_dt_s = float(imu_dt_s.min())

    imu_lines = []
    for r in dedup_imu:
        ts_ns, qx, qy, qz, qw, wx, wy, wz, ax, ay, az = r
        if abs(qx * qx + qy * qy + qz * qz + qw * qw - 1.0) > 0.05:
            qx, qy, qz, qw = 0.0, 0.0, 0.0, 1.0
        imu_lines.append(
            f"{ts_ns} {qx:.10f} {qy:.10f} {qz:.10f} {qw:.10f} 0 0 0 "
            f"{wx:.10f} {wy:.10f} {wz:.10f} 0 0 0 {ax:.10f} {ay:.10f} {az:.10f} 0 0 0\n"
        )
    imu_bytes = "".join(imu_lines).encode("utf-8")

    # Sort & deduplicate LiDAR scans, keeping only scans fully covered by [imu_ts[0], imu_ts[-1]]
    scan_records.sort(key=lambda r: r[0])
    kept_scans: List[Tuple[int, int, str]] = []
    dropped: List[Dict[str, Any]] = []
    last_scan_ts = -1
    for s_ns, e_ns, bp in scan_records:
        if s_ns <= last_scan_ts:
            dropped.append({"ts_ns": s_ns, "reason": "duplicate_or_non_monotonic"})
            continue
        if s_ns < int(imu_ts_arr[0]) or e_ns > int(imu_ts_arr[-1]):
            dropped.append({"ts_ns": s_ns, "reason": "outside_imu_coverage"})
            continue
        kept_scans.append((s_ns, e_ns, bp))
        last_scan_ts = s_ns

    starts = np.array([r[0] for r in kept_scans], dtype=np.int64)
    ends = np.array([r[1] for r in kept_scans], dtype=np.int64)
    ts_bytes = "\n".join(str(int(x)) for x in starts).encode("utf-8") + b"\n"

    scan_dt_s = np.diff(starts) * 1e-9
    meta = {
        "host": "9950x",
        "dataset": "newer_college_2021_multi_cam",
        "sequence": seq,
        "source": str(sdir),
        "view_dir": str(vdir),
        "lidar_topic": LIDAR_TOPIC,
        "imu_topic": IMU_TOPIC,
        "lidar_frame_id": lidar_frame_id,
        "imu_frame_id": imu_frame_id,
        "bags": bag_entries,
        "tf_static": tf_static,
        "frames": int(len(starts)),
        "raw_frames_total": int(len(scan_records)),
        "dropped_frames": dropped,
        "duration_s": round(float((starts[-1] - starts[0]) * 1e-9), 3),
        "scan_duration_s_median": round(float(np.median((ends - starts) * 1e-9)), 6),
        "scan_dt_min_s": round(float(scan_dt_s.min()), 6),
        "scan_dt_max_s": round(float(scan_dt_s.max()), 6),
        "lidar_monotonic": bool(np.all(scan_dt_s > 0)),
        "imu_samples": int(len(imu_ts_arr)),
        "imu_raw_total": int(len(imu_rows)),
        "imu_rate_hz": round(imu_rate_hz, 3),
        "imu_dt_min_s": round(imu_min_dt_s, 6),
        "imu_max_gap_s": round(imu_max_gap_s, 6),
        "imu_monotonic": bool(np.all(imu_dt_s > 0)),
        "imu_nan_count": int(imu_nan_count),
        "gt_policy": "read-only dataset; zero GT trajectory reads",
    }
    meta_bytes = (json.dumps(meta, indent=2) + "\n").encode("utf-8")
    files = {
        f"{seq}/m300/imu.txt": imu_bytes,
        f"{seq}/metadata/lidar_timestamps.txt": ts_bytes,
        f"{seq}/metadata/nc_bags.json": meta_bytes,
    }
    return meta, files


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seq", help="Single sequence name")
    ap.add_argument("--all", action="store_true", help="Build views for all 10 sequences")
    ap.add_argument("--src-root", type=pathlib.Path, default=SRC_ROOT)
    ap.add_argument("--dst-root", type=pathlib.Path, default=DST_ROOT)
    ap.add_argument("--tar-stdout", action="store_true",
                    help="Stream tar archive to stdout (useful when container mounts /mnt read-only)")
    args = ap.parse_args()

    if not args.all and not args.seq:
        ap.error("Specify --seq <name> or --all")

    seqs = sorted(p.name for p in args.src_root.iterdir() if p.is_dir()) if args.all else [args.seq]
    tar = tarfile.open(fileobj=sys.stdout.buffer, mode="w|") if args.tar_stdout else None
    log_stream = sys.stderr if args.tar_stdout else sys.stdout

    try:
        for seq in seqs:
            meta, files = build_seq_view_payload(seq, args.src_root, args.dst_root)
            if tar is not None:
                for rel, data in files.items():
                    ti = tarfile.TarInfo(name=rel)
                    ti.size = len(data)
                    ti.mode = 0o644
                    tar.addfile(ti, io.BytesIO(data))
            else:
                for rel, data in files.items():
                    out_p = args.dst_root / rel
                    out_p.parent.mkdir(parents=True, exist_ok=True)
                    out_p.write_bytes(data)
            print(
                f"[make_view_nc] {seq:12s} bags={len(meta['bags'])} frames={meta['frames']} "
                f"(dropped={len(meta['dropped_frames'])}) dur={meta['duration_s']:.2f}s "
                f"imu={meta['imu_samples']} ({meta['imu_rate_hz']:.1f} Hz) "
                f"mono=(L:{meta['lidar_monotonic']},I:{meta['imu_monotonic']}) nan={meta['imu_nan_count']}",
                file=log_stream,
                flush=True,
            )
    finally:
        if tar is not None:
            tar.close()


if __name__ == "__main__":
    main()
