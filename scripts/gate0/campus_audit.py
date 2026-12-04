#!/usr/bin/env python3
"""Audit /mnt/nvme/学校数据集 (all split_campus_part_*.bag files)."""
import glob
import json
import math
import os
import pathlib
import struct
import numpy as np
import rosbag

OUT_DIR = pathlib.Path("/workspace/work/paper-gate0/campus-audit")
OUT_DIR.mkdir(parents=True, exist_ok=True)
BAG_DIR = "/mnt/nvme/学校数据集"


def lla_to_enu(lat_deg, lon_deg, alt, lat0_deg, lon0_deg, alt0):
    a = 6378137.0
    e2 = 6.69437999014e-3
    def to_ecef(la, lo, h):
        la, lo = math.radians(la), math.radians(lo)
        s, c = math.sin(la), math.cos(la)
        N = a / math.sqrt(1.0 - e2 * s * s)
        return np.array([(N + h) * c * math.cos(lo), (N + h) * c * math.sin(lo), (N * (1.0 - e2) + h) * s])
    p = to_ecef(lat_deg, lon_deg, alt)
    p0 = to_ecef(lat0_deg, lon0_deg, alt0)
    d = p - p0
    la0, lo0 = math.radians(lat0_deg), math.radians(lon0_deg)
    sl, cl, so, co = math.sin(la0), math.cos(la0), math.sin(lo0), math.cos(lo0)
    R = np.array([
        [-so, co, 0.0],
        [-sl * co, -sl * so, cl],
        [cl * co, cl * so, sl],
    ])
    return R @ d


def main():
    bags = sorted(glob.glob(os.path.join(BAG_DIR, "*.bag")))
    summary = {"bag_dir": BAG_DIR, "bag_count": len(bags), "bags": [], "topics_union": {}}

    all_gnss_pts = []
    all_gnss_status = {}
    all_odom_pts = []
    sample_lidar = None
    sample_imu_stats = None
    sample_tf = []

    for idx, bpath in enumerate(bags):
        info = {"file": os.path.basename(bpath), "bytes": os.path.getsize(bpath)}
        try:
            with rosbag.Bag(bpath, "r") as bag:
                t0 = bag.get_start_time()
                t1 = bag.get_end_time()
                tinfo = bag.get_type_and_topic_info().topics
                info["start_time"] = t0
                info["end_time"] = t1
                info["duration_s"] = t1 - t0
                info["topics"] = {
                    k: {"type": v.msg_type, "count": v.message_count, "freq": v.frequency}
                    for k, v in sorted(tinfo.items())
                }
                for k, v in tinfo.items():
                    u = summary["topics_union"].setdefault(k, {"type": v.msg_type, "total_count": 0, "bags_present": 0})
                    u["total_count"] += v.message_count
                    u["bags_present"] += 1

                # Sample sensors from first bag
                if idx == 0:
                    # LiDAR sample
                    pc_topics = [k for k, v in tinfo.items() if "PointCloud2" in v.msg_type or "CustomMsg" in v.msg_type]
                    if pc_topics:
                        sample_lidar = {}
                        for pt in pc_topics:
                            for _, msg, rec_t in bag.read_messages(topics=[pt]):
                                d = {
                                    "topic": pt,
                                    "msg_type": tinfo[pt].msg_type,
                                    "frame_id": msg.header.frame_id,
                                    "header_s": msg.header.stamp.to_sec(),
                                    "record_s": rec_t.to_sec(),
                                    "record_minus_header_s": rec_t.to_sec() - msg.header.stamp.to_sec(),
                                }
                                if hasattr(msg, "width"):
                                    d["width"] = msg.width
                                    d["height"] = msg.height
                                    d["point_step"] = msg.point_step
                                    d["fields"] = [(f.name, f.offset, f.datatype) for f in msg.fields]
                                    # inspect t/time field span if present
                                    tfield = next((f for f in msg.fields if f.name in ("t", "time", "offset_time", "timestamp")), None)
                                    if tfield is not None:
                                        fmt_map = {2: "B", 4: "H", 6: "I", 7: "f", 8: "d"}
                                        if tfield.datatype in fmt_map:
                                            fmt = "<" + fmt_map[tfield.datatype]
                                            vals = [
                                                struct.unpack_from(fmt, msg.data, i * msg.point_step + tfield.offset)[0]
                                                for i in range(0, msg.width * msg.height, max(1, (msg.width * msg.height) // 2000))
                                            ]
                                            d["time_field_sample"] = {
                                                "name": tfield.name,
                                                "datatype": tfield.datatype,
                                                "min": float(min(vals)),
                                                "max": float(max(vals)),
                                            }
                                sample_lidar[pt] = d
                                break

                    # IMU sample (first 3 seconds)
                    imu_topics = [k for k, v in tinfo.items() if v.msg_type == "sensor_msgs/Imu"]
                    if imu_topics:
                        sample_imu_stats = {}
                        for it in imu_topics:
                            accs, gyrs, dts, h_minus_r = [], [], [], []
                            prev_t = None
                            frame_id = None
                            orient_cov0 = None
                            for _, msg, rec_t in bag.read_messages(topics=[it]):
                                ts = msg.header.stamp.to_sec()
                                if prev_t is None:
                                    t_start_imu = ts
                                    frame_id = msg.header.frame_id
                                    orient_cov0 = float(msg.orientation_covariance[0])
                                else:
                                    dts.append(ts - prev_t)
                                prev_t = ts
                                accs.append([msg.linear_acceleration.x, msg.linear_acceleration.y, msg.linear_acceleration.z])
                                gyrs.append([msg.angular_velocity.x, msg.angular_velocity.y, msg.angular_velocity.z])
                                h_minus_r.append(ts - rec_t.to_sec())
                                if ts - t_start_imu >= 3.0 and len(accs) >= 50:
                                    break
                            accs = np.asarray(accs)
                            gyrs = np.asarray(gyrs)
                            sample_imu_stats[it] = {
                                "frame_id": frame_id,
                                "samples_3s": int(len(accs)),
                                "rate_hz": float(1.0 / np.median(dts)) if dts else None,
                                "orientation_cov0": orient_cov0,
                                "mean_acc": accs.mean(axis=0).tolist(),
                                "acc_norm_mean": float(np.linalg.norm(accs, axis=1).mean()),
                                "mean_gyr_rad_s": gyrs.mean(axis=0).tolist(),
                                "mean_gyr_deg_s": np.degrees(gyrs.mean(axis=0)).tolist(),
                                "header_minus_record_median_s": float(np.median(h_minus_r)),
                            }

                    # TF sample
                    tf_topics = [k for k, v in tinfo.items() if "TFMessage" in v.msg_type]
                    for tt in tf_topics:
                        seen = set()
                        for _, msg, _ in bag.read_messages(topics=[tt]):
                            for tr in msg.transforms:
                                key = (tt, tr.header.frame_id, tr.child_frame_id)
                                if key not in seen:
                                    seen.add(key)
                                    t = tr.transform.translation
                                    r = tr.transform.rotation
                                    sample_tf.append({
                                        "topic": tt,
                                        "parent": tr.header.frame_id,
                                        "child": tr.child_frame_id,
                                        "t": [t.x, t.y, t.z],
                                        "q": [r.x, r.y, r.z, r.w],
                                    })
                            if len(seen) >= 20:
                                break

                # Extract NavSatFix across all bags for trajectory length/elevation/status
                gnss_topics = [k for k, v in tinfo.items() if v.msg_type == "sensor_msgs/NavSatFix"]
                for gt in gnss_topics:
                    for _, msg, _ in bag.read_messages(topics=[gt]):
                        st = int(msg.status.status)
                        all_gnss_status[st] = all_gnss_status.get(st, 0) + 1
                        if math.isfinite(msg.latitude) and math.isfinite(msg.longitude) and math.isfinite(msg.altitude):
                            if abs(msg.latitude) > 1e-4 or abs(msg.longitude) > 1e-4:
                                all_gnss_pts.append((gt, msg.header.stamp.to_sec(), msg.latitude, msg.longitude, msg.altitude, st))

                # Also sample Odometry topics if no NavSatFix
                if not gnss_topics:
                    odom_topics = [k for k, v in tinfo.items() if v.msg_type == "nav_msgs/Odometry"]
                    for ot in odom_topics:
                        step = max(1, tinfo[ot].message_count // 200)
                        for k_i, (_, msg, _) in enumerate(bag.read_messages(topics=[ot])):
                            if k_i % step == 0:
                                p = msg.pose.pose.position
                                all_odom_pts.append((ot, msg.header.stamp.to_sec(), p.x, p.y, p.z))

        except Exception as e:
            info["error"] = repr(e)
        summary["bags"].append(info)

    # Continuity check
    gaps = []
    for i in range(1, len(summary["bags"])):
        if "start_time" in summary["bags"][i] and "end_time" in summary["bags"][i - 1]:
            gaps.append(summary["bags"][i]["start_time"] - summary["bags"][i - 1]["end_time"])
    summary["continuity_gaps_s"] = gaps
    summary["total_duration_s"] = sum(b.get("duration_s", 0.0) for b in summary["bags"])
    summary["total_bytes"] = sum(b.get("bytes", 0) for b in summary["bags"])
    summary["sample_lidar"] = sample_lidar
    summary["sample_imu"] = sample_imu_stats
    summary["sample_tf"] = sample_tf

    # GNSS stats
    gnss_summary = {}
    if all_gnss_pts:
        by_topic = {}
        for gt, ts, la, lo, al, st in all_gnss_pts:
            by_topic.setdefault(gt, []).append((ts, la, lo, al, st))
        for gt, rows in by_topic.items():
            rows.sort(key=lambda r: r[0])
            la0, lo0, al0 = rows[0][1], rows[0][2], rows[0][3]
            enu = np.array([lla_to_enu(r[1], r[2], r[3], la0, lo0, al0) for r in rows])
            diffs = np.diff(enu, axis=0)
            step_d = np.linalg.norm(diffs[:, :2], axis=1)
            step_3d = np.linalg.norm(diffs, axis=1)
            # filter crazy jumps > 50m
            valid_step = step_d < 50.0
            st_counts = {}
            for r in rows:
                st_counts[str(r[4])] = st_counts.get(str(r[4]), 0) + 1
            gnss_summary[gt] = {
                "valid_fixes": len(rows),
                "status_counts": st_counts,
                "path_2d_m": float(step_d[valid_step].sum()),
                "path_3d_m": float(step_3d[valid_step].sum()),
                "span_east_m": float(enu[:, 0].max() - enu[:, 0].min()),
                "span_north_m": float(enu[:, 1].max() - enu[:, 1].min()),
                "elev_min_m": float(enu[:, 2].min()),
                "elev_max_m": float(enu[:, 2].max()),
                "elev_span_m": float(enu[:, 2].max() - enu[:, 2].min()),
                "end_to_start_2d_m": float(np.linalg.norm(enu[-1, :2] - enu[0, :2])),
            }
    summary["gnss_summary"] = gnss_summary
    summary["odom_sample_count"] = len(all_odom_pts)

    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")

    lines = [
        "# 校园数据集 (`/mnt/nvme/学校数据集`) 审计报告",
        "",
        f"- 分包数量：{summary['bag_count']} 个，总大小：{summary['total_bytes']/1e9:.2f} GB，总时长：{summary['total_duration_s']:.1f} s ({summary['total_duration_s']/60.0:.2f} min)",
        f"- 相邻分包时间间隔（秒）：min={min(gaps):.4f}, max={max(gaps):.4f}" if gaps else "- 无相邻分包间隔数据",
        "",
        "## 话题总览",
        "| 话题 | 类型 | 总消息数 | 出现包数 |",
        "| --- | --- | ---: | ---: |",
    ]
    for k, v in sorted(summary["topics_union"].items()):
        lines.append(f"| `{k}` | `{v['type']}` | {v['total_count']} | {v['bags_present']} |")

    lines += ["", "## 传感器采样（首包）", "```json", json.dumps({"lidar": sample_lidar, "imu": sample_imu_stats, "tf": sample_tf}, indent=2, ensure_ascii=False), "```"]
    lines += ["", "## GNSS / 轨迹统计", "```json", json.dumps(gnss_summary, indent=2, ensure_ascii=False), "```"]

    (OUT_DIR / "REPORT.md").write_text("\n".join(lines) + "\n")
    print("[campus_audit] DONE", flush=True)


if __name__ == "__main__":
    main()
