#!/usr/bin/env python3
"""Stream an Odyssey sequence directly from disk into ROS1 (/clock, /ouster/points, /imu/data)."""
import argparse
import pathlib
import sys
import time
import numpy as np
import rospy
from rosgraph_msgs.msg import Clock
from sensor_msgs.msg import Imu, PointCloud2, PointField
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
from scan_io import is_boreas_view, load_scan  # noqa: E402  (Odyssey bins and Boreas-RT views)

# Exact 48-byte memory layout matching ouster_ros::Point and dlio::Point
OUSTER_DTYPE = np.dtype([
    ("x", "<f4"),
    ("y", "<f4"),
    ("z", "<f4"),
    ("_pad0", "<u4"),
    ("intensity", "<f4"),
    ("t", "<u4"),
    ("reflectivity", "<u2"),
    ("ring", "u1"),
    ("_pad1", "u1"),
    ("ambient", "<u2"),
    ("_pad2", "<u2"),
    ("range", "<u4"),
    ("_pad3", "V12"),
])
assert OUSTER_DTYPE.itemsize == 48

OUSTER_FIELDS = [
    PointField(name="x", offset=0, datatype=PointField.FLOAT32, count=1),
    PointField(name="y", offset=4, datatype=PointField.FLOAT32, count=1),
    PointField(name="z", offset=8, datatype=PointField.FLOAT32, count=1),
    PointField(name="intensity", offset=16, datatype=PointField.FLOAT32, count=1),
    PointField(name="t", offset=20, datatype=PointField.UINT32, count=1),
    PointField(name="reflectivity", offset=24, datatype=PointField.UINT16, count=1),
    PointField(name="ring", offset=26, datatype=PointField.UINT8, count=1),
    PointField(name="ambient", offset=28, datatype=PointField.UINT16, count=1),
    PointField(name="range", offset=32, datatype=PointField.UINT32, count=1),
]


def ns_to_rostime(ts_ns: int) -> rospy.Time:
    return rospy.Time(int(ts_ns // 1_000_000_000), int(ts_ns % 1_000_000_000))


def build_cloud_msg(seq_dir: pathlib.Path, ts_ns: int, seq_id: int, ring_grid: np.ndarray) -> PointCloud2:
    raw = load_scan(seq_dir, ts_ns)
    if not is_boreas_view(seq_dir):  # Odyssey: unchanged 128 x n_cols grid path
        n_cols = raw.size // (128 * 6)
        pc = raw.reshape((128, n_cols, 6))
        if ring_grid.shape[1] != n_cols:
            ring_grid = np.broadcast_to(np.arange(128, dtype=np.uint8)[:, None], (128, n_cols))
    else:  # Boreas-RT view: flat scan, column 5 is the ring index (no NIR channel)
        ring_grid = np.clip(raw[:, 5], 0, 255).astype(np.uint8)[None, :]
        pc = raw[None, :, :].copy()
        pc[0, :, 5] = 0.0

    xyz = pc[:, :, :3]
    t_rel = pc[:, :, 3]
    valid = np.all(np.isfinite(xyz), axis=-1) & np.isfinite(t_rel) & (t_rel >= 0.0) & (t_rel <= 1.5e8)
    # Also filter zero-range points
    r2 = xyz[:, :, 0] ** 2 + xyz[:, :, 1] ** 2 + xyz[:, :, 2] ** 2
    valid &= r2 > 0.04

    vp = pc[valid]
    rings = ring_grid[valid]
    n = vp.shape[0]

    arr = np.zeros(n, dtype=OUSTER_DTYPE)
    arr["x"] = vp[:, 0]
    arr["y"] = vp[:, 1]
    arr["z"] = vp[:, 2]
    refl = np.nan_to_num(vp[:, 4], nan=0.0, posinf=255.0, neginf=0.0)
    nir = np.nan_to_num(vp[:, 5], nan=0.0, posinf=65535.0, neginf=0.0)
    arr["intensity"] = refl.astype(np.float32)
    arr["t"] = np.clip(vp[:, 3], 0.0, 1.5e8).astype(np.uint32)
    arr["reflectivity"] = np.clip(refl, 0.0, 65535.0).astype(np.uint16)
    arr["ring"] = rings
    arr["ambient"] = np.clip(nir, 0.0, 65535.0).astype(np.uint16)
    arr["range"] = np.clip(np.sqrt(r2[valid]) * 1000.0, 0.0, 4e9).astype(np.uint32)

    msg = PointCloud2()
    msg.header.seq = seq_id
    msg.header.stamp = ns_to_rostime(ts_ns)
    msg.header.frame_id = "os_sensor"
    msg.height = 1
    msg.width = n
    msg.fields = OUSTER_FIELDS
    msg.is_bigendian = False
    msg.point_step = 48
    msg.row_step = 48 * n
    msg.is_dense = True
    msg.data = arr.tobytes()
    return msg


def build_imu_msg(row: np.ndarray, ts_ns: int, seq_id: int) -> Imu:
    msg = Imu()
    msg.header.seq = seq_id
    msg.header.stamp = ns_to_rostime(ts_ns)
    msg.header.frame_id = "os_sensor"
    msg.orientation.x = float(row[1])
    msg.orientation.y = float(row[2])
    msg.orientation.z = float(row[3])
    msg.orientation.w = float(row[4])
    msg.angular_velocity.x = float(row[8])
    msg.angular_velocity.y = float(row[9])
    msg.angular_velocity.z = float(row[10])
    msg.linear_acceleration.x = float(row[14])
    msg.linear_acceleration.y = float(row[15])
    msg.linear_acceleration.z = float(row[16])
    return msg


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument("--seq", required=True)
    p.add_argument("--imu", choices=["m300", "refsys"], default="m300")
    p.add_argument("--rate", type=float, default=1.0)
    p.add_argument("--max-scans", type=int, default=0, help="0 means all scans")
    p.add_argument("--start-delay", type=float, default=1.0)
    p.add_argument("--lidar-topic", default="/ouster/points")
    p.add_argument("--imu-topic", default="/imu/data")
    args = p.parse_args()

    seq_dir = args.data_dir / args.seq
    lidar_ts = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
    if args.max_scans > 0:
        lidar_ts = lidar_ts[: args.max_scans]
    imu_raw = np.loadtxt(seq_dir / args.imu / "imu.txt", dtype=np.float64)
    # Read exact int64 timestamps from col 0 to avoid float64 rounding of 19-digit ns!
    with open(seq_dir / args.imu / "imu.txt", "r") as f:
        imu_ts = np.array([int(line.split()[0]) for line in f if line.strip()], dtype=np.int64)
    assert len(imu_ts) == len(imu_raw)

    rospy.init_node("odyssey_player", anonymous=False, disable_signals=True)
    pub_clock = rospy.Publisher("/clock", Clock, queue_size=10)
    pub_lidar = rospy.Publisher(args.lidar_topic, PointCloud2, queue_size=50)
    pub_imu = rospy.Publisher(args.imu_topic, Imu, queue_size=500)

    # Wait briefly for connections to settle
    time.sleep(args.start_delay)

    # Start IMU slightly before first LiDAR scan
    t0_ns = int(min(lidar_ts[0], imu_ts[0]))
    if imu_ts[0] < lidar_ts[0] - 200_000_000:
        imu_idx = int(np.searchsorted(imu_ts, lidar_ts[0] - 200_000_000))
        t0_ns = int(imu_ts[imu_idx])
    else:
        imu_idx = 0

    n_imu = len(imu_ts)
    n_scans = len(lidar_ts)
    ring_grid = np.broadcast_to(np.arange(128, dtype=np.uint8)[:, None], (128, 2048))

    print(
        f"[odyssey_player] seq={args.seq} imu={args.imu} scans={n_scans} imu_start={imu_idx}/{n_imu} rate={args.rate}",
        flush=True,
    )

    wall_t0 = time.monotonic()
    last_clock_ns = t0_ns
    imu_seq = 0

    def pace_and_clock(sim_ns: int):
        nonlocal last_clock_ns
        if sim_ns > last_clock_ns:
            last_clock_ns = sim_ns
        dt_sim = (last_clock_ns - t0_ns) * 1e-9
        target_wall = wall_t0 + dt_sim / args.rate
        now = time.monotonic()
        if target_wall > now:
            time.sleep(target_wall - now)
        c = Clock()
        c.clock = ns_to_rostime(last_clock_ns)
        pub_clock.publish(c)

    # Publish initial clock
    pace_and_clock(t0_ns)

    for k in range(n_scans):
        if rospy.is_shutdown():
            break
        scan_ts = int(lidar_ts[k])
        # Build cloud ahead of its publish timestamp (end of 100ms revolution)
        cloud_msg = build_cloud_msg(seq_dir, scan_ts, k, ring_grid)

        # Publish time is end of 100ms scan so IMU spans [scan_ts, scan_ts + 0.1s]
        # Boreas scans last ~103.6 ms: publish after the IMU that covers the whole scan (Odyssey: 100 ms, unchanged)
        t_pub = scan_ts + max(100_000_000, int(np.frombuffer(cloud_msg.data, dtype=OUSTER_DTYPE)["t"].max(initial=0)))

        while imu_idx < n_imu and imu_ts[imu_idx] <= t_pub:
            ts_i = int(imu_ts[imu_idx])
            if imu_seq % 5 == 0:
                pace_and_clock(ts_i)
            pub_imu.publish(build_imu_msg(imu_raw[imu_idx], ts_i, imu_seq))
            imu_idx += 1
            imu_seq += 1

        pace_and_clock(t_pub)
        pub_lidar.publish(cloud_msg)

        if (k + 1) % 200 == 0 or k + 1 == n_scans:
            elapsed = time.monotonic() - wall_t0
            sim_elapsed = (t_pub - t0_ns) * 1e-9
            print(
                f"[odyssey_player] scan {k+1}/{n_scans} sim={sim_elapsed:.1f}s wall={elapsed:.1f}s eff_rate={sim_elapsed/max(elapsed,1e-6):.2f}x imu_sent={imu_seq}",
                flush=True,
            )

    # Publish a small tail of IMU (0.2s) so the last scan finishes deskewing
    t_end = int(lidar_ts[-1]) + 250_000_000
    while imu_idx < n_imu and imu_ts[imu_idx] <= t_end:
        ts_i = int(imu_ts[imu_idx])
        pace_and_clock(ts_i)
        pub_imu.publish(build_imu_msg(imu_raw[imu_idx], ts_i, imu_seq))
        imu_idx += 1
        imu_seq += 1

    print(f"[odyssey_player] DONE scans={n_scans} imu={imu_seq}", flush=True)


if __name__ == "__main__":
    main()
