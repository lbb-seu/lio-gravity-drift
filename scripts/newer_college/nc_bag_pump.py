#!/usr/bin/env python3
"""Offline direct-read closed-loop pump for Newer College views / Odyssey / Boreas (Host: 9950x, lio-lab).

Copied from scripts/offline/bag_pump.py and extended to stream PointCloud2 from multi-bag nc_bags.json views.

Reads Odyssey/Boreas-RT disk data (matching scripts/odyssey/odyssey_player.py) or a
ROS1 .bag file (--bag), publishes /clock, IMU, and PointCloud2 in strict chronological
order with closed-loop flow control on FAST-LIO's /Odometry output.

Flow control:
  1. Before publishing scan k, publish all IMU messages with timestamp <= scan_end(k) + margin.
  2. Publish scan k and advance /clock.
  3. Wait for FAST-LIO to process scan k before moving to scan k+1:
     - Steady state (after first /Odometry): wait until /Odometry count increases or
       /rosout reports "No point, skip this scan".
     - Startup phase (IMU init / first scan / ikd-tree init, before first /Odometry):
       detect consumption via /rosout ("IMU Initial Done" / skip) and slave XML-RPC
       getBusStats bytesReceived + /clock ticks (no fixed sleep).
     - Protective timeout (--frame-timeout) logs a warning and increments timeout_count.
     - While waiting, periodically nudge /clock (+0.25 ms) so roscpp ros::Rate(5000)
       never stalls when /clock arrives ahead of a large PointCloud2 packet.
  4. After the final scan and tail IMUs, wait for the final /Odometry before exiting.
"""
import argparse
import json
import os
import pathlib
import queue
import sys
import threading
import time
import xmlrpc.client

import numpy as np
import rospy
from nav_msgs.msg import Odometry
from rosgraph_msgs.msg import Clock, Log
from sensor_msgs.msg import Imu, PointCloud2, PointField

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "common"))
from scan_io import is_boreas_view, load_scan  # noqa: E402

# Exact 48-byte memory layout matching ouster_ros::Point and scripts/odyssey/odyssey_player.py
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


def build_cloud_msg(seq_dir: pathlib.Path, ts_ns: int, seq_id: int, ring_grid: np.ndarray):
    """Build PointCloud2 identical to scripts/odyssey/odyssey_player.py; return (msg, scan_end_ns)."""
    raw = load_scan(seq_dir, ts_ns)
    if not is_boreas_view(seq_dir):
        n_cols = raw.size // (128 * 6)
        pc = raw.reshape((128, n_cols, 6))
        if ring_grid.shape[1] != n_cols:
            ring_grid = np.broadcast_to(np.arange(128, dtype=np.uint8)[:, None], (128, n_cols))
    else:
        ring_grid = np.clip(raw[:, 5], 0, 255).astype(np.uint8)[None, :]
        pc = raw[None, :, :].copy()
        pc[0, :, 5] = 0.0

    xyz = pc[:, :, :3]
    t_rel = pc[:, :, 3]
    valid = np.all(np.isfinite(xyz), axis=-1) & np.isfinite(t_rel) & (t_rel >= 0.0) & (t_rel <= 1.5e8)
    with np.errstate(invalid="ignore"):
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
    t_u32 = np.clip(vp[:, 3], 0.0, 1.5e8).astype(np.uint32)
    arr["intensity"] = refl.astype(np.float32)
    arr["t"] = t_u32
    arr["reflectivity"] = np.clip(refl, 0.0, 65535.0).astype(np.uint16)
    arr["ring"] = rings
    arr["ambient"] = np.clip(nir, 0.0, 65535.0).astype(np.uint16)
    arr["range"] = np.clip(np.sqrt(r2[valid]) * 1000.0, 0.0, 4e9).astype(np.uint32)

    t_max_rel = int(t_u32.max(initial=0))
    scan_end_ns = ts_ns + max(100_000_000, t_max_rel)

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
    return msg, scan_end_ns


def is_nc_view(seq_dir: pathlib.Path) -> bool:
    return (seq_dir / "metadata" / "nc_bags.json").exists()


def build_imu_msg(row: np.ndarray, ts_ns: int, seq_id: int, frame_id: str = "os_sensor") -> Imu:
    msg = Imu()
    msg.header.seq = seq_id
    msg.header.stamp = ns_to_rostime(ts_ns)
    msg.header.frame_id = frame_id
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


def cloud_scan_end_ns_from_msg(msg: PointCloud2) -> int:
    """Compute scan_end_ns for a PointCloud2 loaded from a .bag file."""
    scan_ts = msg.header.stamp.to_nsec()
    t_field = None
    for f in msg.fields:
        if f.name in ("t", "time", "offset_time"):
            t_field = f
            break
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
                return scan_ts + max(100_000_000, rel_ns)
    return scan_ts + 100_000_000


class FastLioBusMonitor:
    """Queries the subscriber node's XML-RPC getBusStats to detect TCP delivery during startup."""

    def __init__(self, lidar_topic: str):
        self.lidar_topic = lidar_topic
        self._proxy = None
        self._node_name = None

    def _resolve(self):
        if self._proxy is not None:
            return self._proxy
        try:
            master = rospy.get_master()
            code, _, state = master.getSystemState()
            if code != 1:
                return None
            subs = state[1]
            for topic, nodes in subs:
                if topic == self.lidar_topic and nodes:
                    for n in nodes:
                        if "bag_pump" not in n and "odyssey_runner" not in n:
                            c2, _, uri = master.lookupNode(n)
                            if c2 == 1:
                                self._node_name = n
                                self._proxy = xmlrpc.client.ServerProxy(uri)
                                return self._proxy
        except Exception:
            return None
        return None

    def get_lidar_bytes_received(self) -> int:
        proxy = self._resolve()
        if proxy is None:
            return -1
        try:
            code, _, stats = proxy.getBusStats("/bag_pump")
            if code != 1 or not isinstance(stats, list) or len(stats) < 2:
                return -1
            sub_stats = stats[1]
            total = 0
            for entry in sub_stats:
                # roscpp subscribeStats entry: [topicName, [[connId, bytesReceived, dropEstimate, connected], ...]]
                if entry and entry[0] == self.lidar_topic:
                    for conn in entry[1]:
                        if len(conn) >= 2:
                            total += int(conn[1])
            return total
        except Exception:
            self._proxy = None
            return -1


def load_bag_streams(bag_path: pathlib.Path, lidar_topic: str, imu_topic: str, max_scans: int):
    """Read (imu_list, scan_list) from a ROS1 .bag sorted by header.stamp."""
    import rosbag  # imported lazily so disk mode has zero rosbag overhead

    imus = []
    scans = []
    with rosbag.Bag(str(bag_path), "r") as bag:
        for topic, msg, t in bag.read_messages(topics=[lidar_topic, imu_topic]):
            ts_ns = msg.header.stamp.to_nsec() if msg.header.stamp.to_nsec() > 0 else t.to_nsec()
            if topic == imu_topic:
                imus.append((ts_ns, msg))
            elif topic == lidar_topic:
                scans.append((ts_ns, msg))
                if max_scans > 0 and len(scans) >= max_scans:
                    # keep reading IMUs briefly past last scan
                    pass
    imus.sort(key=lambda x: x[0])
    scans.sort(key=lambda x: x[0])
    if max_scans > 0:
        scans = scans[:max_scans]
    return imus, scans


def main():
    p = argparse.ArgumentParser(description="Closed-loop offline bag/disk pump for FAST-LIO2")
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument("--seq", default=None)
    p.add_argument("--imu", choices=["m300", "refsys"], default="m300")
    p.add_argument("--bag", type=pathlib.Path, default=None, help="Optional ROS1 .bag input instead of Odyssey disk dir")
    p.add_argument("--max-scans", type=int, default=0, help="0 means all scans")
    p.add_argument("--lidar-topic", default="/ouster/points")
    p.add_argument("--imu-topic", default="/imu/data")
    p.add_argument("--odom-topic", default="/Odometry")
    p.add_argument("--clock-topic", default="/clock")
    p.add_argument("--imu-margin-ms", type=float, default=20.0,
                   help="Extra IMU timestamp safety margin past scan end (ms)")
    p.add_argument("--frame-timeout", type=float, default=10.0,
                   help="Protective per-frame wait timeout (s)")
    p.add_argument("--connect-timeout", type=float, default=30.0,
                   help="Timeout waiting for FAST-LIO subscriber connections (s)")
    p.add_argument("--prefetch", type=int, default=4,
                   help="Background scan prefetch queue size")
    p.add_argument("--stats-out", type=pathlib.Path, default=None,
                   help="Optional JSON path to write pump statistics")
    # Compatibility options with odyssey_player.py CLI
    p.add_argument("--rate", type=float, default=0.0, help="Ignored in offline mode (kept for CLI compat)")
    p.add_argument("--start-delay", type=float, default=0.0, help="Unused in offline mode (event-driven connect)")
    args = p.parse_args()

    if args.bag is None and not args.seq:
        p.error("Either --seq or --bag must be specified")

    imu_margin_ns = int(round(args.imu_margin_ms * 1e6))

    # Load index / metadata before ROS node init so startup is fast
    bag_mode = args.bag is not None
    nc_mode = False
    nc_meta = None
    if bag_mode:
        bag_imus, bag_scans = load_bag_streams(args.bag, args.lidar_topic, args.imu_topic, args.max_scans)
        if not bag_scans or not bag_imus:
            raise RuntimeError(f"Empty bag streams: scans={len(bag_scans)} imus={len(bag_imus)}")
        lidar_ts = np.array([x[0] for x in bag_scans], dtype=np.int64)
        imu_ts = np.array([x[0] for x in bag_imus], dtype=np.int64)
        n_scans = len(bag_scans)
        n_imu = len(bag_imus)
        seq_label = args.bag.name
    else:
        seq_dir = args.data_dir / args.seq
        nc_mode = is_nc_view(seq_dir)
        nc_meta = json.loads((seq_dir / "metadata/nc_bags.json").read_text()) if nc_mode else None
        lidar_ts = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
        if args.max_scans > 0:
            lidar_ts = lidar_ts[: args.max_scans]
        imu_raw = np.loadtxt(seq_dir / args.imu / "imu.txt", dtype=np.float64)
        with open(seq_dir / args.imu / "imu.txt", "r") as f:
            imu_ts = np.array([int(line.split()[0]) for line in f if line.strip()], dtype=np.int64)
        assert len(imu_ts) == len(imu_raw), f"imu_ts ({len(imu_ts)}) != imu_raw ({len(imu_raw)})"
        n_scans = len(lidar_ts)
        n_imu = len(imu_ts)
        seq_label = args.seq

    # Match odyssey_player.py IMU start window (200 ms before first scan)
    t0_ns = int(min(lidar_ts[0], imu_ts[0]))
    if imu_ts[0] < lidar_ts[0] - 200_000_000:
        imu_idx = int(np.searchsorted(imu_ts, lidar_ts[0] - 200_000_000))
        t0_ns = int(imu_ts[imu_idx])
    else:
        imu_idx = 0

    # Synchronization state protected by Condition
    cond = threading.Condition()
    state = {
        "odom_count": 0,
        "last_odom_stamp_ns": 0,
        "skip_count": 0,
        "imu_init_done": False,
    }

    def odom_cb(msg: Odometry):
        st_ns = msg.header.stamp.to_nsec()
        with cond:
            state["odom_count"] += 1
            if st_ns > state["last_odom_stamp_ns"]:
                state["last_odom_stamp_ns"] = st_ns
            cond.notify_all()

    def rosout_cb(msg: Log):
        text = msg.msg or ""
        changed = False
        with cond:
            if "IMU Initial Done" in text:
                state["imu_init_done"] = True
                changed = True
            if "No point, skip this scan" in text:
                state["skip_count"] += 1
                changed = True
            if changed:
                cond.notify_all()

    rospy.init_node("bag_pump", anonymous=False, disable_signals=True)
    pub_clock = rospy.Publisher(args.clock_topic, Clock, queue_size=100, tcp_nodelay=True)
    pub_lidar = rospy.Publisher(args.lidar_topic, PointCloud2, queue_size=50, tcp_nodelay=True)
    pub_imu = rospy.Publisher(args.imu_topic, Imu, queue_size=4000, tcp_nodelay=True)
    sub_odom = rospy.Subscriber(args.odom_topic, Odometry, odom_cb, queue_size=4000, tcp_nodelay=True)
    sub_rosout = rospy.Subscriber("/rosout", Log, rosout_cb, queue_size=4000, tcp_nodelay=True)

    # Event-driven connection handshake (no fixed sleep)
    t_conn = time.monotonic()
    while not rospy.is_shutdown():
        c_lid = pub_lidar.get_num_connections()
        c_imu = pub_imu.get_num_connections()
        c_clk = pub_clock.get_num_connections()
        c_odm = sub_odom.get_num_connections()
        if c_lid >= 1 and c_imu >= 1 and c_clk >= 1 and c_odm >= 1:
            break
        if time.monotonic() - t_conn > args.connect_timeout:
            raise RuntimeError(
                f"Subscriber connect timeout: lidar={c_lid} imu={c_imu} clock={c_clk} odom={c_odm}"
            )
        time.sleep(0.01)

    bus_mon = FastLioBusMonitor(args.lidar_topic)

    # Start prefetch thread for disk mode so disk I/O + numpy packing overlaps FAST-LIO ICP
    scan_queue = queue.Queue(maxsize=max(1, args.prefetch))
    prefetch_err = [None]
    stop_prefetch = threading.Event()

    def prefetch_worker():
        try:
            if bag_mode:
                for k, (ts_ns, msg) in enumerate(bag_scans):
                    if stop_prefetch.is_set():
                        break
                    scan_end_ns = cloud_scan_end_ns_from_msg(msg)
                    scan_queue.put((k, ts_ns, msg, scan_end_ns))
            elif nc_mode:
                import rosbag
                src_topic = nc_meta["lidar_topic"]
                k = 0
                for b_entry in nc_meta["bags"]:
                    if stop_prefetch.is_set() or k >= n_scans:
                        break
                    if b_entry.get("last_scan_ns") is not None and int(b_entry["last_scan_ns"]) < int(lidar_ts[k]):
                        continue
                    with rosbag.Bag(b_entry["path"], "r") as bag:
                        for _, msg, _ in bag.read_messages(topics=[src_topic]):
                            if stop_prefetch.is_set() or k >= n_scans:
                                break
                            ts_ns = int(msg.header.stamp.to_nsec())
                            target_ts = int(lidar_ts[k])
                            if ts_ns < target_ts:
                                continue
                            while k < n_scans and ts_ns > int(lidar_ts[k]):
                                k += 1
                            if k >= n_scans:
                                break
                            if ts_ns == int(lidar_ts[k]):
                                scan_end_ns = cloud_scan_end_ns_from_msg(msg)
                                scan_queue.put((k, ts_ns, msg, scan_end_ns))
                                k += 1
            else:
                ring_grid = np.broadcast_to(np.arange(128, dtype=np.uint8)[:, None], (128, 2048))
                for k in range(n_scans):
                    if stop_prefetch.is_set():
                        break
                    ts_ns = int(lidar_ts[k])
                    msg, scan_end_ns = build_cloud_msg(seq_dir, ts_ns, k, ring_grid)
                    scan_queue.put((k, ts_ns, msg, scan_end_ns))
        except Exception as exc:
            prefetch_err[0] = exc
        finally:
            scan_queue.put(None)

    pf_thread = threading.Thread(target=prefetch_worker, daemon=True)
    pf_thread.start()

    last_clock_ns = t0_ns

    def publish_clock(sim_ns: int):
        nonlocal last_clock_ns
        if sim_ns > last_clock_ns:
            last_clock_ns = sim_ns
        c = Clock()
        c.clock = ns_to_rostime(last_clock_ns)
        pub_clock.publish(c)

    def nudge_clock(step_ns: int = 250_000):
        nonlocal last_clock_ns
        last_clock_ns += step_ns
        c = Clock()
        c.clock = ns_to_rostime(last_clock_ns)
        pub_clock.publish(c)

    print(
        f"[bag_pump] seq={seq_label} imu={args.imu} scans={n_scans} imu_start={imu_idx}/{n_imu} "
        f"margin={args.imu_margin_ms:.1f}ms timeout={args.frame_timeout:.1f}s mode={'bag' if bag_mode else 'disk'}",
        flush=True,
    )

    # Publish initial /clock so fastlio_mapping's ros::Rate wakes up
    publish_clock(t0_ns)
    nudge_clock(500_000)

    wall_t0 = time.monotonic()
    imu_seq = 0
    timeout_count = 0
    startup_consumed_count = 0
    post_init_scans = 0
    wait_ms_list = []

    def publish_imu_until(cutoff_ns: int):
        nonlocal imu_idx, imu_seq
        while imu_idx < n_imu and imu_ts[imu_idx] <= cutoff_ns:
            ts_i = int(imu_ts[imu_idx])
            if bag_mode:
                pub_imu.publish(bag_imus[imu_idx][1])
            else:
                imu_fid = (nc_meta.get("imu_frame_id") or "os_imu") if nc_mode else "os_sensor"
                pub_imu.publish(build_imu_msg(imu_raw[imu_idx], ts_i, imu_seq, frame_id=imu_fid))
            imu_idx += 1
            imu_seq += 1

    def wait_for_scan_processed(k: int, payload_bytes: int, prev_odom: int, prev_skip: int,
                                prev_init: bool, prev_rx_bytes: int, is_last: bool):
        nonlocal timeout_count, startup_consumed_count, post_init_scans
        t_wait = time.monotonic()
        need_odom = (prev_odom > 0) or (prev_init and post_init_scans >= 1) or is_last
        delivered_ticks = 0
        last_nudge = t_wait

        while not rospy.is_shutdown():
            with cond:
                if state["odom_count"] > prev_odom:
                    return True
                if state["skip_count"] > prev_skip:
                    if not prev_odom:
                        startup_consumed_count += 1
                    return True
                if (not need_odom) and (not prev_init) and state["imu_init_done"]:
                    startup_consumed_count += 1
                    return True
                cond.wait(timeout=0.002)
                if state["odom_count"] > prev_odom:
                    return True
                if state["skip_count"] > prev_skip:
                    if not prev_odom:
                        startup_consumed_count += 1
                    return True
                if (not need_odom) and (not prev_init) and state["imu_init_done"]:
                    startup_consumed_count += 1
                    return True

            now = time.monotonic()
            # Nudge /clock periodically so roscpp ros::Rate(5000) always spins ros::spinOnce()
            if now - last_nudge >= 0.002:
                nudge_clock(250_000)
                last_nudge = now
                if not need_odom:
                    # Startup frame that emits no /Odometry (k=0 first_scan, k=2 ikdtree init)
                    cur_rx = bus_mon.get_lidar_bytes_received()
                    if cur_rx >= 0 and prev_rx_bytes >= 0 and (cur_rx - prev_rx_bytes) >= payload_bytes:
                        delivered_ticks += 1
                        if delivered_ticks >= 3:
                            startup_consumed_count += 1
                            if prev_init:
                                post_init_scans += 1
                            return True
                    elif cur_rx < 0 and (now - t_wait) >= 0.05:
                        # Fallback if XML-RPC stats unavailable
                        startup_consumed_count += 1
                        if prev_init:
                            post_init_scans += 1
                        return True

            if pub_lidar.get_num_connections() == 0:
                raise RuntimeError(f"FAST-LIO disconnected while waiting for scan {k}")

            if now - t_wait >= args.frame_timeout:
                timeout_count += 1
                with cond:
                    oc = state["odom_count"]
                    sc = state["skip_count"]
                    ii = state["imu_init_done"]
                print(
                    f"[bag_pump][WARN] timeout #{timeout_count} on scan {k}/{n_scans} "
                    f"(wait={now - t_wait:.2f}s odom={oc} skip={sc} imu_init={ii} need_odom={need_odom})",
                    flush=True,
                )
                return False
        return False

    scans_sent = 0
    last_scan_end_ns = t0_ns

    for k in range(n_scans):
        if rospy.is_shutdown():
            break
        item = scan_queue.get()
        if item is None:
            if prefetch_err[0] is not None:
                raise prefetch_err[0]
            break
        idx_k, scan_ts, cloud_msg, scan_end_ns = item
        assert idx_k == k
        last_scan_end_ns = scan_end_ns
        is_last = (k == n_scans - 1)

        # Publish all IMUs <= scan_end_ns + safety margin before publishing scan k
        if is_last:
            imu_cutoff_ns = max(scan_end_ns + imu_margin_ns, scan_ts + 250_000_000)
        else:
            imu_cutoff_ns = scan_end_ns + imu_margin_ns
        publish_imu_until(imu_cutoff_ns)

        # Snapshot output counters before publishing cloud k
        with cond:
            prev_odom = state["odom_count"]
            prev_skip = state["skip_count"]
            prev_init = state["imu_init_done"]
        prev_rx_bytes = bus_mon.get_lidar_bytes_received() if prev_odom == 0 else -1

        # Publish cloud k, then advance /clock so fastlio_mapping wakes and processes it
        t_pub_wall = time.monotonic()
        pub_lidar.publish(cloud_msg)
        scans_sent += 1
        publish_clock(max(last_clock_ns + 500_000, imu_cutoff_ns))

        # Closed-loop wait: wait until scan k is processed before moving to scan k+1
        wait_for_scan_processed(
            k=k,
            payload_bytes=len(cloud_msg.data),
            prev_odom=prev_odom,
            prev_skip=prev_skip,
            prev_init=prev_init,
            prev_rx_bytes=prev_rx_bytes,
            is_last=is_last,
        )
        wait_ms_list.append((time.monotonic() - t_pub_wall) * 1000.0)

        if (k + 1) % 200 == 0 or is_last:
            elapsed = time.monotonic() - wall_t0
            sim_elapsed = (scan_end_ns - t0_ns) * 1e-9
            with cond:
                oc = state["odom_count"]
                sc = state["skip_count"]
            print(
                f"[bag_pump] scan {k+1}/{n_scans} sim={sim_elapsed:.1f}s wall={elapsed:.2f}s "
                f"eff_rate={sim_elapsed/max(elapsed,1e-6):.2f}x imu_sent={imu_seq} "
                f"odom={oc} skip={sc} timeouts={timeout_count}",
                flush=True,
            )

    stop_prefetch.set()
    # Final clock ticks so map_incremental() + publish_path() on the last scan finish cleanly
    for _ in range(5):
        nudge_clock(1_000_000)
        time.sleep(0.01)

    wall_total = time.monotonic() - wall_t0
    sim_total = (last_scan_end_ns - t0_ns) * 1e-9
    eff_rate = sim_total / max(wall_total, 1e-6)
    with cond:
        final_odom = state["odom_count"]
        final_skip = state["skip_count"]
        final_init = state["imu_init_done"]

    wait_arr = np.array(wait_ms_list, dtype=np.float64) if wait_ms_list else np.zeros(1)
    stats = {
        "host": "9950x",
        "mode": "offline_bag" if bag_mode else ("offline_nc_view" if nc_mode else "offline_disk"),
        "seq": seq_label,
        "imu": args.imu,
        "scans_total": n_scans,
        "scans_sent": scans_sent,
        "imu_sent": imu_seq,
        "odom_received": final_odom,
        "skipped_scans": final_skip,
        "startup_consumed": startup_consumed_count,
        "imu_init_done": final_init,
        "timeout_count": timeout_count,
        "sim_s": round(sim_total, 3),
        "wall_s": round(wall_total, 3),
        "eff_rate": round(eff_rate, 3),
        "wait_ms_mean": round(float(wait_arr.mean()), 3),
        "wait_ms_p50": round(float(np.percentile(wait_arr, 50)), 3),
        "wait_ms_p95": round(float(np.percentile(wait_arr, 95)), 3),
        "wait_ms_max": round(float(wait_arr.max()), 3),
        "last_clock_ns": last_clock_ns,
    }
    if args.stats_out is not None:
        args.stats_out.parent.mkdir(parents=True, exist_ok=True)
        args.stats_out.write_text(json.dumps(stats, indent=2) + "\n")

    print(
        f"[bag_pump] DONE scans={scans_sent} imu={imu_seq} odom={final_odom} "
        f"skip={final_skip} timeouts={timeout_count} wall={wall_total:.2f}s eff_rate={eff_rate:.2f}x",
        flush=True,
    )
    sub_odom.unregister()
    sub_rosout.unregister()


if __name__ == "__main__":
    main()
