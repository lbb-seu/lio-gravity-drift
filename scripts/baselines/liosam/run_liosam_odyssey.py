#!/usr/bin/env python3
"""Run 6-axis open-loop LIO-SAM on an Odyssey sequence with isolated ROS master & closed-loop pump.

Host: 9950x (container lio-lab, /project).
Reuses scan_io.py and Ouster PointCloud2 format from scripts/offline/bag_pump.py.
Strips device INS orientation from m300/imu.txt (sets identity + orientation_covariance[0]=-1)
to strictly enforce 6-axis fairness (gyro + accel only).
"""
import argparse
import json
import math
import os
import pathlib
import signal
import subprocess
import sys
import threading
import time
import xmlrpc.client

import numpy as np
import rospy
from nav_msgs.msg import Odometry
from rosgraph_msgs.msg import Clock
from sensor_msgs.msg import Imu, PointCloud2, PointField

sys.path.insert(0, "/project/scripts/common")
from scan_io import is_boreas_view, load_scan  # noqa: E402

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


def build_imu_msg_6axis(row: np.ndarray, ts_ns: int, seq_id: int) -> Imu:
    """Build 6-axis Imu message: gyro + accel ONLY. Orientation is stripped to identity."""
    msg = Imu()
    msg.header.seq = seq_id
    msg.header.stamp = ns_to_rostime(ts_ns)
    msg.header.frame_id = "os_sensor"
    msg.orientation.x = 0.0
    msg.orientation.y = 0.0
    msg.orientation.z = 0.0
    msg.orientation.w = 1.0
    msg.orientation_covariance[0] = -1.0
    msg.angular_velocity.x = float(row[8])
    msg.angular_velocity.y = float(row[9])
    msg.angular_velocity.z = float(row[10])
    msg.linear_acceleration.x = float(row[14])
    msg.linear_acceleration.y = float(row[15])
    msg.linear_acceleration.z = float(row[16])
    return msg


def write_tum(path: pathlib.Path, rows: list):
    rows_sorted = sorted(rows, key=lambda r: r[0])
    dedup = []
    last_t = -1.0
    for r in rows_sorted:
        if r[0] > last_t + 1e-6:
            dedup.append(r)
            last_t = r[0]
    with open(path, "w") as f:
        for r in dedup:
            f.write(
                f"{r[0]:.9f} {r[1]:.6f} {r[2]:.6f} {r[3]:.6f} "
                f"{r[4]:.6f} {r[5]:.6f} {r[6]:.6f} {r[7]:.6f}\n"
            )
    return len(dedup)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--seq", required=True)
    p.add_argument("--port", type=int, required=True)
    p.add_argument("--out", type=pathlib.Path, required=True)
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument("--config", type=pathlib.Path, default=pathlib.Path("/project/configs/baselines/liosam/odyssey_liosam.yaml"))
    p.add_argument("--launch", type=pathlib.Path, default=pathlib.Path("/project/configs/baselines/liosam/odyssey_liosam.launch"))
    p.add_argument("--imu", default="m300")
    p.add_argument("--max-scans", type=int, default=0)
    p.add_argument("--imu-margin-ms", type=float, default=25.0)
    p.add_argument("--frame-timeout", type=float, default=15.0)
    args = p.parse_args()

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    ros_log = out / "ros_log"
    ros_log.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["ROS_MASTER_URI"] = f"http://127.0.0.1:{args.port}"
    env["ROS_IP"] = "127.0.0.1"
    env["ROS_LOG_DIR"] = str(ros_log)
    env["LD_LIBRARY_PATH"] = "/project/third_party/install/lib:" + env.get("LD_LIBRARY_PATH", "")
    os.environ["ROS_MASTER_URI"] = env["ROS_MASTER_URI"]
    os.environ["ROS_IP"] = env["ROS_IP"]
    os.environ["ROS_LOG_DIR"] = env["ROS_LOG_DIR"]

    processes = []
    handles = []

    def spawn(cmd, name):
        h = open(out / f"{name}.log", "w")
        handles.append(h)
        proc = subprocess.Popen(
            cmd, stdout=h, stderr=subprocess.STDOUT, start_new_session=True, env=env
        )
        processes.append((name, proc))
        return proc

    def cleanup():
        for _, proc in reversed(processes):
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGINT)
                except ProcessLookupError:
                    pass
        t0 = time.monotonic()
        while time.monotonic() - t0 < 5.0 and any(pr.poll() is None for _, pr in processes):
            time.sleep(0.1)
        for _, proc in reversed(processes):
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                except ProcessLookupError:
                    pass
        tag = str(pathlib.Path(out).resolve()) + "/ros_log"
        for sig, wait in ((signal.SIGINT, 2.0), (signal.SIGKILL, 0.5)):
            pids = []
            for d in os.listdir("/proc"):
                if d.isdigit() and int(d) != os.getpid():
                    try:
                        cmd = open(f"/proc/{d}/cmdline", "rb").read().replace(b"\0", b" ").decode(errors="ignore")
                        if tag in cmd:
                            pids.append(int(d))
                    except Exception:
                        pass
            if not pids:
                break
            for pid in pids:
                try:
                    os.kill(pid, sig)
                except ProcessLookupError:
                    pass
            time.sleep(wait)
        for h in handles:
            try:
                h.close()
            except Exception:
                pass

    odom_lock = threading.Lock()
    odom_cond = threading.Condition(odom_lock)
    odom_rows = []
    imu_odom_rows = []
    finite = True

    def odom_cb(msg: Odometry):
        nonlocal finite
        t = msg.header.stamp.to_sec()
        p_ = msg.pose.pose.position
        q_ = msg.pose.pose.orientation
        vals = (t, p_.x, p_.y, p_.z, q_.x, q_.y, q_.z, q_.w)
        if not all(math.isfinite(v) for v in vals):
            finite = False
            return
        with odom_cond:
            odom_rows.append(vals)
            odom_cond.notify_all()

    def imu_odom_cb(msg: Odometry):
        t = msg.header.stamp.to_sec()
        p_ = msg.pose.pose.position
        q_ = msg.pose.pose.orientation
        vals = (t, p_.x, p_.y, p_.z, q_.x, q_.y, q_.z, q_.w)
        if all(math.isfinite(v) for v in vals):
            imu_odom_rows.append(vals)

    started = time.monotonic()
    try:
        spawn(["roscore", "-p", str(args.port)], "roscore")
        master = xmlrpc.client.ServerProxy(env["ROS_MASTER_URI"])
        for _ in range(100):
            try:
                code, _, _ = master.getSystemState("/runner")
                if code == 1:
                    break
            except Exception:
                pass
            time.sleep(0.1)
        else:
            raise RuntimeError("roscore startup timeout")

        launch_cmd = [
            "bash", "-lc",
            f"source /opt/ros/noetic/setup.bash && source /project/ws_liosam/devel/setup.bash && "
            f"roslaunch {args.launch} config_file:={args.config}"
        ]
        algo_proc = spawn(launch_cmd, "liosam")

        rospy.init_node(f"liosam_runner_{args.port}", disable_signals=True)
        rospy.set_param("/use_sim_time", True)

        pub_clock = rospy.Publisher("/clock", Clock, queue_size=20)
        pub_lidar = rospy.Publisher("/ouster/points", PointCloud2, queue_size=50)
        pub_imu = rospy.Publisher("/imu/data", Imu, queue_size=1000)
        sub_odom = rospy.Subscriber("/lio_sam/mapping/odometry", Odometry, odom_cb, queue_size=2000)
        sub_imu_odom = rospy.Subscriber("/odometry/imu", Odometry, imu_odom_cb, queue_size=5000)

        # Wait for all LIO-SAM subscribers & publisher connections
        for _ in range(300):
            try:
                code, _, state = master.getSystemState("/runner")
                if code == 1:
                    subs = state[1]
                    sub_topics = {t: nodes for t, nodes in subs}
                    n_pts = len(sub_topics.get("/ouster/points", []))
                    n_imu = len(sub_topics.get("/imu/data", []))
                    if n_pts >= 1 and n_imu >= 2 and sub_odom.get_num_connections() >= 1:
                        break
            except Exception:
                pass
            if algo_proc.poll() is not None:
                raise RuntimeError(f"liosam exited early rc={algo_proc.returncode}")
            time.sleep(0.1)
        else:
            raise RuntimeError("liosam subscriber/publisher connection timeout")

        time.sleep(0.5)

        seq_dir = args.data_dir / args.seq
        lidar_ts = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64)
        if args.max_scans > 0:
            lidar_ts = lidar_ts[:args.max_scans]
        imu_raw = np.loadtxt(seq_dir / args.imu / "imu.txt", dtype=np.float64)
        with open(seq_dir / args.imu / "imu.txt", "r") as f:
            imu_ts = np.array([int(line.split()[0]) for line in f if line.strip()], dtype=np.int64)
        assert len(imu_ts) == len(imu_raw)

        n_scans = len(lidar_ts)
        n_imu = len(imu_ts)
        t0_ns = int(min(lidar_ts[0], imu_ts[0]))
        if imu_ts[0] < lidar_ts[0] - 200_000_000:
            imu_idx = int(np.searchsorted(imu_ts, lidar_ts[0] - 200_000_000))
            t0_ns = int(imu_ts[imu_idx])
        else:
            imu_idx = 0

        margin_ns = int(round(args.imu_margin_ms * 1e6))
        ring_grid = np.broadcast_to(np.arange(128, dtype=np.uint8)[:, None], (128, 2048))
        last_clock_ns = t0_ns
        imu_sent = 0
        timeout_count = 0

        def emit_clock(sim_ns: int):
            nonlocal last_clock_ns
            if sim_ns > last_clock_ns:
                last_clock_ns = sim_ns
            c = Clock()
            c.clock = ns_to_rostime(last_clock_ns)
            pub_clock.publish(c)

        emit_clock(t0_ns)
        pump_t0 = time.monotonic()

        for k in range(n_scans):
            if algo_proc.poll() is not None:
                raise RuntimeError(f"liosam crashed at scan {k} rc={algo_proc.returncode}")

            scan_ts = int(lidar_ts[k])
            cloud_msg, scan_end_ns = build_cloud_msg(seq_dir, scan_ts, k, ring_grid)

            t_imu_cut = scan_end_ns + margin_ns
            while imu_idx < n_imu and imu_ts[imu_idx] <= t_imu_cut:
                ts_i = int(imu_ts[imu_idx])
                emit_clock(ts_i)
                pub_imu.publish(build_imu_msg_6axis(imu_raw[imu_idx], ts_i, imu_sent))
                imu_idx += 1
                imu_sent += 1

            emit_clock(scan_end_ns)
            pub_lidar.publish(cloud_msg)

            # LIO-SAM imageProjection buffers 2 scans (cloudQueue.size() <= 2)
            if k < 2:
                time.sleep(0.05)
            else:
                target_odom = k - 1
                deadline = time.monotonic() + args.frame_timeout
                with odom_cond:
                    while len(odom_rows) < target_odom:
                        rem = deadline - time.monotonic()
                        if rem <= 0:
                            timeout_count += 1
                            break
                        odom_cond.wait(timeout=min(0.05, rem))
                        if len(odom_rows) < target_odom:
                            emit_clock(last_clock_ns + 250_000)

            if (k + 1) % 200 == 0 or k + 1 == n_scans:
                wall = time.monotonic() - pump_t0
                sim_el = (scan_end_ns - t0_ns) * 1e-9
                with odom_lock:
                    n_od = len(odom_rows)
                print(
                    f"[liosam_runner] {args.seq} scan {k+1}/{n_scans} odom={n_od} timeouts={timeout_count} wall={wall:.1f}s eff={sim_el/max(wall,1e-6):.2f}x",
                    flush=True,
                )

        # Tail IMU
        t_end = int(lidar_ts[-1]) + 300_000_000
        while imu_idx < n_imu and imu_ts[imu_idx] <= t_end:
            ts_i = int(imu_ts[imu_idx])
            emit_clock(ts_i)
            pub_imu.publish(build_imu_msg_6axis(imu_raw[imu_idx], ts_i, imu_sent))
            imu_idx += 1
            imu_sent += 1
        time.sleep(0.5)

        pump_wall = time.monotonic() - pump_t0
        n_dedup = write_tum(out / "trajectory.tum", odom_rows)
        n_imu_dedup = write_tum(out / "trajectory_imu.tum", imu_odom_rows) if imu_odom_rows else 0

        log_text = (out / "liosam.log").read_text(errors="ignore")
        meta = {
            "algo": "liosam_6axis_openloop",
            "seq": args.seq,
            "imu": args.imu,
            "scans_total": int(n_scans),
            "imu_sent": int(imu_sent),
            "odom_poses_raw": len(odom_rows),
            "odom_poses_dedup": n_dedup,
            "imu_odom_poses_dedup": n_imu_dedup,
            "coverage_pct": round(100.0 * n_dedup / max(1, n_scans), 2),
            "timeout_count": timeout_count,
            "all_finite": finite,
            "pump_wall_s": round(pump_wall, 2),
            "total_wall_s": round(time.monotonic() - started, 2),
            "warn_large_velocity": log_text.count("Large velocity"),
            "warn_large_bias": log_text.count("Large bias"),
            "warn_not_enough_features": log_text.count("Not enough features"),
            "err_invalid_quat": log_text.count("Invalid quaternion"),
            "err_nan_or_ext": log_text.count("not in dense format"),
        }
        (out / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
        print(json.dumps(meta), flush=True)
    finally:
        cleanup()


if __name__ == "__main__":
    main()
