#!/usr/bin/env python3
"""Run FAST-LIO2 on a Newer College view (or Odyssey/Boreas view) using an isolated ROS master (Host: 9950x).

Copied from scripts/offline/run_odyssey_offline.py and extended to read lid_topic/imu_topic from --config.

Copied from scripts/odyssey/run_odyssey_ros.py and extended with --offline mode:
  - When --offline is passed, launches scripts/offline/bag_pump.py (closed-loop flow control)
    instead of scripts/odyssey/odyssey_player.py.
  - Records wall_s, frame counts, timeout_count, and pump stats in run_meta.json.
  - Uses /clock-assisted graceful shutdown so fastlio_mapping exits out of ros::Rate::sleep()
    cleanly on SIGINT and flushes states.csv / ie_diag.csv / vag_diag.csv completely.
"""
import argparse
import json
import math
import os
import pathlib
import signal
import subprocess
import sys
import time
import xmlrpc.client
import yaml

import rospy
from nav_msgs.msg import Odometry, Path
from rosgraph_msgs.msg import Clock


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--algo", choices=["fastlio2", "dlio"], required=True)
    p.add_argument("--seq", required=True)
    p.add_argument("--imu", choices=["m300", "refsys"], default="m300")
    p.add_argument("--port", type=int, required=True)
    p.add_argument("--out", type=pathlib.Path, required=True)
    p.add_argument("--rate", type=float, default=1.0)
    p.add_argument("--max-scans", type=int, default=0)
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument("--config", type=pathlib.Path, default=None)
    p.add_argument("--launch", type=pathlib.Path, default=None)
    p.add_argument(
        "--player",
        type=pathlib.Path,
        default=pathlib.Path("/project/scripts/odyssey/odyssey_player.py"),
    )
    p.add_argument("--offline", action="store_true", help="Use offline closed-loop bag_pump.py")
    p.add_argument(
        "--pump",
        type=pathlib.Path,
        default=pathlib.Path("/project/scripts/newer_college/nc_bag_pump.py"),
    )
    p.add_argument("--imu-margin-ms", type=float, default=20.0)
    p.add_argument("--frame-timeout", type=float, default=10.0)
    args = p.parse_args()

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    ros_log = out / "ros_log"
    ros_log.mkdir(parents=True, exist_ok=True)

    os.environ["ROS_MASTER_URI"] = f"http://127.0.0.1:{args.port}"
    os.environ["ROS_IP"] = "127.0.0.1"
    os.environ["ROS_LOG_DIR"] = str(ros_log)
    if args.algo == "fastlio2":
        os.environ["FAST_COVARIANCE_LOG"] = str(out / "states.csv")

    processes = []
    handles = []
    pub_clock = None
    last_clock_ns = [0]

    def clock_cb(msg: Clock):
        ns = msg.clock.to_nsec()
        if ns > last_clock_ns[0]:
            last_clock_ns[0] = ns

    def tick_clock_once():
        if pub_clock is None or rospy.is_shutdown():
            return
        try:
            if last_clock_ns[0] <= 0:
                last_clock_ns[0] = 1_000_000_000
            last_clock_ns[0] += 10_000_000  # +10 ms
            c = Clock()
            c.clock = rospy.Time(last_clock_ns[0] // 1_000_000_000, last_clock_ns[0] % 1_000_000_000)
            pub_clock.publish(c)
        except Exception:
            pass

    def spawn(cmd, name, env=None):
        h = open(out / f"{name}.log", "w")
        handles.append(h)
        proc = subprocess.Popen(
            cmd, stdout=h, stderr=subprocess.STDOUT, start_new_session=True, env=env
        )
        processes.append((name, proc))
        return proc

    def _run_pids():
        tag = str(pathlib.Path(out).resolve()) + "/ros_log"
        res = []
        for d in os.listdir("/proc"):
            if d.isdigit() and int(d) != os.getpid():
                try:
                    cmd = open(f"/proc/{d}/cmdline", "rb").read().replace(b"\0", b" ").decode(errors="ignore")
                except Exception:
                    continue
                if tag in cmd:
                    res.append(int(d))
        return res

    def cleanup():
        # Step 1: Stop player and algo first while roscore is alive, ticking /clock so
        # fastlio_mapping exits ros::Rate::sleep() cleanly on SIGINT and flushes CSVs.
        non_master = [(n, p_) for n, p_ in reversed(processes) if n != "roscore"]
        masters = [(n, p_) for n, p_ in reversed(processes) if n == "roscore"]

        for _, proc in non_master:
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGINT)
                except ProcessLookupError:
                    pass
        for pid in _run_pids():
            try:
                os.kill(pid, signal.SIGINT)
            except ProcessLookupError:
                pass

        t0 = time.monotonic()
        while time.monotonic() - t0 < 5.0:
            tick_clock_once()
            if all(p_.poll() is not None for _, p_ in non_master) and not _run_pids():
                break
            time.sleep(0.02)

        for _, proc in non_master:
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                except ProcessLookupError:
                    pass

        # Step 2: Now stop roscore
        for _, proc in masters:
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGINT)
                except ProcessLookupError:
                    pass
        t1 = time.monotonic()
        while time.monotonic() - t1 < 3.0 and any(p_.poll() is None for _, p_ in masters):
            time.sleep(0.05)
        for _, proc in masters:
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                except ProcessLookupError:
                    pass

        # Step 3: Clean any remaining tagged processes (if any)
        for sig, wait in ((signal.SIGINT, 1.0), (signal.SIGKILL, 0.5)):
            pids = _run_pids()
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

    odom_rows = []
    path_poses = []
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
        odom_rows.append(vals)

    def path_cb(msg: Path):
        nonlocal path_poses
        path_poses = list(msg.poses)

    started = time.monotonic()
    pump_stats_path = out / "pump_stats.json"
    try:
        master = spawn(["roscore", "-p", str(args.port)], "roscore")
        proxy = xmlrpc.client.ServerProxy(os.environ["ROS_MASTER_URI"])
        for _ in range(150):
            try:
                if proxy.getPid("/odyssey_runner")[0] == 1:
                    break
            except OSError:
                pass
            if master.poll() is not None:
                raise RuntimeError("roscore exited early")
            time.sleep(0.1)
        else:
            raise RuntimeError("roscore timeout")

        rospy.init_node(f"odyssey_runner_{args.port}", disable_signals=True)
        rospy.set_param("/use_sim_time", True)
        pub_clock = rospy.Publisher("/clock", Clock, queue_size=10, tcp_nodelay=True)
        rospy.Subscriber("/clock", Clock, clock_cb, queue_size=100, tcp_nodelay=True)

        if args.algo == "fastlio2":
            rospy.Subscriber("/Odometry", Odometry, odom_cb, queue_size=4000, tcp_nodelay=True)
            cfg = args.config or pathlib.Path("/project/configs/final/c0.yaml")
            launch_file = args.launch or pathlib.Path("/project/configs/odyssey/fastlio2_odyssey.launch")
            launch_cmd = [
                "roslaunch",
                str(launch_file),
                f"config_file:={cfg}",
            ]
        else:
            rospy.Subscriber("/robot/dlio/odom_node/odom", Odometry, odom_cb, queue_size=4000, tcp_nodelay=True)
            rospy.Subscriber("/robot/dlio/odom_node/path", Path, path_cb, queue_size=10)
            cfg = args.config or pathlib.Path("/project/configs/odyssey/dlio_odyssey.yaml")
            launch_file = args.launch or pathlib.Path("/project/configs/odyssey/dlio_odyssey.launch")
            launch_cmd = [
                "roslaunch",
                str(launch_file),
                f"dlio_yaml:={cfg}",
            ]

        lid_topic = "/ouster/points"
        imu_topic = "/imu/data"
        if cfg and cfg.exists():
            cfg_dict = yaml.safe_load(cfg.read_text()) or {}
            lid_topic = cfg_dict.get("common", {}).get("lid_topic", lid_topic)
            imu_topic = cfg_dict.get("common", {}).get("imu_topic", imu_topic)
        algo_proc = spawn(launch_cmd, args.algo)

        # Wait until algo subscribes to both /ouster/points and /imu/data
        for _ in range(200):
            try:
                subs = proxy.getSystemState("/odyssey_runner")[2][1]
                sub_topics = {t for t, _ in subs}
                if lid_topic in sub_topics and imu_topic in sub_topics:
                    break
            except Exception:
                pass
            if algo_proc.poll() is not None:
                raise RuntimeError(f"{args.algo} exited before playback")
            time.sleep(0.05)
        else:
            raise RuntimeError(f"{args.algo} subscriber timeout")

        if args.offline:
            pump_env = os.environ.copy()
            pump_env["OMP_NUM_THREADS"] = "4"
            odom_topic = "/Odometry" if args.algo == "fastlio2" else "/robot/dlio/odom_node/odom"
            player_cmd = [
                "python3",
                str(args.pump),
                "--data-dir", str(args.data_dir),
                "--seq", args.seq,
                "--imu", args.imu,
                "--max-scans", str(args.max_scans),
                "--lidar-topic", lid_topic,
                "--imu-topic", imu_topic,
                "--odom-topic", odom_topic,
                "--imu-margin-ms", str(args.imu_margin_ms),
                "--frame-timeout", str(args.frame_timeout),
                "--stats-out", str(pump_stats_path),
            ]
            player = spawn(player_cmd, "player", env=pump_env)
        else:
            player_cmd = [
                "python3",
                str(args.player),
                "--data-dir", str(args.data_dir),
                "--seq", args.seq,
                "--imu", args.imu,
                "--rate", str(args.rate),
                "--max-scans", str(args.max_scans),
                "--start-delay", "1.0",
            ]
            player = spawn(player_cmd, "player")

        while player.poll() is None:
            if algo_proc.poll() is not None:
                raise RuntimeError(f"{args.algo} crashed during playback (rc={algo_proc.returncode})")
            time.sleep(0.2)

        if player.returncode != 0:
            raise RuntimeError(f"player exited with code {player.returncode}")

        pump_stats = {}
        if args.offline and pump_stats_path.exists():
            pump_stats = json.loads(pump_stats_path.read_text())
            if pump_stats.get("last_clock_ns", 0) > last_clock_ns[0]:
                last_clock_ns[0] = int(pump_stats["last_clock_ns"])
            # Wait until runner's /Odometry subscriber catches up with bag_pump's odom count
            expected_odom = int(pump_stats.get("odom_received", 0))
            t_drain = time.monotonic()
            while len(odom_rows) < expected_odom and time.monotonic() - t_drain < 2.0:
                tick_clock_once()
                time.sleep(0.02)
            # Brief tick to let map_incremental finish on the last frame
            tick_clock_once()
            time.sleep(0.05)
        else:
            time.sleep(3.0)

        # Write TUM trajectory (deduplicated & sorted by timestamp)
        odom_rows.sort(key=lambda r: r[0])
        dedup = []
        last_t = -1.0
        for r in odom_rows:
            if r[0] > last_t + 1e-6:
                dedup.append(r)
                last_t = r[0]

        tum_path = out / "trajectory.tum"
        with open(tum_path, "w") as f:
            for r in dedup:
                f.write(f"{r[0]:.9f} {r[1]:.6f} {r[2]:.6f} {r[3]:.6f} {r[4]:.6f} {r[5]:.6f} {r[6]:.6f} {r[7]:.6f}\n")

        if path_poses:
            with open(out / "trajectory_path.tum", "w") as f:
                last_pt = -1.0
                for ps in path_poses:
                    t = ps.header.stamp.to_sec()
                    if t > last_pt + 1e-6:
                        p_ = ps.pose.position
                        q_ = ps.pose.orientation
                        f.write(f"{t:.9f} {p_.x:.6f} {p_.y:.6f} {p_.z:.6f} {q_.x:.6f} {q_.y:.6f} {q_.z:.6f} {q_.w:.6f}\n")
                        last_pt = t

        # Stop algo cleanly BEFORE checking states.csv so file buffers are flushed to disk
        cleanup()

        meta = {
            "algo": args.algo,
            "seq": args.seq,
            "imu": args.imu,
            "offline": bool(args.offline),
            "rate": 0.0 if args.offline else args.rate,
            "max_scans": args.max_scans,
            "wall_s": round(time.monotonic() - started, 2),
            "odom_poses_raw": len(odom_rows),
            "odom_poses_dedup": len(dedup),
            "path_poses": len(path_poses),
            "all_finite": finite,
            "states_csv_exists": (out / "states.csv").exists(),
        }
        if args.offline and pump_stats:
            meta.update({
                "pump_wall_s": pump_stats.get("wall_s"),
                "pump_sim_s": pump_stats.get("sim_s"),
                "pump_eff_rate": pump_stats.get("eff_rate"),
                "pump_scans": pump_stats.get("scans_sent"),
                "pump_imu_sent": pump_stats.get("imu_sent"),
                "pump_odom": pump_stats.get("odom_received"),
                "pump_skipped_scans": pump_stats.get("skipped_scans"),
                "pump_timeouts": pump_stats.get("timeout_count"),
                "pump_wait_ms_mean": pump_stats.get("wait_ms_mean"),
                "pump_wait_ms_p95": pump_stats.get("wait_ms_p95"),
            })
        (out / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
        print(json.dumps(meta), flush=True)
    finally:
        cleanup()


if __name__ == "__main__":
    main()
