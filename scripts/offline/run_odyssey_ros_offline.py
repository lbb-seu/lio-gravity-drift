#!/usr/bin/env python3
"""Run FAST-LIO2 or DLIO on an Odyssey/Boreas sequence (or rosbag) using an isolated ROS master.

Copied from scripts/odyssey/run_odyssey_ros.py and extended with --offline closed-loop bag_pump mode.
Never overwrites the original runner.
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

import rospy
from nav_msgs.msg import Odometry, Path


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
        default=pathlib.Path(
            os.environ.get("ODYSSEY_PLAYER_SCRIPT", "/project/scripts/odyssey/odyssey_player.py")
        ),
    )
    p.add_argument("--offline", action="store_true",
                   help="Use closed-loop offline bag_pump.py instead of real-time paced replay")
    p.add_argument(
        "--pump",
        type=pathlib.Path,
        default=pathlib.Path("/project/scripts/offline/bag_pump.py"),
    )
    p.add_argument("--bag", type=pathlib.Path, default=None,
                   help="Optional rosbag file when running in --offline mode")
    p.add_argument("--imu-margin-ms", type=float, default=15.0)
    p.add_argument("--frame-timeout", type=float, default=5.0)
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

    def spawn(cmd, name, env=None):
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
        while time.monotonic() - t0 < 5.0 and any(p.poll() is None for _, p in processes):
            time.sleep(0.1)
        for _, proc in reversed(processes):
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                except ProcessLookupError:
                    pass
        tag = str(pathlib.Path(out).resolve()) + "/ros_log"

        def _run_pids():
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

        for sig, wait in ((signal.SIGINT, 5.0), (signal.SIGKILL, 1.0)):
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

        if args.algo == "fastlio2":
            odom_topic = "/Odometry"
            sub_odom = rospy.Subscriber(odom_topic, Odometry, odom_cb, queue_size=2000)
            cfg = args.config or pathlib.Path(
                os.environ.get("ODYSSEY_FASTLIO2_CONFIG", "/project/configs/odyssey/fastlio2_odyssey.yaml")
            )
            launch_file = args.launch or pathlib.Path(
                os.environ.get("ODYSSEY_FASTLIO2_LAUNCH", "/project/configs/odyssey/fastlio2_odyssey.launch")
            )
            launch_cmd = [
                "roslaunch",
                str(launch_file),
                f"config_file:={cfg}",
            ]
        else:
            odom_topic = "/robot/dlio/odom_node/odom"
            sub_odom = rospy.Subscriber(odom_topic, Odometry, odom_cb, queue_size=2000)
            rospy.Subscriber("/robot/dlio/odom_node/path", Path, path_cb, queue_size=10)
            cfg = args.config or pathlib.Path(
                os.environ.get("ODYSSEY_DLIO_CONFIG", "/project/configs/odyssey/dlio_odyssey.yaml")
            )
            launch_file = args.launch or pathlib.Path(
                os.environ.get("ODYSSEY_DLIO_LAUNCH", "/project/configs/odyssey/dlio_odyssey.launch")
            )
            launch_cmd = [
                "roslaunch",
                str(launch_file),
                f"dlio_yaml:={cfg}",
            ]

        algo_proc = spawn(launch_cmd, args.algo)

        # Wait until algo subscribes to both /ouster/points and /imu/data, and publishes odom
        for _ in range(200):
            try:
                subs = proxy.getSystemState("/odyssey_runner")[2][1]
                sub_topics = {t for t, _ in subs}
                if "/ouster/points" in sub_topics and "/imu/data" in sub_topics:
                    if not args.offline or sub_odom.get_num_connections() >= 1:
                        break
            except Exception:
                pass
            if algo_proc.poll() is not None:
                raise RuntimeError(f"{args.algo} exited before playback")
            time.sleep(0.05 if args.offline else 0.1)
        else:
            raise RuntimeError(f"{args.algo} subscriber timeout")

        pump_stats_path = out / "pump_stats.json"
        if args.offline:
            player_cmd = [
                "python3",
                str(args.pump),
                "--data-dir", str(args.data_dir),
                "--seq", args.seq,
                "--imu", args.imu,
                "--max-scans", str(args.max_scans),
                "--odom-topic", odom_topic,
                "--imu-margin-ms", str(args.imu_margin_ms),
                "--frame-timeout", str(args.frame_timeout),
                "--stats-out", str(pump_stats_path),
            ]
            if args.bag is not None:
                player_cmd.extend(["--bag", str(args.bag)])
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
            time.sleep(0.2 if args.offline else 0.5)

        if player.returncode != 0:
            raise RuntimeError(f"player exited with code {player.returncode}")

        pump_stats = {}
        if args.offline and pump_stats_path.exists():
            pump_stats = json.loads(pump_stats_path.read_text())

        # Let final messages drain cleanly so runner receives all odom poses and LIO finishes last map_incremental
        if args.offline:
            expected_odom = int(pump_stats.get("odom_received", 0))
            drain_t0 = time.monotonic()
            while time.monotonic() - drain_t0 < 3.0 and len(odom_rows) < expected_odom:
                time.sleep(0.02)
            time.sleep(0.25)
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

        meta = {
            "algo": args.algo,
            "seq": args.seq,
            "imu": args.imu,
            "offline": bool(args.offline),
            "rate": None if args.offline else args.rate,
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
                "scans_sent": pump_stats.get("scans_sent"),
                "imu_sent": pump_stats.get("imu_sent"),
                "odom_received_by_pump": pump_stats.get("odom_received"),
                "startup_skipped": pump_stats.get("startup_skipped"),
                "skip_events": pump_stats.get("skip_events"),
                "timeout_count": pump_stats.get("timeout_count"),
                "pump_wall_s": pump_stats.get("pump_wall_s"),
                "eff_rate": pump_stats.get("eff_rate"),
            })
        (out / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
        print(json.dumps(meta), flush=True)
    finally:
        cleanup()


if __name__ == "__main__":
    main()
