#!/usr/bin/env python3
"""Run FAST-LIO2 or DLIO on an Odyssey sequence using an isolated ROS master (IE-3 dual-channel TUM recorder).

Host: 9950x (container lio-lab, /project).
Copied from scripts/odyssey/run_odyssey_ros.py (never overwrites existing scripts).
Adds optional --raw-odom-topic (e.g. /Odometry_raw for ie/enable=true) recorded through the exact same
deduplication and TUM formatter into trajectory_raw.tum.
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


def write_tum_dedup(rows, tum_path: pathlib.Path):
    """Deduplicate (dt > 1e-6 s), sort by timestamp, and write TUM trajectory."""
    rows_sorted = sorted(rows, key=lambda r: r[0])
    dedup = []
    last_t = -1.0
    for r in rows_sorted:
        if r[0] > last_t + 1e-6:
            dedup.append(r)
            last_t = r[0]
    with open(tum_path, "w") as f:
        for r in dedup:
            f.write(
                f"{r[0]:.9f} {r[1]:.6f} {r[2]:.6f} {r[3]:.6f} "
                f"{r[4]:.6f} {r[5]:.6f} {r[6]:.6f} {r[7]:.6f}\n"
            )
    return dedup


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
        "--raw-odom-topic",
        default="",
        help="Optional raw Odometry topic (e.g. /Odometry_raw) recorded to trajectory_raw.tum via the same TUM recorder.",
    )
    p.add_argument(
        "--player",
        type=pathlib.Path,
        default=pathlib.Path(
            os.environ.get("ODYSSEY_PLAYER_SCRIPT", "/workspace/work/paper-odyssey/scripts/odyssey_player.py")
        ),
    )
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
    odom_raw_rows = []
    path_poses = []
    finite = True
    raw_finite = True

    def make_odom_cb(target_rows, is_raw: bool):
        def _cb(msg: Odometry):
            nonlocal finite, raw_finite
            t = msg.header.stamp.to_sec()
            p_ = msg.pose.pose.position
            q_ = msg.pose.pose.orientation
            vals = (t, p_.x, p_.y, p_.z, q_.x, q_.y, q_.z, q_.w)
            if not all(math.isfinite(v) for v in vals):
                if is_raw:
                    raw_finite = False
                else:
                    finite = False
                return
            target_rows.append(vals)
        return _cb

    odom_cb = make_odom_cb(odom_rows, is_raw=False)
    odom_raw_cb = make_odom_cb(odom_raw_rows, is_raw=True)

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
            rospy.Subscriber("/Odometry", Odometry, odom_cb, queue_size=2000)
            if args.raw_odom_topic:
                rospy.Subscriber(args.raw_odom_topic, Odometry, odom_raw_cb, queue_size=2000)
            cfg = args.config or pathlib.Path(
                os.environ.get("ODYSSEY_FASTLIO2_CONFIG", "/workspace/work/paper-odyssey/configs/fastlio2_odyssey.yaml")
            )
            launch_file = args.launch or pathlib.Path(
                os.environ.get("ODYSSEY_FASTLIO2_LAUNCH", "/workspace/work/paper-odyssey/configs/fastlio2_odyssey.launch")
            )
            launch_cmd = [
                "roslaunch",
                str(launch_file),
                f"config_file:={cfg}",
            ]
        else:
            rospy.Subscriber("/robot/dlio/odom_node/odom", Odometry, odom_cb, queue_size=2000)
            rospy.Subscriber("/robot/dlio/odom_node/path", Path, path_cb, queue_size=10)
            cfg = args.config or pathlib.Path(
                os.environ.get("ODYSSEY_DLIO_CONFIG", "/workspace/work/paper-odyssey/configs/dlio_odyssey.yaml")
            )
            launch_file = args.launch or pathlib.Path(
                os.environ.get("ODYSSEY_DLIO_LAUNCH", "/workspace/work/paper-odyssey/configs/dlio_odyssey.launch")
            )
            launch_cmd = [
                "roslaunch",
                str(launch_file),
                f"dlio_yaml:={cfg}",
            ]

        algo_proc = spawn(launch_cmd, args.algo)

        for _ in range(200):
            try:
                subs = proxy.getSystemState("/odyssey_runner")[2][1]
                sub_topics = {t for t, _ in subs}
                if "/ouster/points" in sub_topics and "/imu/data" in sub_topics:
                    break
            except Exception:
                pass
            if algo_proc.poll() is not None:
                raise RuntimeError(f"{args.algo} exited before playback")
            time.sleep(0.1)
        else:
            raise RuntimeError(f"{args.algo} subscriber timeout")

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
            time.sleep(0.5)

        if player.returncode != 0:
            raise RuntimeError(f"player exited with code {player.returncode}")

        # Let final messages drain
        time.sleep(3.0)

        # Write main TUM trajectory via shared recorder helper
        dedup = write_tum_dedup(odom_rows, out / "trajectory.tum")

        # Write raw TUM trajectory (if subscribed and messages received) via the exact same recorder helper
        dedup_raw = []
        if args.raw_odom_topic and odom_raw_rows:
            dedup_raw = write_tum_dedup(odom_raw_rows, out / "trajectory_raw.tum")

        if path_poses:
            with open(out / "trajectory_path.tum", "w") as f:
                last_pt = -1.0
                for ps in path_poses:
                    t = ps.header.stamp.to_sec()
                    if t > last_pt + 1e-6:
                        p_ = ps.pose.position
                        q_ = ps.pose.orientation
                        f.write(
                            f"{t:.9f} {p_.x:.6f} {p_.y:.6f} {p_.z:.6f} "
                            f"{q_.x:.6f} {q_.y:.6f} {q_.z:.6f} {q_.w:.6f}\n"
                        )
                        last_pt = t

        meta = {
            "algo": args.algo,
            "seq": args.seq,
            "imu": args.imu,
            "rate": args.rate,
            "max_scans": args.max_scans,
            "wall_s": round(time.monotonic() - started, 2),
            "odom_poses_raw": len(odom_rows),
            "odom_poses_dedup": len(dedup),
            "path_poses": len(path_poses),
            "all_finite": finite and (raw_finite if args.raw_odom_topic else True),
            "states_csv_exists": (out / "states.csv").exists(),
        }
        if args.raw_odom_topic:
            meta["raw_odom_topic"] = args.raw_odom_topic
            meta["odom_raw_poses_raw"] = len(odom_raw_rows)
            meta["odom_raw_poses_dedup"] = len(dedup_raw)
            meta["raw_all_finite"] = raw_finite
        (out / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
        print(json.dumps(meta), flush=True)
    finally:
        cleanup()


if __name__ == "__main__":
    main()
