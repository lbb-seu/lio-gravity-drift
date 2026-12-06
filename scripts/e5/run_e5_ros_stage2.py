#!/usr/bin/env python3
"""Run FAST-LIO2 (ws_e5) on an Odyssey sequence with optional E5 gauge node."""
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
    p.add_argument("--algo", choices=["fastlio2"], default="fastlio2")
    p.add_argument("--seq", required=True)
    p.add_argument("--imu", choices=["m300", "refsys"], default="m300")
    p.add_argument("--port", type=int, required=True)
    p.add_argument("--out", type=pathlib.Path, required=True)
    p.add_argument("--rate", type=float, default=1.0)
    p.add_argument("--max-scans", type=int, default=0)
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument("--config", type=pathlib.Path, required=True)
    p.add_argument("--launch", type=pathlib.Path, default=pathlib.Path("/project/configs/odyssey/fastlio2_odyssey.launch"))
    p.add_argument("--player", type=pathlib.Path, default=pathlib.Path("/project/scripts/odyssey/odyssey_player.py"))
    p.add_argument("--gauge-mode", choices=["none", "zero", "oracle_gt", "observer_e4"], default="none")
    p.add_argument("--gauge-topic", type=str, default="/gauge/tilt_err")
    p.add_argument("--cal-file", type=pathlib.Path, default=pathlib.Path("/project/experiments/e5-insertion-hook/prelock/CAL_APPEND.md"))
    args = p.parse_args()

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    ros_log = out / "ros_log"
    ros_log.mkdir(parents=True, exist_ok=True)

    os.environ["ROS_MASTER_URI"] = f"http://127.0.0.1:{args.port}"
    os.environ["ROS_IP"] = "127.0.0.1"
    os.environ["ROS_LOG_DIR"] = str(ros_log)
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
        while time.monotonic() - t0 < 20.0 and any(p.poll() is None for _, p in processes):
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
        odom_rows.append(vals)

    def path_cb(msg: Path):
        nonlocal path_poses
        path_poses = msg.poses

    started = time.monotonic()
    try:
        master = spawn(["roscore", "-p", str(args.port)], "roscore")
        proxy = xmlrpc.client.ServerProxy(f"http://127.0.0.1:{args.port}")
        for _ in range(100):
            try:
                proxy.getPid("/e5_runner")
                break
            except OSError:
                pass
            if master.poll() is not None:
                raise RuntimeError("roscore exited early")
            time.sleep(0.1)
        else:
            raise RuntimeError("roscore timeout")

        rospy.init_node(f"e5_runner_{args.port}", disable_signals=True)
        rospy.set_param("/use_sim_time", True)
        rospy.Subscriber("/Odometry", Odometry, odom_cb, queue_size=2000)

        gauge_proc = None
        if args.gauge_mode in ("zero", "oracle_gt"):
            gauge_cmd = [
                "python3", "/project/wt_e5/scripts/e5/oracle_gt_node.py",
                "--mode", args.gauge_mode,
                "--seq", args.seq,
                "--data-dir", str(args.data_dir),
                "--cal-file", str(args.cal_file),
                "--config", str(args.config),
                "--out-topic", args.gauge_topic,
                "--csv", str(out / "tilt_err.csv"),
            ]
            gauge_proc = spawn(gauge_cmd, "gauge_node")
            # Wait until gauge node advertises args.gauge_topic and subscribes to /Odometry
            for _ in range(200):
                try:
                    state = proxy.getSystemState("/e5_runner")[2]
                    pubs = {t for t, _ in state[0]}
                    subs = {t for t, _ in state[1]}
                    if args.gauge_topic in pubs and "/Odometry" in subs:
                        break
                except Exception:
                    pass
                if gauge_proc.poll() is not None:
                    raise RuntimeError(f"gauge_node exited before playback (rc={gauge_proc.returncode})")
                time.sleep(0.1)
            else:
                raise RuntimeError("gauge_node startup timeout")
        elif args.gauge_mode == "observer_e4":
            raise NotImplementedError("observer_e4 node is for Phase 2 (after E4 passes)")

        launch_cmd = [
            "roslaunch",
            str(args.launch),
            f"config_file:={args.config}",
        ]
        algo_proc = spawn(launch_cmd, args.algo)

        # Wait until algo subscribes to both /ouster/points and /imu/data
        for _ in range(200):
            try:
                subs = proxy.getSystemState("/e5_runner")[2][1]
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
            if gauge_proc is not None and gauge_proc.poll() is not None:
                raise RuntimeError(f"gauge_node crashed during playback (rc={gauge_proc.returncode})")
            time.sleep(0.5)

        if player.returncode != 0:
            raise RuntimeError(f"player exited with code {player.returncode}")

        time.sleep(3.0)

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

        meta = {
            "algo": args.algo,
            "seq": args.seq,
            "imu": args.imu,
            "gauge_mode": args.gauge_mode,
            "rate": args.rate,
            "max_scans": args.max_scans,
            "wall_s": round(time.monotonic() - started, 2),
            "odom_poses_raw": len(odom_rows),
            "odom_poses_dedup": len(dedup),
            "all_finite": finite,
            "states_csv_exists": (out / "states.csv").exists(),
        }
        (out / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
        print(json.dumps(meta), flush=True)
    finally:
        cleanup()


if __name__ == "__main__":
    main()
