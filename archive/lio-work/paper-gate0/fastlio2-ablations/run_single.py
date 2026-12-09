#!/usr/bin/env python3
"""Controlled single-factor FAST-LIO2 ablation runner (isolated port & workspace)."""
import argparse
import datetime
import hashlib
import json
import os
import pathlib
import signal
import socket
import subprocess
import sys
import time
import xmlrpc.client

import numpy as np
import rospy
from nav_msgs.msg import Odometry


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--name", required=True)
    p.add_argument("--config", required=True)
    p.add_argument("--port", type=int, required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--bag", default="/mnt/nvme/Bunker/20260720_151037.bag")
    p.add_argument("--launch", default="/workspace/work/paper-gate0/fastlio2-ablations/bunker.launch")
    p.add_argument("--rate", type=float, default=1.0)
    p.add_argument("--duration", type=float, default=None)
    p.add_argument("--expect-extrinsic-est", choices=["true", "false"], required=True)
    p.add_argument("--expect-time-offset", type=float, required=True)
    return p.parse_args()


def check_port_free(port):
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        if s.connect_ex(("127.0.0.1", port)) == 0:
            raise RuntimeError(f"Port {port} is already in use!")


def main():
    a = parse_args()
    check_port_free(a.port)

    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ros_log_dir = out / "ros_log"
    ros_log_dir.mkdir(parents=True, exist_ok=True)

    os.environ["ROS_MASTER_URI"] = f"http://127.0.0.1:{a.port}"
    os.environ["ROS_IP"] = "127.0.0.1"
    os.environ["ROS_LOG_DIR"] = str(ros_log_dir)
    os.environ["FAST_COVARIANCE_LOG"] = str(out / "states.csv")

    cfg_path = pathlib.Path(a.config)
    launch_path = pathlib.Path(a.launch)
    bag_path = pathlib.Path(a.bag)
    binary_path = pathlib.Path(
        "/workspace/algorithms/fastlio2-covariance/devel/lib/fast_lio/fastlio_mapping"
    )

    manifest = {
        "name": a.name,
        "port": a.port,
        "bag": str(bag_path),
        "rate": a.rate,
        "duration": a.duration,
        "config": str(cfg_path),
        "config_sha256": hashlib.sha256(cfg_path.read_bytes()).hexdigest(),
        "launch": str(launch_path),
        "launch_sha256": hashlib.sha256(launch_path.read_bytes()).hexdigest(),
        "binary": str(binary_path),
        "binary_sha256": hashlib.sha256(binary_path.read_bytes()).hexdigest(),
        "expect_extrinsic_est": a.expect_extrinsic_est == "true",
        "expect_time_offset": a.expect_time_offset,
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        "openblas_num_threads": os.environ.get("OPENBLAS_NUM_THREADS"),
        "started_at": datetime.datetime.now().astimezone().isoformat(),
        "state": "running",
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    processes = []
    handles = []
    poses = []
    started = time.monotonic()

    def spawn(cmd, log_name):
        h = open(out / f"{log_name}.log", "w")
        handles.append(h)
        proc = subprocess.Popen(
            cmd, stdout=h, stderr=subprocess.STDOUT, start_new_session=True
        )
        processes.append(proc)
        return proc

    def odom_cb(msg):
        v = msg.pose.pose.position
        q = msg.pose.pose.orientation
        poses.append([msg.header.stamp.to_sec(), v.x, v.y, v.z, q.x, q.y, q.z, q.w])

    def stop(proc):
        if proc.poll() is None:
            try:
                os.killpg(proc.pid, signal.SIGINT)
                proc.wait(timeout=15)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
            except ProcessLookupError:
                pass

    try:
        master = spawn(["roscore", "-p", str(a.port)], "roscore")
        for _ in range(150):
            try:
                if (
                    xmlrpc.client.ServerProxy(os.environ["ROS_MASTER_URI"]).getPid(
                        "/ablation_preflight"
                    )[0]
                    == 1
                ):
                    break
            except OSError:
                pass
            if master.poll() is not None:
                raise RuntimeError("roscore exited prematurely")
            time.sleep(0.1)
        else:
            raise RuntimeError("roscore startup timeout")

        rospy.init_node(f"ablation_monitor_{a.port}", disable_signals=True)
        rospy.set_param("/use_sim_time", True)
        rospy.Subscriber("/Odometry", Odometry, odom_cb, queue_size=1000)

        launch = spawn(
            [
                "roslaunch",
                str(launch_path),
                "rviz:=false",
                f"config:={cfg_path}",
            ],
            "fastlio2",
        )

        for _ in range(300):
            subs = xmlrpc.client.ServerProxy(
                os.environ["ROS_MASTER_URI"]
            ).getSystemState(f"/ablation_monitor_{a.port}")[2][1]
            if all(
                any(t == want for t, _ in subs)
                for want in ["/os_cloud_node/points", "/os_cloud_node/imu"]
            ):
                break
            if launch.poll() is not None:
                raise RuntimeError("roslaunch exited before playback")
            time.sleep(0.1)
        else:
            raise RuntimeError("FAST-LIO2 subscriber wait timeout")

        subprocess.run(["rosparam", "dump", str(out / "rosparams.yaml")], check=True)

        # Strict ROS parameter server single-factor verification
        got_ext = rospy.get_param("/mapping/extrinsic_est_en")
        got_toff = rospy.get_param("/common/time_offset_lidar_to_imu")
        got_tsync = rospy.get_param("/common/time_sync_en")
        got_ba = rospy.get_param("/mapping/b_acc_cov")
        got_bg = rospy.get_param("/mapping/b_gyr_cov")
        got_sim = rospy.get_param("/use_sim_time")

        want_ext = a.expect_extrinsic_est == "true"
        assert isinstance(got_ext, bool) and got_ext == want_ext, (got_ext, want_ext)
        assert isinstance(got_toff, (int, float)) and not isinstance(got_toff, bool) and abs(float(got_toff) - a.expect_time_offset) < 1e-12, (got_toff, a.expect_time_offset)
        assert got_tsync is False, got_tsync
        assert isinstance(got_ba, float) and abs(got_ba - 0.0001) < 1e-12, got_ba
        assert isinstance(got_bg, float) and abs(got_bg - 0.0001) < 1e-12, got_bg
        assert got_sim is True, got_sim

        manifest["param_guard"] = {
            "passed": True,
            "extrinsic_est_en": got_ext,
            "time_offset_lidar_to_imu": float(got_toff),
            "time_sync_en": got_tsync,
            "b_acc_cov": got_ba,
            "b_gyr_cov": got_bg,
            "use_sim_time": got_sim,
        }
        print(f"[{a.name}] param_guard passed: ext={got_ext} toff={got_toff}", flush=True)

        cmd = [
            "rosbag",
            "play",
            str(bag_path),
            "--clock",
            "--rate",
            str(a.rate),
            "--delay",
            "1",
            "--topics",
            "/os_cloud_node/points",
            "/os_cloud_node/imu",
        ]
        if a.duration is not None:
            cmd += ["--duration", str(a.duration)]

        player = spawn(cmd, "playback")
        bag_dur = a.duration if a.duration is not None else 905.0
        deadline = time.monotonic() + bag_dur / a.rate + 240.0
        next_report = time.monotonic()

        while player.poll() is None:
            if launch.poll() is not None:
                raise RuntimeError("FAST-LIO2 exited during playback")
            now = time.monotonic()
            if now > deadline:
                raise RuntimeError("Playback timeout")
            if now >= next_report:
                print(
                    f"[{a.name}] elapsed={now - started:.1f}s poses={len(poses)}",
                    flush=True,
                )
                next_report = now + 60.0
            time.sleep(0.25)

        if player.returncode != 0:
            raise RuntimeError(f"rosbag play exited with {player.returncode}")
        manifest["playback_exit_code"] = player.returncode

        # Drain until pose count stabilizes for 5 seconds
        last_n = -1
        stable = 0
        for _ in range(120):
            time.sleep(0.5)
            stable = stable + 1 if len(poses) == last_n else 0
            last_n = len(poses)
            if stable >= 10:
                break

        if launch.poll() is not None:
            raise RuntimeError("FAST-LIO2 exited before requested shutdown")

        subprocess.run(
            ["rosnode", "kill", "/laserMapping"],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        launch.wait(timeout=30)
        manifest["state"] = "completed"
    except BaseException as e:
        manifest.update(state="failed", error=repr(e))
        raise
    finally:
        owned = {}
        selected = {q.pid for q in processes}
        for _ in range(20):
            added = set()
            for path in pathlib.Path("/proc").glob("[0-9]*/stat"):
                try:
                    pid = int(path.parent.name)
                    v = path.read_text().rsplit(")", 1)[1].split()
                    if int(v[1]) in selected or pid in selected:
                        owned[pid] = {
                            "start_ticks": v[19],
                            "argv": (path.parent / "cmdline")
                            .read_bytes()
                            .replace(b"\0", b" ")
                            .decode(errors="replace"),
                        }
                        added.add(pid)
                except (OSError, ValueError, IndexError):
                    pass
            if added <= selected:
                break
            selected.update(added)

        for q in reversed(processes):
            stop(q)

        forced = []
        for pid, ident in owned.items():
            try:
                v = (pathlib.Path("/proc") / str(pid) / "stat").read_text().rsplit(")", 1)[1].split()
                if v[19] == ident["start_ticks"] and v[0] != "Z":
                    os.kill(pid, signal.SIGKILL)
                    forced.append({"pid": pid, **ident})
            except (OSError, ValueError, IndexError):
                pass
        manifest["forced_descendant_cleanup"] = forced

        for h in handles:
            h.close()

        arr = np.asarray(poses, dtype=float).reshape(-1, 8)
        np.savetxt(out / "trajectory.tum", arr, fmt="%.9f")

        valid = len(arr) > 1 and bool(np.isfinite(arr).all())
        mono = len(arr) > 1 and bool((np.diff(arr[:, 0]) > 0).all())
        quat = valid and bool((np.abs(np.linalg.norm(arr[:, 4:], axis=1) - 1.0) < 1e-4).all())

        crashes = []
        for logfile in out.glob("*.log"):
            for line in logfile.read_text(errors="replace").splitlines():
                if any(
                    k in line.lower()
                    for k in [
                        "process has died",
                        "segmentation fault",
                        "terminate called",
                        "aborted",
                    ]
                ):
                    crashes.append(line)

        if manifest["state"] == "completed" and not (valid and mono and quat):
            manifest.update(state="failed", error="invalid trajectory")
        if crashes:
            manifest.update(
                state="failed",
                error="unexpected node crash in log",
                crash_lines=crashes,
            )

        manifest.update(
            finished_at=datetime.datetime.now().astimezone().isoformat(),
            wall_seconds=time.monotonic() - started,
            poses=int(len(arr)),
            trajectory_finite=valid,
            timestamps_strictly_increasing=mono,
            quaternions_normalized=quat,
            first_stamp=float(arr[0, 0]) if len(arr) else None,
            last_stamp=float(arr[-1, 0]) if len(arr) else None,
            max_gap_s=float(np.diff(arr[:, 0]).max()) if len(arr) > 1 else None,
            process_exit_codes=[q.returncode for q in processes],
        )
        (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        print(
            f"[{a.name}] DONE: "
            + json.dumps(
                {
                    k: manifest[k]
                    for k in ["state", "poses", "wall_seconds", "max_gap_s", "error"]
                    if k in manifest
                }
            ),
            flush=True,
        )

    if manifest["state"] != "completed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
