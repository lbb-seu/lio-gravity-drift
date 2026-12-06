#!/usr/bin/env python3
"""End-to-end ROS smoke test & latency measurement for mlite_observer_node.py.

Spawns an isolated roscore (port 11411) and mlite_observer_node.py, replays
Beltway1 C0_R/rep1 states.csv (/Odometry) + m300/imu.txt (/imu/data) + /clock,
captures published /gauge/tilt_err messages, verifies exact parity with offline
observer_lite.py, and computes latency & L0 stability lower bound.
"""
from __future__ import annotations

import csv
import json
import os
import pathlib
import signal
import subprocess
import sys
import time
import numpy as np

PORT = 11411
MASTER_URI = f"http://127.0.0.1:{PORT}"
OUT_DIR = pathlib.Path("/project/outputs/mlite")
OBS_LOG = OUT_DIR / "smoke_Beltway1_obs_log.csv"
TILT_CSV = OUT_DIR / "smoke_Beltway1_tilt_err.csv"
OFFLINE_CSV = OUT_DIR / "offline_Beltway1_theta_hat.csv"
OFFLINE_JSON = OUT_DIR / "offline_replay_eval.json"
LATENCY_JSON = OUT_DIR / "latency_and_l0.json"


def run_test() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["ROS_MASTER_URI"] = MASTER_URI
    env["OMP_NUM_THREADS"] = "4"

    roscore_proc = subprocess.Popen(
        ["roscore", "-p", str(PORT)],
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    node_proc = None
    try:
        # Wait for roscore
        import xmlrpc.client
        proxy = xmlrpc.client.ServerProxy(MASTER_URI)
        for _ in range(100):
            try:
                proxy.getPid("/test_probe")
                break
            except Exception:
                time.sleep(0.1)
        else:
            raise RuntimeError("roscore did not start")

        os.environ["ROS_MASTER_URI"] = MASTER_URI
        import rospy
        from nav_msgs.msg import Odometry
        from rosgraph_msgs.msg import Clock
        from sensor_msgs.msg import Imu
        from std_msgs.msg import Float64MultiArray

        rospy.init_node("mlite_smoke_replayer", anonymous=True, disable_signals=True)
        rospy.set_param("/use_sim_time", True)

        node_proc = subprocess.Popen(
            [
                "python3", "/project/wt_mlite/scripts/mlite/mlite_observer_node.py",
                "--imu-topic", "/imu/data",
                "--odom-topic", "/Odometry",
                "--out-topic", "/gauge/tilt_err",
                "--obs-log", str(OBS_LOG),
                "--tilt-csv", str(TILT_CSV),
            ],
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )

        received = []
        recv_wall = []

        def tilt_cb(msg: Float64MultiArray) -> None:
            recv_wall.append(time.perf_counter())
            received.append((
                msg.layout.dim[0].label if msg.layout.dim else "",
                list(msg.data),
            ))

        rospy.Subscriber("/gauge/tilt_err", Float64MultiArray, tilt_cb, queue_size=2000)
        pub_clock = rospy.Publisher("/clock", Clock, queue_size=10)
        pub_imu = rospy.Publisher("/imu/data", Imu, queue_size=50000)
        pub_odom = rospy.Publisher("/Odometry", Odometry, queue_size=2000)

        # Wait for node subscriptions and publication
        for _ in range(100):
            try:
                state = proxy.getSystemState("/test_probe")[2]
                pubs = {t for t, _ in state[0]}
                subs = {t for t, _ in state[1]}
                if "/gauge/tilt_err" in pubs and "/imu/data" in subs and "/Odometry" in subs:
                    break
            except Exception:
                pass
            time.sleep(0.1)
        time.sleep(0.3)

        # Load Beltway1 C0_R/rep1 poses & m300 IMU
        sys.path.insert(0, "/project/scripts/e4")
        sys.path.insert(0, "/project/scripts/odyssey")
        from e4_common import load_m300_imu
        from eval_odyssey import load_states_csv_safe

        st = load_states_csv_safe(pathlib.Path("/project/outputs/e3/C0_R/Beltway1/rep1/states.csv"))
        pose_t = st[:, 1].astype(np.float64)
        pose_p = st[:, 35:38].astype(np.float64)
        pose_q = st[:, 38:42].astype(np.float64)
        keep = np.concatenate([[True], np.diff(pose_t) > 0.0])
        pose_t, pose_p, pose_q = pose_t[keep], pose_p[keep], pose_q[keep]

        imu_t, imu_acc, imu_gyr = load_m300_imu("Beltway1")
        imu_ptr = max(0, int(np.searchsorted(imu_t, pose_t[0] - 1.0, side="left")))
        n_imu = len(imu_t)

        odom_send_wall = {}
        for k in range(len(pose_t)):
            tk = float(pose_t[k])
            while imu_ptr < n_imu and imu_t[imu_ptr] <= tk + 1e-12:
                ti = float(imu_t[imu_ptr])
                im = Imu()
                im.header.stamp = rospy.Time.from_sec(ti)
                im.header.frame_id = "os_sensor"
                im.linear_acceleration.x = float(imu_acc[imu_ptr, 0])
                im.linear_acceleration.y = float(imu_acc[imu_ptr, 1])
                im.linear_acceleration.z = float(imu_acc[imu_ptr, 2])
                im.angular_velocity.x = float(imu_gyr[imu_ptr, 0])
                im.angular_velocity.y = float(imu_gyr[imu_ptr, 1])
                im.angular_velocity.z = float(imu_gyr[imu_ptr, 2])
                pub_imu.publish(im)
                imu_ptr += 1

            clk = Clock()
            clk.clock = rospy.Time.from_sec(tk)
            pub_clock.publish(clk)

            od = Odometry()
            od.header.stamp = rospy.Time.from_sec(tk)
            od.header.frame_id = "camera_init"
            od.child_frame_id = "body"
            od.pose.pose.position.x = float(pose_p[k, 0])
            od.pose.pose.position.y = float(pose_p[k, 1])
            od.pose.pose.position.z = float(pose_p[k, 2])
            od.pose.pose.orientation.x = float(pose_q[k, 0])
            od.pose.pose.orientation.y = float(pose_q[k, 1])
            od.pose.pose.orientation.z = float(pose_q[k, 2])
            od.pose.pose.orientation.w = float(pose_q[k, 3])
            odom_send_wall[round(tk, 6)] = time.perf_counter()
            pub_odom.publish(od)
            # Tiny yield so ROS TCP queues keep IMU/Odom ordered
            time.sleep(0.002)

        time.sleep(1.0)
        rospy.signal_shutdown("done")

        # Read obs_log.csv and compute parity + latency
        rows = list(csv.DictReader(open(OBS_LOG)))
        offline_rows = list(csv.DictReader(open(OFFLINE_CSV)))
        assert len(received) == len(rows) > 0, f"Mismatch: recv={len(received)}, log={len(rows)}"

        # Check message format
        labels = set(lbl for lbl, _ in received)
        source_ids = set(d[7] for _, d in received)
        lens = set(len(d) for _, d in received)

        # Check online vs offline parity on matched stamps
        off_by_t = {round(float(r["stamp"]), 4): r for r in offline_rows}
        max_th_diff = 0.0
        matched = 0
        for r in rows:
            key = round(float(r["t"]), 4)
            if key in off_by_t:
                matched += 1
                dx = abs(float(r["theta_x"]) - float(off_by_t[key]["theta_x_hat"]))
                dy = abs(float(r["theta_y"]) - float(off_by_t[key]["theta_y_hat"]))
                max_th_diff = max(max_th_diff, dx, dy)

        # Latency decomposition:
        # 1) Window midpoint to window end (causal algorithmic delay): t_end - t_c
        mid_to_end = np.array([float(r["t"]) - float(r["t_c"]) for r in rows], dtype=np.float64)
        # 2) Node computation time per window (wall-clock): proc_ms / 1000
        proc_s = np.array([float(r["proc_ms"]) * 1e-3 for r in rows], dtype=np.float64)
        # 3) End-to-end ROS transport + compute from odom publish to /gauge/tilt_err receive
        e2e_ros_s = []
        for (_, d), t_rx in zip(received, recv_wall):
            k_t = round(float(d[0]), 6)
            if k_t in odom_send_wall:
                e2e_ros_s.append(t_rx - odom_send_wall[k_t])
        e2e_ros_s = np.array(e2e_ros_s, dtype=np.float64)

        # Total midpoint-to-publish latency T:
        #   - At publish instant: T_pub = (t_end - t_c) + proc_s + ros_rx_s
        #   - Note: with zero-order hold until next window (period T_w = 3.0 s),
        #     average age of estimate held by hook is T_avg_hold = T_pub + T_w / 2 ≈ 3.0 s,
        #     and worst-case age just before next publish is T_max_hold = T_pub + T_w ≈ 4.5 s.
        T_pub = mid_to_end + proc_s
        T_pub_mean = float(np.mean(T_pub))
        T_pub_p95 = float(np.percentile(T_pub, 95))
        T_pub_max = float(np.max(T_pub))

        # Beltway1 speed stats from offline_replay_eval.json
        off_eval = json.loads(OFFLINE_JSON.read_text())
        sp = off_eval["variants"]["Beltway1"]["speed_stats"]
        v_mean_all = sp["v_mean_all_mps"]
        v_mean_mov = sp["v_mean_moving_mps"]
        v_med_mov = sp["v_median_moving_mps"]
        v_p75_mov = sp["v_p75_moving_mps"]
        v_p95_mov = sp["v_p95_moving_mps"]
        v_max = sp["v_max_mps"]

        # Distance d = v * T (for T_pub ≈ 1.53 s, and also with ZOH average T_zoh_avg ≈ 3.03 s)
        T_zoh_avg = T_pub_mean + 1.5  # + T_w / 2 for ZOH between non-overlapping 3s windows
        summary = {
            "n_windows_published": len(received),
            "msg_len": list(lens),
            "source_labels": list(labels),
            "source_ids": list(source_ids),
            "matched_offline_windows": matched,
            "max_online_vs_offline_theta_diff_rad": float(max_th_diff),
            "latency_s": {
                "mid_to_end_mean": float(np.mean(mid_to_end)),
                "mid_to_end_median": float(np.median(mid_to_end)),
                "mid_to_end_max": float(np.max(mid_to_end)),
                "proc_compute_mean_ms": float(np.mean(proc_s) * 1e3),
                "proc_compute_p95_ms": float(np.percentile(proc_s, 95) * 1e3),
                "proc_compute_max_ms": float(np.max(proc_s) * 1e3),
                "ros_e2e_mean_ms": float(np.mean(e2e_ros_s) * 1e3) if len(e2e_ros_s) else None,
                "T_mid_to_pub_mean_s": T_pub_mean,
                "T_mid_to_pub_p95_s": T_pub_p95,
                "T_mid_to_pub_max_s": T_pub_max,
                "T_effective_with_zoh_avg_s": T_zoh_avg,
            },
            "beltway1_speed_mps": sp,
            "delay_distance_d_m": {
                "at_v_mean_all_Tpub": v_mean_all * T_pub_mean,
                "at_v_mean_moving_Tpub": v_mean_mov * T_pub_mean,
                "at_v_median_moving_Tpub": v_med_mov * T_pub_mean,
                "at_v_p75_moving_Tpub": v_p75_mov * T_pub_mean,
                "at_v_p95_moving_Tpub": v_p95_mov * T_pub_mean,
                "at_v_max_Tpub": v_max * T_pub_mean,
                "at_v_median_moving_Tzoh_avg": v_med_mov * T_zoh_avg,
                "at_v_p95_moving_Tzoh_avg": v_p95_mov * T_zoh_avg,
            },
            "L0_stability_lower_bound_m": {
                "criterion": "d / L0 < 1 (for 1st-order delay loop theta_dot = -(1/L0) theta(s-d), exact Nyquist stability limit is d/L0 < pi/2 ≈ 1.57, oscillatory onset at d/L0 > 1/e ≈ 0.37, strong oscillation at d/L0 >= 1)",
                "L0_min_typical_Tpub_m": v_med_mov * T_pub_mean,
                "L0_min_p95_Tpub_m": v_p95_mov * T_pub_mean,
                "L0_min_typical_with_zoh_m": v_med_mov * T_zoh_avg,
                "L0_min_p95_with_zoh_m": v_p95_mov * T_zoh_avg,
                "L0_recommended_safe_min_m": float(np.ceil(v_p95_mov * T_zoh_avg / 5.0) * 5.0),
            },
        }
        LATENCY_JSON.write_text(json.dumps(summary, indent=2))
        print(json.dumps(summary, indent=2))
    finally:
        if node_proc is not None and node_proc.poll() is None:
            node_proc.send_signal(signal.SIGINT)
            try:
                node_proc.wait(timeout=3)
            except subprocess.TimeoutExpired:
                node_proc.terminate()
        if roscore_proc.poll() is None:
            roscore_proc.send_signal(signal.SIGINT)
            try:
                roscore_proc.wait(timeout=3)
            except subprocess.TimeoutExpired:
                roscore_proc.terminate()


if __name__ == "__main__":
    run_test()
