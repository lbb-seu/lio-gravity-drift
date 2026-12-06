#!/usr/bin/env python3
"""M-lite online gravity/tilt observer ROS node.

Subscribes to:
  - Raw IMU topic (default: /imu/data, sensor_msgs/Imu, frame_id: os_sensor)
  - LIO Odometry topic (default: /Odometry, nav_msgs/Odometry, camera_init -> body, I -> M)

Publishes to:
  - /gauge/tilt_err (std_msgs/Float64MultiArray, identical layout to oracle_gt_node.py):
      data[0]: stamp      (causal lidar_end_time, s)
      data[1]: theta_x    (rad, map frame)
      data[2]: theta_y    (rad, map frame)
      data[3]: P_xx       (rad^2)
      data[4]: P_xy       (rad^2)
      data[5]: P_yy       (rad^2)
      data[6]: valid      (0.0 or 1.0)
      data[7]: source_id  (3 = observer_mlite; 0=zero, 1=oracle_gt, 2=observer_e4)

Publishes once at the end of each non-overlapping window (default T_w = 3.0 s)
and logs per-window diagnostics to obs_log.csv.
"""
from __future__ import annotations

import argparse
from collections import deque
import csv
import pathlib
import sys
import threading
import time
import numpy as np

import rospy
from nav_msgs.msg import Odometry
from sensor_msgs.msg import Imu
from std_msgs.msg import Float64MultiArray, MultiArrayDimension

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from observer_lite import Observer, ObserverConfig

SOURCE_NAME = "observer_mlite"
SOURCE_ID = 3  # 0=zero, 1=oracle_gt, 2=observer_e4, 3=observer_mlite


def quat_xyzw_to_R(x: float, y: float, z: float, w: float) -> np.ndarray:
    n = np.sqrt(x * x + y * y + z * z + w * w)
    if n < 1e-12:
        return np.eye(3, dtype=np.float64)
    x, y, z, w = x / n, y / n, z / n, w / n
    return np.array([
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w),       2.0 * (x * z + y * w)],
        [2.0 * (x * y + z * w),       1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
        [2.0 * (x * z - y * w),       2.0 * (y * z + x * w),       1.0 - 2.0 * (x * x + y * y)],
    ], dtype=np.float64)


def main() -> None:
    p = argparse.ArgumentParser(description="M-lite online gravity observer ROS node")
    p.add_argument("--imu-topic", type=str, default="/imu/data")
    p.add_argument("--odom-topic", type=str, default="/Odometry")
    p.add_argument("--out-topic", type=str, default="/gauge/tilt_err")
    p.add_argument("--obs-log", type=pathlib.Path, required=True, help="Path to obs_log.csv")
    p.add_argument("--tilt-csv", type=pathlib.Path, default=None, help="Optional tilt_err.csv matching oracle_gt_node")
    p.add_argument("--window-s", type=float, default=3.0)
    p.add_argument("--d-theta", type=float, default=1.0e-2, help="D_theta in deg^2/m")
    p.add_argument("--q-b", type=float, default=1.0e-8, help="Physical bias RW PSD ((m/s^2)^2/s)")
    args = p.parse_args(rospy.myargv(argv=sys.argv)[1:])

    cfg = ObserverConfig(
        window_s=args.window_s,
        D_theta_deg2_per_m=args.d_theta,
        q_b=args.q_b,
    )
    obs = Observer(cfg)
    lock = threading.Lock()
    last_imu_t = [-1.0]
    pending_poses = deque()  # (t, R_IM, p_IM) waiting for IMU to catch up to t

    args.obs_log.parent.mkdir(parents=True, exist_ok=True)
    obs_f = open(args.obs_log, "w", newline="")
    obs_w = csv.writer(obs_f)
    obs_w.writerow([
        "t", "t_start", "t_c", "t_pub_sim", "t_pub_wall", "proc_ms",
        "theta_x", "theta_y", "P_xx", "P_xy", "P_yy",
        "b_x", "b_y", "innov_x", "innov_y", "innov_z", "innov_norm",
        "R_obs_x", "R_obs_y", "R_obs_z", "v_norm", "delta_s", "valid", "source",
    ])
    obs_f.flush()

    tilt_f = None
    tilt_w = None
    if args.tilt_csv is not None:
        args.tilt_csv.parent.mkdir(parents=True, exist_ok=True)
        tilt_f = open(args.tilt_csv, "w", newline="")
        tilt_w = csv.writer(tilt_f)
        tilt_w.writerow(["stamp", "theta_x", "theta_y", "P_xx", "P_xy", "P_yy", "valid", "source"])
        tilt_f.flush()

    rospy.init_node("mlite_observer_node", anonymous=True)
    pub = rospy.Publisher(args.out_topic, Float64MultiArray, queue_size=2000)

    def _emit(est, proc_ms: float) -> None:
        t_pub_sim = rospy.Time.now().to_sec()
        t_pub_wall = time.time()

        out_msg = Float64MultiArray()
        out_msg.layout.dim = [MultiArrayDimension(label=SOURCE_NAME, size=8, stride=8)]
        out_msg.data = [
            float(est.stamp),
            float(est.theta[0]),
            float(est.theta[1]),
            float(est.P[0, 0]),
            float(est.P[0, 1]),
            float(est.P[1, 1]),
            float(est.valid),
            float(SOURCE_ID),
        ]
        pub.publish(out_msg)

        d = est.diag
        innov = d["innov"]
        R_obs_diag = d["R_obs_diag"]
        obs_w.writerow([
            f"{est.stamp:.6f}",
            f"{d['t_start']:.6f}",
            f"{d['t_c']:.6f}",
            f"{t_pub_sim:.6f}",
            f"{t_pub_wall:.6f}",
            f"{proc_ms:.3f}",
            f"{est.theta[0]:.10g}",
            f"{est.theta[1]:.10g}",
            f"{est.P[0, 0]:.10g}",
            f"{est.P[0, 1]:.10g}",
            f"{est.P[1, 1]:.10g}",
            f"{est.b[0]:.10g}",
            f"{est.b[1]:.10g}",
            f"{innov[0]:.10g}",
            f"{innov[1]:.10g}",
            f"{innov[2]:.10g}",
            f"{float(np.linalg.norm(innov)):.10g}",
            f"{R_obs_diag[0]:.10g}",
            f"{R_obs_diag[1]:.10g}",
            f"{R_obs_diag[2]:.10g}",
            f"{d['v_norm']:.6g}",
            f"{d['delta_s']:.6g}",
            int(est.valid),
            SOURCE_NAME,
        ])
        obs_f.flush()

        if tilt_w is not None:
            tilt_w.writerow([
                f"{est.stamp:.6f}",
                f"{est.theta[0]:.10g}",
                f"{est.theta[1]:.10g}",
                f"{est.P[0, 0]:.10g}",
                f"{est.P[0, 1]:.10g}",
                f"{est.P[1, 1]:.10g}",
                int(est.valid),
                SOURCE_NAME,
            ])
            tilt_f.flush()

    def _drain_ready_poses_locked() -> list:
        ready_ests = []
        while pending_poses and last_imu_t[0] >= pending_poses[0][0] - 1e-6:
            pt, R_IM, p_IM = pending_poses.popleft()
            t0 = time.perf_counter()
            est = obs.push_pose(pt, R_IM, p_IM)
            proc_ms = (time.perf_counter() - t0) * 1e3
            if est is not None:
                ready_ests.append((est, proc_ms))
        return ready_ests

    def imu_cb(msg: Imu) -> None:
        t = msg.header.stamp.to_sec()
        acc = np.array([
            msg.linear_acceleration.x,
            msg.linear_acceleration.y,
            msg.linear_acceleration.z,
        ], dtype=np.float64)
        gyr = np.array([
            msg.angular_velocity.x,
            msg.angular_velocity.y,
            msg.angular_velocity.z,
        ], dtype=np.float64)
        with lock:
            if t > last_imu_t[0]:
                obs.push_imu(t, acc, gyr)
                last_imu_t[0] = t
            ready_ests = _drain_ready_poses_locked()
        for est, proc_ms in ready_ests:
            _emit(est, proc_ms)

    def odom_cb(msg: Odometry) -> None:
        t = msg.header.stamp.to_sec()
        pos = msg.pose.pose.position
        ori = msg.pose.pose.orientation
        p_IM = np.array([pos.x, pos.y, pos.z], dtype=np.float64)
        R_IM = quat_xyzw_to_R(ori.x, ori.y, ori.z, ori.w)

        with lock:
            pending_poses.append((t, R_IM, p_IM))
            ready_ests = _drain_ready_poses_locked()
        for est, proc_ms in ready_ests:
            _emit(est, proc_ms)

    rospy.Subscriber(args.imu_topic, Imu, imu_cb, queue_size=50000, tcp_nodelay=True)
    rospy.Subscriber(args.odom_topic, Odometry, odom_cb, queue_size=5000, tcp_nodelay=True)
    rospy.loginfo(
        "[mlite_observer_node] Listening imu=%s odom=%s -> pub=%s (source=%s, id=%d, T_w=%.2fs, D_theta=%.4g, q_b=%.4g)",
        args.imu_topic, args.odom_topic, args.out_topic, SOURCE_NAME, SOURCE_ID,
        cfg.window_s, cfg.D_theta_deg2_per_m, cfg.q_b,
    )
    try:
        rospy.spin()
    finally:
        obs_f.close()
        if tilt_f is not None:
            tilt_f.close()


if __name__ == "__main__":
    main()
