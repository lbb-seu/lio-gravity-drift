#!/usr/bin/env python3
"""E5 Gauge tilt-error publisher node (zero / oracle_gt modes).

Implements INTERFACE_E4E5.md Section 1 & 2:
- Subscribes to LIO /Odometry (I -> M, stamp = lidar_end_time).
- Publishes /gauge/tilt_err as std_msgs/Float64MultiArray with fixed field order:
    data[0]: stamp      (causal lidar_end_time, s)
    data[1]: theta_x    (rad, map frame)
    data[2]: theta_y    (rad, map frame)
    data[3]: P_xx       (rad^2)
    data[4]: P_xy       (rad^2)
    data[5]: P_yy       (rad^2)
    data[6]: valid      (0.0 or 1.0)
    data[7]: source_id  (0=zero, 1=oracle_gt, 2=observer_e4)
- Simultaneously writes tilt_err.csv with columns:
    stamp,theta_x,theta_y,P_xx,P_xy,P_yy,valid,source
"""
import argparse
import ast
import csv
import math
import pathlib
import re
import sys
import yaml
import numpy as np

import rospy
from nav_msgs.msg import Odometry
from std_msgs.msg import Float64MultiArray, MultiArrayDimension

sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import load_gt_leveled, quat_xyzw_to_R

SOURCE_IDS = {"zero": 0, "oracle_gt": 1, "observer_e4": 2}
DEFAULT_CAL_FILE = pathlib.Path("/project/experiments/e5-insertion-hook/prelock/CAL_APPEND.md")
DEFAULT_DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
ORACLE_SIGMA_RAD = math.radians(0.01)
ORACLE_VAR = ORACLE_SIGMA_RAD ** 2


def load_delta_r_cal(cal_path: pathlib.Path) -> np.ndarray:
    """Parse 3x3 rotation matrix Delta R_cal from CAL_APPEND.md."""
    if not cal_path.exists():
        raise FileNotFoundError(f"CAL_APPEND.md not found: {cal_path}")
    text = cal_path.read_text()
    blocks = re.findall(r"```[^\n]*\n(.*?)```", text, flags=re.S)
    for blk in blocks:
        s = blk.strip()
        if s.startswith("[["):
            mat = np.array(ast.literal_eval(s), dtype=np.float64)
            if mat.shape == (3, 3):
                err = np.linalg.norm(mat.T @ mat - np.eye(3), ord="fro")
                det = float(np.linalg.det(mat))
                if err > 1e-6 or abs(det - 1.0) > 1e-6:
                    raise ValueError(f"Invalid SO(3) in {cal_path}: ortho_err={err}, det={det}")
                return mat
    raise ValueError(f"Could not find 3x3 Delta R_cal matrix in {cal_path}")


def load_extrinsic_r(cfg_path: pathlib.Path) -> np.ndarray:
    if cfg_path is None or not cfg_path.exists():
        return np.eye(3, dtype=np.float64)
    data = yaml.safe_load(cfg_path.read_text()) or {}
    ext_r = (data.get("mapping") or {}).get("extrinsic_R")
    if ext_r is None:
        return np.eye(3, dtype=np.float64)
    mat = np.array(ext_r, dtype=np.float64).reshape(3, 3)
    return mat


def main():
    p = argparse.ArgumentParser(description="E5 oracle_gt / zero tilt-error publisher")
    p.add_argument("--mode", choices=["zero", "oracle_gt"], required=True)
    p.add_argument("--seq", type=str, required=True)
    p.add_argument("--data-dir", type=pathlib.Path, default=DEFAULT_DATA_DIR)
    p.add_argument("--cal-file", type=pathlib.Path, default=DEFAULT_CAL_FILE)
    p.add_argument("--config", type=pathlib.Path, default=None)
    p.add_argument("--odom-topic", type=str, default="/Odometry")
    p.add_argument("--out-topic", type=str, default="/gauge/tilt_err")
    p.add_argument("--csv", type=pathlib.Path, required=True)
    p.add_argument("--max-dt", type=float, default=0.06)
    args = p.parse_args(rospy.myargv(argv=sys.argv)[1:])

    R_IL = load_extrinsic_r(args.config)
    gt_t = None
    R_gt_lvl = None
    dR_cal = None
    if args.mode == "oracle_gt":
        dR_cal = load_delta_r_cal(args.cal_file)
        gt_t, _, _, _, R_gt_lvl, _, _ = load_gt_leveled(args.data_dir / args.seq)
        rospy.loginfo(
            "[oracle_gt_node] Loaded GT (%d poses) for %s and Delta R_cal from %s",
            len(gt_t), args.seq, str(args.cal_file),
        )

    args.csv.parent.mkdir(parents=True, exist_ok=True)
    csv_f = open(args.csv, "w", newline="")
    csv_w = csv.writer(csv_f)
    csv_w.writerow(["stamp", "theta_x", "theta_y", "P_xx", "P_xy", "P_yy", "valid", "source"])
    csv_f.flush()

    rospy.init_node("e5_oracle_gt_node", anonymous=True)
    pub = rospy.Publisher(args.out_topic, Float64MultiArray, queue_size=2000)

    e_z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    source_name = args.mode
    source_id = SOURCE_IDS[source_name]

    def odom_cb(msg: Odometry):
        stamp = msg.header.stamp.to_sec()
        if args.mode == "zero":
            theta_x = 0.0
            theta_y = 0.0
            P_xx, P_xy, P_yy = 0.0, 0.0, 0.0
            valid = 1
        else:
            q = msg.pose.pose.orientation
            R_MI = quat_xyzw_to_R(np.array([q.x, q.y, q.z, q.w], dtype=np.float64))
            R_ML = R_MI @ R_IL
            j = int(np.searchsorted(gt_t, stamp))
            best_idx = -1
            best_dt = args.max_dt + 1.0
            for k in (j - 1, j):
                if 0 <= k < len(gt_t):
                    dt = abs(float(gt_t[k]) - stamp)
                    if dt <= args.max_dt and dt < best_dt:
                        best_dt = dt
                        best_idx = k
            if best_idx >= 0:
                u_M = R_ML @ dR_cal @ R_gt_lvl[best_idx].T @ e_z
                theta_x = float(u_M[1])
                theta_y = float(-u_M[0])
                valid = 1
            else:
                theta_x = 0.0
                theta_y = 0.0
                valid = 0
            P_xx, P_xy, P_yy = ORACLE_VAR, 0.0, ORACLE_VAR

        out_msg = Float64MultiArray()
        out_msg.layout.dim = [MultiArrayDimension(label=source_name, size=8, stride=8)]
        out_msg.data = [
            float(stamp),
            float(theta_x),
            float(theta_y),
            float(P_xx),
            float(P_xy),
            float(P_yy),
            float(valid),
            float(source_id),
        ]
        pub.publish(out_msg)
        csv_w.writerow([
            f"{stamp:.6f}",
            f"{theta_x:.10g}",
            f"{theta_y:.10g}",
            f"{P_xx:.10g}",
            f"{P_xy:.10g}",
            f"{P_yy:.10g}",
            valid,
            source_name,
        ])
        csv_f.flush()

    rospy.Subscriber(args.odom_topic, Odometry, odom_cb, queue_size=2000)
    try:
        rospy.spin()
    finally:
        csv_f.close()


if __name__ == "__main__":
    main()
