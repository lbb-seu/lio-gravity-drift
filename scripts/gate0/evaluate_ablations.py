#!/usr/bin/env python3
"""Evaluate FAST-LIO2 ablation trajectories using exact Bunker RTK protocol."""
import argparse
import hashlib
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, "/workspace/scripts/bunker")
from rtk_math import align_se3, align_yaw, associate

GT_PATH = pathlib.Path(
    "/workspace/results/bunker/ground_truth/20260720_151037-enu-positions.txt"
)
BASELINE_DIR = pathlib.Path(
    "/workspace/results/bunker/20261110T123823+0800-fastlio2-20260720_151037"
)
WORK_DIR = pathlib.Path("/workspace/work/paper-gate0/fastlio2-ablations")
SCHEMA_PATH = pathlib.Path(
    "/workspace/algorithms/fastlio2-covariance/config/log-schema.json"
)


def quat_xyzw_to_euler_zyx_deg(q):
    """Intrinsic ZYX (yaw-pitch-roll) in degrees; matches scripts/bunker/inspect_attitude.py."""
    q = np.asarray(q, dtype=float)
    x, y, z, w = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    roll = np.degrees(np.arctan2(2.0 * (w * x + y * z), 1.0 - 2.0 * (x * x + y * y)))
    pitch = np.degrees(np.arcsin(np.clip(2.0 * (w * y - z * x), -1.0, 1.0)))
    yaw = np.degrees(np.arctan2(2.0 * (w * z + x * y), 1.0 - 2.0 * (y * y + z * z)))
    return roll, pitch, yaw


def quat_xyzw_to_rotmat(q):
    x, y, z, w = q
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ],
        dtype=float,
    )


def evaluate_trajectory(tum_path, gt, states_path=None):
    est = np.loadtxt(tum_path, ndmin=2)
    assert np.isfinite(est).all() and (np.diff(est[:, 0]) > 0).all(), f"Bad tum: {tum_path}"
    pairs = associate(est[:, 0], gt[:, 0], max_dt=0.05)
    pair = np.asarray(pairs)
    ie = pair[:, 0].astype(int)
    ig = pair[:, 1].astype(int)

    x = est[ie, 1:4]
    y = gt[ig, 1:4]

    r_se3, t_se3 = align_se3(x, y)
    se3_aligned = x @ r_se3.T + t_se3
    se3_err = np.linalg.norm(se3_aligned - y, axis=1)

    r_yaw, t_yaw = align_yaw(x, y)
    yaw_aligned = x @ r_yaw.T + t_yaw
    diff = yaw_aligned - y
    horiz = np.linalg.norm(diff[:, :2], axis=1)
    vert = diff[:, 2]

    # Endpoint Z error: both yaw-aligned final Z error (yaw_z[-1] - gt_z[-1])
    # and start-anchored delta-Z error ((est_z[-1]-est_z[0]) - (gt_z[-1]-gt_z[0]))
    end_z_yaw_aligned_err = float(vert[-1])
    end_z_start_anchored_err = float(
        (x[-1, 2] - x[0, 2]) - (y[-1, 2] - y[0, 2])
    )

    roll, pitch, yaw_ang = quat_xyzw_to_euler_zyx_deg(est[:, 4:8])

    res = {
        "trajectory_path": str(tum_path),
        "trajectory_sha256": hashlib.sha256(tum_path.read_bytes()).hexdigest(),
        "poses": int(len(est)),
        "matched_positions": int(len(pairs)),
        "estimate_match_fraction": float(len(pairs) / len(est)),
        "stamp_range": [float(est[0, 0]), float(est[-1, 0])],
        "max_odom_gap_s": float(np.diff(est[:, 0]).max()),
        "se3_ate_rmse_m": float(np.sqrt(np.mean(se3_err ** 2))),
        "se3_ate_median_m": float(np.median(se3_err)),
        "se3_ate_max_m": float(np.max(se3_err)),
        "yaw_horizontal_rmse_m": float(np.sqrt(np.mean(horiz ** 2))),
        "yaw_vertical_rmse_m": float(np.sqrt(np.mean(vert ** 2))),
        "yaw_vertical_median_abs_m": float(np.median(np.abs(vert))),
        "yaw_vertical_max_abs_m": float(np.max(np.abs(vert))),
        "yaw_degrees": float(np.degrees(np.arctan2(r_yaw[1, 0], r_yaw[0, 0]))),
        "endpoint_z_error_start_anchored_m": end_z_start_anchored_err,
        "endpoint_z_error_yaw_aligned_m": end_z_yaw_aligned_err,
        "raw_z_start_m": float(est[0, 3]),
        "raw_z_end_m": float(est[-1, 3]),
        "raw_z_extent_m": float(np.ptp(est[:, 3])),
        "gt_z_delta_m": float(y[-1, 2] - y[0, 2]),
        "attitude_zyx_deg": {
            "start_roll": float(roll[0]),
            "start_pitch": float(pitch[0]),
            "start_yaw": float(yaw_ang[0]),
            "end_roll": float(roll[-1]),
            "end_pitch": float(pitch[-1]),
            "end_yaw": float(yaw_ang[-1]),
            "roll_range": [float(roll.min()), float(roll.max())],
            "pitch_range": [float(pitch.min()), float(pitch.max())],
        },
    }

    if states_path is not None and states_path.exists() and states_path.stat().st_size > 0:
        schema = json.loads(SCHEMA_PATH.read_text())["columns"]
        d = np.loadtxt(states_path, delimiter=",", ndmin=2)
        c = {k: d[:, i] for i, k in enumerate(schema)}
        n = len(d)
        q_ext = np.column_stack(
            [c["post_ext_qx"], c["post_ext_qy"], c["post_ext_qz"], c["post_ext_qw"]]
        )
        t_ext = np.column_stack(
            [c["post_ext_t_x"], c["post_ext_t_y"], c["post_ext_t_z"]]
        )
        ext_r, ext_p, ext_y = quat_xyzw_to_euler_zyx_deg(q_ext)
        # Rotation angle from identity: 2 * arccos(|qw|)
        ext_angle_deg = np.degrees(2.0 * np.arccos(np.clip(np.abs(q_ext[:, 3]), -1.0, 1.0)))

        g = np.column_stack([c["post_g_x"], c["post_g_y"], c["post_g_z"]])
        g_angle_deg = np.degrees(
            np.arccos(np.clip(-g[:, 2] / np.linalg.norm(g, axis=1), -1.0, 1.0))
        )
        bg = np.column_stack([c["post_bg_x"], c["post_bg_y"], c["post_bg_z"]])
        ba = np.column_stack([c["post_ba_x"], c["post_ba_y"], c["post_ba_z"]])

        q_rot_end = np.array(
            [c["post_qx"][-1], c["post_qy"][-1], c["post_qz"][-1], c["post_qw"][-1]]
        )
        R_end = quat_xyzw_to_rotmat(q_rot_end)
        end_tilt_deg = float(np.degrees(np.arccos(np.clip(R_end[2, 2], -1.0, 1.0))))

        # Trajectory checkpoints (0%, 25%, 50%, 75%, 100%) for extrinsic convergence
        checkpoints = {}
        for frac, label in [(0.0, "0pct"), (0.1, "10pct"), (0.25, "25pct"), (0.5, "50pct"), (0.75, "75pct"), (1.0, "100pct")]:
            idx = min(n - 1, int(round(frac * (n - 1))))
            checkpoints[label] = {
                "frame": idx,
                "t_rel_s": float(c["scan_end"][idx] - c["scan_end"][0]),
                "ext_euler_zyx_deg": [float(ext_r[idx]), float(ext_p[idx]), float(ext_y[idx])],
                "ext_angle_deg": float(ext_angle_deg[idx]),
                "ext_T_m": [float(v) for v in t_ext[idx]],
                "P_extR_diag": [float(c[f"post_P{i}"][idx]) for i in [6, 7, 8]],
                "P_extT_diag": [float(c[f"post_P{i}"][idx]) for i in [9, 10, 11]],
            }

        res["state_log"] = {
            "frames": int(n),
            "matches_min": float(c["effective_matches"].min()),
            "matches_median": float(np.median(c["effective_matches"])),
            "mean_abs_residual_median_m": float(
                np.nanmedian(c["last_linearization_mean_abs_residual_m"])
            ),
            "end_tilt_deg": end_tilt_deg,
            "end_gravity_world_angle_deg": float(g_angle_deg[-1]),
            "end_bg_rad_s": [float(v) for v in bg[-1]],
            "end_ba_m_s2": [float(v) for v in ba[-1]],
            "end_g_m_s2": [float(v) for v in g[-1]],
            "extrinsic_end": {
                "R_matrix": quat_xyzw_to_rotmat(q_ext[-1]).tolist(),
                "quat_xyzw": [float(v) for v in q_ext[-1]],
                "euler_zyx_deg": {
                    "roll": float(ext_r[-1]),
                    "pitch": float(ext_p[-1]),
                    "yaw": float(ext_y[-1]),
                },
                "total_angle_deg": float(ext_angle_deg[-1]),
                "max_angle_deg": float(ext_angle_deg.max()),
                "T_m": [float(v) for v in t_ext[-1]],
                "T_norm_m": float(np.linalg.norm(t_ext[-1])),
                "P_extR_diag_start": [float(c[f"pre_P{i}"][0]) for i in [6, 7, 8]],
                "P_extR_diag_end": [float(c[f"post_P{i}"][-1]) for i in [6, 7, 8]],
                "P_extT_diag_start": [float(c[f"pre_P{i}"][0]) for i in [9, 10, 11]],
                "P_extT_diag_end": [float(c[f"post_P{i}"][-1]) for i in [9, 10, 11]],
            },
            "extrinsic_checkpoints": checkpoints,
        }
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--verify-baseline-only", action="store_true")
    a = p.parse_args()

    gt = np.loadtxt(GT_PATH, ndmin=2)
    base_ref = json.loads((BASELINE_DIR / "rtk-metrics.json").read_text())
    base_eval = evaluate_trajectory(BASELINE_DIR / "trajectory.tum", gt)

    ref_z = base_ref["yaw_translation_position_alignment"]["vertical_rmse_m"]
    ref_h = base_ref["yaw_translation_position_alignment"]["horizontal_rmse_m"]
    ref_se3 = base_ref["se3_rigid_position_alignment"]["ate_rmse_m"]
    ref_m = base_ref["association"]["matched_positions"]

    assert abs(base_eval["yaw_vertical_rmse_m"] - ref_z) < 1e-9, (base_eval["yaw_vertical_rmse_m"], ref_z)
    assert abs(base_eval["yaw_horizontal_rmse_m"] - ref_h) < 1e-9, (base_eval["yaw_horizontal_rmse_m"], ref_h)
    assert abs(base_eval["se3_ate_rmse_m"] - ref_se3) < 1e-9, (base_eval["se3_ate_rmse_m"], ref_se3)
    assert base_eval["matched_positions"] == ref_m, (base_eval["matched_positions"], ref_m)

    print(
        f"BASELINE PROTOCOL VERIFIED EXACT MATCH: "
        f"poses={base_eval['poses']}, matched={base_eval['matched_positions']}, "
        f"yaw_Z_RMSE={base_eval['yaw_vertical_rmse_m']:.6f} m (ref {ref_z:.6f}), "
        f"yaw_H_RMSE={base_eval['yaw_horizontal_rmse_m']:.6f} m, "
        f"SE3_ATE={base_eval['se3_ate_rmse_m']:.6f} m, "
        f"end_Z_err(start-anchored)={base_eval['endpoint_z_error_start_anchored_m']:.2f} m, "
        f"end_Z_err(yaw-aligned)={base_eval['endpoint_z_error_yaw_aligned_m']:.2f} m, "
        f"end_roll={base_eval['attitude_zyx_deg']['end_roll']:.2f} deg, "
        f"end_pitch={base_eval['attitude_zyx_deg']['end_pitch']:.2f} deg"
    )

    if a.verify_baseline_only:
        return

    exps = [
        ("exp_E", "extrinsic_est_en: true", WORK_DIR / "exp_E"),
        ("exp_T_neg", "time_offset_lidar_to_imu: -0.03", WORK_DIR / "exp_T_neg"),
        ("exp_T_pos", "time_offset_lidar_to_imu: +0.03", WORK_DIR / "exp_T_pos"),
    ]

    summary = {
        "bag": "/mnt/nvme/Bunker/20260720_151037.bag",
        "gt_positions_file": str(GT_PATH),
        "gt_positions_sha256": hashlib.sha256(GT_PATH.read_bytes()).hexdigest(),
        "protocol": "Exact Bunker RTK-SUMMARY.json protocol via scripts/bunker/rtk_math.py (unique nearest <=0.05s, no scale/time-offset fit, SE(3) rigid and yaw-only ENU alignments)",
        "baseline_verification": {
            "passed": True,
            "ref_yaw_vertical_rmse_m": ref_z,
            "reproduced_yaw_vertical_rmse_m": base_eval["yaw_vertical_rmse_m"],
            "abs_diff_m": abs(base_eval["yaw_vertical_rmse_m"] - ref_z),
        },
        "baseline": base_eval,
        "experiments": {},
    }

    for key, desc, exp_dir in exps:
        ev = evaluate_trajectory(
            exp_dir / "trajectory.tum", gt, exp_dir / "states.csv"
        )
        ev["description"] = desc
        manifest = json.loads((exp_dir / "manifest.json").read_text())
        ev["manifest_summary"] = {
            "port": manifest["port"],
            "state": manifest["state"],
            "wall_seconds": manifest["wall_seconds"],
            "param_guard": manifest.get("param_guard"),
        }
        summary["experiments"][key] = ev
        (exp_dir / "rtk-metrics.json").write_text(json.dumps(ev, indent=2) + "\n")

    (WORK_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("Wrote", WORK_DIR / "summary.json")


if __name__ == "__main__":
    main()
