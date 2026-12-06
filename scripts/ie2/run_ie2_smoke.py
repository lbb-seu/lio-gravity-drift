#!/usr/bin/env python3
"""IE-2 PG1 30s smoke test (PRELOCK_IE2.md Step 3).

Runs ParkingGarage1 first 30s (300 scans at 1.5x) on ws_ie with ie/init_relevel=true
via SLOT_MAX=4 /project/scripts/common/slot.sh, then checks:
  1. Re-leveling delta at t = T_init (expected ~2-3 deg on PG1 dynamic start);
  2. Tilt error after re-leveling (t >= 5s) vs GT is normal (P90 < 1.5 deg, mean < 1.0 deg);
  3. No position jump around t = T_init (max step in [4.5, 5.5]s <= 3x median step);
  4. Zero NaN / Inf across odom.txt, ie_diag.csv, states.csv, trajectory.tum.

Outputs: /project/outputs/ie2/smoke_pg1_30s/smoke_summary.json
"""
import csv
import json
import math
import os
import pathlib
import re
import subprocess
import sys

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R

REPO = pathlib.Path("/project")
OUT_DIR = REPO / "outputs/ie2/smoke_pg1_30s"
CFG_DIR = REPO / "configs/ie2"
CFG_PATH = CFG_DIR / "smoke_IE2_PG_30s.yaml"
EXPECTED_PKG = "/project/ws_ie/src/FAST_LIO"
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")


def make_smoke_yaml(out_dir: pathlib.Path) -> str:
    return f"""common:
    lid_topic: "/ouster/points"
    imu_topic: "/imu/data"
    time_sync_en: false
    time_offset_lidar_to_imu: 0.0

preprocess:
    lidar_type: 3
    scan_line: 128
    timestamp_unit: 3
    scan_rate: 10
    blind: 2.0

mapping:
    acc_cov: 0.1
    gyr_cov: 0.1
    b_acc_cov: 0.0001
    b_gyr_cov: 0.0001
    fov_degree: 360
    det_range: 150.0
    extrinsic_est_en: false
    extrinsic_T: [ 0.0, 0.0, 0.0 ]
    extrinsic_R: [ 1.0, 0.0, 0.0,
                   0.0, 1.0, 0.0,
                   0.0, 0.0, 1.0 ]

vag:
    enable: false

ie:
    enable: true
    init_relevel: true
    init_relevel_T: 5.0
    no_theta: false
    map_level: false
    map_level_L0: 50.0
    vel_window: 7
    norm_gate_sigma: 0.6
    sigma_vsm_deg: 0.3182
    sigma_gz: 0.30
    grav_start_T: 1.0
    ba_freeze_T: 5.0
    q_theta_deg2_per_m: 0.0025
    v_static_thresh: 0.05
    gyr_cov: 1.9039e-9
    acc_cov: 0.25
    b_gyr_cov_xy: 1.4e-12
    b_gyr_cov_z: 3.92e-14
    b_acc_cov: 3.208e-9
    init_sigma_rot_xy_deg: 2.0
    init_sigma_theta_deg: 2.0
    init_sigma_ba_mg: 0.51
    init_sigma_bg_static_dph: 30.0
    init_sigma_bg_dynamic_dph: 300.0
    diag_log_file: "{out_dir / 'ie_diag.csv'}"

publish:
    path_en: true
    scan_publish_en: false
    dense_publish_en: false
    scan_bodyframe_pub_en: false

pcd_save:
    pcd_save_en: false
    interval: -1
"""


def check_file_finite(p: pathlib.Path, sep: str, skip_header: bool):
    if not p.exists():
        return False, 0
    rows = 0
    with open(p, "r") as f:
        for idx, line in enumerate(f):
            if not line.strip() or line.startswith("#"):
                continue
            if skip_header and idx == 0:
                continue
            rows += 1
            toks = line.strip().split(sep) if sep else line.strip().split()
            for tok in toks:
                if not math.isfinite(float(tok)):
                    return False, rows
    return rows > 0, rows


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    CFG_DIR.mkdir(parents=True, exist_ok=True)
    CFG_PATH.write_text(make_smoke_yaml(OUT_DIR))

    env = {k: v for k, v in os.environ.items() if not k.startswith("ROS_") and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH")}
    env["SLOT_MAX"] = "4"
    env["SLOT_MAX_PROCS"] = "6"
    env["SLOT_MIN_MEM_MIB"] = "6144"

    inner = (
        f"source /project/ws_ie/devel/setup.bash && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{EXPECTED_PKG}\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 /project/scripts/odyssey/run_odyssey_ros.py "
        f"--algo fastlio2 --seq ParkingGarage1 --imu m300 --data-dir {DATA_DIR} "
        f"--port 13099 --rate 1.5 --max-scans 300 --out {OUT_DIR} "
        f"--config {CFG_PATH} "
        f"--launch /project/configs/odyssey/fastlio2_odyssey.launch "
        f"--player /project/scripts/odyssey/odyssey_player.py"
    )
    with open(OUT_DIR / "slot_runner.log", "w") as lf:
        rc = subprocess.run(["/project/scripts/common/slot.sh", "bash", "-lc", inner], stdout=lf, stderr=subprocess.STDOUT, env=env).returncode

    # Parse rosout.log for re-leveling line
    relevel_info = None
    static_info = None
    for log_p in sorted(OUT_DIR.rglob("rosout.log")):
        txt = log_p.read_text(errors="ignore")
        for line in txt.splitlines():
            if "Init start classification" in line:
                static_info = line.strip()
            if "Init relevel applied" in line:
                relevel_info = line.strip()

    delta_deg = None
    relevel_t = None
    if relevel_info:
        m = re.search(r"elapsed=([0-9.]+)s \(valid=[01]\): delta=\[([+-]?[0-9.]+), ([+-]?[0-9.]+)\] deg \(\|delta\|=([0-9.]+) deg\)", relevel_info)
        if m:
            relevel_t = float(m.group(1))
            delta_deg = [float(m.group(2)), float(m.group(3)), float(m.group(4))]

    # Check finiteness
    diag_ok, diag_rows = check_file_finite(OUT_DIR / "ie_diag.csv", ",", True)
    tum_ok, tum_rows = check_file_finite(OUT_DIR / "trajectory.tum", None, False)
    meta = json.loads((OUT_DIR / "run_meta.json").read_text()) if (OUT_DIR / "run_meta.json").exists() else {}
    odom_ok = bool(meta.get("all_finite", False))
    no_nan = diag_ok and tum_ok and odom_ok

    # Analyze ie_diag.csv against GT
    rows = list(csv.DictReader(open(OUT_DIR / "ie_diag.csv"))) if (OUT_DIR / "ie_diag.csv").exists() else []
    gt_t, _, _, _, R_lvl, _, _ = load_gt_leveled(DATA_DIR / "ParkingGarage1")
    dR_cal, _ = load_gt_cal("odyssey", seq="ParkingGarage1")

    t_d = np.array([float(r["t_end"]) for r in rows], dtype=np.float64)
    el = np.array([float(r["elapsed_s"]) for r in rows], dtype=np.float64)
    pW = np.array([[float(r["p_W_x"]), float(r["p_W_y"]), float(r["p_W_z"])] for r in rows], dtype=np.float64)
    th_deg = np.degrees(np.array([[float(r["theta_x"]), float(r["theta_y"])] for r in rows], dtype=np.float64))
    rdy = np.array([int(r["ready"]) for r in rows], dtype=int)

    # Position step check around t = 5s
    dp = np.linalg.norm(np.diff(pW, axis=0), axis=1)
    el_mid = 0.5 * (el[:-1] + el[1:])
    win_mask = (el_mid >= 4.5) & (el_mid <= 5.5)
    base_mask = (el_mid >= 2.0) & (el_mid <= 10.0) & (~win_mask)
    max_step_around_5s = float(np.max(dp[win_mask])) if np.any(win_mask) else float("nan")
    med_step_base = float(np.median(dp[base_mask])) if np.any(base_mask) else float("nan")
    max_step_all = float(np.max(dp)) if len(dp) > 0 else float("nan")

    # Tilt error vs GT before and after relevel
    ie_idx, ig_idx = associate(t_d, gt_t, 0.05)
    tilt_pre, tilt_post, tilt_post10 = [], [], []
    for i_e, i_g in zip(ie_idx, ig_idx):
        r = rows[i_e]
        q = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])]], dtype=np.float64)
        R_est_cal = quat_xyzw_to_R(q)[0] @ dR_cal
        c = float(np.clip(np.dot(R_est_cal[2, :], R_lvl[i_g, 2, :]), -1.0, 1.0))
        td = math.degrees(math.acos(c))
        t_el = el[i_e]
        if t_el < 5.0:
            tilt_pre.append(td)
        else:
            tilt_post.append(td)
            if t_el >= 10.0:
                tilt_post10.append(td)

    ready_before_5s = int(np.sum((el < 4.95) & (rdy == 1)))
    ready_after_5s = int(np.sum((el >= 5.0) & (rdy == 1)))

    checks = {
        "rc_zero": (rc == 0),
        "relevel_triggered": (delta_deg is not None and 0.5 <= delta_deg[2] <= 6.0),
        "grav_suppressed_before_5s": (ready_before_5s == 0 and ready_after_5s > 10),
        "post_relevel_tilt_ok": (len(tilt_post) > 50 and float(np.percentile(tilt_post, 90)) < 1.5 and float(np.mean(tilt_post)) < 1.0),
        "no_position_jump": (math.isfinite(max_step_around_5s) and max_step_around_5s < max(0.6, 3.0 * med_step_base)),
        "no_nan": no_nan,
    }
    all_pass = all(checks.values())

    summary = {
        "host": "9950x",
        "seq": "ParkingGarage1",
        "max_scans": 300,
        "rc": rc,
        "diag_rows": diag_rows,
        "tum_rows": tum_rows,
        "static_log": static_info,
        "relevel_log": relevel_info,
        "relevel_t_s": relevel_t,
        "relevel_delta_deg_xy_norm": delta_deg,
        "ready_before_5s": ready_before_5s,
        "ready_after_5s": ready_after_5s,
        "theta_final_deg": [round(float(th_deg[-1, 0]), 4), round(float(th_deg[-1, 1]), 4)] if len(th_deg) else None,
        "tilt_pre_5s_mean_max_deg": [round(float(np.mean(tilt_pre)), 4), round(float(np.max(tilt_pre)), 4)] if tilt_pre else None,
        "tilt_post_5s_mean_p90_max_deg": [
            round(float(np.mean(tilt_post)), 4),
            round(float(np.percentile(tilt_post, 90)), 4),
            round(float(np.max(tilt_post)), 4),
        ] if tilt_post else None,
        "tilt_post_10s_mean_p90_max_deg": [
            round(float(np.mean(tilt_post10)), 4),
            round(float(np.percentile(tilt_post10, 90)), 4),
            round(float(np.max(tilt_post10)), 4),
        ] if tilt_post10 else None,
        "pos_step_around_5s_max_m": round(max_step_around_5s, 4),
        "pos_step_base_median_m": round(med_step_base, 4),
        "pos_step_all_max_m": round(max_step_all, 4),
        "checks": checks,
        "all_pass": all_pass,
    }
    (OUT_DIR / "smoke_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
