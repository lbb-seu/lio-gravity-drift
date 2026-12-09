#!/usr/bin/env python3
"""IE-3 60s smoke tests on ParkingGarage1 and Beltway1 (PRELOCK_IE3.md).

Runs PG1 first 60s (600 scans, 1.5x) and Beltway1 first 60s (600 scans, 1.5x)
via SLOT_MAX=4 /project/scripts/common/slot.sh on ws_ie, and checks:
  1. Zero NaN / Inf across trajectory.tum, trajectory_raw.tum, ie_diag.csv, states.csv, run_meta.json;
  2. Both trajectory.tum and trajectory_raw.tum written with valid rows;
  3. PG1 classified as dynamic start (static=0) with re-leveling triggered;
  4. b_g strictly unchanged on [0, 1] s on both PG1 and Beltway1;
  5. At PG1 re-leveling scan, roll sigma_rot_x >= 0.5 * sigma_init (no collapse).

Outputs: /project/outputs/ie3/smoke_summary.json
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
import yaml

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R

REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/ie3"
CFG_DIR = REPO / "configs/ie3"
BASE_CFG = CFG_DIR / "ie3.yaml"
EXPECTED_PKG = "/project/ws_ie/src/FAST_LIO"
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")


def check_file_finite(p: pathlib.Path, sep, skip_header: bool):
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


def run_one(seq: str, port: int, out_dir: pathlib.Path, cfg_path: pathlib.Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg = yaml.safe_load(BASE_CFG.read_text())
    cfg["ie"]["diag_log_file"] = str(out_dir / "ie_diag.csv")
    cfg["ie"]["raw_traj_file"] = str(out_dir / "trajectory_raw.tum")
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False))

    env = {
        k: v for k, v in os.environ.items()
        if not k.startswith("ROS_") and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH")
    }
    env["SLOT_MAX"] = "4"
    env["SLOT_MAX_PROCS"] = "6"
    env["SLOT_MIN_MEM_MIB"] = "6144"

    inner = (
        f"source /project/ws_ie/devel/setup.bash && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{EXPECTED_PKG}\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 /project/scripts/odyssey/run_odyssey_ros.py "
        f"--algo fastlio2 --seq {seq} --imu m300 --data-dir {DATA_DIR} "
        f"--port {port} --rate 1.5 --max-scans 600 --out {out_dir} "
        f"--config {cfg_path} "
        f"--launch /project/configs/odyssey/fastlio2_odyssey.launch "
        f"--player /project/scripts/odyssey/odyssey_player.py"
    )
    with open(out_dir / "slot_runner.log", "w") as lf:
        rc = subprocess.run(
            ["/project/scripts/common/slot.sh", "bash", "-lc", inner],
            stdout=lf, stderr=subprocess.STDOUT, env=env,
        ).returncode

    # Parse rosout.log
    static_line = None
    relevel_line = None
    bg_init_line = None
    ba_unlock_line = None
    for log_p in sorted(out_dir.rglob("rosout.log")):
        txt = log_p.read_text(errors="ignore")
        for line in txt.splitlines():
            if "Init start classification" in line:
                static_line = line.strip()
            if "Init relevel applied" in line:
                relevel_line = line.strip()
            if "start bg init at" in line:
                bg_init_line = line.strip()
            if "Unlocked b_a at" in line:
                ba_unlock_line = line.strip()

    static_flag = None
    if static_line:
        m = re.search(r"static=([01])", static_line)
        if m:
            static_flag = int(m.group(1))

    relevel_t = None
    delta_deg = None
    sigma_init_deg = None
    if relevel_line:
        m = re.search(
            r"elapsed=([0-9.]+)s \(valid=[01]\): delta=\[([+-]?[0-9.]+), ([+-]?[0-9.]+)\] deg \(\|delta\|=([0-9.]+) deg\).*sigma_init=([0-9.]+) deg",
            relevel_line,
        )
        if m:
            relevel_t = float(m.group(1))
            delta_deg = [float(m.group(2)), float(m.group(3)), float(m.group(4))]
            sigma_init_deg = float(m.group(5))

    # Finiteness checks
    diag_ok, diag_rows = check_file_finite(out_dir / "ie_diag.csv", ",", True)
    tum_ok, tum_rows = check_file_finite(out_dir / "trajectory.tum", None, False)
    raw_ok, raw_rows = check_file_finite(out_dir / "trajectory_raw.tum", None, False)
    states_ok, states_rows = check_file_finite(out_dir / "states.csv", ",", True)
    meta = json.loads((out_dir / "run_meta.json").read_text()) if (out_dir / "run_meta.json").exists() else {}
    odom_ok = bool(meta.get("all_finite", False))
    no_nan = diag_ok and tum_ok and raw_ok and states_ok and odom_ok

    # Check both trajectories written & position separation
    both_traj_written = (tum_rows >= 450) and (raw_rows >= 450) and (abs(tum_rows - raw_rows) <= 5)
    traj_max_pos_diff_m = None
    traj_max_quat_diff = None
    if tum_ok and raw_ok:
        a_main = np.loadtxt(out_dir / "trajectory.tum")
        a_raw = np.loadtxt(out_dir / "trajectory_raw.tum")
        idx_m, idx_r = associate(a_main[:, 0], a_raw[:, 0], 1e-4)
        if len(idx_m) > 0:
            traj_max_pos_diff_m = float(np.max(np.linalg.norm(a_main[idx_m, 1:4] - a_raw[idx_r, 1:4], axis=1)))
            traj_max_quat_diff = float(np.max(np.linalg.norm(a_main[idx_m, 4:8] - a_raw[idx_r, 4:8], axis=1)))

    # Read ie_diag.csv
    rows = list(csv.DictReader(open(out_dir / "ie_diag.csv"))) if diag_ok else []
    el = np.array([float(r["elapsed_s"]) for r in rows], dtype=np.float64)
    t_d = np.array([float(r["t_end"]) for r in rows], dtype=np.float64)
    bg = np.array([[float(r["b_gx"]), float(r["b_gy"]), float(r["b_gz"])] for r in rows], dtype=np.float64)
    ba = np.array([[float(r["b_ax"]), float(r["b_ay"]), float(r["b_az"])] for r in rows], dtype=np.float64)
    s_rot_x_deg = np.degrees(np.sqrt(np.maximum(0.0, np.array([float(r["P_3"]) for r in rows]))))
    s_rot_y_deg = np.degrees(np.sqrt(np.maximum(0.0, np.array([float(r["P_4"]) for r in rows]))))
    s_th_x_deg = np.degrees(np.sqrt(np.maximum(0.0, np.array([float(r["P_21"]) for r in rows]))))
    s_th_y_deg = np.degrees(np.sqrt(np.maximum(0.0, np.array([float(r["P_22"]) for r in rows]))))

    # Check b_g unchanged on [0, 1) s
    mask_0_1 = (el >= 0.0) & (el < 1.0)
    n_0_1 = int(np.sum(mask_0_1))
    bg_0_1_max_change = float(np.max(np.linalg.norm(bg[mask_0_1] - bg[mask_0_1][0], axis=1))) if n_0_1 > 0 else float("nan")
    bg_0_1_max_norm = float(np.max(np.linalg.norm(bg[mask_0_1], axis=1))) if n_0_1 > 0 else float("nan")
    bg_unchanged_0_1s = (n_0_1 >= 3) and (bg_0_1_max_change < 1e-12)

    # Check roll sigma at re-leveling scan (PG1)
    relevel_s_rot_x_deg = None
    relevel_s_rot_y_deg = None
    relevel_s_th_x_deg = None
    relevel_s_th_y_deg = None
    relevel_roll_ratio = None
    relevel_pitch_ratio = None
    if relevel_t is not None and len(el) > 0:
        idx_rl = int(np.argmin(np.abs(el - relevel_t)))
        relevel_s_rot_x_deg = float(s_rot_x_deg[idx_rl])
        relevel_s_rot_y_deg = float(s_rot_y_deg[idx_rl])
        relevel_s_th_x_deg = float(s_th_x_deg[idx_rl])
        relevel_s_th_y_deg = float(s_th_y_deg[idx_rl])
        if sigma_init_deg and sigma_init_deg > 0:
            relevel_roll_ratio = relevel_s_rot_x_deg / sigma_init_deg
            relevel_pitch_ratio = relevel_s_rot_y_deg / sigma_init_deg

    # Tilt vs GT (informational)
    gt_t, _, _, _, R_lvl, _, _ = load_gt_leveled(DATA_DIR / seq)
    dR_cal, _ = load_gt_cal("odyssey", seq=seq)
    ie_idx, ig_idx = associate(t_d, gt_t, 0.05)
    tilt_post5 = []
    for i_e, i_g in zip(ie_idx, ig_idx):
        if el[i_e] < 5.0:
            continue
        r = rows[i_e]
        q = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])]], dtype=np.float64)
        R_est_cal = quat_xyzw_to_R(q)[0] @ dR_cal
        c = float(np.clip(np.dot(R_est_cal[2, :], R_lvl[i_g, 2, :]), -1.0, 1.0))
        tilt_post5.append(math.degrees(math.acos(c)))

    checks = {
        "rc_zero": (rc == 0),
        "no_nan": no_nan,
        "both_trajectories_written": both_traj_written,
        "bg_unchanged_0_1s": bg_unchanged_0_1s,
    }
    if seq == "ParkingGarage1":
        checks["pg1_dynamic_start"] = (static_flag == 0 and relevel_t is not None)
        checks["relevel_roll_sigma_no_collapse"] = (
            relevel_roll_ratio is not None and relevel_roll_ratio >= 0.5
        )
    else:
        checks["bw1_static_start"] = (static_flag == 1 and relevel_t is None)

    return {
        "seq": seq,
        "rc": rc,
        "diag_rows": diag_rows,
        "tum_rows": tum_rows,
        "raw_tum_rows": raw_rows,
        "states_rows": states_rows,
        "traj_max_pos_diff_m": round(traj_max_pos_diff_m, 6) if traj_max_pos_diff_m is not None else None,
        "traj_max_quat_diff": round(traj_max_quat_diff, 8) if traj_max_quat_diff is not None else None,
        "static_flag": static_flag,
        "static_log": static_line,
        "bg_init_log": bg_init_line,
        "ba_unlock_log": ba_unlock_line,
        "relevel_log": relevel_line,
        "relevel_t_s": relevel_t,
        "relevel_delta_deg_xy_norm": delta_deg,
        "sigma_init_deg": sigma_init_deg,
        "relevel_s_rot_x_deg": round(relevel_s_rot_x_deg, 5) if relevel_s_rot_x_deg is not None else None,
        "relevel_s_rot_y_deg": round(relevel_s_rot_y_deg, 5) if relevel_s_rot_y_deg is not None else None,
        "relevel_s_th_x_deg": round(relevel_s_th_x_deg, 5) if relevel_s_th_x_deg is not None else None,
        "relevel_s_th_y_deg": round(relevel_s_th_y_deg, 5) if relevel_s_th_y_deg is not None else None,
        "relevel_roll_ratio": round(relevel_roll_ratio, 4) if relevel_roll_ratio is not None else None,
        "relevel_pitch_ratio": round(relevel_pitch_ratio, 4) if relevel_pitch_ratio is not None else None,
        "bg_0_1s_n_rows": n_0_1,
        "bg_0_1s_max_change": bg_0_1_max_change,
        "bg_0_1s_max_norm": bg_0_1_max_norm,
        "tilt_post5_mean_p90_max_deg": [
            round(float(np.mean(tilt_post5)), 4),
            round(float(np.percentile(tilt_post5, 90)), 4),
            round(float(np.max(tilt_post5)), 4),
        ] if tilt_post5 else None,
        "checks": checks,
        "pass": all(checks.values()),
    }


def main():
    pg1 = run_one("ParkingGarage1", 13191, OUT_ROOT / "smoke_pg1_60s", CFG_DIR / "smoke_pg1_60s.yaml")
    bw1 = run_one("Beltway1", 13192, OUT_ROOT / "smoke_bw1_60s", CFG_DIR / "smoke_bw1_60s.yaml")
    summary = {
        "host": "9950x",
        "ParkingGarage1": pg1,
        "Beltway1": bw1,
        "all_pass": pg1["pass"] and bw1["pass"],
    }
    (OUT_ROOT / "smoke_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    if not summary["all_pass"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
