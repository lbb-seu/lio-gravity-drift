#!/usr/bin/env python3
"""IE-3S 60s smoke tests on ParkingGarage1 and Beltway1 (PRELOCK_IE3S.md).

Runs:
  1. ParkingGarage1 first 60s (600 scans at 1.5x) on ws_ie3s via SLOT_MAX=4 slot.sh
  2. Beltway1 first 60s (600 scans at 1.5x) on ws_ie3s via SLOT_MAX=4 slot.sh
  3. Removed-parameter rejection check (ie/ba_freeze_T -> fatal exit)

Checks:
  - Zero NaN / Inf across trajectory.tum, odom.txt, states.csv, ie_diag.csv
  - Full 23x23 P remains strictly positive definite throughout (min P_min_eig > 0)
  - PG1 tilt error at t = 1, 2, 5, 10, 30, 60 s (GT used only for diagnostics)
  - Beltway1 b_g convergence within 10 s (vs static IMU initial mean and t=60 s steady value)

Outputs: /project/outputs/ie3s/smoke/smoke_summary.json
"""
import copy
import csv
import json
import math
import os
import pathlib
import subprocess
import sys

import numpy as np
import yaml

os.environ.setdefault("OMP_NUM_THREADS", "4")
sys.path.insert(0, "/project/scripts/odyssey")
from eval_odyssey import associate, load_gt_cal, load_gt_leveled, quat_xyzw_to_R

REPO = pathlib.Path("/project")
SMOKE_ROOT = REPO / "outputs/ie3s/smoke"
BASE_CFG = REPO / "configs/ie3s/ie3s.yaml"
EXPECTED_PKG = "/project/ws_ie3s/src/FAST_LIO"
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
RAD2DEG = 180.0 / math.pi
RADS2DPH = RAD2DEG * 3600.0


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


def run_smoke_seq(seq: str, out_dir: pathlib.Path, port: int, max_scans: int = 600):
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg = copy.deepcopy(yaml.safe_load(BASE_CFG.read_text()))
    cfg["ie"]["diag_log_file"] = str(out_dir / "ie_diag.csv")
    cfg_path = out_dir / f"smoke_{seq}.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False))

    env = {
        k: v for k, v in os.environ.items()
        if not k.startswith("ROS_") and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH")
    }
    env["SLOT_MAX"] = "4"
    env["SLOT_MAX_PROCS"] = "6"
    env["SLOT_MIN_MEM_MIB"] = "6144"

    inner = (
        f"source /project/ws_ie3s/devel/setup.bash && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{EXPECTED_PKG}\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 /project/scripts/odyssey/run_odyssey_ros.py "
        f"--algo fastlio2 --seq {seq} --imu m300 --data-dir {DATA_DIR} "
        f"--port {port} --rate 1.5 --max-scans {max_scans} --out {out_dir} "
        f"--config {cfg_path} "
        f"--launch /project/configs/odyssey/fastlio2_odyssey.launch "
        f"--player /project/scripts/odyssey/odyssey_player.py"
    )
    with open(out_dir / "slot_runner.log", "w") as lf:
        rc = subprocess.run(
            ["/project/scripts/common/slot.sh", "bash", "-lc", inner],
            stdout=lf, stderr=subprocess.STDOUT, env=env,
        ).returncode
    return rc, cfg_path


def analyze_diag_and_files(seq: str, out_dir: pathlib.Path):
    files_ok = {}
    for fname, sep, skip_h in [
        ("trajectory.tum", "", False),
        ("odom.txt", "", False),
        ("states.csv", ",", True),
        ("ie_diag.csv", ",", True),
    ]:
        ok, n = check_file_finite(out_dir / fname, sep, skip_h)
        files_ok[fname] = {"finite": ok, "rows": n}

    with open(out_dir / "ie_diag.csv", "r") as f:
        rows = list(csv.DictReader(f))

    p_min_eigs = [float(r["P_min_eig"]) for r in rows]
    min_eig_all = min(p_min_eigs) if p_min_eigs else -1.0
    p_spd_all = (len(p_min_eigs) > 0) and (min_eig_all > 0.0)

    # GT diagnostic alignment
    gt = load_gt_leveled(DATA_DIR / seq, "m300")
    dR_cal = load_gt_cal(DATA_DIR / seq, "m300")
    R_lvl = gt["R_lvl"]
    gt_t = gt["gt_t"]

    t_d = np.array([float(r["t_end"]) for r in rows], dtype=np.float64)
    el_d = np.array([float(r["elapsed_s"]) for r in rows], dtype=np.float64)
    pairs = associate(t_d, gt_t, max_diff=0.05)

    snaps = {}
    for target_s in [1.0, 2.0, 5.0, 10.0, 20.0, 30.0, 55.0]:
        best = None
        for i_d, i_g in pairs:
            diff = abs(el_d[i_d] - target_s)
            if best is None or diff < best[0]:
                best = (diff, i_d, i_g)
        if best is None or best[0] > 1.0:
            continue
        _, i_d, i_g = best
        r = rows[i_d]
        q = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])]], dtype=np.float64)
        R_est = quat_xyzw_to_R(q)[0]
        R_est_cal = R_est @ dR_cal
        gb_est = R_est_cal[2, :]
        gb_gt = R_lvl[i_g, 2, :]
        tilt_deg = math.degrees(math.acos(float(np.clip(np.dot(gb_est, gb_gt), -1.0, 1.0))))
        th_x = float(r["theta_x"]) * RAD2DEG
        th_y = float(r["theta_y"]) * RAD2DEG
        bg_dph = [
            round(float(r["b_gx"]) * RADS2DPH, 2),
            round(float(r["b_gy"]) * RADS2DPH, 2),
            round(float(r["b_gz"]) * RADS2DPH, 2),
        ]
        ba_mg = [
            round(float(r["b_ax"]) / 9.81e-3, 3),
            round(float(r["b_ay"]) / 9.81e-3, 3),
            round(float(r["b_az"]) / 9.81e-3, 3),
        ]
        snaps[f"t={int(target_s)}s"] = {
            "elapsed_s": round(float(el_d[i_d]), 3),
            "ready": int(r["ready"]),
            "tilt_err_gt_deg": round(tilt_deg, 4),
            "theta_deg": [round(th_x, 4), round(th_y, 4)],
            "theta_norm_deg": round(math.hypot(th_x, th_y), 4),
            "bg_dph": bg_dph,
            "ba_mg": ba_mg,
            "P_min_eig": float(r["P_min_eig"]),
        }

    # Tilt error stats for t >= 5s
    tilts_t5 = []
    for i_d, i_g in pairs:
        if el_d[i_d] >= 5.0:
            r = rows[i_d]
            q = np.array([[float(r["q_x"]), float(r["q_y"]), float(r["q_z"]), float(r["q_w"])]], dtype=np.float64)
            R_est = quat_xyzw_to_R(q)[0] @ dR_cal
            c = float(np.clip(np.dot(R_est[2, :], R_lvl[i_g, 2, :]), -1.0, 1.0))
            tilts_t5.append(math.degrees(math.acos(c)))

    res = {
        "files": files_ok,
        "all_finite": all(v["finite"] for v in files_ok.values()),
        "n_diag_rows": len(rows),
        "p_min_eig_all": min_eig_all,
        "p_spd_all": p_spd_all,
        "tilt_t5_mean_deg": round(float(np.mean(tilts_t5)), 4) if tilts_t5 else None,
        "tilt_t5_p90_deg": round(float(np.percentile(tilts_t5, 90)), 4) if tilts_t5 else None,
        "tilt_t5_max_deg": round(float(np.max(tilts_t5)), 4) if tilts_t5 else None,
        "snapshots": snaps,
    }

    if seq == "Beltway1":
        # Estimate true static gyro bias from first 10s of raw m300 IMU (Beltway1 is stationary for ~20s)
        imu_path = DATA_DIR / "Beltway1/m300/imu.txt"
        gyr_list = []
        t_imu0 = None
        with open(imu_path, "r") as f:
            for line in f:
                s = line.strip()
                if not s:
                    continue
                parts = s.split()
                ts = int(parts[0]) * 1e-9
                if t_imu0 is None:
                    t_imu0 = ts
                if ts - t_imu0 > 10.0:
                    break
                gyr_list.append([float(parts[7]), float(parts[8]), float(parts[9])])
        bg_static_ref_dph = (np.mean(gyr_list, axis=0) * RADS2DPH).tolist()
        bg_10s = snaps.get("t=10s", {}).get("bg_dph")
        bg_55s = snaps.get("t=55s", {}).get("bg_dph")
        bg_10s_err_vs_static = (
            [round(abs(bg_10s[i] - bg_static_ref_dph[i]), 2) for i in range(3)]
            if bg_10s is not None else None
        )
        bg_10s_diff_vs_55s = (
            [round(abs(bg_10s[i] - bg_55s[i]), 2) for i in range(3)]
            if (bg_10s is not None and bg_55s is not None) else None
        )
        res["bg_static_ref_dph"] = [round(x, 2) for x in bg_static_ref_dph]
        res["bg_10s_err_vs_static_dph"] = bg_10s_err_vs_static
        res["bg_10s_diff_vs_55s_dph"] = bg_10s_diff_vs_55s

    return res


def test_removed_param_rejection(out_dir: pathlib.Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg = copy.deepcopy(yaml.safe_load(BASE_CFG.read_text()))
    cfg["ie"]["ba_freeze_T"] = 5.0
    bad_cfg = out_dir / "bad_removed_param.yaml"
    bad_cfg.write_text(yaml.safe_dump(cfg, sort_keys=False))

    launch_xml = f"""<launch>
  <rosparam command="load" file="{bad_cfg}" />
  <node pkg="fast_lio" type="fastlio_mapping" name="laserMapping" output="screen" required="true" />
</launch>
"""
    launch_p = out_dir / "bad_param.launch"
    launch_p.write_text(launch_xml)

    script = f"""
source /project/ws_ie3s/devel/setup.bash
export ROS_MASTER_URI=http://127.0.0.1:13297
export ROS_HOSTNAME=127.0.0.1
export ROS_LOG_DIR={out_dir / 'ros_log'}
mkdir -p "$ROS_LOG_DIR"
roslaunch -p 13297 {launch_p} > {out_dir / 'node.log'} 2>&1
"""
    p = subprocess.run(["bash", "-lc", script], capture_output=True, text=True, timeout=30)
    node_log = (out_dir / "node.log").read_text(errors="ignore") if (out_dir / "node.log").exists() else ""
    rejected = ("Removed parameter 'ie/ba_freeze_T'" in node_log) and ("process has died" in node_log)
    return {
        "launch_rc": p.returncode,
        "rejected": rejected,
        "log_excerpt": "\n".join(node_log.splitlines()[-12:]),
    }


def main():
    SMOKE_ROOT.mkdir(parents=True, exist_ok=True)
    pg_dir = SMOKE_ROOT / "pg1_60s"
    bw_dir = SMOKE_ROOT / "bw1_60s"
    rej_dir = SMOKE_ROOT / "removed_param_check"

    rc_pg, _ = run_smoke_seq("ParkingGarage1", pg_dir, port=13291, max_scans=600)
    rc_bw, _ = run_smoke_seq("Beltway1", bw_dir, port=13292, max_scans=600)

    pg_res = analyze_diag_and_files("ParkingGarage1", pg_dir)
    pg_res["runner_rc"] = rc_pg
    bw_res = analyze_diag_and_files("Beltway1", bw_dir)
    bw_res["runner_rc"] = rc_bw
    rej_res = test_removed_param_rejection(rej_dir)

    pg_t5_tilt = pg_res["snapshots"].get("t=5s", {}).get("tilt_err_gt_deg")
    bw_bg_err = bw_res.get("bg_10s_err_vs_static_dph")

    checks = {
        "pg1_runner_ok": rc_pg == 0,
        "pg1_no_nan": pg_res["all_finite"],
        "pg1_p_spd": pg_res["p_spd_all"],
        "pg1_t5_tilt_ok": (pg_t5_tilt is not None) and (pg_t5_tilt < 1.5),
        "bw1_runner_ok": rc_bw == 0,
        "bw1_no_nan": bw_res["all_finite"],
        "bw1_p_spd": bw_res["p_spd_all"],
        "bw1_bg_10s_converged": (bw_bg_err is not None) and all(e < 30.0 for e in bw_bg_err),
        "removed_param_rejected": rej_res["rejected"],
    }
    all_pass = all(checks.values())
    summary = {
        "host": "9950x",
        "checks": checks,
        "all_pass": all_pass,
        "pg1_60s": pg_res,
        "bw1_60s": bw_res,
        "removed_param_check": rej_res,
    }
    (SMOKE_ROOT / "smoke_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
