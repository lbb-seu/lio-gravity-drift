#!/usr/bin/env python3
"""IE-v2 (FINAL3.1) 60s smoke tests, off-path bit-identical check, and ROS_FATAL param checks.

Host: 9950x (container lio-lab, /project).
Rules:
  - ONLY Beltway1 and ParkingGarage1, first 60 s (max_scans=600).
  - STRICTLY NO GT loading or GT accuracy computation.
  - Records only frame count, boundedness of Theta/b_g/w_E, P_min_eig > 0, log schema, and per-frame timing.

Outputs: /project/outputs/ie_v2/smoke/smoke_summary.json
"""
import copy
import csv
import hashlib
import json
import math
import os
import pathlib
import subprocess
import sys
import time

import yaml

os.environ.setdefault("OMP_NUM_THREADS", "4")

REPO = pathlib.Path("/project")
SMOKE_ROOT = REPO / "outputs/ie_v2/smoke"
CFG_DIR = REPO / "configs/ie_v2"
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
WS_IEV2_SETUP = "/project/ws_iev2/devel/setup.bash"
WS_FINAL_SETUP = "/project/ws_final/devel/setup.bash"
EXPECTED_IEV2_PKG = "/project/ws_iev2/src/FAST_LIO"
EXPECTED_FINAL_PKG = "/project/ws_final/src/FAST_LIO"

RAD2DEG = 180.0 / math.pi
RADS2DPH = RAD2DEG * 3600.0

REQUIRED_DIAG_COLS = [
    "t_end", "elapsed_s", "ready", "ba_frozen", "gate", "effct_feat_num",
    "theta_x", "theta_y",
    "p_W_x", "p_W_y", "p_W_z",
    "t_M_x", "t_M_y", "t_M_z",
    "q_x", "q_y", "q_z", "q_w",
    "v_x", "v_y", "v_z",
    "b_gx", "b_gy", "b_gz",
    "b_ax", "b_ay", "b_az",
    *[f"P_{i}" for i in range(23)],
    "P_rot_34", "P_rot_35", "P_rot_45",
    "omega_x", "omega_y", "omega_z",
    "innov_pre_x", "innov_pre_y", "innov_pre_z",
    "innov_post_x", "innov_post_y", "innov_post_z",
    "z_gx", "z_gy", "z_gz", "ds", "P_min_eig",
    "P_23", "P_24", "w_E_x", "w_E_y", "sigma_w_E_x", "sigma_w_E_y",
]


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


def run_seq(ws_setup: str, expected_pkg: str, seq: str, cfg_path: pathlib.Path,
            out_dir: pathlib.Path, port: int, max_scans: int = 600,
            omp_threads: str = "4"):
    out_dir.mkdir(parents=True, exist_ok=True)
    env = {
        k: v for k, v in os.environ.items()
        if not k.startswith("ROS_") and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH")
    }
    env["OMP_NUM_THREADS"] = omp_threads
    env["SLOT_MAX"] = "4"
    env["SLOT_MAX_PROCS"] = "6"
    env["SLOT_MIN_MEM_MIB"] = "6144"

    inner = (
        f"source {ws_setup} && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{expected_pkg}\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 /project/scripts/offline/run_odyssey_offline.py --offline "
        f"--algo fastlio2 --seq {seq} --imu m300 --data-dir {DATA_DIR} "
        f"--port {port} --max-scans {max_scans} --out {out_dir} "
        f"--config {cfg_path} "
        f"--launch /project/configs/odyssey/fastlio2_odyssey.launch"
    )
    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        rc = subprocess.run(
            ["/project/scripts/common/slot.sh", "bash", "-lc", inner],
            stdout=lf, stderr=subprocess.STDOUT, env=env,
        ).returncode
    wall_s = time.monotonic() - t0
    return rc, wall_s


def read_node_logs(out_dir: pathlib.Path) -> str:
    parts = []
    for rel in ["fastlio2.log", "ros_log/latest/rosout.log"]:
        p = out_dir / rel
        if p.exists():
            parts.append(p.read_text(errors="ignore"))
    return "\n".join(parts)


def analyze_ie_smoke(out_dir: pathlib.Path, wall_s: float):
    files_ok = {}
    for fname, sep, skip_h in [
        ("trajectory.tum", "", False),
        ("states.csv", ",", False),
        ("ie_diag.csv", ",", True),
    ]:
        ok, n = check_file_finite(out_dir / fname, sep, skip_h)
        files_ok[fname] = {"finite": ok, "rows": n}

    diag_path = out_dir / "ie_diag.csv"
    with open(diag_path, "r") as f:
        reader = csv.DictReader(f)
        cols = list(reader.fieldnames or [])
        rows = list(reader)

    missing_cols = [c for c in REQUIRED_DIAG_COLS if c not in cols]
    n_frames = len(rows)

    p_min_eigs = [float(r["P_min_eig"]) for r in rows]
    min_eig_all = min(p_min_eigs) if p_min_eigs else -1.0
    p_spd_all = (len(p_min_eigs) > 0) and (min_eig_all > 0.0)

    theta_norms_deg = [
        math.hypot(float(r["theta_x"]), float(r["theta_y"])) * RAD2DEG for r in rows
    ]
    bg_norms_dph = [
        math.sqrt(float(r["b_gx"])**2 + float(r["b_gy"])**2 + float(r["b_gz"])**2) * RADS2DPH
        for r in rows
    ]
    wE_norms_dph = [
        math.hypot(float(r["w_E_x"]), float(r["w_E_y"])) * RADS2DPH for r in rows
    ]

    # Addendum C (IEV2-A4): per-frame Theta jump over the whole 60 s (frame 0 compared with Theta = 0)
    thetas = [(float(r["theta_x"]), float(r["theta_y"])) for r in rows]
    prev_th = (0.0, 0.0)
    prev_norm = 0.0
    theta_jump_vec_deg = []
    theta_jump_norm_deg = []
    for th, nrm in zip(thetas, theta_norms_deg):
        theta_jump_vec_deg.append(math.hypot(th[0] - prev_th[0], th[1] - prev_th[1]) * RAD2DEG)
        theta_jump_norm_deg.append(abs(nrm - prev_norm))
        prev_th, prev_norm = th, nrm
    theta_max_jump_vec_deg = max(theta_jump_vec_deg) if theta_jump_vec_deg else float("nan")
    theta_max_jump_norm_deg = max(theta_jump_norm_deg) if theta_jump_norm_deg else float("nan")
    theta_argmax_jump = theta_jump_vec_deg.index(theta_max_jump_vec_deg) if theta_jump_vec_deg else None

    last = rows[-1] if rows else {}
    theta_max_deg = max(theta_norms_deg) if theta_norms_deg else float("nan")
    theta_k10 = theta_norms_deg[:10]
    theta_max_k10_deg = max(theta_k10) if theta_k10 else float("nan")
    bg_max_dph = max(bg_norms_dph) if bg_norms_dph else float("nan")
    wE_max_dph = max(wE_norms_dph) if wE_norms_dph else float("nan")
    wE_final_norm_dph = wE_norms_dph[-1] if wE_norms_dph else float("nan")

    bg_final_dph = [
        round(float(last["b_gx"]) * RADS2DPH, 3),
        round(float(last["b_gy"]) * RADS2DPH, 3),
        round(float(last["b_gz"]) * RADS2DPH, 3),
    ] if last else None
    wE_final_dph = [
        round(float(last["w_E_x"]) * RADS2DPH, 3),
        round(float(last["w_E_y"]) * RADS2DPH, 3),
    ] if last else None
    sigma_wE_final_dph = [
        round(float(last["sigma_w_E_x"]) * RADS2DPH, 3),
        round(float(last["sigma_w_E_y"]) * RADS2DPH, 3),
    ] if last else None

    # Parse fastlio2.log + rosout.log for static startup messages & run_meta.json for per-frame timing
    fl_log = read_node_logs(out_dir)
    static_confirmed_logged = "Online static startup confirmed (kappa=1" in fl_log
    static_locked_logged = "Static startup locked off" in fl_log
    imu_warm_used = "Warm-start gyro bias enabled (imu/warm_bg)" in fl_log

    meta = {}
    if (out_dir / "run_meta.json").exists():
        meta = json.loads((out_dir / "run_meta.json").read_text())

    bounded = (
        math.isfinite(theta_max_deg) and theta_max_deg < 10.0
        and math.isfinite(bg_max_dph) and bg_max_dph < 1000.0
        and math.isfinite(wE_max_dph) and wE_max_dph < 50.0
    )

    return {
        "files": files_ok,
        "all_finite": all(v["finite"] for v in files_ok.values()),
        "n_diag_frames": n_frames,
        "missing_diag_cols": missing_cols,
        "schema_ok": len(missing_cols) == 0,
        "p_min_eig_all": min_eig_all,
        "p_spd_all": p_spd_all,
        "theta_max_deg": round(theta_max_deg, 4),
        "theta_max_k10_deg": round(theta_max_k10_deg, 4) if math.isfinite(theta_max_k10_deg) else None,
        "theta_k1_to_k10_deg": [round(v, 4) for v in theta_k10],
        "theta_final_deg": round(theta_norms_deg[-1], 4) if theta_norms_deg else None,
        "theta_max_frame_jump_vec_deg": round(theta_max_jump_vec_deg, 4),
        "theta_max_frame_jump_norm_deg": round(theta_max_jump_norm_deg, 4),
        "theta_max_frame_jump_index": theta_argmax_jump,
        "bg_max_norm_dph": round(bg_max_dph, 3),
        "bg_final_dph": bg_final_dph,
        "wE_max_norm_dph": round(wE_max_dph, 3),
        "wE_final_norm_dph": round(wE_final_norm_dph, 3) if math.isfinite(wE_final_norm_dph) else None,
        "wE_final_dph": wE_final_dph,
        "sigma_wE_final_dph": sigma_wE_final_dph,
        "bounded": bounded,
        "wall_s": round(wall_s, 2),
        "wall_ms_per_frame": round(1000.0 * wall_s / max(1, n_frames), 2),
        "pump_wait_ms_mean": meta.get("pump_wait_ms_mean"),
        "pump_wait_ms_p95": meta.get("pump_wait_ms_p95"),
        "static_confirmed_logged": static_confirmed_logged,
        "static_locked_logged": static_locked_logged,
        "imu_warm_bg_used_by_orig": imu_warm_used,
    }


def test_fatal_rejection(name: str, cfg_dict: dict, expect_substr: str, out_dir: pathlib.Path, port: int):
    out_dir.mkdir(parents=True, exist_ok=True)
    bad_cfg = out_dir / f"{name}.yaml"
    bad_cfg.write_text(yaml.safe_dump(cfg_dict, sort_keys=False))
    launch_xml = f"""<launch>
  <rosparam command="load" file="{bad_cfg}" />
  <node pkg="fast_lio" type="fastlio_mapping" name="laserMapping" output="screen" required="true" />
</launch>
"""
    launch_p = out_dir / f"{name}.launch"
    launch_p.write_text(launch_xml)
    script = f"""
source {WS_IEV2_SETUP}
export ROS_MASTER_URI=http://127.0.0.1:{port}
export ROS_HOSTNAME=127.0.0.1
export ROS_LOG_DIR={out_dir / 'ros_log'}
mkdir -p "$ROS_LOG_DIR"
roslaunch -p {port} {launch_p} > {out_dir / 'node.log'} 2>&1
"""
    p = subprocess.run(["bash", "-lc", script], capture_output=True, text=True, timeout=30)
    node_log = (out_dir / "node.log").read_text(errors="ignore") if (out_dir / "node.log").exists() else ""
    rejected = (expect_substr in node_log) and ("process has died" in node_log)
    return {
        "launch_rc": p.returncode,
        "rejected": rejected,
        "matched_substr": expect_substr in node_log,
    }


def main():
    SMOKE_ROOT.mkdir(parents=True, exist_ok=True)
    base_ie = yaml.safe_load((CFG_DIR / "iev2.yaml").read_text())
    pg1_warm = yaml.safe_load((CFG_DIR / "pg1_warm.yaml").read_text())
    base_c0 = yaml.safe_load((CFG_DIR / "c0_ie.yaml").read_text())

    # 1. Beltway1 60s IE-v2 smoke (static startup)
    bw_dir = SMOKE_ROOT / "bw1_60s"
    bw_dir.mkdir(parents=True, exist_ok=True)
    bw_cfg = copy.deepcopy(base_ie)
    bw_cfg["ie"]["diag_log_file"] = str(bw_dir / "ie_diag.csv")
    bw_cfg_p = bw_dir / "smoke_bw1.yaml"
    bw_cfg_p.write_text(yaml.safe_dump(bw_cfg, sort_keys=False))
    rc_bw, wall_bw = run_seq(WS_IEV2_SETUP, EXPECTED_IEV2_PKG, "Beltway1", bw_cfg_p, bw_dir, port=13311, max_scans=600)
    bw_res = analyze_ie_smoke(bw_dir, wall_bw)
    bw_res["runner_rc"] = rc_bw

    # 2. ParkingGarage1 60s IE-v2 smoke (warm start + verify imu/warm_bg ignored when ie/enable=true)
    pg_dir = SMOKE_ROOT / "pg1_60s"
    pg_dir.mkdir(parents=True, exist_ok=True)
    pg_cfg = copy.deepcopy(base_ie)
    pg_cfg["ie"].update(pg1_warm["ie"])
    pg_cfg["imu"] = copy.deepcopy(pg1_warm["imu"])  # must be ignored when ie/enable=true
    pg_cfg["ie"]["diag_log_file"] = str(pg_dir / "ie_diag.csv")
    pg_cfg_p = pg_dir / "smoke_pg1.yaml"
    pg_cfg_p.write_text(yaml.safe_dump(pg_cfg, sort_keys=False))
    rc_pg, wall_pg = run_seq(WS_IEV2_SETUP, EXPECTED_IEV2_PKG, "ParkingGarage1", pg_cfg_p, pg_dir, port=13312, max_scans=600)
    pg_res = analyze_ie_smoke(pg_dir, wall_pg)
    pg_res["runner_rc"] = rc_pg

    # 3. Bit-identical check on Beltway1 first 60s (offline deterministic closed-loop): ws_iev2 vs ws_final (x2 for main repeatability)
    c0_cfg_p = CFG_DIR / "c0_ie.yaml"
    bit_iev2_dir = SMOKE_ROOT / "bitid_bw1_iev2"
    bit_main_dir = SMOKE_ROOT / "bitid_bw1_main"
    bit_main2_dir = SMOKE_ROOT / "bitid_bw1_main_rep2"
    rc_b_ie, _ = run_seq(WS_IEV2_SETUP, EXPECTED_IEV2_PKG, "Beltway1", c0_cfg_p, bit_iev2_dir,
                         port=13313, max_scans=600, omp_threads="1")
    rc_b_mn, _ = run_seq(WS_FINAL_SETUP, EXPECTED_FINAL_PKG, "Beltway1", c0_cfg_p, bit_main_dir,
                         port=13314, max_scans=600, omp_threads="1")
    rc_b_mn2, _ = run_seq(WS_FINAL_SETUP, EXPECTED_FINAL_PKG, "Beltway1", c0_cfg_p, bit_main2_dir,
                          port=13316, max_scans=600, omp_threads="1")
    t_ie = (bit_iev2_dir / "trajectory.tum").read_bytes() if (bit_iev2_dir / "trajectory.tum").exists() else b""
    t_mn = (bit_main_dir / "trajectory.tum").read_bytes() if (bit_main_dir / "trajectory.tum").exists() else b""
    t_mn2 = (bit_main2_dir / "trajectory.tum").read_bytes() if (bit_main2_dir / "trajectory.tum").exists() else b""
    sha_ie = hashlib.sha256(t_ie).hexdigest()
    sha_mn = hashlib.sha256(t_mn).hexdigest()
    sha_mn2 = hashlib.sha256(t_mn2).hexdigest()
    lines_ie = t_ie.decode().splitlines() if t_ie else []
    lines_mn = t_mn.decode().splitlines() if t_mn else []
    lines_mn2 = t_mn2.decode().splitlines() if t_mn2 else []
    traj_bit_identical = (rc_b_ie == 0 and rc_b_mn == 0 and len(t_ie) > 0 and (t_ie == t_mn or t_ie == t_mn2))

    def cmp_traj(la, lb):
        exact_prefix = next((i for i, (a, b) in enumerate(zip(la, lb)) if a != b), min(len(la), len(lb)))
        da = {ln.split()[0]: [float(x) for x in ln.split()[1:]] for ln in la if ln.strip()}
        db = {ln.split()[0]: [float(x) for x in ln.split()[1:]] for ln in lb if ln.strip()}
        common = sorted(set(da.keys()) & set(db.keys()))
        if not common:
            return {"exact_prefix": exact_prefix, "max_pos_diff_m": None, "max_quat_diff": None}
        mp = max(max(abs(da[k][i] - db[k][i]) for i in range(3)) for k in common)
        mq = max(max(abs(da[k][i] - db[k][i]) for i in range(3, 7)) for k in common)
        return {"exact_prefix": exact_prefix, "max_pos_diff_m": mp, "max_quat_diff": mq}

    cmp_ie_m1 = cmp_traj(lines_ie, lines_mn)
    cmp_ie_m2 = cmp_traj(lines_ie, lines_mn2)
    cmp_m1_m2 = cmp_traj(lines_mn, lines_mn2)

    bitid_res = {
        "rc_iev2": rc_b_ie,
        "rc_main": rc_b_mn,
        "rc_main_rep2": rc_b_mn2,
        "n_lines_iev2": len(lines_ie),
        "n_lines_main": len(lines_mn),
        "n_lines_main_rep2": len(lines_mn2),
        "sha256_iev2": sha_ie,
        "sha256_main": sha_mn,
        "sha256_main_rep2": sha_mn2,
        "full_60s_byte_identical": traj_bit_identical,
        "iev2_vs_main1": cmp_ie_m1,
        "iev2_vs_main2": cmp_ie_m2,
        "main1_vs_main2": cmp_m1_m2,
    }

    # 4. C0_ie_warm check (imu/warm_bg active when ie/enable=false, 60 scans PG1)
    c0w_dir = SMOKE_ROOT / "c0_warm_check"
    c0w_dir.mkdir(parents=True, exist_ok=True)
    c0w_cfg = copy.deepcopy(base_c0)
    c0w_cfg["imu"] = copy.deepcopy(pg1_warm["imu"])
    c0w_cfg_p = c0w_dir / "c0_warm.yaml"
    c0w_cfg_p.write_text(yaml.safe_dump(c0w_cfg, sort_keys=False))
    rc_c0w, _ = run_seq(WS_IEV2_SETUP, EXPECTED_IEV2_PKG, "ParkingGarage1", c0w_cfg_p, c0w_dir,
                        port=13315, max_scans=60, omp_threads="4")
    c0w_log = read_node_logs(c0w_dir)
    c0w_states_ok, c0w_states_rows = check_file_finite(c0w_dir / "states.csv", ",", False)
    # Check first row of states.csv: pre-state bg is at columns 19,20,21 (0-based: 9 meta + 3 pos + 4 quat + 3 vel = 19)
    c0w_init_bg_err = None
    if c0w_states_ok:
        first_row = (c0w_dir / "states.csv").read_text().splitlines()[0].split(",")
        bg_pre = [float(first_row[19]), float(first_row[20]), float(first_row[21])]
        w_exp = pg1_warm["imu"]["warm_bg"]
        c0w_init_bg_err = max(abs(bg_pre[i] - w_exp[i]) for i in range(3))
    c0w_res = {
        "rc": rc_c0w,
        "logged_warm_bg": "Warm-start gyro bias enabled (imu/warm_bg)" in c0w_log,
        "states_finite": c0w_states_ok,
        "states_rows": c0w_states_rows,
        "init_bg_max_err_rad_s": c0w_init_bg_err,
        "pass": (rc_c0w == 0 and c0w_states_ok and "Warm-start gyro bias enabled (imu/warm_bg)" in c0w_log
                 and c0w_init_bg_err is not None and c0w_init_bg_err < 1e-12),
    }

    # 5. ROS_FATAL rejection checks
    rej_root = SMOKE_ROOT / "fatal_checks"
    c_nolat = copy.deepcopy(base_ie)
    c_nolat["ie"].pop("latitude_deg", None)
    r_nolat = test_fatal_rejection("missing_latitude", c_nolat, "Required parameter 'ie/latitude_deg'", rej_root / "missing_lat", 13321)

    c_sbg = copy.deepcopy(base_ie)
    c_sbg["ie"]["init_sigma_bg_dph"] = 300.0
    r_sbg = test_fatal_rejection("removed_init_sigma_bg", c_sbg, "Removed parameter 'ie/init_sigma_bg_dph'", rej_root / "removed_sbg", 13322)

    c_ml = copy.deepcopy(base_ie)
    c_ml["ie"]["map_level"] = True
    r_ml = test_fatal_rejection("removed_map_level", c_ml, "Removed parameter 'ie/map_level'", rej_root / "removed_ml", 13323)

    c_bf = copy.deepcopy(base_ie)
    c_bf["ie"]["ba_freeze_T"] = 5.0
    r_bf = test_fatal_rejection("removed_ba_freeze", c_bf, "Removed parameter 'ie/ba_freeze_T'", rej_root / "removed_bf", 13324)

    c_gk = copy.deepcopy(base_ie)
    c_gk["ie"]["gamma_k"] = 1.0
    r_gk = test_fatal_rejection("removed_gamma_k", c_gk, "Removed parameter 'ie/gamma_k'", rej_root / "removed_gk", 13325)

    fatal_res = {
        "missing_latitude_deg": r_nolat,
        "removed_init_sigma_bg_dph": r_sbg,
        "removed_map_level": r_ml,
        "removed_ba_freeze_T": r_bf,
        "removed_gamma_k": r_gk,
    }

    checks = {
        "bw1_60s_ok": (
            rc_bw == 0 and bw_res["all_finite"] and bw_res["schema_ok"] and bw_res["p_spd_all"]
            and bw_res["bounded"] and bw_res["static_confirmed_logged"]
            and (bw_res["theta_max_k10_deg"] is not None and bw_res["theta_max_k10_deg"] <= 0.3)
            and bw_res["theta_max_frame_jump_vec_deg"] <= 0.3
        ),
        "pg1_60s_ok": (
            rc_pg == 0 and pg_res["all_finite"] and pg_res["schema_ok"] and pg_res["p_spd_all"]
            and pg_res["bounded"] and (not pg_res["static_confirmed_logged"])
            and (not pg_res["imu_warm_bg_used_by_orig"])
            and (pg_res["wE_final_norm_dph"] is not None and pg_res["wE_final_norm_dph"] <= 20.0)
            and pg_res["theta_max_frame_jump_vec_deg"] <= 0.3  # IEV2-A5: per-frame Theta jump gate also for PG1
        ),
        "offpath_bw1_60s_bit_identical": traj_bit_identical,
        "c0_ie_warm_ok": c0w_res["pass"],
        "fatal_missing_latitude": r_nolat["rejected"],
        "fatal_removed_init_sigma_bg_dph": r_sbg["rejected"],
        "fatal_removed_map_level": r_ml["rejected"],
        "fatal_removed_ba_freeze_T": r_bf["rejected"],
        "fatal_removed_gamma_k": r_gk["rejected"],
    }
    all_pass = all(checks.values())
    summary = {
        "host": "9950x",
        "checks": checks,
        "all_pass": all_pass,
        "bw1_60s": bw_res,
        "pg1_60s": pg_res,
        "offpath_bit_identical_bw1_60s": bitid_res,
        "c0_ie_warm_check": c0w_res,
        "fatal_param_checks": fatal_res,
    }
    (SMOKE_ROOT / "smoke_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    if not all_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()
