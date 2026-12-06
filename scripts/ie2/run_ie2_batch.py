#!/usr/bin/env python3
"""IE-2 interleaved batch runner for ws_ie + ws_final C0_main (LOCKED PRELOCK_IE2.md, 87 runs).

Host: 9950x (container lio-lab, /project).
New script under scripts/ie2/ (never overwrites existing scripts).
- Builds used:
  * ws_final (/project/ws_final/src/FAST_LIO) for C0_main with configs/final/c0.yaml
  * ws_ie    (/project/ws_ie/src/FAST_LIO)    for C0_ie, VF, IE2, IE2_noTheta
- Dispatches all runs via SLOT_MAX=4 /project/scripts/common/slot.sh at rate 1.5x.
- E-scenario 15 seeds:
  * seeds 11, 22, 33, 44, 55 reused read-only from /project/outputs/tr/data/seed_<seed>
    (verified against outputs/tr/data/manifest.json)
  * seeds 66, 77, 88, 99, 110, 121, 132, 143, 154, 165 from /project/outputs/ie2/data/seed_<seed>
    (verified against outputs/ie2/data/manifest.json)
- Evaluates with eval_odyssey.py --gt-cal odyssey and metrics_step1.py --gt-cal odyssey (OMP_NUM_THREADS=4).
- Never invokes kill/pkill/killall or rm -r/rm -f.
"""
import argparse
import concurrent.futures
import csv
import datetime
import hashlib
import json
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import threading
import time

ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}
REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/ie2"
CFG_ROOT = REPO / "configs/ie2"
BATCH_LOG_DIR = OUT_ROOT / "_batch_logs"
SRC_DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
INJ_TR_ROOT = REPO / "outputs/tr/data"
INJ_IE2_ROOT = REPO / "outputs/ie2/data"
C0_MAIN_CFG = REPO / "configs/final/c0.yaml"

WS_IE_SETUP = "/project/ws_ie/devel/setup.bash"
WS_IE_PKG = "/project/ws_ie/src/FAST_LIO"
WS_FINAL_SETUP = "/project/ws_final/devel/setup.bash"
WS_FINAL_PKG = "/project/ws_final/src/FAST_LIO"

SEEDS_OLD = [11, 22, 33, 44, 55]
SEEDS_NEW = [66, 77, 88, 99, 110, 121, 132, 143, 154, 165]
SEEDS_ALL = SEEDS_OLD + SEEDS_NEW


def seed_data_dir(seed: int) -> pathlib.Path:
    if seed in SEEDS_OLD:
        return INJ_TR_ROOT / f"seed_{seed}"
    return INJ_IE2_ROOT / f"seed_{seed}"


def verify_injected_imu():
    """Verify all 15 E-scenario IMU files match their respective manifests."""
    for root, seeds in [(INJ_TR_ROOT, SEEDS_OLD), (INJ_IE2_ROOT, SEEDS_NEW)]:
        manifest_p = root / "manifest.json"
        if not manifest_p.exists():
            raise RuntimeError(f"Missing manifest: {manifest_p}")
        manifest = json.loads(manifest_p.read_text())
        for seed in seeds:
            info = manifest["seeds"][str(seed)]
            imu_p = pathlib.Path(info["imu_txt"])
            actual = hashlib.sha256(imu_p.read_bytes()).hexdigest()
            expected = info["sha256"]
            if actual != expected:
                raise RuntimeError(f"Injected IMU sha256 mismatch for seed {seed}: {actual} != {expected}")


def build_matrix():
    """Return interleaved list of 87 job dicts matching LOCKED PRELOCK_IE2.md."""
    jobs = []
    port = 13101

    def add(job_id, group, tag, seq, scenario, mode, ws, data_dir):
        nonlocal port
        jobs.append({
            "job_id": job_id,
            "group": group,
            "tag": tag,
            "seq": seq,
            "scenario": scenario,   # "M" or "E"
            "mode": mode,           # "C0_main", "C0_ie", "VF", "IE2", "IE2_noTheta"
            "ws": ws,               # "ws_final" or "ws_ie"
            "data_dir": str(data_dir),
            "port": port,
        })
        port += 1

    # Round-robin interleaving: Beltway1-M + PG1-M (reps 1..3) = 15 + 12 = 27
    for rep in (1, 2, 3):
        add(f"C0_main_M_rep{rep}", "C0_main_M", f"rep{rep}", "Beltway1", "M", "C0_main", "ws_final", SRC_DATA_DIR)
        add(f"C0_ie_M_rep{rep}", "C0_ie_M", f"rep{rep}", "Beltway1", "M", "C0_ie", "ws_ie", SRC_DATA_DIR)
        add(f"VF_M_rep{rep}", "VF_M", f"rep{rep}", "Beltway1", "M", "VF", "ws_ie", SRC_DATA_DIR)
        add(f"IE2_M_rep{rep}", "IE2_M", f"rep{rep}", "Beltway1", "M", "IE2", "ws_ie", SRC_DATA_DIR)
        add(f"IE2_noTheta_M_rep{rep}", "IE2_noTheta_M", f"rep{rep}", "Beltway1", "M", "IE2_noTheta", "ws_ie", SRC_DATA_DIR)

        add(f"C0_main_PG_rep{rep}", "C0_main_PG", f"rep{rep}", "ParkingGarage1", "M", "C0_main", "ws_final", SRC_DATA_DIR)
        add(f"C0_ie_PG_rep{rep}", "C0_ie_PG", f"rep{rep}", "ParkingGarage1", "M", "C0_ie", "ws_ie", SRC_DATA_DIR)
        add(f"VF_PG_rep{rep}", "VF_PG", f"rep{rep}", "ParkingGarage1", "M", "VF", "ws_ie", SRC_DATA_DIR)
        add(f"IE2_PG_rep{rep}", "IE2_PG", f"rep{rep}", "ParkingGarage1", "M", "IE2", "ws_ie", SRC_DATA_DIR)

    # Interleaved Beltway1-E across 15 fixed seeds = 60
    for seed in SEEDS_ALL:
        sdir = seed_data_dir(seed)
        add(f"C0_ie_E_s{seed}", "C0_ie_E", f"seed_{seed}", "Beltway1", "E", "C0_ie", "ws_ie", sdir)
        add(f"VF_E_s{seed}", "VF_E", f"seed_{seed}", "Beltway1", "E", "VF", "ws_ie", sdir)
        add(f"IE2_E_s{seed}", "IE2_E", f"seed_{seed}", "Beltway1", "E", "IE2", "ws_ie", sdir)
        add(f"IE2_noTheta_E_s{seed}", "IE2_noTheta_E", f"seed_{seed}", "Beltway1", "E", "IE2_noTheta", "ws_ie", sdir)

    assert len(jobs) == 87, f"Expected 87 jobs, got {len(jobs)}"
    return jobs


def make_yaml(job: dict, out_dir: pathlib.Path) -> str:
    mode = job["mode"]
    scen = job["scenario"]
    b_acc_map = "0.000001" if mode == "VF" else "0.0001"

    base = f"""common:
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
    b_acc_cov: {b_acc_map}
    b_gyr_cov: 0.0001
    fov_degree: 360
    det_range: 150.0
    extrinsic_est_en: false
    extrinsic_T: [ 0.0, 0.0, 0.0 ]
    extrinsic_R: [ 1.0, 0.0, 0.0,
                   0.0, 1.0, 0.0,
                   0.0, 0.0, 1.0 ]
"""
    if mode == "C0_ie":
        extra = """
vag:
    enable: false

ie:
    enable: false
"""
    elif mode == "VF":
        extra = f"""
vag:
    enable: true
    lock_gravity: true
    grav_factor_enable: true
    vel_comp_enable: true
    lock_ba: false
    ba_max_norm: 0.05
    gyro_comp_alpha: 0.05
    norm_gate_sigma: 0.6
    grav_weight_ratio: 0.50
    matched_kernel: true
    vel_window: 7
    init_from_meas: true
    init_meas_T: 5.0
    diag_log_file: "{out_dir / 'vag_diag.csv'}"

ie:
    enable: false
"""
    else:
        no_theta = "true" if mode == "IE2_noTheta" else "false"
        if scen == "M":
            gyr_cov = "1.9039e-9"
            b_gyr_xy = "1.4e-12"
            b_gyr_z = "3.92e-14"
            b_acc_cov = "3.208e-9"
            init_ba_mg = "0.51"
            init_bg_st = "30.0"
        else:
            gyr_cov = "5.2885e-9"
            b_gyr_xy = "1.45e-12"
            b_gyr_z = "1.45e-12"
            b_acc_cov = "2.887e-6"
            init_ba_mg = "5.196"
            init_bg_st = "50.0"

        extra = f"""
vag:
    enable: false

ie:
    enable: true
    init_relevel: true
    init_relevel_T: 5.0
    no_theta: {no_theta}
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
    gyr_cov: {gyr_cov}
    acc_cov: 0.25
    b_gyr_cov_xy: {b_gyr_xy}
    b_gyr_cov_z: {b_gyr_z}
    b_acc_cov: {b_acc_cov}
    init_sigma_rot_xy_deg: 2.0
    init_sigma_theta_deg: 2.0
    init_sigma_ba_mg: {init_ba_mg}
    init_sigma_bg_static_dph: {init_bg_st}
    init_sigma_bg_dynamic_dph: 300.0
    diag_log_file: "{out_dir / 'ie_diag.csv'}"
"""
    tail = """
publish:
    path_en: true
    scan_publish_en: false
    dense_publish_en: false
    scan_bodyframe_pub_en: false

pcd_save:
    pcd_save_en: false
    interval: -1
"""
    return base + extra + tail


def generate_configs(jobs):
    CFG_ROOT.mkdir(parents=True, exist_ok=True)
    for job in jobs:
        if job["mode"] == "C0_main":
            continue
        out_dir = OUT_ROOT / job["group"] / job["tag"]
        cfg_path = CFG_ROOT / f"{job['job_id']}.yaml"
        cfg_path.write_text(make_yaml(job, out_dir))


def config_path_for(job: dict) -> pathlib.Path:
    if job["mode"] == "C0_main":
        return C0_MAIN_CFG
    return CFG_ROOT / f"{job['job_id']}.yaml"


def read_loadavg():
    parts = pathlib.Path("/proc/loadavg").read_text().split()
    return float(parts[0]), float(parts[1]), float(parts[2])


def read_mem_avail_mib():
    for line in pathlib.Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return round(int(line.split()[1]) / 1024.0, 1)
    return 0.0


def find_fastlio_pid(out_dir: pathlib.Path):
    tag = str(out_dir.resolve()) + "/ros_log"
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            if pathlib.Path(f"/proc/{d}/comm").read_text().strip() != "fastlio_mapping":
                continue
            cmd = pathlib.Path(f"/proc/{d}/cmdline").read_bytes().replace(b"\0", b" ").decode(errors="ignore")
            if tag in cmd:
                return int(d)
            env = pathlib.Path(f"/proc/{d}/environ").read_bytes().decode(errors="ignore")
            if tag in env:
                return int(d)
        except Exception:
            continue
    return None


def sample_ps(pid: int):
    p = subprocess.run(["ps", "-p", str(pid), "-o", "%cpu=,rss="], capture_output=True, text=True)
    if p.returncode != 0 or not p.stdout.strip():
        return None
    parts = p.stdout.strip().split()
    return (float(parts[0]), int(parts[1])) if len(parts) >= 2 else None


def find_leftover_procs(out_dir: pathlib.Path):
    tag = str(out_dir.resolve())
    found = []
    my_pid = os.getpid()
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        pid = int(d)
        if pid == my_pid:
            continue
        try:
            cmd = pathlib.Path(f"/proc/{d}/cmdline").read_bytes().replace(b"\0", b" ").decode(errors="ignore")
            if "run_ie2_batch.py" in cmd:
                continue
            if tag in cmd:
                found.append({"pid": pid, "cmd": cmd[:160]})
                continue
            env = pathlib.Path(f"/proc/{d}/environ").read_bytes().decode(errors="ignore")
            if tag in env:
                found.append({"pid": pid, "cmd": cmd[:160]})
        except Exception:
            continue
    return found


def run_single(seq: str, port: int, out_dir: pathlib.Path, cfg_path: pathlib.Path,
               data_dir: str, rate: float, expected_pkg: str):
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Disallowed sequence: {seq}")
    rp = subprocess.run(["rospack", "find", "fast_lio"], capture_output=True, text=True, check=True)
    if rp.stdout.strip() != expected_pkg:
        raise RuntimeError(f"rospack mismatch: {rp.stdout.strip()} != {expected_pkg}")

    out_dir.mkdir(parents=True, exist_ok=True)
    res_csv = out_dir / "resource.csv"
    child_log = out_dir / "runner_child.log"

    cmd = [
        "python3", "/project/scripts/odyssey/run_odyssey_ros.py",
        "--algo", "fastlio2",
        "--seq", seq,
        "--imu", "m300",
        "--data-dir", data_dir,
        "--port", str(port),
        "--rate", str(rate),
        "--out", str(out_dir),
        "--config", str(cfg_path),
        "--launch", "/project/configs/odyssey/fastlio2_odyssey.launch",
        "--player", "/project/scripts/odyssey/odyssey_player.py",
    ]
    t0 = time.monotonic()
    with open(child_log, "w") as lf, open(res_csv, "w", newline="") as rf:
        writer = csv.writer(rf)
        writer.writerow([
            "timestamp_iso", "elapsed_s", "pid", "cpu_pct",
            "rss_kib", "rss_mib", "load1", "load5", "load15", "mem_avail_mib",
        ])
        rf.flush()
        proc = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT)
        next_sample = time.monotonic()
        while proc.poll() is None:
            now = time.monotonic()
            if now >= next_sample:
                pid = find_fastlio_pid(out_dir)
                l1, l5, l15 = read_loadavg()
                mem_mib = read_mem_avail_mib()
                cpu_pct, rss_kib, rss_mib = "", "", ""
                if pid is not None:
                    ps_res = sample_ps(pid)
                    if ps_res is not None:
                        cpu_pct = f"{ps_res[0]:.1f}"
                        rss_kib = str(ps_res[1])
                        rss_mib = f"{ps_res[1] / 1024.0:.2f}"
                writer.writerow([
                    datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
                    f"{now - t0:.1f}",
                    "" if pid is None else str(pid),
                    cpu_pct, rss_kib, rss_mib,
                    f"{l1:.2f}", f"{l5:.2f}", f"{l15:.2f}", f"{mem_mib:.1f}",
                ])
                rf.flush()
                next_sample = now + 5.0
            time.sleep(0.5)
        rc = proc.wait()
    sys.exit(rc)


def parse_eff_rate(player_log: pathlib.Path):
    if not player_log.exists():
        return None
    rates = re.findall(r"eff_rate=([0-9.]+)x", player_log.read_text(errors="ignore"))
    return float(rates[-1]) if rates else None


def count_loop_back(fastlio_log: pathlib.Path) -> int:
    if not fastlio_log.exists():
        return 0
    return sum(1 for l in fastlio_log.read_text(errors="ignore").splitlines() if "loop back" in l.lower())


def check_csv_finite(csv_path: pathlib.Path, skip_header: bool):
    if not csv_path.exists():
        return False, 0
    rows = 0
    with open(csv_path, "r") as f:
        for idx, line in enumerate(f):
            if not line.strip() or line.startswith("#"):
                continue
            if skip_header and idx == 0:
                continue
            rows += 1
            for tok in line.strip().split(","):
                v = float(tok)
                if not math.isfinite(v):
                    return False, rows
    return rows > 0, rows


def run_eval_and_health(job: dict, out_dir: pathlib.Path, wall_s: float, rc: int, attempt: int):
    leftover = find_leftover_procs(out_dir)
    if rc != 0:
        return {
            **job, "attempt": attempt, "out_dir": str(out_dir),
            "rc": rc, "wall_s": round(wall_s, 1), "leftover": leftover,
            "healthy": False, "health_reasons": [f"rc={rc}"],
        }

    py_env = os.environ.copy()
    py_env["OMP_NUM_THREADS"] = "4"

    eval_rc = subprocess.run([
        "python3", "/project/scripts/odyssey/eval_odyssey.py",
        "--seq-dir", f"/mnt/sata/datasets/odyssey/{job['seq']}",
        "--run-dir", str(out_dir),
        "--algo", "fastlio2",
        "--gt-cal", "odyssey",
    ], env=py_env, stdout=subprocess.DEVNULL).returncode

    off_rc = subprocess.run([
        "python3", "/project/scripts/step1/metrics_step1.py",
        "--seq", job["seq"],
        "--run-dir", str(out_dir),
        "--gt-cal", "odyssey",
    ], env=py_env, stdout=subprocess.DEVNULL).returncode

    meta = json.loads((out_dir / "run_meta.json").read_text()) if (out_dir / "run_meta.json").exists() else {}
    ev = json.loads((out_dir / "eval.json").read_text()) if (out_dir / "eval.json").exists() else {}
    off = json.loads((out_dir / "official_metrics.json").read_text()) if (out_dir / "official_metrics.json").exists() else {}

    if job["mode"] == "VF":
        diag_ok, diag_rows = check_csv_finite(out_dir / "vag_diag.csv", skip_header=False)
    elif job["mode"] in ("IE2", "IE2_noTheta"):
        diag_ok, diag_rows = check_csv_finite(out_dir / "ie_diag.csv", skip_header=True)
    else:
        diag_ok, diag_rows = True, 0

    eff = parse_eff_rate(out_dir / "player.log")
    lb = count_loop_back(out_dir / "fastlio2.log")
    eval_ok = (eval_rc == 0 and "yaw4dof_z_rmse_m" in ev and math.isfinite(float(ev["yaw4dof_z_rmse_m"])))
    off_ok = (off_rc == 0 and "rpe_100m_m" in off and math.isfinite(float(off["rpe_100m_m"])))
    odom_finite = bool(meta.get("all_finite", False))

    reasons = []
    if eff is None or eff < 1.45:
        reasons.append(f"eff_rate={eff}<1.45")
    cov = ev.get("coverage_pct")
    if cov is None or float(cov) < 99.5:
        reasons.append(f"cov={cov}<99.5")
    if not (odom_finite and diag_ok):
        reasons.append(f"finite(odom={odom_finite},diag={diag_ok},rows={diag_rows})")
    if lb > 0:
        reasons.append(f"loop_back={lb}")
    if not eval_ok:
        reasons.append("eval_fail")
    if not off_ok:
        reasons.append("off_fail")
    if leftover:
        reasons.append(f"leftover={len(leftover)}")

    healthy = len(reasons) == 0
    res = {
        **job,
        "attempt": attempt,
        "out_dir": str(out_dir),
        "rc": rc,
        "wall_s": round(wall_s, 1),
        "eff_rate": eff,
        "coverage_pct": cov,
        "yaw4dof_xy_rmse_m": ev.get("yaw4dof_xy_rmse_m"),
        "yaw4dof_z_rmse_m": ev.get("yaw4dof_z_rmse_m"),
        "tilt_drift_max_deg": ev.get("tilt_drift_max_deg"),
        "rpe_100m_m": off.get("rpe_100m_m"),
        "diag_rows": diag_rows,
        "all_finite": odom_finite and diag_ok,
        "loop_back_warnings": lb,
        "leftover": leftover,
        "healthy": healthy,
        "health_reasons": reasons,
    }
    status = "OK" if healthy else f"FAIL({';'.join(reasons)})"
    print(
        f"[{status}] {job['job_id']:22s} ({job['ws']:8s}) wall={wall_s:5.1f}s eff={eff}x "
        f"xy={res['yaw4dof_xy_rmse_m']} z={res['yaw4dof_z_rmse_m']} "
        f"rpe={res['rpe_100m_m']} tilt={res['tilt_drift_max_deg']} cov={cov}%",
        flush=True,
    )
    return res


def execute_once(job: dict, slot_max: int, rate: float, attempt: int):
    out_dir = OUT_ROOT / job["group"] / job["tag"]
    cfg_path = config_path_for(job)
    out_dir.mkdir(parents=True, exist_ok=True)

    setup_sh = WS_FINAL_SETUP if job["ws"] == "ws_final" else WS_IE_SETUP
    expected_pkg = WS_FINAL_PKG if job["ws"] == "ws_final" else WS_IE_PKG

    env = {k: v for k, v in os.environ.items() if not k.startswith("ROS_") and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH")}
    env["SLOT_MAX"] = str(slot_max)
    env["SLOT_MAX_PROCS"] = "6"
    env["SLOT_MIN_MEM_MIB"] = "6144"

    inner = (
        f"source {setup_sh} && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{expected_pkg}\" ] || {{ echo \"BAD rospack: $pkg != {expected_pkg}\" >&2; exit 42; }} && "
        f"exec python3 /project/scripts/ie2/run_ie2_batch.py --single "
        f"--seq {job['seq']} --port {job['port']} --out {out_dir} "
        f"--config {cfg_path} --data-dir {job['data_dir']} --rate {rate} "
        f"--expected-pkg {expected_pkg}"
    )
    cmd = ["/project/scripts/common/slot.sh", "bash", "-lc", inner]
    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    return run_eval_and_health(job, out_dir, time.monotonic() - t0, p.returncode, attempt)


def execute_with_retry(job: dict, slot_max: int, rate: float, stop_flag: threading.Event):
    if stop_flag.is_set():
        return {**job, "skipped": True, "healthy": False}
    r1 = execute_once(job, slot_max, rate, attempt=1)
    if r1["healthy"]:
        return r1
    if r1.get("leftover"):
        stop_flag.set()
        return r1
    out_dir = OUT_ROOT / job["group"] / job["tag"]
    ts = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    inv = OUT_ROOT / job["group"] / f"{job['tag']}_invalid_att1_{ts}"
    if out_dir.exists():
        shutil.move(str(out_dir), str(inv))
    print(f"[RETRY] {job['job_id']}: att1 failed ({r1['health_reasons']}); moved to {inv.name}", flush=True)
    r2 = execute_once(job, slot_max, rate, attempt=2)
    r2["previous_invalid"] = r1
    return r2


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--single", action="store_true")
    p.add_argument("--seq")
    p.add_argument("--port", type=int)
    p.add_argument("--out", type=pathlib.Path)
    p.add_argument("--config", type=pathlib.Path)
    p.add_argument("--data-dir", default=str(SRC_DATA_DIR))
    p.add_argument("--rate", type=float, default=1.5)
    p.add_argument("--expected-pkg", default=WS_IE_PKG)
    p.add_argument("--slot-max", type=int, default=4)
    p.add_argument("--max-parallel", type=int, default=4)
    p.add_argument("--skip-healthy", action="store_true")
    args = p.parse_args()

    if args.single:
        run_single(args.seq, args.port, args.out, args.config, args.data_dir, args.rate, args.expected_pkg)
        return

    verify_injected_imu()
    jobs = build_matrix()
    generate_configs(jobs)
    BATCH_LOG_DIR.mkdir(parents=True, exist_ok=True)

    run_jobs = []
    for job in jobs:
        out_dir = OUT_ROOT / job["group"] / job["tag"]
        if args.skip_healthy and (out_dir / "eval.json").exists() and (out_dir / "official_metrics.json").exists():
            print(f"[SKIP] {job['job_id']} already evaluated", flush=True)
            continue
        run_jobs.append(job)

    print(f"Starting IE-2 batch: {len(run_jobs)}/{len(jobs)} jobs (slot_max={args.slot_max}, max_parallel={args.max_parallel}, rate={args.rate}x)", flush=True)
    t_start = time.monotonic()
    stop_flag = threading.Event()
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.max_parallel) as ex:
        futs = [ex.submit(execute_with_retry, j, args.slot_max, args.rate, stop_flag) for j in run_jobs]
        for fut in concurrent.futures.as_completed(futs):
            results.append(fut.result())

    wall_total = round(time.monotonic() - t_start, 1)
    n_ok = sum(1 for r in results if r.get("healthy"))
    ts = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    log_path = BATCH_LOG_DIR / f"ie2_batch_{ts}.json"
    log_path.write_text(json.dumps({
        "host": "9950x",
        "wall_total_s": wall_total,
        "n_total": len(run_jobs),
        "n_healthy": n_ok,
        "results": results,
    }, indent=2) + "\n")
    print(f"IE-2 batch finished: {n_ok}/{len(run_jobs)} healthy in {wall_total}s -> {log_path}", flush=True)
    if n_ok != len(run_jobs):
        sys.exit(2)


if __name__ == "__main__":
    main()
