#!/usr/bin/env python3
"""VS-1 experiment matrix runner and health checker (LOCKED PRELOCK_VS.md).

Host: 9950x (container lio-lab, /project).
Adapted from /project/scripts/e1v2/run_e1v2_batch.py.
- Requires /project/experiments/vag-stable/prelock/PRELOCK.sha256 before any LIO run.
- Uses frozen ws_e1 binary (asserts rospack find fast_lio == /project/ws_e1/src/FAST_LIO).
- Dispatches all runs via SLOT_MAX=4 /project/scripts/common/slot.sh at rate 1.5x.
- Evaluates with eval_odyssey.py --gt-cal odyssey and metrics_step1.py --gt-cal odyssey (OMP_NUM_THREADS=4).
- Qualification gate (locked PRELOCK_VS.md):
  rc == 0, eff_rate >= 1.45x, coverage_pct >= 99.5%, all_finite (odom + vag_diag for VAG runs),
  no 'loop back' warning in fastlio2.log, eval/official_metrics generated, zero leftover processes.
- If a run fails health check (with zero leftover procs), archives it to <out_dir>_invalid_attempt1_<ts>
  (no rm -r / rm -f) and retries once. If retry also fails, stops and reports.
- Never invokes kill/pkill/killall or rm -r/rm -f.
"""
import argparse
import concurrent.futures
import csv
import datetime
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
PRELOCK_SHA = REPO / "experiments/vag-stable/prelock/PRELOCK.sha256"
OUT_ROOT = REPO / "outputs/vs1"
CFG_ROOT = REPO / "configs/vs1"
BATCH_LOG_DIR = OUT_ROOT / "_batch_logs"

# (job_id, name, rep, seq, vag_enabled, port)
MATRIX = [
    ("C0_rep1",      "C0",      1, "Beltway1",       False, 11801),
    ("C0_rep2",      "C0",      2, "Beltway1",       False, 11802),
    ("C0_rep3",      "C0",      3, "Beltway1",       False, 11803),
    ("V15_rep1",     "V15",     1, "Beltway1",       True,  11804),
    ("V15_rep2",     "V15",     2, "Beltway1",       True,  11805),
    ("V15_rep3",     "V15",     3, "Beltway1",       True,  11806),
    ("V05_rep1",     "V05",     1, "Beltway1",       True,  11807),
    ("V05_rep2",     "V05",     2, "Beltway1",       True,  11808),
    ("V05_rep3",     "V05",     3, "Beltway1",       True,  11809),
    ("V05_PG_rep1",  "V05_PG",  1, "ParkingGarage1", True,  11810),
    ("V05_PG_rep2",  "V05_PG",  2, "ParkingGarage1", True,  11811),
    ("V05_PG_rep3",  "V05_PG",  3, "ParkingGarage1", True,  11812),
    ("C0_PG_rep1",   "C0_PG",   1, "ParkingGarage1", False, 11813),
    ("C0_PG_rep2",   "C0_PG",   2, "ParkingGarage1", False, 11814),
    ("C0_PG_rep3",   "C0_PG",   3, "ParkingGarage1", False, 11815),
    ("X_W3_rep1",    "X_W3",    1, "Beltway1",       True,  11816),
    ("X_W3_rep2",    "X_W3",    2, "Beltway1",       True,  11817),
    ("X_W3_rep3",    "X_W3",    3, "Beltway1",       True,  11818),
    ("X_PG_W3_rep1", "X_PG_W3", 1, "ParkingGarage1", True,  11819),
    ("X_PG_W3_rep2", "X_PG_W3", 2, "ParkingGarage1", True,  11820),
    ("X_PG_W3_rep3", "X_PG_W3", 3, "ParkingGarage1", True,  11821),
    ("X_A10_rep1",   "X_A10",   1, "Beltway1",       True,  11822),
    ("X_A20_rep1",   "X_A20",   1, "Beltway1",       True,  11823),
    ("X_A25_rep1",   "X_A25",   1, "Beltway1",       True,  11824),
]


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
            comm = pathlib.Path(f"/proc/{d}/comm").read_text().strip()
            if comm != "fastlio_mapping":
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
    if len(parts) < 2:
        return None
    return float(parts[0]), int(parts[1])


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
            if "run_vs1_batch.py" in cmd:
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


def find_vs1_lio_procs():
    """Find any residual LIO/ROS processes belonging to /project/outputs/vs1."""
    tag = str(OUT_ROOT.resolve())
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
            if "run_vs1_batch.py" in cmd:
                continue
            comm = pathlib.Path(f"/proc/{d}/comm").read_text().strip()
            if tag in cmd:
                found.append({"pid": pid, "comm": comm, "cmd": cmd[:160]})
                continue
            env = pathlib.Path(f"/proc/{d}/environ").read_bytes().decode(errors="ignore")
            if tag in env:
                found.append({"pid": pid, "comm": comm, "cmd": cmd[:160]})
        except Exception:
            continue
    return found


def run_single(seq: str, port: int, out_dir: pathlib.Path, cfg_path: pathlib.Path, rate: float):
    if not PRELOCK_SHA.exists():
        raise RuntimeError(f"PRELOCK.sha256 not found at {PRELOCK_SHA}; refusing to launch LIO")
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Disallowed sequence: {seq}")

    rp = subprocess.run(["rospack", "find", "fast_lio"], capture_output=True, text=True, check=True)
    pkg_path = rp.stdout.strip()
    if pkg_path != "/project/ws_e1/src/FAST_LIO":
        raise RuntimeError(f"rospack find fast_lio does not point to ws_e1: {pkg_path}")

    out_dir.mkdir(parents=True, exist_ok=True)
    res_csv = out_dir / "resource.csv"
    child_log = out_dir / "runner_child.log"

    cmd = [
        "python3", "/project/scripts/odyssey/run_odyssey_ros.py",
        "--algo", "fastlio2",
        "--seq", seq,
        "--imu", "m300",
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


def parse_vag_log_line(fastlio_log: pathlib.Path):
    if not fastlio_log.exists():
        return None
    for line in fastlio_log.read_text(errors="ignore").splitlines():
        if "[VAG] Enabled:" in line:
            return line.strip()
    return None


def count_loop_back_warnings(fastlio_log: pathlib.Path) -> int:
    if not fastlio_log.exists():
        return 0
    return sum(
        1 for line in fastlio_log.read_text(errors="ignore").splitlines()
        if "loop back" in line.lower()
    )


def check_vag_diag_finite(diag_csv: pathlib.Path):
    if not diag_csv.exists():
        return False, 0
    rows = 0
    with open(diag_csv, "r") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            rows += 1
            for tok in line.strip().split(","):
                v = float(tok)
                if not math.isfinite(v):
                    return False, rows
    return rows > 0, rows


def parse_resource_stats(res_csv: pathlib.Path):
    cpus, rsses, l1s = [], [], []
    if res_csv.exists():
        with open(res_csv, "r") as f:
            for row in csv.DictReader(f):
                if row["load1"]:
                    l1s.append(float(row["load1"]))
                if row["cpu_pct"]:
                    cpus.append(float(row["cpu_pct"]))
                if row["rss_mib"]:
                    rsses.append(float(row["rss_mib"]))
    return {
        "n_samples_fastlio": len(cpus),
        "cpu_pct_peak": round(max(cpus), 1) if cpus else None,
        "cpu_pct_mean": round(sum(cpus) / len(cpus), 1) if cpus else None,
        "rss_mib_peak": round(max(rsses), 1) if rsses else None,
        "rss_mib_mean": round(sum(rsses) / len(rsses), 1) if rsses else None,
        "load1_peak": round(max(l1s), 2) if l1s else None,
    }


def evaluate_health(result: dict):
    reasons = []
    if result.get("rc") != 0:
        reasons.append(f"rc={result.get('rc')}")
    eff = result.get("eff_rate")
    if eff is None or eff < 1.45:
        reasons.append(f"eff_rate={eff} < 1.45")
    cov = result.get("coverage_pct")
    if cov is None or float(cov) < 99.5:
        reasons.append(f"coverage_pct={cov} < 99.5")
    if not result.get("all_finite", False):
        reasons.append(
            f"all_finite=False (odom={result.get('odom_all_finite')}, "
            f"vag_diag={result.get('vag_diag_all_finite')})"
        )
    if result.get("loop_back_warnings", 0) > 0:
        reasons.append(f"loop_back_warnings={result.get('loop_back_warnings')}")
    if not result.get("eval_json_generated", False):
        reasons.append("eval_json_generated=False")
    if not result.get("official_metrics_generated", False):
        reasons.append("official_metrics_generated=False")
    if result.get("leftover"):
        reasons.append(f"leftover_procs={len(result['leftover'])}")
    return (len(reasons) == 0), reasons


def run_eval_and_health(
    job_id: str,
    name: str,
    rep: int,
    seq: str,
    vag_enabled: bool,
    out_dir: pathlib.Path,
    wall_s: float,
    rc: int,
    attempt: int,
):
    leftover = find_leftover_procs(out_dir)
    if rc != 0:
        return {
            "job_id": job_id, "name": name, "rep": rep, "seq": seq,
            "vag_enabled": vag_enabled, "attempt": attempt,
            "rc": rc, "wall_s": round(wall_s, 1), "leftover": leftover,
            "healthy": False, "health_reasons": [f"rc={rc}"],
        }

    py_env = os.environ.copy()
    py_env["OMP_NUM_THREADS"] = "4"

    eval_rc = subprocess.run(
        [
            "python3", "/project/scripts/odyssey/eval_odyssey.py",
            "--seq-dir", f"/mnt/sata/datasets/odyssey/{seq}",
            "--run-dir", str(out_dir),
            "--algo", "fastlio2",
            "--gt-cal", "odyssey",
        ],
        env=py_env,
        stdout=subprocess.DEVNULL,
    ).returncode
    off_rc = subprocess.run(
        [
            "python3", "/project/scripts/step1/metrics_step1.py",
            "--seq", seq,
            "--run-dir", str(out_dir),
            "--gt-cal", "odyssey",
        ],
        env=py_env,
        stdout=subprocess.DEVNULL,
    ).returncode

    meta = json.loads((out_dir / "run_meta.json").read_text()) if (out_dir / "run_meta.json").exists() else {}
    ev = json.loads((out_dir / "eval.json").read_text()) if (out_dir / "eval.json").exists() else {}
    off = json.loads((out_dir / "official_metrics.json").read_text()) if (out_dir / "official_metrics.json").exists() else {}

    if vag_enabled:
        diag_ok, diag_rows = check_vag_diag_finite(out_dir / "vag_diag.csv")
    else:
        diag_ok, diag_rows = True, 0

    eff = parse_eff_rate(out_dir / "player.log")
    vag_line = parse_vag_log_line(out_dir / "fastlio2.log")
    loop_back_cnt = count_loop_back_warnings(out_dir / "fastlio2.log")
    res_stats = parse_resource_stats(out_dir / "resource.csv")

    eval_ok = (
        eval_rc == 0
        and ("tilt_drift_max_deg" in ev)
        and math.isfinite(float(ev["tilt_drift_max_deg"]))
        and ("yaw4dof_z_rmse_m" in ev)
        and math.isfinite(float(ev["yaw4dof_z_rmse_m"]))
    )
    off_ok = (
        off_rc == 0
        and ("rpe_100m_m" in off)
        and math.isfinite(float(off["rpe_100m_m"]))
    )
    odom_finite = bool(meta.get("all_finite", False))

    result = {
        "job_id": job_id,
        "name": name,
        "rep": rep,
        "seq": seq,
        "vag_enabled": vag_enabled,
        "attempt": attempt,
        "out_dir": str(out_dir),
        "rc": rc,
        "wall_s": round(wall_s, 1),
        "eff_rate": eff,
        "coverage_pct": ev.get("coverage_pct"),
        "n_assoc": ev.get("n_assoc"),
        "n_gt": ev.get("n_gt"),
        "odom_all_finite": odom_finite,
        "vag_diag_all_finite": diag_ok if vag_enabled else None,
        "vag_diag_rows": diag_rows,
        "all_finite": odom_finite and diag_ok,
        "loop_back_warnings": loop_back_cnt,
        "eval_json_generated": eval_ok,
        "official_metrics_generated": off_ok,
        "vag_log_line": vag_line,
        "resource": res_stats,
        "leftover": leftover,
    }
    healthy, reasons = evaluate_health(result)
    result["healthy"] = healthy
    result["health_reasons"] = reasons

    status = "OK" if healthy else f"FAIL({'; '.join(reasons)})"
    print(
        f"[{status}] {job_id:13s} att={attempt} seq={seq:14s} wall={wall_s:5.1f}s eff={eff}x "
        f"cov={result['coverage_pct']}% finite={result['all_finite']} lb={loop_back_cnt} "
        f"diag_rows={diag_rows} cpu={res_stats['cpu_pct_mean']}/{res_stats['cpu_pct_peak']}% "
        f"rss={res_stats['rss_mib_mean']}/{res_stats['rss_mib_peak']}MiB "
        f"leftover={len(leftover)}",
        flush=True,
    )
    return result


def execute_once(job, slot_max: int, slot_max_procs: int, rate: float, attempt: int):
    job_id, name, rep, seq, vag_enabled, port = job
    out_dir = OUT_ROOT / name / f"rep{rep}"
    cfg_path = CFG_ROOT / f"{job_id}.yaml"
    if not cfg_path.exists():
        raise FileNotFoundError(f"Missing config file: {cfg_path}")
    out_dir.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["SLOT_MAX"] = str(slot_max)
    env["SLOT_MAX_PROCS"] = str(slot_max_procs)
    env["SLOT_MIN_MEM_MIB"] = "6144"

    inner = (
        f"source /project/ws_e1/devel/setup.bash && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"/project/ws_e1/src/FAST_LIO\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 /project/scripts/vs1/run_vs1_batch.py --single "
        f"--seq {seq} --port {port} --out {out_dir} --config {cfg_path} --rate {rate}"
    )
    cmd = ["/project/scripts/common/slot.sh", "bash", "-lc", inner]
    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    wall_s = time.monotonic() - t0
    return run_eval_and_health(job_id, name, rep, seq, vag_enabled, out_dir, wall_s, p.returncode, attempt)


def execute_job_with_retry(job, slot_max: int, slot_max_procs: int, rate: float, stop_flag: threading.Event):
    job_id, name, rep, _seq, _vag, _port = job
    if stop_flag.is_set():
        return {"job_id": job_id, "name": name, "rep": rep, "skipped_due_to_abort": True, "healthy": False}

    res1 = execute_once(job, slot_max, slot_max_procs, rate, attempt=1)
    if res1["healthy"]:
        return res1

    if res1.get("leftover"):
        stop_flag.set()
        res1["abort_reason"] = "leftover_processes_detected"
        return res1

    out_dir = OUT_ROOT / name / f"rep{rep}"
    ts = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    invalid_dir = OUT_ROOT / name / f"rep{rep}_invalid_attempt1_{ts}"
    if out_dir.exists():
        shutil.move(str(out_dir), str(invalid_dir))
    print(f"[RETRY] {job_id}: attempt 1 failed ({res1['health_reasons']}); moved to {invalid_dir.name}", flush=True)

    res2 = execute_once(job, slot_max, slot_max_procs, rate, attempt=2)
    res2["previous_invalid_attempt"] = res1
    res2["previous_invalid_dir"] = str(invalid_dir)
    if not res2["healthy"]:
        stop_flag.set()
        res2["abort_reason"] = "failed_after_retry"
    return res2


def run_batch(names_filter, max_parallel: int, slot_max: int, slot_max_procs: int, rate: float, skip_healthy: bool):
    if not PRELOCK_SHA.exists():
        print(f"[ABORT] PRELOCK.sha256 not found at {PRELOCK_SHA}. Refusing to start LIO runs.", flush=True)
        sys.exit(2)

    BATCH_LOG_DIR.mkdir(parents=True, exist_ok=True)
    pre_procs = find_vs1_lio_procs()
    if pre_procs:
        print(f"[ABORT] Residual processes found before batch: {json.dumps(pre_procs)}", flush=True)
        sys.exit(10)

    if names_filter:
        jobs = [j for j in MATRIX if j[0] in names_filter or j[1] in names_filter]
    else:
        jobs = list(MATRIX)
    if not jobs:
        raise ValueError(f"No jobs selected for names={names_filter}")

    if skip_healthy:
        remaining = []
        for j in jobs:
            out_dir = OUT_ROOT / j[1] / f"rep{j[2]}"
            if (out_dir / "eval.json").exists() and (out_dir / "official_metrics.json").exists():
                print(f"[SKIP] {j[0]} already has eval.json & official_metrics.json", flush=True)
            else:
                remaining.append(j)
        jobs = remaining

    stop_evt = threading.Event()
    abort_flag = threading.Event()
    load_samples = []
    ts_tag = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    load_csv = BATCH_LOG_DIR / f"vs1_loadavg_{ts_tag}.csv"

    def load_monitor():
        with open(load_csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["timestamp_iso", "load1", "load5", "load15", "mem_avail_mib"])
            while not stop_evt.is_set():
                l1, l5, l15 = read_loadavg()
                mem = read_mem_avail_mib()
                load_samples.append((l1, l5, l15, mem))
                w.writerow([datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z", l1, l5, l15, mem])
                f.flush()
                stop_evt.wait(5.0)

    t_mon = threading.Thread(target=load_monitor, daemon=True)
    t_mon.start()

    print(
        f"[BATCH START] VS-1 on 9950x: n_jobs={len(jobs)} max_parallel={max_parallel} "
        f"SLOT_MAX={slot_max} SLOT_MAX_PROCS={slot_max_procs} rate={rate}",
        flush=True,
    )
    t_start = time.monotonic()
    results = []
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_parallel) as ex:
            futs = [
                ex.submit(execute_job_with_retry, j, slot_max, slot_max_procs, rate, abort_flag)
                for j in jobs
            ]
            for fut in concurrent.futures.as_completed(futs):
                results.append(fut.result())
    finally:
        stop_evt.set()
        t_mon.join(timeout=6.0)

    batch_wall_s = round(time.monotonic() - t_start, 1)
    post_procs = find_vs1_lio_procs()
    order = {j[0]: i for i, j in enumerate(jobs)}
    results.sort(key=lambda r: order.get(r["job_id"], 999))

    n_healthy = sum(1 for r in results if r.get("healthy"))
    n_failed = len(results) - n_healthy

    summary = {
        "host": "9950x",
        "prelock_sha256": PRELOCK_SHA.read_text().strip(),
        "max_parallel": max_parallel,
        "slot_max": slot_max,
        "slot_max_procs": slot_max_procs,
        "rate": rate,
        "batch_wall_s": batch_wall_s,
        "n_jobs": len(results),
        "n_healthy": n_healthy,
        "n_failed": n_failed,
        "machine_load1_peak": round(max(s[0] for s in load_samples), 2) if load_samples else None,
        "machine_load5_peak": round(max(s[1] for s in load_samples), 2) if load_samples else None,
        "machine_mem_avail_min_mib": round(min(s[3] for s in load_samples), 1) if load_samples else None,
        "post_residual_procs": post_procs,
        "results": results,
    }
    out_json = BATCH_LOG_DIR / "vs1_health.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    (BATCH_LOG_DIR / f"vs1_health_{ts_tag}.json").write_text(json.dumps(summary, indent=2) + "\n")

    print(
        f"[BATCH DONE] VS-1: wall={batch_wall_s}s healthy={n_healthy}/{len(results)} "
        f"load1_peak={summary['machine_load1_peak']} mem_min={summary['machine_mem_avail_min_mib']}MiB "
        f"post_residual={len(post_procs)}",
        flush=True,
    )
    if post_procs:
        print(f"[ERROR] Post-batch residual procs: {json.dumps(post_procs)}", flush=True)
        sys.exit(11)
    if n_failed > 0:
        print(f"[ERROR] {n_failed} jobs failed health check after retry.", flush=True)
        sys.exit(12)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--single", action="store_true")
    p.add_argument("--seq", type=str)
    p.add_argument("--port", type=int)
    p.add_argument("--out", type=pathlib.Path)
    p.add_argument("--config", type=pathlib.Path)
    p.add_argument("--rate", type=float, default=1.5)
    p.add_argument("--names", nargs="*", default=None)
    p.add_argument("--max-parallel", type=int, default=4)
    p.add_argument("--slot-max", type=int, default=4)
    p.add_argument("--slot-max-procs", type=int, default=4)
    p.add_argument("--skip-healthy", action="store_true")
    args = p.parse_args()

    if args.single:
        run_single(args.seq, args.port, args.out, args.config, args.rate)
    else:
        run_batch(args.names, args.max_parallel, args.slot_max, args.slot_max_procs, args.rate, args.skip_healthy)


if __name__ == "__main__":
    main()
