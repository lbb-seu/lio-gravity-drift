#!/usr/bin/env python3
"""Blind-safe E1-v2 experiment matrix runner and health checker.

Strictly follows blind test discipline:
- NEVER computes, reads, or prints spectra, peaks, drot stats, R(f), or non-sentinel trajectory numbers.
- Generates eval.json (eval_odyssey.py) and official_metrics.json (metrics_step1.py) silently to disk.
- Only compares sentinel S_W5 vs W5_reg on 4-DoF Z RMSE and 100 m RPE for replay consistency.
- Samples fastlio_mapping CPU% & RSS via ps every 5s + /proc/loadavg into <out>/resource.csv.
- Never invokes kill/pkill/killall; reports any residual PIDs and stops.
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
import subprocess
import sys
import threading
import time

ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}
REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/e1-v2"
CFG_ROOT = REPO / "configs/e1v2"
BATCH_LOG_DIR = OUT_ROOT / "_batch_logs"

# (name, out_dirname, seq, port, batch)
MATRIX = [
    # Batch 1: Beltway1 (10 runs, parallel validation including sentinel S_W5)
    ("S_W5",    "S_W5",                    "Beltway1", 11701, "batch1"),
    ("O_W5_a",  "O_W5_a",                  "Beltway1", 11702, "batch1"),
    ("O_W5_b",  "O_W5_b",                  "Beltway1", 11703, "batch1"),
    ("O_W3",    "O_W3",                    "Beltway1", 11704, "batch1"),
    ("O_W7",    "O_W7",                    "Beltway1", 11705, "batch1"),
    ("O_W9",    "O_W9",                    "Beltway1", 11706, "batch1"),
    ("G_W5",    "G_W5_DIAGNOSTIC_ONLY_GT", "Beltway1", 11707, "batch1"),
    ("NV_W5",   "NV_W5",                   "Beltway1", 11708, "batch1"),
    ("D1",      "D1",                      "Beltway1", 11709, "batch1"),
    ("D2",      "D2",                      "Beltway1", 11710, "batch1"),
    # Batch 2: Beltway1 (10 runs)
    ("D3",      "D3",                      "Beltway1", 11711, "batch2"),
    ("A005",    "A005",                    "Beltway1", 11712, "batch2"),
    ("A035",    "A035",                    "Beltway1", 11713, "batch2"),
    ("A100",    "A100",                    "Beltway1", 11714, "batch2"),
    ("OA005",   "OA005",                   "Beltway1", 11715, "batch2"),
    ("OA035",   "OA035",                   "Beltway1", 11716, "batch2"),
    ("OA100",   "OA100",                   "Beltway1", 11717, "batch2"),
    ("W3_L025", "W3_L025",                 "Beltway1", 11718, "batch2"),
    ("W3_L035", "W3_L035",                 "Beltway1", 11719, "batch2"),
    ("W3_r2",   "W3_r2",                   "Beltway1", 11720, "batch2"),
    # Batch 3: Beltway1 (3 runs)
    ("W3_r3",   "W3_r3",                   "Beltway1", 11721, "batch3"),
    ("W7_r2",   "W7_r2",                   "Beltway1", 11722, "batch3"),
    ("W7_r3",   "W7_r3",                   "Beltway1", 11723, "batch3"),
    # Batch 4: ParkingGarage1 (7 runs)
    ("PG_W3",   "PG_W3",                   "ParkingGarage1", 11724, "batch4"),
    ("PG_W7",   "PG_W7",                   "ParkingGarage1", 11725, "batch4"),
    ("PG_W9",   "PG_W9",                   "ParkingGarage1", 11726, "batch4"),
    ("PG_O_W3", "PG_O_W3",                 "ParkingGarage1", 11727, "batch4"),
    ("PG_O_W5", "PG_O_W5",                 "ParkingGarage1", 11728, "batch4"),
    ("PG_O_W7", "PG_O_W7",                 "ParkingGarage1", 11729, "batch4"),
    ("PG_O_W9", "PG_O_W9",                 "ParkingGarage1", 11730, "batch4"),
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
            if "run_e1v2_batch.py" in cmd:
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


def find_global_lio_procs():
    found = []
    targets = {"fastlio_mapping", "rosmaster", "roslaunch", "odyssey_player"}
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        pid = int(d)
        try:
            comm = pathlib.Path(f"/proc/{d}/comm").read_text().strip()
            cmd = pathlib.Path(f"/proc/{d}/cmdline").read_bytes().replace(b"\0", b" ").decode(errors="ignore")
            if comm in targets or "odyssey_player.py" in cmd or "run_odyssey_ros.py" in cmd:
                found.append({"pid": pid, "comm": comm, "cmd": cmd[:160]})
        except Exception:
            continue
    return found


def run_single(seq: str, port: int, out_dir: pathlib.Path, cfg_path: pathlib.Path, rate: float):
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Disallowed sequence: {seq}")
    # Assert rospack find fast_lio points to ws_e1
    rp = subprocess.run(["rospack", "find", "fast_lio"], capture_output=True, text=True, check=True)
    pkg_path = rp.stdout.strip()
    if "/project/ws_e1/" not in pkg_path:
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


def check_vag_diag_finite(diag_csv: pathlib.Path):
    """Pure NaN/Inf + non-empty check; computes NO statistics."""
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


def run_eval_and_health(name: str, out_dirname: str, seq: str, out_dir: pathlib.Path, wall_s: float, rc: int):
    leftover = find_leftover_procs(out_dir)
    if rc != 0:
        return {
            "name": name, "out_dirname": out_dirname, "seq": seq,
            "rc": rc, "wall_s": round(wall_s, 1), "leftover": leftover,
        }

    # Generate trajectory metrics silently to disk (blind discipline)
    subprocess.run(
        [
            "python3", "/project/scripts/odyssey/eval_odyssey.py",
            "--seq-dir", f"/mnt/sata/datasets/odyssey/{seq}",
            "--run-dir", str(out_dir),
            "--algo", "fastlio2",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run(
        [
            "python3", "/project/scripts/step1/metrics_step1.py",
            "--seq", seq,
            "--run-dir", str(out_dir),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )

    meta = json.loads((out_dir / "run_meta.json").read_text())
    ev = json.loads((out_dir / "eval.json").read_text())
    off = json.loads((out_dir / "official_metrics.json").read_text())

    diag_ok, diag_rows = check_vag_diag_finite(out_dir / "vag_diag.csv")
    eff = parse_eff_rate(out_dir / "player.log")
    vag_line = parse_vag_log_line(out_dir / "fastlio2.log")
    res_stats = parse_resource_stats(out_dir / "resource.csv")

    eval_ok = ("tilt_drift_max_deg" in ev) and math.isfinite(float(ev["tilt_drift_max_deg"]))
    off_ok = ("rpe_100m_m" in off) and math.isfinite(float(off["rpe_100m_m"]))

    result = {
        "name": name,
        "out_dirname": out_dirname,
        "seq": seq,
        "rc": rc,
        "wall_s": round(wall_s, 1),
        "eff_rate": eff,
        "coverage_pct": ev["coverage_pct"],
        "n_assoc": ev["n_assoc"],
        "n_gt": ev["n_gt"],
        "odom_all_finite": bool(meta["all_finite"]),
        "vag_diag_all_finite": diag_ok,
        "vag_diag_rows": diag_rows,
        "all_finite": bool(meta["all_finite"]) and diag_ok,
        "eval_json_generated": eval_ok,
        "official_metrics_generated": off_ok,
        "tilt_drift_max_generated": eval_ok,
        "vag_log_line": vag_line,
        "resource": res_stats,
        "leftover": leftover,
    }

    # ONLY for sentinel S_W5: replay consistency check vs W5_reg
    if name == "S_W5":
        w5_ev = json.loads((OUT_ROOT / "W5_reg/eval.json").read_text())
        w5_off = json.loads((OUT_ROOT / "W5_reg/official_metrics.json").read_text())
        dz = abs(float(ev["yaw4dof_z_rmse_m"]) - float(w5_ev["yaw4dof_z_rmse_m"]))
        drpe = abs(float(off["rpe_100m_m"]) - float(w5_off["rpe_100m_m"]))
        result["sentinel_check"] = {
            "w5_reg_yaw4dof_z_rmse_m": float(w5_ev["yaw4dof_z_rmse_m"]),
            "s_w5_yaw4dof_z_rmse_m": float(ev["yaw4dof_z_rmse_m"]),
            "delta_4dof_z_m": round(dz, 4),
            "delta_4dof_z_pass": dz <= 0.02,
            "w5_reg_rpe_100m_m": float(w5_off["rpe_100m_m"]),
            "s_w5_rpe_100m_m": float(off["rpe_100m_m"]),
            "delta_rpe_100m_m": round(drpe, 4),
            "delta_rpe_100m_pass": drpe <= 0.01,
        }

    print(
        f"[DONE] {name:8s} seq={seq:14s} wall={wall_s:5.1f}s eff={eff}x "
        f"cov={ev['coverage_pct']}% finite={result['all_finite']} diag_rows={diag_rows} "
        f"cpu={res_stats['cpu_pct_mean']}/{res_stats['cpu_pct_peak']}% "
        f"rss={res_stats['rss_mib_mean']}/{res_stats['rss_mib_peak']}MiB "
        f"eval_ok={eval_ok} off_ok={off_ok} leftover={len(leftover)}",
        flush=True,
    )
    return result


def execute_job(job, slot_max: int, slot_max_procs: int, rate: float):
    name, out_dirname, seq, port, _batch = job
    out_dir = OUT_ROOT / out_dirname
    cfg_path = CFG_ROOT / f"{out_dirname}.yaml"
    out_dir.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["SLOT_MAX"] = str(slot_max)
    env["SLOT_MAX_PROCS"] = str(slot_max_procs)
    env["SLOT_MIN_MEM_MIB"] = "6144"

    inner = (
        f"source /project/ws_e1/devel/setup.bash && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"/project/ws_e1/src/FAST_LIO\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 /project/scripts/e1v2/run_e1v2_batch.py --single "
        f"--seq {seq} --port {port} --out {out_dir} --config {cfg_path} --rate {rate}"
    )
    cmd = ["/project/scripts/common/slot.sh", "bash", "-lc", inner]
    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    wall_s = time.monotonic() - t0
    return run_eval_and_health(name, out_dirname, seq, out_dir, wall_s, p.returncode)


def run_batch(batch_name: str, names_filter, max_parallel: int, slot_max: int, slot_max_procs: int, rate: float):
    BATCH_LOG_DIR.mkdir(parents=True, exist_ok=True)
    # Check global residual procs before starting
    pre_procs = find_global_lio_procs()
    if pre_procs:
        print(f"[ABORT] Residual processes found before {batch_name}: {json.dumps(pre_procs)}", flush=True)
        sys.exit(10)

    if names_filter:
        jobs = [j for j in MATRIX if j[0] in names_filter]
    else:
        jobs = [j for j in MATRIX if j[4] == batch_name]
    if not jobs:
        raise ValueError(f"No jobs selected for batch={batch_name} names={names_filter}")

    stop_evt = threading.Event()
    load_samples = []
    load_csv = BATCH_LOG_DIR / f"{batch_name}_loadavg.csv"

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
        f"[BATCH START] {batch_name}: n_jobs={len(jobs)} max_parallel={max_parallel} "
        f"SLOT_MAX={slot_max} SLOT_MAX_PROCS={slot_max_procs} rate={rate}",
        flush=True,
    )
    t_start = time.monotonic()
    results = []
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_parallel) as ex:
            futs = [ex.submit(execute_job, j, slot_max, slot_max_procs, rate) for j in jobs]
            for fut in concurrent.futures.as_completed(futs):
                results.append(fut.result())
    finally:
        stop_evt.set()
        t_mon.join(timeout=6.0)

    batch_wall_s = round(time.monotonic() - t_start, 1)
    post_procs = find_global_lio_procs()
    # Sort results in original matrix order
    order = {j[0]: i for i, j in enumerate(jobs)}
    results.sort(key=lambda r: order.get(r["name"], 999))

    summary = {
        "batch": batch_name,
        "max_parallel": max_parallel,
        "slot_max": slot_max,
        "slot_max_procs": slot_max_procs,
        "rate": rate,
        "batch_wall_s": batch_wall_s,
        "machine_load1_peak": round(max(s[0] for s in load_samples), 2) if load_samples else None,
        "machine_load5_peak": round(max(s[1] for s in load_samples), 2) if load_samples else None,
        "machine_mem_avail_min_mib": round(min(s[3] for s in load_samples), 1) if load_samples else None,
        "post_residual_procs": post_procs,
        "results": results,
    }
    out_json = BATCH_LOG_DIR / f"{batch_name}_health.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[BATCH DONE] {batch_name}: wall={batch_wall_s}s load1_peak={summary['machine_load1_peak']} "
          f"mem_min={summary['machine_mem_avail_min_mib']}MiB post_residual={len(post_procs)}", flush=True)
    if post_procs:
        print(f"[ERROR] Post-batch residual procs: {json.dumps(post_procs)}", flush=True)
        sys.exit(11)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--single", action="store_true")
    p.add_argument("--seq", type=str)
    p.add_argument("--port", type=int)
    p.add_argument("--out", type=pathlib.Path)
    p.add_argument("--config", type=pathlib.Path)
    p.add_argument("--rate", type=float, default=1.5)
    p.add_argument("--batch", type=str)
    p.add_argument("--names", nargs="*", default=None)
    p.add_argument("--max-parallel", type=int, default=10)
    p.add_argument("--slot-max", type=int, default=10)
    p.add_argument("--slot-max-procs", type=int, default=12)
    args = p.parse_args()

    if args.single:
        run_single(args.seq, args.port, args.out, args.config, args.rate)
    else:
        run_batch(args.batch, args.names, args.max_parallel, args.slot_max, args.slot_max_procs, args.rate)


if __name__ == "__main__":
    main()
