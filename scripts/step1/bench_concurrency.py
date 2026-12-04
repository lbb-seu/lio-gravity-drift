#!/usr/bin/env python3
"""Stage B: Benchmark concurrency P on ParkingGarage1 with memory & RSS monitoring."""
import argparse
import json
import os
import pathlib
import re
import subprocess
import sys
import threading
import time


def mem_available_mib() -> float:
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1024.0
    return 0.0


def scan_fastlio_rss_mib(tag_prefix: str):
    """Return dict {run_tag: (rss_mib, hwm_mib)} for fastlio_mapping processes belonging to tag_prefix."""
    res = {}
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            cmdline = open(f"/proc/{d}/cmdline", "rb").read().replace(b"\0", b" ").decode(errors="ignore")
            if "fastlio_mapping" not in cmdline:
                continue
            env_raw = open(f"/proc/{d}/environ", "rb").read().decode(errors="ignore")
            if tag_prefix not in env_raw and tag_prefix not in cmdline:
                continue
            m = re.search(rf"({re.escape(tag_prefix)}[^/\s\x00]+)", env_raw + " " + cmdline)
            key = m.group(1) if m else f"pid_{d}"
            rss_kb = hwm_kb = 0
            for line in open(f"/proc/{d}/status"):
                if line.startswith("VmRSS:"):
                    rss_kb = int(line.split()[1])
                elif line.startswith("VmHWM:"):
                    hwm_kb = int(line.split()[1])
            res[key] = (rss_kb / 1024.0, hwm_kb / 1024.0)
        except Exception:
            continue
    return res


def parse_eff_rate(player_log: pathlib.Path):
    if not player_log.exists():
        return None
    rates = re.findall(r"eff_rate=([0-9.]+)x", player_log.read_text(errors="ignore"))
    return float(rates[-1]) if rates else None


def check_fastlio_warnings(fastlio_log: pathlib.Path):
    if not fastlio_log.exists():
        return ["missing fastlio2.log"]
    txt = fastlio_log.read_text(errors="ignore")
    bad = []
    for line in txt.splitlines():
        low = line.lower()
        if any(k in low for k in ["loop back", "drop", "error", "overflow", "lost", "nan"]):
            bad.append(line.strip())
    return bad


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--base-port", type=int, default=11401)
    p.add_argument("--rate", type=float, default=1.5)
    p.add_argument("--out-root", type=pathlib.Path, required=True)
    args = p.parse_args()

    out_root = args.out_root.resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    tag_prefix = str(out_root) + "/run"

    stop_ev = threading.Event()
    stats = {
        "mem_avail_min_mib": mem_available_mib(),
        "mem_avail_start_mib": mem_available_mib(),
        "rss_peak_mib": {},
        "hwm_peak_mib": {},
    }

    def monitor():
        while not stop_ev.is_set():
            m = mem_available_mib()
            if m < stats["mem_avail_min_mib"]:
                stats["mem_avail_min_mib"] = m
            for k, (rss, hwm) in scan_fastlio_rss_mib(tag_prefix).items():
                stats["rss_peak_mib"][k] = max(stats["rss_peak_mib"].get(k, 0.0), rss)
                stats["hwm_peak_mib"][k] = max(stats["hwm_peak_mib"].get(k, 0.0), hwm)
            time.sleep(0.5)

    mon_t = threading.Thread(target=monitor, daemon=True)
    mon_t.start()

    procs = []
    run_dirs = []
    t0 = time.monotonic()
    for i in range(args.n):
        while mem_available_mib() < 6144.0:
            print(f"[stageB] waiting for memory: {mem_available_mib():.0f} MiB < 6144 MiB", flush=True)
            time.sleep(2.0)
        rdir = out_root / f"run{i+1}"
        rdir.mkdir(parents=True, exist_ok=True)
        port = args.base_port + i
        cmd = [
            "python3", "/project/scripts/odyssey/run_odyssey_ros.py",
            "--algo", "fastlio2",
            "--seq", "ParkingGarage1",
            "--imu", "m300",
            "--port", str(port),
            "--rate", str(args.rate),
            "--out", str(rdir),
            "--config", "/project/configs/vag/vag_v2_lam050.yaml",
            "--launch", "/project/configs/odyssey/fastlio2_odyssey.launch",
            "--player", "/project/scripts/odyssey/odyssey_player.py",
        ]
        log_f = open(rdir / "runner.log", "w")
        proc = subprocess.Popen(cmd, stdout=log_f, stderr=subprocess.STDOUT)
        procs.append((i + 1, port, rdir, proc, log_f))
        run_dirs.append(rdir)
        time.sleep(1.5)  # brief stagger on roscore startup

    rc_map = {}
    for idx, port, rdir, proc, log_f in procs:
        rc = proc.wait()
        log_f.close()
        rc_map[f"run{idx}"] = rc

    wall_total = time.monotonic() - t0
    stop_ev.set()
    mon_t.join(timeout=2.0)

    # Evaluate each run
    results = []
    for idx, port, rdir, _, _ in procs:
        subprocess.run([
            "python3", "/project/scripts/odyssey/eval_odyssey.py",
            "--seq-dir", "/mnt/sata/datasets/odyssey/ParkingGarage1",
            "--run-dir", str(rdir),
            "--algo", "fastlio2",
        ], check=True, stdout=subprocess.DEVNULL)
        ev = json.loads((rdir / "eval.json").read_text())
        eff = parse_eff_rate(rdir / "player.log")
        warns = check_fastlio_warnings(rdir / "fastlio2.log")
        results.append({
            "run": f"run{idx}",
            "port": port,
            "rc": rc_map[f"run{idx}"],
            "eff_rate": eff,
            "n_assoc": ev["n_assoc"],
            "coverage_pct": ev["coverage_pct"],
            "yaw4dof_z_rmse_m": ev["yaw4dof_z_rmse_m"],
            "yaw4dof_xy_rmse_m": ev["yaw4dof_xy_rmse_m"],
            "tilt_abs_rms_deg": ev["tilt_abs_rms_deg"],
            "warnings": warns,
        })

    # Check leftover processes
    leftover = []
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            cmd = open(f"/proc/{d}/cmdline", "rb").read().replace(b"\0", b" ").decode(errors="ignore")
            env = open(f"/proc/{d}/environ", "rb").read().decode(errors="ignore")
            if str(out_root) in cmd or str(out_root) in env:
                if int(d) != os.getpid():
                    leftover.append((int(d), cmd[:120]))
        except Exception:
            continue

    summary = {
        "n_parallel": args.n,
        "wall_total_s": round(wall_total, 2),
        "mem_avail_start_mib": round(stats["mem_avail_start_mib"], 1),
        "mem_avail_min_mib": round(stats["mem_avail_min_mib"], 1),
        "rss_peak_mib": {k: round(v, 1) for k, v in sorted(stats["rss_peak_mib"].items())},
        "hwm_peak_mib": {k: round(v, 1) for k, v in sorted(stats["hwm_peak_mib"].items())},
        "leftover_procs": leftover,
        "runs": results,
    }
    (out_root / "bench_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
