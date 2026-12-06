#!/usr/bin/env python3
"""Neon-S scheduler: 2 configs (C0_base, L050 with R_z(-0.38 deg)) x 2 dev sequences x 3 repeats = 12 runs.

Adapted from scripts/step1/run_matrix.py without modifying existing code.
- Reuses prebuilt Step 1 executables (no rebuild in /project/ws).
- Strictly enforces dev-set allowlist (ParkingGarage1, Beltway1).
- Schedules every run via SLOT_MAX=4 /project/scripts/common/slot.sh.
"""
import argparse
import concurrent.futures
import json
import os
import pathlib
import re
import subprocess
import sys
import time

DEV_SEQS = ["ParkingGarage1", "Beltway1"]
CONFIGS = [
    ("C0_base", "/workspace/algorithms/fastlio2-covariance/devel/setup.bash", "/project/configs/sens_extrinsic/C0_base.yaml"),
    ("L050", "/project/ws/devel/setup.bash", "/project/configs/sens_extrinsic/L050.yaml"),
]


def mem_available_mib() -> float:
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1024.0
    return 0.0


def parse_eff_rate(player_log: pathlib.Path):
    if not player_log.exists():
        return None
    rates = re.findall(r"eff_rate=([0-9.]+)x", player_log.read_text(errors="ignore"))
    return float(rates[-1]) if rates else None


def check_fastlio_warnings(fastlio_log: pathlib.Path):
    if not fastlio_log.exists():
        return ["missing fastlio2.log"]
    bad = []
    for line in fastlio_log.read_text(errors="ignore").splitlines():
        low = line.lower()
        if any(k in low for k in ["loop back", "drop", "error", "overflow", "lost", "nan"]):
            bad.append(line.strip())
    return bad


def find_leftover_procs(out_dir: pathlib.Path):
    tag = str(out_dir.resolve())
    found = []
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        pid = int(d)
        if pid == os.getpid():
            continue
        try:
            cmd = open(f"/proc/{d}/cmdline", "rb").read().replace(b"\0", b" ").decode(errors="ignore")
            env = open(f"/proc/{d}/environ", "rb").read().decode(errors="ignore")
            if tag in cmd or tag in env:
                found.append((pid, cmd[:140]))
        except Exception:
            continue
    return found


def run_one_job(job):
    cfg_name, ws_setup, cfg_yaml, seq, rep, port, rate, out_root = job
    if seq not in DEV_SEQS:
        raise ValueError(f"ADR-0001 violation: {seq}")
    out_dir = out_root / cfg_name / seq / f"rep{rep}"
    out_dir.mkdir(parents=True, exist_ok=True)
    done_path = out_dir / "run_done.json"

    if done_path.exists() and (out_dir / "trajectory.tum").exists():
        prev = json.loads(done_path.read_text())
        if prev.get("rc") == 0:
            prev["skipped"] = True
            return prev

    while mem_available_mib() < 6144.0:
        print(f"[sens] {cfg_name}/{seq}/rep{rep} waiting MemAvailable={mem_available_mib():.0f} MiB < 6144", flush=True)
        time.sleep(5.0)

    t0 = time.monotonic()
    bash_cmd = (
        f"set -e; "
        f"source /opt/ros/noetic/setup.bash; "
        f"source {ws_setup}; "
        f"echo \"fast_lio_pkg=$(rospack find fast_lio)\"; "
        f"exec python3 /project/scripts/odyssey/run_odyssey_ros.py "
        f"--algo fastlio2 "
        f"--seq {seq} "
        f"--imu m300 "
        f"--port {port} "
        f"--rate {rate} "
        f"--out {out_dir} "
        f"--config {cfg_yaml} "
        f"--launch /project/configs/odyssey/fastlio2_odyssey.launch "
        f"--player /project/scripts/odyssey/odyssey_player.py"
    )
    env = os.environ.copy()
    env["SLOT_MAX"] = "4"
    env["OMP_NUM_THREADS"] = "4"
    cmd = ["/project/scripts/common/slot.sh", "bash", "-lc", bash_cmd]
    with open(out_dir / "runner.log", "w") as lf:
        proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    rc = proc.returncode
    wall_s = round(time.monotonic() - t0, 1)

    leftover = find_leftover_procs(out_dir)
    tum_exists = (out_dir / "trajectory.tum").exists() and (out_dir / "trajectory.tum").stat().st_size > 0
    states_exists = (out_dir / "states.csv").exists() and (out_dir / "states.csv").stat().st_size > 0
    eff = parse_eff_rate(out_dir / "player.log")
    warns = check_fastlio_warnings(out_dir / "fastlio2.log")

    res = {
        "cfg": cfg_name,
        "seq": seq,
        "rep": rep,
        "port": port,
        "skipped": False,
        "rc": rc if (rc == 0 and tum_exists and states_exists) else (rc if rc != 0 else 99),
        "wall_s": wall_s,
        "eff_rate": eff,
        "tum_exists": tum_exists,
        "states_exists": states_exists,
        "leftover": leftover,
        "warnings": warns,
    }
    done_path.write_text(json.dumps(res, indent=2) + "\n")
    tag = "DONE" if res["rc"] == 0 else "FAIL"
    print(
        f"[{tag}] {cfg_name:8s} {seq:14s} rep{rep} port={port} rc={res['rc']} wall={wall_s:5.1f}s "
        f"eff={eff}x warns={len(warns)} leftover={len(leftover)}",
        flush=True,
    )
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--max-parallel", type=int, default=4)
    p.add_argument("--rate", type=float, default=1.5)
    p.add_argument("--base-port", type=int, default=11810)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--seqs", nargs="+", default=DEV_SEQS, choices=DEV_SEQS)
    p.add_argument("--out-root", type=pathlib.Path, default=pathlib.Path("/project/outputs/sens_extrinsic"))
    args = p.parse_args()

    jobs = []
    port = args.base_port
    for seq in args.seqs:
        for cfg_name, ws_setup, cfg_yaml in CONFIGS:
            for rep in range(1, args.repeats + 1):
                jobs.append((cfg_name, ws_setup, cfg_yaml, seq, rep, port, args.rate, args.out_root))
                port += 1

    args.out_root.mkdir(parents=True, exist_ok=True)
    print(f"[sens] total_jobs={len(jobs)} max_parallel={args.max_parallel} rate={args.rate} seqs={args.seqs}", flush=True)
    t_start = time.monotonic()
    results = []

    for seq in args.seqs:
        seq_jobs = [j for j in jobs if j[3] == seq]
        print(f"[sens] === Starting sequence {seq} ({len(seq_jobs)} jobs) ===", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.max_parallel) as ex:
            futs = [ex.submit(run_one_job, j) for j in seq_jobs]
            for f in concurrent.futures.as_completed(futs):
                results.append(f.result())

    failed = [r for r in results if r["rc"] != 0]
    leftovers = [r for r in results if r.get("leftover")]
    summary = {
        "total": len(results),
        "succeeded": sum(1 for r in results if r["rc"] == 0),
        "skipped": sum(1 for r in results if r.get("skipped")),
        "failed": len(failed),
        "leftovers": len(leftovers),
        "wall_total_s": round(time.monotonic() - t_start, 1),
        "runs": sorted(results, key=lambda r: (r["seq"], r["cfg"], r["rep"])),
        "failures": failed,
    }
    (args.out_root / "run_matrix_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[sens] ALL FINISHED: total={summary['total']} ok={summary['succeeded']} failed={summary['failed']} wall={summary['wall_total_s']}s", flush=True)
    if failed or leftovers:
        sys.exit(1)


if __name__ == "__main__":
    main()
