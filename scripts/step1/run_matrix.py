#!/usr/bin/env python3
"""Stage C scheduler: 10 configs x 2 dev sequences x 3 repeats = 60 runs.

Features:
- Strictly enforces ADR-0001 dev-set allowlist (ParkingGarage1, Beltway1).
- Groups jobs by sequence so concurrent runs share SATA SSD page cache.
- Concurrency cap P (default 4) + memory gate (>= 6144 MiB) + global scripts/common/slot.sh.
- Distinct ROS port per job (starting at 11410) and isolated output dir /project/outputs/step1/<cfg>/<seq>/rep<k>/.
- Resume-safe: skips any run whose eval.json already exists (still computes official_metrics.json if missing).
- Immediately runs eval_odyssey.py + metrics_step1.py after each run and verifies zero leftover processes for that run.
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
    ("C0_base", "/workspace/algorithms/fastlio2-covariance/devel/setup.bash", "/project/configs/step1/C0_base.yaml"),
    ("C1_vagbin_off", "/project/ws/devel/setup.bash", "/project/configs/step1/C1_vagbin_off.yaml"),
    ("C2_bacov", "/project/ws/devel/setup.bash", "/project/configs/step1/C2_bacov.yaml"),
    ("C3_lockg", "/project/ws/devel/setup.bash", "/project/configs/step1/C3_lockg.yaml"),
    ("C4_baclamp", "/project/ws/devel/setup.bash", "/project/configs/step1/C4_baclamp.yaml"),
    ("L000", "/project/ws/devel/setup.bash", "/project/configs/step1/L000.yaml"),
    ("L002", "/project/ws/devel/setup.bash", "/project/configs/step1/L002.yaml"),
    ("L005", "/project/ws/devel/setup.bash", "/project/configs/step1/L005.yaml"),
    ("L015", "/project/ws/devel/setup.bash", "/project/configs/step1/L015.yaml"),
    ("L050", "/project/ws/devel/setup.bash", "/project/configs/step1/L050.yaml"),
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


def run_eval_pair(seq: str, out_dir: pathlib.Path):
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


def run_one_job(job):
    cfg_name, ws_setup, cfg_yaml, seq, rep, port, rate, out_root = job
    if seq not in DEV_SEQS:
        raise ValueError(f"ADR-0001 violation: {seq}")
    out_dir = out_root / cfg_name / seq / f"rep{rep}"
    out_dir.mkdir(parents=True, exist_ok=True)
    eval_path = out_dir / "eval.json"
    off_path = out_dir / "official_metrics.json"

    if eval_path.exists():
        if not off_path.exists() and (out_dir / "trajectory.tum").exists():
            subprocess.run(
                [
                    "python3", "/project/scripts/step1/metrics_step1.py",
                    "--seq", seq,
                    "--run-dir", str(out_dir),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
        ev = json.loads(eval_path.read_text())
        off = json.loads(off_path.read_text()) if off_path.exists() else {}
        return {
            "cfg": cfg_name, "seq": seq, "rep": rep, "port": port, "skipped": True, "rc": 0,
            "eff_rate": parse_eff_rate(out_dir / "player.log"),
            "z_rmse": ev["yaw4dof_z_rmse_m"],
            "rpe_100m": off.get("rpe_100m_m"),
            "leftover": [],
            "warnings": check_fastlio_warnings(out_dir / "fastlio2.log"),
        }

    # Explicit local memory check in addition to slot.sh
    while mem_available_mib() < 6144.0:
        print(f"[matrix] {cfg_name}/{seq}/rep{rep} waiting MemAvailable={mem_available_mib():.0f} MiB < 6144", flush=True)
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
    cmd = ["/project/scripts/common/slot.sh", "bash", "-lc", bash_cmd]
    with open(out_dir / "runner.log", "w") as lf:
        proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    rc = proc.returncode
    wall_s = round(time.monotonic() - t0, 1)

    leftover = find_leftover_procs(out_dir)
    if rc != 0:
        print(f"[FAIL] {cfg_name}/{seq}/rep{rep} port={port} rc={rc} wall={wall_s}s leftover={len(leftover)}", flush=True)
        return {
            "cfg": cfg_name, "seq": seq, "rep": rep, "port": port, "skipped": False,
            "rc": rc, "wall_s": wall_s, "leftover": leftover,
        }

    run_eval_pair(seq, out_dir)
    ev = json.loads(eval_path.read_text())
    off = json.loads(off_path.read_text())
    eff = parse_eff_rate(out_dir / "player.log")
    warns = check_fastlio_warnings(out_dir / "fastlio2.log")
    print(
        f"[DONE] {cfg_name:14s} {seq:14s} rep{rep} port={port} wall={wall_s:5.1f}s "
        f"eff={eff}x cov={ev['coverage_pct']}% z={ev['yaw4dof_z_rmse_m']:.3f} "
        f"xy={ev['yaw4dof_xy_rmse_m']:.3f} ape={off['ape_t0_m']:.3f} "
        f"rpe={off['rpe_100m_m']:.3f} tilt={ev['tilt_abs_rms_deg']:.3f} "
        f"warns={len(warns)} leftover={len(leftover)}",
        flush=True,
    )
    return {
        "cfg": cfg_name, "seq": seq, "rep": rep, "port": port, "skipped": False, "rc": 0,
        "wall_s": wall_s, "eff_rate": eff,
        "z_rmse": ev["yaw4dof_z_rmse_m"], "rpe_100m": off["rpe_100m_m"],
        "leftover": leftover, "warnings": warns,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--max-parallel", type=int, default=4)
    p.add_argument("--rate", type=float, default=1.5)
    p.add_argument("--base-port", type=int, default=11410)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--seqs", nargs="+", default=DEV_SEQS, choices=DEV_SEQS)
    p.add_argument("--out-root", type=pathlib.Path, default=pathlib.Path("/project/outputs/step1"))
    args = p.parse_args()

    # Build jobs grouped by sequence so concurrent jobs share page cache
    jobs = []
    port = args.base_port
    for seq in args.seqs:
        for cfg_name, ws_setup, cfg_yaml in CONFIGS:
            for rep in range(1, args.repeats + 1):
                jobs.append((cfg_name, ws_setup, cfg_yaml, seq, rep, port, args.rate, args.out_root))
                port += 1

    print(f"[matrix] total_jobs={len(jobs)} max_parallel={args.max_parallel} rate={args.rate} seqs={args.seqs}", flush=True)
    t_start = time.monotonic()
    results = []

    # Process one sequence group at a time to maximize page cache reuse
    for seq in args.seqs:
        seq_jobs = [j for j in jobs if j[3] == seq]
        print(f"[matrix] === Starting sequence {seq} ({len(seq_jobs)} jobs) ===", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.max_parallel) as ex:
            futs = [ex.submit(run_one_job, j) for j in seq_jobs]
            for f in concurrent.futures.as_completed(futs):
                results.append(f.result())

    failed = [r for r in results if r["rc"] != 0]
    leftovers = [r for r in results if r.get("leftover")]
    summary = {
        "total": len(results),
        "skipped": sum(1 for r in results if r.get("skipped")),
        "failed": len(failed),
        "leftovers": len(leftovers),
        "wall_total_s": round(time.monotonic() - t_start, 1),
        "failures": failed,
    }
    (args.out_root / "matrix_run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[matrix] ALL FINISHED: {json.dumps(summary)}", flush=True)
    if failed or leftovers:
        sys.exit(1)


if __name__ == "__main__":
    main()
