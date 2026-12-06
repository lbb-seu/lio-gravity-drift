#!/usr/bin/env python3
"""VS-B G0 baseline runner: fixed-gravity FAST-LIO2 (C3_lockg.yaml, ws_e1 frozen binary).
Adapted from scripts/step1/run_matrix.py without modifying the original.
Strictly limited to dev set (ParkingGarage1, Beltway1), 3 reps each.
"""
import argparse
import concurrent.futures
import json
import os
import pathlib
import re
import subprocess
import time

DEV_SEQS = ["ParkingGarage1", "Beltway1"]
WS_SETUP = "/project/ws_e1/devel/setup.bash"
CFG_YAML = "/project/configs/step1/C3_lockg.yaml"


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
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "4"
    subprocess.run(
        [
            "python3", "/project/scripts/odyssey/eval_odyssey.py",
            "--seq-dir", f"/mnt/sata/datasets/odyssey/{seq}",
            "--run-dir", str(out_dir),
            "--algo", "fastlio2",
            "--gt-cal", "odyssey",
        ],
        check=True,
        env=env,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run(
        [
            "python3", "/project/scripts/step1/metrics_step1.py",
            "--seq", seq,
            "--run-dir", str(out_dir),
            "--gt-cal", "odyssey",
        ],
        check=True,
        env=env,
        stdout=subprocess.DEVNULL,
    )


def run_one_job(job):
    seq, rep, port, rate, out_root = job
    if seq not in DEV_SEQS:
        raise ValueError(f"ADR-0001 violation: {seq}")
    out_dir = out_root / f"G0_{seq}" / f"rep{rep}"
    out_dir.mkdir(parents=True, exist_ok=True)
    eval_path = out_dir / "eval.json"
    off_path = out_dir / "official_metrics.json"

    if eval_path.exists() and off_path.exists():
        ev = json.loads(eval_path.read_text())
        off = json.loads(off_path.read_text())
        return {
            "name": f"G0_{seq}", "seq": seq, "rep": rep, "port": port,
            "skipped": True, "rc": 0,
            "eff_rate": parse_eff_rate(out_dir / "player.log"),
            "z_rmse": ev["yaw4dof_z_rmse_m"],
            "rpe_100m": off.get("rpe_100m_m"),
            "leftover": [],
            "warnings": check_fastlio_warnings(out_dir / "fastlio2.log"),
        }

    while mem_available_mib() < 6144.0:
        print(f"[vsb-g0] G0_{seq}/rep{rep} waiting MemAvailable={mem_available_mib():.0f} MiB < 6144", flush=True)
        time.sleep(5.0)

    t0 = time.monotonic()
    bash_cmd = (
        f"set -e; "
        f"source /opt/ros/noetic/setup.bash; "
        f"source {WS_SETUP}; "
        f"echo fast_lio_pkg=$(rospack find fast_lio); "
        f"exec python3 /project/scripts/odyssey/run_odyssey_ros.py "
        f"--algo fastlio2 "
        f"--seq {seq} "
        f"--imu m300 "
        f"--port {port} "
        f"--rate {rate} "
        f"--out {out_dir} "
        f"--config {CFG_YAML} "
        f"--launch /project/configs/odyssey/fastlio2_odyssey.launch "
        f"--player /project/scripts/odyssey/odyssey_player.py"
    )
    env = os.environ.copy()
    env["SLOT_MAX"] = "4"
    cmd = ["/project/scripts/common/slot.sh", "bash", "-lc", bash_cmd]
    with open(out_dir / "runner.log", "w") as lf:
        proc = subprocess.run(cmd, env=env, stdout=lf, stderr=subprocess.STDOUT)
    rc = proc.returncode
    wall_s = round(time.monotonic() - t0, 1)

    leftover = find_leftover_procs(out_dir)
    if rc != 0:
        print(f"[FAIL] G0_{seq}/rep{rep} port={port} rc={rc} wall={wall_s}s leftover={len(leftover)}", flush=True)
        return {
            "name": f"G0_{seq}", "seq": seq, "rep": rep, "port": port,
            "skipped": False, "rc": rc, "wall_s": wall_s, "leftover": leftover,
        }

    run_eval_pair(seq, out_dir)
    ev = json.loads(eval_path.read_text())
    off = json.loads(off_path.read_text())
    eff = parse_eff_rate(out_dir / "player.log")
    warns = check_fastlio_warnings(out_dir / "fastlio2.log")
    print(
        f"[DONE] G0_{seq:14s} rep{rep} port={port} wall={wall_s:5.1f}s "
        f"eff={eff}x cov={ev['coverage_pct']}% z={ev['yaw4dof_z_rmse_m']:.3f} "
        f"xy={ev['yaw4dof_xy_rmse_m']:.3f} rpe={off['rpe_100m_m']:.3f} "
        f"kitti={off['kitti_pct']:.3f} tilt_max={ev['tilt_drift_max_deg']:.3f} "
        f"warns={len(warns)} leftover={len(leftover)}",
        flush=True,
    )
    return {
        "name": f"G0_{seq}", "seq": seq, "rep": rep, "port": port,
        "skipped": False, "rc": 0, "wall_s": wall_s, "eff_rate": eff,
        "z_rmse": ev["yaw4dof_z_rmse_m"], "rpe_100m": off["rpe_100m_m"],
        "leftover": leftover, "warnings": warns,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--max-parallel", type=int, default=2)
    p.add_argument("--rate", type=float, default=1.5)
    p.add_argument("--base-port", type=int, default=11610)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--seqs", nargs="+", default=DEV_SEQS, choices=DEV_SEQS)
    p.add_argument("--out-root", type=pathlib.Path, default=pathlib.Path("/project/outputs/vsb"))
    args = p.parse_args()

    jobs = []
    port = args.base_port
    for seq in args.seqs:
        for rep in range(1, args.repeats + 1):
            jobs.append((seq, rep, port, args.rate, args.out_root))
            port += 1

    print(f"[vsb-g0] total_jobs={len(jobs)} max_parallel={args.max_parallel} rate={args.rate} seqs={args.seqs}", flush=True)
    t_start = time.monotonic()
    results = []
    for seq in args.seqs:
        seq_jobs = [j for j in jobs if j[0] == seq]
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
        "results": results,
    }
    (args.out_root / "g0_run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[vsb-g0] DONE total={summary['total']} failed={summary['failed']} leftovers={summary['leftovers']} wall={summary['wall_total_s']}s", flush=True)
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
