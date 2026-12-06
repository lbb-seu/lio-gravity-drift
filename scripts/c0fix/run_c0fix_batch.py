#!/usr/bin/env python3
"""Interleaved batch runner for IE2-D (C0_main ws_final vs C0_fix ws_c0fix).

Host: 9950x (container lio-lab, /project).
- Beltway1 x 3 + ParkingGarage1 x 1, interleaved C0_main / C0_fix = 8 runs.
- Same config: /project/configs/final/c0.yaml.
- Dispatches all runs via SLOT_MAX=4 /project/scripts/common/slot.sh at rate 1.5x.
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
import subprocess
import sys
import time

ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}
REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/c0fix"
CFG_PATH = REPO / "configs/final/c0.yaml"
BATCH_LOG_DIR = OUT_ROOT / "_batch_logs"
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")

VARIANTS = {
    "C0_main": {
        "ws": "/project/ws_final",
        "expected_pkg": "/project/ws_final/src/FAST_LIO",
        "expected_bin": pathlib.Path("/project/ws_final/devel/lib/fast_lio/fastlio_mapping"),
        "expected_sha": "b3f8126909710267cb6acae5810755597687914163371794be8ebc6f07358b35",
    },
    "C0_fix": {
        "ws": "/project/ws_c0fix",
        "expected_pkg": "/project/ws_c0fix/src/FAST_LIO",
        "expected_bin": pathlib.Path("/project/ws_c0fix/devel/lib/fast_lio/fastlio_mapping"),
        "expected_sha": "8a76a78a7c015564374ea1292bac10a07af6f2853eb60c475abc0d5985cbf227",
    },
}

# Strict interleaved order: Beltway1 rep1, PG1 rep1, Beltway1 rep2, Beltway1 rep3
MATRIX = [
    ("Beltway1_C0_main_rep1", "Beltway1",       "C0_main", 1, 12851),
    ("Beltway1_C0_fix_rep1",  "Beltway1",       "C0_fix",  1, 12852),
    ("PG1_C0_main_rep1",      "ParkingGarage1", "C0_main", 1, 12853),
    ("PG1_C0_fix_rep1",       "ParkingGarage1", "C0_fix",  1, 12854),
    ("Beltway1_C0_main_rep2", "Beltway1",       "C0_main", 2, 12855),
    ("Beltway1_C0_fix_rep2",  "Beltway1",       "C0_fix",  2, 12856),
    ("Beltway1_C0_main_rep3", "Beltway1",       "C0_main", 3, 12857),
    ("Beltway1_C0_fix_rep3",  "Beltway1",       "C0_fix",  3, 12858),
]


def parse_eff_rate(player_log: pathlib.Path):
    if not player_log.exists():
        return None
    rates = re.findall(r"eff_rate=([0-9.]+)x", player_log.read_text(errors="ignore"))
    return float(rates[-1]) if rates else None


def count_loop_back(fastlio_log: pathlib.Path) -> int:
    if not fastlio_log.exists():
        return 0
    return sum(1 for l in fastlio_log.read_text(errors="ignore").splitlines() if "loop back" in l.lower())


def run_single(variant: str, seq: str, port: int, out_dir: pathlib.Path, rate: float):
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Disallowed sequence: {seq}")
    v = VARIANTS[variant]
    rp = subprocess.run(["rospack", "find", "fast_lio"], capture_output=True, text=True, check=True)
    if rp.stdout.strip() != v["expected_pkg"]:
        raise RuntimeError(f"rospack mismatch: {rp.stdout.strip()} != {v['expected_pkg']}")
    sha = hashlib.sha256(v["expected_bin"].read_bytes()).hexdigest()
    if sha != v["expected_sha"]:
        raise RuntimeError(f"binary sha256 mismatch: {sha} != {v['expected_sha']}")

    out_dir.mkdir(parents=True, exist_ok=True)
    child_log = out_dir / "runner_child.log"
    cmd = [
        "python3", "/project/scripts/odyssey/run_odyssey_ros.py",
        "--algo", "fastlio2",
        "--seq", seq,
        "--imu", "m300",
        "--data-dir", str(DATA_DIR),
        "--port", str(port),
        "--rate", str(rate),
        "--out", str(out_dir),
        "--config", str(CFG_PATH),
        "--launch", "/project/configs/odyssey/fastlio2_odyssey.launch",
        "--player", "/project/scripts/odyssey/odyssey_player.py",
    ]
    with open(child_log, "w") as lf:
        rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode
    sys.exit(rc)


def execute_one_attempt(job, attempt: int, slot_max: int, rate: float):
    job_id, seq, variant, rep, port = job
    out_dir = OUT_ROOT / seq / variant / f"rep{rep}"
    slot_log = BATCH_LOG_DIR / f"{job_id}_attempt{attempt}.slot.log"
    ws = VARIANTS[variant]["ws"]

    inner = (
        f"source /opt/ros/noetic/setup.bash && "
        f"source {ws}/devel/setup.bash && "
        f"python3 /project/scripts/c0fix/run_c0fix_batch.py --single "
        f"--variant {variant} --seq {seq} --port {port} --out {out_dir} --rate {rate}"
    )
    env = os.environ.copy()
    env["SLOT_MAX"] = str(slot_max)
    env["OMP_NUM_THREADS"] = "4"

    t0 = time.monotonic()
    print(f"[START] {job_id} attempt={attempt} ws={ws} port={port}", flush=True)
    with open(slot_log, "w") as lf:
        p = subprocess.run(
            ["/project/scripts/common/slot.sh", "bash", "-lc", inner],
            stdout=lf, stderr=subprocess.STDOUT, env=env,
        )
    wall_s = round(time.monotonic() - t0, 1)

    if p.returncode != 0:
        rec = {
            "job_id": job_id, "seq": seq, "variant": variant, "rep": rep,
            "attempt": attempt, "out_dir": str(out_dir), "rc": p.returncode,
            "wall_s": wall_s, "healthy": False, "reasons": [f"rc={p.returncode}"],
        }
        print(f"[DONE] {job_id} attempt={attempt} healthy=False rc={p.returncode} wall={wall_s}s", flush=True)
        return rec

    py_env = os.environ.copy()
    py_env["OMP_NUM_THREADS"] = "4"
    eval_rc = subprocess.run([
        "python3", "/project/scripts/odyssey/eval_odyssey.py",
        "--seq-dir", str(DATA_DIR / seq),
        "--run-dir", str(out_dir),
        "--algo", "fastlio2",
        "--gt-cal", "odyssey",
    ], env=py_env, stdout=subprocess.DEVNULL).returncode

    off_rc = subprocess.run([
        "python3", "/project/scripts/step1/metrics_step1.py",
        "--seq", seq,
        "--run-dir", str(out_dir),
        "--gt-cal", "odyssey",
    ], env=py_env, stdout=subprocess.DEVNULL).returncode

    ev = json.loads((out_dir / "eval.json").read_text()) if (out_dir / "eval.json").exists() else {}
    off = json.loads((out_dir / "official_metrics.json").read_text()) if (out_dir / "official_metrics.json").exists() else {}
    meta = json.loads((out_dir / "run_meta.json").read_text()) if (out_dir / "run_meta.json").exists() else {}

    eff = parse_eff_rate(out_dir / "player.log")
    cov = ev.get("coverage_pct")
    lb = count_loop_back(out_dir / "fastlio2.log")
    states_ok = (out_dir / "states.csv").exists() and (out_dir / "states.csv").stat().st_size > 1000
    eval_ok = eval_rc == 0 and "yaw4dof_z_rmse_m" in ev and math.isfinite(float(ev["yaw4dof_z_rmse_m"]))
    off_ok = off_rc == 0 and "rpe_100m_m" in off and math.isfinite(float(off["rpe_100m_m"]))

    reasons = []
    if eff is None or eff < 1.45:
        reasons.append(f"eff_rate={eff}<1.45")
    if cov is None or float(cov) < 99.5:
        reasons.append(f"cov={cov}<99.5")
    if not states_ok:
        reasons.append("missing_states_csv")
    if not eval_ok:
        reasons.append(f"eval_rc={eval_rc}")
    if not off_ok:
        reasons.append(f"off_rc={off_rc}")
    if lb > 0:
        reasons.append(f"loop_back={lb}")

    healthy = len(reasons) == 0
    rec = {
        "job_id": job_id, "seq": seq, "variant": variant, "rep": rep,
        "attempt": attempt, "out_dir": str(out_dir), "rc": p.returncode,
        "wall_s": wall_s, "eff_rate": eff, "coverage_pct": cov,
        "states_csv_ok": states_ok, "loop_back": lb,
        "z_rmse_m": ev.get("yaw4dof_z_rmse_m"),
        "xy_rmse_m": ev.get("yaw4dof_xy_rmse_m"),
        "rpe_100m_m": off.get("rpe_100m_m"),
        "tilt_drift_deg": off.get("tilt_drift_deg"),
        "healthy": healthy, "reasons": reasons,
    }
    print(
        f"[DONE] {job_id} attempt={attempt} healthy={healthy} wall={wall_s}s eff={eff}x cov={cov}% "
        f"Z={rec['z_rmse_m']} XY={rec['xy_rmse_m']} RPE={rec['rpe_100m_m']} tilt={rec['tilt_drift_deg']} reasons={reasons}",
        flush=True,
    )
    return rec


def execute_with_retry(job, slot_max: int, rate: float):
    job_id, seq, variant, rep, port = job
    out_dir = OUT_ROOT / seq / variant / f"rep{rep}"
    attempts = []
    for attempt in (1, 2):
        rec = execute_one_attempt(job, attempt, slot_max, rate)
        attempts.append(rec)
        if rec["healthy"]:
            rec["attempts"] = attempts
            return rec
        if attempt == 1 and out_dir.exists():
            archived = out_dir.parent / f"rep{rep}_failed_attempt1"
            out_dir.rename(archived)
            rec["archived_to"] = str(archived)
    final_rec = attempts[-1]
    final_rec["attempts"] = attempts
    return final_rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--single", action="store_true")
    ap.add_argument("--variant", type=str)
    ap.add_argument("--seq", type=str)
    ap.add_argument("--port", type=int)
    ap.add_argument("--out", type=str)
    ap.add_argument("--rate", type=float, default=1.5)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--slot-max", type=int, default=4)
    args = ap.parse_args()

    if args.single:
        run_single(args.variant, args.seq, args.port, pathlib.Path(args.out), args.rate)
        return

    BATCH_LOG_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(execute_with_retry, job, args.slot_max, args.rate) for job in MATRIX]
        for fut in futs:
            results.append(fut.result())

    summary = {
        "finished_utc": datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
        "total_wall_s": round(time.monotonic() - t0, 1),
        "config": str(CFG_PATH),
        "variants": {k: {"ws": v["ws"], "sha256": v["expected_sha"]} for k, v in VARIANTS.items()},
        "runs": results,
    }
    (OUT_ROOT / "batch_summary.json").write_text(json.dumps(summary, indent=2))
    n_ok = sum(1 for r in results if r["healthy"])
    print(f"=== BATCH DONE: {n_ok}/{len(results)} healthy in {summary['total_wall_s']}s ===", flush=True)
    if n_ok != len(results):
        sys.exit(1)


if __name__ == "__main__":
    main()
