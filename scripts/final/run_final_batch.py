#!/usr/bin/env python3
"""VAG-final one-shot test-set interleaved batch runner (HT2 + Boreas-RT tunnel).

Host: 9950x (container lio-lab, /project).
Adapted from /project/scripts/vs4/run_vs4_batch.py (not overwritten).
- Interleaved order: HT2_C0, HT2_VAG, Boreas_C0, Boreas_VAG x 3 reps = 12 runs.
- All runs use frozen /project/ws_final binary (same binary for C0 and VAG-final).
- Dispatches all runs via SLOT_MAX=4 /project/scripts/common/slot.sh at rate 1.5x.
- Eligibility gates: rc==0, eff_rate >= 1.45x, coverage >= 99.5%.
- Failed eligibility gate runs are archived and retried once, recorded honestly.
- Never invokes kill/pkill/killall or rm -r/rm -f.
"""
import argparse
import concurrent.futures
import csv
import datetime
import hashlib
import json
import os
import pathlib
import re
import subprocess
import sys
import threading
import time

REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/final"
CFG_ROOT = REPO / "configs/final"
BATCH_LOG_DIR = OUT_ROOT / "_batch_logs"

EXPECTED_WS_PKG = "/project/ws_final/src/FAST_LIO"
EXPECTED_BIN = pathlib.Path("/project/ws_final/devel/lib/fast_lio/fastlio_mapping")
EXPECTED_BIN_SHA = "b3f8126909710267cb6acae5810755597687914163371794be8ebc6f07358b35"

ODYSSEY_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
BOREAS_VIEW_DIR = pathlib.Path("/mnt/sata/datasets/boreas-rt-view")

# Strict interleaved order: rep 1, rep 2, rep 3.
# (job_id, seq_short, seq_name, data_dir, cfg_label, cfg_file, rep, vag_enabled, port)
MATRIX = [
    ("HT2_C0_rep1",       "HT2",           "HighwayTunnel2",          ODYSSEY_DIR,     "C0",        "c0.yaml",               1, False, 12601),
    ("HT2_VAG_rep1",      "HT2",           "HighwayTunnel2",          ODYSSEY_DIR,     "VAG_final", "vag_final.yaml",        1, True,  12602),
    ("Boreas_C0_rep1",    "Boreas_tunnel", "boreas-2024-12-04-14-28", BOREAS_VIEW_DIR, "C0",        "c0_boreas.yaml",        1, False, 12603),
    ("Boreas_VAG_rep1",   "Boreas_tunnel", "boreas-2024-12-04-14-28", BOREAS_VIEW_DIR, "VAG_final", "vag_final_boreas.yaml", 1, True,  12604),
    ("HT2_C0_rep2",       "HT2",           "HighwayTunnel2",          ODYSSEY_DIR,     "C0",        "c0.yaml",               2, False, 12605),
    ("HT2_VAG_rep2",      "HT2",           "HighwayTunnel2",          ODYSSEY_DIR,     "VAG_final", "vag_final.yaml",        2, True,  12606),
    ("Boreas_C0_rep2",    "Boreas_tunnel", "boreas-2024-12-04-14-28", BOREAS_VIEW_DIR, "C0",        "c0_boreas.yaml",        2, False, 12607),
    ("Boreas_VAG_rep2",   "Boreas_tunnel", "boreas-2024-12-04-14-28", BOREAS_VIEW_DIR, "VAG_final", "vag_final_boreas.yaml", 2, True,  12608),
    ("HT2_C0_rep3",       "HT2",           "HighwayTunnel2",          ODYSSEY_DIR,     "C0",        "c0.yaml",               3, False, 12609),
    ("HT2_VAG_rep3",      "HT2",           "HighwayTunnel2",          ODYSSEY_DIR,     "VAG_final", "vag_final.yaml",        3, True,  12610),
    ("Boreas_C0_rep3",    "Boreas_tunnel", "boreas-2024-12-04-14-28", BOREAS_VIEW_DIR, "C0",        "c0_boreas.yaml",        3, False, 12611),
    ("Boreas_VAG_rep3",   "Boreas_tunnel", "boreas-2024-12-04-14-28", BOREAS_VIEW_DIR, "VAG_final", "vag_final_boreas.yaml", 3, True,  12612),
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


def find_leftover_procs(tag_path: pathlib.Path):
    tag = str(tag_path.resolve())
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
            if "run_final_batch.py" in cmd:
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


def compute_coverage_pct(out_dir: pathlib.Path, data_dir: pathlib.Path, seq_name: str):
    tum = out_dir / "trajectory.tum"
    ts_file = data_dir / seq_name / "metadata/lidar_timestamps.txt"
    if not tum.exists() or not ts_file.exists():
        return None, 0, 0
    n_tum = sum(1 for ln in tum.read_text().splitlines() if ln.strip() and not ln.startswith("#"))
    n_gt = sum(1 for ln in ts_file.read_text().splitlines() if ln.strip())
    if n_gt == 0:
        return None, n_tum, n_gt
    return round(100.0 * n_tum / n_gt, 3), n_tum, n_gt


def run_single(seq_name: str, data_dir: pathlib.Path, port: int, out_dir: pathlib.Path, cfg_path: pathlib.Path, rate: float):
    rp = subprocess.run(["rospack", "find", "fast_lio"], capture_output=True, text=True, check=True)
    pkg_path = rp.stdout.strip()
    if pkg_path != EXPECTED_WS_PKG:
        raise RuntimeError(f"rospack find fast_lio mismatch: got {pkg_path}, expected {EXPECTED_WS_PKG}")
    actual_sha = hashlib.sha256(EXPECTED_BIN.read_bytes()).hexdigest()
    if actual_sha != EXPECTED_BIN_SHA:
        raise RuntimeError(f"fastlio_mapping sha256 mismatch: got {actual_sha}, expected {EXPECTED_BIN_SHA}")

    out_dir.mkdir(parents=True, exist_ok=True)
    res_csv = out_dir / "resource.csv"
    child_log = out_dir / "runner_child.log"

    cmd = [
        "python3", "/project/scripts/odyssey/run_odyssey_ros.py",
        "--algo", "fastlio2",
        "--seq", seq_name,
        "--imu", "m300",
        "--port", str(port),
        "--rate", str(rate),
        "--data-dir", str(data_dir),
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


def execute_one_attempt(job, attempt: int, slot_max: int, slot_max_procs: int, rate: float):
    job_id, seq_short, seq_name, data_dir, cfg_label, cfg_file, rep, vag_enabled, port = job
    out_dir = OUT_ROOT / seq_short / cfg_label / f"rep{rep}"
    cfg_path = CFG_ROOT / cfg_file
    slot_log = BATCH_LOG_DIR / f"{job_id}_attempt{attempt}.slot.log"

    inner = (
        f"source /opt/ros/noetic/setup.bash && "
        f"source /project/ws_final/devel/setup.bash && "
        f"python3 /project/scripts/final/run_final_batch.py --single "
        f"--seq {seq_name} --data-dir {data_dir} --port {port} "
        f"--out {out_dir} --config {cfg_path} --rate {rate}"
    )
    env = os.environ.copy()
    env["SLOT_MAX"] = str(slot_max)
    env["SLOT_MAX_PROCS"] = str(slot_max_procs)
    env["OMP_NUM_THREADS"] = "4"

    t0 = time.monotonic()
    print(f"[START] {job_id} attempt={attempt} port={port} cfg={cfg_file} rate={rate}", flush=True)
    with open(slot_log, "w") as lf:
        p = subprocess.run(
            ["/project/scripts/common/slot.sh", "bash", "-lc", inner],
            stdout=lf, stderr=subprocess.STDOUT, env=env,
        )
    wall_s = round(time.monotonic() - t0, 1)
    time.sleep(1.0)

    eff_rate = parse_eff_rate(out_dir / "player.log")
    cov_pct, n_tum, n_gt = compute_coverage_pct(out_dir, data_dir, seq_name)
    vag_line = parse_vag_log_line(out_dir / "fastlio.log")
    loop_back = count_loop_back_warnings(out_dir / "fastlio.log")
    leftover = find_leftover_procs(out_dir)

    reasons = []
    if p.returncode != 0:
        reasons.append(f"rc={p.returncode}")
    if eff_rate is None or eff_rate < 1.45:
        reasons.append(f"eff_rate={eff_rate}<1.45")
    if cov_pct is None or cov_pct < 99.5:
        reasons.append(f"coverage={cov_pct}<99.5")
    if vag_enabled and vag_line is None:
        reasons.append("missing_[VAG]_Enabled")
    if (not vag_enabled) and vag_line is not None:
        reasons.append("unexpected_[VAG]_Enabled_in_C0")
    if leftover:
        reasons.append(f"leftover={len(leftover)}")

    healthy = len(reasons) == 0
    rec = {
        "job_id": job_id,
        "attempt": attempt,
        "seq_short": seq_short,
        "seq_name": seq_name,
        "cfg_label": cfg_label,
        "cfg_file": cfg_file,
        "rep": rep,
        "port": port,
        "out_dir": str(out_dir),
        "rc": p.returncode,
        "wall_s": wall_s,
        "eff_rate": eff_rate,
        "coverage_pct": cov_pct,
        "n_tum": n_tum,
        "n_gt": n_gt,
        "vag_log": vag_line,
        "loop_back_warnings": loop_back,
        "leftover_procs": leftover,
        "healthy": healthy,
        "fail_reasons": reasons,
    }
    print(
        f"[DONE] {job_id} attempt={attempt} healthy={healthy} rc={p.returncode} "
        f"wall={wall_s}s eff={eff_rate}x cov={cov_pct}% reasons={reasons}",
        flush=True,
    )
    return rec


def execute_job_with_retry(job, slot_max: int, slot_max_procs: int, rate: float):
    job_id, seq_short, seq_name, data_dir, cfg_label, cfg_file, rep, vag_enabled, port = job
    out_dir = OUT_ROOT / seq_short / cfg_label / f"rep{rep}"
    attempts = []
    for attempt in (1, 2):
        rec = execute_one_attempt(job, attempt, slot_max, slot_max_procs, rate)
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


def run_batch(max_parallel: int, slot_max: int, slot_max_procs: int, rate: float):
    BATCH_LOG_DIR.mkdir(parents=True, exist_ok=True)
    ts_tag = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    load_csv = BATCH_LOG_DIR / f"load_{ts_tag}.csv"
    load_samples = []
    stop_evt = threading.Event()

    def monitor():
        with open(load_csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["timestamp_iso", "load1", "load5", "load15", "mem_avail_mib"])
            while not stop_evt.is_set():
                l1, l5, l15 = read_loadavg()
                mem = read_mem_avail_mib()
                load_samples.append((l1, l5, l15, mem))
                w.writerow([
                    datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
                    f"{l1:.2f}", f"{l5:.2f}", f"{l15:.2f}", f"{mem:.1f}",
                ])
                f.flush()
                stop_evt.wait(10.0)

    t_mon = threading.Thread(target=monitor, daemon=True)
    t_mon.start()
    t_start = time.monotonic()
    results = []
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_parallel) as ex:
            futs = []
            for j in MATRIX:
                futs.append(ex.submit(execute_job_with_retry, j, slot_max, slot_max_procs, rate))
                time.sleep(0.5)
            for fut in concurrent.futures.as_completed(futs):
                results.append(fut.result())
    finally:
        stop_evt.set()
        t_mon.join(timeout=6.0)

    batch_wall_s = round(time.monotonic() - t_start, 1)
    post_procs = find_leftover_procs(OUT_ROOT)
    order = {j[0]: i for i, j in enumerate(MATRIX)}
    results.sort(key=lambda r: order.get(r["job_id"], 999))

    n_healthy = sum(1 for r in results if r.get("healthy"))
    n_failed = len(results) - n_healthy

    summary = {
        "host": "9950x",
        "batch_wall_s": batch_wall_s,
        "slot_max": slot_max,
        "slot_max_procs": slot_max_procs,
        "rate": rate,
        "binary_sha256": EXPECTED_BIN_SHA,
        "n_jobs": len(MATRIX),
        "n_healthy": n_healthy,
        "n_failed": n_failed,
        "load_csv": str(load_csv),
        "load1_peak": max((s[0] for s in load_samples), default=None),
        "mem_avail_min_mib": min((s[3] for s in load_samples), default=None),
        "post_leftover_procs": post_procs,
        "results": results,
    }
    summary_path = BATCH_LOG_DIR / f"final_batch_health_{ts_tag}.json"
    summary_path.write_text(json.dumps(summary, indent=2))
    (BATCH_LOG_DIR / "latest_health.json").write_text(json.dumps(summary, indent=2))
    print(
        f"[BATCH END] wall={batch_wall_s}s healthy={n_healthy}/{len(MATRIX)} "
        f"load1_peak={summary[load1_peak]} mem_min={summary[mem_avail_min_mib]}MiB "
        f"post_leftover={len(post_procs)} summary={summary_path}",
        flush=True,
    )
    if n_failed > 0 or post_procs:
        sys.exit(1)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--single", action="store_true")
    p.add_argument("--seq", type=str)
    p.add_argument("--data-dir", type=pathlib.Path)
    p.add_argument("--port", type=int)
    p.add_argument("--out", type=pathlib.Path)
    p.add_argument("--config", type=pathlib.Path)
    p.add_argument("--rate", type=float, default=1.5)
    p.add_argument("--max-parallel", type=int, default=4)
    p.add_argument("--slot-max", type=int, default=4)
    p.add_argument("--slot-max-procs", type=int, default=4)
    args = p.parse_args()

    if args.single:
        run_single(args.seq, args.data_dir, args.port, args.out, args.config, args.rate)
    else:
        run_batch(args.max_parallel, args.slot_max, args.slot_max_procs, args.rate)


if __name__ == "__main__":
    main()
