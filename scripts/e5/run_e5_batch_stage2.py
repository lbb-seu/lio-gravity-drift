#!/usr/bin/env python3
"""E5 experiment matrix batch runner and health checker (ws_e5).

Copied from /project/scripts/e3/run_e3_batch.py with:
- WS -> /project/ws_e5 (`rospack find fast_lio` == /project/ws_e5/src/FAST_LIO)
- Output -> /project/outputs/e5/<cfg>/<seq>/rep<k>/
- Optional gauge node startup (zero / oracle_gt / observer_e4)
- Keeps all E3 health checks, slot.sh, P<=4, port isolation, plus insert_log.csv check.
- Never invokes kill/pkill/killall; reports any residual PIDs and stops.
"""
import argparse
import concurrent.futures
import copy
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
import yaml

ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}
REPO = pathlib.Path("/project")
WT_E5 = REPO / "wt_e5"
OUT_ROOT = REPO / "outputs/e5"
DEFAULT_MATRIX = WT_E5 / "configs/e5/matrix_e5_stage2.json"
WS_E5_PKG = "/project/ws_e5/src/FAST_LIO"
MAX_P_CAP = 4


def deep_merge(base: dict, overrides: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (overrides or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def parse_age_hist(hist_str: str) -> dict:
    res = {}
    s = (hist_str or "").strip()
    if not s:
        return res
    for tok in s.split(";"):
        tok = tok.strip()
        if not tok:
            continue
        parts = tok.split(":")
        if len(parts) != 2:
            raise ValueError(f"Malformed age_hist token: {tok!r}")
        age = int(parts[0])
        cnt = int(parts[1])
        if age < 0 or age > 2000 or cnt < 0:
            raise ValueError(f"Out-of-range age_hist token: {tok!r}")
        res[age] = res.get(age, 0) + cnt
    return res


def summarize_age_hist(hist_dict: dict) -> dict:
    total = sum(hist_dict.values())
    if total == 0:
        return {"total": 0, "mean": 0.0, "median": 0.0, "p90": 0.0, "max": 0}
    mean = sum(a * c for a, c in hist_dict.items()) / total
    items = sorted(hist_dict.items())
    cum = 0
    median = items[-1][0]
    p90 = items[-1][0]
    got_med = False
    for a, c in items:
        cum += c
        if not got_med and cum >= 0.5 * total:
            median = a
            got_med = True
        if cum >= 0.9 * total:
            p90 = a
            break
    return {
        "total": total,
        "mean": round(mean, 2),
        "median": median,
        "p90": p90,
        "max": items[-1][0],
    }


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
            if "run_e5_batch" in cmd:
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
            if (comm in targets or "odyssey_player.py" in cmd or "run_e5_ros.py" in cmd
                    or "run_odyssey_ros.py" in cmd or "oracle_gt_node.py" in cmd):
                found.append({"pid": pid, "comm": comm, "cmd": cmd[:160]})
        except Exception:
            continue
    return found


def parse_eff_rate(player_log: pathlib.Path):
    if not player_log.exists():
        return None
    rates = re.findall(r"eff_rate=([0-9.]+)x", player_log.read_text(errors="ignore"))
    return float(rates[-1]) if rates else None


def parse_tagged_params_line(fastlio_log: pathlib.Path, tag: str):
    if not fastlio_log.exists():
        return None, {}
    for line in fastlio_log.read_text(errors="ignore").splitlines():
        if tag in line:
            line = re.sub(r"\x1b\[[0-9;]*m", "", line)
            kv = {}
            after = line.split(tag, 1)[1].strip()
            for tok in after.split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    kv[k] = v
            return line.strip(), kv
    return None, {}


def check_map_stats_csv(ms_csv: pathlib.Path):
    if not ms_csv.exists():
        return {"exists": False, "rows": 0, "all_finite": False}
    rows = 0
    all_finite = True
    total_age = {}
    leffs = []
    n_matches = []
    with open(ms_csv, "r", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows += 1
            t = float(row["lidar_end_time"])
            leff = float(row["L_eff_rms"])
            nm = int(row["n_match"])
            if not (math.isfinite(t) and math.isfinite(leff)):
                all_finite = False
            leffs.append(leff)
            n_matches.append(nm)
            h = parse_age_hist(row.get("age_hist", ""))
            for a, c in h.items():
                total_age[a] = total_age.get(a, 0) + c
    return {
        "exists": True,
        "rows": rows,
        "all_finite": all_finite and rows > 0,
        "L_eff_rms_mean": round(sum(leffs) / len(leffs), 3) if leffs else None,
        "n_match_mean": round(sum(n_matches) / len(n_matches), 1) if n_matches else None,
        "age_summary": summarize_age_hist(total_age),
    }


def check_insert_log_csv(ins_csv: pathlib.Path):
    if not ins_csv.exists():
        return {"exists": False, "rows": 0, "all_finite": True}
    rows = 0
    all_finite = True
    max_abs_delta = 0.0
    valid_cnt = 0
    tr_cnt = 0
    sources = {}
    num_cols = ("lidar_end_time", "msg_stamp", "lag", "theta_x", "theta_y",
                "delta_x", "delta_y", "K_xx", "K_xy", "K_yy", "eta", "ds", "R_eff")
    with open(ins_csv, "r", newline="") as f:
        for row in csv.DictReader(f):
            rows += 1
            for c in num_cols:
                v = float(row[c])
                if not math.isfinite(v):
                    all_finite = False
            dx = abs(float(row["delta_x"]))
            dy = abs(float(row["delta_y"]))
            max_abs_delta = max(max_abs_delta, dx, dy)
            valid_cnt += int(row["valid"])
            tr_cnt += int(row["tr_clipped"])
            src = row["source"]
            sources[src] = sources.get(src, 0) + 1
    return {
        "exists": True,
        "rows": rows,
        "all_finite": all_finite and rows > 0,
        "max_abs_delta": max_abs_delta,
        "valid_rows": valid_cnt,
        "tr_clipped_rows": tr_cnt,
        "sources": sources,
    }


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


def run_single(seq: str, port: int, out_dir: pathlib.Path, cfg_path: pathlib.Path,
               rate: float, gauge_mode: str, gauge_topic: str):
    if seq not in ALLOWED_SEQS:
        raise ValueError(f"Disallowed sequence: {seq}")
    rp = subprocess.run(["rospack", "find", "fast_lio"], capture_output=True, text=True, check=True)
    pkg_path = rp.stdout.strip()
    if pkg_path != WS_E5_PKG:
        raise RuntimeError(f"rospack find fast_lio != {WS_E5_PKG}: got {pkg_path}")

    out_dir.mkdir(parents=True, exist_ok=True)
    res_csv = out_dir / "resource.csv"
    child_log = out_dir / "runner_child.log"

    cmd = [
        "python3", str(WT_E5 / "scripts/e5/run_e5_ros_stage2.py"),
        "--algo", "fastlio2",
        "--seq", seq,
        "--imu", "m300",
        "--port", str(port),
        "--rate", str(rate),
        "--out", str(out_dir),
        "--config", str(cfg_path),
        "--launch", "/project/configs/odyssey/fastlio2_odyssey.launch",
        "--player", "/project/scripts/odyssey/odyssey_player.py",
        "--gauge-mode", gauge_mode,
        "--gauge-topic", gauge_topic,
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


def execute_job(job: dict, slot_max: int, slot_max_procs: int, rate: float):
    cfg_name = job["cfg"]
    seq = job["seq"]
    rep = job["rep"]
    port = job["port"]
    out_dir = job["out_dir"]
    base_yaml_path = pathlib.Path(job["base_yaml"])
    overrides = job["overrides"]
    gauge_mode = job.get("gauge_mode") or "none"

    out_dir.mkdir(parents=True, exist_ok=True)
    base_data = yaml.safe_load(base_yaml_path.read_text())
    merged = deep_merge(base_data, overrides)
    merged.setdefault("mapping", {})
    merged["mapping"]["map_stats_file"] = str(out_dir / "map_stats.csv")
    gauge_cfg = merged.get("gauge") or {}
    gauge_topic = str(gauge_cfg.get("topic", "/gauge/tilt_err"))
    if gauge_cfg.get("enable", False):
        merged.setdefault("gauge", {})
        merged["gauge"]["insert_log"] = str(out_dir / "insert_log.csv")
    pcd_cfg = merged.get("pcd_save") or {}
    if pcd_cfg.get("pcd_save_en", False):
        merged.setdefault("pcd_save", {})
        merged["pcd_save"]["file_path"] = str(out_dir / "map.pcd")
    resolved_yaml = out_dir / "config_resolved.yaml"
    resolved_yaml.write_text(yaml.safe_dump(merged, sort_keys=False))

    env = os.environ.copy()
    env["SLOT_MAX"] = str(slot_max)
    env["SLOT_MAX_PROCS"] = str(slot_max_procs)
    inner = (
        f"source /opt/ros/noetic/setup.bash && source /project/ws_e5/devel/setup.bash && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{WS_E5_PKG}\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 {WT_E5}/scripts/e5/run_e5_batch_stage2.py --single "
        f"--seq {seq} --port {port} --out {out_dir} --config {resolved_yaml} "
        f"--rate {rate} --gauge-mode {gauge_mode} --gauge-topic {gauge_topic}"
    )
    cmd = ["/project/scripts/common/slot.sh", "bash", "-lc", inner]
    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    wall_s = time.monotonic() - t0
    return run_eval_and_health(cfg_name, seq, rep, out_dir, wall_s, p.returncode)


def run_eval_and_health(cfg_name: str, seq: str, rep: int, out_dir: pathlib.Path, wall_s: float, rc: int):
    leftover = find_leftover_procs(out_dir)
    if rc != 0:
        return {
            "cfg": cfg_name, "seq": seq, "rep": rep, "out_dir": str(out_dir),
            "rc": rc, "wall_s": round(wall_s, 1), "leftover": leftover,
        }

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
    eff = parse_eff_rate(out_dir / "player.log")
    params_line, params_kv = parse_tagged_params_line(out_dir / "fastlio2.log", "[FASTLIO_PARAMS]")
    gauge_line, gauge_kv = parse_tagged_params_line(out_dir / "fastlio2.log", "[GAUGE_PARAMS]")
    ms_info = check_map_stats_csv(out_dir / "map_stats.csv")
    ins_info = check_insert_log_csv(out_dir / "insert_log.csv")
    res_stats = parse_resource_stats(out_dir / "resource.csv")

    return {
        "cfg": cfg_name,
        "seq": seq,
        "rep": rep,
        "out_dir": str(out_dir),
        "rc": rc,
        "wall_s": round(wall_s, 1),
        "eff_rate": eff,
        "coverage_pct": ev["coverage_pct"],
        "n_assoc": ev["n_assoc"],
        "n_gt": ev["n_gt"],
        "states_csv_exists": (out_dir / "states.csv").exists(),
        "eval_json_exists": (out_dir / "eval.json").exists(),
        "map_pcd_exists": (out_dir / "map.pcd").exists(),
        "map_pcd_bytes": (out_dir / "map.pcd").stat().st_size if (out_dir / "map.pcd").exists() else 0,
        "all_finite": bool(meta["all_finite"]) and ms_info["all_finite"] and ins_info["all_finite"],
        "echoed_params_line": params_line,
        "echoed_params": params_kv,
        "echoed_gauge_line": gauge_line,
        "echoed_gauge": gauge_kv,
        "map_stats": ms_info,
        "insert_log": ins_info,
        "resource": res_stats,
        "leftover": leftover,
    }


def run_matrix(matrix_path: pathlib.Path, cfg_filter, seq_filter, reps_override,
               max_parallel: int, rate_override, out_root: pathlib.Path):
    if max_parallel > MAX_P_CAP:
        raise ValueError(f"max_parallel={max_parallel} exceeds cap P={MAX_P_CAP}")

    spec = json.loads(matrix_path.read_text())
    default_base = spec.get("base_yaml", "/project/configs/odyssey/fastlio2_odyssey.yaml")
    rate = rate_override if rate_override is not None else float(spec.get("rate", 1.5))
    base_port = int(spec.get("base_port", 11900))

    pre_procs = find_global_lio_procs()
    if pre_procs:
        print(f"[INFO] Concurrent LIO processes active before batch: {len(pre_procs)}", flush=True)

    jobs = []
    port = base_port
    for cfg_name, cfg_spec in spec["configs"].items():
        if cfg_filter and cfg_name not in cfg_filter:
            continue
        seqs = cfg_spec["seqs"]
        reps = reps_override if reps_override is not None else int(cfg_spec.get("reps", 1))
        base_yaml = cfg_spec.get("base_yaml", default_base)
        overrides = cfg_spec.get("overrides", {})
        gauge_mode = cfg_spec.get("gauge_mode", "none") or "none"
        for seq in seqs:
            if seq not in ALLOWED_SEQS:
                raise ValueError(f"Disallowed sequence in matrix: {seq}")
            if seq_filter and seq not in seq_filter:
                continue
            for r in range(1, reps + 1):
                jobs.append({
                    "cfg": cfg_name,
                    "seq": seq,
                    "rep": r,
                    "port": port,
                    "base_yaml": base_yaml,
                    "overrides": overrides,
                    "gauge_mode": gauge_mode,
                    "out_dir": out_root / cfg_name / seq / f"rep{r}",
                })
                port += 1

    if not jobs:
        raise ValueError("No jobs selected")

    log_dir = out_root / "_batch_logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    ts_tag = datetime.datetime.utcnow().strftime("%Y%m%d_%H%M%S")
    stop_evt = threading.Event()
    load_samples = []

    def load_monitor():
        with open(log_dir / f"loadavg_{ts_tag}.csv", "w", newline="") as f:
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

    slot_max = min(max_parallel, MAX_P_CAP)
    slot_max_procs = slot_max + 2
    print(f"[E5 BATCH START] n_jobs={len(jobs)} P={max_parallel} SLOT_MAX={slot_max} rate={rate}", flush=True)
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
    order = {(j["cfg"], j["seq"], j["rep"]): i for i, j in enumerate(jobs)}
    results.sort(key=lambda r: order.get((r["cfg"], r["seq"], r["rep"]), 999))

    summary = {
        "matrix": str(matrix_path),
        "max_parallel": max_parallel,
        "slot_max": slot_max,
        "rate": rate,
        "batch_wall_s": batch_wall_s,
        "machine_load1_peak": round(max(s[0] for s in load_samples), 2) if load_samples else None,
        "machine_mem_avail_min_mib": round(min(s[3] for s in load_samples), 1) if load_samples else None,
        "post_residual_procs": post_procs,
        "results": results,
    }
    out_json = log_dir / f"health_{ts_tag}.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[E5 BATCH DONE] wall={batch_wall_s}s health={out_json} post_residual={len(post_procs)}", flush=True)
    if post_procs:
        print(f"[INFO] Concurrent LIO processes active after batch: {len(post_procs)}", flush=True)


def main():
    p = argparse.ArgumentParser(description="E5 batch runner (ws_e5)")
    p.add_argument("--single", action="store_true")
    p.add_argument("--seq", type=str)
    p.add_argument("--port", type=int)
    p.add_argument("--out", type=pathlib.Path)
    p.add_argument("--config", type=pathlib.Path)
    p.add_argument("--rate", type=float, default=None)
    p.add_argument("--gauge-mode", type=str, default="none")
    p.add_argument("--gauge-topic", type=str, default="/gauge/tilt_err")
    p.add_argument("--matrix", type=pathlib.Path, default=DEFAULT_MATRIX)
    p.add_argument("--configs", nargs="*", default=None)
    p.add_argument("--seqs", nargs="*", default=None)
    p.add_argument("--reps", type=int, default=None)
    p.add_argument("--max-parallel", type=int, default=MAX_P_CAP)
    p.add_argument("--out-root", type=pathlib.Path, default=OUT_ROOT)
    args = p.parse_args()

    if args.single:
        run_single(args.seq, args.port, args.out, args.config,
                   args.rate if args.rate is not None else 1.5,
                   args.gauge_mode, args.gauge_topic)
    else:
        run_matrix(args.matrix, args.configs, args.seqs, args.reps,
                   args.max_parallel, args.rate, args.out_root)


if __name__ == "__main__":
    main()
