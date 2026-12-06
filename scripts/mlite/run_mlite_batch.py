#!/usr/bin/env python3
"""M-lite experiment matrix batch runner & ROS orchestrator (9950x / lio-lab).

Referenced from /project/wt_e5/scripts/e5/run_e5_ros.py and run_e5_batch_concurrent.py.
Features:
- Matrix-driven execution (default: /project/wt_mlite/configs/mlite/matrix_mlite.json)
- Dispatches every LIO run through /project/scripts/common/slot.sh with SLOT_MAX<=4
- Per-run isolated ROS_MASTER_URI (unique TCP port), ROS_LOG_DIR, and process groups
- Supports gauge modes: none (LV/C0), observer_mlite (ML_*), oracle_gt / zero (dryrun)
- Records states.csv, trajectory.tum, insert_log.csv, obs_log.csv, and run_meta.json
  (parameters, worktree git hash, fastlio_mapping binary sha256)
- Evaluates with --gt-cal odyssey (eval_odyssey.py + metrics_step1.py)
- Cleans up only child process groups spawned by this run and verifies port/process cleanup
"""
from __future__ import annotations

import argparse
import concurrent.futures
import copy
import csv
import datetime
import hashlib
import json
import math
import os
import pathlib
import re
import signal
import socket
import subprocess
import sys
import threading
import time
import xmlrpc.client
import yaml

ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}
REPO = pathlib.Path("/project")
WT_MLITE = REPO / "wt_mlite"
OUT_ROOT = REPO / "outputs/mlite"
DEFAULT_MATRIX = WT_MLITE / "configs/mlite/matrix_mlite.json"
DEFAULT_WS = pathlib.Path("/project/ws_mlite")
DEFAULT_LAUNCH = REPO / "configs/odyssey/fastlio2_odyssey.launch"
DEFAULT_PLAYER = REPO / "scripts/odyssey/odyssey_player.py"
DEFAULT_OBSERVER = WT_MLITE / "scripts/mlite/mlite_observer_node.py"
DEFAULT_ORACLE = REPO / "wt_e5/scripts/e5/oracle_gt_node.py"
DEFAULT_CAL_FILE = REPO / "experiments/e5-insertion-hook/prelock/CAL_APPEND.md"
MAX_P_CAP = 4


def deep_merge(base: dict, overrides: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (overrides or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def sha256_file(path: pathlib.Path) -> str | None:
    if not path.is_file():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get_worktree_git_hash(wt_dir: pathlib.Path) -> str:
    """Resolve git HEAD commit hash even inside lio-lab where worktree .git uses host paths."""
    try:
        p = subprocess.run(
            ["git", "-C", str(wt_dir), "rev-parse", "HEAD"],
            capture_output=True, text=True, timeout=5,
        )
        if p.returncode == 0 and p.stdout.strip():
            return p.stdout.strip()
    except Exception:
        pass

    # Fallback: manually parse .git pointer and map host repo path -> /project
    try:
        dot_git = wt_dir / ".git"
        if dot_git.is_file():
            txt = dot_git.read_text().strip()
            if txt.startswith("gitdir:"):
                raw_gd = txt.split(":", 1)[1].strip()
                if raw_gd.startswith("/home/lbb/container_home/lio-gravity-drift/"):
                    raw_gd = "/project/" + raw_gd.split("/home/lbb/container_home/lio-gravity-drift/", 1)[1]
                git_dir = pathlib.Path(raw_gd)
            else:
                return "unknown"
        elif dot_git.is_dir():
            git_dir = dot_git
        else:
            return "unknown"

        head_txt = (git_dir / "HEAD").read_text().strip()
        if not head_txt.startswith("ref:"):
            return head_txt
        ref_name = head_txt.split(":", 1)[1].strip()

        # Find common git dir (for worktrees, commondir points to main .git)
        common_dir = git_dir
        cd_file = git_dir / "commondir"
        if cd_file.is_file():
            common_dir = (git_dir / cd_file.read_text().strip()).resolve()

        ref_file = common_dir / ref_name
        if ref_file.is_file():
            return ref_file.read_text().strip()
        packed = common_dir / "packed-refs"
        if packed.is_file():
            for line in packed.read_text().splitlines():
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.split()
                if len(parts) >= 2 and parts[1] == ref_name:
                    return parts[0]
    except Exception:
        pass
    return "unknown"


def is_port_open(port: int, host: str = "127.0.0.1") -> bool:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.settimeout(0.2)
        return s.connect_ex((host, port)) == 0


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
            if "run_mlite_batch" in cmd:
                continue
            if tag in cmd:
                found.append({"pid": pid, "cmd": cmd[:180]})
                continue
            env = pathlib.Path(f"/proc/{d}/environ").read_bytes().decode(errors="ignore")
            if tag in env:
                found.append({"pid": pid, "cmd": cmd[:180]})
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
            if (comm in targets or "odyssey_player.py" in cmd
                    or "mlite_observer_node.py" in cmd or "oracle_gt_node.py" in cmd):
                found.append({"pid": pid, "comm": comm, "cmd": cmd[:180]})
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


def check_insert_log_csv(ins_csv: pathlib.Path):
    if not ins_csv.exists():
        return {"exists": False, "rows": 0, "all_finite": True}
    rows = 0
    all_finite = True
    max_abs_delta = 0.0
    valid_cnt = 0
    sources = {}
    cand_cols = ("lidar_end_time", "msg_stamp", "lag", "theta_x", "theta_y",
                 "delta_x", "delta_y", "K_xx", "K_xy", "K_yy", "eta", "ds", "R_eff")
    with open(ins_csv, "r", newline="") as f:
        reader = csv.DictReader(f)
        present_num = [c for c in cand_cols if reader.fieldnames and c in reader.fieldnames]
        for row in reader:
            rows += 1
            for c in present_num:
                if not math.isfinite(float(row[c])):
                    all_finite = False
            if "delta_x" in row and "delta_y" in row:
                max_abs_delta = max(max_abs_delta, abs(float(row["delta_x"])), abs(float(row["delta_y"])))
            if "valid" in row:
                valid_cnt += int(float(row["valid"]))
            if "source" in row:
                src = row["source"]
                sources[src] = sources.get(src, 0) + 1
    return {
        "exists": True,
        "rows": rows,
        "all_finite": all_finite and rows > 0,
        "max_abs_delta": max_abs_delta,
        "valid_rows": valid_cnt,
        "sources": sources,
    }


def check_obs_log_csv(obs_csv: pathlib.Path):
    if not obs_csv.exists():
        return {"exists": False, "rows": 0, "all_finite": True}
    rows = 0
    all_finite = True
    valid_cnt = 0
    sources = {}
    cand_cols = ("t", "stamp", "theta_x", "theta_y", "P_xx", "P_xy", "P_yy")
    with open(obs_csv, "r", newline="") as f:
        reader = csv.DictReader(f)
        present_num = [c for c in cand_cols if reader.fieldnames and c in reader.fieldnames]
        for row in reader:
            rows += 1
            for c in present_num:
                if not math.isfinite(float(row[c])):
                    all_finite = False
            if "valid" in row:
                valid_cnt += int(float(row["valid"]))
            if "source" in row:
                src = row["source"]
                sources[src] = sources.get(src, 0) + 1
    return {
        "exists": True,
        "rows": rows,
        "all_finite": all_finite and rows > 0,
        "valid_rows": valid_cnt,
        "sources": sources,
    }


def parse_resource_stats(res_csv: pathlib.Path):
    cpus, rsses, l1s = [], [], []
    if res_csv.exists():
        with open(res_csv, "r") as f:
            for row in csv.DictReader(f):
                if row.get("load1"):
                    l1s.append(float(row["load1"]))
                if row.get("cpu_pct"):
                    cpus.append(float(row["cpu_pct"]))
                if row.get("rss_mib"):
                    rsses.append(float(row["rss_mib"]))
    return {
        "n_samples_fastlio": len(cpus),
        "cpu_pct_peak": round(max(cpus), 1) if cpus else None,
        "cpu_pct_mean": round(sum(cpus) / len(cpus), 1) if cpus else None,
        "rss_mib_peak": round(max(rsses), 1) if rsses else None,
        "rss_mib_mean": round(sum(rsses) / len(rsses), 1) if rsses else None,
        "load1_peak": round(max(l1s), 2) if l1s else None,
    }


def run_single_ros(args):
    """Execute one isolated ROS run (called inside slot.sh with ROS workspace sourced)."""
    import rospy
    from nav_msgs.msg import Odometry

    if args.seq not in ALLOWED_SEQS:
        raise ValueError(f"Disallowed sequence: {args.seq}")

    ws_path = args.ws.resolve()
    expected_pkg = str(ws_path / "src/FAST_LIO")
    rp = subprocess.run(["rospack", "find", "fast_lio"], capture_output=True, text=True, check=True)
    pkg_path = rp.stdout.strip()
    if pkg_path != expected_pkg:
        raise RuntimeError(f"rospack find fast_lio != {expected_pkg}: got {pkg_path}")

    fastlio_bin = ws_path / "devel/lib/fast_lio/fastlio_mapping"
    fastlio_sha256 = sha256_file(fastlio_bin)
    code_git_hash = get_worktree_git_hash(WT_MLITE)

    if is_port_open(args.port):
        raise RuntimeError(f"ROS master port {args.port} is already in use")

    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    ros_log = out / "ros_log"
    ros_log.mkdir(parents=True, exist_ok=True)

    os.environ["ROS_MASTER_URI"] = f"http://127.0.0.1:{args.port}"
    os.environ["ROS_IP"] = "127.0.0.1"
    os.environ["ROS_LOG_DIR"] = str(ros_log)
    os.environ["FAST_COVARIANCE_LOG"] = str(out / "states.csv")
    os.environ.setdefault("OMP_NUM_THREADS", "4")

    observer_params = json.loads(args.observer_json) if args.observer_json else {}
    config_params = yaml.safe_load(args.config.read_text()) if args.config.exists() else {}

    processes = []
    handles = []

    def spawn(cmd, name, env=None):
        h = open(out / f"{name}.log", "w")
        handles.append(h)
        proc = subprocess.Popen(
            cmd, stdout=h, stderr=subprocess.STDOUT, start_new_session=True, env=env
        )
        processes.append((name, proc))
        return proc

    def cleanup():
        # Terminate only process groups we spawned (reverse startup order)
        for _, proc in reversed(processes):
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGINT)
                except ProcessLookupError:
                    pass
        t0 = time.monotonic()
        while time.monotonic() - t0 < 15.0 and any(p.poll() is None for _, p in processes):
            time.sleep(0.1)
        for _, proc in reversed(processes):
            if proc.poll() is None:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                except ProcessLookupError:
                    pass
        for _, proc in processes:
            try:
                proc.wait(timeout=2.0)
            except Exception:
                pass
        for h in handles:
            try:
                h.close()
            except Exception:
                pass

    # Resource monitor thread for fastlio_mapping
    stop_res = threading.Event()
    res_csv = out / "resource.csv"

    def resource_monitor():
        t_res0 = time.monotonic()
        with open(res_csv, "w", newline="") as rf:
            w = csv.writer(rf)
            w.writerow([
                "timestamp_iso", "elapsed_s", "pid", "cpu_pct",
                "rss_kib", "rss_mib", "load1", "load5", "load15", "mem_avail_mib",
            ])
            rf.flush()
            while not stop_res.is_set():
                pid = find_fastlio_pid(out)
                l1, l5, l15 = read_loadavg()
                mem_mib = read_mem_avail_mib()
                cpu_pct, rss_kib, rss_mib = "", "", ""
                if pid is not None:
                    ps_res = sample_ps(pid)
                    if ps_res is not None:
                        cpu_pct = f"{ps_res[0]:.1f}"
                        rss_kib = str(ps_res[1])
                        rss_mib = f"{ps_res[1] / 1024.0:.2f}"
                w.writerow([
                    datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
                    f"{time.monotonic() - t_res0:.1f}",
                    "" if pid is None else str(pid),
                    cpu_pct, rss_kib, rss_mib,
                    f"{l1:.2f}", f"{l5:.2f}", f"{l15:.2f}", f"{mem_mib:.1f}",
                ])
                rf.flush()
                stop_res.wait(5.0)

    odom_rows = []
    finite = True

    def odom_cb(msg: Odometry):
        nonlocal finite
        t = msg.header.stamp.to_sec()
        p_ = msg.pose.pose.position
        q_ = msg.pose.pose.orientation
        vals = (t, p_.x, p_.y, p_.z, q_.x, q_.y, q_.z, q_.w)
        if not all(math.isfinite(v) for v in vals):
            finite = False
        odom_rows.append(vals)

    started = time.monotonic()
    t_res = threading.Thread(target=resource_monitor, daemon=True)
    t_res.start()

    try:
        # 1. Start isolated roscore
        master = spawn(["roscore", "-p", str(args.port)], "roscore")
        proxy = xmlrpc.client.ServerProxy(f"http://127.0.0.1:{args.port}")
        for _ in range(100):
            try:
                proxy.getPid("/mlite_runner")
                break
            except OSError:
                pass
            if master.poll() is not None:
                raise RuntimeError("roscore exited early")
            time.sleep(0.1)
        else:
            raise RuntimeError("roscore timeout")

        rospy.init_node(f"mlite_runner_{args.port}", disable_signals=True)
        rospy.set_param("/use_sim_time", True)
        rospy.Subscriber("/Odometry", Odometry, odom_cb, queue_size=2000)

        # 2. Start observer / gauge node (only when gauge_mode != none)
        # Note: observer & LIO are started and readiness-gated BEFORE player streams
        # so zero initial IMU/LiDAR scans are dropped during startup.
        gauge_proc = None
        if args.gauge_mode == "observer_mlite":
            obs_cmd = [
                "python3", str(DEFAULT_OBSERVER),
                "--imu-topic", str(observer_params.get("imu_topic", "/imu/data")),
                "--odom-topic", str(observer_params.get("odom_topic", "/Odometry")),
                "--out-topic", args.gauge_topic,
                "--obs-log", str(out / "obs_log.csv"),
                "--tilt-csv", str(out / "tilt_err.csv"),
                "--window-s", str(observer_params.get("window_s", 3.0)),
                "--d-theta", str(observer_params.get("d_theta", 1.0e-2)),
                "--q-b", str(observer_params.get("q_b", 1.0e-8)),
            ]
            gauge_proc = spawn(obs_cmd, "observer_node")
            for _ in range(200):
                try:
                    state = proxy.getSystemState("/mlite_runner")[2]
                    pubs = {t for t, _ in state[0]}
                    subs = {t for t, _ in state[1]}
                    if args.gauge_topic in pubs and "/Odometry" in subs and "/imu/data" in subs:
                        break
                except Exception:
                    pass
                if gauge_proc.poll() is not None:
                    raise RuntimeError(f"observer_node exited before playback (rc={gauge_proc.returncode})")
                time.sleep(0.1)
            else:
                raise RuntimeError("observer_node startup timeout")
        elif args.gauge_mode in ("zero", "oracle_gt"):
            oracle_cmd = [
                "python3", str(DEFAULT_ORACLE),
                "--mode", args.gauge_mode,
                "--seq", args.seq,
                "--data-dir", str(args.data_dir),
                "--cal-file", str(DEFAULT_CAL_FILE),
                "--config", str(args.config),
                "--out-topic", args.gauge_topic,
                "--csv", str(out / "obs_log.csv"),
            ]
            gauge_proc = spawn(oracle_cmd, "gauge_node")
            for _ in range(200):
                try:
                    state = proxy.getSystemState("/mlite_runner")[2]
                    pubs = {t for t, _ in state[0]}
                    subs = {t for t, _ in state[1]}
                    if args.gauge_topic in pubs and "/Odometry" in subs:
                        break
                except Exception:
                    pass
                if gauge_proc.poll() is not None:
                    raise RuntimeError(f"gauge_node exited before playback (rc={gauge_proc.returncode})")
                time.sleep(0.1)
            else:
                raise RuntimeError("gauge_node startup timeout")
        elif args.gauge_mode != "none":
            raise ValueError(f"Unsupported gauge_mode: {args.gauge_mode}")

        # 3. Start LIO (FAST-LIO2)
        launch_cmd = [
            "roslaunch",
            str(args.launch),
            f"config_file:={args.config}",
        ]
        algo_proc = spawn(launch_cmd, "fastlio2")
        for _ in range(200):
            try:
                subs = proxy.getSystemState("/mlite_runner")[2][1]
                sub_topics = {t for t, _ in subs}
                if "/ouster/points" in sub_topics and "/imu/data" in sub_topics:
                    break
            except Exception:
                pass
            if algo_proc.poll() is not None:
                raise RuntimeError(f"fastlio2 exited before playback (rc={algo_proc.returncode})")
            time.sleep(0.1)
        else:
            raise RuntimeError("fastlio2 subscriber timeout")

        # 4. Start player
        player_cmd = [
            "python3",
            str(args.player),
            "--data-dir", str(args.data_dir),
            "--seq", args.seq,
            "--imu", args.imu,
            "--rate", str(args.rate),
            "--max-scans", str(args.max_scans),
            "--start-delay", "1.0",
        ]
        player = spawn(player_cmd, "player")

        while player.poll() is None:
            if algo_proc.poll() is not None:
                raise RuntimeError(f"fastlio2 crashed during playback (rc={algo_proc.returncode})")
            if gauge_proc is not None and gauge_proc.poll() is not None:
                raise RuntimeError(f"observer/gauge node crashed during playback (rc={gauge_proc.returncode})")
            time.sleep(0.5)

        if player.returncode != 0:
            raise RuntimeError(f"player exited with code {player.returncode}")

        # Drain trailing odometry & observer messages
        time.sleep(3.0)

        odom_rows.sort(key=lambda r: r[0])
        dedup = []
        last_t = -1.0
        for r in odom_rows:
            if r[0] > last_t + 1e-6:
                dedup.append(r)
                last_t = r[0]

        tum_path = out / "trajectory.tum"
        with open(tum_path, "w") as f:
            for r in dedup:
                f.write(f"{r[0]:.9f} {r[1]:.6f} {r[2]:.6f} {r[3]:.6f} {r[4]:.6f} {r[5]:.6f} {r[6]:.6f} {r[7]:.6f}\n")

        meta = {
            "host": "9950x",
            "timestamp_utc": datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
            "cfg": args.cfg_name,
            "seq": args.seq,
            "rep": args.rep,
            "algo": "fastlio2",
            "imu": args.imu,
            "gauge_mode": args.gauge_mode,
            "gauge_topic": args.gauge_topic,
            "rate": args.rate,
            "max_scans": args.max_scans,
            "port": args.port,
            "ws_path": str(ws_path),
            "fastlio_pkg_path": pkg_path,
            "fastlio_bin_path": str(fastlio_bin),
            "fastlio_bin_sha256": fastlio_sha256,
            "code_git_hash": code_git_hash,
            "config_params": config_params,
            "observer_params": observer_params,
            "wall_s": round(time.monotonic() - started, 2),
            "odom_poses_raw": len(odom_rows),
            "odom_poses_dedup": len(dedup),
            "all_finite": finite,
            "states_csv_exists": (out / "states.csv").exists(),
            "trajectory_exists": tum_path.exists(),
            "insert_log_exists": (out / "insert_log.csv").exists(),
            "obs_log_exists": (out / "obs_log.csv").exists(),
        }
        (out / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
        print(json.dumps({"cfg": args.cfg_name, "seq": args.seq, "rep": args.rep,
                          "wall_s": meta["wall_s"], "poses": len(dedup), "all_finite": finite}), flush=True)
    finally:
        stop_res.set()
        t_res.join(timeout=6.0)
        cleanup()


def execute_job(job: dict, slot_max: int, slot_max_procs: int, rate: float,
                ws_path: pathlib.Path, max_scans: int, skip_eval: bool):
    cfg_name = job["cfg"]
    seq = job["seq"]
    rep = job["rep"]
    port = job["port"]
    out_dir = job["out_dir"]
    base_yaml_path = pathlib.Path(job["base_yaml"])
    overrides = job["overrides"]
    gauge_mode = job.get("gauge_mode") or "none"
    observer_params = job.get("observer") or {}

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
    resolved_yaml = out_dir / "config_resolved.yaml"
    resolved_yaml.write_text(yaml.safe_dump(merged, sort_keys=False))

    expected_pkg = str(ws_path.resolve() / "src/FAST_LIO")
    env = os.environ.copy()
    env["SLOT_MAX"] = str(slot_max)
    env["SLOT_MAX_PROCS"] = str(slot_max_procs)
    env["OMP_NUM_THREADS"] = "4"

    obs_json_arg = json.dumps(observer_params, separators=(",", ":"))
    inner = (
        f"source /opt/ros/noetic/setup.bash && source {ws_path.resolve()}/devel/setup.bash && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{expected_pkg}\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 {WT_MLITE}/scripts/mlite/run_mlite_batch.py --single "
        f"--cfg-name {cfg_name} --seq {seq} --rep {rep} --port {port} "
        f"--out {out_dir} --config {resolved_yaml} --ws {ws_path.resolve()} "
        f"--rate {rate} --max-scans {max_scans} "
        f"--gauge-mode {gauge_mode} --gauge-topic {gauge_topic} "
        f"--observer-json '{obs_json_arg}'"
    )
    cmd = ["/project/scripts/common/slot.sh", "bash", "-lc", inner]
    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    wall_s = time.monotonic() - t0
    return run_eval_and_health(cfg_name, seq, rep, port, out_dir, wall_s, p.returncode, skip_eval)


def run_eval_and_health(cfg_name: str, seq: str, rep: int, port: int,
                        out_dir: pathlib.Path, wall_s: float, rc: int, skip_eval: bool):
    leftover = find_leftover_procs(out_dir)
    port_still_open = is_port_open(port)
    if rc != 0:
        return {
            "cfg": cfg_name, "seq": seq, "rep": rep, "port": port,
            "out_dir": str(out_dir), "rc": rc, "wall_s": round(wall_s, 1),
            "leftover": leftover, "port_still_open": port_still_open,
        }

    eval_env = os.environ.copy()
    eval_env["OMP_NUM_THREADS"] = "4"
    ev = {}
    if not skip_eval:
        subprocess.run(
            [
                "python3", "/project/scripts/odyssey/eval_odyssey.py",
                "--seq-dir", f"/mnt/sata/datasets/odyssey/{seq}",
                "--run-dir", str(out_dir),
                "--algo", "fastlio2",
                "--gt-cal", "odyssey",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            env=eval_env,
        )
        subprocess.run(
            [
                "python3", "/project/scripts/step1/metrics_step1.py",
                "--seq", seq,
                "--run-dir", str(out_dir),
                "--gt-cal", "odyssey",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            env=eval_env,
        )
        ev = json.loads((out_dir / "eval.json").read_text())

    meta = json.loads((out_dir / "run_meta.json").read_text())
    eff = parse_eff_rate(out_dir / "player.log")
    params_line, params_kv = parse_tagged_params_line(out_dir / "fastlio2.log", "[FASTLIO_PARAMS]")
    gauge_line, gauge_kv = parse_tagged_params_line(out_dir / "fastlio2.log", "[GAUGE_PARAMS]")
    ins_info = check_insert_log_csv(out_dir / "insert_log.csv")
    obs_info = check_obs_log_csv(out_dir / "obs_log.csv")
    res_stats = parse_resource_stats(out_dir / "resource.csv")

    return {
        "cfg": cfg_name,
        "seq": seq,
        "rep": rep,
        "port": port,
        "out_dir": str(out_dir),
        "rc": rc,
        "wall_s": round(wall_s, 1),
        "eff_rate": eff,
        "coverage_pct": ev.get("coverage_pct"),
        "n_assoc": ev.get("n_assoc"),
        "n_gt": ev.get("n_gt"),
        "states_csv_exists": (out_dir / "states.csv").exists(),
        "trajectory_exists": (out_dir / "trajectory.tum").exists(),
        "eval_json_exists": (out_dir / "eval.json").exists(),
        "all_finite": bool(meta["all_finite"]) and ins_info["all_finite"] and obs_info["all_finite"],
        "code_git_hash": meta.get("code_git_hash"),
        "fastlio_bin_sha256": meta.get("fastlio_bin_sha256"),
        "echoed_params_line": params_line,
        "echoed_params": params_kv,
        "echoed_gauge_line": gauge_line,
        "echoed_gauge": gauge_kv,
        "insert_log": ins_info,
        "obs_log": obs_info,
        "resource": res_stats,
        "leftover": leftover,
        "port_still_open": port_still_open,
    }


def run_matrix(matrix_path: pathlib.Path, cfg_filter, seq_filter, reps_override,
               max_parallel: int, rate_override, out_root: pathlib.Path,
               ws_override: pathlib.Path | None, base_port_override: int | None,
               max_scans: int, skip_eval: bool):
    if max_parallel > MAX_P_CAP:
        raise ValueError(f"max_parallel={max_parallel} exceeds MAX_P_CAP={MAX_P_CAP}")

    spec = json.loads(matrix_path.read_text())
    default_base = spec["base_yaml"]
    rate = rate_override if rate_override is not None else float(spec.get("rate", 1.5))
    port = base_port_override if base_port_override is not None else int(spec.get("base_port", 12200))
    ws_path = ws_override if ws_override is not None else pathlib.Path(spec.get("ws", str(DEFAULT_WS)))

    jobs = []
    for cfg_name, cfg_spec in spec["configs"].items():
        if cfg_filter and cfg_name not in cfg_filter:
            continue
        seqs = cfg_spec["seqs"]
        reps = reps_override if reps_override is not None else int(cfg_spec.get("reps", 1))
        base_yaml = cfg_spec.get("base_yaml", default_base)
        overrides = cfg_spec.get("overrides", {})
        gauge_mode = cfg_spec.get("gauge_mode", "none") or "none"
        observer_params = cfg_spec.get("observer", {})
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
                    "observer": observer_params,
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

    slot_max = MAX_P_CAP
    slot_max_procs = MAX_P_CAP
    print(f"[MLITE BATCH START] n_jobs={len(jobs)} P={max_parallel} SLOT_MAX={slot_max} "
          f"rate={rate} ws={ws_path} out_root={out_root}", flush=True)
    t_start = time.monotonic()
    results = []
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_parallel) as ex:
            futs = [
                ex.submit(execute_job, j, slot_max, slot_max_procs, rate, ws_path, max_scans, skip_eval)
                for j in jobs
            ]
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
        "host": "9950x",
        "matrix": str(matrix_path),
        "ws": str(ws_path),
        "max_parallel": max_parallel,
        "slot_max": slot_max,
        "rate": rate,
        "batch_wall_s": batch_wall_s,
        "machine_load1_peak": round(max(s[0] for s in load_samples), 2) if load_samples else None,
        "machine_mem_avail_min_mib": round(min(s[3] for s in load_samples), 1) if load_samples else None,
        "post_global_lio_procs": post_procs,
        "results": results,
    }
    out_json = log_dir / f"health_{ts_tag}.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    n_fail = sum(1 for r in results if r["rc"] != 0)
    n_left = sum(len(r.get("leftover", [])) for r in results)
    n_open = sum(1 for r in results if r.get("port_still_open"))
    print(f"[MLITE BATCH DONE] wall={batch_wall_s}s ok={len(results)-n_fail}/{len(results)} "
          f"leftover={n_left} open_ports={n_open} health={out_json}", flush=True)
    if n_fail > 0 or n_left > 0 or n_open > 0:
        sys.exit(1)


def main():
    p = argparse.ArgumentParser(description="M-lite batch runner & ROS orchestrator")
    # Single-run mode (invoked internally via slot.sh)
    p.add_argument("--single", action="store_true", help="Run a single ROS job (internal)")
    p.add_argument("--cfg-name", type=str, default="single")
    p.add_argument("--seq", type=str)
    p.add_argument("--rep", type=int, default=1)
    p.add_argument("--imu", choices=["m300", "refsys"], default="m300")
    p.add_argument("--port", type=int)
    p.add_argument("--out", type=pathlib.Path)
    p.add_argument("--config", type=pathlib.Path)
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("/mnt/sata/datasets/odyssey"))
    p.add_argument("--launch", type=pathlib.Path, default=DEFAULT_LAUNCH)
    p.add_argument("--player", type=pathlib.Path, default=DEFAULT_PLAYER)
    p.add_argument("--gauge-mode", type=str, default="none",
                   choices=["none", "observer_mlite", "oracle_gt", "zero"])
    p.add_argument("--gauge-topic", type=str, default="/gauge/tilt_err")
    p.add_argument("--observer-json", type=str, default="{}")
    # Batch mode options
    p.add_argument("--matrix", type=pathlib.Path, default=DEFAULT_MATRIX)
    p.add_argument("--configs", nargs="*", default=None)
    p.add_argument("--seqs", nargs="*", default=None)
    p.add_argument("--reps", type=int, default=None)
    p.add_argument("--max-parallel", type=int, default=MAX_P_CAP)
    p.add_argument("--rate", type=float, default=None)
    p.add_argument("--max-scans", type=int, default=0)
    p.add_argument("--out-root", type=pathlib.Path, default=OUT_ROOT)
    p.add_argument("--ws", type=pathlib.Path, default=None,
                   help="ROS workspace override (default from matrix or /project/ws_mlite)")
    p.add_argument("--base-port", type=int, default=None, help="Override matrix base_port")
    p.add_argument("--skip-eval", action="store_true", help="Skip eval_odyssey/metrics_step1")
    args = p.parse_args()

    if args.single:
        if args.ws is None:
            args.ws = DEFAULT_WS
        if args.rate is None:
            args.rate = 1.5
        run_single_ros(args)
    else:
        run_matrix(
            args.matrix, args.configs, args.seqs, args.reps,
            args.max_parallel, args.rate, args.out_root,
            args.ws, args.base_port, args.max_scans, args.skip_eval,
        )


if __name__ == "__main__":
    main()
