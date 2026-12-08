#!/usr/bin/env python3
"""Data-driven blind-test interleaved batch runner (OFFLINE closed-loop mode) for ws_iev2.

Host: 9950x (container lio-lab, /project).
Template: scripts/ie_v2/run_iev2_batch.py + scripts/final/run_final_batch.py.
- Reads configs/blind/matrix.yaml (sequences, datasets, modes, latitudes, warm configs, ordering).
- Enforces frozen ws_iev2 binary sha256 verification before launch and per single job.
- Verifies PRELOCK sha256 (reading the last non-empty line of the .sha256 file) when configured.
- Dynamically loads IMU parameters (m300, dmu41, icm20948) from configs/blind/imu_params.yaml
  without hardcoding any numeric values in this script or matrix.yaml.
- Interleaved round-robin order: all rep1 jobs complete before rep2, rep2 before rep3;
  Boreas_freeway (3224 s) is placed at the front of every rep round.
- Dispatches all LIO runs through /project/scripts/common/slot.sh (default SLOT_MAX=2).
- Strictly NO GT pose reading or GT accuracy evaluation during batch runs: only Stage-0 / pipeline
  health checks (rc, offline, pump_timeouts, eff_rate, coverage via lidar_timestamps.txt, finite,
  ie_diag.csv finiteness, loop_back warnings, leftover processes).
- Never invokes kill/pkill/killall or rm -r/rm -f.
"""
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
import shutil
import subprocess
import sys
import threading
import time
from typing import Any, Dict, List, Optional, Tuple

import yaml

REPO = pathlib.Path("/project")
DEFAULT_MATRIX = REPO / "configs/blind/matrix.yaml"
SELF_SCRIPT = "/project/scripts/blind/run_blind_batch.py"

MODE_ORDER = ["C0", "C0_warm", "IEV2", "IEV2_noTheta", "IEV2_cold"]
IMU_PARAM_KEYS = ("gyr_cov", "b_gyr_cov_xy", "b_gyr_cov_z", "b_acc_cov", "init_sigma_ba_mg")
DEFAULT_WARM_SIGMA_DPH = 15.0

FORBIDDEN_IE_KEYS = {
    "init_sigma_bg_static_dph",
    "ba_freeze_T",
    "init_relevel",
    "map_level",
    "map_level_L0",
    "gamma_k",
    "init_sigma_bg_gate_dph",
    "init_sigma_phi_gate_deg",
    "q_theta_floor",
}


def default_slot_max(fallback: int = 2) -> int:
    raw = os.environ.get("SLOT_MAX", str(fallback)).strip()
    try:
        v = int(raw)
        return v if v >= 1 else fallback
    except ValueError:
        return fallback


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_prelock_sha(
    prelock_md: Optional[pathlib.Path],
    prelock_sha: Optional[pathlib.Path],
    required: bool = False,
) -> dict:
    if prelock_md is None or prelock_sha is None:
        if required:
            raise RuntimeError("PRELOCK md_path/sha_path required but not configured")
        return {
            "status": "pending_prelock",
            "prelock_md": str(prelock_md) if prelock_md else None,
            "prelock_sha_file": str(prelock_sha) if prelock_sha else None,
            "actual_sha256": None,
            "expected_sha256": None,
            "match": None,
        }
    if not prelock_md.exists():
        raise FileNotFoundError(f"Missing PRELOCK file: {prelock_md}")
    if not prelock_sha.exists():
        raise FileNotFoundError(f"Missing PRELOCK sha256 file: {prelock_sha}")
    actual = sha256_file(prelock_md)
    lines = [ln.strip() for ln in prelock_sha.read_text().splitlines() if ln.strip()]
    expected = lines[-1].split()[0] if lines else ""
    matched = (actual == expected)
    return {
        "status": "verified" if matched else "mismatch",
        "prelock_md": str(prelock_md),
        "prelock_sha_file": str(prelock_sha),
        "actual_sha256": actual,
        "expected_sha256": expected,
        "match": matched,
    }


def verify_frozen_binary(matrix: dict, compute_hash: bool = True) -> dict:
    bcfg = matrix["binary"]
    bin_path = pathlib.Path(bcfg["path"])
    expected = str(bcfg["expected_sha256"]).strip()
    exists = bin_path.exists()
    actual = sha256_file(bin_path) if (exists and compute_hash) else None
    matched = (actual == expected) if actual is not None else None
    return {
        "ws_name": bcfg.get("ws_name", "ws_iev2"),
        "path": str(bin_path),
        "exists": exists,
        "expected_sha256": expected,
        "actual_sha256": actual,
        "match": matched,
    }


def load_imu_params(imu_params_path: pathlib.Path, required_groups: List[str]) -> Tuple[dict, dict]:
    """Load IMU parameter groups dynamically from BLIND-C configs/blind/imu_params.yaml."""
    if not imu_params_path.exists():
        return {"path": str(imu_params_path), "exists": False, "sha256": None, "groups": {}}, {}

    raw_text = imu_params_path.read_text()
    data = yaml.safe_load(raw_text)
    if not isinstance(data, dict):
        raise ValueError(f"{imu_params_path} must parse to a YAML mapping")

    # Support either top-level <group> or nested imu_params.<group> / groups.<group>
    container = data
    for sub in ("imu_params", "groups"):
        if sub in data and isinstance(data[sub], dict):
            container = data[sub]
            break

    extracted: Dict[str, Dict[str, float]] = {}
    group_status: Dict[str, dict] = {}
    for g in required_groups:
        entry = container.get(g)
        if not isinstance(entry, dict):
            group_status[g] = {"present": False, "missing_keys": list(IMU_PARAM_KEYS)}
            continue
        src = entry.get("ie") if isinstance(entry.get("ie"), dict) else entry
        missing = [k for k in IMU_PARAM_KEYS if k not in src]
        if missing:
            group_status[g] = {"present": True, "missing_keys": missing}
            continue
        parsed = {}
        for k in IMU_PARAM_KEYS:
            v = float(src[k])
            if not math.isfinite(v):
                raise ValueError(f"Non-finite {k} in {imu_params_path} group {g}: {src[k]}")
            parsed[k] = v
        extracted[g] = parsed
        group_status[g] = {"present": True, "missing_keys": [], "params": parsed}

    info = {
        "path": str(imu_params_path),
        "exists": True,
        "sha256": sha256_file(imu_params_path),
        "groups": group_status,
    }
    return info, extracted


def extract_warm_params(warm_path: pathlib.Path) -> Tuple[List[float], float]:
    """Extract 3D warm gyro bias [rad/s] and warm_sigma_dph from a sequence warm yaml."""
    warm_cfg = yaml.safe_load(warm_path.read_text())
    if not isinstance(warm_cfg, dict):
        raise ValueError(f"{warm_path} must parse to a YAML mapping")
    ie_sec = warm_cfg.get("ie") if isinstance(warm_cfg.get("ie"), dict) else {}
    imu_sec = warm_cfg.get("imu") if isinstance(warm_cfg.get("imu"), dict) else {}
    cand = (
        ie_sec.get("warm_bg_rad_s")
        or imu_sec.get("warm_bg")
        or warm_cfg.get("warm_bg_rad_s")
        or warm_cfg.get("warm_bg")
        or warm_cfg.get("b_cal_rad_s")
    )
    if cand is None or not isinstance(cand, (list, tuple)) or len(cand) != 3:
        raise ValueError(f"{warm_path} missing 3-element gyro bias under ie/warm_bg_rad_s or imu/warm_bg")
    vec = [float(x) for x in cand]
    if not all(math.isfinite(x) for x in vec):
        raise ValueError(f"Non-finite gyro bias in {warm_path}: {vec}")
    sigma_dph = float(ie_sec.get("warm_sigma_dph", warm_cfg.get("warm_sigma_dph", DEFAULT_WARM_SIGMA_DPH)))
    if not (math.isfinite(sigma_dph) and sigma_dph > 0.0):
        raise ValueError(f"Invalid warm_sigma_dph in {warm_path}: {sigma_dph}")
    return vec, sigma_dph


def validate_no_forbidden_keys(cfg: dict, label: str) -> None:
    ie_sec = cfg.get("ie") if isinstance(cfg.get("ie"), dict) else {}
    bad = sorted(k for k in FORBIDDEN_IE_KEYS if k in ie_sec)
    if bad:
        raise ValueError(f"Config {label} contains removed FINAL3.1 ie keys (would ROS_FATAL): {bad}")


def build_jobs(
    matrix: dict,
    filter_groups: Optional[List[str]] = None,
    filter_seqs: Optional[List[str]] = None,
    filter_modes: Optional[List[str]] = None,
) -> List[dict]:
    out_root = pathlib.Path(matrix["out_root"])
    gen_cfg_root = out_root / "_configs"
    datasets = matrix["datasets"]
    modes_meta = matrix["modes"]
    exec_cfg = matrix["execution"]
    base_port = int(exec_cfg.get("base_port", 14501))
    first_seq = exec_cfg.get("first_seq_per_round", "Boreas_freeway")

    seqs = list(matrix["sequences"])
    seqs.sort(key=lambda s: (0 if s["seq_id"] == first_seq else 1))

    max_reps = max(
        int(n)
        for s in seqs
        for n in s["runs"].values()
    )

    jobs: List[dict] = []
    port = base_port
    for rep in range(1, max_reps + 1):
        for s in seqs:
            if filter_groups and s["group"] not in filter_groups:
                continue
            if filter_seqs and s["seq_id"] not in filter_seqs and s["seq"] not in filter_seqs:
                continue
            ds_name = s["dataset"]
            ds = datasets[ds_name]
            runs_map = s["runs"]
            ordered_modes = [m for m in MODE_ORDER if m in runs_map] + [
                m for m in runs_map if m not in MODE_ORDER
            ]
            for mode in ordered_modes:
                if filter_modes and mode not in filter_modes:
                    continue
                n_reps = int(runs_map[mode])
                if rep > n_reps:
                    continue
                m_meta = modes_meta[mode]
                warm_cfg = s.get("warm_cfg")
                if mode == "C0_warm" and not warm_cfg:
                    raise ValueError(f"Sequence {s['seq_id']} schedules C0_warm without warm_cfg")
                apply_warm = bool(warm_cfg) and m_meta.get("warm_overlay") is not None
                out_dir = out_root / s["seq_id"] / mode / f"rep{rep}"
                job_id = f"{s['seq_id']}_{mode}_rep{rep}"
                jobs.append({
                    "job_id": job_id,
                    "rep": rep,
                    "group": s["group"],
                    "seq_id": s["seq_id"],
                    "seq": s["seq"],
                    "dataset": ds_name,
                    "data_dir": str(pathlib.Path(ds["data_dir"])),
                    "seq_dir": str(pathlib.Path(ds["data_dir"]) / s["seq"]),
                    "sensor_config": ds["sensor_config"],
                    "imu_param_group": ds["imu_param_group"],
                    "imu_arg": ds.get("imu_arg", "m300"),
                    "launch": ds["launch"],
                    "offline_runner": ds.get("offline_runner"),
                    "offline_pump": ds.get("offline_pump"),
                    "latitude_deg": float(s["latitude_deg"]),
                    "eval_protocol": s.get("eval_protocol", "A"),
                    "mode": mode,
                    "ie_enable": bool(m_meta["ie_enable"]),
                    "no_theta": bool(m_meta["no_theta"]),
                    "cold_start": bool(m_meta["cold_start"]),
                    "warm_cfg": warm_cfg,
                    "warm_overlay": m_meta["warm_overlay"] if apply_warm else None,
                    "runtime_config": str(gen_cfg_root / f"{job_id}.yaml"),
                    "out_dir": str(out_dir),
                    "port": port,
                })
                port += 1
    return jobs


def describe_job_plan(job: dict, matrix: dict) -> dict:
    ie_bases = matrix["ie_base_configs"]
    overlays = []
    if job["mode"] in ("C0", "C0_warm"):
        overlays.append("vag/enable=false, ie/enable=false")
        if job["warm_overlay"] == "imu/warm_bg":
            overlays.append(f"{job['warm_cfg']} -> imu/warm_bg")
        ie_base = ie_bases["C0"]
    else:
        ie_base = ie_bases.get(job["mode"], ie_bases["IEV2"])
        overlays.append(f"ie section from {ie_base}")
        overlays.append(f"ie/latitude_deg={job['latitude_deg']}")
        overlays.append(f"ie/{job['imu_param_group']} from {matrix['imu_params_file']}")
        if job["warm_overlay"] == "ie/warm_bg_rad_s":
            overlays.append(f"{job['warm_cfg']} -> ie/warm_bg_rad_s (+warm_sigma_dph)")
        if job["cold_start"]:
            overlays.append("ie/cold_start=true (no warm_bg)")
        overlays.append(f"ie/diag_log_file={pathlib.Path(job['out_dir']) / 'ie_diag.csv'}")
    return {
        "sensor_config": job["sensor_config"],
        "ie_base_config": ie_base,
        "runtime_config": job["runtime_config"],
        "overlays": overlays,
    }


def make_runtime_yaml(
    job: dict,
    sensor_cfg: dict,
    ie_base_cfgs: Dict[str, dict],
    imu_params_by_group: Dict[str, Dict[str, float]],
) -> str:
    cfg = copy.deepcopy(sensor_cfg)
    cfg["vag"] = {"enable": False}

    if job["mode"] in ("C0", "C0_warm"):
        cfg["ie"] = {"enable": False}
        imu_sec = cfg.setdefault("imu", {})
        if job["warm_overlay"] == "imu/warm_bg":
            warm_bg, _ = extract_warm_params(pathlib.Path(job["warm_cfg"]))
            imu_sec["warm_bg"] = list(warm_bg)
        else:
            imu_sec.pop("warm_bg", None)
        return yaml.safe_dump(cfg, sort_keys=False)

    base_ie_cfg = ie_base_cfgs.get(job["mode"]) or ie_base_cfgs["IEV2"]
    ie_sec = copy.deepcopy(base_ie_cfg.get("ie") or {})
    ie_sec["enable"] = True
    ie_sec["no_theta"] = bool(job["no_theta"])
    ie_sec["latitude_deg"] = float(job["latitude_deg"])
    ie_sec["diag_log_file"] = str(pathlib.Path(job["out_dir"]) / "ie_diag.csv")

    imu_grp = job["imu_param_group"]
    if imu_grp not in imu_params_by_group:
        raise KeyError(f"Missing IMU parameter group {imu_grp!r} in imu_params.yaml")
    for k, v in imu_params_by_group[imu_grp].items():
        ie_sec[k] = float(v)

    if job["cold_start"]:
        ie_sec["cold_start"] = True
        ie_sec.pop("warm_bg_rad_s", None)
    elif job["warm_overlay"] == "ie/warm_bg_rad_s":
        warm_bg, warm_sigma_dph = extract_warm_params(pathlib.Path(job["warm_cfg"]))
        ie_sec["warm_bg_rad_s"] = list(warm_bg)
        ie_sec["warm_sigma_dph"] = float(warm_sigma_dph)
        ie_sec["cold_start"] = False
    else:
        ie_sec["cold_start"] = False
        ie_sec.pop("warm_bg_rad_s", None)

    cfg["ie"] = ie_sec
    validate_no_forbidden_keys(cfg, job["job_id"])
    return yaml.safe_dump(cfg, sort_keys=False)


def generate_runtime_configs(jobs: List[dict], matrix: dict, imu_params_by_group: Dict[str, Dict[str, float]]) -> None:
    out_root = pathlib.Path(matrix["out_root"])
    gen_cfg_root = out_root / "_configs"
    gen_cfg_root.mkdir(parents=True, exist_ok=True)

    sensor_cfgs: Dict[str, dict] = {}
    for job in jobs:
        sc_path = pathlib.Path(job["sensor_config"])
        if str(sc_path) not in sensor_cfgs:
            if not sc_path.exists():
                raise FileNotFoundError(f"Missing sensor config: {sc_path}")
            sensor_cfgs[str(sc_path)] = yaml.safe_load(sc_path.read_text())

    ie_base_cfgs: Dict[str, dict] = {}
    for mode_k, p_str in matrix["ie_base_configs"].items():
        p = pathlib.Path(p_str)
        if not p.exists():
            raise FileNotFoundError(f"Missing IE base config for {mode_k}: {p}")
        ie_base_cfgs[mode_k] = yaml.safe_load(p.read_text())
        validate_no_forbidden_keys(ie_base_cfgs[mode_k], str(p))

    for job in jobs:
        if job["warm_cfg"]:
            wp = pathlib.Path(job["warm_cfg"])
            if not wp.exists():
                raise FileNotFoundError(f"Missing warm config for {job['job_id']}: {wp}")
        if not pathlib.Path(job["seq_dir"]).exists():
            raise FileNotFoundError(f"Missing sequence data/view directory for {job['job_id']}: {job['seq_dir']}")
        rc_path = pathlib.Path(job["runtime_config"])
        rc_path.write_text(
            make_runtime_yaml(job, sensor_cfgs[job["sensor_config"]], ie_base_cfgs, imu_params_by_group)
        )


def read_loadavg() -> Tuple[float, float, float]:
    parts = pathlib.Path("/proc/loadavg").read_text().split()
    return float(parts[0]), float(parts[1]), float(parts[2])


def read_mem_avail_mib() -> float:
    for line in pathlib.Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return round(int(line.split()[1]) / 1024.0, 1)
    return 0.0


def find_fastlio_pid(out_dir: pathlib.Path) -> Optional[int]:
    tag = str(out_dir.resolve()) + "/ros_log"
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            if pathlib.Path(f"/proc/{d}/comm").read_text().strip() != "fastlio_mapping":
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


def sample_ps(pid: int) -> Optional[Tuple[float, int]]:
    p = subprocess.run(["ps", "-p", str(pid), "-o", "%cpu=,rss="], capture_output=True, text=True)
    if p.returncode != 0 or not p.stdout.strip():
        return None
    parts = p.stdout.strip().split()
    return (float(parts[0]), int(parts[1])) if len(parts) >= 2 else None


def find_leftover_procs(out_dir: pathlib.Path) -> List[dict]:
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
            if "run_blind_batch.py" in cmd:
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


def run_single(
    seq: str,
    imu_arg: str,
    port: int,
    out_dir: pathlib.Path,
    cfg_path: pathlib.Path,
    data_dir: str,
    launch_path: str,
    offline_runner: str,
    offline_pump: str,
    expected_pkg: str,
    bin_path: pathlib.Path,
    expected_bin_sha: str,
    max_scans: int = 0,
) -> None:
    rp = subprocess.run(["rospack", "find", "fast_lio"], capture_output=True, text=True, check=True)
    if rp.stdout.strip() != expected_pkg:
        raise RuntimeError(f"rospack mismatch: {rp.stdout.strip()} != {expected_pkg}")
    actual_sha = sha256_file(bin_path)
    if actual_sha != expected_bin_sha:
        raise RuntimeError(f"Frozen binary sha256 mismatch: {actual_sha} != {expected_bin_sha}")

    out_dir.mkdir(parents=True, exist_ok=True)
    res_csv = out_dir / "resource.csv"
    child_log = out_dir / "runner_child.log"

    cmd = [
        "python3", offline_runner,
        "--algo", "fastlio2",
        "--seq", seq,
        "--imu", imu_arg,
        "--data-dir", data_dir,
        "--port", str(port),
        "--out", str(out_dir),
        "--config", str(cfg_path),
        "--launch", launch_path,
        "--offline",
        "--pump", offline_pump,
    ]
    if max_scans > 0:
        cmd.extend(["--max-scans", str(max_scans)])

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


def parse_eff_rate(player_log: pathlib.Path) -> Optional[float]:
    if not player_log.exists():
        return None
    rates = re.findall(r"eff_rate=([0-9.]+)x", player_log.read_text(errors="ignore"))
    return float(rates[-1]) if rates else None


def count_loop_back(fastlio_log: pathlib.Path) -> int:
    if not fastlio_log.exists():
        return 0
    return sum(1 for ln in fastlio_log.read_text(errors="ignore").splitlines() if "loop back" in ln.lower())


def check_csv_finite(csv_path: pathlib.Path, skip_header: bool) -> Tuple[bool, int]:
    if not csv_path.exists():
        return False, 0
    rows = 0
    with open(csv_path, "r") as f:
        for idx, line in enumerate(f):
            if not line.strip() or line.startswith("#"):
                continue
            if skip_header and idx == 0:
                continue
            rows += 1
            for tok in line.strip().split(","):
                v = float(tok)
                if not math.isfinite(v):
                    return False, rows
    return rows > 0, rows


def compute_coverage_no_gt(out_dir: pathlib.Path, seq_dir: pathlib.Path) -> Tuple[Optional[float], int, int]:
    """Compute scan coverage purely from trajectory.tum and lidar_timestamps.txt (never touches GT)."""
    tum = out_dir / "trajectory.tum"
    ts_file = seq_dir / "metadata/lidar_timestamps.txt"
    if not tum.exists() or not ts_file.exists():
        return None, 0, 0
    n_tum = sum(1 for ln in tum.read_text().splitlines() if ln.strip() and not ln.startswith("#"))
    n_scans = sum(1 for ln in ts_file.read_text().splitlines() if ln.strip())
    if n_scans == 0:
        return None, n_tum, n_scans
    return round(100.0 * n_tum / n_scans, 3), n_tum, n_scans


def check_health_no_gt(job: dict, out_dir: pathlib.Path, wall_s: float, rc: int, attempt: int) -> dict:
    """Pipeline-only health check (Stage 0 / runtime integrity). Never reads GT poses."""
    leftover = find_leftover_procs(out_dir)
    if rc != 0:
        res = {
            **job, "attempt": attempt, "out_dir": str(out_dir),
            "rc": rc, "wall_s": round(wall_s, 1), "leftover": leftover,
            "healthy": False, "health_reasons": [f"rc={rc}"],
        }
        (out_dir / "health.json").write_text(json.dumps(res, indent=2, ensure_ascii=False) + "\n")
        return res

    meta = json.loads((out_dir / "run_meta.json").read_text()) if (out_dir / "run_meta.json").exists() else {}
    cov, n_tum, n_scans = compute_coverage_no_gt(out_dir, pathlib.Path(job["seq_dir"]))

    if job["ie_enable"]:
        diag_ok, diag_rows = check_csv_finite(out_dir / "ie_diag.csv", skip_header=True)
    else:
        diag_ok, diag_rows = True, 0

    eff = meta.get("pump_eff_rate")
    if eff is None:
        eff = parse_eff_rate(out_dir / "player.log")
    pump_timeouts = meta.get("pump_timeouts")
    lb = count_loop_back(out_dir / "fastlio2.log")
    odom_finite = bool(meta.get("all_finite", False))

    reasons = []
    if not bool(meta.get("offline", False)):
        reasons.append("not_offline")
    if pump_timeouts is None or int(pump_timeouts) > 0:
        reasons.append(f"pump_timeouts={pump_timeouts}")
    if cov is None or float(cov) < 99.5:
        reasons.append(f"cov={cov}<99.5")
    if not (odom_finite and diag_ok):
        reasons.append(f"finite(odom={odom_finite},diag={diag_ok},rows={diag_rows})")
    if lb > 0:
        reasons.append(f"loop_back={lb}")
    if leftover:
        reasons.append(f"leftover={len(leftover)}")

    healthy = len(reasons) == 0
    res = {
        **job,
        "attempt": attempt,
        "out_dir": str(out_dir),
        "rc": rc,
        "offline": bool(meta.get("offline", False)),
        "wall_s": round(wall_s, 1),
        "run_wall_s": meta.get("wall_s"),
        "pump_wall_s": meta.get("pump_wall_s"),
        "eff_rate": eff,
        "pump_scans": meta.get("pump_scans"),
        "pump_odom": meta.get("pump_odom"),
        "pump_timeouts": pump_timeouts,
        "n_tum": n_tum,
        "n_scans": n_scans,
        "coverage_pct": cov,
        "diag_rows": diag_rows,
        "all_finite": odom_finite and diag_ok,
        "loop_back_warnings": lb,
        "leftover": leftover,
        "healthy": healthy,
        "health_reasons": reasons,
    }
    (out_dir / "health.json").write_text(json.dumps(res, indent=2, ensure_ascii=False) + "\n")
    status = "OK" if healthy else f"FAIL({';'.join(reasons)})"
    print(
        f"[{status}] {job['job_id']:32s} wall={wall_s:5.1f}s eff={eff}x "
        f"to={pump_timeouts} cov={cov}% finite={res['all_finite']}",
        flush=True,
    )
    return res


def execute_once(job: dict, matrix: dict, slot_max: int, attempt: int) -> dict:
    bcfg = matrix["binary"]
    exec_cfg = matrix["execution"]
    out_dir = pathlib.Path(job["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    env = {
        k: v for k, v in os.environ.items()
        if not k.startswith("ROS_") and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH")
    }
    env["SLOT_MAX"] = str(slot_max)
    env["SLOT_MAX_PROCS"] = str(max(4, slot_max + 2))
    env["SLOT_MIN_MEM_MIB"] = "6144"

    inner = (
        f"source {bcfg['setup_bash']} && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{bcfg['expected_pkg']}\" ] || {{ echo \"BAD rospack: $pkg != {bcfg['expected_pkg']}\" >&2; exit 42; }} && "
        f"exec python3 {SELF_SCRIPT} --single "
        f"--seq {job['seq']} --imu-arg {job['imu_arg']} --port {job['port']} "
        f"--out {out_dir} --config {job['runtime_config']} --data-dir {job['data_dir']} "
        f"--launch {job['launch']} --offline-runner {job.get('offline_runner') or exec_cfg['offline_runner']} "
        f"--offline-pump {job.get('offline_pump') or exec_cfg['offline_pump']} --expected-pkg {bcfg['expected_pkg']} "
        f"--bin-path {bcfg['path']} --expected-bin-sha {bcfg['expected_sha256']}"
    )
    cmd = [exec_cfg["slot_script"], "bash", "-lc", inner]
    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    return check_health_no_gt(job, out_dir, time.monotonic() - t0, p.returncode, attempt)


def execute_with_retry(job: dict, matrix: dict, slot_max: int, stop_flag: threading.Event) -> dict:
    if stop_flag.is_set():
        return {**job, "skipped": True, "healthy": False}
    r1 = execute_once(job, matrix, slot_max, attempt=1)
    if r1["healthy"]:
        return r1
    if r1.get("leftover"):
        stop_flag.set()
        return r1
    out_dir = pathlib.Path(job["out_dir"])
    ts = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    inv = out_dir.parent / f"rep{job['rep']}_invalid_att1_{ts}"
    if out_dir.exists():
        shutil.move(str(out_dir), str(inv))
    print(f"[RETRY] {job['job_id']}: att1 failed ({r1['health_reasons']}); moved to {inv.name}", flush=True)
    r2 = execute_once(job, matrix, slot_max, attempt=2)
    r2["previous_invalid"] = r1
    return r2


def check_dependencies_status(matrix: dict, jobs: List[dict]) -> dict:
    """Inspect existence of datasets, sensor configs, IE configs, warm configs, and imu_params.yaml."""
    ie_bases = {
        k: {"path": p, "exists": pathlib.Path(p).exists()}
        for k, p in matrix["ie_base_configs"].items()
    }
    sensors = {}
    for ds_name, ds in matrix["datasets"].items():
        p = pathlib.Path(ds["sensor_config"])
        sensors[ds_name] = {
            "path": str(p),
            "exists": p.exists(),
            "sha256": sha256_file(p) if p.exists() else None,
        }
    warm_cfgs = {}
    seq_dirs = {}
    for j in jobs:
        if j["warm_cfg"] and j["warm_cfg"] not in warm_cfgs:
            wp = pathlib.Path(j["warm_cfg"])
            warm_cfgs[j["warm_cfg"]] = {
                "exists": wp.exists(),
                "sha256": sha256_file(wp) if wp.exists() else None,
            }
        if j["seq_id"] not in seq_dirs:
            sd = pathlib.Path(j["seq_dir"])
            seq_dirs[j["seq_id"]] = {
                "path": str(sd),
                "exists": sd.exists(),
            }
    return {
        "ie_base_configs": ie_bases,
        "sensor_configs": sensors,
        "warm_configs": warm_cfgs,
        "sequence_dirs": seq_dirs,
    }


def record_startup_digests(
    out_root: pathlib.Path,
    prelock_info: dict,
    bin_info: dict,
    imu_info: dict,
    matrix_path: pathlib.Path,
) -> None:
    out_root.mkdir(parents=True, exist_ok=True)
    (out_root / "binary.sha256").write_text(
        f"{bin_info['actual_sha256']}  {bin_info['path']}\n"
    )
    (out_root / "matrix.sha256").write_text(
        f"{sha256_file(matrix_path)}  {matrix_path}\n"
    )
    if imu_info.get("sha256"):
        (out_root / "imu_params.sha256").write_text(
            f"{imu_info['sha256']}  {imu_info['path']}\n"
        )
    if prelock_info.get("actual_sha256"):
        ts = datetime.datetime.utcnow().strftime("%Y-%m-%d %H:%M:%S UTC")
        (out_root / "prelock_active.sha256").write_text(
            f"{prelock_info['actual_sha256']}  {pathlib.Path(prelock_info['prelock_md']).name}  verified {ts}\n"
        )


def main() -> None:
    p = argparse.ArgumentParser(description="Blind-test data-driven interleaved batch runner (ws_iev2 offline)")
    p.add_argument("--matrix", type=pathlib.Path, default=DEFAULT_MATRIX)
    p.add_argument("--prelock-md", type=pathlib.Path, default=None)
    p.add_argument("--prelock-sha", type=pathlib.Path, default=None)
    p.add_argument("--allow-no-prelock", action="store_true",
                   help="Allow live run when prelock is not yet configured in matrix.yaml")
    p.add_argument("--slot-max", type=int, default=None,
                   help="Concurrent slots (default from env SLOT_MAX or matrix.yaml default_slot_max=2)")
    p.add_argument("--max-parallel", type=int, default=None)
    p.add_argument("--group", nargs="*", default=None, help="Filter groups (e.g., A B C D)")
    p.add_argument("--seq", nargs="*", default=None, help="Filter seq_id or seq")
    p.add_argument("--mode", nargs="*", default=None, help="Filter modes (e.g., C0 IEV2)")
    p.add_argument("--skip-healthy", action="store_true",
                   help="Skip jobs that already have healthy=true in health.json")
    p.add_argument("--dry-run", action="store_true",
                   help="Print full job manifest, counts, and check status without launching LIO")
    p.add_argument("--hash-binaries", action="store_true", default=True,
                   help="Verify frozen binary sha256 even during --dry-run (default True)")
    p.add_argument("--no-hash-binaries", dest="hash_binaries", action="store_false")

    # Internal --single mode
    p.add_argument("--single", action="store_true")
    p.add_argument("--imu-arg", default="m300")
    p.add_argument("--port", type=int)
    p.add_argument("--out", type=pathlib.Path)
    p.add_argument("--config", type=pathlib.Path)
    p.add_argument("--data-dir")
    p.add_argument("--launch")
    p.add_argument("--offline-runner")
    p.add_argument("--offline-pump")
    p.add_argument("--expected-pkg")
    p.add_argument("--bin-path", type=pathlib.Path)
    p.add_argument("--expected-bin-sha")
    p.add_argument("--max-scans", type=int, default=0)
    args = p.parse_args()

    if args.single:
        run_single(
            seq=args.seq[0] if isinstance(args.seq, list) else args.seq,
            imu_arg=args.imu_arg,
            port=args.port,
            out_dir=args.out,
            cfg_path=args.config,
            data_dir=args.data_dir,
            launch_path=args.launch,
            offline_runner=args.offline_runner,
            offline_pump=args.offline_pump,
            expected_pkg=args.expected_pkg,
            bin_path=args.bin_path,
            expected_bin_sha=args.expected_bin_sha,
            max_scans=args.max_scans,
        )
        return

    matrix = yaml.safe_load(args.matrix.read_text())
    default_slots = int(matrix["execution"].get("default_slot_max", 2))
    slot_max = args.slot_max if args.slot_max is not None else default_slot_max(default_slots)
    max_parallel = args.max_parallel if args.max_parallel is not None else slot_max

    pre_cfg = matrix.get("prelock") or {}
    pre_md = args.prelock_md or (pathlib.Path(pre_cfg["md_path"]) if pre_cfg.get("md_path") else None)
    pre_sha = args.prelock_sha or (pathlib.Path(pre_cfg["sha_path"]) if pre_cfg.get("sha_path") else None)
    pre_req = bool(pre_cfg.get("required", False)) or (args.prelock_md is not None)
    prelock_info = verify_prelock_sha(pre_md, pre_sha, required=pre_req)

    bin_info = verify_frozen_binary(matrix, compute_hash=(not args.dry_run or args.hash_binaries))
    jobs = build_jobs(
        matrix,
        filter_groups=args.group,
        filter_seqs=args.seq,
        filter_modes=args.mode,
    )

    imu_groups = sorted({j["imu_param_group"] for j in jobs})
    imu_info, imu_params_by_group = load_imu_params(pathlib.Path(matrix["imu_params_file"]), imu_groups)
    deps_info = check_dependencies_status(matrix, jobs)

    if args.dry_run:
        by_group: Dict[str, int] = {}
        by_dataset: Dict[str, int] = {}
        by_mode: Dict[str, int] = {}
        by_rep: Dict[int, int] = {}
        by_seq: Dict[str, int] = {}
        manifest = []
        for idx, j in enumerate(jobs, 1):
            by_group[j["group"]] = by_group.get(j["group"], 0) + 1
            by_dataset[j["dataset"]] = by_dataset.get(j["dataset"], 0) + 1
            by_mode[j["mode"]] = by_mode.get(j["mode"], 0) + 1
            by_rep[j["rep"]] = by_rep.get(j["rep"], 0) + 1
            by_seq[j["seq_id"]] = by_seq.get(j["seq_id"], 0) + 1
            plan = describe_job_plan(j, matrix)
            manifest.append({
                "idx": idx,
                "job_id": j["job_id"],
                "rep": j["rep"],
                "group": j["group"],
                "seq_id": j["seq_id"],
                "seq": j["seq"],
                "dataset": j["dataset"],
                "latitude_deg": j["latitude_deg"],
                "imu_param_group": j["imu_param_group"],
                "eval_protocol": j["eval_protocol"],
                "mode": j["mode"],
                "port": j["port"],
                "seq_dir": j["seq_dir"],
                "out_dir": j["out_dir"],
                "warm_cfg": j["warm_cfg"],
                "cold_start": j["cold_start"],
                **plan,
            })

        report = {
            "host": matrix.get("host", "9950x"),
            "matrix_path": str(args.matrix),
            "mode": "offline",
            "dry_run": True,
            "slot_max": slot_max,
            "max_parallel": max_parallel,
            "n_jobs": len(jobs),
            "counts": {
                "by_group": by_group,
                "by_dataset": by_dataset,
                "by_mode": by_mode,
                "by_rep": {f"rep{k}": v for k, v in sorted(by_rep.items())},
                "by_seq": by_seq,
            },
            "prelock_check": prelock_info,
            "binary_check": bin_info,
            "imu_params_check": imu_info,
            "dependencies_status": deps_info,
            "jobs": manifest,
        }
        print(json.dumps(report, indent=2, ensure_ascii=False))
        if prelock_info["match"] is False:
            print("ERROR: PRELOCK sha256 mismatch!", file=sys.stderr)
            sys.exit(1)
        if bin_info["match"] is False or not bin_info["exists"]:
            print("ERROR: Frozen binary missing or sha256 mismatch!", file=sys.stderr)
            sys.exit(1)
        return

    # ---- Live batch checks ----
    if prelock_info["match"] is False:
        raise RuntimeError(
            f"PRELOCK sha256 mismatch: {prelock_info['actual_sha256']} != {prelock_info['expected_sha256']}"
        )
    if prelock_info["match"] is None and not args.allow_no_prelock:
        raise RuntimeError(
            "Blind PRELOCK is not configured yet (pass --allow-no-prelock only for non-blind testing)."
        )
    if not bin_info["exists"] or bin_info["match"] is not True:
        raise RuntimeError(
            f"Frozen binary check failed: exists={bin_info['exists']} actual={bin_info['actual_sha256']} != {bin_info['expected_sha256']}"
        )
    if not imu_info["exists"]:
        raise FileNotFoundError(f"Missing BLIND-C imu_params.yaml: {imu_info['path']}")
    for g, gs in imu_info["groups"].items():
        if not gs["present"] or gs["missing_keys"]:
            raise RuntimeError(f"Incomplete IMU params for group {g} in {imu_info['path']}: {gs}")

    out_root = pathlib.Path(matrix["out_root"])
    batch_log_dir = out_root / "_batch_logs"
    record_startup_digests(out_root, prelock_info, bin_info, imu_info, args.matrix)
    generate_runtime_configs(jobs, matrix, imu_params_by_group)
    batch_log_dir.mkdir(parents=True, exist_ok=True)

    run_jobs = []
    for j in jobs:
        hp = pathlib.Path(j["out_dir"]) / "health.json"
        if args.skip_healthy and hp.exists():
            try:
                if json.loads(hp.read_text()).get("healthy") is True:
                    print(f"[SKIP] {j['job_id']} already healthy", flush=True)
                    continue
            except Exception:
                pass
        run_jobs.append(j)

    print(
        f"Starting BLIND batch (OFFLINE): {len(run_jobs)}/{len(jobs)} jobs "
        f"(slot_max={slot_max}, max_parallel={max_parallel})",
        flush=True,
    )
    print(f"  binary sha256 OK: {bin_info['actual_sha256']}  {bin_info['path']}", flush=True)
    print(f"  prelock status:   {prelock_info['status']}", flush=True)

    t_start = time.monotonic()
    stop_flag = threading.Event()
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_parallel) as ex:
        futs = [ex.submit(execute_with_retry, j, matrix, slot_max, stop_flag) for j in run_jobs]
        for fut in concurrent.futures.as_completed(futs):
            results.append(fut.result())

    order_map = {j["job_id"]: i for i, j in enumerate(run_jobs)}
    results.sort(key=lambda r: order_map.get(r["job_id"], 999999))

    wall_total = round(time.monotonic() - t_start, 1)
    n_ok = sum(1 for r in results if r.get("healthy"))
    ts = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    log_path = batch_log_dir / f"blind_batch_{ts}.json"
    summary_payload = {
        "host": matrix.get("host", "9950x"),
        "mode": "offline",
        "slot_max": slot_max,
        "prelock_check": prelock_info,
        "binary_check": bin_info,
        "imu_params_sha256": imu_info.get("sha256"),
        "wall_total_s": wall_total,
        "n_total": len(run_jobs),
        "n_healthy": n_ok,
        "results": results,
    }
    log_path.write_text(json.dumps(summary_payload, indent=2, ensure_ascii=False) + "\n")
    (batch_log_dir / "latest_health.json").write_text(
        json.dumps(summary_payload, indent=2, ensure_ascii=False) + "\n"
    )
    print(f"BLIND batch finished: {n_ok}/{len(run_jobs)} healthy in {wall_total}s -> {log_path}", flush=True)
    if n_ok != len(run_jobs):
        sys.exit(2)


if __name__ == "__main__":
    main()
