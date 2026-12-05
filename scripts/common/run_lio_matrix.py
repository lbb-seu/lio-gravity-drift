#!/usr/bin/env python3
"""Generic LIO batch runner for Odyssey experiments."""

import argparse
import concurrent.futures
import csv
import datetime
import difflib
import json
import os
import pathlib
import re
import shlex
import subprocess
import sys
import threading
import time
import yaml

ALLOWED_SEQS = {"Beltway1", "ParkingGarage1"}
DEFAULT_DATA_DIR = "/mnt/sata/datasets/odyssey"
EVAL_SCRIPT = "/project/scripts/odyssey/eval_odyssey.py"
METRICS_SCRIPT = "/project/scripts/step1/metrics_step1.py"
RUN_ODYSSEY_SCRIPT = "/project/scripts/odyssey/run_odyssey_ros.py"
SLOT_SCRIPT = "/project/scripts/common/slot.sh"

_KEY_RE = re.compile(r"^(\s*)([A-Za-z0-9_.-]+)\s*:(.*)$")
_EFF_RATE_RE = re.compile(r"eff_rate[=:\s]+([0-9]+(?:\.[0-9]+)?)")


def _format_yaml_value(val):
    """Format a Python scalar/list/dict as a single-line YAML value."""
    if isinstance(val, bool):
        return "true" if val else "false"
    if isinstance(val, (int, float)):
        return str(val)
    if isinstance(val, str):
        return json.dumps(val, ensure_ascii=False)
    return json.dumps(val, ensure_ascii=False)


def _split_inline_comment(rest: str) -> str:
    """Return any trailing inline comment (including leading spaces) from a YAML value tail."""
    in_single = False
    in_double = False
    escaped = False
    for idx, ch in enumerate(rest):
        if escaped:
            escaped = False
            continue
        if ch == "\\" and in_double:
            escaped = True
            continue
        if ch == "'" and not in_double:
            in_single = not in_single
        elif ch == '"' and not in_single:
            in_double = not in_double
        elif ch == "#" and not in_single and not in_double:
            if idx == 0 or rest[idx - 1].isspace():
                return "  " + rest[idx:].rstrip()
    return ""


def _validate_key_exists(data: dict, parts: list, key_path: str) -> None:
    """Ensure slash-separated key path exists in parsed YAML dict."""
    cur = data
    for part in parts[:-1]:
        if not isinstance(cur, dict) or part not in cur:
            raise KeyError(f"Override key path not found in base config: {key_path}")
        cur = cur[part]
    leaf = parts[-1]
    if not isinstance(cur, dict) or leaf not in cur:
        raise KeyError(f"Override key path not found in base config: {key_path}")
    if isinstance(cur[leaf], dict):
        raise ValueError(f"Override key path points to a mapping, not a value: {key_path}")


def _update_yaml_lines(lines: list, parts: list, value, insert_if_missing: bool = False) -> list:
    """Update a key path in raw YAML lines while preserving formatting and comments."""
    stack = []
    bracket_depth = 0
    parent_parts = parts[:-1]
    parent_indent = None
    child_indent = None
    last_child_idx = None
    parent_idx = None

    for idx, line in enumerate(lines):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue

        if bracket_depth == 0:
            m = _KEY_RE.match(line)
            if m:
                indent = len(m.group(1))
                key = m.group(2)
                rest = m.group(3)

                while stack and stack[-1][0] >= indent:
                    stack.pop()
                stack.append((indent, key))
                cur_path = [k for _, k in stack]

                if cur_path == parts:
                    comment = _split_inline_comment(rest)
                    new_line = f"{' ' * indent}{key}: {_format_yaml_value(value)}{comment}\n"
                    updated = list(lines)
                    updated[idx] = new_line
                    return updated

                if cur_path == parent_parts:
                    parent_indent = indent
                    parent_idx = idx
                    last_child_idx = idx
                elif parent_parts and len(cur_path) > len(parent_parts) and cur_path[:len(parent_parts)] == parent_parts:
                    if child_indent is None and len(cur_path) == len(parent_parts) + 1:
                        child_indent = indent
                    last_child_idx = idx
        elif parent_parts and len(stack) >= len(parent_parts) and [k for _, k in stack[:len(parent_parts)]] == parent_parts:
            last_child_idx = idx

        # Track multi-line [...] / {...} blocks outside comments.
        in_single = False
        in_double = False
        escaped = False
        for ch in line:
            if escaped:
                escaped = False
                continue
            if ch == "\\" and in_double:
                escaped = True
                continue
            if ch == "'" and not in_double:
                in_single = not in_single
            elif ch == '"' and not in_single:
                in_double = not in_double
            elif not in_single and not in_double:
                if ch == "#":
                    break
                if ch in "[{":
                    bracket_depth += 1
                elif ch in "]}":
                    bracket_depth = max(0, bracket_depth - 1)

    if insert_if_missing and parent_idx is not None:
        indent_spaces = child_indent if child_indent is not None else (parent_indent + 4)
        new_line = f"{' ' * indent_spaces}{parts[-1]}: {_format_yaml_value(value)}\n"
        updated = list(lines)
        insert_pos = (last_child_idx if last_child_idx is not None else parent_idx) + 1
        updated.insert(insert_pos, new_line)
        return updated

    raise KeyError(f"Could not locate key {'/'.join(parts)} in YAML")


def generate_run_config(base_cfg_path: pathlib.Path, overrides: dict, out_dir: pathlib.Path) -> tuple:
    """Generate <out>/config.yaml and <out>/config.diff from base_config and overrides."""
    if not base_cfg_path.is_file():
        raise FileNotFoundError(f"Base config not found: {base_cfg_path}")

    base_text = base_cfg_path.read_text(encoding="utf-8")
    base_data = yaml.safe_load(base_text)
    if not isinstance(base_data, dict):
        raise ValueError(f"Base config is not a YAML mapping: {base_cfg_path}")

    for key_path in overrides:
        parts = [p for p in key_path.split("/") if p]
        if not parts:
            raise ValueError(f"Invalid override key path: {key_path!r}")
        _validate_key_exists(base_data, parts, key_path)

    base_lines = base_text.splitlines(keepends=True)
    if base_lines and not base_lines[-1].endswith("\n"):
        base_lines[-1] += "\n"

    new_lines = list(base_lines)
    for key_path, val in overrides.items():
        parts = [p for p in key_path.split("/") if p]
        new_lines = _update_yaml_lines(new_lines, parts, val, insert_if_missing=False)

    diag_path = str(out_dir / "vag_diag.csv")
    if "vag" not in base_data or not isinstance(base_data["vag"], dict):
        raise KeyError(f"Missing 'vag' section in base config: {base_cfg_path}")
    new_lines = _update_yaml_lines(new_lines, ["vag", "diag_log_file"], diag_path, insert_if_missing=True)

    new_text = "".join(new_lines)
    # Sanity-check generated YAML.
    yaml.safe_load(new_text)

    out_dir.mkdir(parents=True, exist_ok=True)
    cfg_out = out_dir / "config.yaml"
    diff_out = out_dir / "config.diff"
    cfg_out.write_text(new_text, encoding="utf-8")

    diff_lines = list(
        difflib.unified_diff(
            base_lines,
            new_lines,
            fromfile=str(base_cfg_path),
            tofile=str(cfg_out),
        )
    )
    diff_out.write_text("".join(diff_lines), encoding="utf-8")
    return cfg_out, diff_out


def build_run_command(
    ws_setup: str,
    expect_pkg_path: str,
    seq: str,
    port: int,
    out_dir: pathlib.Path,
    rate: float,
    cfg_path: pathlib.Path,
) -> tuple:
    """Build the bash -lc command list and inner command string for a run."""
    ros_cmd = " ".join(
        [
            SLOT_SCRIPT,
            "python3",
            RUN_ODYSSEY_SCRIPT,
            "--algo",
            "fastlio2",
            "--seq",
            shlex.quote(seq),
            "--port",
            str(port),
            "--out",
            shlex.quote(str(out_dir)),
            "--rate",
            str(rate),
            "--config",
            shlex.quote(str(cfg_path)),
        ]
    )
    inner = (
        f"source /opt/ros/noetic/setup.bash && "
        f"source {shlex.quote(ws_setup)} && "
        f'[ "$(rospack find fast_lio)" = {shlex.quote(expect_pkg_path)} ] && '
        f"{ros_cmd}"
    )
    return ["bash", "-lc", inner], inner


def _find_fastlio_pids(out_str: str) -> list:
    """Find PIDs of fastlio_mapping processes whose /proc/<pid>/cmdline contains out_str."""
    pids = []
    for entry in os.listdir("/proc"):
        if not entry.isdigit():
            continue
        pid = int(entry)
        try:
            raw = pathlib.Path(f"/proc/{pid}/cmdline").read_bytes()
        except OSError:
            continue
        cmdline = raw.replace(b"\x00", b" ").decode("utf-8", errors="replace")
        if out_str in cmdline and "fastlio_mapping" in cmdline:
            pids.append(pid)
    return pids


def _read_proc_ticks_and_rss_mb(pid: int) -> tuple:
    """Read (cpu_ticks, rss_mb) for a PID from /proc/<pid>/stat and status."""
    stat_text = pathlib.Path(f"/proc/{pid}/stat").read_text(encoding="utf-8", errors="replace")
    rparen = stat_text.rfind(")")
    if rparen == -1:
        raise ValueError(f"Malformed stat for pid {pid}")
    fields = stat_text[rparen + 2 :].split()
    utime = int(fields[11])
    stime = int(fields[12])

    rss_kb = 0.0
    status_text = pathlib.Path(f"/proc/{pid}/status").read_text(encoding="utf-8", errors="replace")
    for line in status_text.splitlines():
        if line.startswith("VmRSS:"):
            parts = line.split()
            if len(parts) >= 2:
                rss_kb = float(parts[1])
            break
    return utime + stime, rss_kb / 1024.0


def _read_loadavg() -> tuple:
    """Read (load1, load5, load15) from /proc/loadavg."""
    parts = pathlib.Path("/proc/loadavg").read_text(encoding="utf-8").split()
    return parts[0], parts[1], parts[2]


def _sample_resources(proc: subprocess.Popen, out_dir: pathlib.Path, stop_evt: threading.Event) -> None:
    """Sample fastlio_mapping CPU% and RSS every 5s into <out>/resource.csv."""
    res_path = out_dir / "resource.csv"
    out_str = str(out_dir)
    clk_tck = float(os.sysconf("SC_CLK_TCK"))
    prev = {}

    with res_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["timestamp", "pid", "cpu_pct", "rss_mb", "load1", "load5", "load15"])
        f.flush()

        while not stop_evt.is_set() and proc.poll() is None:
            now = time.monotonic()
            ts = datetime.datetime.now().isoformat(timespec="seconds")
            try:
                load1, load5, load15 = _read_loadavg()
            except OSError:
                load1, load5, load15 = "", "", ""

            for pid in _find_fastlio_pids(out_str):
                try:
                    ticks, rss_mb = _read_proc_ticks_and_rss_mb(pid)
                except (OSError, ValueError, IndexError):
                    continue
                if pid in prev:
                    prev_t, prev_ticks = prev[pid]
                    dt = now - prev_t
                    cpu_pct = (100.0 * (ticks - prev_ticks) / clk_tck / dt) if dt > 0 else 0.0
                else:
                    cpu_pct = 0.0
                prev[pid] = (now, ticks)
                writer.writerow([ts, pid, f"{cpu_pct:.2f}", f"{rss_mb:.2f}", load1, load5, load15])
                f.flush()

            stop_evt.wait(5.0)


def _parse_last_eff_rate(player_log: pathlib.Path):
    """Return the last eff_rate float from player.log, or None if missing."""
    if not player_log.is_file():
        return None
    text = player_log.read_text(encoding="utf-8", errors="replace")
    matches = _EFF_RATE_RE.findall(text)
    return float(matches[-1]) if matches else None


def _compute_health(out_dir: pathlib.Path) -> dict:
    """Evaluate run health and write <out>/health.json."""
    eff_rate = _parse_last_eff_rate(out_dir / "player.log")
    eff_rate_ok = eff_rate is not None and eff_rate >= 1.48

    eval_path = out_dir / "eval.json"
    eval_data = json.loads(eval_path.read_text(encoding="utf-8")) if eval_path.is_file() else {}
    coverage_pct = eval_data.get("coverage_pct")
    coverage_ok = coverage_pct is not None and float(coverage_pct) >= 99.5
    all_finite = bool(eval_data.get("all_finite", False))

    fastlio_log = out_dir / "fastlio2.log"
    vag_enabled = False
    if fastlio_log.is_file():
        vag_enabled = "[VAG] Enabled" in fastlio_log.read_text(encoding="utf-8", errors="replace")

    healthy = bool(eff_rate_ok and coverage_ok and all_finite and vag_enabled)
    health = {
        "eff_rate": eff_rate,
        "eff_rate_ok": eff_rate_ok,
        "coverage_pct": coverage_pct,
        "coverage_ok": coverage_ok,
        "all_finite": all_finite,
        "vag_enabled": vag_enabled,
        "healthy": healthy,
    }
    (out_dir / "health.json").write_text(json.dumps(health, indent=2) + "\n", encoding="utf-8")
    return health


def _summarize_resources(res_path: pathlib.Path) -> tuple:
    """Return (cpu_peak, cpu_mean, rss_peak_mb) from resource.csv."""
    if not res_path.is_file():
        return "", "", ""
    cpus = []
    rss_vals = []
    with res_path.open("r", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                cpus.append(float(row["cpu_pct"]))
                rss_vals.append(float(row["rss_mb"]))
            except (KeyError, ValueError):
                continue
    if not cpus:
        return "", "", ""
    return f"{max(cpus):.2f}", f"{sum(cpus) / len(cpus):.2f}", f"{max(rss_vals):.2f}"


def _build_summary_row(run: dict, out_dir: pathlib.Path, start_time: str, end_time: str) -> dict:
    """Collect summary.csv row for one run."""
    eval_path = out_dir / "eval.json"
    health_path = out_dir / "health.json"
    eval_data = json.loads(eval_path.read_text(encoding="utf-8")) if eval_path.is_file() else {}
    health_data = json.loads(health_path.read_text(encoding="utf-8")) if health_path.is_file() else {}
    cpu_peak, cpu_mean, rss_peak = _summarize_resources(out_dir / "resource.csv")

    return {
        "name": run["name"],
        "seq": run["seq"],
        "overrides": json.dumps(run.get("overrides", {}), ensure_ascii=False),
        "eff_rate": health_data.get("eff_rate", ""),
        "coverage": eval_data.get("coverage_pct", ""),
        "healthy": health_data.get("healthy", ""),
        "cpu_peak": cpu_peak,
        "cpu_mean": cpu_mean,
        "rss_peak_mb": rss_peak,
        "start_time": start_time,
        "end_time": end_time,
    }


def _execute_run(
    run: dict,
    port: int,
    matrix: dict,
    parallel: int,
    dry_run: bool,
) -> dict:
    """Generate config, optionally execute LIO + post-processing, and return summary row."""
    name = run["name"]
    seq = run["seq"]
    overrides = run.get("overrides", {})
    base_cfg = pathlib.Path(run.get("base_config") or matrix["base_config"])
    out_root = pathlib.Path(matrix["out_root"])
    out_dir = out_root / name
    rate = float(matrix.get("rate", 1.5))
    data_dir = str(matrix.get("data_dir", DEFAULT_DATA_DIR))

    cfg_path, diff_path = generate_run_config(base_cfg, overrides, out_dir)
    cmd_list, inner_cmd = build_run_command(
        ws_setup=matrix["ws_setup"],
        expect_pkg_path=matrix["expect_pkg_path"],
        seq=seq,
        port=port,
        out_dir=out_dir,
        rate=rate,
        cfg_path=cfg_path,
    )

    eval_file = out_dir / "eval.json"
    if dry_run:
        status = "SKIP (eval.json exists)" if eval_file.is_file() else "DRY-RUN"
        print(f"[{name}] ({status}) config={cfg_path} diff={diff_path}")
        print(f"  SLOT_MAX={parallel} SLOT_MAX_PROCS={parallel} bash -lc {shlex.quote(inner_cmd)}")
        return {}

    if eval_file.is_file():
        print(f"[{name}] skipping: {eval_file} already exists", flush=True)
        if not (out_dir / "health.json").is_file():
            _compute_health(out_dir)
        return _build_summary_row(run, out_dir, "", "")

    env = os.environ.copy()
    env["SLOT_MAX"] = str(parallel)
    env["SLOT_MAX_PROCS"] = str(parallel)

    start_time = datetime.datetime.now().isoformat(timespec="seconds")
    proc = subprocess.Popen(cmd_list, env=env)
    stop_evt = threading.Event()
    sampler = threading.Thread(target=_sample_resources, args=(proc, out_dir, stop_evt), daemon=True)
    sampler.start()
    rc = proc.wait()
    stop_evt.set()
    sampler.join(timeout=5.0)
    end_time = datetime.datetime.now().isoformat(timespec="seconds")

    if rc != 0:
        raise RuntimeError(f"Run {name} failed with exit code {rc}")

    subprocess.run(
        [
            "python3",
            EVAL_SCRIPT,
            "--seq-dir",
            str(pathlib.Path(data_dir) / seq),
            "--run-dir",
            str(out_dir),
            "--algo",
            "fastlio2",
        ],
        check=True,
    )
    subprocess.run(
        [
            "python3",
            METRICS_SCRIPT,
            "--seq",
            seq,
            "--run-dir",
            str(out_dir),
            "--data-dir",
            data_dir,
        ],
        check=True,
    )
    _compute_health(out_dir)
    return _build_summary_row(run, out_dir, start_time, end_time)


def validate_matrix(matrix: dict, only_names=None) -> list:
    """Validate matrix schema, sequence names, and port uniqueness; return selected (idx, run)."""
    required_top = ("base_config", "ws_setup", "expect_pkg_path", "out_root", "port_base", "runs")
    for field in required_top:
        if field not in matrix:
            raise ValueError(f"Missing required matrix field: {field}")

    runs = matrix["runs"]
    if not isinstance(runs, list) or not runs:
        raise ValueError("Matrix 'runs' must be a non-empty list")

    port_base = int(matrix["port_base"])
    seen_names = set()
    seen_ports = set()
    indexed_runs = []

    for idx, run in enumerate(runs):
        name = run.get("name")
        seq = run.get("seq")
        if not name or not isinstance(name, str):
            raise ValueError(f"Run at index {idx} missing valid 'name'")
        if name in seen_names:
            raise ValueError(f"Duplicate run name: {name}")
        seen_names.add(name)

        if seq not in ALLOWED_SEQS:
            raise ValueError(f"Run '{name}' has invalid seq '{seq}'; allowed: {sorted(ALLOWED_SEQS)}")

        port = port_base + idx
        if port in seen_ports:
            raise ValueError(f"Duplicate port assigned: {port}")
        seen_ports.add(port)
        indexed_runs.append((idx, port, run))

    if only_names is not None:
        unknown = set(only_names) - seen_names
        if unknown:
            raise ValueError(f"Unknown run name(s) in --only: {sorted(unknown)}")
        only_set = set(only_names)
        indexed_runs = [(idx, port, run) for idx, port, run in indexed_runs if run["name"] in only_set]

    return indexed_runs


def main() -> int:
    parser = argparse.ArgumentParser(description="Run a matrix of LIO Odyssey experiments.")
    parser.add_argument("matrix", type=pathlib.Path, help="Path to matrix JSON file")
    parser.add_argument("--parallel", type=int, default=4, help="Max concurrent runs (default: 4)")
    parser.add_argument("--dry-run", action="store_true", help="Generate configs/diffs and print commands only")
    parser.add_argument("--only", type=str, default=None, help="Comma-separated run names to execute")
    args = parser.parse_args()

    if args.parallel < 1:
        raise ValueError("--parallel must be >= 1")

    matrix = json.loads(args.matrix.read_text(encoding="utf-8"))
    only_names = [s.strip() for s in args.only.split(",") if s.strip()] if args.only else None
    selected = validate_matrix(matrix, only_names=only_names)

    if args.dry_run:
        for _, port, run in selected:
            _execute_run(run, port, matrix, args.parallel, dry_run=True)
        return 0

    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.parallel) as pool:
        future_map = {
            pool.submit(_execute_run, run, port, matrix, args.parallel, False): run["name"]
            for _, port, run in selected
        }
        for fut in concurrent.futures.as_completed(future_map):
            rows.append(fut.result())

    order = {run["name"]: idx for idx, _, run in selected}
    rows.sort(key=lambda r: order[r["name"]])

    out_root = pathlib.Path(matrix["out_root"])
    out_root.mkdir(parents=True, exist_ok=True)
    summary_path = out_root / "summary.csv"
    fieldnames = [
        "name",
        "seq",
        "overrides",
        "eff_rate",
        "coverage",
        "healthy",
        "cpu_peak",
        "cpu_mean",
        "rss_peak_mb",
        "start_time",
        "end_time",
    ]
    with summary_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    return 0


if __name__ == "__main__":
    sys.exit(main())
