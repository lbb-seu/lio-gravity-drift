#!/usr/bin/env python3
"""Concurrency benchmark (4, 8, 12 parallel offline runs) on Beltway1 (Host: 9950x).

Measures single-run wall time, throughput, memory headroom, and result consistency
at N=4, 8, 12 concurrent ws_final + c0.yaml offline runs.
NOTE: N=8, 12 are for speed benchmarking only and do NOT change formal SLOT_MAX=4.
"""
import concurrent.futures
import json
import os
import pathlib
import subprocess
import sys
import threading
import time

import numpy as np

REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/offline/bench"
CFG_PATH = REPO / "configs/final/c0.yaml"
WS_FINAL_SETUP = "/project/ws_final/devel/setup.bash"
WS_FINAL_PKG = "/project/ws_final/src/FAST_LIO"
DATA_DIR = "/mnt/sata/datasets/odyssey"
SEQ = "Beltway1"


def mem_avail_mib() -> float:
    for line in pathlib.Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return round(int(line.split()[1]) / 1024.0, 1)
    return 0.0


def count_fastlio_procs() -> int:
    n = 0
    for d in os.listdir("/proc"):
        if d.isdigit():
            try:
                if pathlib.Path(f"/proc/{d}/comm").read_text().strip() == "fastlio_mapping":
                    n += 1
            except Exception:
                pass
    return n


def run_job(wave_dir: pathlib.Path, idx: int, port: int, stagger_s: float) -> dict:
    if stagger_s > 0:
        time.sleep(stagger_s)
    out_dir = wave_dir / f"job_{idx:02d}"
    out_dir.mkdir(parents=True, exist_ok=True)

    env = {
        k: v for k, v in os.environ.items()
        if not k.startswith("ROS_") and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH")
    }
    inner = (
        f"source {WS_FINAL_SETUP} && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{WS_FINAL_PKG}\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 /project/scripts/offline/run_odyssey_offline.py "
        f"--algo fastlio2 --seq {SEQ} --imu m300 --data-dir {DATA_DIR} "
        f"--port {port} --out {out_dir} --config {CFG_PATH} "
        f"--launch /project/configs/odyssey/fastlio2_odyssey.launch --offline"
    )
    t0 = time.monotonic()
    with open(out_dir / "runner.log", "w") as lf:
        p = subprocess.run(["bash", "-lc", inner], stdout=lf, stderr=subprocess.STDOUT, env=env)
    wall_ext = round(time.monotonic() - t0, 2)

    meta = json.loads((out_dir / "run_meta.json").read_text()) if (out_dir / "run_meta.json").exists() else {}
    return {
        "idx": idx,
        "port": port,
        "out_dir": str(out_dir),
        "rc": p.returncode,
        "wall_ext_s": wall_ext,
        "wall_s": meta.get("wall_s"),
        "pump_wall_s": meta.get("pump_wall_s"),
        "pump_eff_rate": meta.get("pump_eff_rate"),
        "odom_poses_dedup": meta.get("odom_poses_dedup"),
        "pump_timeouts": meta.get("pump_timeouts"),
        "all_finite": meta.get("all_finite"),
    }


def eval_job(row: dict) -> dict:
    out_dir = pathlib.Path(row["out_dir"])
    py_env = os.environ.copy()
    py_env["OMP_NUM_THREADS"] = "4"
    ev_rc = subprocess.run([
        "python3", "/project/scripts/odyssey/eval_odyssey.py",
        "--seq-dir", f"{DATA_DIR}/{SEQ}",
        "--run-dir", str(out_dir),
        "--algo", "fastlio2",
        "--gt-cal", "odyssey",
    ], env=py_env, stdout=subprocess.DEVNULL).returncode
    ev = json.loads((out_dir / "eval.json").read_text()) if (out_dir / "eval.json").exists() else {}
    row["eval_rc"] = ev_rc
    row["yaw4dof_xy_rmse_m"] = ev.get("yaw4dof_xy_rmse_m")
    row["yaw4dof_z_rmse_m"] = ev.get("yaw4dof_z_rmse_m")
    row["coverage_pct"] = ev.get("coverage_pct")
    return row


def run_wave(n_conc: int, base_port: int) -> dict:
    wave_dir = OUT_ROOT / f"c{n_conc}"
    wave_dir.mkdir(parents=True, exist_ok=True)
    mem0 = mem_avail_mib()
    if mem0 < 6144:
        raise RuntimeError(f"Low memory before c{n_conc}: {mem0} MiB")

    stop_mon = threading.Event()
    mon_stats = {"peak_fastlio": 0, "min_mem_mib": mem0, "peak_load1": 0.0}

    def monitor():
        while not stop_mon.is_set():
            nf = count_fastlio_procs()
            mm = mem_avail_mib()
            l1 = float(pathlib.Path("/proc/loadavg").read_text().split()[0])
            mon_stats["peak_fastlio"] = max(mon_stats["peak_fastlio"], nf)
            mon_stats["min_mem_mib"] = min(mon_stats["min_mem_mib"], mm)
            mon_stats["peak_load1"] = max(mon_stats["peak_load1"], l1)
            time.sleep(1.5)

    mt = threading.Thread(target=monitor, daemon=True)
    mt.start()
    print(f"[BENCH] Starting wave C{n_conc} ({n_conc}x {SEQ}, mem_avail={mem0} MiB)...", flush=True)
    t0 = time.monotonic()
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=n_conc) as ex:
        futs = [ex.submit(run_job, wave_dir, i + 1, base_port + i, i * 0.5) for i in range(n_conc)]
        for fut in concurrent.futures.as_completed(futs):
            rows.append(fut.result())
    wave_wall_s = round(time.monotonic() - t0, 2)
    stop_mon.set()
    mt.join(timeout=3.0)

    rows.sort(key=lambda r: r["idx"])
    # Evaluate all runs with OMP_NUM_THREADS=4 (up to 4 concurrent evals)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        rows = list(ex.map(eval_job, rows))

    walls = [r["wall_s"] for r in rows if r["wall_s"] is not None]
    pumps = [r["pump_wall_s"] for r in rows if r["pump_wall_s"] is not None]
    zs = [r["yaw4dof_z_rmse_m"] for r in rows if r["yaw4dof_z_rmse_m"] is not None]
    xys = [r["yaw4dof_xy_rmse_m"] for r in rows if r["yaw4dof_xy_rmse_m"] is not None]
    odoms = [r["odom_poses_dedup"] for r in rows]
    timeouts = sum(int(r["pump_timeouts"] or 0) for r in rows)
    all_ok = all(r["rc"] == 0 and r["eval_rc"] == 0 and r["all_finite"] for r in rows)

    info = {
        "concurrency": n_conc,
        "seq": SEQ,
        "all_ok": all_ok,
        "wave_wall_s": wave_wall_s,
        "throughput_runs_per_min": round(n_conc / (wave_wall_s / 60.0), 3),
        "wall_s_mean": round(float(np.mean(walls)), 2),
        "wall_s_min": round(float(np.min(walls)), 2),
        "wall_s_max": round(float(np.max(walls)), 2),
        "pump_wall_s_mean": round(float(np.mean(pumps)), 2),
        "z_mean_m": round(float(np.mean(zs)), 4),
        "z_std_m": round(float(np.std(zs)), 4),
        "z_min_m": round(float(np.min(zs)), 4),
        "z_max_m": round(float(np.max(zs)), 4),
        "xy_mean_m": round(float(np.mean(xys)), 4),
        "xy_std_m": round(float(np.std(xys)), 4),
        "odom_counts": odoms,
        "timeouts_total": timeouts,
        **mon_stats,
        "runs": rows,
    }
    print(
        f"[BENCH] Wave C{n_conc} DONE: ok={all_ok} peak_fastlio={info['peak_fastlio']} "
        f"wall={info['wall_s_mean']}s [{info['wall_s_min']}-{info['wall_s_max']}s] "
        f"wave={wave_wall_s}s ({info['throughput_runs_per_min']} runs/min) "
        f"Z={info['z_mean_m']}±{info['z_std_m']} XY={info['xy_mean_m']}±{info['xy_std_m']} "
        f"to={timeouts} min_mem={info['min_mem_mib']}MiB",
        flush=True,
    )
    return info


def main():
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    waves = {}
    for n_conc, base_port in [(4, 13701), (8, 13711), (12, 13721)]:
        waves[f"c{n_conc}"] = run_wave(n_conc, base_port)
        time.sleep(2.0)

    out_json = OUT_ROOT / "concurrency_bench.json"
    out_json.write_text(json.dumps({"host": "9950x", "seq": SEQ, "waves": waves}, indent=2) + "\n")
    print(f"Concurrency benchmark saved to {out_json}", flush=True)


if __name__ == "__main__":
    main()
