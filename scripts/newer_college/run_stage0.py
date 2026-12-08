#!/usr/bin/env python3
"""Stage 0 smoke test for Newer College 10 sequences (first 300 frames, Host: 9950x).

Uses frozen binary /project/ws_iev2/devel/lib/fast_lio/fastlio_mapping and configs/blind/nc_c0.yaml
through /project/scripts/common/slot.sh with SLOT_MAX=2.
Checks ONLY pipeline health (rc, eff, coverage, NaN, timestamp monotonicity/alignment). NEVER reads GT.
"""
import concurrent.futures
import hashlib
import json
import math
import os
import pathlib
import subprocess
import sys

import numpy as np

VIEW_ROOT = pathlib.Path("/mnt/nvme/newer_college_view")
OUT_ROOT = pathlib.Path("/project/outputs/blind/prep/newer_college/stage0")
CFG = pathlib.Path("/project/configs/blind/nc_c0.yaml")
LAUNCH = pathlib.Path("/project/configs/odyssey/fastlio2_odyssey.launch")
RUNNER = pathlib.Path("/project/scripts/newer_college/run_nc_offline.py")
SLOT_SH = pathlib.Path("/project/scripts/common/slot.sh")
FROZEN_BIN = pathlib.Path("/project/ws_iev2/devel/lib/fast_lio/fastlio_mapping")
EXPECTED_SHA256 = "677924b5b53ac78db87c568ee9c26d4e10f71d841fe93d6898ce2b5ebc093b3d"

SEQS = [
    "cloister", "math-hard", "math-medium",
    "mine-easy", "mine-hard", "mine-medium",
    "park", "quad-easy", "quad-medium", "quad-hard",
]


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_tum_and_states(out_dir: pathlib.Path) -> dict:
    tum = out_dir / "trajectory.tum"
    states = out_dir / "states.csv"
    res = {"tum_exists": tum.exists(), "tum_rows": 0, "tum_has_nan": False, "tum_monotonic": False,
           "states_exists": states.exists(), "states_rows": 0, "states_has_nan": False}
    if tum.exists() and tum.stat().st_size > 0:
        arr = np.loadtxt(tum, dtype=np.float64)
        if arr.ndim == 1:
            arr = arr[None, :]
        res["tum_rows"] = int(len(arr))
        res["tum_has_nan"] = bool(not np.all(np.isfinite(arr)))
        res["tum_monotonic"] = bool(len(arr) <= 1 or np.all(np.diff(arr[:, 0]) > 0))
    if states.exists() and states.stat().st_size > 0:
        with open(states, "r") as fh:
            lines = [l.strip() for l in fh if l.strip()]
        # Skip header if non-numeric
        rows = []
        for l in lines:
            parts = l.replace(",", " ").split()
            try:
                vals = [float(x) for x in parts]
                rows.append(vals)
            except ValueError:
                continue
        if rows:
            sarr = np.array(rows, dtype=np.float64)
            res["states_rows"] = int(len(sarr))
            res["states_has_nan"] = bool(not np.all(np.isfinite(sarr)))
    return res


def run_one(idx: int, seq: str, max_scans: int) -> dict:
    out_dir = OUT_ROOT / seq
    out_dir.mkdir(parents=True, exist_ok=True)
    port = 14200 + idx
    env = os.environ.copy()
    env["SLOT_MAX"] = "2"
    env["OMP_NUM_THREADS"] = "4"

    cmd = [
        str(SLOT_SH),
        "bash", "-lc",
        f"source /opt/ros/noetic/setup.bash && source /project/ws_iev2/devel/setup.bash && "
        f"python3 {RUNNER} --offline --algo fastlio2 --seq {seq} --imu m300 "
        f"--port {port} --max-scans {max_scans} --data-dir {VIEW_ROOT} "
        f"--out {out_dir} --config {CFG} --launch {LAUNCH}"
    ]
    log_path = out_dir / "stage0_runner.log"
    with open(log_path, "w") as lf:
        proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)

    rc = int(proc.returncode)
    meta = json.loads((out_dir / "run_meta.json").read_text()) if (out_dir / "run_meta.json").exists() else {}
    pump = json.loads((out_dir / "pump_stats.json").read_text()) if (out_dir / "pump_stats.json").exists() else {}
    chk = check_tum_and_states(out_dir)

    scans_sent = int(pump.get("scans_sent", meta.get("pump_scans", 0)))
    odom_rx = int(pump.get("odom_received", meta.get("pump_odom", 0)))
    cov = round(odom_rx / scans_sent, 4) if scans_sent > 0 else 0.0
    has_nan = bool((not meta.get("all_finite", True)) or chk["tum_has_nan"] or chk["states_has_nan"])

    row = {
        "sequence": seq,
        "port": port,
        "rc": rc,
        "max_scans": max_scans,
        "scans_sent": scans_sent,
        "odom_received": odom_rx,
        "tum_rows": chk["tum_rows"],
        "states_rows": chk["states_rows"],
        "coverage": cov,
        "eff_rate": pump.get("eff_rate"),
        "pump_wall_s": pump.get("wall_s"),
        "runner_wall_s": meta.get("wall_s"),
        "skipped_scans": pump.get("skipped_scans", 0),
        "timeout_count": pump.get("timeout_count", 0),
        "imu_init_done": pump.get("imu_init_done", False),
        "has_nan": has_nan,
        "tum_monotonic": chk["tum_monotonic"],
    }
    print(
        f"[stage0] {seq:12s} rc={rc} scans={scans_sent} odom={odom_rx} cov={cov:.3f} "
        f"eff={row['eff_rate']}x skip={row['skipped_scans']} to={row['timeout_count']} "
        f"nan={has_nan} mono={chk['tum_monotonic']}",
        flush=True,
    )
    return row


def main():
    actual_sha = sha256_file(FROZEN_BIN)
    if actual_sha != EXPECTED_SHA256:
        raise RuntimeError(f"Frozen binary sha256 mismatch: {actual_sha} != {EXPECTED_SHA256}")

    max_scans = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    OUT_ROOT.mkdir(parents=True, exist_ok=True)

    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_one, i, s, max_scans) for i, s in enumerate(SEQS)]
        for fut in futs:
            rows.append(fut.result())

    rows.sort(key=lambda r: SEQS.index(r["sequence"]))
    summary = {
        "host": "9950x",
        "binary": str(FROZEN_BIN),
        "binary_sha256": actual_sha,
        "config": str(CFG),
        "max_scans": max_scans,
        "slot_max": 2,
        "results": rows,
    }
    (OUT_ROOT / "stage0_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote {OUT_ROOT / 'stage0_summary.json'}", flush=True)


if __name__ == "__main__":
    main()
