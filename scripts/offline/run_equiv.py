#!/usr/bin/env python3
"""Equivalence & determinism validation for offline bag_pump vs 1.5x replay (Host: 9950x).

Runs ws_final (sha256 b3f81269...) with configs/final/c0.yaml on Beltway1 and ParkingGarage1:
  - Offline x 3 per sequence via SLOT_MAX=4 /project/scripts/common/slot.sh
  - Compares against verified 1.5x replay x 3 in outputs/ie2/C0_main_M and C0_main_PG
  - Checks PRELOCK_IE3S gate: Z diff <= 3%, XY diff <= 8%, frames >= replay
  - Checks bit-for-bit determinism across offline x 3
"""
import concurrent.futures
import hashlib
import json
import math
import os
import pathlib
import subprocess
import sys
import time

import numpy as np

REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/offline/equiv"
REPLAY_ROOT = REPO / "outputs/ie2"
CFG_PATH = REPO / "configs/final/c0.yaml"
WS_FINAL_SETUP = "/project/ws_final/devel/setup.bash"
WS_FINAL_PKG = "/project/ws_final/src/FAST_LIO"
WS_FINAL_BIN = REPO / "ws_final/devel/lib/fast_lio/fastlio_mapping"
EXPECTED_SHA_PREFIX = "b3f81269"
DATA_DIR = "/mnt/sata/datasets/odyssey"


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_one(job: dict) -> dict:
    out_dir = OUT_ROOT / job["group"] / job["tag"]
    out_dir.mkdir(parents=True, exist_ok=True)

    env = {
        k: v for k, v in os.environ.items()
        if not k.startswith("ROS_") and k not in ("CMAKE_PREFIX_PATH", "PYTHONPATH", "LD_LIBRARY_PATH")
    }
    env["SLOT_MAX"] = "4"
    env["SLOT_MAX_PROCS"] = "6"
    env["SLOT_MIN_MEM_MIB"] = "6144"

    inner = (
        f"source {WS_FINAL_SETUP} && "
        f"pkg=$(rospack find fast_lio) && "
        f"[ \"$pkg\" = \"{WS_FINAL_PKG}\" ] || {{ echo \"BAD rospack: $pkg\" >&2; exit 42; }} && "
        f"exec python3 /project/scripts/offline/run_odyssey_offline.py "
        f"--algo fastlio2 --seq {job['seq']} --imu m300 --data-dir {DATA_DIR} "
        f"--port {job['port']} --out {out_dir} --config {CFG_PATH} "
        f"--launch /project/configs/odyssey/fastlio2_odyssey.launch --offline"
    )
    t0 = time.monotonic()
    with open(out_dir / "slot_runner.log", "w") as lf:
        p = subprocess.run(["/project/scripts/common/slot.sh", "bash", "-lc", inner],
                           stdout=lf, stderr=subprocess.STDOUT, env=env)
    slot_wall_s = round(time.monotonic() - t0, 2)

    py_env = os.environ.copy()
    py_env["OMP_NUM_THREADS"] = "4"
    eval_rc = subprocess.run([
        "python3", "/project/scripts/odyssey/eval_odyssey.py",
        "--seq-dir", f"{DATA_DIR}/{job['seq']}",
        "--run-dir", str(out_dir),
        "--algo", "fastlio2",
        "--gt-cal", "odyssey",
    ], env=py_env, stdout=subprocess.DEVNULL).returncode

    off_rc = subprocess.run([
        "python3", "/project/scripts/step1/metrics_step1.py",
        "--seq", job["seq"],
        "--run-dir", str(out_dir),
        "--gt-cal", "odyssey",
    ], env=py_env, stdout=subprocess.DEVNULL).returncode

    meta = json.loads((out_dir / "run_meta.json").read_text()) if (out_dir / "run_meta.json").exists() else {}
    ev = json.loads((out_dir / "eval.json").read_text()) if (out_dir / "eval.json").exists() else {}
    off = json.loads((out_dir / "official_metrics.json").read_text()) if (out_dir / "official_metrics.json").exists() else {}

    tum_p = out_dir / "trajectory.tum"
    states_p = out_dir / "states.csv"
    lb = sum(1 for l in (out_dir / "fastlio2.log").read_text(errors="ignore").splitlines()
             if "loop back" in l.lower()) if (out_dir / "fastlio2.log").exists() else 0

    res = {
        **job,
        "out_dir": str(out_dir),
        "rc": p.returncode,
        "eval_rc": eval_rc,
        "off_rc": off_rc,
        "slot_wall_s": slot_wall_s,
        "wall_s": meta.get("wall_s"),
        "pump_wall_s": meta.get("pump_wall_s"),
        "pump_eff_rate": meta.get("pump_eff_rate"),
        "pump_scans": meta.get("pump_scans"),
        "pump_odom": meta.get("pump_odom"),
        "pump_timeouts": meta.get("pump_timeouts"),
        "odom_poses_dedup": meta.get("odom_poses_dedup"),
        "n_assoc": ev.get("n_assoc"),
        "coverage_pct": ev.get("coverage_pct"),
        "yaw4dof_xy_rmse_m": ev.get("yaw4dof_xy_rmse_m"),
        "yaw4dof_z_rmse_m": ev.get("yaw4dof_z_rmse_m"),
        "rpe_100m_m": off.get("rpe_100m_m"),
        "tilt_drift_max_deg": ev.get("tilt_drift_max_deg"),
        "all_finite": meta.get("all_finite"),
        "loop_back_warnings": lb,
        "tum_sha256": sha256_file(tum_p) if tum_p.exists() else None,
        "states_sha256": sha256_file(states_p) if states_p.exists() else None,
        "states_lines": sum(1 for _ in open(states_p)) if states_p.exists() else 0,
    }
    print(
        f"[EQUIV] {job['job_id']:18s} rc={p.returncode} wall={res['wall_s']}s pump={res['pump_wall_s']}s "
        f"eff={res['pump_eff_rate']}x odom={res['odom_poses_dedup']} to={res['pump_timeouts']} "
        f"xy={res['yaw4dof_xy_rmse_m']} z={res['yaw4dof_z_rmse_m']} cov={res['coverage_pct']}%",
        flush=True,
    )
    return res


def load_replay_group(group: str):
    rows = []
    for rep in ("rep1", "rep2", "rep3"):
        d = REPLAY_ROOT / group / rep
        meta = json.loads((d / "run_meta.json").read_text())
        ev = json.loads((d / "eval.json").read_text())
        off = json.loads((d / "official_metrics.json").read_text()) if (d / "official_metrics.json").exists() else {}
        rows.append({
            "rep": rep,
            "dir": str(d),
            "wall_s": meta["wall_s"],
            "odom_poses_dedup": meta["odom_poses_dedup"],
            "n_assoc": ev["n_assoc"],
            "coverage_pct": ev["coverage_pct"],
            "yaw4dof_xy_rmse_m": ev["yaw4dof_xy_rmse_m"],
            "yaw4dof_z_rmse_m": ev["yaw4dof_z_rmse_m"],
            "rpe_100m_m": off.get("rpe_100m_m"),
            "tum_sha256": sha256_file(d / "trajectory.tum"),
        })
    return rows


def max_tum_diff(p1: pathlib.Path, p2: pathlib.Path):
    a1 = np.loadtxt(p1)
    a2 = np.loadtxt(p2)
    if a1.shape != a2.shape:
        return {"shape_match": False, "shape1": list(a1.shape), "shape2": list(a2.shape)}
    pos_diff = np.linalg.norm(a1[:, 1:4] - a2[:, 1:4], axis=1)
    t_diff = np.abs(a1[:, 0] - a2[:, 0])
    return {
        "shape_match": True,
        "max_pos_diff_m": round(float(pos_diff.max()), 6),
        "mean_pos_diff_m": round(float(pos_diff.mean()), 6),
        "max_t_diff_s": round(float(t_diff.max()), 9),
    }


def main():
    bin_sha = sha256_file(WS_FINAL_BIN)
    assert bin_sha.startswith(EXPECTED_SHA_PREFIX), f"Unexpected ws_final sha256: {bin_sha}"
    cfg_sha = sha256_file(CFG_PATH)
    OUT_ROOT.mkdir(parents=True, exist_ok=True)

    jobs = []
    port = 13601
    for rep in (1, 2, 3):
        jobs.append({"job_id": f"C0_main_M_rep{rep}", "group": "C0_main_M", "tag": f"rep{rep}", "seq": "Beltway1", "port": port})
        port += 1
        jobs.append({"job_id": f"C0_main_PG_rep{rep}", "group": "C0_main_PG", "tag": f"rep{rep}", "seq": "ParkingGarage1", "port": port})
        port += 1

    print(f"Starting equivalence validation: 6 offline runs (ws_final sha={bin_sha[:12]}, SLOT_MAX=4)", flush=True)
    t_all = time.monotonic()
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_one, j) for j in jobs]
        for fut in concurrent.futures.as_completed(futs):
            results.append(fut.result())

    results.sort(key=lambda r: (r["group"], r["tag"]))

    summary = {
        "host": "9950x",
        "ws_final_bin": str(WS_FINAL_BIN),
        "ws_final_sha256": bin_sha,
        "config": str(CFG_PATH),
        "config_sha256": cfg_sha,
        "total_wall_s": round(time.monotonic() - t_all, 2),
        "groups": {},
        "all_pass": True,
    }

    for group, seq in [("C0_main_M", "Beltway1"), ("C0_main_PG", "ParkingGarage1")]:
        off_rows = [r for r in results if r["group"] == group]
        rep_rows = load_replay_group(group)

        off_z = [r["yaw4dof_z_rmse_m"] for r in off_rows]
        rep_z = [r["yaw4dof_z_rmse_m"] for r in rep_rows]
        off_xy = [r["yaw4dof_xy_rmse_m"] for r in off_rows]
        rep_xy = [r["yaw4dof_xy_rmse_m"] for r in rep_rows]
        off_frames = [r["odom_poses_dedup"] for r in off_rows]
        rep_frames = [r["odom_poses_dedup"] for r in rep_rows]
        off_wall = [r["wall_s"] for r in off_rows]
        rep_wall = [r["wall_s"] for r in rep_rows]
        off_pump_wall = [r["pump_wall_s"] for r in off_rows]

        z_mean_off, z_mean_rep = float(np.mean(off_z)), float(np.mean(rep_z))
        xy_mean_off, xy_mean_rep = float(np.mean(off_xy)), float(np.mean(rep_xy))
        z_diff_pct = abs(z_mean_off - z_mean_rep) / max(abs(z_mean_rep), 1e-9) * 100.0
        xy_diff_pct = abs(xy_mean_off - xy_mean_rep) / max(abs(xy_mean_rep), 1e-9) * 100.0
        frames_ok = min(off_frames) >= max(rep_frames)
        timeouts_total = sum(int(r["pump_timeouts"] or 0) for r in off_rows)

        tum_shas = [r["tum_sha256"] for r in off_rows]
        states_shas = [r["states_sha256"] for r in off_rows]
        bit_exact_tum = len(set(tum_shas)) == 1
        bit_exact_states = len(set(states_shas)) == 1
        pair_12 = max_tum_diff(pathlib.Path(off_rows[0]["out_dir"]) / "trajectory.tum",
                               pathlib.Path(off_rows[1]["out_dir"]) / "trajectory.tum")
        pair_13 = max_tum_diff(pathlib.Path(off_rows[0]["out_dir"]) / "trajectory.tum",
                               pathlib.Path(off_rows[2]["out_dir"]) / "trajectory.tum")

        gate_pass = (
            all(r["rc"] == 0 and r["eval_rc"] == 0 and r["all_finite"] and r["loop_back_warnings"] == 0 for r in off_rows)
            and z_diff_pct <= 3.0
            and xy_diff_pct <= 8.0
            and frames_ok
        )
        if not gate_pass:
            summary["all_pass"] = False

        summary["groups"][group] = {
            "seq": seq,
            "replay_source": str(REPLAY_ROOT / group),
            "offline_runs": off_rows,
            "replay_runs": rep_rows,
            "z_mean_offline_m": round(z_mean_off, 4),
            "z_mean_replay_m": round(z_mean_rep, 4),
            "z_diff_pct": round(z_diff_pct, 3),
            "xy_mean_offline_m": round(xy_mean_off, 4),
            "xy_mean_replay_m": round(xy_mean_rep, 4),
            "xy_diff_pct": round(xy_diff_pct, 3),
            "frames_offline": off_frames,
            "frames_replay": rep_frames,
            "frames_ok": frames_ok,
            "timeouts_total": timeouts_total,
            "wall_s_offline_mean": round(float(np.mean(off_wall)), 2),
            "pump_wall_s_offline_mean": round(float(np.mean(off_pump_wall)), 2),
            "wall_s_replay_mean": round(float(np.mean(rep_wall)), 2),
            "speedup_vs_replay1p5x": round(float(np.mean(rep_wall)) / float(np.mean(off_wall)), 3),
            "bit_exact_tum": bit_exact_tum,
            "bit_exact_states": bit_exact_states,
            "tum_sha256s": tum_shas,
            "pairwise_diff_12": pair_12,
            "pairwise_diff_13": pair_13,
            "gate_pass": gate_pass,
        }

    out_json = OUT_ROOT / "equiv_summary.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Equivalence summary written to {out_json} (all_pass={summary['all_pass']})", flush=True)
    for g, info in summary["groups"].items():
        print(
            f"  {g}: Z {info['z_mean_offline_m']:.4f} vs {info['z_mean_replay_m']:.4f} ({info['z_diff_pct']:.2f}% <=3%), "
            f"XY {info['xy_mean_offline_m']:.4f} vs {info['xy_mean_replay_m']:.4f} ({info['xy_diff_pct']:.2f}% <=8%), "
            f"frames={info['frames_offline']} vs {info['frames_replay']}, "
            f"wall={info['wall_s_offline_mean']}s vs {info['wall_s_replay_mean']}s ({info['speedup_vs_replay1p5x']}x), "
            f"bit_exact={info['bit_exact_tum']} pass={info['gate_pass']}",
            flush=True,
        )
    if not summary["all_pass"]:
        sys.exit(2)


if __name__ == "__main__":
    main()
