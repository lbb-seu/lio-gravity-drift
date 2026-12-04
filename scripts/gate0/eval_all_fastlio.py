#!/usr/bin/env python3
"""Evaluate all 5 FAST-LIO2 single-factor ablations + baseline sanity check."""
import csv
import json
import math
import pathlib
import numpy as np

GT_PATH = pathlib.Path("/workspace/results/bunker/ground_truth/20260720_151037-enu-positions.txt")
BASE_TUM = pathlib.Path("/workspace/results/bunker/20261110T123823+0800-fastlio2-20260720_151037/trajectory.tum")
OUT_ROOT = pathlib.Path("/workspace/work/paper-gate0/fastlio2-ablations")

RUNS = [
    ("baseline_ref", BASE_TUM, None),
    ("exp_E_extrinsic_est", OUT_ROOT / "runs/exp_E/trajectory.tum", OUT_ROOT / "runs/exp_E"),
    ("exp_T_neg_m003", OUT_ROOT / "runs/exp_T_neg/trajectory.tum", OUT_ROOT / "runs/exp_T_neg"),
    ("exp_T_pos_p003", OUT_ROOT / "runs/exp_T_pos/trajectory.tum", OUT_ROOT / "runs/exp_T_pos"),
    ("exp_V1_voxel1m", OUT_ROOT / "runs/exp_V1/trajectory.tum", OUT_ROOT / "runs/exp_V1"),
    ("exp_B1_blind1m", OUT_ROOT / "runs/exp_B1/trajectory.tum", OUT_ROOT / "runs/exp_B1"),
]


def quat_to_zyx_deg(q):
    x, y, z, w = q
    n = math.sqrt(x*x + y*y + z*z + w*w)
    x, y, z, w = x/n, y/n, z/n, w/n
    R20 = 2*(x*z - y*w)
    R21 = 2*(y*z + x*w)
    R22 = 1 - 2*(x*x + y*y)
    R10 = 2*(x*y + z*w)
    R00 = 1 - 2*(y*y + z*z)
    pitch = math.asin(max(-1.0, min(1.0, -R20)))
    roll = math.atan2(R21, R22)
    yaw = math.atan2(R10, R00)
    tilt = math.acos(max(-1.0, min(1.0, R22)))
    return math.degrees(roll), math.degrees(pitch), math.degrees(yaw), math.degrees(tilt)


def associate(est_t, gt_t, max_dt=0.05):
    idx = np.searchsorted(gt_t, est_t)
    pairs = []
    for i, t in enumerate(est_t):
        bj, bdt = None, max_dt + 1.0
        for c in (idx[i] - 1, idx[i]):
            if 0 <= c < len(gt_t):
                dt = abs(gt_t[c] - t)
                if dt < bdt:
                    bdt, bj = dt, c
        if bj is not None and bdt <= max_dt:
            pairs.append((bdt, i, bj))
    pairs.sort()
    ui, uj, m = set(), set(), []
    for _, i, j in pairs:
        if i not in ui and j not in uj:
            ui.add(i); uj.add(j); m.append((i, j))
    m.sort()
    return np.array([x[0] for x in m], dtype=int), np.array([x[1] for x in m], dtype=int)


def eval_tum(tum_path, gt_t, gt_p):
    arr = np.loadtxt(tum_path, dtype=float)
    if arr.ndim == 1:
        arr = arr.reshape(1, -1)
    ei, gi = associate(arr[:, 0], gt_t, 0.05)
    P = arr[ei, 1:4]
    Q = gt_p[gi]
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H2 = Pc[:, :2].T @ Qc[:, :2]
    U, _, Vt = np.linalg.svd(H2)
    R2 = Vt.T @ U.T
    if np.linalg.det(R2) < 0:
        Vt[-1, :] *= -1
        R2 = Vt.T @ U.T
    Py = np.empty_like(P)
    Py[:, :2] = (R2 @ Pc[:, :2].T).T + Q[:, :2].mean(axis=0)
    Py[:, 2] = Pc[:, 2] + Q[:, 2].mean()
    dy = Py - Q
    H3 = Pc.T @ Qc
    U3, _, Vt3 = np.linalg.svd(H3)
    R3 = Vt3.T @ U3.T
    if np.linalg.det(R3) < 0:
        Vt3[-1, :] *= -1
        R3 = Vt3.T @ U3.T
    Ps = (R3 @ Pc.T).T + Q.mean(axis=0)
    ate = np.linalg.norm(Ps - Q, axis=1)
    r0, p0, y0, t0 = quat_to_zyx_deg(arr[0, 4:8])
    r1, p1, y1, t1 = quat_to_zyx_deg(arr[-1, 4:8])
    return {
        "poses": int(len(arr)),
        "matched": int(len(ei)),
        "yaw_z_rmse_m": float(np.sqrt(np.mean(dy[:, 2]**2))),
        "yaw_h_rmse_m": float(np.sqrt(np.mean(np.sum(dy[:, :2]**2, axis=1)))),
        "se3_ate_m": float(np.sqrt(np.mean(ate**2))),
        "raw_z_delta_m": float(arr[-1, 3] - arr[0, 3]),
        "z_end_minus_start_err_m": float((P[-1, 2] - P[0, 2]) - (Q[-1, 2] - Q[0, 2])),
        "start_roll_pitch_deg": [r0, p0],
        "end_roll_pitch_tilt_deg": [r1, p1, t1],
    }


def summarize_states_csv(run_dir):
    if run_dir is None:
        return None
    p = run_dir / "states.csv"
    if not p.exists():
        return None
    with open(p) as f:
        reader = csv.DictReader(f)
        cols = reader.fieldnames or []
        first_row = None
        last_row = None
        max_ba_norm = 0.0
        n = 0
        for row in reader:
            n += 1
            if first_row is None:
                first_row = row
            last_row = row
            if all(k in row for k in ("ba_x", "ba_y", "ba_z")):
                bn = math.sqrt(float(row["ba_x"])**2 + float(row["ba_y"])**2 + float(row["ba_z"])**2)
                if bn > max_ba_norm:
                    max_ba_norm = bn
    out = {"rows": n, "cols": cols, "max_ba_norm": max_ba_norm, "first": first_row, "last": last_row}
    # Check fastlio2.log for any extrinsic printouts
    logp = run_dir / "fastlio2.log"
    if logp.exists():
        ext_lines = [ln for ln in logp.read_text(errors="replace").splitlines() if "extrinsic" in ln.lower() or "offset_r" in ln.lower() or "r_il" in ln.lower()]
        out["extrinsic_log_lines_tail"] = ext_lines[-10:]
    return out


def main():
    gt = np.loadtxt(GT_PATH, dtype=float)
    gt_t, gt_p = gt[:, 0], gt[:, 1:4]
    summary = {"runs": {}}
    for name, tum_path, run_dir in RUNS:
        if not tum_path.exists():
            summary["runs"][name] = {"status": "missing"}
            continue
        res = eval_tum(tum_path, gt_t, gt_p)
        res["states_summary"] = summarize_states_csv(run_dir)
        summary["runs"][name] = res

    (OUT_ROOT / "ALL_SUMMARY.json").write_text(json.dumps(summary, indent=2) + "\n")

    lines = [
        "# FAST-LIO2 五组单因素对照实验汇总（Bunker 长包）",
        "",
        "| 实验 | 位姿数 | Yaw-only Z RMSE (m) | 原始 Z 变化 (m) | 末端 Roll / Pitch / Tilt (°) | SE(3) ATE (m) | Max ||b_a|| (m/s²) |",
        "| --- | ---: | ---: | ---: | --- | ---: | ---: |",
    ]
    for name, d in summary["runs"].items():
        if "poses" not in d:
            lines.append(f"| {name} | MISSING | - | - | - | - | - |")
            continue
        r1, p1, t1 = d["end_roll_pitch_tilt_deg"]
        ba = f"{d['states_summary']['max_ba_norm']:.2f}" if d.get("states_summary") and d["states_summary"].get("max_ba_norm") is not None else "-"
        lines.append(
            f"| {name} | {d['poses']} | {d['yaw_z_rmse_m']:.2f} | {d['raw_z_delta_m']:+.1f} | "
            f"{r1:.2f} / {p1:.2f} / {t1:.2f} | {d['se3_ate_m']:.2f} | {ba} |"
        )
    (OUT_ROOT / "ALL_REPORT.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)


if __name__ == "__main__":
    main()
