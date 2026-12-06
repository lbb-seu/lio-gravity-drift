#!/usr/bin/env python3
"""E4-4: Bias observability test (PRELOCK_E4.md).

Injects constant Delta_b in {(+0.1, 0), (-0.1, 0), (0, +0.1), (0, -0.1)} m/s^2
into m300 accelerometer (body x or y) with LIO poses unchanged.
Uses difference d_hat = b_hat(inj) - b_hat(base) to cancel unknown true b_eff.

Locked criteria (PRELOCK_E4.md):
  (a) At end of first 3 turns (|Delta_psi| >= 90 deg within 30 s):
      ||d_hat - Delta_b|| <= 0.02 m/s^2 AND within 3-sigma.
      (Both Beltway1 and ParkingGarage1 participate!)
  (b) In 30 s segments, Spearman rho between all-pairs heading excitation
      J = (1/M) sum_{u<v} 4 sin^2((psi_v - psi_u)/2) and
      Delta_I_b = sum_u tr(P_b_post^{-1} - P_b_pre^{-1}) >= 0.6.
      (Both Beltway1 and ParkingGarage1 participate!)
  (c) Beltway1 only: single turns with |Delta_psi| in [150, 210] deg have
      median Delta_I_b >= median Delta_I_b of [80, 100] deg turns.
  Verdict:
    - All (a)(b)(c) -> SUPPORT
    - (a) <= 0.05 m/s^2 and rho >= 0.3 and (c) not reversed -> PARTIAL
    - (a) > 0.05 m/s^2 or rho < 0.3 or (c) reversed -> FALSIFIED
"""

from __future__ import annotations

import json
import sys
from typing import Any, Dict, List, Optional, Tuple
import numpy as np

sys.path.insert(0, "/project/scripts/e4")
sys.path.insert(0, "/project/scripts/gauge")

from e4_common import (
    E3_C0_ROOT,
    OUT_E4_ROOT,
    load_m300_imu,
    load_states_poses,
    run_observer_offline,
)
from observer_core import ObserverConfig


def spearman_rho(x: np.ndarray, y: np.ndarray) -> float:
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if len(x) < 3 or np.std(x) < 1e-15 or np.std(y) < 1e-15:
        return float("nan")
    rx = np.argsort(np.argsort(x)).astype(np.float64)
    ry = np.argsort(np.argsort(y)).astype(np.float64)
    # Average ranks for ties
    for arr, r in ((x, rx), (y, ry)):
        vals, inv, cnts = np.unique(arr, return_inverse=True, return_counts=True)
        if np.any(cnts > 1):
            for idx_v, c in enumerate(cnts):
                if c > 1:
                    mask = inv == idx_v
                    r[mask] = np.mean(r[mask])
    return float(np.corrcoef(rx, ry)[0, 1])


def detect_sequential_turns(
    t: np.ndarray,
    psi_unwrap: np.ndarray,
    min_deg: float = 90.0,
    max_dur_s: float = 30.0,
) -> List[Tuple[int, int, float]]:
    """Detect sequential non-overlapping turns with |Delta_psi| >= min_deg within max_dur_s."""
    turns = []
    n = len(t)
    start_search = 0
    while start_search < n - 1:
        found = None
        for j in range(start_search + 1, n):
            # Look back within max_dur_s from j (and >= start_search)
            best_i = None
            best_ang = 0.0
            for i in range(j - 1, start_search - 1, -1):
                if t[j] - t[i] > max_dur_s:
                    break
                ang = abs(np.rad2deg(psi_unwrap[j] - psi_unwrap[i]))
                if ang >= min_deg and ang > best_ang:
                    best_ang = ang
                    best_i = i
            if best_i is not None:
                found = (best_i, j, best_ang)
                break
        if found is None:
            break
        turns.append(found)
        start_search = found[1]
    return turns


def detect_single_turn_bouts(
    t: np.ndarray,
    psi_unwrap: np.ndarray,
    rate_thresh_deg_s: float = 3.0,
) -> List[Tuple[int, int, float]]:
    """Detect discrete turning bouts where |dpsi/dt| exceeds threshold, merging small gaps."""
    dt = np.diff(t)
    dpsi_deg = np.rad2deg(np.diff(psi_unwrap))
    rate = np.abs(dpsi_deg / np.maximum(dt, 1e-6))
    turning = rate >= rate_thresh_deg_s

    # Fill 1-window gaps inside a turn of the same sign
    bouts = []
    i = 0
    n_seg = len(turning)
    while i < n_seg:
        if not turning[i]:
            i += 1
            continue
        sgn = np.sign(dpsi_deg[i])
        j = i + 1
        while j < n_seg:
            if turning[j] and np.sign(dpsi_deg[j]) == sgn:
                j += 1
            elif j + 1 < n_seg and turning[j + 1] and np.sign(dpsi_deg[j + 1]) == sgn:
                j += 2
            else:
                break
        # Bout spans window indices [i, j] (inclusive)
        ang = abs(np.rad2deg(psi_unwrap[j] - psi_unwrap[i]))
        bouts.append((i, j, ang))
        i = j
    return bouts


def eval_seq_rep(
    seq: str,
    rep: int,
    imu_data: tuple,
    cfg: Optional[ObserverConfig] = None,
) -> Dict[str, Any]:
    imu_t, imu_acc, imu_gyr = imu_data
    states_csv = E3_C0_ROOT / seq / f"rep{rep}" / "states.csv"
    pose_t, pose_R, pose_p = load_states_poses(states_csv)

    cfg_use = cfg or ObserverConfig()
    base_ests = run_observer_offline(imu_t, imu_acc, imu_gyr, pose_t, pose_R, pose_p, cfg_use)
    t_win = np.array([e.stamp for e in base_ests])
    psi_raw = np.array([e.diag["yaw_c"] for e in base_ests])
    psi_u = np.unwrap(psi_raw)
    b_base = np.array([e.b for e in base_ests])
    th_base = np.array([e.theta for e in base_ests])
    Pb_base = np.array([e.Pb for e in base_ests])

    # Per-window bias information increment: tr(P_b_post^{-1} - P_b_pre^{-1})
    dI_win = np.array([
        float(np.trace(np.linalg.inv(e.diag["P_b_post"]) - np.linalg.inv(e.diag["P_b_pre"])))
        for e in base_ests
    ])

    # Detect first 3 sequential turns (|Delta_psi| >= 90 deg within 30 s)
    turns3 = detect_sequential_turns(t_win, psi_u, min_deg=90.0, max_dur_s=30.0)
    idx_after3 = turns3[2][1] if len(turns3) >= 3 else (len(t_win) - 1)
    idx_before1 = max(0, turns3[0][0] - 1) if len(turns3) >= 1 else 0

    # (a) Inject 4 bias cases
    inj_cases = [
        ("bx_p01", np.array([0.1, 0.0, 0.0])),
        ("bx_m01", np.array([-0.1, 0.0, 0.0])),
        ("by_p01", np.array([0.0, 0.1, 0.0])),
        ("by_m01", np.array([0.0, -0.1, 0.0])),
    ]
    inj_results = {}
    max_err_3turns = 0.0
    max_z_3turns = 0.0
    straight_contam_list = []
    post3_contam_list = []

    for cname, db3 in inj_cases:
        db2 = db3[:2]
        acc_inj = imu_acc + db3[None, :]
        inj_ests = run_observer_offline(imu_t, acc_inj, imu_gyr, pose_t, pose_R, pose_p, cfg_use)
        b_inj = np.array([e.b for e in inj_ests])
        th_inj = np.array([e.theta for e in inj_ests])

        d_hat = b_inj - b_base
        e3 = d_hat[idx_after3] - db2
        err_norm = float(np.linalg.norm(e3))
        Pb3 = Pb_base[idx_after3]
        sigma3 = np.sqrt(np.diag(Pb3))
        z_axes = [float(abs(e3[k]) / sigma3[k]) for k in range(2)]
        maha3 = float(np.sqrt(e3 @ np.linalg.inv(Pb3) @ e3))

        # Supplemental: tilt contamination before turn 1 vs after turn 3
        th_diff_deg = np.rad2deg(np.linalg.norm(th_inj - th_base, axis=1))
        straight_c = float(np.median(th_diff_deg[: max(1, idx_before1 + 1)]))
        post3_c = float(th_diff_deg[idx_after3])
        straight_contam_list.append(straight_c)
        post3_contam_list.append(post3_c)

        max_err_3turns = max(max_err_3turns, err_norm)
        max_z_3turns = max(max_z_3turns, max(z_axes))

        inj_results[cname] = {
            "d_hat_at_3turns": d_hat[idx_after3].tolist(),
            "err_norm_at_3turns": err_norm,
            "sigma_at_3turns": sigma3.tolist(),
            "z_axes_at_3turns": z_axes,
            "maha_at_3turns": maha3,
            "end_err_norm": float(np.linalg.norm(d_hat[-1] - db2)),
            "straight_tilt_contam_deg": straight_c,
            "post3_tilt_contam_deg": post3_c,
        }

    # (b) 30 s segments: all-pairs J vs Delta_I_b
    t0 = t_win[0]
    seg_J = []
    seg_dI = []
    seg_idx = 0
    while t0 + seg_idx * 30.0 < t_win[-1]:
        ts = t0 + seg_idx * 30.0
        te = ts + 30.0
        mask = (t_win >= ts) & (t_win < te)
        idxs = np.where(mask)[0]
        if len(idxs) >= 2:
            psis = psi_u[idxs]
            # All pairs u < v
            diffs = psis[:, None] - psis[None, :]
            iu = np.triu_indices(len(psis), k=1)
            J_val = float(np.mean(4.0 * np.sin(0.5 * diffs[iu]) ** 2))
            dI_val = float(np.sum(dI_win[idxs]))
            seg_J.append(J_val)
            seg_dI.append(dI_val)
        seg_idx += 1

    rho_b = spearman_rho(np.array(seg_J), np.array(seg_dI))

    # (c) Single turns: [80, 100] deg vs [150, 210] deg
    bouts = detect_single_turn_bouts(t_win, psi_u, rate_thresh_deg_s=3.0)
    turns_90 = []
    turns_180 = []
    for i, j, ang in bouts:
        dI_bout = float(np.sum(dI_win[i : j + 1]))
        if 80.0 <= ang <= 100.0:
            turns_90.append({"i": i, "j": j, "ang_deg": ang, "dI_b": dI_bout})
        elif 150.0 <= ang <= 210.0:
            turns_180.append({"i": i, "j": j, "ang_deg": ang, "dI_b": dI_bout})

    med_90 = float(np.median([x["dI_b"] for x in turns_90])) if turns_90 else None
    med_180 = float(np.median([x["dI_b"] for x in turns_180])) if turns_180 else None

    return {
        "seq": seq,
        "rep": rep,
        "n_windows": len(t_win),
        "n_turns_90deg_detected": len(turns3),
        "turns3_indices": turns3[:3],
        "idx_after3": int(idx_after3),
        "t_after3_rel_s": float(t_win[idx_after3] - t_win[0]),
        "max_err_at_3turns": max_err_3turns,
        "max_z_at_3turns": max_z_3turns,
        "straight_tilt_contam_deg_mean": float(np.mean(straight_contam_list)),
        "post3_tilt_contam_deg_mean": float(np.mean(post3_contam_list)),
        "inj_cases": inj_results,
        "n_30s_segments": len(seg_J),
        "spearman_rho": rho_b,
        "seg_J": seg_J,
        "seg_dI": seg_dI,
        "all_bouts_deg": [round(b[2], 1) for b in bouts],
        "turns_80_100": turns_90,
        "turns_150_210": turns_180,
        "med_dI_80_100": med_90,
        "med_dI_150_210": med_180,
    }


def run_e4_4(cfg: Optional[ObserverConfig] = None) -> Dict[str, Any]:
    bw_imu = load_m300_imu("Beltway1")
    pg_imu = load_m300_imu("ParkingGarage1")

    bw_reps = [eval_seq_rep("Beltway1", r, bw_imu, cfg) for r in (1, 2, 3)]
    pg_reps = [eval_seq_rep("ParkingGarage1", r, pg_imu, cfg) for r in (1, 2, 3)]

    bw_max_err = max(r["max_err_at_3turns"] for r in bw_reps)
    bw_max_z = max(r["max_z_at_3turns"] for r in bw_reps)
    bw_rho = float(np.mean([r["spearman_rho"] for r in bw_reps]))
    bw_med90 = float(np.mean([r["med_dI_80_100"] for r in bw_reps if r["med_dI_80_100"] is not None])) if any(r["med_dI_80_100"] is not None for r in bw_reps) else None
    bw_med180 = float(np.mean([r["med_dI_150_210"] for r in bw_reps if r["med_dI_150_210"] is not None])) if any(r["med_dI_150_210"] is not None for r in bw_reps) else None

    pg_max_err = max(r["max_err_at_3turns"] for r in pg_reps)
    pg_max_z = max(r["max_z_at_3turns"] for r in pg_reps)
    pg_rho = float(np.mean([r["spearman_rho"] for r in pg_reps]))

    all_max_err = max(bw_max_err, pg_max_err)
    all_max_z = max(bw_max_z, pg_max_z)
    min_rho = min(bw_rho, pg_rho)
    c_ok = (bw_med180 is not None and bw_med90 is not None and bw_med180 >= bw_med90)
    c_reversed = (bw_med180 is not None and bw_med90 is not None and bw_med180 < bw_med90)

    if (all_max_err <= 0.02) and (all_max_z <= 3.0) and (min_rho >= 0.6) and c_ok:
        verdict = "SUPPORT"
    elif (all_max_err > 0.05) or (min_rho < 0.3) or c_reversed:
        verdict = "FALSIFIED"
    elif (all_max_err <= 0.05) and (min_rho >= 0.3) and not c_reversed:
        verdict = "PARTIAL"
    else:
        verdict = "PARTIAL"

    return {
        "test": "E4-4",
        "Beltway1": {
            "max_err_at_3turns": bw_max_err,
            "max_z_at_3turns": bw_max_z,
            "spearman_rho_mean": bw_rho,
            "med_dI_80_100": bw_med90,
            "med_dI_150_210": bw_med180,
            "straight_tilt_contam_deg_mean": float(np.mean([r["straight_tilt_contam_deg_mean"] for r in bw_reps])),
            "post3_tilt_contam_deg_mean": float(np.mean([r["post3_tilt_contam_deg_mean"] for r in bw_reps])),
            "reps": bw_reps,
        },
        "ParkingGarage1": {
            "max_err_at_3turns": pg_max_err,
            "max_z_at_3turns": pg_max_z,
            "spearman_rho_mean": pg_rho,
            "straight_tilt_contam_deg_mean": float(np.mean([r["straight_tilt_contam_deg_mean"] for r in pg_reps])),
            "post3_tilt_contam_deg_mean": float(np.mean([r["post3_tilt_contam_deg_mean"] for r in pg_reps])),
            "reps": pg_reps,
        },
        "c_ok": c_ok,
        "c_reversed": c_reversed,
        "verdict": verdict,
    }


def main() -> None:
    out = run_e4_4(ObserverConfig())
    out_path = OUT_E4_ROOT / "e4_4.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    summary = {
        "test": out["test"],
        "Beltway1": {k: v for k, v in out["Beltway1"].items() if k != "reps"},
        "ParkingGarage1": {k: v for k, v in out["ParkingGarage1"].items() if k != "reps"},
        "c_ok": out["c_ok"],
        "verdict": out["verdict"],
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
