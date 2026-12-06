#!/usr/bin/env python3
"""Evaluate Neon-S (extrinsic_R = R_z(-0.38 deg)) vs Step 1 baseline (extrinsic_R = I).

- Reuses scripts/odyssey/eval_odyssey.py and scripts/step1/metrics_step1.py without modifying them.
- Never writes to outputs/step1/; baseline re-evaluations go to outputs/sens_extrinsic/baseline_eval/.
- Sens runs (body = m300) are evaluated with per-seq m300<-pose from outputs/eval_fix/calib_v3_<seq>.json.
- Step 1 runs (body = Ouster) are evaluated with configs/eval/odyssey_gt_cal.json if updated to final,
  otherwise R_rig(Ouster<-m300) @ R_seq(m300<-pose) from configs/eval/odyssey_rig_ouster_m300.json
  and outputs/eval_fix/calib_v3_<seq>.json.
"""
import hashlib
import json
import math
import pathlib
import sys
import numpy as np

PROJECT = pathlib.Path("/project")
sys.path.insert(0, str(PROJECT / "scripts/odyssey"))
sys.path.insert(0, str(PROJECT / "scripts/step1"))

import eval_odyssey
import metrics_step1

SEQS = ["Beltway1", "ParkingGarage1"]
CFGS = ["C0_base", "L050"]
REPS = [1, 2, 3]
DATA_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
STEP1_ROOT = PROJECT / "outputs/step1"
SENS_ROOT = PROJECT / "outputs/sens_extrinsic"

PRIMARY_METRICS = [
    ("yaw4dof_z_rmse_m", "eval", "m"),
    ("yaw4dof_xy_rmse_m", "eval", "m"),
    ("se3_ate_rmse_m", "eval", "m"),
]
SECONDARY_METRICS = [
    ("tilt_drift_rms_deg", "eval", "deg"),
    ("rpe_100m_m", "official", "m"),
]
ALL_METRICS = PRIMARY_METRICS + SECONDARY_METRICS


def sha256_file(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build_cal_files(cal_dir: pathlib.Path):
    cal_dir.mkdir(parents=True, exist_ok=True)
    m300_per_seq = {}
    ouster_per_seq = {}

    rig_path = PROJECT / "configs/eval/odyssey_rig_ouster_m300.json"
    rig_data = json.loads(rig_path.read_text())
    R_rig = np.array(rig_data["dR_rig"], dtype=np.float64)

    for seq in SEQS:
        v3_path = PROJECT / f"outputs/eval_fix/calib_v3_{seq}.json"
        v3 = json.loads(v3_path.read_text())
        R_mp = np.array(v3["m300_from_pose"]["after_gt_filter"]["dR"], dtype=np.float64)
        R_op_rig = R_rig @ R_mp
        m300_per_seq[seq] = {
            "sequence": seq,
            "qualified": True,
            "source": f"outputs/eval_fix/calib_v3_{seq}.json (m300_from_pose.after_gt_filter.dR)",
            "source_sha256": sha256_file(v3_path),
            "dR_cal": R_mp.tolist(),
        }
        ouster_per_seq[seq] = {
            "sequence": seq,
            "qualified": True,
            "source": f"configs/eval/odyssey_rig_ouster_m300.json @ outputs/eval_fix/calib_v3_{seq}.json (m300_from_pose)",
            "dR_cal": R_op_rig.tolist(),
        }

    cal_m300_path = cal_dir / "cal_m300_from_pose.json"
    cal_m300_path.write_text(json.dumps({
        "name": "sens_extrinsic_m300_from_pose",
        "convention": {"pose_map": "R_est_G = R_est_m300 @ R(m300<-pose)"},
        "per_seq": m300_per_seq,
    }, indent=2) + "\n")

    gt_cal_path = PROJECT / "configs/eval/odyssey_gt_cal.json"
    gt_cal_data = json.loads(gt_cal_path.read_text())
    ver = str(gt_cal_data.get("version", ""))
    if "final" in ver.lower() or "rig" in ver.lower() or "v3" in ver.lower():
        cal_ouster_path = gt_cal_path
        ouster_cal_source = f"configs/eval/odyssey_gt_cal.json (version={ver})"
    else:
        cal_ouster_path = cal_dir / "cal_rig_m300_from_pose.json"
        cal_ouster_path.write_text(json.dumps({
            "name": "sens_extrinsic_rig_m300_from_pose",
            "note": f"configs/eval/odyssey_gt_cal.json still at version={ver}; composed R_rig @ R_seq(m300<-pose)",
            "rig_source": "configs/eval/odyssey_rig_ouster_m300.json",
            "rig_sha256": sha256_file(rig_path),
            "convention": {"pose_map": "R_est_G = R_est_Ouster @ R_rig(Ouster<-m300) @ R_seq(m300<-pose)"},
            "per_seq": ouster_per_seq,
        }, indent=2) + "\n")
        ouster_cal_source = f"R_rig(configs/eval/odyssey_rig_ouster_m300.json) @ R_seq(m300<-pose) [odyssey_gt_cal.json version={ver}]"

    return cal_m300_path, cal_ouster_path, ouster_cal_source


def eval_one(seq: str, run_dir: pathlib.Path, out_dir: pathlib.Path, cal_path: pathlib.Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    eval_json = out_dir / "eval.json"
    off_json = out_dir / "official_metrics.json"
    eval_odyssey.DEFAULT_GT_CAL_PATH = cal_path
    ev = eval_odyssey.eval_run(
        DATA_DIR / seq,
        run_dir,
        algo="fastlio2",
        gt_cal="odyssey",
        out_json=eval_json,
    )
    off = metrics_step1.eval_official(
        seq,
        run_dir,
        data_dir=DATA_DIR,
        gt_cal="odyssey",
        cal_path=cal_path,
        out_json=off_json,
    )
    return ev, off


def stats(vals):
    arr = np.array(vals, dtype=np.float64)
    return {
        "values": [round(float(v), 6) for v in arr],
        "mean": round(float(arr.mean()), 6),
        "std": round(float(arr.std(ddof=1)), 6),
    }


def main():
    cal_m300_path, cal_ouster_path, ouster_cal_source = build_cal_files(SENS_ROOT / "cal")
    print(f"[eval] sens cal   : {cal_m300_path}", flush=True)
    print(f"[eval] base cal   : {cal_ouster_path} ({ouster_cal_source})", flush=True)

    run_matrix_path = SENS_ROOT / "run_matrix_summary.json"
    run_matrix = json.loads(run_matrix_path.read_text()) if run_matrix_path.exists() else {}

    comparison = {}
    per_run_records = {"baseline_I": {}, "sens_Rz_m038": {}}

    for cfg in CFGS:
        comparison[cfg] = {}
        per_run_records["baseline_I"][cfg] = {}
        per_run_records["sens_Rz_m038"][cfg] = {}
        for seq in SEQS:
            base_evals, base_offs = [], []
            sens_evals, sens_offs = [], []
            for rep in REPS:
                b_run = STEP1_ROOT / cfg / seq / f"rep{rep}"
                b_out = SENS_ROOT / "baseline_eval" / cfg / seq / f"rep{rep}"
                ev_b, off_b = eval_one(seq, b_run, b_out, cal_ouster_path)
                base_evals.append(ev_b)
                base_offs.append(off_b)

                s_run = SENS_ROOT / cfg / seq / f"rep{rep}"
                ev_s, off_s = eval_one(seq, s_run, s_run, cal_m300_path)
                sens_evals.append(ev_s)
                sens_offs.append(off_s)

            per_run_records["baseline_I"][cfg][seq] = [
                {
                    "rep": rep,
                    "eval_json": f"outputs/sens_extrinsic/baseline_eval/{cfg}/{seq}/rep{rep}/eval.json",
                    "official_metrics_json": f"outputs/sens_extrinsic/baseline_eval/{cfg}/{seq}/rep{rep}/official_metrics.json",
                    "coverage_pct": base_evals[i]["coverage_pct"],
                    "yaw4dof_z_rmse_m": base_evals[i]["yaw4dof_z_rmse_m"],
                    "yaw4dof_xy_rmse_m": base_evals[i]["yaw4dof_xy_rmse_m"],
                    "se3_ate_rmse_m": base_evals[i]["se3_ate_rmse_m"],
                    "tilt_drift_rms_deg": base_evals[i]["tilt_drift_rms_deg"],
                    "rpe_100m_m": base_offs[i]["rpe_100m_m"],
                }
                for i, rep in enumerate(REPS)
            ]
            per_run_records["sens_Rz_m038"][cfg][seq] = [
                {
                    "rep": rep,
                    "eval_json": f"outputs/sens_extrinsic/{cfg}/{seq}/rep{rep}/eval.json",
                    "official_metrics_json": f"outputs/sens_extrinsic/{cfg}/{seq}/rep{rep}/official_metrics.json",
                    "coverage_pct": sens_evals[i]["coverage_pct"],
                    "yaw4dof_z_rmse_m": sens_evals[i]["yaw4dof_z_rmse_m"],
                    "yaw4dof_xy_rmse_m": sens_evals[i]["yaw4dof_xy_rmse_m"],
                    "se3_ate_rmse_m": sens_evals[i]["se3_ate_rmse_m"],
                    "tilt_drift_rms_deg": sens_evals[i]["tilt_drift_rms_deg"],
                    "rpe_100m_m": sens_offs[i]["rpe_100m_m"],
                }
                for i, rep in enumerate(REPS)
            ]

            metrics_out = {}
            for m_key, m_src, unit in ALL_METRICS:
                b_vals = [d[m_key] for d in (base_evals if m_src == "eval" else base_offs)]
                s_vals = [d[m_key] for d in (sens_evals if m_src == "eval" else sens_offs)]
                b_st = stats(b_vals)
                s_st = stats(s_vals)
                diff = s_st["mean"] - b_st["mean"]
                rel_pct = (100.0 * diff / b_st["mean"]) if abs(b_st["mean"]) > 1e-12 else None
                pooled_std = math.sqrt(0.5 * (b_st["std"] ** 2 + s_st["std"] ** 2))
                z_base = (diff / b_st["std"]) if b_st["std"] > 1e-12 else None
                z_pooled = (diff / pooled_std) if pooled_std > 1e-12 else None
                metrics_out[m_key] = {
                    "category": "primary_extrinsic_invariant" if (m_key, m_src, unit) in PRIMARY_METRICS else "secondary_extrinsic_dependent",
                    "unit": unit,
                    "baseline_I": b_st,
                    "sens_Rz_m038": s_st,
                    "diff_sens_minus_base": round(diff, 6),
                    "rel_diff_pct": round(rel_pct, 3) if rel_pct is not None else None,
                    "diff_over_base_std": round(z_base, 3) if z_base is not None else None,
                    "pooled_std": round(pooled_std, 6),
                    "diff_over_pooled_std": round(z_pooled, 3) if z_pooled is not None else None,
                    "within_2pct": (abs(rel_pct) < 2.0) if rel_pct is not None else None,
                    "within_1sigma_base": (abs(z_base) <= 1.0) if z_base is not None else (abs(diff) < 1e-9),
                    "within_1sigma_pooled": (abs(z_pooled) <= 1.0) if z_pooled is not None else (abs(diff) < 1e-9),
                }
            comparison[cfg][seq] = metrics_out

    all_entries = [
        (cfg, seq, m_key, comparison[cfg][seq][m_key])
        for cfg in CFGS for seq in SEQS for m_key, _, _ in ALL_METRICS
    ]
    all_within_2pct = all(e[3]["within_2pct"] for e in all_entries)
    all_within_1sigma_base = all(e[3]["within_1sigma_base"] for e in all_entries)
    all_within_1sigma_pooled = all(e[3]["within_1sigma_pooled"] for e in all_entries)
    all_negligible = all((e[3]["within_2pct"] or e[3]["within_1sigma_pooled"]) for e in all_entries)
    max_abs_rel_pct = max(abs(e[3]["rel_diff_pct"]) for e in all_entries if e[3]["rel_diff_pct"] is not None)

    summary = {
        "experiment": "Neon-S: LIO extrinsic_R yaw sensitivity (+0.38 deg Ouster<-m300)",
        "host": "9950x",
        "extrinsic_R_convention": {
            "definition": "R_{IMU<-LiDAR} = R_{m300<-Ouster} (p_body_imu = offset_R_L_I * p_body_lidar + offset_T_L_I)",
            "code_evidence": [
                "/workspace/algorithms/fastlio2-covariance/src/FAST_LIO/src/laserMapping.cpp:214,810,836",
                "/project/algorithms/vag-fast-lio2/FAST_LIO/src/laserMapping.cpp:227,914,953",
                "/workspace/algorithms/fastlio2-covariance/src/FAST_LIO/include/common_lib.h:30 (row-major MAT_FROM_ARRAY)"
            ],
            "ouster_from_m300_yaw_deg": 0.38,
            "extrinsic_R_applied": "R_z(-0.38 deg), roll=0, pitch=0",
            "configs": [
                "configs/sens_extrinsic/C0_base.yaml",
                "configs/sens_extrinsic/L050.yaml"
            ],
        },
        "eval_calibrations": {
            "sens_Rz_m038": str(cal_m300_path.relative_to(PROJECT)),
            "baseline_I": str(cal_ouster_path.relative_to(PROJECT)),
            "baseline_I_source": ouster_cal_source,
        },
        "run_status": {
            "total": run_matrix.get("total", 12),
            "succeeded": run_matrix.get("succeeded"),
            "failed": run_matrix.get("failed"),
            "leftovers": run_matrix.get("leftovers"),
            "wall_total_s": run_matrix.get("wall_total_s"),
        },
        "verdict": {
            "all_within_2pct": all_within_2pct,
            "all_within_1sigma_base": all_within_1sigma_base,
            "all_within_1sigma_pooled": all_within_1sigma_pooled,
            "all_within_2pct_or_1sigma_pooled": all_negligible,
            "max_abs_rel_diff_pct": round(max_abs_rel_pct, 3),
        },
        "comparison": comparison,
        "per_run": per_run_records,
    }
    out_summary = SENS_ROOT / "summary.json"
    out_summary.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[eval] Wrote {out_summary}", flush=True)
    print(json.dumps(summary["verdict"], indent=2), flush=True)


if __name__ == "__main__":
    main()
