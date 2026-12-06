#!/usr/bin/env python3
"""VAG-final one-shot test-set evaluator & pre-registered verdict generator.

Host: 9950x (container lio-lab, /project).
Follows locked PREREG_TEST_VAGFINAL.md (sha256 18fae6808d193b53872a42c3508f93fb1a17e8362d127490d2106a901950a6a9).
Reuses existing modules (eval_odyssey.py, official_metrics_ref.py, judge_vs1.py) without modifying them.
Outputs:
  - outputs/final/test_summary.json
  - outputs/final/test_summary.md
"""
import hashlib
import json
import os
import pathlib
import sys
from typing import Any, Dict, List, Optional

os.environ.setdefault("OMP_NUM_THREADS", "4")

import numpy as np

REPO = pathlib.Path("/project")
OUT_ROOT = REPO / "outputs/final"
PRELOCK_MD = REPO / "experiments/vag-stable/prelock/PREREG_TEST_VAGFINAL.md"
PRELOCK_SHA = REPO / "experiments/vag-stable/prelock/PREREG_TEST_VAGFINAL.sha256"
HT2_CAL_JSON = OUT_ROOT / "ht2_eval_cal.json"
HT2_CAL_PER_SEQ_JSON = OUT_ROOT / "ht2_gt_cal_per_seq.json"
FREEZE_MANIFEST = OUT_ROOT / "freeze_manifest.json"
HEALTH_JSON = OUT_ROOT / "_batch_logs/latest_health.json"

ODYSSEY_DIR = pathlib.Path("/mnt/sata/datasets/odyssey")
BOREAS_VIEW_DIR = pathlib.Path("/mnt/sata/datasets/boreas-rt-view")
GT_FALLBACK_DIR = pathlib.Path("/workspace/work/paper-odyssey/gt_reconstructed")

sys.path.insert(0, str(REPO / "scripts/odyssey"))
sys.path.insert(0, str(REPO / "scripts/step1"))
sys.path.insert(0, str(REPO / "scripts/vs1"))

import eval_odyssey as eo  # noqa: E402
import official_metrics_ref as omr  # noqa: E402
import judge_vs1 as j1  # noqa: E402

SEQS = [
    {
        "seq_short": "HT2",
        "seq_name": "HighwayTunnel2",
        "data_dir": ODYSSEY_DIR,
        "gt_cal": "odyssey",
        "label": "Odyssey HighwayTunnel2 (19.46 km)",
    },
    {
        "seq_short": "Boreas_tunnel",
        "seq_name": "boreas-2024-12-04-14-28",
        "data_dir": BOREAS_VIEW_DIR,
        "gt_cal": "none",
        "label": "Boreas-RT tunnel (boreas-2024-12-04-14-28, ~2.0 km)",
    },
]
CFGS = ["C0", "VAG_final"]
REPS = [1, 2, 3]

OLD_RECORDS = {
    "HT2": {
        "source": "experiments/highway-blind/REPORT.md & official_metrics_ours.json",
        "note": "单次、回放 1.3x、未修正外参（gt_cal=none）、旧版 VAG v2_lam050；HT2 上原 VAG 曾失控至 18°",
        "C0_old": {
            "yaw4dof_z_rmse_m": 924.3,
            "yaw4dof_z_end_err_m": -2808.4,
            "yaw4dof_xy_rmse_m": 119.5,
            "se3_ate_rmse_m": 111.8,
            "origin_aligned_ape_m": 1277.11,
            "rpe_100m_m": 0.64,
            "tilt_drift_end_deg": 22.29,
        },
        "VAG_old_L050": {
            "yaw4dof_z_rmse_m": 5.95,
            "yaw4dof_z_end_err_m": 12.5,
            "yaw4dof_xy_rmse_m": 140.7,
            "se3_ate_rmse_m": 140.8,
            "origin_aligned_ape_m": 556.46,
            "rpe_100m_m": 1.49,
            "tilt_drift_end_deg": 1.00,
        },
    },
    "Boreas_tunnel": {
        "source": "experiments/boreas-adapter/REPORT.md",
        "note": "单次、回放 1.0x、gravity_up.txt 口径、0.28 m 杆臂未修正、旧版 VAG λ=0.5 (L050)",
        "C0_old": {
            "yaw4dof_z_rmse_m": 5.32,
            "yaw4dof_z_end_err_m": -12.4,
            "yaw4dof_xy_rmse_m": 1.24,
            "se3_ate_rmse_m": 1.79,
            "tilt_drift_rms_deg": 1.17,
            "tilt_drift_end_deg": 1.45,
            "tilt_abs_rms_deg": 1.10,
        },
        "VAG_old_L050": {
            "yaw4dof_z_rmse_m": 1.36,
            "yaw4dof_z_end_err_m": -3.0,
            "yaw4dof_xy_rmse_m": 2.58,
            "se3_ate_rmse_m": 2.57,
            "tilt_drift_rms_deg": 1.75,
            "tilt_drift_end_deg": 0.07,
            "tilt_abs_rms_deg": 1.77,
        },
    },
}


def compute_official_metrics(
    seq_dir: pathlib.Path,
    tum_file: pathlib.Path,
    dR_cal: Optional[np.ndarray],
) -> Dict[str, Any]:
    lt = np.loadtxt(seq_dir / "metadata/lidar_timestamps.txt", dtype=np.int64) * 1e-9
    gf = seq_dir / "refsys/lidar_poses_ref.txt"
    if not gf.exists():
        gf = GT_FALLBACK_DIR / f"{seq_dir.name}_lidar_poses_ref.txt"
    P = np.loadtxt(gf).reshape(-1, 3, 4)
    n = min(len(lt), len(P))
    lt = lt[:n]
    P = P[:n]

    T = np.loadtxt(tum_file)
    if T.ndim == 1:
        T = T[None, :]
    idx = np.clip(np.searchsorted(lt, T[:, 0]), 1, n - 1)
    idx = np.where(np.abs(lt[idx - 1] - T[:, 0]) < np.abs(lt[idx] - T[:, 0]), idx - 1, idx)
    ok = np.abs(lt[idx] - T[:, 0]) < 0.02
    T = T[ok]
    idx = idx[ok]

    def H(R, p):
        M = np.eye(4)
        M[:3, :3] = R
        M[:3, 3] = p
        return M

    if dR_cal is not None:
        E = np.array([H(omr.q2R(t[4:8]) @ dR_cal, t[1:4]) for t in T])
    else:
        E = np.array([H(omr.q2R(t[4:8]), t[1:4]) for t in T])
    G = np.array([H(P[i, :, :3], P[i, :, 3]) for i in idx])
    E = np.linalg.inv(E[0]) @ E
    G = np.linalg.inv(G[0]) @ G

    ape_val = float(omr.ape(E, G))
    rpe_val = float(omr.rpe(E, G, delta=100.0))
    kitti_val = float(omr.kitti(E, G))
    return {
        "n_assoc": int(len(T)),
        "origin_aligned_ape_m": round(ape_val, 4),
        "rpe_100m_m": round(rpe_val, 4),
        "kitti_pct": round(kitti_val, 4),
    }


def agg(vals: List[float]) -> Dict[str, Any]:
    arr = np.array(vals, dtype=np.float64)
    return {
        "mean": round(float(np.mean(arr)), 4),
        "std": round(float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0, 4),
        "min": round(float(np.min(arr)), 4),
        "max": round(float(np.max(arr)), 4),
        "values": [round(float(x), 4) for x in vals],
    }


def main():
    sha_line = PRELOCK_SHA.read_text().strip()
    expected_sha = sha_line.split()[0]
    actual_sha = hashlib.sha256(PRELOCK_MD.read_bytes()).hexdigest()
    if expected_sha != actual_sha:
        raise RuntimeError(f"Prelock sha256 mismatch: {actual_sha} != {expected_sha}")

    freeze = json.loads(FREEZE_MANIFEST.read_text())
    ht2_cal = json.loads(HT2_CAL_JSON.read_text())
    if ht2_cal.get("qualified") is not True:
        raise RuntimeError("HT2 calibration did not pass qualification gates; apply fallback rule!")

    ht2_cal_per_seq = {
        "name": "odyssey_test_ht2",
        "version": ht2_cal["version"],
        "host": "9950x",
        "per_seq": {"HighwayTunnel2": ht2_cal},
    }
    HT2_CAL_PER_SEQ_JSON.write_text(json.dumps(ht2_cal_per_seq, indent=2) + "\n")
    ht2_cal_per_seq_sha = hashlib.sha256(HT2_CAL_PER_SEQ_JSON.read_bytes()).hexdigest()
    ht2_dR_cal = np.array(ht2_cal["dR_cal"], dtype=np.float64)

    # Point eval_odyssey's in-memory DEFAULT_GT_CAL_PATH to our HT2 wrapper
    eo.DEFAULT_GT_CAL_PATH = HT2_CAL_PER_SEQ_JSON

    health = json.loads(HEALTH_JSON.read_text()) if HEALTH_JSON.exists() else {}
    health_by_job = {r["job_id"]: r for r in health.get("results", [])}

    runs_out: Dict[str, Dict[str, List[Dict[str, Any]]]] = {}
    summary_out: Dict[str, Dict[str, Dict[str, Any]]] = {}

    for seq_info in SEQS:
        ss = seq_info["seq_short"]
        sn = seq_info["seq_name"]
        seq_dir = seq_info["data_dir"] / sn
        gt_cal = seq_info["gt_cal"]
        dR_cal = ht2_dR_cal if gt_cal == "odyssey" else None

        gt_t, p_gt, R_gt, p_gt_lvl, R_gt_lvl, R_level_gt, g_world_gt = eo.load_gt_leveled(
            seq_dir, gt_fallback_dir=GT_FALLBACK_DIR
        )
        v_gt = np.linalg.norm(np.gradient(p_gt_lvl, gt_t, axis=0), axis=1)

        runs_out[ss] = {}
        summary_out[ss] = {}

        for cfg in CFGS:
            rep_rows = []
            for rep in REPS:
                run_dir = OUT_ROOT / ss / cfg / f"rep{rep}"
                job_id = f"{ss.split('_')[0]}_{'VAG' if cfg == 'VAG_final' else 'C0'}_rep{rep}"

                ev = eo.eval_run(
                    seq_dir=seq_dir,
                    run_dir=run_dir,
                    algo="fastlio2",
                    gt_fallback_dir=GT_FALLBACK_DIR,
                    gt_cal=gt_cal,
                    out_json=run_dir / "eval.json",
                )
                off = compute_official_metrics(seq_dir, run_dir / "trajectory.tum", dR_cal=dR_cal)
                (run_dir / "official_metrics.json").write_text(json.dumps(off, indent=2) + "\n")

                psd = j1.compute_proxy_metrics_moving(run_dir, gt_t, v_gt)
                (run_dir / "psd_proxy.json").write_text(json.dumps(psd, indent=2) + "\n")

                hrec = health_by_job.get(job_id, {})
                row = {
                    "job_id": job_id,
                    "seq_short": ss,
                    "seq_name": sn,
                    "cfg": cfg,
                    "rep": rep,
                    "run_dir": str(run_dir),
                    "eff_rate": hrec.get("eff_rate"),
                    "coverage_pct": ev["coverage_pct"],
                    "n_assoc": ev["n_assoc"],
                    "n_gt": ev["n_gt"],
                    "dist_3d_m": ev["dist_3d_m"],
                    "yaw4dof_z_rmse_m": ev["yaw4dof_z_rmse_m"],
                    "yaw4dof_z_end_err_m": ev["yaw4dof_z_end_err_m"],
                    "yaw4dof_xy_rmse_m": ev["yaw4dof_xy_rmse_m"],
                    "se3_ate_rmse_m": ev["se3_ate_rmse_m"],
                    "origin_aligned_ape_m": off["origin_aligned_ape_m"],
                    "rpe_100m_m": off["rpe_100m_m"],
                    "kitti_pct": off["kitti_pct"],
                    "tilt_drift_max_deg": ev["tilt_drift_max_deg"],
                    "tilt_drift_rms_deg": ev["tilt_drift_rms_deg"],
                    "tilt_drift_end_deg": ev["tilt_drift_end_deg"],
                    "tilt_abs_rms_deg": ev["tilt_abs_rms_deg"],
                    "pitch_1p5_3p0_welch_pct": psd["pitch_1p5_3p0_welch_pct"],
                    "roll_1p5_3p0_welch_pct": psd["roll_1p5_3p0_welch_pct"],
                    "drot_mean_deg": psd["drot_mean_deg"],
                    "drot_max_deg": psd["drot_max_deg"],
                    "diverged": bool(ev["tilt_drift_max_deg"] > 5.0),
                    "gt_cal": gt_cal,
                }
                rep_rows.append(row)

            runs_out[ss][cfg] = rep_rows
            metric_keys = [
                "coverage_pct",
                "yaw4dof_z_rmse_m",
                "yaw4dof_z_end_err_m",
                "yaw4dof_xy_rmse_m",
                "se3_ate_rmse_m",
                "origin_aligned_ape_m",
                "rpe_100m_m",
                "kitti_pct",
                "tilt_drift_max_deg",
                "tilt_drift_rms_deg",
                "tilt_drift_end_deg",
                "tilt_abs_rms_deg",
                "pitch_1p5_3p0_welch_pct",
                "roll_1p5_3p0_welch_pct",
                "drot_mean_deg",
            ]
            sdict = {k: agg([r[k] for r in rep_rows]) for k in metric_keys}
            sdict["any_diverged"] = any(r["diverged"] for r in rep_rows)
            sdict["n_diverged"] = sum(1 for r in rep_rows if r["diverged"])
            summary_out[ss][cfg] = sdict

    vag_diverged_runs = []
    c0_diverged_runs = []
    for ss in ["HT2", "Boreas_tunnel"]:
        for r in runs_out[ss]["VAG_final"]:
            if r["diverged"]:
                vag_diverged_runs.append(r["job_id"])
        for r in runs_out[ss]["C0"]:
            if r["diverged"]:
                c0_diverged_runs.append(r["job_id"])

    primary_by_seq = {}
    secondary_by_seq = {}
    for ss in ["HT2", "Boreas_tunnel"]:
        c0_s = summary_out[ss]["C0"]
        vag_s = summary_out[ss]["VAG_final"]
        z_pass = vag_s["yaw4dof_z_rmse_m"]["mean"] < c0_s["yaw4dof_z_rmse_m"]["mean"]
        primary_by_seq[ss] = {
            "vag_z_rmse_mean_m": vag_s["yaw4dof_z_rmse_m"]["mean"],
            "c0_z_rmse_mean_m": c0_s["yaw4dof_z_rmse_m"]["mean"],
            "ratio_vag_over_c0": round(vag_s["yaw4dof_z_rmse_m"]["mean"] / c0_s["yaw4dof_z_rmse_m"]["mean"], 4),
            "pass": bool(z_pass),
        }
        xy_lim = 1.10 * c0_s["yaw4dof_xy_rmse_m"]["mean"]
        rpe_lim = 1.10 * c0_s["rpe_100m_m"]["mean"]
        secondary_by_seq[ss] = {
            "xy_vag_mean_m": vag_s["yaw4dof_xy_rmse_m"]["mean"],
            "xy_c0_mean_m": c0_s["yaw4dof_xy_rmse_m"]["mean"],
            "xy_ratio": round(vag_s["yaw4dof_xy_rmse_m"]["mean"] / c0_s["yaw4dof_xy_rmse_m"]["mean"], 4),
            "xy_le_1p10_c0": bool(vag_s["yaw4dof_xy_rmse_m"]["mean"] <= xy_lim),
            "rpe_vag_mean_m": vag_s["rpe_100m_m"]["mean"],
            "rpe_c0_mean_m": c0_s["rpe_100m_m"]["mean"],
            "rpe_ratio": round(vag_s["rpe_100m_m"]["mean"] / c0_s["rpe_100m_m"]["mean"], 4),
            "rpe_le_1p10_c0": bool(vag_s["rpe_100m_m"]["mean"] <= rpe_lim),
        }

    primary_all_pass = all(v["pass"] for v in primary_by_seq.values())
    no_vag_divergence = len(vag_diverged_runs) == 0

    if primary_all_pass and no_vag_divergence:
        verdict_label = "稳定且有效"
    elif primary_all_pass and not no_vag_divergence:
        verdict_label = "有效但不稳定"
    else:
        verdict_label = "无效"

    result = {
        "host": "9950x",
        "prelock_md": "experiments/vag-stable/prelock/PREREG_TEST_VAGFINAL.md",
        "prelock_sha256": actual_sha,
        "prelock_match": True,
        "freeze": freeze,
        "ht2_eval_cal_summary": {
            "path": "outputs/final/ht2_eval_cal.json",
            "per_seq_wrapper_sha256": ht2_cal_per_seq_sha,
            "qualified": ht2_cal["qualified"],
            "gates": ht2_cal["gates"],
            "r_seq_euler_zyx_deg": ht2_cal["r_seq_m300_from_pose"]["euler_zyx_deg"],
            "dR_cal_euler_zyx_deg": ht2_cal["euler_zyx_deg"],
        },
        "boreas_note": "使用 gravity_up.txt 评测口径；0.28 m 杆臂未修正（对 Z 毫米级、对 XY < 3 cm）",
        "health_summary": {
            "source": "outputs/final/_batch_logs/latest_health.json",
            "n_jobs": health.get("n_jobs"),
            "n_healthy": health.get("n_healthy"),
            "n_failed": health.get("n_failed"),
            "batch_wall_s": health.get("batch_wall_s"),
            "load1_peak": health.get("load1_peak"),
            "mem_avail_min_mib": health.get("mem_avail_min_mib"),
            "post_leftover_procs": health.get("post_leftover_procs", []),
            "retries": [
                {"job_id": r["job_id"], "n_attempts": len(r.get("attempts", [1]))}
                for r in health.get("results", [])
                if len(r.get("attempts", [1])) > 1
            ],
        },
        "verdict": {
            "label": verdict_label,
            "primary_all_pass": primary_all_pass,
            "no_vag_divergence": no_vag_divergence,
            "vag_diverged_runs": vag_diverged_runs,
            "c0_diverged_runs": c0_diverged_runs,
            "primary_by_seq": primary_by_seq,
            "secondary_by_seq": secondary_by_seq,
        },
        "summary": summary_out,
        "runs": runs_out,
        "old_records": OLD_RECORDS,
    }

    (OUT_ROOT / "test_summary.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    lines = []
    lines.append("# VAG-final 冻结与测试集一次性评测报告（HT2 + Boreas-RT tunnel）")
    lines.append("")
    lines.append("- **主机**: 9950x（容器 `lio-lab`，`/project`）")
    lines.append(f"- **预注册文档**: `{result['prelock_md']}`（sha256: `{actual_sha}`，校验一致）")
    lines.append(
        f"- **冻结代码**: `main` `{freeze['git_commit'][:7]}`（`{freeze['git_commit']}`），"
        "`vag_gravity_anchor.hpp` 与 `laserMapping.cpp` 与 `wt_vs2` 逐字一致"
    )
    lines.append(
        f"- **冻结二进制**: `{freeze['binary_path']}`（Release，sha256: `{freeze['binary_sha256']}`），"
        "C0 与 VAG-final 共用同一二进制"
    )
    lines.append(f"- **预注册结论（三选一）**: **{verdict_label}**")
    lines.append("")

    lines.append("## 1. 冻结配置与 Diff 核对")
    lines.append("")
    lines.append("| 配置文件 | sha256 | 与 VS-4 原配置 Diff 结论 |")
    lines.append("| --- | --- | --- |")
    for k, v in freeze["configs"].items():
        lines.append(f"| `{k}` | `{v['sha256'][:16]}...` | {v['diff_vs_vs4']} |")
    lines.append("")

    lines.append("## 2. HT2 评测外参标定（Plan B / final，零 LIO 依赖）")
    lines.append("")
    g = ht2_cal["gates"]
    lines.append("- 结果文件: `outputs/final/ht2_eval_cal.json`")
    lines.append(
        f"- 资格门: **{'PASS' if ht2_cal['qualified'] else 'FAIL'}**"
        f"（`n_turn_windows={g['n_turn_windows']}` ≥ 100，`half_diff_deg={g['half_diff_deg']:.4f}°` ≤ 0.2°，"
        f"`bootstrap_yaw_std_deg={g['bootstrap_yaw_std_deg']:.4f}°` ≤ 0.1°，静止段：`{g['static_status']}`）"
    )
    rseq = ht2_cal["r_seq_m300_from_pose"]["euler_zyx_deg"]
    drcal = ht2_cal["euler_zyx_deg"]
    lines.append(f"- R_seq (m300<-pose) RPY: `[{rseq[0]:+.4f}, {rseq[1]:+.4f}, {rseq[2]:+.4f}]°`")
    lines.append(f"- 合成 ΔR_eval RPY: `[{drcal[0]:+.4f}, {drcal[1]:+.4f}, {drcal[2]:+.4f}]°`")
    lines.append(
        "- Boreas-RT tunnel 沿用 `experiments/boreas-adapter` 评测器（`gravity_up.txt`）；"
        "**0.28 m 杆臂未修正**（对 Z 毫米级、对 XY < 3 cm）。"
    )
    lines.append("")

    lines.append("## 3. 测试集结果汇总（3 次重复均值 ± 标准差；tilt_max 为 3 次最大值）")
    lines.append("")
    lines.append(
        "| 序列 | 配置 | 4-DoF Z RMSE (m) | 4-DoF Z 终点 (m) | 4-DoF XY (m) | SE(3) ATE (m) | "
        "首帧对齐 APE (m) | 100 m RPE (m) | tilt_max (°) | tilt_rms (°) | tilt_end (°) | "
        "tilt_abs (°) | Pitch 1.5–3 Hz (%) | Roll 1.5–3 Hz (%) |"
    )
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for ss in ["HT2", "Boreas_tunnel"]:
        for cfg in CFGS:
            s = summary_out[ss][cfg]
            lines.append(
                f"| {ss} | {cfg} | "
                f"{s['yaw4dof_z_rmse_m']['mean']:.3f} ± {s['yaw4dof_z_rmse_m']['std']:.3f} | "
                f"{s['yaw4dof_z_end_err_m']['mean']:+.2f} | "
                f"{s['yaw4dof_xy_rmse_m']['mean']:.3f} ± {s['yaw4dof_xy_rmse_m']['std']:.3f} | "
                f"{s['se3_ate_rmse_m']['mean']:.3f} | "
                f"{s['origin_aligned_ape_m']['mean']:.2f} | "
                f"{s['rpe_100m_m']['mean']:.4f} ± {s['rpe_100m_m']['std']:.4f} | "
                f"{s['tilt_drift_max_deg']['max']:.3f} | "
                f"{s['tilt_drift_rms_deg']['mean']:.3f} | "
                f"{s['tilt_drift_end_deg']['mean']:.3f} | "
                f"{s['tilt_abs_rms_deg']['mean']:.3f} | "
                f"{s['pitch_1p5_3p0_welch_pct']['mean']:.2f}% | "
                f"{s['roll_1p5_3p0_welch_pct']['mean']:.2f}% |"
            )
    lines.append("")

    lines.append("### 逐次明细（12 次运行）")
    lines.append("")
    lines.append(
        "| Job | eff_rate | cov% | 4-DoF Z (m) | Z end (m) | 4-DoF XY (m) | SE(3) ATE (m) | "
        "APE (m) | 100m RPE (m) | tilt_max (°) | tilt_rms (°) | tilt_end (°) | tilt_abs (°) | Pitch% | Roll% |"
    )
    lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for ss in ["HT2", "Boreas_tunnel"]:
        for cfg in CFGS:
            for r in runs_out[ss][cfg]:
                lines.append(
                    f"| {r['job_id']} | {r['eff_rate']}x | {r['coverage_pct']:.1f}% | "
                    f"{r['yaw4dof_z_rmse_m']:.3f} | {r['yaw4dof_z_end_err_m']:+.2f} | "
                    f"{r['yaw4dof_xy_rmse_m']:.3f} | {r['se3_ate_rmse_m']:.3f} | "
                    f"{r['origin_aligned_ape_m']:.2f} | {r['rpe_100m_m']:.4f} | "
                    f"{r['tilt_drift_max_deg']:.3f} | {r['tilt_drift_rms_deg']:.3f} | "
                    f"{r['tilt_drift_end_deg']:.3f} | {r['tilt_abs_rms_deg']:.3f} | "
                    f"{r['pitch_1p5_3p0_welch_pct']:.2f}% | {r['roll_1p5_3p0_welch_pct']:.2f}% |"
                )
    lines.append("")

    lines.append("## 4. 预注册判断")
    lines.append("")
    lines.append(
        f"1. **失控判据（任一次运行 tilt_drift_max > 5°）**: "
        f"VAG-final 失控次数 = {len(vag_diverged_runs)}（{vag_diverged_runs if vag_diverged_runs else '无'}）；"
        f"C0 失控次数 = {len(c0_diverged_runs)}（{c0_diverged_runs if c0_diverged_runs else '无'}）。"
    )
    p_ht2 = primary_by_seq["HT2"]
    p_bor = primary_by_seq["Boreas_tunnel"]
    lines.append(
        f"2. **主要判断（每条序列 VAG-final 4-DoF Z RMSE 均值 < C0 均值）**: "
        f"**{'PASS' if primary_all_pass else 'FAIL'}** — "
        f"HT2: {p_ht2['vag_z_rmse_mean_m']:.3f} m vs {p_ht2['c0_z_rmse_mean_m']:.3f} m "
        f"({p_ht2['ratio_vag_over_c0']:.4f}x, {'PASS' if p_ht2['pass'] else 'FAIL'})；"
        f"Boreas tunnel: {p_bor['vag_z_rmse_mean_m']:.3f} m vs {p_bor['c0_z_rmse_mean_m']:.3f} m "
        f"({p_bor['ratio_vag_over_c0']:.4f}x, {'PASS' if p_bor['pass'] else 'FAIL'})。"
    )
    s_ht2 = secondary_by_seq["HT2"]
    s_bor = secondary_by_seq["Boreas_tunnel"]
    lines.append("3. **次要判断（仅报告）**:")
    lines.append(
        f"   - HT2: XY = {s_ht2['xy_vag_mean_m']:.3f} m vs C0 {s_ht2['xy_c0_mean_m']:.3f} m "
        f"({s_ht2['xy_ratio']:.3f}x, ≤1.10x: {s_ht2['xy_le_1p10_c0']}); "
        f"100 m RPE = {s_ht2['rpe_vag_mean_m']:.4f} m vs C0 {s_ht2['rpe_c0_mean_m']:.4f} m "
        f"({s_ht2['rpe_ratio']:.3f}x, ≤1.10x: {s_ht2['rpe_le_1p10_c0']})。"
    )
    lines.append(
        f"   - Boreas tunnel: XY = {s_bor['xy_vag_mean_m']:.3f} m vs C0 {s_bor['xy_c0_mean_m']:.3f} m "
        f"({s_bor['xy_ratio']:.3f}x, ≤1.10x: {s_bor['xy_le_1p10_c0']}); "
        f"100 m RPE = {s_bor['rpe_vag_mean_m']:.4f} m vs C0 {s_bor['rpe_c0_mean_m']:.4f} m "
        f"({s_bor['rpe_ratio']:.3f}x, ≤1.10x: {s_bor['rpe_le_1p10_c0']})。"
    )
    lines.append(f"4. **最终结论（三选一）**: **{verdict_label}**")
    lines.append("")

    lines.append("## 5. 与旧 VAG（L050）历史记录对比（口径不同，仅报告）")
    lines.append("")
    lines.append(
        "| 序列 | 版本（口径说明） | 4-DoF Z (m) | Z 终点 (m) | 4-DoF XY (m) | SE(3) ATE (m) | "
        "APE (m) | 100 m RPE (m) | tilt_rms / max / end (°) |"
    )
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    ht2_v = summary_out["HT2"]["VAG_final"]
    ht2_o = OLD_RECORDS["HT2"]["VAG_old_L050"]
    lines.append(
        f"| HT2 | 旧 VAG L050（1.3x，未修正外参，单次，`highway-blind`） | "
        f"{ht2_o['yaw4dof_z_rmse_m']:.2f} | {ht2_o['yaw4dof_z_end_err_m']:+.1f} | "
        f"{ht2_o['yaw4dof_xy_rmse_m']:.1f} | {ht2_o['se3_ate_rmse_m']:.1f} | "
        f"{ht2_o['origin_aligned_ape_m']:.2f} | {ht2_o['rpe_100m_m']:.2f} | "
        f"— / 曾失控至 18° / {ht2_o['tilt_drift_end_deg']:.2f} |"
    )
    lines.append(
        f"| HT2 | **VAG-final**（1.5x，final 外参，3 次均值） | "
        f"{ht2_v['yaw4dof_z_rmse_m']['mean']:.3f} | {ht2_v['yaw4dof_z_end_err_m']['mean']:+.2f} | "
        f"{ht2_v['yaw4dof_xy_rmse_m']['mean']:.3f} | {ht2_v['se3_ate_rmse_m']['mean']:.3f} | "
        f"{ht2_v['origin_aligned_ape_m']['mean']:.2f} | {ht2_v['rpe_100m_m']['mean']:.4f} | "
        f"{ht2_v['tilt_drift_rms_deg']['mean']:.3f} / {ht2_v['tilt_drift_max_deg']['max']:.3f} / {ht2_v['tilt_drift_end_deg']['mean']:.3f} |"
    )
    bor_v = summary_out["Boreas_tunnel"]["VAG_final"]
    bor_o = OLD_RECORDS["Boreas_tunnel"]["VAG_old_L050"]
    lines.append(
        f"| Boreas tunnel | 旧 VAG L050（1.0x，单次，`boreas-adapter`） | "
        f"{bor_o['yaw4dof_z_rmse_m']:.2f} | {bor_o['yaw4dof_z_end_err_m']:+.1f} | "
        f"{bor_o['yaw4dof_xy_rmse_m']:.2f} | {bor_o['se3_ate_rmse_m']:.2f} | — | — | "
        f"{bor_o['tilt_drift_rms_deg']:.2f} / — / {bor_o['tilt_drift_end_deg']:.2f} |"
    )
    lines.append(
        f"| Boreas tunnel | **VAG-final**（1.5x，3 次均值） | "
        f"{bor_v['yaw4dof_z_rmse_m']['mean']:.3f} | {bor_v['yaw4dof_z_end_err_m']['mean']:+.2f} | "
        f"{bor_v['yaw4dof_xy_rmse_m']['mean']:.3f} | {bor_v['se3_ate_rmse_m']['mean']:.3f} | "
        f"{bor_v['origin_aligned_ape_m']['mean']:.2f} | {bor_v['rpe_100m_m']['mean']:.4f} | "
        f"{bor_v['tilt_drift_rms_deg']['mean']:.3f} / {bor_v['tilt_drift_max_deg']['max']:.3f} / {bor_v['tilt_drift_end_deg']['mean']:.3f} |"
    )
    lines.append("")

    lines.append("## 6. 运行健康状况")
    lines.append("")
    hs = result["health_summary"]
    lines.append(f"- 来源: `{hs['source']}`")
    lines.append(
        f"- 健康通过: {hs['n_healthy']}/{hs['n_jobs']}，总耗时: {hs['batch_wall_s']} s，"
        f"load1 峰值: {hs['load1_peak']}，最小可用内存: {hs['mem_avail_min_mib']} MiB，"
        f"残留进程: {len(hs['post_leftover_procs'])}"
    )
    lines.append(f"- 资格门重跑记录: {hs['retries'] if hs['retries'] else '无'}")
    lines.append("")

    (OUT_ROOT / "test_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"WROTE {OUT_ROOT / 'test_summary.json'} and {OUT_ROOT / 'test_summary.md'}")
    print(f"VERDICT: {verdict_label}")


if __name__ == "__main__":
    main()
